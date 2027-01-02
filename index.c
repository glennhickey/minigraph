#include <string.h>
#include <assert.h>
#include <pthread.h>
#include "mgpriv.h"
#include "khashl.h"
#include "kthread.h"
#include "kvec-km.h"
#include "sys.h"

#define idx_hash(a) ((a)>>1)
#define idx_eq(a, b) ((a)>>1 == (b)>>1)

typedef struct {
	uint64_t val[2];
	uint32_t key[2];
} idx_pair_t; /* 24 B / 2 slots = 12.00 B/slot; UINT32_MAX = empty sentinel */

typedef struct {
	uint64_t val;
	uint64_t key;
} idx_ent64_t; /* 16 B/slot; UINT64_MAX = empty sentinel */

typedef struct {
	uint32_t cap, count, limit, is32;
	void *p;
	void *km;
} idxhash_t;

static inline uint32_t mg_hidx_bkt(uint64_t key, uint32_t cap)
{
	uint64_t v = key >> 1;
	uint32_t x = (uint32_t)(v ^ (v >> 32));
	x = (x ^ (x >> 16)) * 2654435769U;
	return (uint32_t)(((uint64_t)x * cap) >> 32);
}

static inline uint32_t mg_hidx_limit_of(uint32_t cap)
{
	return (uint32_t)(((uint64_t)cap * 5) / 6);
}

static inline int mg_hidx_exist(const idxhash_t *h, uint32_t i)
{
	if (h->is32) return ((const idx_pair_t*)h->p)[i>>1].key[i&1] != UINT32_MAX;
	return ((const idx_ent64_t*)h->p)[i].key != UINT64_MAX;
}

static inline uint64_t mg_hidx_key(const idxhash_t *h, uint32_t i)
{
	return h->is32? (uint64_t)((const idx_pair_t*)h->p)[i>>1].key[i&1] : ((const idx_ent64_t*)h->p)[i].key;
}

static inline void mg_hidx_set_key(idxhash_t *h, uint32_t i, uint64_t key)
{
	if (h->is32) ((idx_pair_t*)h->p)[i>>1].key[i&1] = (uint32_t)key;
	else ((idx_ent64_t*)h->p)[i].key = key;
}

static inline uint64_t *mg_hidx_valp(idxhash_t *h, uint32_t i)
{
	return h->is32? &((idx_pair_t*)h->p)[i>>1].val[i&1] : &((idx_ent64_t*)h->p)[i].val;
}

static inline const uint64_t *mg_hidx_cvalp(const idxhash_t *h, uint32_t i)
{
	return h->is32? &((const idx_pair_t*)h->p)[i>>1].val[i&1] : &((const idx_ent64_t*)h->p)[i].val;
}

static idxhash_t *mg_hidx_init2(void *km, int is32)
{
	idxhash_t *h = (idxhash_t*)kcalloc(km, 1, sizeof(idxhash_t));
	h->km = km;
	h->is32 = !!is32;
	return h;
}

static void mg_hidx_destroy(idxhash_t *h)
{
	void *km;
	if (!h) return;
	km = h->km;
	kfree(km, h->p);
	kfree(km, h);
}

static uint32_t mg_hidx_get(const idxhash_t *h, uint64_t key)
{
	uint32_t i, last, cap;
	if (h == 0 || h->p == 0 || h->cap == 0) return 0;
	cap = h->cap;
	if (h->is32) {
		const idx_pair_t *p = (const idx_pair_t*)h->p;
		uint32_t kq = (uint32_t)(key >> 1);
		if ((key >> 31) != 0) return cap;
		i = last = mg_hidx_bkt(key, cap);
		while (1) {
			uint32_t hk = p[i>>1].key[i&1];
			if (hk == UINT32_MAX) return cap;
			if ((hk >> 1) == kq) return i;
			if (++i == cap) i = 0;
			if (i == last) return cap;
		}
	} else {
		const idx_ent64_t *p = (const idx_ent64_t*)h->p;
		uint64_t kq = key >> 1;
		i = last = mg_hidx_bkt(key, cap);
		while (1) {
			uint64_t hk = p[i].key;
			if (hk == UINT64_MAX) return cap;
			if ((hk >> 1) == kq) return i;
			if (++i == cap) i = 0;
			if (i == last) return cap;
		}
	}
}

static int mg_hidx_resize(idxhash_t *h, uint32_t new_cap)
{
	uint32_t old_cap = h->cap, j;
	size_t nbytes;
	void *new_p;
	if (new_cap < 8U) new_cap = 8U;
	if (new_cap & 1U) ++new_cap;
	if (new_cap >= 128U && new_cap <= UINT32_MAX - 63U) new_cap = (new_cap + 63U) & ~63U;
	if (h->count > mg_hidx_limit_of(new_cap)) return 0;
	nbytes = h->is32? (size_t)(new_cap >> 1) * sizeof(idx_pair_t) : (size_t)new_cap * sizeof(idx_ent64_t);
	new_p = kmalloc(h->km, nbytes);
	if (!new_p) return -1;
	memset(new_p, 0xff, nbytes);
	if (h->is32) {
		const idx_pair_t *op = (const idx_pair_t*)h->p;
		idx_pair_t *np = (idx_pair_t*)new_p;
		for (j = 0; j < old_cap; ++j) {
			uint32_t key = op[j>>1].key[j&1], i;
			if (key == UINT32_MAX) continue;
			i = mg_hidx_bkt((uint64_t)key, new_cap);
			while (np[i>>1].key[i&1] != UINT32_MAX)
				if (++i == new_cap) i = 0;
			np[i>>1].key[i&1] = key;
			np[i>>1].val[i&1] = op[j>>1].val[j&1];
		}
	} else {
		const idx_ent64_t *op = (const idx_ent64_t*)h->p;
		idx_ent64_t *np = (idx_ent64_t*)new_p;
		for (j = 0; j < old_cap; ++j) {
			uint64_t key = op[j].key;
			uint32_t i;
			if (key == UINT64_MAX) continue;
			i = mg_hidx_bkt(key, new_cap);
			while (np[i].key != UINT64_MAX)
				if (++i == new_cap) i = 0;
			np[i].key = key;
			np[i].val = op[j].val;
		}
	}
	kfree(h->km, h->p);
	h->p = new_p;
	h->cap = new_cap;
	h->limit = mg_hidx_limit_of(new_cap);
	return 0;
}

static int mg_hidx_resize_keys(idxhash_t *h, uint32_t n_keys)
{
	uint64_t c = ((uint64_t)n_keys * 5 + 3) / 4;
	if (c < 8) c = 8;
	if (c & 1) ++c;
	while ((c * 5) / 6 < (uint64_t)n_keys) c += 2;
	return mg_hidx_resize(h, (uint32_t)c);
}

static uint32_t mg_hidx_put(idxhash_t *h, uint64_t key, int *absent)
{
	uint32_t cap, i, last;
	assert(!h->is32 || (key >> 31) == 0);
	*absent = -1;
	if (h->count >= h->limit) {
		uint32_t nc = h->cap? h->cap + (h->cap >> 2) + 8 : 16;
		if (mg_hidx_resize(h, nc) < 0)
			return h->cap;
	}
	cap = h->cap;
	i = last = mg_hidx_bkt(key, cap);
	if (h->is32) {
		idx_pair_t *p = (idx_pair_t*)h->p;
		uint32_t k32 = (uint32_t)key, kq = k32 >> 1;
		while (1) {
			uint32_t hk = p[i>>1].key[i&1];
			if (hk == UINT32_MAX) {
				p[i>>1].key[i&1] = k32;
				++h->count;
				*absent = 1;
				return i;
			}
			if ((hk >> 1) == kq) {
				*absent = 0;
				return i;
			}
			if (++i == cap) i = 0;
			if (i == last) return cap;
		}
	} else {
		idx_ent64_t *p = (idx_ent64_t*)h->p;
		uint64_t kq = key >> 1;
		while (1) {
			uint64_t hk = p[i].key;
			if (hk == UINT64_MAX) {
				p[i].key = key;
				++h->count;
				*absent = 1;
				return i;
			}
			if ((hk >> 1) == kq) {
				*absent = 0;
				return i;
			}
			if (++i == cap) i = 0;
			if (i == last) return cap;
		}
	}
}

static int mg_hidx_del(idxhash_t *h, uint32_t i)
{
	uint32_t j = i, k, cap;
	if (h->p == 0 || h->cap == 0) return 0;
	cap = h->cap;
	while (1) {
		if (++j == cap) j = 0;
		if (j == i || !mg_hidx_exist(h, j)) break;
		k = mg_hidx_bkt(mg_hidx_key(h, j), cap);
		if ((j > i && (k <= i || k > j)) || (j < i && (k <= i && k > j))) {
			mg_hidx_set_key(h, i, mg_hidx_key(h, j));
			*mg_hidx_valp(h, i) = *mg_hidx_valp(h, j);
			i = j;
		}
	}
	if (h->is32) ((idx_pair_t*)h->p)[i>>1].key[i&1] = UINT32_MAX;
	else ((idx_ent64_t*)h->p)[i].key = UINT64_MAX;
	--h->count;
	return 1;
}

typedef struct mg_idx_bucket_s {
	mg128_v a;   // (minimizer, position) array
	int32_t n;   // size of the _p_ array
	uint64_t *p; // position array for minimizers appearing >1 times
	void *h;     // hash table indexing _p_ and minimizers appearing once
} mg_idx_bucket_t;

mg_idx_t *mg_idx_init(int k, int w, int b)
{
	mg_idx_t *gi;
	if (k*2 < b) b = k * 2;
	if (w < 1) w = 1;
	KCALLOC(0, gi, 1);
	gi->w = w, gi->k = k, gi->b = b;
	KCALLOC(0, gi->B, 1<<b);
	return gi;
}

void mg_idx_destroy(mg_idx_t *gi)
{
	uint32_t i;
	if (gi == 0) return;
	if (gi->B) {
		for (i = 0; i < 1U<<gi->b; ++i) {
			free(gi->B[i].p);
			free(gi->B[i].a.a);
			mg_hidx_destroy((idxhash_t*)gi->B[i].h);
		}
		free(gi->B);
	}
	if (gi->es) gfa_edseq_destroy(gi->n_seg, gi->es);
	free(gi->occ.a);
	free(gi);
}

/****************
 * Index access *
 ****************/

const uint64_t *mg_idx_hget(const void *h_, const uint64_t *q, int suflen, uint64_t minier, int *n)
{
	uint32_t k;
	const idxhash_t *h = (const idxhash_t*)h_;
	*n = 0;
	if (h == 0) return 0;
	k = mg_hidx_get(h, minier>>suflen<<1);
	if (k == h->cap) return 0;
	if (mg_hidx_key(h, k)&1) { // special casing when there is only one k-mer
		*n = 1;
		return mg_hidx_cvalp(h, k);
	} else {
		uint64_t val = *mg_hidx_cvalp(h, k);
		uint32_t off = (uint32_t)(val >> 32);
		*n = (uint32_t)val;
		return off == UINT32_MAX? 0 : &q[off];
	}
}

void mg_idx_prefetch(const mg_idx_t *gi, uint64_t minier)
{
	const mg_idx_bucket_t *b = &gi->B[minier & ((1U<<gi->b) - 1)];
	const idxhash_t *h = (const idxhash_t*)b->h;
	uint32_t i;
	if (h == 0 || h->p == 0 || h->cap == 0) return;
	i = mg_hidx_bkt(minier >> gi->b << 1, h->cap);
	if (h->is32) __builtin_prefetch(&((const idx_pair_t*)h->p)[i>>1]);
	else __builtin_prefetch(&((const idx_ent64_t*)h->p)[i]);
}

const uint64_t *mg_idx_get(const mg_idx_t *gi, uint64_t minier, int *n)
{
	int mask = (1<<gi->b) - 1;
	mg_idx_bucket_t *b = &gi->B[minier&mask];
	return mg_idx_hget(b->h, b->p, gi->b, minier, n);
}

void mg_idx_cal_quantile(const mg_idx_t *gi, int32_t m, float f[], int32_t q[])
{
	int32_t i, c;
	uint64_t n = 0, s;
	for (c = 0; c < gi->occ.n; ++c) n += gi->occ.a[c];
	for (i = 0; i < m; ++i) { // q[i] is the (1-f[i])*n-th smallest occurrence (0-based)
		uint64_t k = (uint64_t)((1.0 - (double)f[i]) * n);
		for (c = 0, s = 0; c + 1 < gi->occ.n; ++c)
			if ((s += gi->occ.a[c]) > k) break;
		q[i] = c;
	}
}

/***************
 * Index build *
 ***************/

void mg_idx_hfree(void *h_)
{
	idxhash_t *h = (idxhash_t*)h_;
	if (h == 0) return;
	mg_hidx_destroy(h);
}

static void *idx_a2h_core(void *km, int32_t n_a, mg128_t *a, int suflen, int is32, int32_t occ_cap, uint64_t **q_, int32_t *n_)
{
	int32_t N, n, n_keys;
	int32_t j, start_a, start_q;
	idxhash_t *h;
	uint64_t *q = 0;

	*q_ = 0, *n_ = 0;
	if (n_a == 0) return 0;

	// sort by minimizer
	radix_sort_128x(a, a + n_a);
	if (is32 < 0)
		is32 = ((a[n_a - 1].x >> 8 >> suflen) <= 0x3fffffffULL);

	// count and preallocate
	for (j = 1, n = 1, n_keys = 0, N = 0; j <= n_a; ++j) {
		if (j == n_a || a[j].x>>8 != a[j-1].x>>8) {
			++n_keys;
			if (n > 1 && (occ_cap <= 1 || n < occ_cap)) N += n;
			n = 1;
		} else ++n;
	}
	h = mg_hidx_init2(km, is32);
	mg_hidx_resize_keys(h, n_keys);
	if (N > 0) KCALLOC(km, q, N);
	*q_ = q, *n_ = N;

	// create the hash table
	for (j = 1, n = 1, start_a = start_q = 0; j <= n_a; ++j) {
		if (j == n_a || a[j].x>>8 != a[j-1].x>>8) {
			khint_t itr;
			int absent;
			mg128_t *p = &a[j-1];
			itr = mg_hidx_put(h, p->x>>8>>suflen<<1, &absent);
			assert(absent && j == start_a + n);
			if (n == 1) {
				mg_hidx_set_key(h, itr, mg_hidx_key(h, itr) | 1);
				*mg_hidx_valp(h, itr) = p->y;
			} else if (occ_cap > 1 && n >= occ_cap) {
				*mg_hidx_valp(h, itr) = (uint64_t)UINT32_MAX << 32 | (uint32_t)n;
			} else {
				int k;
				for (k = 0; k < n; ++k)
					q[start_q + k] = a[start_a + k].y;
				radix_sort_gfa64(&q[start_q], &q[start_q + n]); // sort by position; needed as in-place radix_sort_128x() is not stable
				*mg_hidx_valp(h, itr) = (uint64_t)start_q<<32 | n;
				start_q += n;
			}
			start_a = j, n = 1;
		} else ++n;
	}
	assert(N == start_q);
	return h;
}

void *mg_idx_a2h(void *km, int32_t n_a, mg128_t *a, int suflen, uint64_t **q_, int32_t *n_)
{
	return idx_a2h_core(km, n_a, a, suflen, -1, 0, q_, n_);
}

/*
 * Passes over segment sequences are done in chunks of at most SEG_CHUNK bp, so that a long segment (a whole
 * chromosome of the reference) is not left to one thread.
 */
#ifndef SEG_CHUNK
#define SEG_CHUNK 0x100000
#endif

typedef struct {
	gfa_t *g;
	uint64_t *ck; // segment<<32 | chunk number
} seg_chunk_t;

static int64_t seg_chunks(const gfa_t *g, int32_t n, const int32_t *seg, uint64_t **ck_) // the chunks of segments seg[0..n)
{
	int64_t m = 0, k = 0;
	int32_t i;
	uint64_t *ck;
	for (i = 0; i < n; ++i)
		m += (g->seg[seg[i]].len + SEG_CHUNK - 1) / SEG_CHUNK;
	KMALLOC(0, ck, m + 1);
	for (i = 0; i < n; ++i) {
		uint32_t c, n_ck = (g->seg[seg[i]].len + SEG_CHUNK - 1) / SEG_CHUNK;
		for (c = 0; c < n_ck; ++c)
			ck[k++] = (uint64_t)seg[i] << 32 | c;
	}
	*ck_ = ck;
	return m;
}

static int32_t *seg_all(const gfa_t *g) // 0, 1, ..., n_seg-1
{
	int32_t i, *a;
	KMALLOC(0, a, g->n_seg + 1);
	for (i = 0; i < (int32_t)g->n_seg; ++i) a[i] = i;
	return a;
}

/*
 * mg_sketch() of the part of a sequence, from st to en, that a long sequence is cut into to sketch it in parallel.
 * mg_sketch() keeps the last w k-mers and their minimum: it writes a minimizer out within w steps of its k-mer's last
 * base, and what it writes out at a step depends only on the w+k-1 bases before it and on whether an ambiguous base
 * is among them, as long as no k-mer is its own reverse complement (mg_sketch() skips those, without moving on), which
 * an odd k rules out.  So the minimizers whose k-mers end in [st,en) are those mg_sketch() writes out over the bases
 * from st-w-k-SKETCH_PAD to en+w, kept by position: each part gets exactly the minimizers mg_sketch() of the whole
 * sequence writes out at those positions, the same number of times.  Only the order may differ, from part to part.
 * tmp is scratch space; the minimizers are appended to p, with rid and positions on the whole sequence.
 */
#define SKETCH_PAD 64

void mg_sketch_part(void *km, const char *str, int64_t len, int w, int k, uint32_t rid, int64_t st, int64_t en, mg128_v *p, mg128_v *tmp)
{
	int64_t c0, c1;
	size_t j;
	if (st <= 0 && en >= len) {
		mg_sketch(km, str, len, w, k, rid, p);
		return;
	}
	assert(k & 1);
	c0 = st - w - k - SKETCH_PAD;
	if (c0 < 0) c0 = 0;
	c1 = en + w;
	if (c1 > len) c1 = len;
	tmp->n = 0;
	mg_sketch(km, str + c0, c1 - c0, w, k, rid, tmp);
	kv_resize(mg128_t, km, *p, p->n + tmp->n); // once: growing p as it fills takes long with many threads
	for (j = 0; j < tmp->n; ++j) {
		int64_t pos = c0 + ((uint32_t)tmp->a[j].y >> 1);
		if (pos >= st && pos < en) {
			mg128_t m = tmp->a[j];
			m.y = (uint64_t)rid << 32 | (uint64_t)pos << 1 | (m.y & 1);
			kv_push(mg128_t, km, *p, m);
		}
	}
}

typedef struct { // a piece of the sequence to index, sketched by one task
	int32_t j0, j1;  // segments sel[j0..j1)
	int32_t part;    // if >= 0, only part 'part', of SEG_CHUNK bp, of sel[j0], which is longer than that
} idx_chunk_t;

// Cut segments sel[0..n) into chunks: runs of consecutive segments of SEG_CHUNK bp or less in total, and the parts
// of a longer segment, or, if !split, that segment whole.
static int64_t idx_chunks(const gfa_t *g, int32_t n, const int32_t *sel, int split, idx_chunk_t **ck_)
{
	int64_t m = 0, len = 0;
	int32_t i, j0 = 0;
	idx_chunk_t *ck = 0;
	size_t cap = 0;
	for (i = 0; i <= n; ++i) {
		int64_t l = i < n? g->seg[sel[i]].len : 0;
		if (i > j0 && (i == n || l > SEG_CHUNK || len + l > SEG_CHUNK)) { // close the run sel[j0..i)
			if ((size_t)m == cap) KEXPAND(0, ck, cap);
			ck[m].j0 = j0, ck[m].j1 = i, ck[m].part = -1, ++m;
			j0 = i, len = 0;
		}
		if (i == n) break;
		if (l > SEG_CHUNK && split) {
			int32_t c, n_part = (l + SEG_CHUNK - 1) / SEG_CHUNK;
			for (c = 0; c < n_part; ++c) {
				if ((size_t)m == cap) KEXPAND(0, ck, cap);
				ck[m].j0 = i, ck[m].j1 = i + 1, ck[m].part = c, ++m;
			}
			j0 = i + 1;
		} else len += l;
	}
	*ck_ = ck;
	return m;
}

#define IDX_MAX_PASS 8
#define IDX_SLAB_CAP (1U << 22) /* 4M * 16B = 64 MiB: mmap'd & returned on free() */

typedef struct idx_slab_s {
	struct idx_slab_s *next;
	size_t n, m;
	mg128_t a[];
} idx_slab_t;

typedef struct {
	mg_idx_t *gi;
	int n_threads;
	const int32_t *sel;
	int64_t n_ck;
	idx_chunk_t *ck;    // the chunks of sequence to sketch, one per task
	const mg_idx_t *fz; // the frozen part, whose counts occ includes
	mg128_v *buf;       // 2*n_threads scratch arrays for mg_sketch_part()
	mg128_t **ca;       // n_pass * n_ck slice pointers into slab[p]
	uint32_t *co;       // chunk c's minimizers in bucket i are ca[c][co[c*(2^b+1)+i] .. co[c*(2^b+1)+i+1]), while sketching
	uint32_t *cb;       // pass-relative offsets by bucket row (b + p) with per-pass sentinel rows
	idx_slab_t *slab[IDX_MAX_PASS];
	pthread_mutex_t lock[IDX_MAX_PASS];
	size_t slab_cap;
	int32_t use_slab, n_pass, b_shift, b_step, b_off;
	int32_t occ_cap;    // if >1, elide b->p[] posting lists for minimizers occurring >= occ_cap times
	mg64_v *occ;        // n_threads occurrence histograms
	mg64_v *occ_fz;     // n_threads histograms of the frozen counts that occ moves up, for the minimizers in both parts
} idx_step_t;

static mg128_t *idx_slab_alloc(idx_step_t *s, int p, size_t n)
{
	idx_slab_t *sl;
	mg128_t *ret;
	if (n == 0) return 0;
	pthread_mutex_lock(&s->lock[p]);
	sl = s->slab[p];
	if (sl == 0 || sl->n + n > sl->m) {
		size_t cap = n > s->slab_cap? n : s->slab_cap;
		sl = (idx_slab_t*)malloc(sizeof(idx_slab_t) + cap * sizeof(mg128_t));
		assert(sl != 0);
		sl->next = s->slab[p];
		sl->n = 0, sl->m = cap;
		s->slab[p] = sl;
	}
	ret = sl->a + sl->n;
	sl->n += n;
	pthread_mutex_unlock(&s->lock[p]);
	return ret;
}

static void idx_free_pass(idx_step_t *s, int p)
{
	if (s->use_slab) {
		idx_slab_t *sl = s->slab[p];
		while (sl) {
			idx_slab_t *nxt = sl->next;
			free(sl);
			sl = nxt;
		}
		s->slab[p] = 0;
	} else if (p == 0 && s->ca) {
		int64_t c;
		for (c = 0; c < s->n_ck; ++c) free(s->ca[c]), s->ca[c] = 0;
	}
}

// Each chunk's minimizers go into per-pass slabs, grouped by bucket; growing an array per bucket and thread
// instead takes many times longer, all threads together, than the sketching.
static void worker_sketch(void *data, long i, int tid)
{
	idx_step_t *s = (idx_step_t*)data;
	const idx_chunk_t *c = &s->ck[i];
	mg128_v *a = &s->buf[tid<<1];
	uint32_t j, nb = 1U << s->gi->b, mask = nb - 1, *co = &s->co[(size_t)i * (nb + 1)], pbase[IDX_MAX_PASS];
	int p;
	size_t l;
	a->n = 0;
	if (c->part >= 0) { // see mg_sketch_part()
		int32_t sid = s->sel[c->j0];
		const gfa_seg_t *seg = &s->gi->g->seg[sid];
		int64_t st = (int64_t)c->part * SEG_CHUNK, en = st + SEG_CHUNK < seg->len? st + SEG_CHUNK : seg->len;
		mg_sketch_part(0, seg->seq, seg->len, s->gi->w, s->gi->k, sid, st, en, a, &s->buf[tid<<1|1]);
	} else {
		for (j = c->j0; j < c->j1; ++j) {
			int32_t sid = s->sel[j];
			mg_sketch(0, s->gi->g->seg[sid].seq, s->gi->g->seg[sid].len, s->gi->w, s->gi->k, sid, a);
		}
	}
	if (a->n == 0) return;
	for (l = 0; l < a->n; ++l) ++co[(a->a[l].x>>8 & mask) + 1];
	for (j = 0; j < nb; ++j) co[j + 1] += co[j];
	if (!s->use_slab) {
		mg128_t *ca;
		KMALLOC(0, ca, a->n);
		for (l = 0; l < a->n; ++l) { // co[b] is the next place for bucket b
			uint32_t b = a->a[l].x>>8 & mask;
			ca[co[b]++] = a->a[l];
		}
		s->ca[i] = ca;
	} else {
		for (p = 0; p < s->n_pass; ++p) {
			uint32_t st = co[(size_t)p * s->b_step], en = co[(size_t)(p + 1) * s->b_step];
			pbase[p] = st;
			if (en > st) s->ca[(size_t)p * s->n_ck + i] = idx_slab_alloc(s, p, en - st);
		}
		for (l = 0; l < a->n; ++l) { // co[b] is the next place for bucket b
			uint32_t b = a->a[l].x>>8 & mask;
			int p = (int)(b >> s->b_shift);
			s->ca[(size_t)p * s->n_ck + i][co[b]++ - pbase[p]] = a->a[l];
		}
	}
	for (j = nb; j > 0; --j) co[j] = co[j - 1]; // back to bucket starts
	co[0] = 0;
}

#define IDX_TR_BLK 64

static void worker_transpose(void *data, long i, int tid) // co to cb (pass-relative), for buckets [i*IDX_TR_BLK, (i+1)*IDX_TR_BLK)
{
	idx_step_t *s = (idx_step_t*)data;
	size_t nb = 1U << s->gi->b, nb1 = nb + 1, b, b0 = (size_t)i * IDX_TR_BLK, b1 = b0 + IDX_TR_BLK < nb? b0 + IDX_TR_BLK : nb;
	int64_t c;
	for (c = 0; c < s->n_ck; ++c) {
		const uint32_t *co = &s->co[(size_t)c * nb1];
		for (b = b0; b < b1; ++b) {
			size_t p = b >> s->b_shift;
			uint32_t base_p = co[p * s->b_step];
			size_t row = b + p;
			s->cb[row * s->n_ck + c] = co[b] - base_p;
			if (b + 1 == ((p + 1) << s->b_shift))
				s->cb[(row + 1) * s->n_ck + c] = co[b + 1] - base_p;
		}
	}
}

// Bucket i's minimizers, from all chunks; returns their number, and the array in *a_ (NULL if none)
static size_t idx_gather(const idx_step_t *s, long i, mg128_t **a_)
{
	size_t tot = 0, n;
	int p;
	const uint32_t *st, *en;
	mg128_t *const *pca;
	int64_t c;
	mg128_t *a = 0;
	if (s->n_ck <= 0 || s->cb == 0) {
		*a_ = 0;
		return 0;
	}
	p = (int)((uint32_t)i >> s->b_shift);
	pca = &s->ca[(size_t)p * s->n_ck];
	st = &s->cb[((size_t)i + (size_t)p) * s->n_ck], en = st + s->n_ck;
	for (c = 0; c < s->n_ck; ++c)
		tot += en[c] - st[c];
	if (tot > 0) {
		KMALLOC(0, a, tot);
		for (c = 0, tot = 0; c < s->n_ck; ++c) {
			if ((n = en[c] - st[c]) > 0) memcpy(&a[tot], &pca[c][st[c]], n * sizeof(mg128_t));
			tot += n;
		}
	}
	*a_ = a;
	return tot;
}

static void idx_sketch_free(idx_step_t *s) // after idx_gather() of every bucket
{
	int p;
	for (p = 0; p < s->n_pass; ++p) {
		idx_free_pass(s, p);
		if (s->use_slab) pthread_mutex_destroy(&s->lock[p]);
	}
	s->n_pass = 0, s->use_slab = 0;
	free(s->ca); free(s->cb); free(s->ck);
	s->ca = 0; s->cb = 0; s->ck = 0; s->n_ck = 0;
}

static inline void occ_add(mg64_v *occ, size_t n, uint64_t d) // occ->a[n] += d; d may be (uint64_t)-1, to take one off
{
	if (n >= occ->n) {
		int32_t m = occ->n;
		occ->n = n + 1;
		kroundup32(occ->n);
		KREALLOC(0, occ->a, occ->n);
		memset(&occ->a[m], 0, (occ->n - m) * sizeof(uint64_t));
	}
	occ->a[n] += d;
}

static inline void occ_inc(mg64_v *occ, size_t n) { occ_add(occ, n, 1); }

static void occ_sum(int n, mg64_v *src, mg64_v *dst) // dst = the sum of src[0..n), which are freed
{
	int i;
	size_t j;
	for (i = 0, dst->n = 0; i < n; ++i)
		if (dst->n < src[i].n) dst->n = src[i].n;
	dst->m = dst->n;
	KCALLOC(0, dst->a, dst->n);
	for (i = 0; i < n; ++i) {
		for (j = 0; j < src[i].n; ++j) dst->a[j] += src[i].a[j];
		free(src[i].a);
	}
}

// gi->occ, from occ_nf, the histogram of gi's own minimizers by their counts over gi and fz together, and occ_both, that of
// those fz holds too by their counts in fz: the minimizers only in fz keep their counts there.  The size of gi->occ is
// that of occ_nf as occ_inc() makes it, or fz's if larger; it matters to mg_idx_cal_quantile() only with -f 0.
static void idx_set_occ(mg_idx_t *gi, const mg64_v *occ_nf, const mg64_v *occ_both, const mg_idx_t *fz)
{
	int64_t j, max = -1;
	for (j = (int64_t)occ_nf->n - 1; j >= 0; --j)
		if (occ_nf->a[j] != 0) break;
	max = j;
	free(gi->occ.a);
	gi->occ.n = 0;
	if (max >= 0) {
		gi->occ.n = max + 1;
		kroundup32(gi->occ.n);
	}
	if (fz && gi->occ.n < fz->occ.n) gi->occ.n = fz->occ.n;
	gi->occ.m = gi->occ.n;
	KCALLOC(0, gi->occ.a, gi->occ.n);
	for (j = 0; j <= max; ++j) gi->occ.a[j] += occ_nf->a[j];
	if (fz) {
		for (j = 0; j < (int64_t)fz->occ.n; ++j) gi->occ.a[j] += fz->occ.a[j];
		for (j = 0; j < (int64_t)occ_both->n; ++j) {
			assert(gi->occ.a[j] >= occ_both->a[j]);
			gi->occ.a[j] -= occ_both->a[j];
		}
	}
}

static void worker_post(void *data, long k, int tid)
{
	idx_step_t *s = (idx_step_t*)data;
	long i = s->b_off + k;
	mg_idx_bucket_t *b = &s->gi->B[i];
	mg64_v *occ = &s->occ[tid];
	const mg_idx_bucket_t *fb = s->fz? &s->fz->B[i] : 0;
	size_t j, n;
	b->a.n = b->a.m = idx_gather(s, i, &b->a.a);
	if (b->a.n == 0) return;
	b->h = (idxhash_t*)idx_a2h_core(0, b->a.n, b->a.a, s->gi->b, 2 * s->gi->k - s->gi->b <= 30, s->occ_cap, &b->p, &b->n);
	for (j = 1, n = 1; j <= b->a.n; ++j) { // b->a is sorted by minimizer now; count occurrences
		int nf = 0;
		if (j < b->a.n && b->a.a[j].x>>8 == b->a.a[j-1].x>>8) {
			++n;
			continue;
		}
		if (fb) mg_idx_hget(fb->h, fb->p, s->gi->b, b->a.a[j-1].x>>8, &nf);
		if (nf > 0) occ_inc(&s->occ_fz[tid], nf); // counted nf times in the frozen part's histogram, and n+nf times overall
		occ_inc(occ, n + nf);
		n = 1;
	}
	kfree(0, b->a.a);
	b->a.n = b->a.m = 0, b->a.a = 0;
}

int mg_gfa_overlap(const gfa_t *g)
{
	int64_t i;
	for (i = 0; i < g->n_arc; ++i) // non-zero overlap
		if (g->arc[i].ov != 0 || g->arc[i].ow != 0)
			return 1;
	return 0;
}

// sketch n_sel segments, sel[] (sel is kept: all segments, with s->sel from seg_all(), if NULL), a long one in parts
// (mg_sketch_part(); whole with an even k); idx_gather() then collects each bucket's minimizers
static void idx_sketch(idx_step_t *s, int32_t n_sel, const int32_t *sel, int allow_multipass)
{
	int i, p;
	size_t nb = 1U << s->gi->b, nb1 = nb + 1;
	s->sel = sel;
	s->ca = 0; s->co = 0; s->cb = 0; s->ck = 0; s->n_pass = 0; s->use_slab = 0;
	if (n_sel <= 0) {
		s->n_ck = 0;
		return;
	}
	s->n_ck = idx_chunks(s->gi->g, n_sel, sel, s->gi->k & 1, &s->ck);
	if (s->n_ck <= 0) {
		free(s->ck), s->ck = 0;
		return;
	}
	if (allow_multipass && s->n_ck >= 64 && s->gi->b >= 3) {
		s->use_slab = 1;
		s->n_pass = IDX_MAX_PASS;
		s->b_shift = s->gi->b - 3;
		s->b_step = 1 << s->b_shift;
		s->slab_cap = IDX_SLAB_CAP;
		for (p = 0; p < s->n_pass; ++p) {
			s->slab[p] = 0;
			pthread_mutex_init(&s->lock[p], 0);
		}
	} else {
		s->use_slab = 0;
		s->n_pass = 1;
		s->b_shift = s->gi->b;
		s->b_step = (int32_t)nb;
	}
	KCALLOC(0, s->ca, (size_t)s->n_pass * s->n_ck + 1);
	KCALLOC(0, s->co, (size_t)s->n_ck * nb1 + 1);
	KCALLOC(0, s->buf, 2 * s->n_threads);
	kt_for(s->n_threads, worker_sketch, s, s->n_ck);
	for (i = 0; i < 2 * s->n_threads; ++i) free(s->buf[i].a);
	free(s->buf);
	KMALLOC(0, s->cb, (size_t)(nb + s->n_pass) * s->n_ck + 1);
	kt_for(s->n_threads, worker_transpose, s, (nb + IDX_TR_BLK - 1) / IDX_TR_BLK);
	free(s->co);
	s->co = 0;
}

static inline int32_t mg_idx_occ_cap(const mg_mapopt_t *mo)
{
	if (mo == 0 || mo->occ_max1_cap <= 1) return 0;
	return mo->occ_max1 > mo->occ_max1_cap? mo->occ_max1 : mo->occ_max1_cap;
}

// index n_sel segments, sel[] (all segments if n_sel < 0).  With fz, occ counts each minimizer over both indices.
// occ_nf and occ_both, if not NULL, get the histograms idx_set_occ() makes occ from.
static mg_idx_t *mg_index_core_sel(gfa_t *g, int k, int w, int b, int n_threads, int32_t n_sel, const int32_t *sel, const mg_idx_t *fz,
								   mg64_v *occ_nf, mg64_v *occ_both, int32_t occ_cap)
{
	mg_idx_t *gi;
	idx_step_t s;
	mg64_v nf = {0,0,0}, both = {0,0,0};
	int32_t *all = 0;
	int p;

	if (mg_gfa_overlap(g)) {
		if (mg_verbose >= 1)
			fprintf(stderr, "[E::%s] minigraph doesn't work with graphs containing overlapping segments\n", __func__);
		return 0;
	}
	gi = mg_idx_init(k, w, b);
	gi->g = g;
	assert(fz == 0 || fz->b == gi->b);

	if (n_threads < 1) n_threads = 1;
	memset(&s, 0, sizeof(s));
	s.gi = gi, s.n_threads = n_threads, s.fz = fz, s.occ_cap = occ_cap;
	if (n_sel < 0) all = seg_all(g), n_sel = g->n_seg, sel = all;
	idx_sketch(&s, n_sel, sel, 1);
	KCALLOC(0, s.occ, n_threads);
	KCALLOC(0, s.occ_fz, n_threads);
	for (p = 0; p < s.n_pass; ++p) {
		s.b_off = p * s.b_step;
		kt_for(n_threads, worker_post, &s, s.b_step);
		idx_free_pass(&s, p);
	}
	idx_sketch_free(&s);
	free(all);
	occ_sum(n_threads, s.occ, &nf); // merge the per-thread histograms
	occ_sum(n_threads, s.occ_fz, &both);
	free(s.occ); free(s.occ_fz);
	idx_set_occ(gi, &nf, &both, fz);
	if (occ_nf) *occ_nf = nf;
	else free(nf.a);
	if (occ_both) *occ_both = both;
	else free(both.a);
	return gi;
}

mg_idx_t *mg_index_core(gfa_t *g, int k, int w, int b, int n_threads)
{
	return mg_index_core_sel(g, k, w, b, n_threads, -1, 0, 0, 0, 0, 0);
}

static void worker_upper(void *data, long i, int tid)
{
	seg_chunk_t *d = (seg_chunk_t*)data;
	gfa_seg_t *s = &d->g->seg[d->ck[i]>>32];
	int64_t j, st = (int64_t)(uint32_t)d->ck[i] * SEG_CHUNK, en = st + SEG_CHUNK < s->len? st + SEG_CHUNK : s->len;
	for (j = st; j < en; ++j)
		if (s->seq[j] >= 'a' && s->seq[j] <= 'z')
			s->seq[j] -= 32;
}

static void mg_index_upper(gfa_t *g, int n_threads)
{
	if (!g->is_upper) { // gfa_augment() only adds uppercase sequences, so this is needed once
		seg_chunk_t d;
		int32_t *all = seg_all(g);
		int64_t n_ck = seg_chunks(g, g->n_seg, all, &d.ck);
		d.g = g;
		kt_for(n_threads, worker_upper, &d, n_ck);
		free(d.ck); free(all);
		g->is_upper = 1;
	}
}

static mg_idx_t *mg_index_finish(mg_idx_t *gi, gfa_t *g, int n_threads, mg_mapopt_t *mo, const char *func)
{
	if (gi == 0) return 0;
	gi->n_seg = g->n_seg;
	if (mg_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] indexed the graph\n", func,
				realtime() - mg_realtime0, cputime() / (realtime() - mg_realtime0));
	if (mo) mg_opt_update(gi, mo, 0);
	return gi;
}

mg_idx_t *mg_index(gfa_t *g, const mg_idxopt_t *io, int n_threads, mg_mapopt_t *mo)
{
	mg_index_upper(g, n_threads);
	return mg_index_finish(mg_index_core_sel(g, io->k, io->w, io->bucket_bits, n_threads, -1, 0, 0, 0, 0, mg_idx_occ_cap(mo)), g, n_threads, mo, __func__);
}

/******************
 * Frozen indexing *
 ******************/

/*
 * Graph generation re-indexes the graph for every input file, though an input file only changes the
 * part of the graph it maps to.  In a --mgSplit construction with the whole reference, that is one
 * chromosome of the whole genome.  Graph generation only ever links two points of one chain, so every
 * connected component of the graph is left alone by the files that do not map to it.
 *
 * mg_frz_init() indexes, once, the components that hold nothing gfa_augment() made or split (no
 * gfa_seg_t::frz of -1) and no non-reference segment (rank > 0) from an earlier construction, numbering their segments 0.. in graph order and tagging each with frz = its
 * number+1.  gfa_augment() keeps a whole segment's tag and gives the pieces of a split one -1, and keeps
 * the segments in order, so mg_frz_update() finds each frozen segment's id now in one pass, and knows a
 * frozen segment was split when one is missing.  The ids can only shift up, in order, so it renumbers
 * the frozen index's hits in place, which keeps each minimizer's hits sorted.  mg_index_frz() then
 * indexes the segments that are not frozen.  A lookup takes a minimizer's hits from whichever index has
 * them, and merges the two lists in the rare case both do.
 *
 * The output is the same as re-indexing the whole graph: each minimizer's hits come out in the same
 * order (by position, as mg_idx_a2h() sorts them), and the occurrence histogram that sets occ_max1
 * counts each minimizer over both parts.
 *
 * The index of the other segments is kept from one input file to the next as well, and brought up to
 * date with what gfa_augment() did (see idx_update()): an input file splits a few hundred segments and
 * adds as many, while the segments not frozen hold a whole chromosome.  So is the reverse strand of
 * every segment that GWFA aligns to (gi->es).
 */
struct mg_frz_s {
	mg_idx_t *fi;  // the frozen segments, by their ids as of the last mg_frz_update()
	int32_t n;     // number of frozen segments
	int32_t *tab;  // frozen id -> segment id, as of the last mg_frz_update()
	mg_idx_t *gi;  // the index of the segments not frozen, as of the last mg_index_frz(); NULL if none yet
	mg64_v occ_nf, occ_both; // gi's histograms: see idx_set_occ()
};

static int32_t uf_find(int32_t *p, int32_t x)
{
	while (p[x] != x) p[x] = p[p[x]], x = p[x];
	return x;
}

mg_frz_t *mg_frz_init2(gfa_t *g, const mg_idxopt_t *io, int n_threads, const mg_mapopt_t *mo)
{
	mg_frz_t *fz;
	int32_t i, *par, n_comp = 0, n_comp_fz = 0;
	uint8_t *touched;
	int64_t t, len = 0;

	// connected components
	KMALLOC(0, par, g->n_seg);
	for (i = 0; i < g->n_seg; ++i) par[i] = i;
	for (t = 0; t < g->n_arc; ++t) {
		int32_t x = uf_find(par, (uint32_t)(g->arc[t].v_lv>>32)>>1), y = uf_find(par, g->arc[t].w>>1);
		if (x != y) par[x < y? y : x] = x < y? x : y;
	}
	KCALLOC(0, touched, g->n_seg);
	for (i = 0; i < g->n_seg; ++i) {
		if (g->seg[i].frz > 0) g->seg[i].frz = 0; // from an earlier frozen index
		// a component with non-reference segments was built by graph generation (an earlier batch of a construction),
		// and the input will most likely change it again: freezing it would only index it twice
		if (g->seg[i].frz < 0 || g->seg[i].rank > 0) touched[uf_find(par, i)] = 1;
	}

	// number the frozen segments in graph order
	KCALLOC(0, fz, 1);
	KMALLOC(0, fz->tab, g->n_seg);
	for (i = 0; i < g->n_seg; ++i) {
		int32_t c = uf_find(par, i);
		if (c == i) {
			++n_comp;
			if (!touched[c]) ++n_comp_fz;
		}
		if (touched[c]) continue;
		fz->tab[fz->n++] = i;
		g->seg[i].frz = fz->n;
		len += g->seg[i].len;
	}
	free(touched);
	free(par);

	if (fz->n > 0) {
		mg_index_upper(g, n_threads);
		fz->fi = mg_index_core_sel(g, io->k, io->w, io->bucket_bits, n_threads, fz->n, fz->tab, 0, 0, 0, mg_idx_occ_cap(mo));
		if (fz->fi == 0) {
			mg_frz_destroy(fz);
			return 0;
		}
	}
	if (mg_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] indexed %d of %d connected components (%d segments, %ld bp) once for all input files\n", __func__,
				realtime() - mg_realtime0, cputime() / (realtime() - mg_realtime0), n_comp_fz, n_comp, fz->n, (long)len);
	return fz;
}

mg_frz_t *mg_frz_init(gfa_t *g, const mg_idxopt_t *io, int n_threads)
{
	return mg_frz_init2(g, io, n_threads, 0);
}

typedef struct {
	mg_idx_bucket_t *B;
	const int32_t *remap;
} frz_remap_t;

static inline uint64_t frz_remap1(const int32_t *remap, uint64_t x)
{
	return (uint64_t)remap[x>>32] << 32 | (uint32_t)x;
}

static void worker_remap(void *data, long i, int tid)
{
	frz_remap_t *d = (frz_remap_t*)data;
	mg_idx_bucket_t *b = &d->B[i];
	idxhash_t *h = (idxhash_t*)b->h;
	int32_t j;
	khint_t k;
	for (j = 0; j < b->n; ++j)
		b->p[j] = frz_remap1(d->remap, b->p[j]);
	if (h == 0) return;
	for (k = 0; k < h->cap; ++k)
		if (mg_hidx_exist(h, k) && (mg_hidx_key(h, k)&1)) // a minimizer occurring once keeps its hit in the hash
			*mg_hidx_valp(h, k) = frz_remap1(d->remap, *mg_hidx_valp(h, k));
}

int mg_frz_update(mg_frz_t *fz, const gfa_t *g, int n_threads)
{
	int32_t i, k = 0, *tab, n_moved = 0;
	KMALLOC(0, tab, fz->n + 1);
	for (i = 0; i < g->n_seg; ++i) {
		int32_t f = g->seg[i].frz;
		if (f <= 0) continue;
		if (f - 1 != k) { // frozen segment k was split
			free(tab);
			return 0;
		}
		tab[k++] = i;
	}
	if (k != fz->n) {
		free(tab);
		return 0;
	}
	for (i = 0; i < fz->n; ++i)
		if (tab[i] != fz->tab[i]) ++n_moved;
	if (n_moved > 0) { // renumber the frozen index's hits
		frz_remap_t d;
		int32_t *remap;
		KMALLOC(0, remap, fz->tab[fz->n - 1] + 1);
		for (i = 0; i < fz->n; ++i) remap[fz->tab[i]] = tab[i];
		d.B = fz->fi->B, d.remap = remap;
		kt_for(n_threads, worker_remap, &d, 1L<<fz->fi->b);
		free(remap);
	}
	free(fz->tab);
	fz->tab = tab;
	return 1;
}

void mg_frz_destroy(mg_frz_t *fz)
{
	if (fz == 0) return;
	mg_idx_destroy(fz->fi);
	mg_idx_destroy(fz->gi);
	free(fz->occ_nf.a); free(fz->occ_both.a);
	free(fz->tab);
	free(fz);
}

/*
 * Bringing the index of the segments not frozen up to date.  gfa_augment() keeps the segments it leaves whole,
 * in order, and gives the pieces of those it splits, and the segments it adds, new ids; old2new[] says which.
 * Each hit on a whole segment is renumbered to its new id, which keeps a minimizer's hits in order; the hits on
 * a split segment are dropped; and the new segments are sketched, and their hits merged in.  The result is the
 * index mg_index_core_sel() would build of the new graph's segments not frozen: the same hits for each
 * minimizer, in the same order, and occ_nf and occ_both are updated for each minimizer whose count changes.
 */
typedef struct {
	idx_step_t s;            // s.gi, the index updated; s.fz, the frozen part; and the new segments' minimizers
	const int32_t *old2new;
	mg64_v *d_nf, *d_both;   // n_threads changes to occ_nf and occ_both, in two's complement
} idx_upd_t;

static int mg128_xy_cmp(const void *a_, const void *b_) // by minimizer, then by position
{
	const mg128_t *a = (const mg128_t*)a_, *b = (const mg128_t*)b_;
	if (a->x>>8 != b->x>>8) return a->x>>8 < b->x>>8? -1 : 1;
	return a->y < b->y? -1 : a->y > b->y? 1 : 0;
}

static inline void upd_occ(idx_upd_t *u, int tid, int32_t n0, int32_t n1, const mg_idx_bucket_t *fb, int suflen, uint64_t minier)
{
	int nf = 0;
	if (n0 == n1) return;
	if (fb) mg_idx_hget(fb->h, fb->p, suflen, minier, &nf);
	if (n0 > 0) occ_add(&u->d_nf[tid], n0 + nf, (uint64_t)-1);
	if (n1 > 0) occ_add(&u->d_nf[tid], n1 + nf, 1);
	if (nf > 0 && (n0 > 0) != (n1 > 0))
		occ_add(&u->d_both[tid], nf, n1 > 0? 1 : (uint64_t)-1);
}

static void worker_update(void *data, long i, int tid)
{
	idx_upd_t *u = (idx_upd_t*)data;
	idx_step_t *s = &u->s;
	mg_idx_bucket_t *b = &s->gi->B[i];
	const mg_idx_bucket_t *fb = s->fz? &s->fz->B[i] : 0;
	idxhash_t *h = (idxhash_t*)b->h;
	int bb = s->gi->b;
	size_t tot = 0, j, j0, n_grp = 0, n_fnd = 0, n_new = 0, n_del = 0, f;
	mg128_t *a = 0;
	uint64_t *fnd = 0, *del = 0, *np;
	int32_t *gst = 0, *nw = 0, q = 0;
	khint_t k;

	// the new segments' minimizers in this bucket, sorted
	tot = idx_gather(s, i, &a);
	if (tot == 0 && h == 0) return;
	if (tot > 0) {
		qsort(a, tot, sizeof(mg128_t), mg128_xy_cmp);
		// one group per minimizer: found in the hash (fnd: slot<<32 | group) or new (nw)
		KMALLOC(0, gst, tot + 1);
		KMALLOC(0, fnd, tot);
		KMALLOC(0, nw, tot);
		for (j0 = 0, j = 1; j <= tot; ++j) {
			if (j < tot && a[j].x>>8 == a[j0].x>>8) continue;
			gst[n_grp] = j0;
			k = h? mg_hidx_get(h, a[j0].x>>8>>bb<<1) : 0;
			if (h && k != h->cap) fnd[n_fnd++] = (uint64_t)k << 32 | n_grp;
			else nw[n_new++] = n_grp;
			++n_grp, j0 = j;
		}
		gst[n_grp] = tot;
		radix_sort_gfa64(fnd, fnd + n_fnd);
	}
	size_t np_cap = (size_t)b->n + 2 * tot + 1;
	KMALLOC(0, np, np_cap); // a single hit that gains new ones moves to the position array

	// every minimizer in the hash: its hits renumbered, without those on split segments, and merged with the new ones
	for (k = 0, f = 0; h && k < h->cap; ++k) {
		uint64_t key, val, *out = &np[q];
		const uint64_t *L;
		int32_t n0, n1 = 0, r = 0, x = 0, xe = 0;
		if (!mg_hidx_exist(h, k)) continue;
		key = mg_hidx_key(h, k), val = *mg_hidx_valp(h, k);
		if (key & 1) L = &val, n0 = 1;
		else L = &b->p[val>>32], n0 = (uint32_t)val;
		if (f < n_fnd && fnd[f]>>32 == k) {
			x = gst[(uint32_t)fnd[f]], xe = gst[(uint32_t)fnd[f] + 1];
			++f;
		}
		for (;;) {
			int32_t sid;
			while (r < n0 && u->old2new[L[r]>>32] < 0) ++r;
			if (r < n0) {
				uint64_t y;
				sid = u->old2new[L[r]>>32];
				y = (uint64_t)sid << 32 | (uint32_t)L[r];
				if (x < xe && a[x].y < y) out[n1++] = a[x++].y;
				else out[n1++] = y, ++r;
			} else if (x < xe) out[n1++] = a[x++].y;
			else break;
		}
		upd_occ(u, tid, n0, n1, fb, bb, (key>>1) << bb | i);
		if (n1 == 0) {
			if (del == 0) KMALLOC(0, del, h->count);
			del[n_del++] = key;
		} else if (n1 == 1) {
			mg_hidx_set_key(h, k, key | 1);
			*mg_hidx_valp(h, k) = out[0];
		} else {
			mg_hidx_set_key(h, k, key >> 1 << 1);
			*mg_hidx_valp(h, k) = (uint64_t)q << 32 | n1;
			q += n1;
		}
	}
	assert(f == n_fnd);
	for (j = 0; j < n_del; ++j) { // a deletion moves other keys, so they are found again
		k = mg_hidx_get(h, del[j]);
		assert(k != h->cap);
		mg_hidx_del(h, k);
	}

	// the minimizers only the new segments have
	if (n_new > 0 && h == 0) h = mg_hidx_init2(0, 2 * s->gi->k - bb <= 30), b->h = h;
	if (n_new > 0 && (uint64_t)h->count + n_new > h->limit) {
		uint64_t need = (uint64_t)h->count + n_new;
		uint64_t c = (need * 5 + 3) / 4;
		uint64_t g = (uint64_t)h->cap + (h->cap >> 2) + 8;
		if (c < g) c = g;
		if (c < 8) c = 8;
		if (c & 1) ++c;
		while ((c * 5) / 6 < need) c += 2;
		mg_hidx_resize(h, (uint32_t)c);
	}
	for (j = 0; j < n_new; ++j) {
		int32_t x = gst[nw[j]], n1 = gst[nw[j] + 1] - x, absent;
		uint64_t minier = a[x].x>>8;
		k = mg_hidx_put(h, minier>>bb<<1, &absent);
		assert(absent);
		if (n1 == 1) {
			mg_hidx_set_key(h, k, mg_hidx_key(h, k) | 1);
			*mg_hidx_valp(h, k) = a[x].y;
		} else {
			int32_t l;
			for (l = 0; l < n1; ++l) np[q + l] = a[x + l].y;
			*mg_hidx_valp(h, k) = (uint64_t)q << 32 | n1;
			q += n1;
		}
		upd_occ(u, tid, 0, n1, fb, bb, minier);
	}
	free(b->p);
	if (q == 0) free(np), np = 0;
	else if ((size_t)q < np_cap) KREALLOC(0, np, q);
	b->p = np, b->n = q;
	free(a); free(gst); free(fnd); free(nw); free(del);
}

static void idx_update(mg_frz_t *fz, gfa_t *g, const int32_t *old2new, int n_threads)
{
	mg_idx_t *gi = fz->gi;
	idx_upd_t u;
	uint8_t *old;
	int32_t i, j, n_new = 0, *new_seg;
	int t;

	KCALLOC(0, old, g->n_seg);
	for (j = 0; j < gi->n_seg; ++j)
		if (old2new[j] >= 0) old[old2new[j]] = 1;
	KMALLOC(0, new_seg, g->n_seg + 1);
	for (i = 0; i < (int32_t)g->n_seg; ++i)
		if (!old[i]) {
			assert(g->seg[i].frz <= 0);
			new_seg[n_new++] = i;
		}
	free(old);

	memset(&u, 0, sizeof(u));
	u.s.gi = gi, u.s.n_threads = n_threads, u.s.fz = fz->fi;
	u.old2new = old2new;
	idx_sketch(&u.s, n_new, new_seg, 0);
	KCALLOC(0, u.d_nf, n_threads);
	KCALLOC(0, u.d_both, n_threads);
	kt_for(n_threads, worker_update, &u, 1L<<gi->b);
	idx_sketch_free(&u.s);
	for (t = 0; t < n_threads; ++t) {
		size_t c;
		for (c = 0; c < u.d_nf[t].n; ++c)
			if (u.d_nf[t].a[c]) occ_add(&fz->occ_nf, c, u.d_nf[t].a[c]);
		for (c = 0; c < u.d_both[t].n; ++c)
			if (u.d_both[t].a[c]) occ_add(&fz->occ_both, c, u.d_both[t].a[c]);
		free(u.d_nf[t].a); free(u.d_both[t].a);
	}
	free(u.d_nf); free(u.d_both);
	idx_set_occ(gi, &fz->occ_nf, &fz->occ_both, fz->fi);
	free(new_seg);
}

mg_idx_t *mg_index_frz(gfa_t *g, const mg_idxopt_t *io, int n_threads, mg_mapopt_t *mo, mg_frz_t *fz, const int32_t *old2new)
{
	mg_idx_t *gi;
	mg_index_upper(g, n_threads);
	if (fz->gi && old2new) {
		idx_update(fz, g, old2new, n_threads);
		gi = fz->gi;
	} else {
		int32_t i, n_sel = 0, *sel;
		mg_idx_destroy(fz->gi);
		free(fz->occ_nf.a); free(fz->occ_both.a);
		fz->gi = 0;
		KMALLOC(0, sel, g->n_seg - fz->n + 1); // may be none: the first input file has changed nothing yet
		for (i = 0; i < g->n_seg; ++i)
			if (g->seg[i].frz <= 0) sel[n_sel++] = i;
		assert(n_sel == g->n_seg - fz->n);
		gi = mg_index_core_sel(g, io->k, io->w, io->bucket_bits, n_threads, n_sel, sel, fz->fi, &fz->occ_nf, &fz->occ_both, 0);
		free(sel);
		if (gi == 0) return 0;
		gi->fz = fz->fi;
		fz->gi = gi;
	}
	gi->n_seg = g->n_seg;
	if (mg_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] indexed the graph\n", __func__,
				realtime() - mg_realtime0, cputime() / (realtime() - mg_realtime0));
	if (mo) mg_opt_update(gi, mo, 0);
	return gi;
}

// merge a minimizer's hits in the frozen part, fr[], with its other hits, r[], in position order
void mg_idx_merge(const uint64_t *fr, int32_t n_fr, const uint64_t *r, int32_t n_r, uint64_t *out)
{
	int32_t i = 0, j = 0, k = 0;
	while (i < n_fr && j < n_r)
		out[k++] = fr[i] < r[j]? fr[i++] : r[j++];
	while (i < n_fr) out[k++] = fr[i++];
	while (j < n_r) out[k++] = r[j++];
}
