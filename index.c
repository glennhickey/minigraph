#include <string.h>
#include <assert.h>
#include <zlib.h>
#include "mgpriv.h"
#include "khashl.h"
#include "kthread.h"
#include "kvec-km.h"
#include "sys.h"
#include "kseq.h"
KSTREAM_INIT(gzFile, gzread, 65536)

#define idx_hash(a) ((a)>>1)
#define idx_eq(a, b) ((a)>>1 == (b)>>1)
KHASHL_MAP_INIT(KH_LOCAL, idxhash_t, mg_hidx, uint64_t, uint64_t, idx_hash, idx_eq)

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
	gfa_edseq_destroy(gi->n_seg, gi->es);
	mg_skipm_destroy(gi->sm);
	free(gi->occ.a);
	free(gi);
}

/****************
 * Index access *
 ****************/

const uint64_t *mg_idx_hget(const void *h_, const uint64_t *q, int suflen, uint64_t minier, int *n)
{
	khint_t k;
	const idxhash_t *h = (const idxhash_t*)h_;
	*n = 0;
	if (h == 0) return 0;
	k = mg_hidx_get(h, minier>>suflen<<1);
	if (k == kh_end(h)) return 0;
	if (kh_key(h, k)&1) { // special casing when there is only one k-mer
		*n = 1;
		return &kh_val(h, k);
	} else {
		*n = (uint32_t)kh_val(h, k);
		return &q[kh_val(h, k)>>32];
	}
}

void mg_idx_prefetch(const mg_idx_t *gi, uint64_t minier)
{
	const mg_idx_bucket_t *b = &gi->B[minier & ((1U<<gi->b) - 1)];
	const idxhash_t *h = (const idxhash_t*)b->h;
	khint_t i;
	if (h == 0 || h->keys == 0) return;
	i = __kh_h2b((khint_t)idx_hash(minier >> gi->b << 1), h->bits); // where mg_hidx_get() starts probing
	__builtin_prefetch(&h->used[i>>5]);
	__builtin_prefetch(&h->keys[i]);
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

void *mg_idx_a2h(void *km, int32_t n_a, mg128_t *a, int suflen, uint64_t **q_, int32_t *n_)
{
	int32_t N, n, n_keys;
	int32_t j, start_a, start_q;
	idxhash_t *h;
	uint64_t *q;

	*q_ = 0, *n_ = 0;
	if (n_a == 0) return 0;

	// sort by minimizer
	radix_sort_128x(a, a + n_a);

	// count and preallocate
	for (j = 1, n = 1, n_keys = 0, N = 0; j <= n_a; ++j) {
		if (j == n_a || a[j].x>>8 != a[j-1].x>>8) {
			++n_keys;
			if (n > 1) N += n;
			n = 1;
		} else ++n;
	}
	h = mg_hidx_init2(km);
	mg_hidx_resize(h, n_keys);
	KCALLOC(km, q, N);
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
				kh_key(h, itr) |= 1;
				kh_val(h, itr) = p->y;
			} else {
				int k;
				for (k = 0; k < n; ++k)
					q[start_q + k] = a[start_a + k].y;
				radix_sort_gfa64(&q[start_q], &q[start_q + n]); // sort by position; needed as in-place radix_sort_128x() is not stable
				kh_val(h, itr) = (uint64_t)start_q<<32 | n;
				start_q += n;
			}
			start_a = j, n = 1;
		} else ++n;
	}
	assert(N == start_q);
	return h;
}

/********************************
 * Reference intervals left out *
 ********************************/

/*
 * Graph generation can leave reference intervals, such as the satellite arrays of centromeres, out of
 * mapping (--ggs-skip).  A query then has no anchors in them: it is not chained or aligned through them,
 * and adds no event inside them, while it maps as before elsewhere.  The whole graph is still indexed, so
 * every minimizer keeps its occurrence count and the repeat threshold (occ_max1) is the one without
 * --ggs-skip; only the hits inside the intervals are dropped, after the threshold, when seeds are collected.
 * (Leaving them out of the index instead would make the copies of a repeat outside the intervals look rare:
 * skipping the core of an array but not its flanks gave the query's whole array anchors to the flanks.)
 * A hit on a reference (rank-0) segment is left out if the minimizer ends inside an interval.  A
 * non-reference segment is left out if the non-reference segments it is linked to through non-reference
 * segments only attach to the reference at bases inside intervals: the alleles of a bubble within an array,
 * but not those of one reaching past its ends.  An interval's name is a reference sequence's stable
 * name, or its last field after '#' or '|' (chr1 for CHM13#0#chr1).
 */

typedef struct {
	char *name;
	int32_t st, en;
} mg_skip1_t;

struct mg_skip_s {
	int32_t n;
	mg_skip1_t *a;
};

mg_skip_t *mg_skip_read(const char *fn)
{
	gzFile fp;
	kstream_t *ks;
	kstring_t s = {0,0,0};
	int dret, m = 0, lineno = 0, err = 0;
	mg_skip_t *sk;

	if ((fp = gzopen(fn, "r")) == 0) return 0;
	ks = ks_init(fp);
	KCALLOC(0, sk, 1);
	while (ks_getuntil(ks, KS_SEP_LINE, &s, &dret) >= 0) {
		char *p, *q, *name;
		long st, en, l_name;
		++lineno;
		if (s.l == 0 || s.s[0] == '#' || strncmp(s.s, "track", 5) == 0 || strncmp(s.s, "browser", 7) == 0) continue;
		for (p = s.s; *p && *p != '\t'; ++p) {}
		if (*p == 0) { err = 1; break; }
		*p++ = 0, name = s.s, l_name = p - s.s; // with the NUL
		st = strtol(p, &q, 10);
		if (q == p || *q != '\t') { err = 1; break; }
		p = q + 1;
		en = strtol(p, &q, 10);
		if (q == p || (*q != 0 && *q != '\t') || st < 0 || en > INT32_MAX || st > en) { err = 1; break; }
		if (st == en) continue;
		if (sk->n == m) {
			m = m? m<<1 : 16;
			KREALLOC(0, sk->a, m);
		}
		KMALLOC(0, sk->a[sk->n].name, l_name);
		memcpy(sk->a[sk->n].name, name, l_name);
		sk->a[sk->n].st = st, sk->a[sk->n++].en = en;
	}
	free(s.s);
	ks_destroy(ks);
	gzclose(fp);
	if (err) {
		if (mg_verbose >= 1)
			fprintf(stderr, "[E::%s] line %d of '%s' is not BED (name, start, end)\n", __func__, lineno, fn);
		mg_skip_destroy(sk);
		return 0;
	}
	return sk;
}

void mg_skip_destroy(mg_skip_t *sk)
{
	int32_t i;
	if (sk == 0) return;
	for (i = 0; i < sk->n; ++i) free(sk->a[i].name);
	free(sk->a);
	free(sk);
}

static int32_t uf_find(int32_t *p, int32_t x);

void mg_skipm_destroy(mg_skipm_t *sm)
{
	int32_t i;
	if (sm == 0) return;
	for (i = 0; i < sm->n_sseq; ++i) free(sm->iv[i]);
	free(sm->iv); free(sm->n_iv); free(sm->mark); free(sm);
}

mg_skipm_t *mg_skipm_init(const gfa_t *g, const mg_skip_t *sk)
{
	mg_skipm_t *sm;
	int32_t i, j, n_seg1 = 0, n_cut = 0, n_seg2 = 0, n_used = 0, *par;
	int64_t t, len1 = 0, len2 = 0;
	uint8_t *att, *used;

	KCALLOC(0, sm, 1);
	sm->n_sseq = g->n_sseq;
	KCALLOC(0, sm->mark, g->n_seg);
	KCALLOC(0, sm->n_iv, g->n_sseq);
	KCALLOC(0, sm->iv, g->n_sseq);
	KCALLOC(0, used, sk->n);
	for (i = 0; i < (int32_t)g->n_sseq; ++i) { // the intervals on each reference sequence
		const char *name = g->sseq[i].name, *base = name, *p;
		int32_t n = 0, k;
		uint64_t *a;
		if (g->sseq[i].rank != 0) continue;
		for (p = name; *p; ++p)
			if (*p == '#' || *p == '|') base = p + 1;
		KMALLOC(0, a, sk->n + 1);
		for (j = 0; j < sk->n; ++j)
			if (strcmp(sk->a[j].name, name) == 0 || strcmp(sk->a[j].name, base) == 0)
				a[n++] = (uint64_t)sk->a[j].st<<32 | sk->a[j].en, used[j] = 1;
		radix_sort_gfa64(a, a + n);
		for (j = 1, k = 0; j < n; ++j) { // merge overlapping and adjacent intervals
			if (a[j]>>32 <= (uint32_t)a[k]) {
				if ((uint32_t)a[j] > (uint32_t)a[k]) a[k] = a[k]>>32<<32 | (uint32_t)a[j];
			} else a[++k] = a[j];
		}
		sm->n_iv[i] = n? k + 1 : 0, sm->iv[i] = a;
	}
	for (j = 0; j < sk->n; ++j) n_used += used[j];
	free(used);

	for (i = 0; i < (int32_t)g->n_seg; ++i) { // reference segments: all inside an interval, or cut by one
		const gfa_seg_t *s = &g->seg[i];
		const uint64_t *a;
		int32_t k, n;
		if (s->rank != 0 || s->snid < 0 || sm->n_iv[s->snid] == 0) continue;
		a = sm->iv[s->snid], n = sm->n_iv[s->snid];
		k = mg_skipm_first(a, n, s->soff);
		if (k == n || (int64_t)(a[k]>>32) >= (int64_t)s->soff + s->len) continue;
		if ((int64_t)(a[k]>>32) <= s->soff && (int64_t)(uint32_t)a[k] >= (int64_t)s->soff + s->len)
			sm->mark[i] = 1, ++n_seg1, len1 += s->len;
		else sm->mark[i] = 2, ++n_cut;
	}

	// non-reference segments, by the groups linked through non-reference segments: bit 1 of att[] if a group
	// attaches to the reference, bit 2 if at a position outside every interval. A link attaches at the base of
	// the reference segment next to it, so an allele inside an array is left out even if a segment it attaches to
	// reaches past the array's end.
	KMALLOC(0, par, g->n_seg);
	KCALLOC(0, att, g->n_seg);
	for (i = 0; i < (int32_t)g->n_seg; ++i) par[i] = i;
	for (t = 0; t < (int64_t)g->n_arc; ++t) {
		int32_t x = gfa_arc_head(g->arc[t])>>1, y = gfa_arc_tail(g->arc[t])>>1;
		if (g->arc[t].del || g->seg[x].rank == 0 || g->seg[y].rank == 0) continue;
		x = uf_find(par, x), y = uf_find(par, y);
		if (x != y) par[x < y? y : x] = x < y? x : y;
	}
	for (t = 0; t < (int64_t)g->n_arc; ++t) {
		uint32_t v = gfa_arc_head(g->arc[t]), w = gfa_arc_tail(g->arc[t]);
		int32_t x = v>>1, y = w>>1, pos, in = 0;
		const gfa_seg_t *s;
		if (g->arc[t].del || (g->seg[x].rank == 0) == (g->seg[y].rank == 0)) continue;
		if (g->seg[x].rank == 0) s = &g->seg[x], pos = (v&1)? s->soff : s->soff + s->len - 1, x = y; // leaves the reference at v's end
		else s = &g->seg[y], pos = (w&1)? s->soff + s->len - 1 : s->soff; // enters the reference at w's start
		if (s->snid >= 0 && sm->n_iv[s->snid] > 0) {
			const uint64_t *a = sm->iv[s->snid];
			int32_t k = mg_skipm_first(a, sm->n_iv[s->snid], pos);
			in = k < sm->n_iv[s->snid] && (int32_t)(a[k]>>32) <= pos;
		}
		att[uf_find(par, x)] |= in? 1 : 3; // x is now the non-reference segment
	}
	for (i = 0; i < (int32_t)g->n_seg; ++i)
		if (g->seg[i].rank != 0 && att[uf_find(par, i)] == 1)
			sm->mark[i] = 1, ++n_seg2, len2 += g->seg[i].len;
	free(att); free(par);
	if (mg_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] %d of %d skip intervals on the reference: leaving out %d reference segments (%ld bp) and %d others (%ld bp), and cutting %d\n",
				__func__, realtime() - mg_realtime0, cputime() / (realtime() - mg_realtime0), n_used, sk->n, n_seg1, (long)len1, n_seg2, (long)len2, n_cut);
	return sm;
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
	gfa_edseq_t *es;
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

typedef struct {
	mg_idx_t *gi;
	int n_threads;
	const int32_t *sel;
	int64_t n_ck;
	idx_chunk_t *ck;    // the chunks of sequence to sketch, one per task
	const mg_idx_t *fz; // the frozen part, whose counts occ includes
	mg128_v *buf;       // 2*n_threads scratch arrays for mg_sketch_part()
	mg128_t **ca;       // n_ck arrays: chunk c's minimizers, grouped by bucket
	uint32_t *co;       // chunk c's minimizers in bucket i are ca[c][co[c*(2^b+1)+i] .. co[c*(2^b+1)+i+1]), while sketching
	uint32_t *cb;       // then the same, by bucket: ca[c][cb[i*n_ck+c] .. cb[(i+1)*n_ck+c])
	mg64_v *occ;        // n_threads occurrence histograms
	mg64_v *occ_fz;     // n_threads histograms of the frozen counts that occ moves up, for the minimizers in both parts
} idx_step_t;

// Each chunk's minimizers go into one array of their own, grouped by bucket; growing an array per bucket and thread
// instead takes many times longer, all threads together, than the sketching.
static void worker_sketch(void *data, long i, int tid)
{
	idx_step_t *s = (idx_step_t*)data;
	const idx_chunk_t *c = &s->ck[i];
	mg128_v *a = &s->buf[tid<<1];
	uint32_t j, nb = 1U << s->gi->b, mask = nb - 1, *co = &s->co[(size_t)i * (nb + 1)];
	size_t l;
	mg128_t *ca;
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
	KMALLOC(0, ca, a->n);
	for (l = 0; l < a->n; ++l) { // co[b] is the next place for bucket b
		uint32_t b = a->a[l].x>>8 & mask;
		ca[co[b]++] = a->a[l];
	}
	for (j = nb; j > 0; --j) co[j] = co[j - 1]; // back to bucket starts
	co[0] = 0;
	s->ca[i] = ca;
}

#define IDX_TR_BLK 64

static void worker_transpose(void *data, long i, int tid) // co to cb, for buckets [i*IDX_TR_BLK, (i+1)*IDX_TR_BLK)
{
	idx_step_t *s = (idx_step_t*)data;
	size_t nb1 = (1U << s->gi->b) + 1, b, b0 = (size_t)i * IDX_TR_BLK, b1 = b0 + IDX_TR_BLK < nb1? b0 + IDX_TR_BLK : nb1;
	int64_t c;
	for (c = 0; c < s->n_ck; ++c)
		for (b = b0; b < b1; ++b)
			s->cb[b * s->n_ck + c] = s->co[c * nb1 + b];
}

// Bucket i's minimizers, from all chunks; returns their number, and the array in *a_ (NULL if none)
static size_t idx_gather(const idx_step_t *s, long i, mg128_t **a_)
{
	size_t tot = 0, n;
	const uint32_t *st = &s->cb[(size_t)i * s->n_ck], *en = st + s->n_ck;
	int64_t c;
	mg128_t *a = 0;
	for (c = 0; c < s->n_ck; ++c)
		tot += en[c] - st[c];
	if (tot > 0) {
		KMALLOC(0, a, tot);
		for (c = 0, tot = 0; c < s->n_ck; ++c) {
			if ((n = en[c] - st[c]) > 0) memcpy(&a[tot], &s->ca[c][st[c]], n * sizeof(mg128_t));
			tot += n;
		}
	}
	*a_ = a;
	return tot;
}

static void worker_free_chunk(void *data, long i, int tid)
{
	idx_step_t *s = (idx_step_t*)data;
	free(s->ca[i]);
}

static void idx_sketch_free(idx_step_t *s) // after idx_gather() of every bucket
{
	kt_for(s->n_threads, worker_free_chunk, s, s->n_ck);
	free(s->ca); free(s->cb); free(s->ck);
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

static void worker_post(void *data, long i, int tid)
{
	idx_step_t *s = (idx_step_t*)data;
	mg_idx_bucket_t *b = &s->gi->B[i];
	mg64_v *occ = &s->occ[tid];
	const mg_idx_bucket_t *fb = s->fz? &s->fz->B[i] : 0;
	size_t j, n;
	b->a.n = b->a.m = idx_gather(s, i, &b->a.a);
	if (b->a.n == 0) return;
	b->h = (idxhash_t*)mg_idx_a2h(0, b->a.n, b->a.a, s->gi->b, &b->p, &b->n);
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
static void idx_sketch(idx_step_t *s, int32_t n_sel, const int32_t *sel)
{
	int i;
	size_t nb1 = (1U << s->gi->b) + 1;
	s->sel = sel;
	s->n_ck = idx_chunks(s->gi->g, n_sel, sel, s->gi->k & 1, &s->ck);
	KCALLOC(0, s->ca, s->n_ck + 1);
	KCALLOC(0, s->co, s->n_ck * nb1 + 1);
	KCALLOC(0, s->buf, 2 * s->n_threads);
	kt_for(s->n_threads, worker_sketch, s, s->n_ck);
	for (i = 0; i < 2 * s->n_threads; ++i) free(s->buf[i].a);
	free(s->buf);
	KMALLOC(0, s->cb, s->n_ck * nb1 + 1);
	kt_for(s->n_threads, worker_transpose, s, (nb1 + IDX_TR_BLK - 1) / IDX_TR_BLK);
	free(s->co);
	s->co = 0;
}

// index n_sel segments, sel[] (all segments if n_sel < 0).  With fz, occ counts each minimizer over both indices.
// occ_nf and occ_both, if not NULL, get the histograms idx_set_occ() makes occ from.
static mg_idx_t *mg_index_core_sel(gfa_t *g, int k, int w, int b, int n_threads, int32_t n_sel, const int32_t *sel, const mg_idx_t *fz,
								   mg64_v *occ_nf, mg64_v *occ_both)
{
	mg_idx_t *gi;
	idx_step_t s;
	mg64_v nf = {0,0,0}, both = {0,0,0};
	int32_t *all = 0;

	if (mg_gfa_overlap(g)) {
		if (mg_verbose >= 1)
			fprintf(stderr, "[E::%s] minigraph doesn't work with graphs containing overlapping segments\n", __func__);
		return 0;
	}
	gi = mg_idx_init(k, w, b);
	gi->g = g;
	assert(fz == 0 || fz->b == gi->b);

	if (n_threads < 1) n_threads = 1;
	s.gi = gi, s.n_threads = n_threads, s.fz = fz;
	if (n_sel < 0) all = seg_all(g), n_sel = g->n_seg, sel = all;
	idx_sketch(&s, n_sel, sel);
	KCALLOC(0, s.occ, n_threads);
	KCALLOC(0, s.occ_fz, n_threads);
	kt_for(n_threads, worker_post, &s, 1<<gi->b);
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
	return mg_index_core_sel(g, k, w, b, n_threads, -1, 0, 0, 0, 0);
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

static void worker_revcomp(void *data, long i, int tid)
{
	seg_chunk_t *d = (seg_chunk_t*)data;
	int32_t sid = d->ck[i]>>32;
	const gfa_seg_t *s = &d->g->seg[sid];
	char *t = (char*)d->es[sid<<1|1].seq;
	int64_t j, st = (int64_t)(uint32_t)d->ck[i] * SEG_CHUNK, en = st + SEG_CHUNK < s->len? st + SEG_CHUNK : s->len;
	for (j = st; j < en; ++j)
		t[s->len - j - 1] = gfa_comp_table[(uint8_t)s->seq[j]];
}

// es[] of segments seg[0..n), as gfa_edseq_init() makes them: the forward strand is the segment's own sequence
static void edseq_fill(const gfa_t *g, gfa_edseq_t *es, int32_t n, const int32_t *seg, int n_threads)
{
	seg_chunk_t d;
	int64_t n_ck;
	int32_t i;
	for (i = 0; i < n; ++i) {
		const gfa_seg_t *s = &g->seg[seg[i]];
		char *t;
		KMALLOC(0, t, s->len + 1);
		t[s->len] = 0;
		es[seg[i]<<1].seq = s->seq, es[seg[i]<<1|1].seq = t;
		es[seg[i]<<1].len = es[seg[i]<<1|1].len = s->len;
	}
	n_ck = seg_chunks(g, n, seg, &d.ck);
	d.g = (gfa_t*)g, d.es = es;
	kt_for(n_threads, worker_revcomp, &d, n_ck);
	free(d.ck);
}

static gfa_edseq_t *mg_edseq_init(const gfa_t *g, int n_threads) // what gfa_edseq_init() returns, freed by gfa_edseq_destroy()
{
	gfa_edseq_t *es;
	int32_t *all = seg_all(g);
	KMALLOC(0, es, gfa_n_vtx(g));
	edseq_fill(g, es, g->n_seg, all, n_threads);
	free(all);
	return es;
}

static mg_idx_t *mg_index_finish(mg_idx_t *gi, gfa_t *g, const mg_idxopt_t *io, int n_threads, mg_mapopt_t *mo, const char *func)
{
	if (gi == 0) return 0;
	if (io->skip) gi->sm = mg_skipm_init(g, io->skip);
	gi->es = mg_edseq_init(gi->g, n_threads);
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
	return mg_index_finish(mg_index_core_sel(g, io->k, io->w, io->bucket_bits, n_threads, -1, 0, 0, 0, 0), g, io, n_threads, mo, __func__);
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

mg_frz_t *mg_frz_init(gfa_t *g, const mg_idxopt_t *io, int n_threads)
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
		fz->fi = mg_index_core_sel(g, io->k, io->w, io->bucket_bits, n_threads, fz->n, fz->tab, 0, 0, 0);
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
	for (k = 0; k < kh_end(h); ++k)
		if (kh_exist(h, k) && (kh_key(h, k)&1)) // a minimizer occurring once keeps its hit in the hash
			kh_val(h, k) = frz_remap1(d->remap, kh_val(h, k));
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
			if (h && k != kh_end(h)) fnd[n_fnd++] = (uint64_t)k << 32 | n_grp;
			else nw[n_new++] = n_grp;
			++n_grp, j0 = j;
		}
		gst[n_grp] = tot;
		radix_sort_gfa64(fnd, fnd + n_fnd);
	}
	KMALLOC(0, np, b->n + 2 * tot + 1); // a single hit that gains new ones moves to the position array

	// every minimizer in the hash: its hits renumbered, without those on split segments, and merged with the new ones
	for (k = 0, f = 0; h && k < kh_end(h); ++k) {
		uint64_t key, val, *out = &np[q];
		const uint64_t *L;
		int32_t n0, n1 = 0, r = 0, x = 0, xe = 0;
		if (!kh_exist(h, k)) continue;
		key = kh_key(h, k), val = kh_val(h, k);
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
			if (del == 0) KMALLOC(0, del, kh_size(h));
			del[n_del++] = key;
		} else if (n1 == 1) {
			kh_key(h, k) = key | 1, kh_val(h, k) = out[0];
		} else {
			kh_key(h, k) = key >> 1 << 1, kh_val(h, k) = (uint64_t)q << 32 | n1;
			q += n1;
		}
	}
	assert(f == n_fnd);
	for (j = 0; j < n_del; ++j) { // a deletion moves other keys, so they are found again
		k = mg_hidx_get(h, del[j]);
		assert(k != kh_end(h));
		mg_hidx_del(h, k);
	}

	// the minimizers only the new segments have
	if (n_new > 0 && h == 0) h = mg_hidx_init2(0), b->h = h;
	for (j = 0; j < n_new; ++j) {
		int32_t x = gst[nw[j]], n1 = gst[nw[j] + 1] - x, absent;
		uint64_t minier = a[x].x>>8;
		k = mg_hidx_put(h, minier>>bb<<1, &absent);
		assert(absent);
		if (n1 == 1) {
			kh_key(h, k) |= 1, kh_val(h, k) = a[x].y;
		} else {
			int32_t l;
			for (l = 0; l < n1; ++l) np[q + l] = a[x + l].y;
			kh_val(h, k) = (uint64_t)q << 32 | n1;
			q += n1;
		}
		upd_occ(u, tid, 0, n1, fb, bb, minier);
	}
	free(b->p);
	if (q == 0) free(np), np = 0;
	b->p = np, b->n = q;
	free(a); free(gst); free(fnd); free(nw); free(del);
}

static void edseq_update(mg_idx_t *gi, const gfa_t *g, const int32_t *old2new, int32_t n_new, const int32_t *new_seg, int n_threads)
{
	gfa_edseq_t *es;
	int32_t j;
	KMALLOC(0, es, gfa_n_vtx(g));
	for (j = 0; j < gi->n_seg; ++j) {
		int32_t i = old2new[j];
		if (i >= 0) {
			es[i<<1] = gi->es[j<<1], es[i<<1|1] = gi->es[j<<1|1];
			assert(es[i<<1].seq == g->seg[i].seq); // gfa_augment() hands a whole segment's sequence over
		} else free((char*)gi->es[j<<1|1].seq);
	}
	free(gi->es);
	edseq_fill(g, es, n_new, new_seg, n_threads);
	gi->es = es;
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
	idx_sketch(&u.s, n_new, new_seg);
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
	edseq_update(gi, g, old2new, n_new, new_seg, n_threads);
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
		gi = mg_index_core_sel(g, io->k, io->w, io->bucket_bits, n_threads, n_sel, sel, fz->fi, &fz->occ_nf, &fz->occ_both);
		free(sel);
		if (gi == 0) return 0;
		gi->fz = fz->fi;
		gi->es = mg_edseq_init(g, n_threads);
		fz->gi = gi;
	}
	mg_skipm_destroy(gi->sm);
	gi->sm = io->skip? mg_skipm_init(g, io->skip) : 0;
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
