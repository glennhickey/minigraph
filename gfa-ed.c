#include <assert.h>
#include <string.h>
#include <stdio.h>
#include "gfa-priv.h"
#include "kalloc.h"
#include "ksort.h"
#include "khashl.h" // make it compatible with kalloc
#include "kvec-km.h"
#include "kthread.h"

int gfa_ed_dbg = 0;

/***************
 * Preparation *
 ***************/

void gfa_edopt_init(gfa_edopt_t *opt)
{
	memset(opt, 0, sizeof(gfa_edopt_t));
	opt->bw_dyn = opt->max_lag = opt->s_term = -1;
	opt->max_chk = 1000;
}

typedef struct {
	const gfa_t *g;
	gfa_edseq_t *es;
} edseq_aux_t;

static void worker_edseq(void *data, long i, int tid)
{
	edseq_aux_t *d = (edseq_aux_t*)data;
	const gfa_seg_t *s = &d->g->seg[i];
	gfa_edseq_t *es = d->es;
	char *t;
	int32_t j;
	GFA_MALLOC(t, s->len + 1);
	for (j = 0; j < s->len; ++j)
		t[s->len - j - 1] = gfa_comp_table[(uint8_t)s->seq[j]];
	t[s->len] = 0;
	es[i<<1].seq = (char*)s->seq;
	es[i<<1|1].seq = t;
	es[i<<1].len = es[i<<1|1].len = s->len;
}

gfa_edseq_t *gfa_edseq_init(const gfa_t *g, int n_threads)
{
	edseq_aux_t d;
	d.g = g;
	GFA_MALLOC(d.es, gfa_n_vtx(g));
	kt_for(n_threads, worker_edseq, &d, g->n_seg);
	return d.es;
}

void gfa_edseq_destroy(int32_t n_seg, gfa_edseq_t *es)
{
	int32_t i;
	for (i = 0; i < n_seg; ++i)
		free((char*)es[i<<1|1].seq);
	free(es);
}

/*****************
 * Edit distance *
 *****************/

#define GWF_DIAG_SHIFT 0x40000000

static inline uint64_t gwf_gen_vd(uint32_t v, int32_t d)
{
	return (uint64_t)v<<32 | (GWF_DIAG_SHIFT + d);
}

/*
 * Diagonal interval
 */
typedef struct {
	uint64_t vd0, vd1;
} gwf_intv_t;

typedef kvec_t(gwf_intv_t) gwf_intv_v;

static int gwf_intv_is_sorted(int32_t n_a, const gwf_intv_t *a)
{
	int32_t i;
	for (i = 1; i < n_a; ++i)
		if (a[i-1].vd0 > a[i].vd0) break;
	return (i == n_a);
}

// merge overlapping intervals; input must be sorted
static size_t gwf_intv_merge_adj(size_t n, gwf_intv_t *a)
{
	size_t i, k;
	uint64_t st, en;
	if (n == 0) return 0;
	st = a[0].vd0, en = a[0].vd1;
	for (i = 1, k = 0; i < n; ++i) {
		if (a[i].vd0 > en) {
			a[k].vd0 = st, a[k++].vd1 = en;
			st = a[i].vd0, en = a[i].vd1;
		} else en = en > a[i].vd1? en : a[i].vd1;
	}
	a[k].vd0 = st, a[k++].vd1 = en;
	return k;
}

// merge two sorted interval lists
static size_t gwf_intv_merge2(gwf_intv_t *a, size_t n_b, const gwf_intv_t *b, size_t n_c, const gwf_intv_t *c)
{
	size_t i = 0, j = 0, k = 0;
	while (i < n_b && j < n_c) {
		if (b[i].vd0 <= c[j].vd0)
			a[k++] = b[i++];
		else a[k++] = c[j++];
	}
	while (i < n_b) a[k++] = b[i++];
	while (j < n_c) a[k++] = c[j++];
	return gwf_intv_merge_adj(k, a);
}

/*
 * Diagonal
 */
#ifndef GWF_DIAG_PACKED
#define GWF_DIAG_PACKED
#endif
typedef struct { // a diagonal
	uint64_t vd; // higher 32 bits: vertex ID; lower 32 bits: diagonal+0x4000000
	int32_t k;
	uint32_t xo; // higher 31 bits: anti diagonal; lower 1 bit: out-of-order or not
	int32_t t;
} GWF_DIAG_PACKED gwf_diag_t;

typedef kvec_t(gwf_diag_t) gwf_diag_v;

#define ed_key(x) ((x).vd)
KRADIX_SORT_INIT(gwf_ed, gwf_diag_t, ed_key, 8) // not called: the sort whose permutation gwf_rsort() gives (see below)

// push (v,d,k) to the end of the queue
static inline void gwf_diag_push(void *km, gwf_diag_v *a, uint32_t v, int32_t d, int32_t k, uint32_t x, uint32_t ooo, int32_t t)
{
	gwf_diag_t *p;
	kv_pushp(gwf_diag_t, km, *a, &p);
	p->vd = gwf_gen_vd(v, d), p->k = k, p->xo = x<<1|ooo, p->t = t;
}

// determine the wavefront on diagonal (v,d)
static inline int32_t gwf_diag_update(gwf_diag_t *p, uint32_t v, int32_t d, int32_t k, uint32_t x, uint32_t ooo, int32_t t)
{
	uint64_t vd = gwf_gen_vd(v, d);
	if (p->vd == vd) {
		p->xo = p->k > k? p->xo : x<<1|ooo;
		p->t  = p->k > k? p->t : t;
		p->k  = p->k > k? p->k : k;
		return 0;
	}
	return 1;
}

static int gwf_diag_is_sorted(int32_t n_a, const gwf_diag_t *a)
{
	int32_t i;
	for (i = 1; i < n_a; ++i)
		if (a[i-1].vd > a[i].vd) break;
	return (i == n_a);
}

/*
 * Deduplication of the next wavefront B[]: sort B[] by vd, keep, for each vd, the first diagonal in that order with the
 * largest k, and drop the diagonals in a forbidden interval. The diagonals of B[] without the out-of-order bit are sorted
 * already; the others are sorted by radix_sort_gwf_ed() and merged in, the sorted ones first among equal vd. Which of
 * several diagonals with the same vd and k is kept depends on that order, as the kept one's anti-diagonal and traceback
 * matter, so this code keeps the order exactly: the same partition, the same (unstable) radix sort on the out-of-order
 * diagonals in the same input order, and the same merge. It only does the merge, the dedup and the forbidden-interval
 * filter in one pass into a separate output buffer, instead of copying everything twice and making three passes.
 */

/*
 * radix_sort_gwf_ed() (ksort.h's in-place MSD radix sort, 8 bits per level, insertion sort below RS_MIN_SIZE) gives
 * diagonals with the same vd an order that depends on the algorithm, and that order matters (see above). gwf_rsort()
 * gives the same permutation in less time, by leaving out two kinds of work that do not move anything:
 *  - a level at which every key in the range has the same byte: all elements are counted into one bucket, the cycle
 *    walk leaves each in place, and the one bucket, larger than RS_MIN_SIZE as the range was, is sorted at the next level;
 *  - an input that is sorted already: at every level each element is in its bucket's place, so nothing moves, and the
 *    insertion sorts find nothing out of order.
 */
static void gwf_rs_insertsort(gwf_diag_t *beg, gwf_diag_t *end) // = rs_insertsort_gwf_ed()
{
	gwf_diag_t *i;
	for (i = beg + 1; i < end; ++i)
		if (i->vd < (i - 1)->vd) {
			gwf_diag_t *j, tmp = *i;
			for (j = i; j > beg && tmp.vd < (j - 1)->vd; --j)
				*j = *(j - 1);
			*j = tmp;
		}
}

static void gwf_rs_sort(gwf_diag_t *beg, gwf_diag_t *end, int s) // = rs_sort_gwf_ed(beg, end, RS_MAX_BITS, s), RS_MAX_BITS == 8
{
	rsbucket_gwf_ed_t *k, b[256], *be = b + 256;
	gwf_diag_t *i;
	assert(RS_MAX_BITS == 8);
	for (;;) { // over the levels at which all keys have the same byte
		int32_t c[256];
		memset(c, 0, sizeof(c));
		for (i = beg; i != end; ++i) ++c[i->vd>>s&0xff];
		if (c[beg->vd>>s&0xff] != end - beg) { // more than one bucket
			b[0].b = beg, b[0].e = beg + c[0];
			for (k = b + 1; k != be; ++k)
				k->b = (k-1)->e, k->e = k->b + c[k - b];
			break;
		}
		if (s == 0) return;
		s -= 8;
	}
	for (k = b; k != be;) { // the cycle walk, as in rs_sort_gwf_ed()
		if (k->b != k->e) {
			rsbucket_gwf_ed_t *l;
			if ((l = b + (k->b->vd>>s&0xff)) != k) {
				gwf_diag_t tmp = *k->b, swap;
				do {
					swap = tmp; tmp = *l->b; *l->b++ = swap;
					l = b + (tmp.vd>>s&0xff);
				} while (l != k);
				*k->b++ = tmp;
			} else ++k->b;
		} else ++k;
	}
	for (b->b = beg, k = b + 1; k != be; ++k) k->b = (k-1)->e;
	if (s) {
		s -= 8;
		for (k = b; k != be; ++k)
			if (k->e - k->b > RS_MIN_SIZE) gwf_rs_sort(k->b, k->e, s);
			else if (k->e - k->b > 1) gwf_rs_insertsort(k->b, k->e);
	}
}

/*
 * The same sort once more, on 8-byte words: the bytes of vd that are not the same in all keys, packed into the top
 * 8*nb bits, and the index of the diagonal below them. The constant bytes are levels that move nothing, as above; the
 * levels end with the last key byte, so the index never takes part (diagonals with equal keys end up in the order the
 * walks put them in, as with the full keys), and the insertion sort compares the key bits only.
 */
typedef kvec_t(uint64_t) gwf_u64_v;

static void gwf_rs8_insertsort(uint64_t *beg, uint64_t *end, int sh)
{
	uint64_t *i;
	for (i = beg + 1; i < end; ++i)
		if (*i>>sh < *(i - 1)>>sh) {
			uint64_t *j, tmp = *i;
			for (j = i; j > beg && tmp>>sh < *(j - 1)>>sh; --j)
				*j = *(j - 1);
			*j = tmp;
		}
}

typedef struct { uint64_t *b, *e; } gwf_rs8_bucket_t;

// One level of the sort: skip the levels at which all keys in [beg,end) have the same byte, then partition by the byte at
// the first level s' that varies into b[mn..mx] and return s'; return -1 if none from s down to sh varies. The buckets
// outside [mn,mx], the smallest and largest byte at that level, are empty, so the loops leave them out.
static inline int gwf_rs8_part(uint64_t *beg, uint64_t *end, int s, int sh, gwf_rs8_bucket_t *b, int32_t *mn_, int32_t *mx_)
{
	gwf_rs8_bucket_t *k, *be;
	uint64_t *i;
	int32_t mn, mx;
	for (;;) { // skip the levels at which all keys in the range have the same byte
		int32_t c[256], x;
		memset(c, 0, sizeof(c));
		mn = 255, mx = 0;
		for (i = beg; i != end; ++i) {
			x = *i>>s&0xff, ++c[x];
			mn = mn < x? mn : x, mx = mx > x? mx : x;
		}
		if (mn != mx) {
			b[mn].b = beg, b[mn].e = beg + c[mn];
			for (k = b + mn + 1; k <= b + mx; ++k)
				k->b = (k-1)->e, k->e = k->b + c[k - b];
			break;
		}
		if (s == sh) return -1;
		s -= 8;
	}
	be = b + mx + 1;
	for (k = b + mn; k != be;) {
		if (k->b != k->e) {
			gwf_rs8_bucket_t *l;
			if ((l = b + (*k->b>>s&0xff)) != k) {
				uint64_t tmp = *k->b, swap;
				do {
					swap = tmp; tmp = *l->b; *l->b++ = swap;
					l = b + (tmp>>s&0xff);
				} while (l != k);
				*k->b++ = tmp;
			} else ++k->b;
		} else ++k;
	}
	for (b[mn].b = beg, k = b + mn + 1; k != be; ++k) k->b = (k-1)->e;
	*mn_ = mn, *mx_ = mx;
	return s;
}

static void gwf_rs8_sort(uint64_t *beg, uint64_t *end, int s, int sh) // levels s, s-8, ..., sh
{
	gwf_rs8_bucket_t *k, b[256];
	int32_t mn = 0, mx = -1; // set by gwf_rs8_part() when it returns s >= 0
	s = gwf_rs8_part(beg, end, s, sh, b, &mn, &mx);
	if (s > sh) { // below the last key byte, all keys in a bucket are equal: nothing would move
		s -= 8;
		for (k = b + mn; k <= b + mx; ++k)
			if (k->e - k->b > RS_MIN_SIZE) gwf_rs8_sort(k->b, k->e, s, sh);
			else if (k->e - k->b > 1) gwf_rs8_insertsort(k->b, k->e, sh);
	}
}

// the bytes of vd that vary (diff: their bits) from the most significant: their number, positions and the shift of the key
static inline int32_t gwf_rs8_layout(uint64_t diff, int32_t pos[8], int32_t *sh)
{
	int32_t i, nb;
	for (i = 7, nb = 0; i >= 0; --i)
		if (diff>>(i*8)&0xff) pos[nb++] = i;
	*sh = 64 - 8 * nb;
	return nb;
}

// sort c[0..n) as radix_sort_gwf_ed() would; returns c or, if the packed sort was used, tmp->a holding the result
static gwf_diag_t *gwf_rsort(void *km, gwf_diag_t *c, int32_t n, gwf_u64_v *pk, gwf_diag_v *tmp)
{
	uint64_t o = 0, a = (uint64_t)-1;
	int32_t i, nb, pos[8], sh;
	if (n <= RS_MIN_SIZE) {
		gwf_rs_insertsort(c, c + n);
		return c;
	}
	if (gwf_diag_is_sorted(n, c)) return c;
	for (i = 0; i < n; ++i) o |= c[i].vd, a &= c[i].vd;
	nb = gwf_rs8_layout(o ^ a, pos, &sh);
	if (nb > 6 || (uint64_t)n > 1ULL<<sh) { // not enough room for the index; nb == 0 can't be as c[] is not sorted
		gwf_rs_sort(c, c + n, 56);
		return c;
	}
	kv_resize(uint64_t, km, *pk, n);
	for (i = 0; i < n; ++i) {
		uint64_t x = 0, vd = c[i].vd;
		int32_t j;
		for (j = 0; j < nb; ++j)
			x = x<<8 | (vd>>(pos[j]*8)&0xff);
		pk->a[i] = x<<sh | i;
	}
	gwf_rs8_sort(pk->a, pk->a + n, 56, sh);
	kv_resize(gwf_diag_t, km, *tmp, n);
	for (i = 0; i < n; ++i)
		tmp->a[i] = c[pk->a[i] & ((1ULL<<sh) - 1)];
	return tmp->a;
}

// a winner (in vd order, distinct vd) passes the forbidden intervals intv[*j..]; *j only moves forward
static inline int gwf_intv_pass(uint64_t vd, int32_t n_intv, const gwf_intv_t *intv, int32_t *j)
{
	while (*j < n_intv && vd >= intv[*j].vd1) ++*j;
	return !(*j < n_intv && vd >= intv[*j].vd0);
}

// a[] is sorted by vd: dedup and filter in place; *n_flag is the number of kept diagonals with the out-of-order bit
static int32_t gwf_dedup_sorted(int32_t n_a, gwf_diag_t *a, int32_t n_intv, const gwf_intv_t *intv, int32_t *n_flag)
{
	int32_t i, n, st, j = 0, nf = 0;
	for (i = 1, st = 0, n = 0; i <= n_a; ++i) {
		if (i == n_a || a[i].vd != a[st].vd) {
			int32_t l, max_l = st;
			for (l = st + 1; l < i; ++l) // choose the far end (i.e. the wavefront)
				if (a[max_l].k < a[l].k) max_l = l;
			if (gwf_intv_pass(a[max_l].vd, n_intv, intv, &j))
				nf += a[max_l].xo&1, a[n++] = a[max_l];
			st = i;
		}
	}
	*n_flag = nf;
	return n;
}

// Merge b[] (no out-of-order bit) and c[] (sorted, bit set), b first among equal vd, keep for each vd the first diagonal
// with the largest k, with the bit cleared, if it passes the forbidden intervals from intv[ji] on. Writes out[] and
// returns its size.
static int32_t gwf_merge_dedup(int32_t n_b, const gwf_diag_t *b, int32_t n_c, const gwf_diag_t *c, gwf_diag_t *out, int32_t n_intv, const gwf_intv_t *intv, int32_t ji)
{
	int32_t i = 0, j = 0, n = 0;
	const gwf_diag_t *p, *best = 0;
	while (i < n_b || j < n_c) {
		p = j == n_c || (i < n_b && b[i].vd <= c[j].vd)? &b[i++] : &c[j++];
		if (best && best->vd == p->vd) {
			if (best->k < p->k) best = p;
		} else {
			if (best && gwf_intv_pass(best->vd, n_intv, intv, &ji)) out[n] = *best, out[n++].xo &= 0xfffffffeU;
			best = p;
		}
	}
	if (best && gwf_intv_pass(best->vd, n_intv, intv, &ji)) out[n] = *best, out[n++].xo &= 0xfffffffeU;
	return n;
}

// a[] is not sorted: partition, sort the out-of-order part, then merge, dedup and filter into out[] (room for n_a).
// If n_in >= 0, the caller knows that a[0..n_in) are the diagonals without the out-of-order bit and a[n_in..n_a) those
// with it, so the partition is in place already.
static int32_t gwf_dedup_unsorted(int32_t n_a, gwf_diag_t *a, int32_t n_in, gwf_diag_t *out, void *km, gwf_diag_v *ooo, gwf_u64_v *pk, gwf_diag_v *ooo2,
								  int32_t n_intv, const gwf_intv_t *intv)
{
	int32_t i, j, n_b, n_c;
	gwf_diag_t *b = a, *c;
	if (n_in >= 0) {
		n_b = n_in, n_c = n_a - n_in, c = a + n_in;
	} else {
		for (i = 0, n_c = 0; i < n_a; ++i)
			if (a[i].xo&1) ++n_c;
		kv_resize(gwf_diag_t, km, *ooo, n_c);
		c = ooo->a;
		for (i = j = n_b = 0; i < n_a; ++i) { // the in-order part stays in a[], in order
			if (a[i].xo&1) c[j++] = a[i];
			else b[n_b++] = a[i];
		}
	}
	c = gwf_rsort(km, c, n_c, pk, ooo2);
	return gwf_merge_dedup(n_b, b, n_c, c, out, n_intv, intv, 0);
}

/*
 * Traceback stack
 */
KHASHL_MAP_INIT(KH_LOCAL, gwf_map64_t, gwf_map64, uint64_t, int32_t, kh_hash_uint64, kh_eq_generic)

typedef struct {
	int32_t v;
	int32_t pre;
} gwf_trace_t;

typedef kvec_t(gwf_trace_t) gwf_trace_v;

static int32_t gwf_trace_push(void *km, gwf_trace_v *a, int32_t v, int32_t pre, gwf_map64_t *h)
{
	uint64_t key = (uint64_t)v << 32 | (uint32_t)pre;
	khint_t k;
	int absent;
	k = gwf_map64_put(h, key, &absent);
	if (absent) {
		gwf_trace_t *p;
		kv_pushp(gwf_trace_t, km, *a, &p);
		p->v = v, p->pre = pre;
		kh_val(h, k) = a->n - 1;
		return a->n - 1;
	}
	return kh_val(h, k);
}

/*
 * Core GWFA routine
 */
// The keys are (w,i) pairs, w<<32|i; kh_hash_dummy() would hash only i, putting all the vertices entered at one query
// position into one bucket chain. A set gives the same answers whatever its hash function.
KHASHL_INIT(KH_LOCAL, gwf_set64_t, gwf_set64, uint64_t, kh_hash_uint64, kh_eq_generic)

typedef struct {
	void *km;
	gwf_set64_t *ha; // hash table for adjacency
	gwf_map64_t *ht; // hash table for traceback
	gwf_intv_v intv;
	gwf_intv_v tmp, swap;
	gwf_diag_v ooo, ooo2;
	gwf_u64_v pk;      // packed keys for gwf_rsort()
	gwf_diag_v wa, wb; // the current wavefront (wa) and the next one (wb), kept across steps
	gwf_diag_v A;      // FIFO of the diagonals to extend in this step: A.a[A_head..A.n)
	int32_t wa_flag;   // 0 if no diagonal in wa has the out-of-order bit; otherwise an upper bound of their number
	gwf_trace_v t;
	gwf_map64_t *he; // vertex -> min number of target bases from the end of the vertex to (he_v1,he_off1); see gwf_build_he()
	uint32_t he_v1;
	int32_t he_off1, he_radius, he_full;
} gwf_edbuf_t;

/*
 * Detecting - and optionally dropping - the wavefronts that cannot reach the target
 */
#define GWF_HE_MAX_POP 100000

#define gwf_heap_lt(a, b) ((a) > (b)) // min-heap
KSORT_INIT(gwf_heap, uint64_t, gwf_heap_lt)

static inline void gwf_heap_push(void *km, gwf_u64_v *h, int64_t e, uint32_t v)
{
	kv_push(uint64_t, km, *h, (uint64_t)e<<32 | v);
	ks_heapup_gwf_heap(h->n, h->a);
}

// For each vertex v within $radius target bases of (v1,off1), compute the min number of target bases consumed after the end of v to
// reach (v1,off1). This is Dijkstra from v1 on the reverse graph: arc (v^1 -> x) is the complement of (x^1 -> v).
static void gwf_build_he(gwf_edbuf_t *buf, const gfa_t *g, uint32_t v1, int32_t off1, int32_t radius)
{
	int32_t j, nv, n_pop = 0;
	gwf_u64_v heap = {0,0,0};
	const gfa_arc_t *av;
	gwf_map64_destroy(buf->he);
	buf->he = gwf_map64_init2(buf->km);
	buf->he_v1 = v1, buf->he_off1 = off1, buf->he_radius = radius, buf->he_full = 1;
	nv = gfa_arc_n(g, v1^1), av = gfa_arc_a(g, v1^1);
	for (j = 0; j < nv; ++j) { // a predecessor of v1 enters v1 at position ov and reaches off1 after off1-ov+1 bases
		int32_t e = off1 + 1 - av[j].ov;
		if (e > 0 && e <= radius) gwf_heap_push(buf->km, &heap, e, av[j].w^1);
	}
	while (heap.n > 0) {
		uint64_t x = heap.a[0];
		uint32_t v = (uint32_t)x;
		int32_t e = x>>32;
		khint_t k;
		int absent;
		heap.a[0] = heap.a[--heap.n];
		if (heap.n > 0) ks_heapdown_gwf_heap(0, heap.n, heap.a);
		k = gwf_map64_put(buf->he, v, &absent);
		if (!absent) continue; // already finalized with a smaller distance
		kh_val(buf->he, k) = e;
		if (++n_pop > GWF_HE_MAX_POP) { // too many vertices; leave the rest unknown
			buf->he_full = 0;
			break;
		}
		nv = gfa_arc_n(g, v^1), av = gfa_arc_a(g, v^1);
		for (j = 0; j < nv; ++j) {
			int64_t c = (int64_t)e + g->seg[v>>1].len - av[j].ov;
			if (c <= radius && gwf_map64_get(buf->he, av[j].w^1) == kh_end(buf->he))
				gwf_heap_push(buf->km, &heap, c, av[j].w^1);
		}
	}
	kfree(buf->km, heap.a);
}

// Test every diagonal in a[] (all at score $s) for whether it can still reach (v1,off1) at the end of the query with a score
// <= $s_term. A diagonal (v,d,k) has R=ql-1-(d+k) query bases left and needs at least $rem more target bases, so its final
// score is >= s + max(0, rem - R). No transition lowers rem-R by more than it raises the score, so every descendant of an
// infeasible diagonal fails the same test: no path reaching (v1,off1) with a score <= $s_term goes through one.
// With $compact, a[] is compacted down to the feasible diagonals - it stays sorted by vd, as the callers require - and their
// number is returned. Without it, a[] is left untouched and the scan stops at the first feasible diagonal, returning a
// positive number. Either way a zero return means the whole wavefront is hopeless and the search can stop.
static inline int32_t gwf_vlen(const gfa_t *g, const gfa_edseq_t *es, uint32_t v)
{
	return es? es[v].len : g->seg[v>>1].len;
}

static inline char gwf_vchar(const gfa_t *g, const gfa_edseq_t *es, uint32_t v, int32_t pos)
{
	if (es) return es[v].seq[pos];
	{
		const gfa_seg_t *s = &g->seg[v>>1];
		return (v & 1)? (char)gfa_comp_table[(uint8_t)s->seq[s->len - 1 - pos]] : s->seq[pos];
	}
}

static int32_t gwf_drop_infeasible(gwf_edbuf_t *buf, const gfa_t *g, const gfa_edseq_t *es, int32_t n_a, gwf_diag_t *a, int32_t ql, uint32_t v1, int32_t off1, int32_t s, int32_t s_term, int32_t compact)
{
	int32_t i, j, budget = s_term - s;
	int64_t radius = (int64_t)ql + s_term, E = -1;
	uint32_t last_v = (uint32_t)-1;
	if (radius > INT32_MAX) radius = INT32_MAX;
	if (buf->he == 0 || buf->he_v1 != v1 || buf->he_off1 != off1 || buf->he_radius != radius)
		gwf_build_he(buf, g, v1, off1, radius);
	if (compact && !buf->he_full) return n_a; // the E map is incomplete due to GWF_HE_MAX_POP; keep everything
	for (i = j = 0; i < n_a; ++i) {
		uint32_t v = a[i].vd>>32;
		int32_t k = a[i].k, d = (int32_t)a[i].vd - GWF_DIAG_SHIFT;
		int64_t R = (int64_t)ql - 1 - (d + k), rem;
		if (v != last_v) {
			khint_t h = gwf_map64_get(buf->he, v);
			if (h != kh_end(buf->he)) E = kh_val(buf->he, h);
			else if (buf->he_full) E = -1; // (v1,off1) is not reachable from the end of v within the radius
			else return n_a; // unknown due to GWF_HE_MAX_POP; keep everything
			last_v = v;
		}
		if (v == v1 && k <= off1) rem = off1 - k;
		else rem = E < 0? -1 : E + (gwf_vlen(g, es, v) - 1 - k);
		if (rem >= 0 && rem - R <= budget) {
			if (!compact) return n_a; // feasible, so the wavefront is not hopeless; a[] must not be touched
			a[j++] = a[i];
		}
	}
	return compact? j : 0;
}

// Sort this step's forbidden diagonals by vd0. They are all one-diagonal intervals (vd1 == vd0 + 1), and the merged list
// gwf_intv_merge2() makes is the union of the intervals, whatever their order, so sorting the bare keys is enough; the
// sort skips the bytes that all keys share.
static void gwf_intv_sort_unit(void *km, gwf_intv_v *tmp, gwf_u64_v *k)
{
	size_t i, n = tmp->n;
	uint64_t o = 0, a = (uint64_t)-1, diff;
	int s;
	kv_resize(uint64_t, km, *k, n);
	for (i = 0; i < n; ++i)
		k->a[i] = tmp->a[i].vd0, o |= k->a[i], a &= k->a[i];
	diff = o ^ a;
	for (s = 56; s > 0 && !(diff>>s&0xff); s -= 8) {}
	if (n <= RS_MIN_SIZE) gwf_rs8_insertsort(k->a, k->a + n, 0);
	else gwf_rs8_sort(k->a, k->a + n, s, 0);
	for (i = 0; i < n; ++i)
		tmp->a[i].vd0 = k->a[i], tmp->a[i].vd1 = k->a[i] + 1;
}

// remove diagonals not on the wavefront: dedup buf->wb into buf->wa (n_in: see gwf_dedup_unsorted())
static void gwf_dedup(gwf_edbuf_t *buf, int32_t n_in)
{
	if (buf->tmp.n > 0) { // add this step's forbidden diagonals, buf->tmp, to buf->intv (merged already, so unchanged without them)
		gwf_intv_v t;
		if (!gwf_intv_is_sorted(buf->tmp.n, buf->tmp.a))
			gwf_intv_sort_unit(buf->km, &buf->tmp, &buf->pk); // buf->pk is free until the diagonals are sorted
		kv_resize(gwf_intv_t, buf->km, buf->swap, buf->intv.n + buf->tmp.n);
		buf->swap.n = gwf_intv_merge2(buf->swap.a, buf->intv.n, buf->intv.a, buf->tmp.n, buf->tmp.a);
		t = buf->intv, buf->intv = buf->swap, buf->swap = t;
	}
	if (gwf_diag_is_sorted(buf->wb.n, buf->wb.a)) {
		gwf_diag_v t;
		buf->wb.n = gwf_dedup_sorted(buf->wb.n, buf->wb.a, buf->intv.n, buf->intv.a, &buf->wa_flag);
		t = buf->wa, buf->wa = buf->wb, buf->wb = t;
	} else {
		kv_resize(gwf_diag_t, buf->km, buf->wa, buf->wb.n);
		buf->wa.n = gwf_dedup_unsorted(buf->wb.n, buf->wb.a, n_in, buf->wa.a, buf->km, &buf->ooo, &buf->pk, &buf->ooo2, buf->intv.n, buf->intv.a);
		buf->wa_flag = 0; // all cleared
	}
}

// remove diagonals that lag far behind the furthest wavefront
static int32_t gwf_prune(int32_t n_a, gwf_diag_t *a, uint32_t max_lag, int32_t bw_dyn)
{
	int32_t i, j, iq, dq, max_i = -1;
	uint32_t max_x = 0;
	gwf_diag_t *q;
	for (i = 0; i < n_a; ++i)
		if (a[i].xo>>1 > max_x)
			max_x = a[i].xo>>1, max_i = i;
	q = &a[max_i];
	iq = (int32_t)q->vd - GWF_DIAG_SHIFT + q->k;
	dq = (int32_t)(q->xo>>1) - iq - iq;
	for (i = j = 0; i < n_a; ++i) {
		gwf_diag_t *p = &a[i];
		int32_t ip = (int32_t)p->vd - GWF_DIAG_SHIFT + p->k;
		int32_t dp = (int32_t)(p->xo>>1) - ip - ip;
		int32_t w = dp > dq? dp - dq : dq - dp;
		if (bw_dyn >= 0 && w > bw_dyn) continue;
		if ((p->xo>>1) + max_lag < max_x) continue;
		a[j++] = *p;
	}
	return j;
}

// reach the wavefront
static inline int32_t gwf_extend1(int32_t d, int32_t k, int32_t vl, const char *ts, int32_t ql, const char *qs)
{
	int32_t max_k = (ql - d < vl? ql - d : vl) - 1;
	const char *ts_ = ts + 1, *qs_ = qs + d + 1;
#if 0
	// int32_t i = k + d; while (k + 1 < vl && i + 1 < ql && ts[k+1] == q[i+1]) ++k, ++i;
	while (k < max_k && *(ts_ + k) == *(qs_ + k))
		++k;
#else
	uint64_t cmp = 0;
	while (k + 7 < max_k) {
		uint64_t x = *(uint64_t*)(ts_ + k); // warning: unaligned memory access
		uint64_t y = *(uint64_t*)(qs_ + k);
		cmp = x ^ y;
		if (cmp == 0) k += 8;
		else break;
	}
	if (cmp)
		k += __builtin_ctzl(cmp) >> 3; // on x86, this is done via the BSR instruction: https://www.felixcloutier.com/x86/bsr
	else if (k + 7 >= max_k)
		while (k < max_k && *(ts_ + k) == *(qs_ + k)) // use this for generic CPUs. It is slightly faster than the unoptimized version
			++k;
#endif
	return k;
}

static inline int32_t gwf_extend1_rev(int32_t d, int32_t k, int32_t vl, const char *fs, int32_t ql, const char *qs)
{
	int32_t max_k = (ql - d < vl? ql - d : vl) - 1;
	const uint8_t *ufs = (const uint8_t*)fs;
	const char *qs_ = qs + d + 1;
#if defined(__BYTE_ORDER__) && (__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
	while (k + 7 < max_k) {
		uint64_t x, y, m, rc, bad;
		memcpy(&x, ufs + (vl - 9 - k), 8);
		memcpy(&y, qs_ + k, 8);
		x = __builtin_bswap64(x);
		bad = ((x ^ 0x4040404040404040ULL) & 0xE8E8E8E8E8E8E8E8ULL) | (x & (x >> 3) & 0x0202020202020202ULL);
		m = x & 0x0202020202020202ULL;
		rc = x ^ 0x1515151515151515ULL ^ ((m << 3) | (m >> 1));
		if (((rc ^ y) | bad) == 0) k += 8;
		else break;
	}
#endif
	while (k < max_k && (char)gfa_comp_table[ufs[vl - 2 - k]] == qs_[k])
		++k;
	return k;
}

static inline int32_t gwf_extend1_v(const gfa_t *g, const gfa_edseq_t *es, uint32_t v, int32_t vl, int32_t d, int32_t k, int32_t ql, const char *qs)
{
	if (es) return gwf_extend1(d, k, vl, es[v].seq, ql, qs);
	return (v & 1)? gwf_extend1_rev(d, k, vl, g->seg[v>>1].seq, ql, qs)
	              : gwf_extend1(d, k, vl, g->seg[v>>1].seq, ql, qs);
}

// keep a cell of the next wavefront if it is inside vertex v and the query; record (v,d) as forbidden if it is past v's end
static inline void gwf_emit(void *km, gwf_diag_t *b, int32_t *m, gwf_intv_v *tmp_intv, uint32_t v, int32_t vl, int32_t ql, uint64_t vd, int32_t k, uint32_t xo, int32_t t)
{
	int32_t d = (int32_t)vd - GWF_DIAG_SHIFT;
	if (d + k < ql && k < vl) {
		gwf_diag_t *p = &b[(*m)++];
		p->vd = vd, p->k = k, p->xo = xo, p->t = t;
	} else if (k == vl) {
		gwf_intv_t *q;
		kv_pushp(gwf_intv_t, km, *tmp_intv, &q);
		q->vd0 = gwf_gen_vd(v, d), q->vd1 = q->vd0 + 1;
	}
}

// This is essentially Landau-Vishkin for linear sequences. The function speeds up alignment to long vertices. Not really necessary.
// The cells of the next wavefront are filtered as they are made, and the diagonals that reach the end of v or of the
// query are queued as they are extended: the same pushes, in the same order, as computing everything first.
static void gwf_ed_extend_batch(void *km, const gfa_t *g, const gfa_edseq_t *es, int32_t ql, const char *q, int32_t n, gwf_diag_t *a, gwf_diag_v *B,
								gwf_diag_v *A, gwf_intv_v *tmp_intv, gfa_edrst_t *r)
{
	int32_t j, m = 0;
	uint32_t v = a->vd>>32;
	int32_t vl = gwf_vlen(g, es, v);
	gwf_diag_t *b;

	// wfa_extend
	if (es) {
		const char *ts = es[v].seq;
		for (j = 0; j < n; ++j) {
			int32_t k, d = (int32_t)a[j].vd - GWF_DIAG_SHIFT;
			k = gwf_extend1(d, a[j].k, vl, ts, ql, q);
			a[j].xo += (uint32_t)(k - a[j].k) << 2;
			a[j].k = k;
			if (k == vl - 1 || d + k == ql - 1) { // drop out-of-bound cells; their a[j] is not used below with the bit set
				gwf_diag_t *p;
				kv_pushp(gwf_diag_t, km, *A, &p);
				*p = a[j], p->xo |= 1;
			}
		}
	} else if (!(v & 1)) {
		const char *ts = g->seg[v>>1].seq;
		for (j = 0; j < n; ++j) {
			int32_t k, d = (int32_t)a[j].vd - GWF_DIAG_SHIFT;
			k = gwf_extend1(d, a[j].k, vl, ts, ql, q);
			a[j].xo += (uint32_t)(k - a[j].k) << 2;
			a[j].k = k;
			if (k == vl - 1 || d + k == ql - 1) {
				gwf_diag_t *p;
				kv_pushp(gwf_diag_t, km, *A, &p);
				*p = a[j], p->xo |= 1;
			}
		}
	} else {
		const char *fs = g->seg[v>>1].seq;
		for (j = 0; j < n; ++j) {
			int32_t k, d = (int32_t)a[j].vd - GWF_DIAG_SHIFT;
			k = gwf_extend1_rev(d, a[j].k, vl, fs, ql, q);
			a[j].xo += (uint32_t)(k - a[j].k) << 2;
			a[j].k = k;
			if (k == vl - 1 || d + k == ql - 1) {
				gwf_diag_t *p;
				kv_pushp(gwf_diag_t, km, *A, &p);
				*p = a[j], p->xo |= 1;
			}
		}
	}

	// wfa_next
	//if (a[n-1].k == vl - 1) b[n+1].k = vl; // insertion to the end of a vertex is handled elsewhere. FIXME: this line leads to wrong result for MHC-57 and MHC-HG002.2
	kv_resize(gwf_diag_t, km, *B, B->n + n + 2);
	b = &B->a[B->n];
	gwf_emit(km, b, &m, tmp_intv, v, vl, ql, a[0].vd - 1, a[0].k + 1, a[0].xo + 2, a[0].t); // 2 == 1<<1
	if (n == 1 || a[0].k > a[1].k) gwf_emit(km, b, &m, tmp_intv, v, vl, ql, a[0].vd, a[0].k + 1, a[0].xo + 4, a[0].t);
	else gwf_emit(km, b, &m, tmp_intv, v, vl, ql, a[0].vd, a[1].k + 1, a[1].xo + 2, a[1].t);
	for (j = 1; j < n - 1; ++j) {
		uint32_t x = a[j-1].xo + 2;
		int32_t k = a[j-1].k, t = a[j-1].t;
		x = k > a[j].k + 1? x : a[j].xo + 4;
		t = k > a[j].k + 1? t : a[j].t;
		k = k > a[j].k + 1? k : a[j].k + 1;
		x = k > a[j+1].k + 1? x : a[j+1].xo + 2;
		t = k > a[j+1].k + 1? t : a[j+1].t;
		k = k > a[j+1].k + 1? k : a[j+1].k + 1;
		gwf_emit(km, b, &m, tmp_intv, v, vl, ql, a[j].vd, k, x, t);
	}
	if (n >= 2) {
		if (a[n-2].k > a[n-1].k + 1) gwf_emit(km, b, &m, tmp_intv, v, vl, ql, a[n-1].vd, a[n-2].k, a[n-2].xo + 2, a[n-2].t);
		else gwf_emit(km, b, &m, tmp_intv, v, vl, ql, a[n-1].vd, a[n-1].k + 1, a[n-1].xo + 4, a[n-1].t);
	}
	gwf_emit(km, b, &m, tmp_intv, v, vl, ql, a[n-1].vd + 1, a[n-1].k, a[n-1].xo + 2, a[n-1].t);
	B->n += m;
}

// wfa_extend and wfa_next combined: from the wavefront buf->wa[0..*n_a_) at score s to the one at s+1, in buf->wa again
static void gwf_ed_extend(gwf_edbuf_t *buf, const gfa_edopt_t *opt, const gfa_t *g, const gfa_edseq_t *es, int32_t s, int32_t ql, const char *q,
						  uint32_t v1, int32_t off1, int32_t *end_tb, int32_t *n_a_, gfa_edrst_t *r)
{
	int32_t i, x, n = *n_a_, do_dedup = 1, n_bb;
	size_t A_head = 0;
	gwf_diag_v *A = &buf->A, *B = &buf->wb;
	gwf_diag_t *a = buf->wa.a;

	r->end_v = (uint32_t)-1;
	r->end_off = *end_tb = -1;
	buf->tmp.n = 0;
	gwf_set64_clear(buf->ha); // hash table $h to avoid visiting a vertex twice
	A->n = 0; // $A is a queue
	B->n = 0;
	kv_resize(gwf_diag_t, buf->km, *B, n * 2);
	for (x = 0, i = 1; i <= n; ++i) { // optimized for long vertices.
		if (i == n || a[i].vd != a[i-1].vd + 1) {
			gwf_ed_extend_batch(buf->km, g, es, ql, q, i - x, &a[x], B, A, &buf->tmp, r);
			x = i;
		}
	}
	if (A->n == 0) do_dedup = 0;
	n_bb = B->n; // the batch part of B[]: no diagonal in it has the out-of-order bit if none in a[] has; see below

	while (A_head < A->n) {
		gwf_diag_t t;
		uint32_t v, x0;
		int32_t ooo, d, k, i, vl;

		t = A->a[A_head++];
		ooo = t.xo&1, v = t.vd >> 32; // vertex
		d = (int32_t)t.vd - GWF_DIAG_SHIFT; // diagonal
		k = t.k; // wavefront position on the vertex
		vl = gwf_vlen(g, es, v); // $vl is the vertex length
		k = gwf_extend1_v(g, es, v, vl, d, k, ql, q);
		i = k + d; // query position
		x0 = (t.xo >> 1) + ((k - t.k) << 1); // current anti diagonal

		if (k + 1 < vl && i + 1 < ql) { // the most common case: the wavefront is in the middle
			int32_t push1 = 1, push2 = 1;
			if (B->n >= 2) push1 = gwf_diag_update(&B->a[B->n - 2], v, d-1, k+1, x0 + 1, ooo, t.t);
			if (B->n >= 1) push2 = gwf_diag_update(&B->a[B->n - 1], v, d,   k+1, x0 + 2, ooo, t.t);
			if (push1)          gwf_diag_push(buf->km, B, v, d-1, k+1, x0 + 1, 1, t.t);
			if (push2 || push1) gwf_diag_push(buf->km, B, v, d,   k+1, x0 + 2, 1, t.t);
			gwf_diag_push(buf->km, B, v, d+1, k, x0 + 1, ooo, t.t);
		} else if (i + 1 < ql) { // k + 1 == g->len[v]; reaching the end of the vertex but not the end of query
			int32_t nv = gfa_arc_n(g, v), j, n_ext = 0, tw = -1;
			gfa_arc_t *av = gfa_arc_a(g, v);
			gwf_intv_t *p;
			kv_pushp(gwf_intv_t, buf->km, buf->tmp, &p);
			p->vd0 = gwf_gen_vd(v, d), p->vd1 = p->vd0 + 1;
			if (opt->traceback) tw = gwf_trace_push(buf->km, &buf->t, v, t.t, buf->ht);
			for (j = 0; j < nv; ++j) { // traverse $v's neighbors
				uint32_t w = av[j].w; // $w is next to $v
				int32_t ol = av[j].ow;
				int absent;
				gwf_set64_put(buf->ha, (uint64_t)w<<32 | (i + 1), &absent); // test if ($w,$i) has been visited
				if (q[i + 1] == gwf_vchar(g, es, w, ol)) { // can be extended to the next vertex without a mismatch
					++n_ext;
					if (absent) {
						gwf_diag_t *p;
						kv_pushp(gwf_diag_t, buf->km, *A, &p);
						p->vd = gwf_gen_vd(w, i + 1 - ol), p->k = ol, p->xo = (x0+2)<<1 | 1, p->t = tw;
					}
				} else if (absent) {
					gwf_diag_push(buf->km, B, w, i - ol,     ol, x0 + 1, 1, tw);
					gwf_diag_push(buf->km, B, w, i + 1 - ol, ol, x0 + 2, 1, tw);
				}
			}
			if (nv == 0 || n_ext != nv) // add an insertion to the target; this *might* cause a duplicate in corner cases
				gwf_diag_push(buf->km, B, v, d+1, k, x0 + 1, 1, t.t);
		} else if (v1 == (uint32_t)-1 || (v == v1 && k == off1)) { // i + 1 == ql
			r->end_v = v, r->end_off = k, r->wlen = x0 - i - 1, *end_tb = t.t, *n_a_ = 0;
			buf->wa.n = 0;
			return;
		} else if (k + 1 < vl) { // i + 1 == ql; reaching the end of the query but not the end of the vertex
			gwf_diag_push(buf->km, B, v, d-1, k+1, x0 + 1, ooo, t.t); // add an deletion; this *might* case a duplicate in corner cases
		} else if (v != v1) { // i + 1 == ql && k + 1 == g->len[v]; not reaching the last vertex $v1
			int32_t nv = gfa_arc_n(g, v), j, tw = -1;
			const gfa_arc_t *av = gfa_arc_a(g, v);
			if (opt->traceback) tw = gwf_trace_push(buf->km, &buf->t, v, t.t, buf->ht);
			for (j = 0; j < nv; ++j)
				gwf_diag_push(buf->km, B, av[j].w, i - av[j].ow, av[j].ow, x0 + 1, 1, tw); // deleting the first base on the next vertex
		} else { // may come here when k>off1 (due to banding); do nothing in this case
		}
	}

	if (do_dedup) {
		// Every diagonal the loop above pushes to B[] has the out-of-order bit, and of the batch part B[0..n_bb), it can only
		// change the last two (gwf_diag_update()). So if a[] had no flagged diagonal and those two are unflagged, B[] is
		// partitioned already: the unflagged B[0..n_bb), then the flagged B[n_bb..), each in the order gwf_dedup_unsorted()
		// would put them in.
		int32_t n_in = -1;
		if (buf->wa_flag == 0 && (n_bb < 1 || !(B->a[n_bb-1].xo&1)) && (n_bb < 2 || !(B->a[n_bb-2].xo&1)))
			n_in = n_bb;
		gwf_dedup(buf, n_in); // buf->wb -> buf->wa
	} else { // buf->wb is the next wavefront as it is; its bits came from a[]
		gwf_diag_v t = buf->wa;
		buf->wa = buf->wb, buf->wb = t;
		if (buf->wa_flag) buf->wa_flag = buf->wa.n;
	}
	n = buf->wa.n;
	if (opt->max_lag > 0 && n > opt->max_chk && ((s+1)&0xf) == 0)
		n = buf->wa.n = gwf_prune(n, buf->wa.a, opt->max_lag, opt->bw_dyn);
	*n_a_ = n;
}

static void gwf_traceback(gwf_edbuf_t *buf, int32_t end_v, int32_t end_tb, gfa_edrst_t *path)
{
	int32_t i = end_tb, n = 1;
	while (i >= 0 && buf->t.a[i].v >= 0)
		++n, i = buf->t.a[i].pre;
	KMALLOC(buf->km, path->v, n);
	i = end_tb, n = 0;
	path->v[n++] = end_v;
	while (i >= 0 && buf->t.a[i].v >= 0)
		path->v[n++] = buf->t.a[i].v, i = buf->t.a[i].pre;
	path->nv = n;
	for (i = 0; i < path->nv>>1; ++i)
		n = path->v[i], path->v[i] = path->v[path->nv - 1 - i], path->v[path->nv - 1 - i] = n;
}

static void gwf_ed_print_diag(const gfa_t *g, size_t n, gwf_diag_t *a) // for debugging only
{
	size_t i;
	for (i = 0; i < n; ++i) {
		int32_t d = (int32_t)a[i].vd - GWF_DIAG_SHIFT;
		printf("Z\t%d\t%s\t%d\t%d\t%d\n", d + a[i].k, g->seg[(a[i].vd>>32)>>1].name, d, a[i].k, a[i].xo>>1);
	}
}

static void gwf_ed_print_intv(size_t n, gwf_intv_t *a) // for debugging only
{
	size_t i;
	for (i = 0; i < n; ++i)
		printf("Z\t%d\t%d\t%d\n", (int32_t)(a[i].vd0>>32), (int32_t)a[i].vd0 - GWF_DIAG_SHIFT, (int32_t)a[i].vd1 - GWF_DIAG_SHIFT);
}

typedef struct {
	const gfa_t *g;
	const gfa_edseq_t *es;
	const gfa_edopt_t *opt;
	int32_t ql;
	const char *q;
	gwf_edbuf_t buf;
	int32_t s, n_a;
	gwf_diag_t *a;
	int32_t end_tb;
} gfa_edbuf_t;

void *gfa_ed_init(void *km, const gfa_edopt_t *opt, const gfa_t *g, const gfa_edseq_t *es, int32_t ql, const char *q, uint32_t v0, int32_t off0)
{
	gfa_edbuf_t *z;
	KCALLOC(km, z, 1);
	z->buf.km = km;
	z->opt = opt;
	z->g = g, z->es = es;
	z->ql = ql, z->q = q;
	z->buf.ha = gwf_set64_init2(km);
	z->buf.ht = gwf_map64_init2(km);
	kv_resize(gwf_trace_t, km, z->buf.t, 16);
	kv_resize(gwf_diag_t, km, z->buf.wa, 16);
	z->a = z->buf.wa.a;
	memset(z->a, 0, sizeof(gwf_diag_t));
	z->a[0].vd = gwf_gen_vd(v0, -off0), z->a[0].k = off0 - 1, z->a[0].xo = 0;
	if (z->opt->traceback) z->a[0].t = gwf_trace_push(km, &z->buf.t, -1, -1, z->buf.ht);
	z->n_a = z->buf.wa.n = 1;
	return z;
}

void gfa_ed_step(void *z_, uint32_t v1, int32_t off1, int32_t s_term, gfa_edrst_t *r)
{
	gfa_edbuf_t *z = (gfa_edbuf_t*)z_;
	const gfa_edopt_t *opt = z->opt;
	if (s_term < 0 && z->opt->s_term >= 0) s_term = z->opt->s_term;
	r->n_end = 0, r->n_iter = 0;
	while (z->n_a > 0) {
		gwf_ed_extend(&z->buf, opt, z->g, z->es, z->s, z->ql, z->q, v1, off1, &z->end_tb, &z->n_a, r);
		z->a = z->buf.wa.a;
		r->n_iter += z->n_a; // + z->buf.intv.n;
		if (r->end_off >= 0 || z->n_a == 0) break;
		if (r->n_end > 0) break;
		if (s_term >= 0 && z->s >= s_term) break;
		if (s_term >= 0 && v1 != (uint32_t)-1) { // the diagonals in z->a are at score z->s+1
			// The all-infeasible abort runs every 16 steps whatever drop_inf is, so setting the option cannot take it away;
			// drop_inf only adds the compaction, on its own multiples.
			int32_t comp = opt->drop_inf > 0 && (z->s + 1) % opt->drop_inf == 0;
			if (comp || (z->s + 1) % 16 == 0) {
				int32_t n = gwf_drop_infeasible(&z->buf, z->g, z->es, z->n_a, z->a, z->ql, v1, off1, z->s + 1, s_term, comp);
				if (n == 0) break; // none of them can reach (v1,off1) with a score <= s_term
				if (comp) z->n_a = z->buf.wa.n = n;
			}
		}
		if (z->opt->i_term > 0 && r->n_iter > z->opt->i_term) break;
		++z->s;
		if (gfa_ed_dbg >= 1) {
			printf("[%s] dist=%d, n=%d, n_intv=%ld, n_tb=%ld\n", __func__, z->s, z->n_a, z->buf.intv.n, z->buf.t.n);
			if (gfa_ed_dbg == 2) gwf_ed_print_diag(z->g, z->n_a, z->a);
			if (gfa_ed_dbg == 3) gwf_ed_print_intv(z->buf.intv.n, z->buf.intv.a);
		}
	}
	if (opt->traceback && r->end_off >= 0)
		gwf_traceback(&z->buf, r->end_v, z->end_tb, r);
	r->s = r->end_v != (uint32_t)-1? z->s : -1;
}

void gfa_ed_destroy(void *z_)
{
	gfa_edbuf_t *z = (gfa_edbuf_t*)z_;
	void *km = z->buf.km;
	kfree(km, z->buf.wa.a);
	kfree(km, z->buf.wb.a);
	kfree(km, z->buf.A.a);
	gwf_set64_destroy(z->buf.ha);
	gwf_map64_destroy(z->buf.ht);
	gwf_map64_destroy(z->buf.he);
	kfree(km, z->buf.ooo.a);
	kfree(km, z->buf.ooo2.a);
	kfree(km, z->buf.pk.a);
	kfree(km, z->buf.intv.a);
	kfree(km, z->buf.tmp.a);
	kfree(km, z->buf.swap.a);
	kfree(km, z->buf.t.a);
	kfree(km, z);
}

int32_t gfa_edit_dist(void *km, const gfa_edopt_t *opt, const gfa_t *g, const gfa_edseq_t *es, int32_t ql, const char *q, uint32_t v0, int32_t off0, gfa_edrst_t *rst)
{
	void *z;
	z = gfa_ed_init(km, opt, g, es, ql, q, v0, off0);
	gfa_ed_step(z, (uint32_t)-1, -1, -1, rst);
	gfa_ed_destroy(z);
	return rst->s;
}
