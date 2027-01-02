#include <stdlib.h>
#include <assert.h>
#include <math.h>
#include <pthread.h>
#include "kalloc.h"
#include "mgpriv.h"
#include "khashl.h"
#include "sys.h"
#include "kthread.h"

struct mg_tbuf_s {
	void *km;
	int frag_gap;
	int n_threads;             // thread budget of the enclosing kt_for(), for intra-sequence parallelism
	volatile int64_t *rem_len; // total length of the query sequences not finished yet; shared by all buffers
	int32_t dbg_off;           // --dbg-qname: where the query starts on its contig, if it is a piece of one
};

static void mg_tbuf_trim_km(mg_tbuf_t *b, const mg_mapopt_t *opt, int strict_leak_check, const char *qname)
{
	km_stat_t kmst;
	int nt_pool;
	size_t cap_thr;
	if (!b || !b->km) return;
	km_stat(b->km, &kmst);
	if (kmst.n_blocks != kmst.n_cores) {
		if (strict_leak_check) {
			fprintf(stderr, "[E::%s] memory leak at %s\n", __func__, qname? qname : "?");
			abort();
		}
		return;
	}
	nt_pool = b->n_threads > 1? b->n_threads : 1;
	cap_thr = opt->cap_kalloc > 0? (size_t)opt->cap_kalloc / (size_t)nt_pool : 0;
	if (opt->cap_kalloc >= (1LL<<26) && cap_thr < (1U<<26)) cap_thr = 1U<<26;
	if (kmst.largest > (1U<<26) || (cap_thr > 0 && kmst.capacity > cap_thr)) {
		km_destroy(b->km);
		b->km = km_init();
	}
}

mg_tbuf_t *mg_tbuf_init(void)
{
	mg_tbuf_t *b;
	b = (mg_tbuf_t*)calloc(1, sizeof(mg_tbuf_t));
	if (!(mg_dbg_flag & MG_DBG_NO_KALLOC)) b->km = km_init();
	return b;
}

void mg_tbuf_destroy(mg_tbuf_t *b)
{
	if (b == 0) return;
	if (b->km) km_destroy(b->km);
	free(b);
}

void *mg_tbuf_get_km(mg_tbuf_t *b)
{
	return b->km;
}

void mg_tbuf_set_par(mg_tbuf_t *b, int n_threads, volatile int64_t *rem_len)
{
	b->n_threads = n_threads, b->rem_len = rem_len;
}

void mg_tbuf_set_dbg_off(mg_tbuf_t *b, int32_t off)
{
	b->dbg_off = off;
}

#define MG_LC_PAR_MIN_A 50000 // don't thread the chaining of a query with fewer anchors than this

// Number of threads to give to one stage of one query sequence. kt_for() has one task per
// query sequence, so with few and very unequal sequences - 1-5 per file for per-chromosome
// minigraph-cactus jobs - most threads sit idle. Give this sequence its share of the thread
// budget by length, out of the sequences that have not finished yet; when it is the only one
// left (or dominates the remaining work) it gets the whole budget. Under kt_for_pool() (ggen_map()), the threads
// that are idle join a sequence's kt_for() calls by themselves, so a sequence may have all of them.
static int mg_par_threads(const mg_tbuf_t *b, const mg_mapopt_t *opt, int64_t qlen)
{
	int64_t rem, n;
	if (opt->lc_threads > 0) return opt->lc_threads; // explicitly set with --lc-threads
	if (b->n_threads <= 1 || qlen <= 0) return 1;
	if (kt_for_in_pool()) return b->n_threads;
	if (b->rem_len == 0) return 1;
	rem = *b->rem_len;
	if (rem <= qlen) return b->n_threads;
	n = ((int64_t)b->n_threads * qlen + rem - 1) / rem; // ceil of the fair share
	if (n < 1) n = 1;
	if (n > b->n_threads) n = b->n_threads;
	return (int)n;
}

// threads for the linear chaining of one query; a query with few anchors is not worth threading
static int mg_lc_threads(const mg_tbuf_t *b, const mg_mapopt_t *opt, int64_t qlen, int64_t n_a)
{
	if (opt->lc_threads <= 0 && n_a < MG_LC_PAR_MIN_A) return 1;
	return mg_par_threads(b, opt, qlen);
}

static void collect_minimizers(void *km, const mg_mapopt_t *opt, const mg_idx_t *gi, int n_segs, const int *qlens, const char **seqs, mg128_v *mv, int n_threads)
{
	int i, n, sum = 0;
	mv->n = 0;
	for (i = n = 0; i < n_segs; ++i) {
		size_t j;
		mg_sketch_par(km, seqs[i], qlens[i], gi->w, gi->k, i, mv, n_threads);
		for (j = n; j < mv->n; ++j)
			mv->a[j].y += sum << 1;
		sum += qlens[i], n = mv->n;
	}
}

// Flag on a minimizer in mg128_v::y. Bits 32-39 hold the segment ID (at most MG_MAX_SEG), so bit 40 is free.
#define MG_MINI_FLT (1ULL<<40)

// Flag query minimizers that are highly repetitive in the query itself. Such a minimizer may still be rare in the
// graph - e.g. a satellite array present in the query but masked with N in the reference - and would then pass the
// occurrence filter in collect_matches() and generate a huge number of anchors. Cf. mm_seed_mz_flt() in minimap2;
// unlike minimap2 we keep the minimizers and let collect_matches() treat them as repetitive, so that they still
// count towards rep_len and thus towards mapping quality.
static void mm_seed_mz_flt(void *km, mg128_v *mv, int32_t q_occ_max, float q_occ_frac, int n_threads)
{
	mg128_t *a;
	size_t i, j, st;
	if (mv->n <= (size_t)q_occ_max || q_occ_frac <= 0.0f || q_occ_max <= 0) return;
	KMALLOC(km, a, mv->n);
	for (i = 0; i < mv->n; ++i)
		a[i].x = mv->a[i].x>>8, a[i].y = i; // the lowest 8 bits of x keep the k-mer span; collect_matches() keys on x>>8
	radix_sort_128x_par(a, a + mv->n, mv->n >= 1048576? n_threads : 1);
	for (st = 0, i = 1; i <= mv->n; ++i) {
		if (i == mv->n || a[i].x != a[st].x) {
			int64_t cnt = i - st;
			if (cnt > q_occ_max && cnt > mv->n * q_occ_frac)
				for (j = st; j < i; ++j)
					mv->a[a[j].y].y |= MG_MINI_FLT;
			st = i;
		}
	}
	kfree(km, a);
}

// A minimizer gives (copies in the query) x (copies in the graph) anchors. The graph-side threshold (max_occ) only
// looks at the second factor, so an array that is abundant in the query but rare in the graph - typically a satellite
// the reference has as N, such as 1q12, 16q11 or Yq12 in GRCh38 - passes it and floods chaining with anchors. Flag
// (as mm_seed_mz_flt() does) every query copy of a minimizer whose anchors would exceed q_anchor_max. A minimizer at
// or over max_occ in the graph is repetitive already, so this changes nothing where the graph holds the array.
static void mm_seed_mz_flt_anchors(void *km, const mg_idx_t *gi, mg128_v *mv, int32_t max_occ, int64_t q_anchor_max, int n_threads)
{
	mg128_t *a;
	size_t i, j, st;
	int64_t q_min;
	if (q_anchor_max <= 0 || max_occ <= 1) return;
	q_min = q_anchor_max / (max_occ - 1); // with fewer query copies, even max_occ-1 graph copies stay within the limit
	if (mv->n <= (size_t)q_min) return;
	KMALLOC(km, a, mv->n);
	for (i = 0; i < mv->n; ++i)
		a[i].x = mv->a[i].x>>8, a[i].y = i;
	radix_sort_128x_par(a, a + mv->n, mv->n >= 1048576? n_threads : 1);
	for (st = 0, i = 1; i <= mv->n; ++i) {
		if (i == mv->n || a[i].x != a[st].x) {
			int64_t cnt = i - st;
			if (cnt > q_min && !(mv->a[a[st].y].y & MG_MINI_FLT)) {
				int t, n_fr = 0;
				mg_idx_get(gi, a[st].x, &t);
				if (gi->fz) mg_idx_get(gi->fz, a[st].x, &n_fr);
				t += n_fr;
				if (t < max_occ && cnt * t > q_anchor_max)
					for (j = st; j < i; ++j)
						mv->a[a[j].y].y |= MG_MINI_FLT;
			}
			st = i;
		}
	}
	kfree(km, a);
}

#include "ksort.h"
#define heap_lt(a, b) ((a).x > (b).x)
KSORT_INIT(heap, mg128_t, heap_lt)

typedef struct {
	uint32_t n;      // number of hits, n_fr of them in fr[] and the rest in cr[]
	uint32_t q_pos;
	uint32_t q_span:8, seg_id:23, is_tandem:1;
	uint32_t n_fr;
	const uint64_t *cr, *fr;
} mg_match_t;

// A minimizer's hits may be in two lists, with a frozen index (see mg_frz_init()); one index would give
// them in mg_idx_merge() order, which next_hit() walks.  With merge, collect_matches() merges them into
// *mb instead, for a caller that needs one list; the caller frees *mb once it is done with m[].
static inline uint64_t next_hit(const mg_match_t *q, uint32_t *i, uint32_t *j)
{
	return *j == q->n_fr || (*i < q->n - q->n_fr && q->cr[*i] < q->fr[*j])? q->cr[(*i)++] : q->fr[(*j)++];
}

#ifndef MG_SEED_PAR_MIN
#define MG_SEED_PAR_MIN   0x10000 // look up the minimizers of a query with fewer than this in one thread
#endif
#ifndef MG_SEED_PAR_CHUNK
#define MG_SEED_PAR_CHUNK 0x2000  // minimizers (or matches) per task
#endif

typedef struct { // the index lookups of minimizers [k*MG_SEED_PAR_CHUNK, (k+1)*MG_SEED_PAR_CHUNK), into m[] at the same indices
	const mg_idx_t *gi;
	const mg128_v *mv;
	mg_match_t *m;
} seed_look_t;

static inline void seed_lookup1(const mg_idx_t *gi, const mg128_t *p, const uint64_t **cr, const uint64_t **fr, int *t, int *n_fr)
{
	*cr = *fr = 0, *t = INT32_MAX, *n_fr = 0; // a minimizer flagged by mm_seed_mz_flt() is repetitive by definition
	if (!(p->y & MG_MINI_FLT)) {
		*cr = mg_idx_get(gi, p->x>>8, t);
		if (gi->fz) {
			*fr = mg_idx_get(gi->fz, p->x>>8, n_fr);
			*t += *n_fr;
		}
	}
}

#define MG_SEED_PF 16 // prefetch the index entries of the minimizer (or the hits of the match) this far ahead

static inline void seed_prefetch(const mg_idx_t *gi, const mg128_t *p)
{
	if (p->y & MG_MINI_FLT) return;
	mg_idx_prefetch(gi, p->x>>8);
	if (gi->fz) mg_idx_prefetch(gi->fz, p->x>>8);
}

static void seed_look_worker(void *data, long k, int tid) // kt_for() callback
{
	seed_look_t *s = (seed_look_t*)data;
	size_t i, st = (size_t)k * MG_SEED_PAR_CHUNK, en = st + MG_SEED_PAR_CHUNK < s->mv->n? st + MG_SEED_PAR_CHUNK : s->mv->n;
	for (i = st; i < en; ++i) {
		mg_match_t *q = &s->m[i];
		int t, n_fr;
		if (i + MG_SEED_PF < en) seed_prefetch(s->gi, &s->mv->a[i + MG_SEED_PF]);
		seed_lookup1(s->gi, &s->mv->a[i], &q->cr, &q->fr, &t, &n_fr);
		q->n = t, q->n_fr = n_fr;
	}
}

// With n_threads > 1 (and no merge) the index lookups, which take most of the time, are made in parallel first.
static mg_match_t *collect_matches(void *km, int *_n_m, int max_occ, const mg_idx_t *gi, mg128_v *mv, int64_t *n_a, int *rep_len, int *n_mini_pos, int32_t **mini_pos,
								   int merge, uint64_t **mb, int n_threads)
{
	int rep_st = 0, rep_en = 0, n_m, par;
	size_t i, n_mb = 0, m_mb = 0;
	int64_t *mb_off = 0;
	mg_match_t *m;
	*n_mini_pos = 0;
	*mb = 0;
	KMALLOC(km, *mini_pos, mv->n);
	m = (mg_match_t*)kmalloc(km, mv->n * sizeof(mg_match_t));
	if (gi->fz && merge) KMALLOC(km, mb_off, mv->n);
	par = (n_threads > 1 && !merge && mv->n >= MG_SEED_PAR_MIN);
	if (par) {
		seed_look_t s;
		s.gi = gi, s.mv = mv, s.m = m;
		kt_for(n_threads, seed_look_worker, &s, (mv->n + MG_SEED_PAR_CHUNK - 1) / MG_SEED_PAR_CHUNK);
	}
	for (i = 0, n_m = 0, *rep_len = 0, *n_a = 0; i < mv->n; ++i) {
		const uint64_t *cr, *fr;
		mg128_t *p = &mv->a[i];
		uint32_t q_pos = (uint32_t)p->y, q_span = p->x & 0xff;
		int t, n_fr;
		if (par) {
			cr = m[i].cr, fr = m[i].fr, t = m[i].n, n_fr = m[i].n_fr; // m[n_m] below is written after m[i] is read, as n_m <= i
		} else {
			if (i + MG_SEED_PF < mv->n) seed_prefetch(gi, &mv->a[i + MG_SEED_PF]);
			seed_lookup1(gi, p, &cr, &fr, &t, &n_fr);
		}
		if (t < max_occ && n_fr > 0) { // hits in the frozen part
			if (t == n_fr) {
				cr = fr, n_fr = 0; // and only there
			} else if (merge) { // and in the other part: merge them, as one index would list them
				if (n_mb + t > m_mb) {
					m_mb = m_mb? m_mb : 1024;
					while (m_mb < n_mb + t) m_mb <<= 1;
					KREALLOC(km, *mb, m_mb);
				}
				mg_idx_merge(fr, n_fr, cr, t - n_fr, &(*mb)[n_mb]);
				mb_off[n_m] = n_mb, n_mb += t;
				cr = 0, n_fr = 0; // set below, once *mb has stopped moving
			}
		} else n_fr = 0;
		if (t >= max_occ) {
			int en = (q_pos >> 1) + 1, st = en - q_span;
			if (st > rep_en) {
				*rep_len += rep_en - rep_st;
				rep_st = st, rep_en = en;
			} else rep_en = en;
		} else {
			mg_match_t *q = &m[n_m++];
			q->q_pos = q_pos, q->q_span = q_span, q->cr = cr, q->n = t, q->seg_id = p->y >> 32 & 0xff;
			q->fr = fr, q->n_fr = n_fr;
			q->is_tandem = 0;
			if (i > 0 && p->x>>8 == mv->a[i - 1].x>>8) q->is_tandem = 1;
			if (i < mv->n - 1 && p->x>>8 == mv->a[i + 1].x>>8) q->is_tandem = 1;
			*n_a += q->n;
			(*mini_pos)[(*n_mini_pos)++] = q_pos>>1;
		}
	}
	if (gi->fz && merge) {
		int j;
		for (j = 0; j < n_m; ++j)
			if (m[j].n > 0 && m[j].cr == 0) m[j].cr = &(*mb)[mb_off[j]];
		kfree(km, mb_off);
	}
	*rep_len += rep_en - rep_st;
	*_n_m = n_m;
	kfree(km, mv->a);
	mv->a = 0;
	return m;
}

static mg128_t *collect_seed_hits_heap(void *km, const mg_mapopt_t *opt, int max_occ, const mg_idx_t *gi, const char *qname, mg128_v *mv, int qlen, int64_t *n_a, int *rep_len,
								  int *n_mini_pos, int32_t **mini_pos)
{
	int i, n_m, heap_size = 0;
	int64_t n_for = 0, n_rev = 0;
	mg_match_t *m;
	mg128_t *a, *heap;
	uint64_t *mb;

	m = collect_matches(km, &n_m, max_occ, gi, mv, n_a, rep_len, n_mini_pos, mini_pos, 1, &mb, 1);

	heap = (mg128_t*)kmalloc(km, n_m * sizeof(mg128_t));
	a = (mg128_t*)kmalloc(km, *n_a * sizeof(mg128_t));

	for (i = 0, heap_size = 0; i < n_m; ++i) {
		if (m[i].n > 0) {
			heap[heap_size].x = m[i].cr[0];
			heap[heap_size].y = (uint64_t)i<<32;
			++heap_size;
		}
	}
	ks_heapmake_heap(heap_size, heap);
	while (heap_size > 0) {
		mg_match_t *q = &m[heap->y>>32];
		mg128_t *p;
		uint64_t r = heap->x;
		int32_t rpos = (uint32_t)r >> 1;
		// TODO: skip anchor if MG_F_NO_DIAL
		if ((r&1) == (q->q_pos&1)) { // forward strand
			p = &a[n_for++];
			p->x = r>>32<<33 | rpos;
		} else { // reverse strand; TODO: more testing needed for this block
			p = &a[(*n_a) - (++n_rev)];
			p->x = r>>32<<33 | 1ULL<<32 | (gi->g->seg[r>>32].len - (rpos + 1 - q->q_span) - 1);
		}
		p->y = (uint64_t)q->q_span << 32 | q->q_pos >> 1;
		p->y |= (uint64_t)q->seg_id << MG_SEED_SEG_SHIFT;
		if (q->is_tandem) p->y |= MG_SEED_TANDEM;
		p->y |= (uint64_t)(q->n < 255? q->n : 255) << MG_SEED_OCC_SHIFT;
		// update the heap
		if ((uint32_t)heap->y < q->n - 1) {
			++heap[0].y;
			heap[0].x = m[heap[0].y>>32].cr[(uint32_t)heap[0].y];
		} else {
			heap[0] = heap[heap_size - 1];
			--heap_size;
		}
		ks_heapdown_heap(0, heap_size, heap);
	}
	kfree(km, m);
	kfree(km, mb);
	kfree(km, heap);

	// reverse anchors on the reverse strand, as they are in the descending order
	if (*n_a > n_for + n_rev) {
		memmove(a + n_for, a + (*n_a) - n_rev, n_rev * sizeof(mg128_t));
		*n_a = n_for + n_rev;
	}
	return a;
}

static inline void seed_hits_prefetch(const mg_match_t *q)
{
	if (q->n - q->n_fr > 1) __builtin_prefetch(q->cr); // a single hit is in the hash table itself
	if (q->n_fr > 1) __builtin_prefetch(q->fr);
}

// the anchors of match q, written to a[]; returns how many
static inline int64_t seed_hits1(const mg_mapopt_t *opt, const mg_idx_t *gi, const char *qname, const mg_match_t *q, mg128_t *a)
{
	uint32_t k, ir = 0, jf = 0;
	int64_t n = 0;
	for (k = 0; k < q->n; ++k) {
		uint64_t r = next_hit(q, &ir, &jf);
		int32_t rpos = (uint32_t)r >> 1;
		mg128_t *p;
		if (qname && (opt->flag & MG_M_NO_DIAG)) {
			const gfa_seg_t *s = &gi->g->seg[r>>32];
			const char *gname = s->snid >= 0 && gi->g->sseq? gi->g->sseq[s->snid].name : s->name;
			int32_t g_pos;
			if (s->snid >= 0 && gi->g->sseq)
				gname = gi->g->sseq[s->snid].name, g_pos = s->soff + (uint32_t)r;
			else
				gname = s->name, g_pos = (uint32_t)r;
			if (g_pos == q->q_pos && strcmp(qname, gname) == 0)
				continue;
		}
		p = &a[n++];
		if ((r&1) == (q->q_pos&1)) // forward strand
			p->x = r>>32<<33 | rpos;
		else // reverse strand
			p->x = r>>32<<33 | 1ULL<<32 | (gi->g->seg[r>>32].len - (rpos + 1 - q->q_span) - 1);
		p->y = (uint64_t)q->q_span << 32 | q->q_pos >> 1;
		p->y |= (uint64_t)q->seg_id << MG_SEED_SEG_SHIFT;
		if (q->is_tandem) p->y |= MG_SEED_TANDEM;
		p->y |= (uint64_t)(q->n < 255? q->n : 255) << MG_SEED_OCC_SHIFT;
	}
	return n;
}

typedef struct { // the anchors of matches [k*MG_SEED_PAR_CHUNK, (k+1)*MG_SEED_PAR_CHUNK), written from a[off[k]]
	const mg_mapopt_t *opt;
	const mg_idx_t *gi;
	const char *qname;
	const mg_match_t *m;
	int n_m;
	const int64_t *off;
	int64_t *cnt;
	mg128_t *a;
} seed_hit_t;

static void seed_hit_worker(void *data, long k, int tid) // kt_for() callback
{
	seed_hit_t *s = (seed_hit_t*)data;
	int i, st = k * MG_SEED_PAR_CHUNK, en = st + MG_SEED_PAR_CHUNK < s->n_m? st + MG_SEED_PAR_CHUNK : s->n_m;
	int64_t n = 0;
	for (i = st; i < en; ++i) {
		if (i + MG_SEED_PF < en) seed_hits_prefetch(&s->m[i + MG_SEED_PF]);
		n += seed_hits1(s->opt, s->gi, s->qname, &s->m[i], &s->a[s->off[k] + n]);
	}
	s->cnt[k] = n;
}

static __thread double seed_dbg_rt[3]; // --dbg-qname: wall time of collect_seed_hits()'s lookups, anchors and sorting

// With n_threads > 1 the anchors are made and sorted in parallel, into the same array.
static mg128_t *collect_seed_hits(mg_tbuf_t *b, const mg_mapopt_t *opt, int max_occ, const mg_idx_t *gi, const char *qname, mg128_v *mv, int qlen, int64_t *n_a, int *rep_len,
								  int *n_mini_pos, int32_t **mini_pos, int n_threads)
{
	void *km = b->km;
	int i, n_m;
	mg_match_t *m;
	mg128_t *a;
	uint64_t *mb;
	if (mv->n < MG_SEED_PAR_MIN) n_threads = 1;
	double rt = (mg_dbg_flag & MG_DBG_QNAME)? realtime() : 0.0, rt1;
	m = collect_matches(km, &n_m, max_occ, gi, mv, n_a, rep_len, n_mini_pos, mini_pos, 0, &mb, n_threads);
	if (mg_dbg_flag & MG_DBG_QNAME) rt1 = realtime(), seed_dbg_rt[0] = rt1 - rt, rt = rt1;
	a = (mg128_t*)kmalloc(km, *n_a * sizeof(mg128_t));
	if (n_threads > 1) { // each chunk of matches writes its anchors where they would start if none were left out, then they are moved together
		int k, n_chunk = (n_m + MG_SEED_PAR_CHUNK - 1) / MG_SEED_PAR_CHUNK;
		int64_t *off, *cnt, x;
		seed_hit_t s;
		KMALLOC(km, off, n_chunk + 1);
		KMALLOC(km, cnt, n_chunk + 1);
		for (i = 0, x = 0; i < n_m; ++i) {
			if (i % MG_SEED_PAR_CHUNK == 0) off[i / MG_SEED_PAR_CHUNK] = x;
			x += m[i].n;
		}
		s.opt = opt, s.gi = gi, s.qname = qname, s.m = m, s.n_m = n_m, s.off = off, s.cnt = cnt, s.a = a;
		kt_for(n_threads, seed_hit_worker, &s, n_chunk);
		for (k = 0, *n_a = 0; k < n_chunk; ++k) {
			if (off[k] != *n_a) memmove(&a[*n_a], &a[off[k]], cnt[k] * sizeof(mg128_t));
			*n_a += cnt[k];
		}
		kfree(km, off); kfree(km, cnt);
	} else {
		for (i = 0, *n_a = 0; i < n_m; ++i) {
			if (i + MG_SEED_PF < n_m) seed_hits_prefetch(&m[i + MG_SEED_PF]);
			*n_a += seed_hits1(opt, gi, qname, &m[i], &a[*n_a]);
		}
	}
	kfree(km, m);
	kfree(km, mb);
	if (mg_dbg_flag & MG_DBG_QNAME) rt1 = realtime(), seed_dbg_rt[1] = rt1 - rt, rt = rt1;
	radix_sort_128x_par(a, a + (*n_a), n_threads);
	if (mg_dbg_flag & MG_DBG_QNAME) seed_dbg_rt[2] = realtime() - rt;
	return a;
}

static void mm_fix_bad_ends(const mg128_t *a, int32_t lc_max_occ, int32_t lc_max_trim, int32_t *as, int32_t *cnt)
{
	int32_t i, k, as0 = *as, cnt0 = *cnt;
	for (i = as0 + cnt0 - 1, k = 0; k < lc_max_trim && k < cnt0; ++k, --i)
		if (a[i].y>>MG_SEED_OCC_SHIFT <= lc_max_occ)
			break;
	*cnt -= k;
	for (i = as0, k = 0; k < *cnt && k < lc_max_trim; ++i, ++k)
		if (a[i].y>>MG_SEED_OCC_SHIFT <= lc_max_occ)
			break;
	*as += k, *cnt -= k;
}

static void mm_fix_bad_ends_alt(const mg128_t *a, int32_t score, int bw, int min_match, int32_t *as, int32_t *cnt)
{
	int32_t i, l, m, as0 = *as, cnt0 = *cnt;
	if (cnt0 < 3) return;
	m = l = a[as0].y >> 32 & 0xff;
	for (i = as0 + 1; i < as0 + cnt0 - 1; ++i) {
		int32_t lq, lr, min, max;
		int32_t q_span = a[i].y >> 32 & 0xff;
		lr = (int32_t)a[i].x - (int32_t)a[i-1].x;
		lq = (int32_t)a[i].y - (int32_t)a[i-1].y;
		min = lr < lq? lr : lq;
		max = lr > lq? lr : lq;
		if (max - min > l >> 1) *as = i;
		l += min;
		m += min < q_span? min : q_span;
		if (l >= bw << 1 || (m >= min_match && m >= bw) || m >= score>>1) break;
	}
	*cnt = as0 + cnt0 - *as;
	m = l = a[as0 + cnt0 - 1].y >> 32 & 0xff;
	for (i = as0 + cnt0 - 2; i > *as; --i) {
		int32_t lq, lr, min, max;
		int32_t q_span = a[i+1].y >> 32 & 0xff;
		lr = (int32_t)a[i+1].x - (int32_t)a[i].x;
		lq = (int32_t)a[i+1].y - (int32_t)a[i].y;
		min = lr < lq? lr : lq;
		max = lr > lq? lr : lq;
		if (max - min > l >> 1) *cnt = i + 1 - *as;
		l += min;
		m += min < q_span? min : q_span;
		if (l >= bw << 1 || (m >= min_match && m >= bw) || m >= score>>1) break;
	}
}

static int *collect_long_gaps(void *km, int as1, int cnt1, mg128_t *a, int min_gap, int *n_)
{
	int i, n, *K;
	*n_ = 0;
	for (i = 1, n = 0; i < cnt1; ++i) { // count the number of gaps longer than min_gap
		int gap = ((int32_t)a[as1 + i].y - a[as1 + i - 1].y) - ((int32_t)a[as1 + i].x - a[as1 + i - 1].x);
		if (gap < -min_gap || gap > min_gap) ++n;
	}
	if (n <= 1) return 0;
	K = (int*)kmalloc(km, n * sizeof(int));
	for (i = 1, n = 0; i < cnt1; ++i) { // store the positions of long gaps
		int gap = ((int32_t)a[as1 + i].y - a[as1 + i - 1].y) - ((int32_t)a[as1 + i].x - a[as1 + i - 1].x);
		if (gap < -min_gap || gap > min_gap)
			K[n++] = i;
	}
	*n_ = n;
	return K;
}

static void mm_filter_bad_seeds(void *km, int as1, int cnt1, mg128_t *a, int min_gap, int diff_thres, int max_ext_len, int max_ext_cnt)
{
	int max_st, max_en, n, i, k, max, *K;
	K = collect_long_gaps(km, as1, cnt1, a, min_gap, &n);
	if (K == 0) return;
	max = 0, max_st = max_en = -1;
	for (k = 0;; ++k) { // traverse long gaps
		int gap, l, n_ins = 0, n_del = 0, qs, rs, max_diff = 0, max_diff_l = -1;
		if (k == n || k >= max_en) {
			if (max_en > 0)
				for (i = K[max_st]; i < K[max_en]; ++i)
					a[as1 + i].y |= MG_SEED_IGNORE;
			max = 0, max_st = max_en = -1;
			if (k == n) break;
		}
		i = K[k];
		gap = ((int32_t)a[as1 + i].y - (int32_t)a[as1 + i - 1].y) - (int32_t)(a[as1 + i].x - a[as1 + i - 1].x);
		if (gap > 0) n_ins += gap;
		else n_del += -gap;
		qs = (int32_t)a[as1 + i - 1].y;
		rs = (int32_t)a[as1 + i - 1].x;
		for (l = k + 1; l < n && l <= k + max_ext_cnt; ++l) {
			int j = K[l], diff;
			if ((int32_t)a[as1 + j].y - qs > max_ext_len || (int32_t)a[as1 + j].x - rs > max_ext_len) break;
			gap = ((int32_t)a[as1 + j].y - (int32_t)a[as1 + j - 1].y) - (int32_t)(a[as1 + j].x - a[as1 + j - 1].x);
			if (gap > 0) n_ins += gap;
			else n_del += -gap;
			diff = n_ins + n_del - abs(n_ins - n_del);
			if (max_diff < diff)
				max_diff = diff, max_diff_l = l;
		}
		if (max_diff > diff_thres && max_diff > max)
			max = max_diff, max_st = k, max_en = max_diff_l;
	}
	kfree(km, K);
}

static void mm_filter_bad_seeds_alt(void *km, int as1, int cnt1, mg128_t *a, int min_gap, int max_ext)
{
	int n, k, *K;
	K = collect_long_gaps(km, as1, cnt1, a, min_gap, &n);
	if (K == 0) return;
	for (k = 0; k < n;) {
		int i = K[k], l;
		int gap1 = ((int32_t)a[as1 + i].y - (int32_t)a[as1 + i - 1].y) - ((int32_t)a[as1 + i].x - (int32_t)a[as1 + i - 1].x);
		int re1 = (int32_t)a[as1 + i].x;
		int qe1 = (int32_t)a[as1 + i].y;
		gap1 = gap1 > 0? gap1 : -gap1;
		for (l = k + 1; l < n; ++l) {
			int j = K[l], gap2, q_span_pre, rs2, qs2, m;
			if ((int32_t)a[as1 + j].y - qe1 > max_ext || (int32_t)a[as1 + j].x - re1 > max_ext) break;
			gap2 = ((int32_t)a[as1 + j].y - (int32_t)a[as1 + j - 1].y) - (int32_t)(a[as1 + j].x - a[as1 + j - 1].x);
			q_span_pre = a[as1 + j - 1].y >> 32 & 0xff;
			rs2 = (int32_t)a[as1 + j - 1].x + q_span_pre;
			qs2 = (int32_t)a[as1 + j - 1].y + q_span_pre;
			m = rs2 - re1 < qs2 - qe1? rs2 - re1 : qs2 - qe1;
			gap2 = gap2 > 0? gap2 : -gap2;
			if (m > gap1 + gap2) break;
			re1 = (int32_t)a[as1 + j].x;
			qe1 = (int32_t)a[as1 + j].y;
			gap1 = gap2;
		}
		if (l > k + 1) {
			int j, end = K[l - 1];
			for (j = K[k]; j < end; ++j)
				a[as1 + j].y |= MG_SEED_IGNORE;
			a[as1 + end].y |= MG_SEED_FIXED;
		}
		k = l;
	}
	kfree(km, K);
}

/*
 * The clean-up of the lchains after linear chaining: with fix (more than one lchain), the ends of each are trimmed and
 * its bad seeds flagged, and an lchain left with fewer than min_lc_cnt anchors is dropped; then the anchors of each
 * kept lchain get their minimizer index. All of this reads and writes only the anchors of the lchain itself, and
 * the lchains hold disjoint ranges of a[], so the lchains can be cleaned in any order, on any thread; only dropping
 * them is done afterwards, in order.
 */
#ifndef MG_CLEAN_PAR_MIN_A
#define MG_CLEAN_PAR_MIN_A 0x10000 // clean the lchains of fewer anchors than this in one thread
#endif
#ifndef MG_CLEAN_CHUNK
#define MG_CLEAN_CHUNK     64      // lchains per task
#endif

static int lc_clean1(void *km, const mg_mapopt_t *opt, mg_lchain_t *p, mg128_t *a, int fix, int32_t n_mini_pos, const int32_t *mini_pos)
{
	if (fix) {
		int32_t cnt = p->cnt, off = p->off, q_span;
		mm_fix_bad_ends(a, opt->lc_max_occ, opt->lc_max_trim, &off, &cnt);
		mm_fix_bad_ends_alt(a, p->score, opt->bw, 100, &off, &cnt);
		mm_filter_bad_seeds(km, off, cnt, a, 10, 40, opt->max_gap>>1, 10);
		mm_filter_bad_seeds_alt(km, off, cnt, a, 30, opt->max_gap>>1);
		p->off = off, p->cnt = cnt;
		if (cnt < opt->min_lc_cnt) return 0;
		q_span = a[p->off].y>>32 & 0xff;
		p->rs = (int32_t)a[p->off].x + 1 - q_span;
		p->qs = (int32_t)a[p->off].y + 1 - q_span;
		p->re = (int32_t)a[p->off + p->cnt - 1].x + 1;
		p->qe = (int32_t)a[p->off + p->cnt - 1].y + 1;
	}
	mg_update_anchors(p->cnt, &a[p->off], n_mini_pos, mini_pos);
	return 1;
}

typedef struct {
	const mg_mapopt_t *opt;
	mg_lchain_t *lc;
	uint8_t *keep;
	mg128_t *a;
	int32_t n_lc, fix, n_mini_pos;
	const int32_t *mini_pos;
} lc_clean_t;

static void lc_clean_worker(void *data, long k, int tid) // kt_for() callback: lchains [k*MG_CLEAN_CHUNK, (k+1)*MG_CLEAN_CHUNK)
{
	lc_clean_t *c = (lc_clean_t*)data;
	int32_t i, st = k * MG_CLEAN_CHUNK, en = st + MG_CLEAN_CHUNK < c->n_lc? st + MG_CLEAN_CHUNK : c->n_lc;
	for (i = st; i < en; ++i) // km = 0: kmalloc() is malloc(), as the query's arena is not thread-safe
		c->keep[i] = lc_clean1(0, c->opt, &c->lc[i], c->a, c->fix, c->n_mini_pos, c->mini_pos);
}

static int32_t lc_clean(void *km, const mg_mapopt_t *opt, int32_t n_lc, mg_lchain_t *lc, mg128_t *a, int32_t n_mini_pos, const int32_t *mini_pos, int n_threads)
{
	int32_t i, n_lc_new = 0;
	int64_t n_a = 0;
	for (i = 0; i < n_lc; ++i) n_a += lc[i].cnt;
	if (n_threads > 1 && n_lc > MG_CLEAN_CHUNK && n_a >= MG_CLEAN_PAR_MIN_A) {
		lc_clean_t c;
		c.opt = opt, c.lc = lc, c.a = a, c.n_lc = n_lc, c.fix = (n_lc > 1), c.n_mini_pos = n_mini_pos, c.mini_pos = mini_pos;
		KMALLOC(km, c.keep, n_lc);
		kt_for(n_threads, lc_clean_worker, &c, (n_lc + MG_CLEAN_CHUNK - 1) / MG_CLEAN_CHUNK);
		for (i = 0; i < n_lc; ++i)
			if (c.keep[i]) lc[n_lc_new++] = lc[i];
		kfree(km, c.keep);
	} else {
		for (i = 0; i < n_lc; ++i)
			if (lc_clean1(km, opt, &lc[i], a, (n_lc > 1), n_mini_pos, mini_pos))
				lc[n_lc_new++] = lc[i];
	}
	return n_lc_new;
}

typedef struct { // --dbg-qname: the clocks of a query's stages
	double rt;               // wall clock at the start of the stage
	int64_t cpu;             // CPU time of this thread at the start of the stage, in ns
	volatile int64_t cpu_ns; // CPU time of the threads the stage's kt_for() calls started, in ns
} mg_dbg_clk_t;

static void dbg_clk_start(mg_dbg_clk_t *c)
{
	c->rt = realtime(), c->cpu = kt_thread_cpu_ns(), c->cpu_ns = 0;
	kt_for_cpu_ns = &c->cpu_ns;
}

// Q<stage>  qname:start-end (the piece of the contig)  wall  CPU (all threads)  threads given  time since start
static void print_time(mg_dbg_clk_t *c, int stage, const char *qname, int32_t off, int32_t qlen, int nt)
{
	double rt = realtime();
	int64_t cpu = kt_thread_cpu_ns();
	fprintf(stderr, "Q%d\t%s:%d-%d\t%.3f\t%.3f\t%d\t%.3f\n", stage, qname, off, off + qlen, rt - c->rt, (cpu - c->cpu + c->cpu_ns) * 1e-9,
			nt, rt - mg_realtime0);
	c->rt = rt, c->cpu = cpu, c->cpu_ns = 0;
}

void mg_map_frag(const mg_idx_t *gi, int n_segs, const int *qlens, const char **seqs, mg_gchains_t **gcs, mg_tbuf_t *b, const mg_mapopt_t *opt, const char *qname)
{
	int i, l, rep_len, qlen_sum, n_lc, n_gc, n_mini_pos;
	int max_chain_gap_qry, max_chain_gap_ref, is_splice = !!(opt->flag & MG_M_SPLICE), is_sr = !!(opt->flag & MG_M_SR);
	uint32_t hash;
	int64_t n_a, n_a_dbg[2] = {0,0};
	int32_t n_lc_dbg = 0;
	mg_lc_stat_t lc_st = {0,0,0.0,0.0}, lc_st2 = {0,0,0.0,0.0};
	uint64_t *u;
	int32_t *mini_pos;
	mg128_t *a;
	mg128_v mv = {0,0,0};
	mg_lchain_t *lc;
	char *seq_cat = 0;
	const char *qseq_cat;
	km_stat_t kmst;
	float tmp, chn_pen_gap, chn_pen_skip;
	mg_dbg_clk_t clk;
	int nt_dbg = 1;
	double rt_sk = 0.0, rt_cl = 0.0; // --dbg-qname: wall time of sketching; start of Q2's work after any re-chaining
	mg_gc_rescue_t gc_rescue;

	for (i = 0, qlen_sum = 0; i < n_segs; ++i)
		qlen_sum += qlens[i], gcs[i] = 0;

	if (qlen_sum == 0 || n_segs <= 0 || n_segs > MG_MAX_SEG) return;
	if (opt->max_qlen > 0 && qlen_sum > opt->max_qlen) return;

	hash  = qname? kh_hash_str(qname) : 0;
	hash ^= kh_hash_uint32(qlen_sum) + kh_hash_uint32(opt->seed);
	hash  = kh_hash_uint32(hash);

	if (mg_dbg_flag & MG_DBG_QNAME) dbg_clk_start(&clk);
	collect_minimizers(b->km, opt, gi, n_segs, qlens, seqs, &mv, mg_par_threads(b, opt, qlen_sum));
	if (opt->q_occ_frac > 0.0f) mm_seed_mz_flt(b->km, &mv, opt->occ_max1, opt->q_occ_frac, mg_par_threads(b, opt, qlen_sum));
	if (opt->q_anchor_max > 0) mm_seed_mz_flt_anchors(b->km, gi, &mv, opt->occ_max1, opt->q_anchor_max, mg_par_threads(b, opt, qlen_sum));
	if (mg_dbg_flag & MG_DBG_QNAME) rt_sk = realtime() - clk.rt;
	if (opt->flag & MG_M_HEAP_SORT) a = collect_seed_hits_heap(b->km, opt, opt->occ_max1, gi, qname, &mv, qlen_sum, &n_a, &rep_len, &n_mini_pos, &mini_pos);
	else a = collect_seed_hits(b, opt, opt->occ_max1, gi, qname, &mv, qlen_sum, &n_a, &rep_len, &n_mini_pos, &mini_pos, mg_par_threads(b, opt, qlen_sum));
	if (mv.a) kfree(b->km, mv.a);
	mv.a = 0;

	if (mg_dbg_flag & MG_DBG_SEED) {
		fprintf(stderr, "RS\t%d\n", rep_len);
		for (i = 0; i < n_a; ++i)
			fprintf(stderr, "SD\t%s\t%d\t%c\t%d\t%d\t%d\n", gi->g->seg[a[i].x>>33].name, (int32_t)a[i].x, "+-"[a[i].x>>32&1], (int32_t)a[i].y, (int32_t)(a[i].y>>32&0xff),
					i == 0? 0 : ((int32_t)a[i].y - (int32_t)a[i-1].y) - ((int32_t)a[i].x - (int32_t)a[i-1].x));
	}

	// set max chaining gap on the query and the reference sequence
	if (is_sr)
		max_chain_gap_qry = qlen_sum > opt->max_gap? qlen_sum : opt->max_gap;
	else max_chain_gap_qry = opt->max_gap;
	if (opt->max_gap_ref > 0) {
		max_chain_gap_ref = opt->max_gap_ref; // always honor mg_mapopt_t::max_gap_ref if set
	} else if (opt->max_frag_len > 0) {
		max_chain_gap_ref = opt->max_frag_len - qlen_sum;
		if (max_chain_gap_ref < opt->max_gap) max_chain_gap_ref = opt->max_gap;
	} else max_chain_gap_ref = opt->max_gap;

	tmp = expf(-opt->div * gi->k);
	chn_pen_gap = opt->chn_pen_gap * tmp;
	chn_pen_skip = opt->chn_pen_skip * tmp;

	if (mg_dbg_flag & MG_DBG_QNAME) print_time(&clk, 0, qname, b->dbg_off, qlen_sum, 1), n_a_dbg[0] = n_a;
	if (n_a == 0) {
		if (a) kfree(b->km, a);
		a = 0, n_lc = 0, u = 0;
	} else {
		if (opt->flag & MG_M_RMQ) {
			nt_dbg = mg_lc_threads(b, opt, qlen_sum, n_a);
			a = mg_lchain_rmq(opt->max_gap, opt->max_gap_pre, opt->bw, opt->max_lc_skip, opt->rmq_size_cap, opt->min_lc_cnt, opt->min_lc_score,
							  chn_pen_gap, chn_pen_skip, n_a, a, &n_lc, &u, b->km, nt_dbg);
		} else {
			a = mg_lchain_dp(max_chain_gap_ref, max_chain_gap_qry, opt->bw, opt->max_lc_skip, opt->max_lc_iter, opt->min_lc_cnt, opt->min_lc_score,
							 chn_pen_gap, chn_pen_skip, is_splice, n_segs, n_a, a, &n_lc, &u, b->km);
		}
	}
	if (mg_dbg_flag & MG_DBG_QNAME) print_time(&clk, 1, qname, b->dbg_off, qlen_sum, nt_dbg), nt_dbg = 1, n_lc_dbg = n_lc, lc_st = mg_lc_stat;

	if (opt->bw_long > opt->bw && (opt->flag & (MG_M_SPLICE|MG_M_SR)) == 0 && n_segs == 1 && n_lc > 1) { // re-chain/long-join for long sequences
		int32_t st = (int32_t)a[0].y, en = (int32_t)a[(int32_t)u[0] - 1].y;
		if (qlen_sum - (en - st) > opt->rmq_rescue_size || qlen_sum - (en - st) > qlen_sum * opt->rmq_rescue_ratio) {
			int32_t i;
			for (i = 0, n_a = 0; i < n_lc; ++i) n_a += (int32_t)u[i];
			n_a_dbg[1] = n_a;
			kfree(b->km, u);
			radix_sort_128x_par(a, a + n_a, mg_par_threads(b, opt, qlen_sum));
			nt_dbg = -mg_lc_threads(b, opt, qlen_sum, n_a); // negative: the query was chained again
			a = mg_lchain_rmq(opt->max_gap, opt->max_gap_pre, opt->bw_long, opt->max_lc_skip, opt->rmq_size_cap, opt->min_lc_cnt, opt->min_lc_score,
							  chn_pen_gap, chn_pen_skip, n_a, a, &n_lc, &u, b->km, -nt_dbg);
			if (mg_dbg_flag & MG_DBG_QNAME) lc_st2 = mg_lc_stat;
		}
	}

	b->frag_gap = max_chain_gap_ref;
	if (mg_dbg_flag & MG_DBG_QNAME) rt_cl = realtime();

	if (n_lc) {
		lc = mg_lchain_gen(b->km, hash, qlen_sum, n_lc, u, a);
		n_lc = lc_clean(b->km, opt, n_lc, lc, a, n_mini_pos, mini_pos, mg_par_threads(b, opt, qlen_sum));
	} else lc = 0;
	kfree(b->km, mini_pos);
	kfree(b->km, u);
	if (mg_dbg_flag & MG_DBG_QNAME) {
		print_time(&clk, 2, qname, b->dbg_off, qlen_sum, nt_dbg);
		// minimizers, anchors, lchains after Q1, anchors in them (if chained again), lchains after Q2, repetitive length,
		// Q1's runs and anchors in the longest one, wall time of Q0's sketching and of Q2 after any re-chaining, and of
		// Q0's lookups, anchors and sorting, and of the DP and the backtracking of Q1 and of Q2's re-chaining
		fprintf(stderr, "QA\t%s:%d-%d\t%ld\t%ld\t%d\t%ld\t%d\t%d\t%ld\t%ld\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\n", qname, b->dbg_off, b->dbg_off + qlen_sum,
				(long)mv.n, (long)n_a_dbg[0], n_lc_dbg, (long)n_a_dbg[1], n_lc, rep_len, (long)lc_st.n_grp, (long)lc_st.n_max, rt_sk, clk.rt - rt_cl,
				seed_dbg_rt[0], seed_dbg_rt[1], seed_dbg_rt[2], lc_st.t_fill, lc_st.t_bt, lc_st2.t_fill, lc_st2.t_bt);
	}

	if (mg_dbg_flag & MG_DBG_LCHAIN)
		mg_print_lchain(stdout, gi, n_lc, lc, a, qname);

	if (n_segs == 1) {
		qseq_cat = seqs[0];
	} else {
		KMALLOC(b->km, seq_cat, qlen_sum);
		for (i = l = 0; i < n_segs; ++i) {
			memcpy(&seq_cat[l], seqs[i], qlens[i]);
			l += qlens[i];
		}
		qseq_cat = seq_cat;
	}
	gc_rescue.mask_level = opt->mask_level, gc_rescue.pri_ratio = opt->pri_ratio, gc_rescue.min_diff = gi->k * 2;
	gc_rescue.best_n = (opt->flag & MG_M_PRINT_2ND)? opt->best_n : 0; // a secondary chain that is not printed is as good as filtered
	gc_rescue.min_gc_cnt = opt->min_gc_cnt, gc_rescue.min_gc_score = opt->min_gc_score; // as mg_gchain_gen(), mg_gchain_set_parent() and mg_gchain_flt_sub() get them below
	nt_dbg = mg_par_threads(b, opt, qlen_sum);
	n_gc = mg_gchain1_dp(b->km, gi->g, &n_lc, lc, qlen_sum, opt->bw_long, opt->bw_long, opt->bw_long, opt->max_gc_skip, opt->ref_bonus,
						 chn_pen_gap, chn_pen_skip, opt->gc_mask_level >= 0.0f? opt->gc_mask_level : opt->mask_level, opt->gc_max_del, opt->gc_del_cap, a, &u,
						 opt->gc_rescue? &gc_rescue : 0, nt_dbg);
	if (mg_dbg_flag & MG_DBG_QNAME) {
		const mg_gc1_stat_t *st = &mg_gc1_stat;
		print_time(&clk, 3, qname, b->dbg_off, qlen_sum, nt_dbg);
		fprintf(stderr, "QD\t%s:%d-%d\t%d\t%d\t%d\t%.3f\t%.3f\t%.3f\t%d\t%.3f\t%ld\t%ld\t%ld\t%ld\t%.3f\t%d\t%.3f\n", qname, b->dbg_off, b->dbg_off + qlen_sum,
				st->n_lc, st->n_ext, st->nt, st->rt, st->t_spec, st->cpu_spec, st->n_serial, st->cpu_serial,
				(long)st->n_spec, (long)st->n_miss, (long)st->dst_spec, (long)st->dst_dp, st->cpu_max, st->n_src, st->cpu_src);
	}
	nt_dbg = mg_par_threads(b, opt, qlen_sum);
	gcs[0] = mg_gchain_gen(0, b->km, gi->g, gi->es, n_gc, u, lc, a, hash, opt->min_gc_cnt, opt->min_gc_score, opt->gdp_max_ed, opt->gdp_drop, opt->gdp_max_iter, n_segs, qseq_cat,
						   nt_dbg); // the gap-count threshold is inside
	if (mg_dbg_flag & MG_DBG_QNAME) print_time(&clk, 4, qname, b->dbg_off, qlen_sum, nt_dbg);
	gcs[0]->rep_len = rep_len;
	kfree(b->km, a);
	kfree(b->km, lc);
	kfree(b->km, u);
	if (b->km && seq_cat == 0) mg_tbuf_trim_km(b, opt, 1, qname);

	mg_gchain_set_parent(b->km, opt->mask_level, gcs[0]->n_gc, gcs[0]->gc, opt->sub_diff, 0);
	mg_gchain_flt_sub(opt->pri_ratio, gi->k * 2, opt->best_n, gcs[0]->n_gc, gcs[0]->gc);
	mg_gchain_drop_flt(b->km, gcs[0]);
	mg_gchain_set_mapq(b->km, gcs[0], qlen_sum, mv.n, opt->min_gc_score);
	nt_dbg = opt->par_align? mg_par_threads(b, opt, qlen_sum) : 1;
	if ((opt->flag&MG_M_CIGAR) && n_segs == 1) {
		mg_gchain_cigar(b->km, gi->g, gi->es, qseq_cat, gcs[0], qname, opt, nt_dbg);
		if (!(opt->flag&MG_M_NO_DS))
			mg_gchain_gen_ds(b->km, gi->g, gi->es, qseq_cat, gcs[0]);
	}
	if (gcs[0] && (int64_t)gcs[0]->n_a > 2LL * gcs[0]->n_lc
		&& !(opt->flag & (MG_M_WRITE_LCHAIN | MG_M_WRITE_MZ))
		&& !(mg_dbg_flag & MG_DBG_LCHAIN)
		&& !((opt->flag & MG_M_GGEN) && !(opt->flag & MG_M_CIGAR))) {
		mg_gchains_t *gt = gcs[0];
		int32_t j, na = 0;
		for (j = 0; j < gt->n_lc; ++j) {
			mg_llchain_t *lj = &gt->lc[j];
			int32_t off0 = lj->off, cnt0 = lj->cnt;
			lj->off = na;
			if (cnt0 == 1) {
				gt->a[na++] = gt->a[off0];
			} else if (cnt0 >= 2) {
				gt->a[na++] = gt->a[off0];
				gt->a[na++] = gt->a[off0 + cnt0 - 1];
				lj->cnt = 2;
			}
		}
		gt->n_a = na;
		if (na > 0) gt->a = (mg128_t*)krealloc(gt->km, gt->a, (size_t)na * sizeof(mg128_t));
		else { kfree(gt->km, gt->a); gt->a = 0; }
	}
	if (seq_cat) kfree(b->km, seq_cat);
	if (mg_dbg_flag & MG_DBG_QNAME) {
		print_time(&clk, 5, qname, b->dbg_off, qlen_sum, nt_dbg);
		kt_for_cpu_ns = 0;
	}

	if (b->km) {
		if (mg_dbg_flag & MG_DBG_QNAME) {
			km_stat(b->km, &kmst);
			fprintf(stderr, "QM\t%s\t%d\tcap=%ld,nCore=%ld,largest=%ld\n", qname, qlen_sum, kmst.capacity, kmst.n_cores, kmst.largest);
		}
		mg_tbuf_trim_km(b, opt, 1, qname);
	}
}

mg_gchains_t *mg_map(const mg_idx_t *gi, int qlen, const char *seq, mg_tbuf_t *b, const mg_mapopt_t *opt, const char *qname)
{
	mg_gchains_t *gcs;
	mg_map_frag(gi, 1, &qlen, &seq, &gcs, b, opt, qname);
	return gcs;
}
