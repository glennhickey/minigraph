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

const uint64_t *mg_idx_get(const mg_idx_t *gi, uint64_t minier, int *n)
{
	int mask = (1<<gi->b) - 1;
	mg_idx_bucket_t *b = &gi->B[minier&mask];
	return mg_idx_hget(b->h, b->p, gi->b, minier, n);
}

void mg_idx_prefetch(const mg_idx_t *gi, uint64_t minier) // ask for the cache lines mg_idx_get(gi, minier) probes first
{
	const mg_idx_bucket_t *b = &gi->B[minier & ((1U<<gi->b) - 1)];
	const idxhash_t *h = (const idxhash_t*)b->h;
	if (h && h->keys) {
		khint_t i = __kh_h2b(idx_hash(minier>>gi->b<<1), h->bits);
		__builtin_prefetch(&h->used[i>>5]);
		__builtin_prefetch(&h->keys[i]);
	}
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

typedef struct {
	mg_idx_t *gi;
	int n_threads;
	const int32_t *sel; // the segments to index, or all of them if n_sel < 0
	int32_t n_sel;
	const mg_idx_t *fz; // the frozen part, whose counts occ includes
	mg128_v *buf; // n_threads scratch arrays for mg_sketch()
	mg128_v *tb;  // n_threads<<b arrays; thread t appends to tb[t<<b|bucket]
	mg64_v *occ;  // n_threads occurrence histograms
	mg64_v *occ_fz; // n_threads histograms of the frozen counts that occ moves up, for the minimizers in both parts
} idx_step_t;

static void worker_sketch(void *data, long i, int tid)
{
	idx_step_t *s = (idx_step_t*)data;
	int32_t sid = s->n_sel >= 0? s->sel[i] : i;
	const gfa_seg_t *seg = &s->gi->g->seg[sid];
	mg128_v *a = &s->buf[tid], *tb = &s->tb[(size_t)tid << s->gi->b];
	int mask = (1<<s->gi->b) - 1;
	size_t j;
	a->n = 0;
	mg_sketch(0, seg->seq, seg->len, s->gi->w, s->gi->k, sid, a);
	for (j = 0; j < a->n; ++j) {
		mg128_v *p = &tb[a->a[j].x>>8&mask];
		kv_push(mg128_t, 0, *p, a->a[j]);
	}
}

static inline void occ_inc(mg64_v *occ, size_t n)
{
	if (n >= occ->n) {
		int32_t m = occ->n;
		occ->n = n + 1;
		kroundup32(occ->n);
		KREALLOC(0, occ->a, occ->n);
		memset(&occ->a[m], 0, (occ->n - m) * sizeof(uint64_t));
	}
	++occ->a[n];
}

static void worker_post(void *data, long i, int tid)
{
	idx_step_t *s = (idx_step_t*)data;
	mg_idx_bucket_t *b = &s->gi->B[i];
	mg64_v *occ = &s->occ[tid];
	const mg_idx_bucket_t *fb = s->fz? &s->fz->B[i] : 0;
	size_t j, n, tot = 0;
	int t;
	for (t = 0; t < s->n_threads; ++t) // gather the pieces of bucket i from all threads
		tot += s->tb[(size_t)t << s->gi->b | i].n;
	if (tot == 0) return;
	if (s->n_threads == 1) {
		b->a = s->tb[i], s->tb[i].a = 0;
	} else {
		KMALLOC(0, b->a.a, tot);
		for (t = 0, b->a.n = 0; t < s->n_threads; ++t) {
			mg128_v *p = &s->tb[(size_t)t << s->gi->b | i];
			if (p->n > 0) memcpy(&b->a.a[b->a.n], p->a, p->n * sizeof(mg128_t));
			b->a.n += p->n;
			kfree(0, p->a);
			p->a = 0;
		}
	}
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

// index n_sel segments, sel[] (all segments if n_sel < 0).  With fz, occ counts each minimizer over both indices.
static mg_idx_t *mg_index_core_sel(gfa_t *g, int k, int w, int b, int n_threads, int32_t n_sel, const int32_t *sel, const mg_idx_t *fz)
{
	mg_idx_t *gi;
	idx_step_t s;
	int i, j;

	if (mg_gfa_overlap(g)) {
		if (mg_verbose >= 1)
			fprintf(stderr, "[E::%s] minigraph doesn't work with graphs containing overlapping segments\n", __func__);
		return 0;
	}
	gi = mg_idx_init(k, w, b);
	gi->g = g;
	assert(fz == 0 || fz->b == gi->b);

	if (n_threads < 1) n_threads = 1;
	s.gi = gi, s.n_threads = n_threads;
	s.sel = sel, s.n_sel = n_sel, s.fz = fz;
	KCALLOC(0, s.buf, n_threads);
	KCALLOC(0, s.tb, (size_t)n_threads << gi->b);
	KCALLOC(0, s.occ, n_threads);
	KCALLOC(0, s.occ_fz, n_threads);
	kt_for(n_threads, worker_sketch, &s, n_sel >= 0? n_sel : g->n_seg);
	for (i = 0; i < n_threads; ++i) free(s.buf[i].a);
	free(s.buf);
	kt_for(n_threads, worker_post, &s, 1<<gi->b);
	free(s.tb);
	for (i = 0; i < n_threads; ++i) // merge the per-thread histograms
		if (gi->occ.n < s.occ[i].n) gi->occ.n = s.occ[i].n;
	if (fz && gi->occ.n < fz->occ.n) gi->occ.n = fz->occ.n;
	KCALLOC(0, gi->occ.a, gi->occ.n);
	for (i = 0; i < n_threads; ++i) {
		for (j = 0; j < s.occ[i].n; ++j) gi->occ.a[j] += s.occ[i].a[j];
		free(s.occ[i].a);
	}
	if (fz) { // the minimizers only in the frozen part keep their frozen counts; the others were counted above
		for (j = 0; j < fz->occ.n; ++j) gi->occ.a[j] += fz->occ.a[j];
		for (i = 0; i < n_threads; ++i)
			for (j = 0; j < s.occ_fz[i].n; ++j) {
				assert(gi->occ.a[j] >= s.occ_fz[i].a[j]);
				gi->occ.a[j] -= s.occ_fz[i].a[j];
			}
	}
	for (i = 0; i < n_threads; ++i) free(s.occ_fz[i].a);
	free(s.occ_fz);
	free(s.occ);
	return gi;
}

mg_idx_t *mg_index_core(gfa_t *g, int k, int w, int b, int n_threads)
{
	return mg_index_core_sel(g, k, w, b, n_threads, -1, 0, 0);
}

static void worker_upper(void *data, long i, int tid)
{
	gfa_seg_t *s = &((gfa_t*)data)->seg[i];
	int32_t j;
	for (j = 0; j < s->len; ++j)
		if (s->seq[j] >= 'a' && s->seq[j] <= 'z')
			s->seq[j] -= 32;
}

static void mg_index_upper(gfa_t *g, int n_threads)
{
	if (!g->is_upper) { // gfa_augment() only adds uppercase sequences, so this is needed once
		kt_for(n_threads, worker_upper, g, g->n_seg);
		g->is_upper = 1;
	}
}

static mg_idx_t *mg_index_finish(mg_idx_t *gi, gfa_t *g, const mg_idxopt_t *io, int n_threads, mg_mapopt_t *mo, const char *func)
{
	if (gi == 0) return 0;
	if (io->skip) gi->sm = mg_skipm_init(g, io->skip);
	gi->es = gfa_edseq_init(gi->g, n_threads);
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
	return mg_index_finish(mg_index_core_sel(g, io->k, io->w, io->bucket_bits, n_threads, -1, 0, 0), g, io, n_threads, mo, __func__);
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
 */
struct mg_frz_s {
	mg_idx_t *fi;  // the frozen segments, by their ids as of the last mg_frz_update()
	int32_t n;     // number of frozen segments
	int32_t *tab;  // frozen id -> segment id, as of the last mg_frz_update()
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
		fz->fi = mg_index_core_sel(g, io->k, io->w, io->bucket_bits, n_threads, fz->n, fz->tab, 0);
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
	free(fz->tab);
	free(fz);
}

mg_idx_t *mg_index_frz(gfa_t *g, const mg_idxopt_t *io, int n_threads, mg_mapopt_t *mo, const mg_frz_t *fz)
{
	mg_idx_t *gi;
	int32_t i, n_sel = 0, *sel;
	if (fz == 0 || fz->n == 0)
		return mg_index(g, io, n_threads, mo);
	mg_index_upper(g, n_threads);
	KMALLOC(0, sel, g->n_seg - fz->n + 1); // may be none: the first input file has changed nothing yet
	for (i = 0; i < g->n_seg; ++i)
		if (g->seg[i].frz <= 0) sel[n_sel++] = i;
	assert(n_sel == g->n_seg - fz->n);
	gi = mg_index_core_sel(g, io->k, io->w, io->bucket_bits, n_threads, n_sel, sel, fz->fi);
	free(sel);
	if (gi) gi->fz = fz->fi;
	return mg_index_finish(gi, g, io, n_threads, mo, __func__);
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
