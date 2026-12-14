#include <math.h>
#include <string.h>
#include <pthread.h>
#include <zlib.h>
#include "mgpriv.h"
#include "sys.h"
#include "ksort.h" // for radix sort
#include "khashl.h" // for kh_hash_uint32()
#include "gfa-priv.h"
#include "kalloc.h"
#include "kthread.h"

__thread mg_gc1_stat_t mg_gc1_stat;

typedef struct {
	uint32_t srt;
	int32_t i;
} gc_frag_t;

#define gc_frag_key(p) ((p).srt)
KRADIX_SORT_INIT(gc, gc_frag_t, gc_frag_key, 4)

static int32_t find_max(int32_t n, const gc_frag_t *gf, int32_t x)
{
	int32_t s = 0, e = n;
	if (n == 0) return -1;
	if (gf[n-1].srt < x) return n - 1;
	if (gf[0].srt >= x) return -1;
	while (e > s) { // TODO: finish this block
		int32_t m = s + (e - s) / 2;
		if (gf[m].srt >= x) e = m;
		else s = m + 1;
	}
	assert(s == e);
	return s;
}

static int32_t mg_target_dist(const gfa_t *g, const mg_lchain_t *l0, const mg_lchain_t *l1)
{
	// below equals (l1->qs - l0->qe) - min_dist + g->seg[l1->v>>1].len; see mg_gchain1_dp() for the calculation of min_dist
	return (l1->qs - l0->qe) - (g->seg[l0->v>>1].len - l0->re) + (g->seg[l1->v>>1].len - l1->rs);
	// when l0->v == l1->v, the above becomes (l1->qs - l0->qe) - (l1->rs - l0->re), which is what we want
}

static inline int32_t cal_sc(const mg_path_dst_t *dj, const mg_lchain_t *li, const mg_lchain_t *lc, const mg128_t *an, const gc_frag_t *a, const int32_t *f,
							 int bw, int ref_bonus, float chn_pen_gap, int32_t max_del, float del_cap)
{
	const mg_lchain_t *lj;
	int32_t gap, sc, segi, segj;
	float lin_pen, log_pen;
	if (dj->n_path == 0) return INT32_MIN;
	segi = (an[li->off].y & MG_SEED_SEG_MASK) >> MG_SEED_SEG_SHIFT;
	gap = dj->dist - dj->target_dist;
	lj = &lc[a[dj->meta].i];
	segj = (an[lj->off + lj->cnt - 1].y & MG_SEED_SEG_MASK) >> MG_SEED_SEG_SHIFT;
	if (gap < 0) gap = -gap;
	if (segi == segj && gap > bw) { // with max_del, a deletion whose chains touch or overlap on the query (breakpoint homology) may skip up to max_del
		if (max_del <= bw || gap > max_del || li->qs > lj->qe)
			return INT32_MIN;
	}
	if (lj->qe <= li->qs) sc = li->score;
	else sc = (int32_t)((double)(li->qe - lj->qe) / (li->qe - li->qs) * li->score + .499); // dealing with overlap on query
	//sc += dj->mlen; // TODO: is this line the right thing to do?
	if (dj->is_0) sc += ref_bonus;
	lin_pen = chn_pen_gap * (float)gap;
	if (del_cap >= 0.0f && lin_pen > del_cap && li->qs <= lj->qe) lin_pen = del_cap; // a long deletion costs no more than del_cap
	log_pen = gap >= 2? mg_log2(gap) : 0.0f;
	sc -= (int32_t)(lin_pen + log_pen);
	sc += f[dj->meta];
	return sc;
}

/*
 * --gc-rescue: keep the linear chains that graph chaining loses although they conflict with nothing.
 *
 * Two things lose a linear chain (lchain) that is a good alignment of query sequence nothing else aligns:
 *
 * 1. The backtrack.  An lchain's best link can be one that costs more than the lchain scores (a long deletion, say):
 *    f[] at the lchain is then lower than at its predecessor, the chain is taken from the predecessor, and the piece
 *    that is left, f[lchain] - f[predecessor] < 0, is dropped.  For anchors that is the point of a backtrack; here
 *    the unit is a whole lchain, with a score of its own.
 * 2. The selection of primary chains (mg_gchain_set_parent()), which goes by a chain's span on the query.  Two lchains
 *    linked across other, stronger chains (the flanks of a rearrangement) make a chain whose span holds those chains,
 *    so it is secondary to them, and filtered, though its lchains overlap none of them.
 *
 * This runs between the backtrack and mg_gchain_gen().  It repeats the selection on the chains as they are (the ones
 * that pass mg_gchain_gen()'s filters, by span and score), to find the primary chains and the chains that will be
 * filtered (secondary, and under pri_ratio of their primary, or any secondary if those are not kept: best_n is then
 * given as 0).  The candidates are the groups of lchains the backtrack dropped, and those chains to be filtered that
 * have no lchain overlapping a primary chain's span or a run taken before.  Such a chain is no alignment of anything
 * a primary chain aligns; a chain to be filtered that does have an lchain under a primary chain is a competing
 * alignment of that chain's sequence, counts against its mapping quality, and is left as it is.  From each candidate,
 * best first, the runs of consecutive lchains whose span on the query overlaps no primary chain's span and no run
 * taken before, and that pass the filters themselves, are made chains of their own.  A chain that gives up a run is
 * removed.  A run overlaps no primary chain, so it is one itself, and no primary chain stops being one; in particular
 * nothing inside the span of a primary chain (sequence the chain inserts) is ever taken.
 *
 * v[] holds, chain after chain as u[] counts them, indices into a[] in decreasing query order; it has room for every
 * lchain.  f[] and p[] are the DP's, for the first n_ext entries of a[].
 */
typedef struct {
	int32_t st, n, sc, qs, qe;
	int32_t parent;        // the primary chain this one is secondary to; itself if it is primary; -1 if it fails the filters
	uint8_t gone;
} gc_ch_t;

typedef struct {
	int32_t n, m;
	int32_t *qs, *mx;      // sorted by qs; mx[i] is the largest qe of the first i+1 intervals
} gc_intv_t;

static inline int gc_intv_ovlp(const gc_intv_t *x, int32_t s, int32_t e)
{
	int32_t lo = 0, hi = x->n;
	while (lo < hi) { // the number of intervals that start before e
		int32_t mid = lo + (hi - lo) / 2;
		if (x->qs[mid] < e) lo = mid + 1;
		else hi = mid;
	}
	return lo > 0 && x->mx[lo - 1] > s;
}

static void gc_intv_add(void *km, gc_intv_t *x, int32_t s, int32_t e) // [s,e) overlaps none of x
{
	int32_t i, lo = 0, hi = x->n;
	if (x->n == x->m) {
		x->m = x->m? x->m<<1 : 16;
		KREALLOC(km, x->qs, x->m);
		KREALLOC(km, x->mx, x->m);
	}
	while (lo < hi) {
		int32_t mid = lo + (hi - lo) / 2;
		if (x->qs[mid] < s) lo = mid + 1;
		else hi = mid;
	}
	memmove(&x->qs[lo + 1], &x->qs[lo], (x->n - lo) * sizeof(int32_t));
	memmove(&x->mx[lo + 1], &x->mx[lo], (x->n - lo) * sizeof(int32_t));
	x->qs[lo] = s, x->mx[lo] = e, ++x->n; // the intervals are disjoint, so the largest qe so far is each one's own
	for (i = lo; i < x->n; ++i)
		if (i > 0 && x->mx[i - 1] > x->mx[i]) x->mx[i] = x->mx[i - 1];
}

static void gc_rescue(void *km, const mg_lchain_t *lc, const gc_frag_t *a, int32_t n_ext, const int32_t *f, const int64_t *p,
					  float mask_level, float pri_ratio, int32_t min_diff, int32_t best_n, int32_t min_gc_cnt, int32_t min_gc_score,
					  int32_t *n_u_, uint64_t **u_, int32_t *n_v_, int32_t *v)
{
	int32_t n_u = *n_u_, n_v = *n_v_, i, j, k, st, n_k = 0, n_w = 0, n_cand = 0, n_gv = 0, n_piece = 0, m_piece = 0, n_new_u, n_new_v;
	int32_t *w, *gv, *new_v;
	uint64_t *u = *u_, *srt, *cov, *new_u;
	uint8_t *used;
	gc_ch_t *c;
	gc_intv_t pri = {0,0,0,0}, res = {0,0,0,0};
	struct gc_cand { int32_t sc, off, n, ci; } *cand;      // off is into v[] for a chain (ci >= 0), into gv[] for a dropped group
	struct gc_piece { int32_t sc, n; const int32_t *x; } *piece = 0;

	if (n_u == 0) return;
	KCALLOC(km, c, n_u);
	KCALLOC(km, used, n_ext + 1);
	KMALLOC(km, srt, n_u + n_ext);
	for (i = 0, st = 0; i < n_u; ++i) { // the chains
		int32_t ni = (int32_t)u[i], m = 0;
		for (j = 0; j < ni; ++j) {
			m += lc[a[v[st + j]].i].cnt;
			if (v[st + j] < n_ext) used[v[st + j]] = 1;
		}
		c[i].st = st, c[i].n = ni, c[i].sc = (int32_t)(u[i]>>32);
		c[i].qs = lc[a[v[st + ni - 1]].i].qs, c[i].qe = lc[a[v[st]].i].qe;
		c[i].parent = -1;
		if (m >= min_gc_cnt && c[i].sc >= min_gc_score) // as in mg_gchain_gen()
			srt[n_k++] = (uint64_t)c[i].sc<<32 | i;
		st += ni;
	}

	// the primary chains, as mg_gchain_set_parent() will choose them
	radix_sort_gfa64(srt, srt + n_k);
	KMALLOC(km, w, n_k + 1);
	KMALLOC(km, cov, n_k + 1);
	for (k = n_k - 1; k >= 0; --k) {
		int32_t ci = (int32_t)srt[k], si = c[ci].qs, ei = c[ci].qe, n_cov = 0, uncov_len = 0;
		for (j = 0; j < n_w; ++j) {
			int32_t sj = c[w[j]].qs, ej = c[w[j]].qe;
			if (ej <= si || sj >= ei) continue;
			if (sj < si) sj = si;
			if (ej > ei) ej = ei;
			cov[n_cov++] = (uint64_t)sj<<32 | ej;
		}
		if (n_cov > 0) {
			int32_t x = si;
			radix_sort_gfa64(cov, cov + n_cov);
			for (j = 0; j < n_cov; ++j) {
				if ((int32_t)(cov[j]>>32) > x) uncov_len += (int32_t)(cov[j]>>32) - x;
				x = (int32_t)cov[j] > x? (int32_t)cov[j] : x;
			}
			if (ei > x) uncov_len += ei - x;
		}
		for (j = 0; j < n_w && n_cov > 0; ++j) {
			int32_t sj = c[w[j]].qs, ej = c[w[j]].qe, min, max, ol;
			if (ej <= si || sj >= ei) continue;
			min = ej - sj < ei - si? ej - sj : ei - si;
			max = ej - sj > ei - si? ej - sj : ei - si;
			ol = (ej < ei? ej : ei) - (sj > si? sj : si);
			if ((float)ol / min - (float)uncov_len / max > mask_level) {
				c[ci].parent = w[j];
				break;
			}
		}
		if (c[ci].parent < 0) c[ci].parent = ci, w[n_w++] = ci;
	}
	kfree(km, cov);
	for (k = 0; k < n_w; ++k) // the primary chains' spans, sorted (they can overlap one another)
		srt[k] = (uint64_t)c[w[k]].qs<<32 | (uint32_t)c[w[k]].qe;
	radix_sort_gfa64(srt, srt + n_w);
	pri.n = pri.m = n_w;
	KMALLOC(km, pri.qs, n_w + 1);
	KMALLOC(km, pri.mx, n_w + 1);
	for (k = 0; k < n_w; ++k) {
		pri.qs[k] = (int32_t)(srt[k]>>32), pri.mx[k] = (int32_t)srt[k];
		if (k > 0 && pri.mx[k - 1] > pri.mx[k]) pri.mx[k] = pri.mx[k - 1];
	}
	kfree(km, w);
	if (mg_dbg_flag & MG_DBG_GC1) {
		for (i = 0; i < n_u; ++i) {
			int32_t pa = c[i].parent;
			fprintf(stderr, "[rescue:chain] q_intv=[%d,%d), n_lc=%d, score=%d, ", c[i].qs, c[i].qe, c[i].n, c[i].sc);
			if (pa < 0) fprintf(stderr, "fails the filters\n");
			else if (pa == i) fprintf(stderr, "primary\n");
			else fprintf(stderr, "under q_intv=[%d,%d), score=%d\n", c[pa].qs, c[pa].qe, c[pa].sc);
		}
	}

	// the candidates: the chains that mg_gchain_flt_sub() will filter, and the groups of lchains the backtrack dropped
	KMALLOC(km, cand, n_u + n_ext);
	KMALLOC(km, gv, n_ext + 1);
	for (i = 0; i < n_u; ++i) {
		int32_t pa = c[i].parent;
		if (pa < 0 || pa == i || pri_ratio <= 0.0f) continue;
		if (best_n > 0 && ((float)c[i].sc >= (float)c[pa].sc * pri_ratio || c[i].sc + min_diff >= c[pa].sc)) continue; // kept as a secondary
		cand[n_cand].sc = c[i].sc, cand[n_cand].off = c[i].st, cand[n_cand].n = c[i].n, cand[n_cand++].ci = i;
	}
	for (i = n_ext - 1; i >= 0; --i) { // a dropped lchain and the dropped ones it is linked back to, as a chain is in v[]
		int32_t sc = 0, off = n_gv;
		if (used[i]) continue;
		for (j = i; j >= 0 && !used[j]; j = (int32_t)p[j])
			used[j] = 1, gv[n_gv++] = j, sc += lc[a[j].i].score;
		cand[n_cand].sc = sc, cand[n_cand].off = off, cand[n_cand].n = n_gv - off, cand[n_cand++].ci = -1;
	}
	kfree(km, used);

	// the runs of each candidate that overlap nothing, best candidate first
	for (k = 0; k < n_cand; ++k) srt[k] = (uint64_t)cand[k].sc<<32 | k;
	radix_sort_gfa64(srt, srt + n_cand);
	for (k = n_cand - 1; k >= 0; --k) {
		const struct gc_cand *cd = &cand[(int32_t)srt[k]];
		const int32_t *x = cd->ci >= 0? &v[cd->off] : &gv[cd->off];
		int32_t t, t0 = -1; // the run is x[t0], x[t0-1], ..., in query order
		if (cd->ci >= 0) { // a chain is only split if none of its lchains is under a primary chain or a run
			int32_t n_clear = 0, bp_clear = 0;
			for (t = 0; t < cd->n; ++t) {
				const mg_lchain_t *l = &lc[a[x[t]].i];
				if (!gc_intv_ovlp(&pri, l->qs, l->qe) && !gc_intv_ovlp(&res, l->qs, l->qe)) ++n_clear, bp_clear += l->qe - l->qs;
			}
			if (n_clear < cd->n) {
				if ((mg_dbg_flag & MG_DBG_GC1) && n_clear > 0)
					fprintf(stderr, "[rescue] q_intv=[%d,%d), n_lc=%d, score=%d, left alone: %d lchains (%d bp) of it are clear\n", c[cd->ci].qs, c[cd->ci].qe, cd->n, cd->sc, n_clear, bp_clear);
				continue;
			}
		}
		for (t = cd->n - 1; t >= -1; --t) {
			const mg_lchain_t *l = t >= 0? &lc[a[x[t]].i] : 0;
			int32_t clear = (l && !gc_intv_ovlp(&pri, l->qs, l->qe) && !gc_intv_ovlp(&res, l->qs, l->qe)), ext = 0;
			if (t0 >= 0 && clear) { // the run goes on if the link adds to it and the gap it crosses is clear too
				int32_t qs0 = lc[a[x[t0]].i].qs;
				ext = (f[x[t]] > f[x[t + 1]] && !gc_intv_ovlp(&pri, qs0, l->qe) && !gc_intv_ovlp(&res, qs0, l->qe));
			}
			if (t0 >= 0 && !ext) { // the run ends at x[t+1]
				const mg_lchain_t *l0 = &lc[a[x[t0]].i], *l1 = &lc[a[x[t + 1]].i];
				int32_t m = 0, sc = t0 == t + 1? l0->score : f[x[t + 1]] - f[x[t0]] + l0->score;
				for (j = t + 1; j <= t0; ++j) m += lc[a[x[j]].i].cnt;
				if (m >= min_gc_cnt && sc >= min_gc_score) {
					if (n_piece == m_piece) KEXPAND(km, piece, m_piece);
					piece[n_piece].sc = sc, piece[n_piece].n = t0 - t, piece[n_piece++].x = &x[t + 1];
					gc_intv_add(km, &res, l0->qs, l1->qe);
					if (cd->ci >= 0) c[cd->ci].gone = 1;
					if (mg_dbg_flag & MG_DBG_GC1)
						fprintf(stderr, "[rescue] q_intv=[%d,%d), n_lc=%d, score=%d, from %s\n", l0->qs, l1->qe, t0 - t, sc, cd->ci >= 0? "a chain that overlaps nothing" : "lchains the backtrack dropped");
				}
				t0 = -1;
			}
			if (t0 < 0 && clear) t0 = t;
		}
	}
	kfree(km, srt);
	kfree(km, cand);
	kfree(km, pri.qs); kfree(km, pri.mx);
	kfree(km, res.qs); kfree(km, res.mx);

	if (n_piece > 0) { // the chains that stay, then the runs
		KMALLOC(km, new_u, n_u + n_piece);
		KMALLOC(km, new_v, n_v + n_ext + 1);
		for (i = 0, n_new_u = n_new_v = 0; i < n_u; ++i) {
			if (c[i].gone) continue;
			new_u[n_new_u++] = u[i];
			memcpy(&new_v[n_new_v], &v[c[i].st], c[i].n * sizeof(int32_t));
			n_new_v += c[i].n;
		}
		for (i = 0; i < n_piece; ++i) {
			new_u[n_new_u++] = (uint64_t)piece[i].sc<<32 | piece[i].n;
			memcpy(&new_v[n_new_v], piece[i].x, piece[i].n * sizeof(int32_t));
			n_new_v += piece[i].n;
		}
		memcpy(v, new_v, n_new_v * sizeof(int32_t));
		kfree(km, new_v);
		kfree(km, u);
		*u_ = new_u, *n_u_ = n_new_u, *n_v_ = n_new_v;
	}
	kfree(km, piece);
	kfree(km, gv);
	kfree(km, c);
}

typedef struct { // what the core loop of mg_gchain1_dp() reads to collect the candidate predecessors of an lchain
	const gfa_t *g;
	const mg_lchain_t *lc;
	const gc_frag_t *a;
	const mg128_t *an;
	int32_t qlen, n_ext, max_dist_g, max_dist_q, bw, max_skip, max_dist_g_del, bw_del;
	float mask_level;
} gc_param_t;

// Collect the end points potentially reachable from lchain a[i] into (*dst)[], and return how many. The walk back over
// the candidates stops once more than max_skip of them are the predecessors (p[]) of ones already taken, and t[] marks
// those predecessors. Only p[j] for j < p_lim count: p_lim = i is the DP; a smaller p_lim gives the same list or a
// longer one, of which the list for p_lim = i is a prefix, as fewer predecessors are marked at every step.
static int32_t gc_collect(void *km, const gc_param_t *gp, int32_t i, const int64_t *p, int32_t p_lim, int32_t *t, mg_path_dst_t **dst_, int32_t *m_dst)
{
	const gfa_t *g = gp->g;
	const mg_lchain_t *lc = gp->lc;
	const gc_frag_t *a = gp->a;
	const mg128_t *an = gp->an;
	const gc_frag_t *ai = &a[i];
	const mg_lchain_t *li = &lc[ai->i];
	int32_t segi = (an[li->off].y & MG_SEED_SEG_MASK) >> MG_SEED_SEG_SHIFT;
	int32_t x = li->qs + gp->bw, n_skip = 0, n_dst = 0, j;
	mg_path_dst_t *dst = *dst_;
	if (x > gp->qlen) x = gp->qlen;
	x = find_max(i, a, x);
	for (j = x; j >= 0; --j) { // collect potential destination vertices
		const gc_frag_t *aj = &a[j];
		const mg_lchain_t *lj = &lc[aj->i];
		mg_path_dst_t *q;
		int32_t target_dist, segj, dq;
		if (lj->qs >= li->qs) continue; // lj is contained in li on the query coordinate
		if (lj->qe > li->qs) { // test overlap on the query
			int o = lj->qe - li->qs;
			if (o > (lj->qe - lj->qs) * gp->mask_level || o > (li->qe - li->qs) * gp->mask_level)
				continue;
		}
		dq = li->qs - lj->qe;
		segj = (an[lj->off + lj->cnt - 1].y & MG_SEED_SEG_MASK) >> MG_SEED_SEG_SHIFT;
		if (segi == segj) {
			if (dq > gp->max_dist_q) break; // if query gap too large, stop
		} else {
			if (dq > gp->max_dist_g && dq > gp->max_dist_q) break;
		}
		if (li->v != lj->v) { // the two linear chains are on two different segments
			int32_t min_dist = li->rs + (g->seg[lj->v>>1].len - lj->re); // minimal graph gap
			if (min_dist > gp->max_dist_g_del) continue; // graph gap too large
			if (segi == segj && min_dist - gp->bw_del > li->qs - lj->qe) continue; // when li->qs < lj->qe, the condition turns to min_dist + (lj->qe - li->qs) > bw, which is desired
			target_dist = mg_target_dist(g, lj, li);
			if (target_dist < 0) continue; // this may happen if the query overlap is far too large
		} else if (lj->rs >= li->rs || lj->re >= li->re) { // not colinear
			continue;
		} else {
			int32_t dr = li->rs - lj->re, w = dr > dq? dr - dq : dq - dr;
			if (segi == segj && w > gp->bw_del) continue; // test bandwidth
			if (dr > gp->max_dist_g_del || dr < -gp->max_dist_g_del) continue;
			if (lj->re > li->rs) { // test overlap on the graph segment
				int o = lj->re - li->rs;
				if (o > (lj->re - lj->rs) * gp->mask_level || o > (li->re - li->rs) * gp->mask_level)
					continue;
			}
			target_dist = mg_target_dist(g, lj, li);
		}
		if (n_dst == *m_dst) KEXPAND(km, dst, *m_dst); // TODO: watch out the quadratic behavior!
		q = &dst[n_dst++];
		memset(q, 0, sizeof(mg_path_dst_t));
		q->inner = (li->v == lj->v);
		q->v = lj->v^1;
		q->meta = j;
		q->qlen = li->qs - lj->qe;
		q->target_dist = target_dist;
		q->target_hash = 0;
		q->check_hash = 0;
		if (t[j] == i) {
			if (++n_skip > gp->max_skip)
				break;
		}
		if (j < p_lim && p[j] >= 0) t[p[j]] = i;
	}
	*dst_ = dst;
	return n_dst;
}

/*****************************************************************************
 * The searches of the graph chaining DP, ahead of it on other threads
 *
 * Nearly all the time of mg_gchain1_dp() is in mg_shortest_k(), which finds
 * the paths from lchain i back to its candidate predecessors; it depends on
 * the DP only through the candidate list, which gc_collect() cuts short using
 * the predecessors p[] of earlier lchains. With threads, the DP is one item of
 * a kt_for() whose other items search for lchains 0, 1, ... ahead of it. The
 * thread with lchain i waits until the DP is no more than "ahead" lchains
 * behind, collects the list with p[j] for the j < prog the DP has finished,
 * which holds the DP's list as a prefix, and records what the search visits
 * (mg_shortest_k_rec()). The DP runs unchanged, except that at lchain i it
 * waits for the search if a thread has taken it, and replays it for its own
 * list (mg_shortest_k_replay()) if that list is a prefix of the searched one,
 * as it always should be; otherwise, or if no thread has taken lchain i, it
 * searches by itself. So the DP goes at its own speed when no thread is free
 * to help, and the results, and so the chains, are the same whatever the
 * number of threads.
 *****************************************************************************/

#ifndef MG_GC1_PAR_MIN
#define MG_GC1_PAR_MIN   256 // don't thread the graph chaining of fewer lchains than this
#endif
#ifndef MG_GC1_AHEAD_T
#define MG_GC1_AHEAD_T   2   // the searches go up to this many lchains per thread ahead of the DP
#endif

typedef struct {
	int32_t n_dst, n_ev, fail;
	int64_t cpu_ns;     // --dbg-qname: the CPU time of the search
	mg_path_dst_t *dst; // the candidates collected with p[j] for j < prog; malloc'ed
	mg_sk_event_t *ev;  // what the search for them recorded; malloc'ed
} gc_spec_t;

typedef struct {
	void *km;
	int32_t *t; // the worker's own predecessor marks
	mg_path_dst_t *dst;
	int32_t m_dst;
} gc_worker_t;

enum { GC_FREE = 0, GC_HELPER, GC_SPEC, GC_DP }; // lchain i: not taken; being searched by a thread; searched; taken by the DP

struct gc_dp_s;

typedef struct {
	const gc_param_t *gp;
	const int64_t *p;
	volatile int32_t prog;   // the DP has finished lchains [0,prog): their p[] is final
	volatile int32_t *state; // GC_* of each lchain
	gc_spec_t *spec;         // the search ahead of the DP of each lchain
	gc_worker_t *w;          // per tid
	int32_t ahead;
	struct gc_dp_s *dp;
} gc_pipe_t;

typedef struct gc_dp_s { // the core loop of mg_gchain1_dp()
	void *km;
	const gc_param_t *gp;
	int32_t ref_bonus, max_del;
	float chn_pen_gap, del_cap;
	int32_t *f, *v, *t;
	int64_t *p;
	int32_t *dist_pre, *inner_pre; // copied to lc[] after the loop: threads read lc[] in the meantime, and inner_pre shares a word with cnt
	uint32_t *hash_pre;
	gc_pipe_t *pp;           // 0 without threads
	mg_gc1_stat_t *st;
} gc_dp_t;

// whether dst[0..n) are sp->dst[0..n): the same candidates, so that the recorded search applies to them
static int gc_spec_match(int32_t n, const mg_path_dst_t *dst, const gc_spec_t *sp)
{
	int32_t k;
	if (sp->fail || n > sp->n_dst) return 0;
	for (k = 0; k < n; ++k) {
		const mg_path_dst_t *x = &dst[k], *y = &sp->dst[k];
		if (x->meta != y->meta || x->v != y->v || x->inner != y->inner || x->target_dist != y->target_dist) return 0;
	}
	return 1;
}

static void gc_dp_run(gc_dp_t *d)
{
	const gc_param_t *gp = d->gp;
	const gfa_t *g = gp->g;
	const gc_frag_t *a = gp->a;
	const mg_lchain_t *lc = gp->lc;
	const mg128_t *an = gp->an;
	gc_pipe_t *pp = d->pp;
	mg_gc1_stat_t *st = d->st;
	int32_t i, j, k, n_dst, m_dst = 0;
	mg_path_dst_t *dst = 0;
	double *cpu_i = st? (double*)calloc(gp->n_ext, sizeof(double)) : 0; // --dbg-qname: the CPU time of the search of each lchain
	for (i = 0; i < gp->n_ext; ++i) {
		const gc_frag_t *ai = &a[i];
		const mg_lchain_t *li = &lc[ai->i];
		gc_spec_t *sp = 0;
		n_dst = gc_collect(d->km, gp, i, d->p, i, d->t, &dst, &m_dst); // collect end points potentially reachable from _i_
		if (pp && !(pp->state[i] == GC_FREE && __sync_bool_compare_and_swap(&pp->state[i], GC_FREE, GC_DP))) { // a thread has taken lchain i
			int n_wait = 0;
			double rt = st? realtime() : 0.0;
			while (__atomic_load_n(&pp->state[i], __ATOMIC_ACQUIRE) != GC_SPEC)
				kt_pause(&n_wait);
			sp = &pp->spec[i];
			if (st) {
				st->t_spec += realtime() - rt, ++st->n_spec, st->cpu_spec += sp->cpu_ns * 1e-9, st->dst_spec += sp->n_dst, st->dst_dp += n_dst;
				if (st->cpu_max < sp->cpu_ns * 1e-9) st->cpu_max = sp->cpu_ns * 1e-9;
				cpu_i[i] = sp->cpu_ns * 1e-9;
			}
		}
		{ // confirm reach-ability
			// test reach-ability without sequences
			if (sp && gc_spec_match(n_dst, dst, sp)) {
				mg_shortest_k_replay(d->km, n_dst, dst, MG_MAX_SHORT_K, sp->n_ev, sp->ev);
			} else {
				int64_t cpu = st? kt_thread_cpu_ns() : 0;
				mg_shortest_k(d->km, g, li->v^1, n_dst, dst, gp->max_dist_g + (g->seg[li->v>>1].len - li->rs), MG_MAX_SHORT_K, 0);
				if (st) {
					double c = (kt_thread_cpu_ns() - cpu) * 1e-9;
					st->cpu_serial += c, ++st->n_serial, st->n_miss += (sp != 0);
					if (st->cpu_max < c) st->cpu_max = c;
					cpu_i[i] += c;
				}
			}
			if (sp) free(sp->dst), free(sp->ev), sp->dst = 0, sp->ev = 0;
			// remove unreachable destinations
			for (j = k = 0; j < n_dst; ++j) {
				mg_path_dst_t *dj = &dst[j];
				int32_t sc;
				if (dj->n_path == 0) continue; // not reachable
				sc = cal_sc(dj, li, lc, an, a, d->f, gp->bw, d->ref_bonus, d->chn_pen_gap, d->max_del, d->del_cap);
				if (sc == INT32_MIN) continue; // out of band
				if (sc + li->score < 0) continue; // negative score and too low
				dst[k++] = dst[j];
			}
			n_dst = k;
		}
		{ // DP
			int32_t max_f = li->score, max_j = -1, max_d = -1, max_inner = 0;
			uint32_t max_hash = 0;
			for (j = 0; j < n_dst; ++j) {
				mg_path_dst_t *dj = &dst[j];
				int32_t sc;
				sc = cal_sc(dj, li, lc, an, a, d->f, gp->bw, d->ref_bonus, d->chn_pen_gap, d->max_del, d->del_cap);
				if (sc == INT32_MIN) continue;
				if (mg_dbg_flag & MG_DBG_GC1) {
					const mg_lchain_t *lj = &lc[a[dj->meta].i];
					fprintf(stderr, "  [dst:%d] dst=%c%s[%d], n_path=%d, target=%d, opt_dist=%d, score=%d, q_intv=[%d,%d), g_intv=[%d,%d)\n", dj->meta, "><"[dj->v&1], g->seg[dj->v>>1].name, dj->v, dj->n_path, dj->target_dist - g->seg[li->v>>1].len, dj->dist - g->seg[li->v>>1].len, sc, lj->qs, lj->qe, lj->rs, lj->re);
				}
				if (sc > max_f) max_f = sc, max_j = dj->meta, max_d = dj->dist, max_hash = dj->hash, max_inner = dj->inner;
			}
			d->f[i] = max_f, d->p[i] = max_j;
			d->dist_pre[i] = max_d;
			d->hash_pre[i] = max_hash;
			d->inner_pre[i] = max_inner;
			d->v[i] = max_j >= 0 && d->v[max_j] > max_f? d->v[max_j] : max_f;
			if (mg_dbg_flag & MG_DBG_GC1) fprintf(stderr, " [opt:%d] opt=%d, max_f=%d\n", ai->i, max_j, max_f);
		}
		if (pp) __atomic_store_n(&pp->prog, i + 1, __ATOMIC_RELEASE); // p[i] is final
	}
	kfree(d->km, dst);
	if (cpu_i) { // --dbg-qname: how many searches start from the same vertex, and the CPU time of the longest search from each
		uint64_t *key = (uint64_t*)malloc(gp->n_ext * sizeof(uint64_t));
		double mx = 0.0;
		for (i = 0; i < gp->n_ext; ++i)
			key[i] = (uint64_t)lc[a[i].i].v << 32 | i;
		radix_sort_gfa64(key, key + gp->n_ext);
		for (i = 0; i < gp->n_ext; ++i) {
			double c = cpu_i[(int32_t)key[i]];
			if (i == 0 || key[i]>>32 != key[i-1]>>32) st->cpu_src += mx, mx = 0.0, ++st->n_src;
			if (mx < c) mx = c;
		}
		st->cpu_src += mx;
		free(key);
		free(cpu_i);
	}
}

static void gc_pipe_worker(void *data, long k, int tid) // kt_for() callback: item 0 is the DP; item k > 0, the search for lchain k-1
{
	gc_pipe_t *pp = (gc_pipe_t*)data;
	const gc_param_t *gp = pp->gp;
	gc_worker_t *w = &pp->w[tid];
	gc_spec_t *sp;
	int32_t i = k - 1, j, prog, n_dst, n_wait = 0;
	if (k == 0) {
		gc_dp_run(pp->dp);
		return;
	}
	while (__atomic_load_n(&pp->prog, __ATOMIC_ACQUIRE) < i - pp->ahead) { // further ahead, the list would be longer than the DP's by more
		if (pp->state[i] != GC_FREE) return;
		kt_pause(&n_wait);
	}
	if (pp->state[i] != GC_FREE || !__sync_bool_compare_and_swap(&pp->state[i], GC_FREE, GC_HELPER)) return; // the DP has taken it
	prog = __atomic_load_n(&pp->prog, __ATOMIC_ACQUIRE); // <= i, as the DP has not taken lchain i
	if (w->km == 0) {
		w->km = km_init(); // malloc-backed; the caller's arena is not thread-safe
		KMALLOC(w->km, w->t, gp->n_ext);
		for (j = 0; j < gp->n_ext; ++j) w->t[j] = -1;
	}
	sp = &pp->spec[i];
	memset(sp, 0, sizeof(gc_spec_t));
	n_dst = gc_collect(w->km, gp, i, pp->p, prog, w->t, &w->dst, &w->m_dst);
	if (n_dst > 0) {
		const mg_lchain_t *li = &gp->lc[gp->a[i].i];
		mg_sk_rec_t rec;
		sp->n_dst = n_dst;
		sp->dst = (mg_path_dst_t*)malloc(n_dst * sizeof(mg_path_dst_t));
		memcpy(sp->dst, w->dst, n_dst * sizeof(mg_path_dst_t));
		memset(&rec, 0, sizeof(rec));
		rec.km = w->km;
		if (mg_dbg_flag & MG_DBG_QNAME) sp->cpu_ns = -kt_thread_cpu_ns();
		mg_shortest_k_rec(w->km, gp->g, li->v^1, n_dst, sp->dst, gp->max_dist_g + (gp->g->seg[li->v>>1].len - li->rs), MG_MAX_SHORT_K, &rec);
		if (mg_dbg_flag & MG_DBG_QNAME) sp->cpu_ns += kt_thread_cpu_ns();
		sp->n_ev = rec.n, sp->fail = rec.fail;
		if (rec.n > 0) {
			sp->ev = (mg_sk_event_t*)malloc(rec.n * sizeof(mg_sk_event_t));
			memcpy(sp->ev, rec.a, rec.n * sizeof(mg_sk_event_t));
		}
		kfree(w->km, rec.a);
	}
	__atomic_store_n(&pp->state[i], GC_SPEC, __ATOMIC_RELEASE);
}

int32_t mg_gchain1_dp(void *km, const gfa_t *g, int32_t *n_lc_, mg_lchain_t *lc, int32_t qlen, int32_t max_dist_g, int32_t max_dist_q, int32_t bw, int32_t max_skip,
					  int32_t ref_bonus, float chn_pen_gap, float chn_pen_skip, float mask_level, int32_t max_del, float del_cap, const mg128_t *an, uint64_t **u_,
					  const mg_gc_rescue_t *rescue, int n_threads)
{
	int32_t i, j, k, n_ext, n_u, n_v, n_lc = *n_lc_, nt = 0;
	int32_t *f, *v, *t;
	int64_t *p;
	uint64_t *u;
	gc_frag_t *a;
	mg_lchain_t *swap;
	gc_param_t gp;
	gc_dp_t dp;
	mg_gc1_stat_t *st = (mg_dbg_flag & MG_DBG_QNAME)? &mg_gc1_stat : 0;
	int32_t max_dist_g_del = max_dist_g > max_del? max_dist_g : max_del; // candidate limits, widened for long deletions; cal_sc() still caps the length difference at bw unless the chains touch on the query, but not the graph distance
	int32_t bw_del = bw > max_del? bw : max_del;

	*u_ = 0;
	if (st) memset(st, 0, sizeof(*st)), st->n_lc = n_lc, st->rt = realtime();
	if (n_lc == 0) return 0;

	KMALLOC(km, a, n_lc);
	for (i = n_ext = 0; i < n_lc; ++i) { // a[] is a view of frag[]; for sorting
		mg_lchain_t *r = &lc[i];
		gc_frag_t *ai = &a[i];
		int32_t is_isolated = 0, min_end_dist_g;
		r->dist_pre = -1;
		min_end_dist_g = g->seg[r->v>>1].len - r->re;
		if (r->rs < min_end_dist_g) min_end_dist_g = r->rs;
		if (min_end_dist_g > max_dist_g) is_isolated = 1; // if too far from segment ends
		else if (min_end_dist_g>>3 > r->score) is_isolated = 1; // if the lchain too small relative to distance to the segment ends
		ai->srt = (uint32_t)is_isolated<<31 | r->qe;
		ai->i = i;
		if (!is_isolated) ++n_ext;
	}
	if (n_ext < 2) { // no graph chaining needed; early return
		kfree(km, a);
		KMALLOC(km, u, n_lc);
		for (i = 0; i < n_lc; ++i)
			u[i] = (uint64_t)lc[i].score<<32 | 1;
		*u_ = u;
		return n_lc;
	}
	radix_sort_gc(a, a + n_lc);

	KMALLOC(km, v, n_lc);
	KMALLOC(km, f, n_ext);
	KMALLOC(km, p, n_ext);
	KCALLOC(km, t, n_ext);

	gp.g = g, gp.lc = lc, gp.a = a, gp.an = an, gp.qlen = qlen, gp.n_ext = n_ext;
	gp.max_dist_g = max_dist_g, gp.max_dist_q = max_dist_q, gp.bw = bw, gp.max_skip = max_skip;
	gp.max_dist_g_del = max_dist_g_del, gp.bw_del = bw_del, gp.mask_level = mask_level;
	memset(&dp, 0, sizeof(dp));
	dp.km = km, dp.gp = &gp, dp.ref_bonus = ref_bonus, dp.max_del = max_del, dp.chn_pen_gap = chn_pen_gap, dp.del_cap = del_cap;
	dp.f = f, dp.v = v, dp.t = t, dp.p = p, dp.st = st;
	KMALLOC(km, dp.dist_pre, n_ext);
	KMALLOC(km, dp.inner_pre, n_ext);
	KMALLOC(km, dp.hash_pre, n_ext);
	if (n_threads > 1 && n_ext >= MG_GC1_PAR_MIN) { // the DP and the searches ahead of it, as the items of one kt_for()
		gc_pipe_t pp;
		nt = n_threads;
		memset(&pp, 0, sizeof(pp));
		pp.gp = &gp, pp.p = p, pp.ahead = MG_GC1_AHEAD_T * nt, pp.dp = &dp;
		KCALLOC(km, pp.state, n_ext);
		KCALLOC(km, pp.spec, n_ext);
		KCALLOC(km, pp.w, nt);
		dp.pp = &pp;
		kt_for(nt, gc_pipe_worker, &pp, n_ext + 1);
		for (i = 0; i < nt; ++i)
			if (pp.w[i].km) km_destroy(pp.w[i].km);
		kfree(km, pp.w);
		kfree(km, pp.spec);
		kfree(km, (void*)pp.state);
	} else gc_dp_run(&dp); // core loop
	for (i = 0; i < n_ext; ++i) {
		mg_lchain_t *li = &lc[a[i].i];
		li->dist_pre = dp.dist_pre[i], li->hash_pre = dp.hash_pre[i], li->inner_pre = dp.inner_pre[i];
	}
	kfree(km, dp.dist_pre); kfree(km, dp.inner_pre); kfree(km, dp.hash_pre);
	if (st) st->n_ext = n_ext, st->nt = nt, st->rt = realtime() - st->rt;
	if (mg_dbg_flag & MG_DBG_GC1) {
		int32_t mmax_f = 0, mmax_i = -1;
		for (i = 0; i < n_ext; ++i) if (f[i] > mmax_f) mmax_f = f[i], mmax_i = i;
		i = mmax_i; while (i >= 0) { fprintf(stderr, "[best] i=%d, seg=%s, max_f=%d, chn_pen_gap=%f\n", a[i].i, g->seg[lc[a[i].i].v>>1].name, f[i], chn_pen_gap); i = p[i]; }
	}

	u = mg_chain_backtrack(km, n_ext, f, p, v, t, 0, 0, INT32_MAX, n_lc - n_ext, &n_u, &n_v);

	for (i = 0; i < n_lc - n_ext; ++i) {
		u[n_u++] = (uint64_t)lc[a[n_ext + i].i].score << 32 | 1;
		v[n_v++] = n_ext + i;
	}
	if (rescue) // --gc-rescue; v[] was allocated for every lchain
		gc_rescue(km, lc, a, n_ext, f, p, rescue->mask_level, rescue->pri_ratio, rescue->min_diff, rescue->best_n, rescue->min_gc_cnt, rescue->min_gc_score, &n_u, &u, &n_v, v);
	kfree(km, f); kfree(km, p); kfree(km, t);

	KMALLOC(km, swap, n_v);
	for (i = 0, k = 0; i < n_u; ++i) {
		int32_t k0 = k, ni = (int32_t)u[i];
		for (j = 0; j < ni; ++j)
			swap[k++] = lc[a[v[k0 + (ni - j - 1)]].i];
	}
	assert(k == n_v);
	memcpy(lc, swap, n_v * sizeof(mg_lchain_t));
	*n_lc_ = n_v;
	*u_ = u;

	kfree(km, a);
	kfree(km, swap);
	kfree(km, v);
	return n_u;
}

void mg_gchain_extra(const gfa_t *g, mg_gchains_t *gs)
{
	int32_t i, j, k;
	for (i = 0; i < gs->n_gc; ++i) { // iterate over gchains
		mg_gchain_t *p = &gs->gc[i];
		const mg_llchain_t *q;
		const mg128_t *last_a;
		int32_t q_span, rest_pl, tmp, n_mini;

		p->qs = p->qe = p->ps = p->pe = -1, p->plen = p->blen = p->mlen = 0, p->div = -1.0f;
		if (p->cnt == 0) continue;

		assert(gs->lc[p->off].cnt > 0 && gs->lc[p->off + p->cnt - 1].cnt > 0); // first and last lchains can't be empty
		q = &gs->lc[p->off];
		q_span = (int32_t)(gs->a[q->off].y>>32&0xff);
		p->qs = (int32_t)gs->a[q->off].y + 1 - q_span;
		p->ps = (int32_t)gs->a[q->off].x + 1 - q_span;
		tmp = (int32_t)(gs->a[q->off].x>>32);
		assert(p->qs >= 0 && p->ps >= 0);
		q = &gs->lc[p->off + p->cnt - 1];
		p->qe = (int32_t)gs->a[q->off + q->cnt - 1].y + 1;
		p->pe = g->seg[q->v>>1].len - (int32_t)gs->a[q->off + q->cnt - 1].x - 1; // this is temporary
		n_mini = (int32_t)(gs->a[q->off + q->cnt - 1].x>>32) - tmp + 1;
		assert(p->n_anchor > 0);

		rest_pl = 0; // this value is never used if the first lchain is not empty (which should always be true)
		last_a = &gs->a[gs->lc[p->off].off];
		for (j = 0; j < p->cnt; ++j) { // iterate over lchains
			const mg_llchain_t *q = &gs->lc[p->off + j];
			int32_t vlen = g->seg[q->v>>1].len;
			p->plen += vlen;
			for (k = 0; k < q->cnt; ++k) { // iterate over anchors
				const mg128_t *r = &gs->a[q->off + k];
				int32_t pl, ql = (int32_t)r->y - (int32_t)last_a->y;
				int32_t span = (int32_t)(r->y>>32&0xff);
				if (j == 0 && k == 0) { // the first anchor on the first lchain
					pl = ql = span;
				} else if (j > 0 && k == 0) { // the first anchor but not on the first lchain
					pl = (int32_t)r->x + 1 + rest_pl;
				} else {
					pl = (int32_t)r->x - (int32_t)last_a->x;
				}
				if (ql < 0) ql = -ql, n_mini += (int32_t)(last_a->x>>32) - (int32_t)(r->x>>32); // dealing with overlapping query at junctions
				p->blen += pl > ql? pl : ql;
				p->mlen += pl > span && ql > span? span : pl < ql? pl : ql;
				last_a = r;
			}
			if (q->cnt == 0) rest_pl += vlen;
			else rest_pl = vlen - (int32_t)gs->a[q->off + q->cnt - 1].x - 1;
		}
		p->pe = p->plen - p->pe;
		assert(p->pe >= p->ps);
		// here n_mini >= p->n_anchor should stand almost all the time
		p->div = n_mini >= p->n_anchor? log((double)n_mini / p->n_anchor) / q_span : log((double)p->n_anchor / n_mini) / q_span;
	}
}

/*
 * Generate graph chains
 */
typedef struct {
	void *km;
	const gfa_t *g;
	const gfa_edseq_t *es;
	const char *qseq;
	int32_t n_seg, n_llc, m_llc, n_a;
	int64_t max_iter; // GWFA gives up after this many iterations; 0 for no cap
	int64_t first_iter;  // if > 0: search without pruning first, for at most this many iterations; the pruned search only if that hits the cap
	int32_t first_lag;   // with first_iter: the first search is the lag-pruned one without drop_inf, not the unpruned one
	mg_llchain_t *llc;
} bridge_aux_t;

static inline void copy_lchain(mg_llchain_t *q, const mg_lchain_t *p, int32_t *n_a, mg128_t *a_new, const mg128_t *a_old, int32_t ed)
{
	q->cnt = p->cnt, q->v = p->v, q->score = p->score, q->ed = ed;
	memcpy(&a_new[*n_a], &a_old[p->off], q->cnt * sizeof(mg128_t));
	q->off = *n_a;
	(*n_a) += q->cnt;
}

static int32_t bridge_shortk(bridge_aux_t *aux, const mg_lchain_t *l0, const mg_lchain_t *l1)
{
	int32_t s, n_pathv;
	mg_path_dst_t dst;
	mg_pathv_t *p;
	memset(&dst, 0, sizeof(mg_path_dst_t));
	dst.v = l0->v ^ 1;
	assert(l1->dist_pre >= 0);
	dst.target_dist = l1->dist_pre;
	dst.target_hash = l1->hash_pre;
	dst.check_hash = 1;
	p = mg_shortest_k(aux->km, aux->g, l1->v^1, 1, &dst, dst.target_dist, MG_MAX_SHORT_K, &n_pathv);
	if (n_pathv == 0 || dst.target_hash != dst.hash) {
		fprintf(stderr, "[W::%s] %c%s[%d] -> %c%s[%d], dist=%d, target_dist=%d; chain skiped.\n", __func__, "><"[(l1->v^1)&1], aux->g->seg[l1->v>>1].name, l1->v^1, "><"[(l0->v^1)&1],
				aux->g->seg[l0->v>>1].name, l0->v^1, dst.dist, dst.target_dist);
		kfree(aux->km, p);
		return -1;
	}
	for (s = n_pathv - 2; s >= 1; --s) { // path found in a backward way, so we need to reverse it
		mg_llchain_t *q;
		if (aux->n_llc == aux->m_llc) KEXPAND(aux->km, aux->llc, aux->m_llc);
		q = &aux->llc[aux->n_llc++];
		q->off = q->cnt = q->score = 0;
		q->v = p[s].v^1; // when reversing a path, we also need to flip the orientation
		q->ed = -1;
	}
	kfree(aux->km, p);
	return 0;
}

/*
 * --dbg-gwfa-dump PREFIX: write every bridge_gwfa() call of at least mg_gwfa_dump_min iterations, with its inputs and
 * result, to PREFIX.txt (one GWI line per call), and for each input file the graph it was mapped to, to
 * PREFIX.<file>.gwg.gz, so that a call can be replayed on its own. The graph is written as it is in memory (its arcs in
 * their order, which GWFA visits them in), with the sequences of the connected components the recorded calls start in.
 */
char *mg_gwfa_dump_prefix = 0;
int64_t mg_gwfa_dump_min = 1000000;
int32_t mg_gwfa_dump_fi = 0; // the input file being mapped
static FILE *gwfa_dump_fp = 0;
static pthread_mutex_t gwfa_dump_mtx = PTHREAD_MUTEX_INITIALIZER;
static int32_t gwfa_dump_id = 0, gwfa_dump_n = 0, gwfa_dump_m = 0;
static uint32_t *gwfa_dump_seg = 0; // the segments the calls recorded for this file start from
static int64_t gwfa_stat_n = 0, gwfa_stat_iter = 0, gwfa_stat_us = 0; // all calls of this file, recorded or not

static void gwfa_dump(const gfa_edopt_t *opt, int32_t s_term, int32_t qs, int32_t qe, const char *q, uint32_t v0, int32_t off0,
					  uint32_t v1, int32_t off1, const gfa_edrst_t *r, double dt)
{
	int32_t j;
	pthread_mutex_lock(&gwfa_dump_mtx);
	if (gwfa_dump_fp == 0) {
		char *fn = (char*)malloc(strlen(mg_gwfa_dump_prefix) + 8);
		sprintf(fn, "%s.txt", mg_gwfa_dump_prefix);
		if ((gwfa_dump_fp = fopen(fn, "w")) == 0) {
			fprintf(stderr, "[E::%s] can't write %s\n", __func__, fn);
			exit(1);
		}
		free(fn);
	}
	fprintf(gwfa_dump_fp, "GWI\t%d\t%d\t%d\t%d\t%d\t%u\t%d\t%u\t%d\t%d\t%ld\t%d\t%d\t%d\t%d\t%.4f\t%d\t%ld\t%d\t%d\t%d\t%d\t",
			gwfa_dump_id++, mg_gwfa_dump_fi, qs, qe, qe - qs, v0, off0, v1, off1, s_term, (long)opt->i_term, opt->max_lag, opt->bw_dyn,
			opt->max_chk, opt->drop_inf, dt, r->s, (long)r->n_iter, r->s >= 0? (int32_t)r->end_v : -1, r->s >= 0? r->end_off : -1,
			r->s >= 0? r->wlen : -1, r->s >= 0? r->nv : 0);
	if (r->s >= 0)
		for (j = 0; j < r->nv; ++j)
			fprintf(gwfa_dump_fp, j? ",%d" : "%d", r->v[j]);
	else fputc('*', gwfa_dump_fp);
	fputc('\t', gwfa_dump_fp);
	fwrite(q, 1, qe - qs, gwfa_dump_fp);
	fputc('\n', gwfa_dump_fp);
	fflush(gwfa_dump_fp);
	if (gwfa_dump_n == gwfa_dump_m) {
		gwfa_dump_m = gwfa_dump_m? gwfa_dump_m<<1 : 64;
		gwfa_dump_seg = (uint32_t*)realloc(gwfa_dump_seg, gwfa_dump_m * sizeof(uint32_t));
	}
	gwfa_dump_seg[gwfa_dump_n++] = v0>>1;
	pthread_mutex_unlock(&gwfa_dump_mtx);
}

static void gwfa_gzwrite(gzFile fp, const void *p, size_t n) // gzwrite() takes an unsigned length
{
	const char *c = (const char*)p;
	while (n > 0) {
		unsigned m = n < (1U<<30)? (unsigned)n : 1U<<30;
		if (gzwrite(fp, c, m) != (int)m) {
			fprintf(stderr, "[E::%s] write error\n", __func__);
			exit(1);
		}
		c += m, n -= m;
	}
}

// called between mapping a file and augmenting the graph with it, from one thread
void mg_gwfa_dump_graph(const gfa_t *g)
{
	uint8_t *mark;
	uint32_t i, *stack, n_stack = 0;
	char *fn;
	gzFile fp;
	fprintf(stderr, "GWS\tfile=%d\tn_call=%ld\tn_iter=%ld\tsec=%.3f\tn_dump=%d\n", mg_gwfa_dump_fi, (long)gwfa_stat_n, (long)gwfa_stat_iter,
			gwfa_stat_us * 1e-6, gwfa_dump_n);
	gwfa_stat_n = gwfa_stat_iter = gwfa_stat_us = 0;
	if (gwfa_dump_n == 0) return;
	mark = (uint8_t*)calloc(g->n_seg, 1);
	stack = (uint32_t*)malloc(g->n_seg * sizeof(uint32_t));
	for (i = 0; i < (uint32_t)gwfa_dump_n; ++i) // mark the components the recorded calls start in
		if (!mark[gwfa_dump_seg[i]])
			mark[gwfa_dump_seg[i]] = 1, stack[n_stack++] = gwfa_dump_seg[i];
	while (n_stack > 0) {
		uint32_t x = stack[--n_stack], o;
		for (o = 0; o < 2; ++o) { // the arcs are symmetric, so the arcs out of both sides reach the whole component
			uint32_t v = x<<1|o, nv = gfa_arc_n(g, v), j;
			const gfa_arc_t *av = gfa_arc_a(g, v);
			for (j = 0; j < nv; ++j)
				if (!mark[av[j].w>>1])
					mark[av[j].w>>1] = 1, stack[n_stack++] = av[j].w>>1;
		}
	}
	fn = (char*)malloc(strlen(mg_gwfa_dump_prefix) + 32);
	sprintf(fn, "%s.%d.gwg.gz", mg_gwfa_dump_prefix, mg_gwfa_dump_fi);
	if ((fp = gzopen(fn, "wb1")) == 0) {
		fprintf(stderr, "[E::%s] can't write %s\n", __func__, fn);
		exit(1);
	}
	gwfa_gzwrite(fp, "GWG1", 4);
	gwfa_gzwrite(fp, &g->n_seg, 4);
	gwfa_gzwrite(fp, &g->n_arc, 8);
	for (i = 0; i < g->n_seg; ++i) {
		const gfa_seg_t *s = &g->seg[i];
		int32_t l = strlen(s->name);
		gwfa_gzwrite(fp, &s->len, 4);
		gwfa_gzwrite(fp, &l, 4);
		gwfa_gzwrite(fp, s->name, l);
		gwfa_gzwrite(fp, &mark[i], 1);
		if (mark[i]) gwfa_gzwrite(fp, s->seq, s->len);
	}
	gwfa_gzwrite(fp, g->arc, g->n_arc * sizeof(gfa_arc_t));
	gwfa_gzwrite(fp, g->idx, (size_t)g->n_seg * 2 * sizeof(uint64_t));
	gzclose(fp);
	free(fn); free(stack); free(mark);
	gwfa_dump_n = 0;
}

// one GWFA search from (v0,end0) to (v1,end1) for qseq[qs..qe); r->v is allocated from aux->km if r->s >= 0
static void bridge_gwfa1(bridge_aux_t *aux, const gfa_edopt_t *opt, int32_t gdp_max_ed, int32_t qs, int32_t qe, uint32_t v0, int32_t end0,
						 uint32_t v1, int32_t end1, gfa_edrst_t *r)
{
	void *z = gfa_ed_init(aux->km, opt, aux->g, aux->es, qe - qs, &aux->qseq[qs], v0, end0);
	gfa_ed_step(z, v1, end1, gdp_max_ed, r);
	gfa_ed_destroy(z);
}

/*
 * The pruned search (max_lag) drops every diagonal whose anti-diagonal lags the furthest one by more than gdp_max_ed/2.
 * In a repeat array the furthest diagonal can be on another copy that matches the query for tens of kb and then cannot
 * reach the target, while the true path, a few edits behind, is dropped within the first 16 steps; the search then fails
 * and shortest-k bridges the gap with a path that leaves the whole array to be inserted again. An unpruned search is exact
 * (the smallest edit distance, or none within gdp_max_ed) but its wavefront can grow without bound, so first_iter caps
 * it: it searches without pruning first and keeps that answer unless the search hit its cap.
 * With first_lag, the first search is instead the default lag-pruned one, without drop_inf (the search of --gdp-max-iter
 * alone, capped at first_iter), and the search with drop_inf runs only on the gaps where it hits that cap. Where the
 * lag-pruned search returns a path within first_iter, or fails below it, the result is the default's.
 */
static int32_t bridge_gwfa(bridge_aux_t *aux, int32_t kmer_size, int32_t gdp_max_ed, int32_t gdp_drop, const mg_lchain_t *l0, const mg_lchain_t *l1, int32_t *ed)
{
	uint32_t v0 = l0->v, v1 = l1->v;
	int32_t qs = l0->qe - kmer_size, qe = l1->qs + kmer_size, end0, end1, j, done = 0;
	int64_t n_iter_other = 0; // iterations of the search whose result is not kept
	gfa_edopt_t opt;
	gfa_edrst_t r;
	double t0 = mg_gwfa_dump_prefix? realtime() : 0.0;

	*ed = -1;
	end0 = l0->re - kmer_size;
	end1 = l1->rs + kmer_size - 1;

	gfa_edopt_init(&opt);
	opt.traceback = 1, opt.max_chk = 1000, opt.bw_dyn = 1000, opt.max_lag = gdp_max_ed/2;
	opt.i_term = aux->max_iter, opt.drop_inf = gdp_drop;
	if (aux->first_iter > 0) { // the first search is final unless it hit its cap (unpruned, a failure below the cap means no path within gdp_max_ed)
		gfa_edopt_t o1 = opt;
		o1.i_term = aux->first_iter;
		if (aux->first_lag) o1.drop_inf = 0; // the default lag-pruned search
		else o1.max_lag = 0;
		bridge_gwfa1(aux, &o1, gdp_max_ed, qs, qe, v0, end0, v1, end1, &r);
		if (r.s >= 0 || r.n_iter <= o1.i_term) done = 1;
		else n_iter_other += r.n_iter;
	}
	if (!done) {
		bridge_gwfa1(aux, &opt, gdp_max_ed, qs, qe, v0, end0, v1, end1, &r);
		if (mg_gwfa_dump_prefix && r.n_iter >= mg_gwfa_dump_min)
			gwfa_dump(&opt, gdp_max_ed, qs, qe, &aux->qseq[qs], v0, end0, v1, end1, &r, realtime() - t0);
	}
	if (mg_gwfa_dump_prefix) {
		__sync_fetch_and_add(&gwfa_stat_n, 1);
		__sync_fetch_and_add(&gwfa_stat_iter, r.n_iter + n_iter_other);
		__sync_fetch_and_add(&gwfa_stat_us, (int64_t)((realtime() - t0) * 1e6));
	}
	//fprintf(stdout, "qs=%d,qe=%d,v0=%c%s:%d:%d,v1=%c%s:%d,s=%d,nv=%d\n", qs, qe, "><"[v0&1], aux->g->seg[v0>>1].name, end0, aux->g->seg[v0>>1].len - end0 - 1, "><"[v1&1], aux->g->seg[v1>>1].name, end1, r.s, r.nv);
	if (r.s < 0) return 0;

	for (j = 1; j < r.nv - 1; ++j) {
		mg_llchain_t *q;
		if (aux->n_llc == aux->m_llc) KEXPAND(aux->km, aux->llc, aux->m_llc);
		q = &aux->llc[aux->n_llc++];
		q->off = q->cnt = q->score = 0;
		q->v = r.v[j];
		q->ed = -1;
	}
	kfree(aux->km, r.v);
	*ed = r.s;
	return 1;
}

// The search half of bridge_lchains() for two lchains on different segments: GWFA first (unless the query has several
// segments), shortest-k if that fails. Appends the intermediate vertices to aux->llc. Returns 1 if GWFA found the path
// (*ed set), 2 if shortest-k did (*ed = -1) and -1 if both failed (nothing appended). It is a pure function of the
// graph, the query and (l0,l1): it only allocates from aux->km and only writes aux->llc, so it can run on any thread.
static inline int32_t bridge_search(bridge_aux_t *aux, int32_t kmer_size, int32_t gdp_max_ed, int32_t gdp_drop, const mg_lchain_t *l0, const mg_lchain_t *l1, int32_t *ed)
{
	*ed = -1;
	if (aux->n_seg <= 1 && bridge_gwfa(aux, kmer_size, gdp_max_ed, gdp_drop, l0, l1, ed)) return 1;
	return bridge_shortk(aux, l0, l1) < 0? -1 : 2;
}

/*****************************************************************************
 * Bridging the gaps of one query in parallel
 *
 * mg_gchain_gen() bridges consecutive lchains l0 -> l1 of a gchain in order,
 * and the expensive part - bridge_search() above - depends only on l0 and l1
 * *after* resolve_overlap() has trimmed them, not on anything the loop has
 * done for earlier gaps: the shared llc, gc->a and the anchor counter are only
 * written by copy_lchain(), and the same-segment case never searches. So the
 * gaps of a query can be searched by kt_for(): first resolve_overlap() is run
 * for every qualifying gchain (Phase A, serial - it mutates lc[]), then every
 * gap between two different segments is searched into a private per-thread
 * arena (Phase B), and finally the original loop runs unchanged except that
 * bridge_lchains() replays a recorded result instead of searching (Phase C).
 * The recorded vertices are in the order the serial code appends them, so
 * the GFA is byte-identical whatever the thread count. Only the stderr
 * warnings of bridge_shortk() may come out in a different order.
 *****************************************************************************/

#define MG_BRIDGE_PAR_MIN_TASK 16 // don't start threads for fewer gaps than this

typedef struct { // one gap lc[st+j0] -> lc[st+j] between different segments
	int32_t st, j0, j;
	int32_t status;  // 1: GWFA found the path; 2: shortest-k did; -1: both failed
	int32_t ed, n_v; // GWFA edit distance (-1 unless status==1) and the intermediate vertices
	uint32_t *v;     // allocated from the worker's arena
} bridge_task_t;

typedef struct {
	int32_t kmer_size, gdp_max_ed, gdp_drop;
	const mg_lchain_t *lc;
	bridge_task_t *task;
	bridge_aux_t *aux; // one per thread; aux[tid].km is created on first use
} bridge_par_t;

static void bridge_worker(void *data, long k, int tid) // kt_for() callback: one gap per call
{
	bridge_par_t *bp = (bridge_par_t*)data;
	bridge_aux_t *aux = &bp->aux[tid];
	bridge_task_t *t = &bp->task[k];
	int32_t s, ed;
	if (aux->km == 0) aux->km = km_init(); // malloc-backed; the caller's arena is not thread-safe
	aux->n_llc = 0; // here llc is scratch that collects the vertices of this one search
	t->status = bridge_search(aux, bp->kmer_size, bp->gdp_max_ed, bp->gdp_drop, &bp->lc[t->st + t->j0], &bp->lc[t->st + t->j], &ed);
	t->ed = ed, t->n_v = aux->n_llc, t->v = 0;
	if (aux->n_llc > 0) {
		KMALLOC(aux->km, t->v, aux->n_llc);
		for (s = 0; s < aux->n_llc; ++s) t->v[s] = aux->llc[s].v;
	}
}

// res is the recorded Phase B result for this gap, or NULL to search here
static int32_t bridge_lchains(mg_gchains_t *gc, bridge_aux_t *aux, int32_t kmer_size, int32_t gdp_max_ed, int32_t gdp_drop, const mg_lchain_t *l0, const mg_lchain_t *l1, const mg128_t *a, const bridge_task_t *res)
{
	if (l1->v != l0->v) { // bridging two segments
		int32_t ed = -1;
		if (res) { // replay the result of the parallel search
			int32_t s;
			if (res->status < 0) return -1;
			for (s = 0; s < res->n_v; ++s) {
				mg_llchain_t *q;
				if (aux->n_llc == aux->m_llc) KEXPAND(aux->km, aux->llc, aux->m_llc);
				q = &aux->llc[aux->n_llc++];
				q->off = q->cnt = q->score = 0;
				q->v = res->v[s];
				q->ed = -1;
			}
			if (res->status == 1) ed = res->ed;
		} else if (bridge_search(aux, kmer_size, gdp_max_ed, gdp_drop, l0, l1, &ed) < 0) return -1;
		if (aux->n_llc == aux->m_llc) KEXPAND(aux->km, aux->llc, aux->m_llc);
		copy_lchain(&aux->llc[aux->n_llc++], l1, &aux->n_a, gc->a, a, ed);
	} else { // on one segment
		int32_t k;
		mg_llchain_t *t = &aux->llc[aux->n_llc - 1];
		for (k = 0; k < l1->cnt; ++k) { // FIXME: this part is made redundant by resolve_overlap()
			const mg128_t *ak = &a[l1->off + k];
			if ((int32_t)ak->x > l0->re && (int32_t)ak->y > l0->qe)
				break;
		}
		if (k < l1->cnt) { // l1 contained. TODO: check what is happening...
			t->cnt += l1->cnt - k, t->score += l1->score;
			memcpy(&gc->a[aux->n_a], &a[l1->off + k], (l1->cnt - k) * sizeof(mg128_t));
			aux->n_a += l1->cnt - k;
		}
	}
	return 0;
}

static void resolve_overlap(mg_lchain_t *l0, mg_lchain_t *l1, const mg128_t *a)
{
	int32_t j, x, y, shift0, shift1;
	// check the end of l0
	x = (int32_t)a[l1->off].x;
	y = (int32_t)a[l1->off].y;
	for (j = l0->cnt - 1; j >= 0; --j)
		if ((int32_t)a[l0->off + j].y <= y && (l0->v != l1->v || (int32_t)a[l0->off + j].x <= x))
			break;
	shift0 = l0->cnt - 1 - j;
	// check the start of l1
	x = (int32_t)a[l0->off + l0->cnt - 1].x;
	y = (int32_t)a[l0->off + l0->cnt - 1].y;
	for (j = 0; j < l1->cnt; ++j)
		if ((int32_t)a[l1->off + j].y >= y && (l0->v != l1->v || (int32_t)a[l1->off + j].x >= x))
			break;
	shift1 = j;
	assert(shift1 < l1->cnt); // this should never happen, or it is a bug
	// update
	if (shift0 > 0) {
		l0->cnt -= shift0;
		if (l0->cnt) { // l0->cnt may be 0 as the start of l0 may be changed and go into l1
			l0->qe = (int32_t)a[l0->off + l0->cnt - 1].y + 1;
			l0->re = (int32_t)a[l0->off + l0->cnt - 1].x + 1;
		}
	}
	if (shift1 > 0) {
		l1->off += shift1, l1->cnt -= shift1;
		l1->qs = (int32_t)a[l1->off].y + 1 - (int32_t)(a[l1->off].y>>32&0xff);
		l1->rs = (int32_t)a[l1->off].x + 1 - (int32_t)(a[l1->off].y>>32&0xff);
	}
	if (l0->cnt == 0) l0->qs = l0->qe = l1->qs, l0->rs = l0->re = l1->rs; // this line should have no effect
}

// hash of a gchain, computed before resolve_overlap() trims its lchains
static inline uint32_t gchain_hash(uint32_t hash, const mg_lchain_t *lc, int32_t n)
{
	int32_t j;
	for (j = 0; j < n; ++j)
		hash += kh_hash_uint32(lc[j].qs) + kh_hash_uint32(lc[j].re) + kh_hash_uint32(lc[j].v);
	return kh_hash_uint32(hash);
}

// With n_threads > 1 the gaps between different segments are searched in parallel; the result does not depend on n_threads.
mg_gchains_t *mg_gchain_gen(void *km_dst, void *km, const gfa_t *g, const gfa_edseq_t *es, int32_t n_u, const uint64_t *u,
							mg_lchain_t *lc, const mg128_t *a, uint32_t hash, int32_t min_gc_cnt, int32_t min_gc_score,
							int32_t gdp_max_ed, int32_t gdp_drop, int64_t gdp_max_iter, int64_t gdp_first, int gdp_first_lag, int32_t n_seg, const char *qseq, int n_threads)
{
	mg_gchains_t *gc;
	int32_t i, j, k, st, kmer_size, par, n_task = 0, m_task = 0, ti = 0, nt = 0;
	bridge_aux_t aux, *waux = 0;
	bridge_task_t *task = 0;
	uint8_t *keep = 0; // keep[i]: gchain i passes the filters, decided on the anchor counts BEFORE resolve_overlap()

	// preallocate gc->gc and gc->a
	KCALLOC(km_dst, gc, 1);
	if (n_u > 0) KCALLOC(km, keep, n_u);
	for (i = 0, st = 0; i < n_u; ++i) {
		int32_t m = 0, nui = (int32_t)u[i];
		for (j = 0; j < nui; ++j) m += lc[st + j].cnt; // m is the number of anchors in this gchain
		keep[i] = (m >= min_gc_cnt && u[i]>>32 >= min_gc_score);
		if (keep[i]) gc->n_gc++, gc->n_a += m;
		st += nui;
	}
	if (gc->n_gc == 0) { kfree(km, keep); return gc; }
	gc->km = km_dst;
	KCALLOC(km_dst, gc->gc, gc->n_gc);
	KMALLOC(km_dst, gc->a, gc->n_a);
	kmer_size = a[0].y>>32&0xff;

	par = (n_threads > 1);
	if (par) {
		// Phase A: hash and resolve_overlap() every qualifying gchain, then list the gaps between different segments
		// exactly as the core loop below will walk them
		for (i = k = 0, st = 0; i < n_u; ++i) {
			int32_t nui = (int32_t)u[i];
			if (keep[i]) {
				int32_t j0;
				gc->gc[k].hash = gchain_hash(hash, &lc[st], nui);
				for (j = 1; j < nui; ++j)
					resolve_overlap(&lc[st + j - 1], &lc[st + j], a);
				for (j0 = 0, j = 1; j < nui; ++j) {
					if (lc[st + j].cnt > 0) {
						if (lc[st + j].v != lc[st + j0].v) {
							if (n_task == m_task) KEXPAND(km, task, m_task);
							task[n_task].st = st, task[n_task].j0 = j0, task[n_task].j = j;
							++n_task;
						}
						j0 = j;
					}
				}
				++k;
			}
			st += nui;
		}
		// Phase B: search the gaps, each thread into its own arena
		if (n_task > 0) {
			bridge_par_t bp;
			nt = n_task >= MG_BRIDGE_PAR_MIN_TASK? n_threads : 1;
			if (nt > n_task) nt = n_task;
			KCALLOC(km, waux, nt);
			for (i = 0; i < nt; ++i)
				waux[i].g = g, waux[i].es = es, waux[i].n_seg = n_seg, waux[i].qseq = qseq, waux[i].max_iter = gdp_max_iter, waux[i].first_iter = gdp_first, waux[i].first_lag = gdp_first_lag;
			memset(&bp, 0, sizeof(bp));
			bp.kmer_size = kmer_size, bp.gdp_max_ed = gdp_max_ed, bp.gdp_drop = gdp_drop, bp.lc = lc, bp.task = task, bp.aux = waux;
			if (nt > 1) kt_for(nt, bridge_worker, &bp, n_task);
			else for (i = 0; i < n_task; ++i) bridge_worker(&bp, i, 0);
		}
		if (mg_dbg_flag & MG_DBG_LC_PROF) fprintf(stderr, "BP\tn_gap=%d\tnt=%d\n", n_task, nt);
	}

	// core loop (Phase C when par)
	memset(&aux, 0, sizeof(aux));
	aux.km = km, aux.g = g, aux.es = es, aux.n_seg = n_seg, aux.qseq = qseq, aux.max_iter = gdp_max_iter, aux.first_iter = gdp_first, aux.first_lag = gdp_first_lag;
	for (i = k = 0, st = 0, aux.n_a = 0; i < n_u; ++i) {
		int32_t n_a0 = aux.n_a, n_llc0 = aux.n_llc, nui = (int32_t)u[i];
		if (keep[i]) {
			int32_t j0;
			gc->gc[k].score = u[i]>>32;
			gc->gc[k].off = n_llc0;
			if (!par) { // otherwise done in Phase A
				gc->gc[k].hash = gchain_hash(hash, &lc[st], nui);
				for (j = 1; j < nui; ++j)
					resolve_overlap(&lc[st + j - 1], &lc[st + j], a);
			}

			if (aux.n_llc == aux.m_llc) KEXPAND(aux.km, aux.llc, aux.m_llc);
			copy_lchain(&aux.llc[aux.n_llc++], &lc[st], &aux.n_a, gc->a, a, -1); // copy the first lchain
			for (j0 = 0, j = 1; j < nui; ++j) {
				const mg_lchain_t *l0 = &lc[st + j0], *l1 = &lc[st + j];
				if (l1->cnt > 0) {
					const bridge_task_t *res = 0;
					int32_t ret, t;
					if (ti < n_task && task[ti].st == st && task[ti].j0 == j0 && task[ti].j == j) // the tasks are in walk order
						res = &task[ti++];
					ret = bridge_lchains(gc, &aux, kmer_size, gdp_max_ed, gdp_drop, l0, l1, a, res);
					if (ret < 0) { // rare: bridge step by step through the cnt==0 lchains, searching here
						for (t = j0; t < j; ++t) {
							ret = bridge_lchains(gc, &aux, kmer_size, gdp_max_ed, gdp_drop, &lc[st + t], &lc[st + t + 1], a, 0);
							assert(ret >= 0);
						}
					}
					j0 = j;
				}
			}

			gc->gc[k].cnt = aux.n_llc - n_llc0;
			gc->gc[k].n_anchor = aux.n_a - n_a0;
			++k;
		}
		st += nui;
	}
	assert(aux.n_a <= gc->n_a);
	assert(ti == n_task);
	for (i = 0; i < nt; ++i) // the recorded results live in the worker arenas
		if (waux[i].km) km_destroy(waux[i].km);
	kfree(km, waux);
	kfree(km, task);
	kfree(km, keep);

	gc->n_a = aux.n_a;
	gc->n_lc = aux.n_llc;
	KMALLOC(km_dst, gc->lc, aux.n_llc);
	memcpy(gc->lc, aux.llc, aux.n_llc * sizeof(mg_llchain_t));
	kfree(km, aux.llc);

	mg_gchain_extra(g, gc);
	mg_gchain_sort_by_score(km, gc);
	return gc;
}

void mg_gchain_free(mg_gchains_t *gs)
{
	void *km;
	int32_t i;
	if (gs == 0) return;
	km = gs->km;
	for (i = 0; i < gs->n_gc; ++i) {
		if (gs->gc[i].p) kfree(km, gs->gc[i].p);
		if (gs->gc[i].ds.ds) kfree(km, gs->gc[i].ds.ds);
		if (gs->gc[i].ds.off) kfree(km, gs->gc[i].ds.off);
	}
	kfree(km, gs->gc); kfree(km, gs->a); kfree(km, gs->lc);
	kfree(km, gs);
}
