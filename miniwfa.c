#include <string.h>
#include <assert.h>
#include <stdlib.h>
#include <stddef.h>
#include <stdio.h>
#include <pthread.h>
#include <sched.h>
#include "miniwfa.h"
#include "kalloc.h"
#include "kthread.h"

/*
 * Default setting
 */
void mwf_opt_init(mwf_opt_t *opt)
{
	memset(opt, 0, sizeof(*opt));
	opt->x  = 4; // corresponding SW score: m=1, x=3, o1=4, e1=3/2, o2=15, e2=1/2
	opt->o1 = 4, opt->e1 = 2;
	opt->o2 = 15, opt->e2 = 1;
	opt->kmer = 13, opt->max_occ = 2, opt->min_len = 30;
	opt->sub_iter = 300000000;
}

/*
 * Structs and simple functions for traceback
 */
typedef struct {
	int32_t lo, hi;
	uint8_t *x;
} wf_tb1_t;

typedef struct {
	int32_t m, n;
	wf_tb1_t *a;
} wf_tb_t;

static wf_tb1_t *wf_tb_add(void *km, wf_tb_t *tb, int32_t lo, int32_t hi)
{
	wf_tb1_t *p;
	if (tb->n == tb->m) {
		tb->m += (tb->m>>1) + 4;
		tb->a = Krealloc(km, wf_tb1_t, tb->a, tb->m);
	}
	p = &tb->a[tb->n++];
	p->lo = lo, p->hi = hi;
	p->x = Kcalloc(km, uint8_t, hi - lo + 1);
	return p;
}

typedef struct {
	int32_t m, n;
	uint32_t *cigar;
} wf_cigar_t;

static void wf_cigar_push1(void *km, wf_cigar_t *c, int32_t op, int32_t len)
{
	if (c->n && op == (c->cigar[c->n-1]&0xf)) {
		c->cigar[c->n-1] += len<<4;
	} else {
		if (c->n == c->m) {
			c->m = c->m + (c->m>>1) + 4;
			c->cigar = Krealloc(km, uint32_t, c->cigar, c->m);
		}
		c->cigar[c->n++] = len<<4 | op;
	}
}

/*
 * The stripe data structure
 */
#define WF_NEG_INF (-0x40000000)

typedef struct {
	int32_t lo, hi;
	int32_t cap; // diagonals mem has room for
	int32_t *mem, *H, *E1, *E2, *F1, *F2;
} wf_slice_t;

typedef struct {
	int32_t s, top, n, max_pen, lo, hi;
	wf_slice_t *a;
} wf_stripe_t;

/*
 * A slice keeps its memory from one round of the stripe to the next, with room for the band to widen, so that a long
 * alignment writes each new wavefront over the same few megabytes rather than over a new allocation at every step. In
 * a wide alignment the steps are bound by memory traffic, and more so when the band is split across threads.
 */
void wf_stripe_add(void *km, wf_stripe_t *wf, int32_t lo, int32_t hi)
{
	int32_t i, n, st, m1 = wf->max_pen + 1, m2 = m1 * 2;
	wf_slice_t *f;
	++wf->s;
	++wf->top;
	if (wf->top == wf->n) wf->top = 0;
	f = &wf->a[wf->top];
	f->lo = lo, f->hi = hi;
	n = hi - lo + 1;
	if (n > f->cap) {
		kfree(km, f->mem);
		f->cap = n + (n>>3) + 64;
		f->mem = Kmalloc(km, int32_t, 5 * ((int64_t)f->cap + m2));
	}
	st = f->cap + m2; // the distance between the five arrays
	f->H = f->mem + m1;
	f->E1 = f->H  + st;
	f->F1 = f->E1 + st;
	f->E2 = f->F1 + st;
	f->F2 = f->E2 + st;
	for (i = -m1; i < 0; ++i)
		f->H[i] = f->E1[i] = f->E2[i] = f->F1[i] = f->F2[i] = WF_NEG_INF;
	for (i = n; i < n + m1; ++i)
		f->H[i] = f->E1[i] = f->E2[i] = f->F1[i] = f->F2[i] = WF_NEG_INF;
	f->H -= lo, f->E1 -= lo, f->E2 -= lo, f->F1 -= lo, f->F2 -= lo; // such that f->H[lo] points to 0
}

static wf_stripe_t *wf_stripe_init(void *km, int32_t max_pen)
{
	int32_t i;
	wf_stripe_t *wf;
	wf = Kcalloc(km, wf_stripe_t, 1);
	wf->max_pen = max_pen;
	wf->n = max_pen + 1;
	wf->a = Kcalloc(km, wf_slice_t, wf->n);
	wf->lo = wf->hi = 0;
	for (i = 0; i < wf->n; ++i) {
		wf_slice_t *f;
		wf_stripe_add(km, wf, 0, 0);
		f = &wf->a[wf->top];
		f->H[0] = f->E1[0] = f->E2[0] = f->F1[0] = f->F2[0] = WF_NEG_INF;
	}
	wf->s = 0;
	wf->a[wf->top].H[0] = -1;
	return wf;
}

static void wf_stripe_destroy(void *km, wf_stripe_t *wf)
{
	int32_t i;
	for (i = 0; i < wf->n; ++i)
		kfree(km, wf->a[i].mem);
	kfree(km, wf->a);
	kfree(km, wf);
}

static inline wf_slice_t *wf_stripe_get(const wf_stripe_t *wf, int32_t x)
{
	int32_t y = wf->top - x;
	if (y < 0) y += wf->n;
	return &wf->a[y];
}

static inline int good_diag(int32_t d, int32_t k, int32_t tl, int32_t ql) // check if (d,k) falls within the DP matrix
{
	return ((k >= -1 && k < tl) && (d + k >= -1 && d + k < ql));
}

static void wf_stripe_shrink(wf_stripe_t *wf, int32_t tl, int32_t ql)
{
	int32_t j, d;
	for (d = wf->lo; d <= wf->hi; ++d) {
		for (j = 0; j < wf->n; ++j) {
			wf_slice_t *p = &wf->a[(wf->top + 1 + j) % wf->n];
			if (d < p->lo || d > p->hi) continue;
			if (good_diag(d, p->H[d], tl, ql)) break;
			if (good_diag(d, p->E1[d], tl, ql) || good_diag(d, p->F1[d], tl, ql)) break;
			if (good_diag(d, p->E2[d], tl, ql) || good_diag(d, p->F2[d], tl, ql)) break;
		}
		if (j < wf->n) break; // stop when we see a "good diagonal" in the stripe
	}
	assert(d <= wf->hi); // should never happen
	wf->lo = d;
	for (d = wf->hi; d >= wf->lo; --d) {
		for (j = 0; j < wf->n; ++j) {
			wf_slice_t *p = &wf->a[(wf->top + 1 + j) % wf->n];
			if (d < p->lo || d > p->hi) continue;
			if (good_diag(d, p->H[d], tl, ql)) break;
			if (good_diag(d, p->E1[d], tl, ql) || good_diag(d, p->F1[d], tl, ql)) break;
			if (good_diag(d, p->E2[d], tl, ql) || good_diag(d, p->F2[d], tl, ql)) break;
		}
		if (j < wf->n) break;
	}
	assert(d >= wf->lo);
	wf->hi = d;
}

typedef struct {
	int32_t s, d;
} wf_chkpt_t;

/*
 * Extend a diagonal along exact matches
 */

// pad strings with distinct characters
static void wf_pad_str(void *km, int32_t tl, const char *ts, int32_t ql, const char *qs, char **pts, char **pqs)
{
	uint8_t t[256];
	int32_t i, c1 = -1, c2 = -1;
	char *s1, *s2;
	*pts = *pqs = 0;
	// collect all used characters
	memset(t, 0, 256);
	for (i = 0; i < tl; ++i)
		if (t[(uint8_t)ts[i]] == 0)
			t[(uint8_t)ts[i]] = 1;
	for (i = 0; i < ql; ++i)
		if (t[(uint8_t)qs[i]] == 0)
			t[(uint8_t)qs[i]] = 1;
	for (i = 0; i < 256; ++i)
		if (t[i] == 0) {
			if (c1 < 0) c1 = i;
			else if (c2 < 0) c2 = i;
		}
	if (c1 < 0 || c2 < 0) return; // The two strings use >=255 characters. Unlikely for bio strings.
	s1 = Kmalloc(km, char, tl + ql + 16); // the two strings are allocated together
	s2 = s1 + tl + 8;
	memcpy(s1, ts, tl);
	for (i = tl; i < tl + 8; ++i) s1[i] = c1; // pad with c1
	memcpy(s2, qs, ql);
	for (i = ql; i < ql + 8; ++i) s2[i] = c2; // pad with c2
	*pts = s1, *pqs = s2;
}

// Extend a diagonal along exact matches.
static inline int32_t wf_extend1_padded(const char *ts, const char *qs, int32_t k, int32_t d)
{
	uint64_t cmp = 0;
	const char *ts_ = ts + 1;
	const char *qs_ = qs + d + 1;
	while (1) {
		uint64_t x = *(uint64_t*)(ts_ + k); // warning: unaligned memory access
		uint64_t y = *(uint64_t*)(qs_ + k);
		cmp = x ^ y;
		if (cmp == 0) k += 8;
		else break;
	}
	k += __builtin_ctzl(cmp) >> 3;
	return k;
}

/*
 * Core wf_next() routines
 */

// Force loop vectorization. Learned from WFA.
#if defined(__clang__)
  #define PRAGMA_LOOP_VECTORIZE _Pragma("clang loop vectorize(enable)")
#elif defined(__GNUC__)
  #define PRAGMA_LOOP_VECTORIZE _Pragma("GCC ivdep")
#else
  #define PRAGMA_LOOP_VECTORIZE _Pragma("ivdep")
#endif

#define wf_max(a, b) ((a) >= (b)? (a) : (b))

// On x86-64, the vectorized loops below are compiled for the default target and for AVX2; the twin is chosen at run time.
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define WF_AVX2_TWIN
#define WF_KERNEL static inline __attribute__((always_inline))
static int wf_has_avx2 = -1; // set once; the race between threads is benign

static inline int wf_use_avx2(void)
{
	if (wf_has_avx2 < 0) wf_has_avx2 = __builtin_cpu_supports("avx2");
	return wf_has_avx2;
}
#else
#define WF_KERNEL static inline
#endif

static void wf_next_prep(void *km, const mwf_opt_t *opt, wf_stripe_t *wf, int32_t lo, int32_t hi,
						 int32_t **H, int32_t **E1, int32_t **F1, int32_t **E2, int32_t **F2,
						 const int32_t **pHx, const int32_t **pHo1, const int32_t **pHo2,
						 const int32_t **pE1, const int32_t **pF1, const int32_t **pE2, const int32_t **pF2)
{
	const wf_slice_t *fx, *fo1, *fo2, *fe1, *fe2;
	wf_slice_t *ft;
	wf_stripe_add(km, wf, lo, hi);
	ft  = &wf->a[wf->top];
	fx  = wf_stripe_get(wf, opt->x);
	fo1 = wf_stripe_get(wf, opt->o1 + opt->e1);
	fo2 = wf_stripe_get(wf, opt->o2 + opt->e2);
	fe1 = wf_stripe_get(wf, opt->e1);
	fe2 = wf_stripe_get(wf, opt->e2);
	*pHx = fx->H, *pHo1 = fo1->H, *pHo2 = fo2->H, *pE1 = fe1->E1, *pE2 = fe2->E2, *pF1 = fe1->F1, *pF2 = fe2->F2;
	*H = ft->H, *E1 = ft->E1, *E2 = ft->E2, *F1 = ft->F1, *F2 = ft->F2;
}

WF_KERNEL void wf_next_score_core(int32_t lo, int32_t hi, int32_t *H, int32_t *E1, int32_t *F1, int32_t *E2, int32_t *F2,
								  const int32_t *pHx, const int32_t *pHo1, const int32_t *pHo2,
								  const int32_t *pE1, const int32_t *pF1, const int32_t *pE2, const int32_t *pF2)
{
	int32_t d;
	PRAGMA_LOOP_VECTORIZE
	for (d = lo; d <= hi; ++d) {
		int32_t h, f, e;
		E1[d] = wf_max(pHo1[d-1], pE1[d-1]);
		E2[d] = wf_max(pHo2[d-1], pE2[d-1]);
		e = wf_max(E1[d], E2[d]);
		F1[d] = wf_max(pHo1[d+1], pF1[d+1]) + 1;
		F2[d] = wf_max(pHo2[d+1], pF2[d+1]) + 1;
		f = wf_max(F1[d], F2[d]);
		h = wf_max(e, f);
		H[d] = wf_max(pHx[d] + 1, h);
		// if (H[d] >= -1) fprintf(stderr, "s=%d, d=%d, k=%d, (%d,%d)\n", wf->s, d, H[d], E1[d], F1[d]);
	}
}

WF_KERNEL void wf_next_tb_core(int32_t lo, int32_t hi, int32_t *H, int32_t *E1, int32_t *F1, int32_t *E2, int32_t *F2, uint8_t *ax,
							   const int32_t *pHx, const int32_t *pHo1, const int32_t *pHo2,
							   const int32_t *pE1, const int32_t *pF1, const int32_t *pE2, const int32_t *pF2)
{
	int32_t d;
	PRAGMA_LOOP_VECTORIZE
	for (d = lo; d <= hi; ++d) {
		int32_t h, f, e;
		uint8_t x = 0, ze, zf, z;
		x |= pHo1[d-1] >= pE1[d-1]? 0 : 0x08;
		E1[d] = wf_max(pHo1[d-1], pE1[d-1]);
		x |= pHo2[d-1] >= pE2[d-1]? 0 : 0x20;
		E2[d] = wf_max(pHo2[d-1], pE2[d-1]);
		ze = E1[d] >= E2[d]? 1 : 3;
		e = wf_max(E1[d], E2[d]);
		x |= pHo1[d+1] >= pF1[d+1]? 0 : 0x10;
		F1[d] = wf_max(pHo1[d+1], pF1[d+1]) + 1;
		x |= pHo2[d+1] >= pF2[d+1]? 0 : 0x40;
		F2[d] = wf_max(pHo2[d+1], pF2[d+1]) + 1;
		zf = F1[d] >= F2[d]? 2 : 4;
		f = wf_max(F1[d], F2[d]);
		z = e >= f? ze : zf;
		h = wf_max(e, f);
		z = pHx[d] + 1 >= h? 0 : z;
		H[d] = wf_max(pHx[d] + 1, h);
		ax[d] = x | z;
	}
}

// In the low-memory mode, propagate the snapshot ancestry along the traceback bits in ax[]
WF_KERNEL void wf_next_sf_core(int32_t lo, int32_t hi, const uint8_t *ax, int32_t *H, int32_t *E1, int32_t *F1, int32_t *E2, int32_t *F2,
							   const int32_t *pHx, const int32_t *pHo1, const int32_t *pHo2,
							   const int32_t *pE1, const int32_t *pF1, const int32_t *pE2, const int32_t *pF2)
{
	int32_t d;
	PRAGMA_LOOP_VECTORIZE
	for (d = lo; d <= hi; ++d) { // FIXME: merge this loop into the loop in wf_next_tb(). I tried but couldn't make clang vectorize.
		uint8_t x = ax[d];
		int32_t a, b, e1, f1, e2, f2, h;
		a = pHo1[d-1], b = pE1[d-1];
		e1 = E1[d] = (x&0x08) == 0? a : b;
		a = pHo1[d+1], b = pF1[d+1];
		f1 = F1[d] = (x&0x10) == 0? a : b;
		a = pHo2[d-1], b = pE2[d-1];
		e2 = E2[d] = (x&0x20) == 0? a : b;
		a = pHo2[d+1], b = pF2[d+1];
		f2 = F2[d] = (x&0x40) == 0? a : b;
		x &= 7; // select without ?: as gcc doesn't if-convert a 5-way PHI
		h = pHx[d];
		h ^= (h ^ e1) & -(int32_t)(x == 1);
		h ^= (h ^ f1) & -(int32_t)(x == 2);
		h ^= (h ^ e2) & -(int32_t)(x == 3);
		h ^= (h ^ f2) & -(int32_t)(x == 4);
		H[d] = h;
	}
}

#ifdef WF_AVX2_TWIN
__attribute__((target("avx2")))
static void wf_next_score_avx2(int32_t lo, int32_t hi, int32_t *H, int32_t *E1, int32_t *F1, int32_t *E2, int32_t *F2,
							   const int32_t *pHx, const int32_t *pHo1, const int32_t *pHo2,
							   const int32_t *pE1, const int32_t *pF1, const int32_t *pE2, const int32_t *pF2)
{
	wf_next_score_core(lo, hi, H, E1, F1, E2, F2, pHx, pHo1, pHo2, pE1, pF1, pE2, pF2);
}

__attribute__((target("avx2")))
static void wf_next_tb_avx2(int32_t lo, int32_t hi, int32_t *H, int32_t *E1, int32_t *F1, int32_t *E2, int32_t *F2, uint8_t *ax,
							const int32_t *pHx, const int32_t *pHo1, const int32_t *pHo2,
							const int32_t *pE1, const int32_t *pF1, const int32_t *pE2, const int32_t *pF2)
{
	wf_next_tb_core(lo, hi, H, E1, F1, E2, F2, ax, pHx, pHo1, pHo2, pE1, pF1, pE2, pF2);
}

__attribute__((target("avx2")))
static void wf_next_sf_avx2(int32_t lo, int32_t hi, const uint8_t *ax, int32_t *H, int32_t *E1, int32_t *F1, int32_t *E2, int32_t *F2,
							const int32_t *pHx, const int32_t *pHo1, const int32_t *pHo2,
							const int32_t *pE1, const int32_t *pF1, const int32_t *pE2, const int32_t *pF2)
{
	wf_next_sf_core(lo, hi, ax, H, E1, F1, E2, F2, pHx, pHo1, pHo2, pE1, pF1, pE2, pF2);
}
#endif

static void wf_next_score(int32_t lo, int32_t hi, int32_t *H, int32_t *E1, int32_t *F1, int32_t *E2, int32_t *F2,
						  const int32_t *pHx, const int32_t *pHo1, const int32_t *pHo2,
						  const int32_t *pE1, const int32_t *pF1, const int32_t *pE2, const int32_t *pF2)
{
#ifdef WF_AVX2_TWIN
	if (wf_use_avx2()) {
		wf_next_score_avx2(lo, hi, H, E1, F1, E2, F2, pHx, pHo1, pHo2, pE1, pF1, pE2, pF2);
		return;
	}
#endif
	wf_next_score_core(lo, hi, H, E1, F1, E2, F2, pHx, pHo1, pHo2, pE1, pF1, pE2, pF2);
}

static void wf_next_tb(int32_t lo, int32_t hi, int32_t *H, int32_t *E1, int32_t *F1, int32_t *E2, int32_t *F2, uint8_t *ax,
					   const int32_t *pHx, const int32_t *pHo1, const int32_t *pHo2,
					   const int32_t *pE1, const int32_t *pF1, const int32_t *pE2, const int32_t *pF2)
{
#ifdef WF_AVX2_TWIN
	if (wf_use_avx2()) {
		wf_next_tb_avx2(lo, hi, H, E1, F1, E2, F2, ax, pHx, pHo1, pHo2, pE1, pF1, pE2, pF2);
		return;
	}
#endif
	wf_next_tb_core(lo, hi, H, E1, F1, E2, F2, ax, pHx, pHo1, pHo2, pE1, pF1, pE2, pF2);
}

static void wf_next_sf(int32_t lo, int32_t hi, const uint8_t *ax, int32_t *H, int32_t *E1, int32_t *F1, int32_t *E2, int32_t *F2,
					   const int32_t *pHx, const int32_t *pHo1, const int32_t *pHo2,
					   const int32_t *pE1, const int32_t *pF1, const int32_t *pE2, const int32_t *pF2)
{
#ifdef WF_AVX2_TWIN
	if (wf_use_avx2()) {
		wf_next_sf_avx2(lo, hi, ax, H, E1, F1, E2, F2, pHx, pHo1, pHo2, pE1, pF1, pE2, pF2);
		return;
	}
#endif
	wf_next_sf_core(lo, hi, ax, H, E1, F1, E2, F2, pHx, pHo1, pHo2, pE1, pF1, pE2, pF2);
}

/*
 * Parallel wavefronts
 *
 * With opt->n_threads > 1, a step whose band is wide enough is split by diagonal into parts, one per thread. A cell of
 * the next wavefront depends only on earlier wavefronts, and the extension of a diagonal along exact matches only on
 * that diagonal, so each part computes exactly what the serial loop computes for its diagonals. Where the serial loop
 * stops at the first diagonal to reach the end of the matrix, the parts each report their first such diagonal and the
 * lowest one is taken. Everything else - allocation, the band bounds, shrinking, snapshots, traceback - stays on the
 * calling thread, so the result does not depend on the number of threads. The threads are started at the first step
 * wide enough to split, so an alignment that never gets that wide never starts any. Between steps they spin briefly,
 * then yield, then sleep. A band holds ~10^4 diagonals and a step takes tens of microseconds, so a step is the unit.
 */
#ifndef WF_PAR_MIN_PART
#define WF_PAR_MIN_PART 2048 // a part has at least this many diagonals; a narrower band stays on the calling thread
#endif
#define WF_PAR_MAX      256  // threads at most
#define WF_SPIN         2000 // pause instructions before yielding, when waiting for a step
#define WF_YIELD        200  // yields before sleeping

typedef void (*wf_job_f)(void *data, int32_t i);

typedef struct wf_pool_s wf_pool_t;

typedef struct {
	wf_pool_t *p;
	int32_t i;
	int32_t gen;    // bumped by the caller to hand the worker a part of the current step
	int32_t asleep; // set by the worker, under p->mtx, while it waits on cv
	pthread_cond_t cv;
	char pad[64];   // keep the workers' gen off each other's cache lines
} wf_worker_t;

struct wf_pool_s {
	int32_t n; // threads in all, the caller's included
	int32_t n_done, quit; // shared; accessed with the __atomic builtins
	wf_job_f func;
	void *data;
	pthread_mutex_t mtx;
	pthread_t *tid;
	wf_worker_t *w;
};

typedef struct {
	int32_t n_threads;
	int32_t (*n_threads_now)(void*); // from mwf_opt_t
	void *n_threads_data;
	wf_pool_t *pool; // started by the first step wide enough to split
} wf_par_t;

static inline void wf_pause(void)
{
#if defined(__x86_64__) || defined(__i386__)
	__builtin_ia32_pause();
#endif
}

// A worker waits for its gen to change: it spins, then yields, then sleeps. A worker that a step does not need is not
// woken, so with fewer parts than threads the rest go to sleep rather than take CPU from other work.
static void *wf_worker(void *arg)
{
	wf_worker_t *w = (wf_worker_t*)arg;
	wf_pool_t *p = w->p;
	int32_t gen = 0;
	for (;;) {
		int32_t g, k;
		for (k = 0; (g = __atomic_load_n(&w->gen, __ATOMIC_SEQ_CST)) == gen; ++k) {
			if (k < WF_SPIN) {
				wf_pause();
			} else if (k < WF_SPIN + WF_YIELD) {
				sched_yield();
			} else { // sleep; wf_pool_wake() signals a sleeper
				pthread_mutex_lock(&p->mtx);
				__atomic_store_n(&w->asleep, 1, __ATOMIC_SEQ_CST);
				while (__atomic_load_n(&w->gen, __ATOMIC_SEQ_CST) == gen)
					pthread_cond_wait(&w->cv, &p->mtx);
				__atomic_store_n(&w->asleep, 0, __ATOMIC_SEQ_CST);
				pthread_mutex_unlock(&p->mtx);
				k = -1;
			}
		}
		gen = g;
		if (__atomic_load_n(&p->quit, __ATOMIC_SEQ_CST)) break;
		p->func(p->data, w->i);
		__atomic_fetch_add(&p->n_done, 1, __ATOMIC_SEQ_CST);
	}
	return 0;
}

// Hand worker i the current step. Both sides use sequentially consistent atomics: either the worker sees the new gen
// before it waits, or the caller sees it asleep and signals it under the mutex it waits with.
static void wf_pool_wake(wf_pool_t *p, int32_t i)
{
	wf_worker_t *w = &p->w[i];
	__atomic_store_n(&w->gen, w->gen + 1, __ATOMIC_SEQ_CST);
	if (__atomic_load_n(&w->asleep, __ATOMIC_SEQ_CST)) {
		pthread_mutex_lock(&p->mtx);
		pthread_cond_signal(&w->cv);
		pthread_mutex_unlock(&p->mtx);
	}
}

static wf_pool_t *wf_pool_init(int32_t n)
{
	int32_t i;
	wf_pool_t *p;
	p = (wf_pool_t*)calloc(1, sizeof(wf_pool_t));
	p->n = n;
	pthread_mutex_init(&p->mtx, 0);
	p->tid = (pthread_t*)calloc(n, sizeof(pthread_t));
	p->w = (wf_worker_t*)calloc(n, sizeof(wf_worker_t));
	for (i = 1; i < n; ++i) {
		p->w[i].p = p, p->w[i].i = i;
		pthread_cond_init(&p->w[i].cv, 0);
		pthread_create(&p->tid[i], 0, wf_worker, &p->w[i]);
	}
	return p;
}

static void wf_pool_destroy(wf_pool_t *p)
{
	int32_t i;
	if (p == 0) return;
	__atomic_store_n(&p->quit, 1, __ATOMIC_SEQ_CST);
	for (i = 1; i < p->n; ++i)
		wf_pool_wake(p, i);
	for (i = 1; i < p->n; ++i) {
		pthread_join(p->tid[i], 0);
		pthread_cond_destroy(&p->w[i].cv);
	}
	pthread_mutex_destroy(&p->mtx);
	free(p->tid);
	free(p->w);
	free(p);
}

static void wf_pool_run(wf_pool_t *p, int32_t n, wf_job_f func, void *data) // func(data, i) for every i in [0, n); i = 0 on the caller
{
	int32_t i, k;
	p->func = func, p->data = data;
	__atomic_store_n(&p->n_done, 0, __ATOMIC_SEQ_CST);
	for (i = 1; i < n; ++i)
		wf_pool_wake(p, i);
	func(data, 0);
	for (k = 0; __atomic_load_n(&p->n_done, __ATOMIC_SEQ_CST) < n - 1; ++k) {
		if (k < WF_SPIN) wf_pause();
		else sched_yield();
	}
}

static void wf_par_init(wf_par_t *par, const mwf_opt_t *opt)
{
	int32_t n = opt->n_threads;
	par->n_threads = n < 1? 1 : n < WF_PAR_MAX? n : WF_PAR_MAX;
	par->n_threads_now = opt->n_threads_now, par->n_threads_data = opt->n_threads_data;
	par->pool = 0;
}

static void wf_par_destroy(wf_par_t *par)
{
	wf_pool_destroy(par->pool);
	par->pool = 0;
}

static int32_t wf_par_parts(const wf_par_t *par, int32_t w) // the number of parts to split a band of w diagonals into
{
	int32_t n;
	if (par == 0 || par->n_threads <= 1) return 1;
	n = w / WF_PAR_MIN_PART;
	if (n > par->n_threads) n = par->n_threads;
	if (n > 1 && par->n_threads_now) {
		int32_t m = par->n_threads_now(par->n_threads_data);
		if (n > m) n = m;
	}
	return n < 1? 1 : n;
}

static void wf_par_run(wf_par_t *par, int32_t n, wf_job_f func, void *data)
{
	if (par->pool == 0) par->pool = wf_pool_init(par->n_threads);
	wf_pool_run(par->pool, n, func, data);
}

static inline void wf_part(int32_t lo, int32_t hi, int32_t i, int32_t n, int32_t *a, int32_t *b) // part i of n of [lo,hi]
{
	int64_t w = (int64_t)hi - lo + 1;
	*a = lo + (int32_t)(w * i / n);
	*b = lo + (int32_t)(w * (i + 1) / n) - 1;
}

// Extend the diagonals [a,b] of H along exact matches. *hit is the first diagonal to reach the end of the matrix, whose
// H is left as it is, as the serial loop always left it, and *eq is whether it had nothing to extend; INT32_MAX if none.
static inline void wf_ext_range(int32_t *H, int32_t a, int32_t b, int32_t tl, const char *pts, int32_t ql, const char *pqs, int32_t *hit, int8_t *eq)
{
	int32_t d;
	*hit = INT32_MAX, *eq = 0;
	for (d = a; d <= b; ++d) {
		int32_t k;
		if (H[d] < -1 || d + H[d] < -1 || H[d] >= tl || d + H[d] >= ql) continue;
		k = wf_extend1_padded(pts, pqs, H[d], d);
		if (k == tl - 1 && d + k == ql - 1) {
			*hit = d, *eq = (k == H[d]);
			break;
		}
		H[d] = k;
	}
}

/*
 * One step: compute the next wavefront (and in the low-memory mode its snapshot ancestry), then extend it. The serial
 * loop did the two in separate passes, with the band bounds, shrinking and the stop tests in between; none of those
 * reads anything an extension changes (an extension only moves a diagonal that is inside the matrix further along it,
 * and stops at its edge), so each part does both for its diagonals with one synchronization per step.
 */
typedef struct {
	int32_t n_parts, lo, hi, tl, ql;
	int32_t *H, *E1, *F1, *E2, *F2;
	const int32_t *pHx, *pHo1, *pHo2, *pE1, *pF1, *pE2, *pF2;
	uint8_t *ax; // traceback bits; 0 for the score-only kernel
	int32_t is_sf;
	int32_t *sH, *sE1, *sF1, *sE2, *sF2;
	const int32_t *sHx, *sHo1, *sHo2, *sE1p, *sF1p, *sE2p, *sF2p;
	const char *pts, *pqs;
	int32_t hit[WF_PAR_MAX]; // per part, from wf_ext_range()
	int8_t eq[WF_PAR_MAX];
} wf_next_job_t;

static void wf_next_part(void *data, int32_t i)
{
	wf_next_job_t *j = (wf_next_job_t*)data;
	int32_t a, b;
	if (i >= j->n_parts) return;
	wf_part(j->lo, j->hi, i, j->n_parts, &a, &b);
	if (j->ax) wf_next_tb(a, b, j->H, j->E1, j->F1, j->E2, j->F2, j->ax, j->pHx, j->pHo1, j->pHo2, j->pE1, j->pF1, j->pE2, j->pF2);
	else wf_next_score(a, b, j->H, j->E1, j->F1, j->E2, j->F2, j->pHx, j->pHo1, j->pHo2, j->pE1, j->pF1, j->pE2, j->pF2);
	if (j->is_sf)
		wf_next_sf(a, b, j->ax, j->sH, j->sE1, j->sF1, j->sE2, j->sF2, j->sHx, j->sHo1, j->sHo2, j->sE1p, j->sF1p, j->sE2p, j->sF2p);
	wf_ext_range(j->H, a, b, j->tl, j->pts, j->ql, j->pqs, &j->hit[i], &j->eq[i]);
}

// Run a step; return the lowest diagonal of the new wavefront to reach the end of the matrix, or INT32_MAX
static int32_t wf_next_run(wf_par_t *par, wf_next_job_t *j, int8_t *eq)
{
	int32_t i, d = INT32_MAX;
	j->n_parts = wf_par_parts(par, j->hi - j->lo + 1);
	if (j->n_parts > 1) wf_par_run(par, j->n_parts, wf_next_part, j);
	else wf_next_part(j, 0);
	for (i = 0; i < j->n_parts; ++i)
		if (j->hit[i] < d) d = j->hit[i], *eq = j->eq[i];
	return d;
}

/*
 * Core algorithm
 */
static int32_t wf_next_basic(void *km, void *km_tb, const mwf_opt_t *opt, wf_par_t *par, wf_stripe_t *wf, wf_tb_t *tb, int32_t lo, int32_t hi,
							 int32_t tl, const char *pts, int32_t ql, const char *pqs, int8_t *eq)
{
	int32_t d;
	wf_next_job_t j;
	memset(&j, 0, offsetof(wf_next_job_t, hit));
	j.lo = lo, j.hi = hi, j.tl = tl, j.ql = ql, j.pts = pts, j.pqs = pqs;
	wf_next_prep(km, opt, wf, lo, hi, &j.H, &j.E1, &j.F1, &j.E2, &j.F2, &j.pHx, &j.pHo1, &j.pHo2, &j.pE1, &j.pF1, &j.pE2, &j.pF2);
	if (tb) j.ax = wf_tb_add(km_tb, tb, lo, hi)->x - lo;
	d = wf_next_run(par, &j, eq);
	if (j.H[lo] >= -1 || j.E1[lo] >= -1 || j.F1[lo] >= -1 || j.E2[lo] >= -1 || j.F2[lo] >= -1) wf->lo = lo;
	if (j.H[hi] >= -1 || j.E1[hi] >= -1 || j.F1[hi] >= -1 || j.E2[hi] >= -1 || j.F2[hi] >= -1) wf->hi = hi;
	return d;
}

static uint32_t *wf_traceback(void *km, const mwf_opt_t *opt, wf_tb_t *tb, int32_t t_end, const char *ts, int32_t q_end, const char *qs, int32_t last, int32_t *n_cigar)
{
	wf_cigar_t cigar = {0,0,0};
	int32_t i = q_end, k = t_end, s = tb->n - 1;
	while (i >= 0 && k >= 0) {
		int32_t k0 = k, j, x, state, ext;
		if (last == 0) { // if the previous state is 0, check exact matches
			while (i >= 0 && k >= 0 && qs[i] == ts[k])
				--i, --k;
			if (k0 - k > 0)
				wf_cigar_push1(km, &cigar, 7, k0 - k);
			if (i < 0 || k < 0) break;
		}
		assert(s >= 0);
		j = i - k - tb->a[s].lo;
		assert(j <= tb->a[s].hi - tb->a[s].lo);
		x = tb->a[s].x[j];
		state = last == 0? x&7 : last;
		ext = state > 0? x>>(state+2)&1 : 0; // whether an extension
		//fprintf(stderr, "s=%d, %d->%d, ext=%d%d%d%d, i=%d, k=%d\n", s, last, state, x>>3&1, x>>4&1, x>>5&1, x>>6&1, i, k);
		if (state == 0) {
			wf_cigar_push1(km, &cigar, 8, 1);
			--i, --k, s -= opt->x;
		} else if (state == 1) {
			wf_cigar_push1(km, &cigar, 1, 1);
			--i, s -= ext? opt->e1 : opt->o1 + opt->e1;
		} else if (state == 3) {
			wf_cigar_push1(km, &cigar, 1, 1);
			--i, s -= ext? opt->e2 : opt->o2 + opt->e2;
		} else if (state == 2) {
			wf_cigar_push1(km, &cigar, 2, 1);
			--k, s -= ext? opt->e1 : opt->o1 + opt->e1;
		} else if (state == 4) {
			wf_cigar_push1(km, &cigar, 2, 1);
			--k, s -= ext? opt->e2 : opt->o2 + opt->e2;
		} else abort();
		last = state > 0 && ext? state : 0;
	}
	if (opt->flag&MWF_F_DEBUG) fprintf(stderr, "s0=%d, s=%d, i=%d, k=%d\n", tb->n-1, s, i, k);
	if (i >= 0) wf_cigar_push1(km, &cigar, 1, i + 1);
	else if (k >= 0) wf_cigar_push1(km, &cigar, 2, k + 1);
	for (i = 0; i < cigar.n>>1; ++i) { // reverse to the input order
		uint32_t t = cigar.cigar[i];
		cigar.cigar[i] = cigar.cigar[cigar.n - i - 1];
		cigar.cigar[cigar.n - i - 1] = t;
	}
	*n_cigar = cigar.n;
	return cigar.cigar;
}

// pts and pqs MUST BE padded with wf_pad_str()
static void mwf_wfa_core(void *km, const mwf_opt_t *opt, wf_par_t *par, int32_t tl, const char *pts, int32_t ql, const char *pqs, int32_t n_seg, wf_chkpt_t *seg, mwf_rst_t *r)
{
	int32_t max_pen, sid, d, is_tb = !!(opt->flag&MWF_F_CIGAR), last_state = 0, stopped = 0;
	int8_t eq = 0;
	wf_slice_t *p;
	wf_stripe_t *wf;
	wf_tb_t tb = {0,0,0};
	void *km_tb, *km_st;

	memset(r, 0, sizeof(*r));
	km_tb = is_tb && !(opt->flag&MWF_F_NO_KALLOC)? km_init2(km, 0) : 0;
	km_st = !(opt->flag&MWF_F_NO_KALLOC)? km_init2(km, 0) : 0;
	max_pen = opt->x;
	max_pen = max_pen > opt->o1 + opt->e1? max_pen : opt->o1 + opt->e1;
	max_pen = max_pen > opt->o2 + opt->e2? max_pen : opt->o2 + opt->e2;
	wf = wf_stripe_init(km_st, max_pen);
	assert(pts);

	sid = 0;
	p = &wf->a[wf->top];
	wf_ext_range(p->H, p->lo, p->hi, tl, pts, ql, pqs, &d, &eq); // the first wavefront
	while (d == INT32_MAX) { // until a diagonal reaches the end of the matrix
		int32_t lo, hi;
		if (is_tb && seg && sid < n_seg && seg[sid].s == wf->s) {
			assert(seg[sid].d >= wf->lo && seg[sid].d <= wf->hi);
			wf->lo = wf->hi = seg[sid++].d;
		}
		lo = wf->lo > -tl? wf->lo - 1 : -tl;
		hi = wf->hi <  ql? wf->hi + 1 :  ql;
		d = wf_next_basic(km_st, km_tb, opt, par, wf, is_tb? &tb : 0, lo, hi, tl, pts, ql, pqs, &eq);
		if ((wf->s&0xff) == 0) wf_stripe_shrink(wf, tl, ql);
		r->n_iter += hi - lo + 1;
		if ((opt->max_iter > 0 && r->n_iter > opt->max_iter) || (opt->max_s > 0 && wf->s > opt->max_s)) {
			stopped = 1;
			break;
		}
	}
	if (!stopped && eq && is_tb)
		last_state = tb.a[tb.n-1].x[d - tb.a[tb.n-1].lo] & 7;
	r->s = stopped? -1 : wf->s;
	if (is_tb && !stopped)
		r->cigar = wf_traceback(km, opt, &tb, tl-1, pts, ql-1, pqs, last_state, &r->n_cigar);
	if (km_st == 0) wf_stripe_destroy(km_st, wf);
	else km_destroy(km_st);
	km_destroy(km_tb);
	if (is_tb && !stopped)
		r->cigar = (uint32_t*)krelocate(km, r->cigar, r->n_cigar * sizeof(*r->cigar));
}

/*
 * Low-memory mode
 */
typedef struct {
	int32_t n, n_intv, max_s;
	int32_t *x;
	uint64_t *intv;
} wf_ss_t; // snapshot

typedef struct {
	int32_t n, m;
	wf_ss_t *a;
} wf_sss_t;

static void wf_snapshot1(void *km, wf_stripe_t *sf, wf_ss_t *ss)
{
	int32_t j, k, t;
	ss->n = 0, ss->max_s = sf->s;
	for (j = 0; j < sf->n; ++j)
		ss->n += 5 * (sf->a[j].hi - sf->a[j].lo + 1);
	ss->x = Kmalloc(km, int32_t, ss->n);
	ss->n_intv = sf->n;
	ss->intv = Kmalloc(km, uint64_t, ss->n_intv);
	for (j = 0, t = 0; j < sf->n; ++j) {
		wf_slice_t *p;
		k = (sf->top + 1 + j) % sf->n;
		p = &sf->a[k];
		ss->intv[j] = (uint64_t)p->lo << 32 | (p->hi - p->lo + 1) * 5;
		for (k = p->lo; k <= p->hi; ++k) {
			ss->x[t] = p->H[k],  p->H[k]  = t++;
			ss->x[t] = p->E1[k], p->E1[k] = t++;
			ss->x[t] = p->F1[k], p->F1[k] = t++;
			ss->x[t] = p->E2[k], p->E2[k] = t++;
			ss->x[t] = p->F2[k], p->F2[k] = t++;
		}
	}
	assert(t == ss->n);
}

static void wf_snapshot(void *km, wf_sss_t *sss, wf_stripe_t *sf)
{
	if (sss->n == sss->m) {
		sss->m += (sss->m>>1) + 8;
		sss->a = Krealloc(km, wf_ss_t, sss->a, sss->m);
	}
	wf_snapshot1(km, sf, &sss->a[sss->n++]);
}

static void wf_snapshot_free(void *km, wf_sss_t *sss)
{
	int32_t j;
	for (j = 0; j < sss->n; ++j) {
		kfree(km, sss->a[j].x);
		kfree(km, sss->a[j].intv);
	}
	kfree(km, sss->a);
}

static int32_t wf_next_seg(void *km, const mwf_opt_t *opt, wf_par_t *par, uint8_t *xbuf, wf_stripe_t *wf, wf_stripe_t *sf, int32_t lo, int32_t hi,
						   int32_t tl, const char *pts, int32_t ql, const char *pqs)
{
	int32_t d;
	int8_t eq;
	wf_next_job_t j;
	memset(&j, 0, offsetof(wf_next_job_t, hit));
	j.lo = lo, j.hi = hi, j.ax = xbuf - lo, j.is_sf = 1, j.tl = tl, j.ql = ql, j.pts = pts, j.pqs = pqs;
	// both stripes get their new slice first; the traceback bits of a diagonal (ax) are then all its ancestry needs
	wf_next_prep(km, opt, wf, lo, hi, &j.H, &j.E1, &j.F1, &j.E2, &j.F2, &j.pHx, &j.pHo1, &j.pHo2, &j.pE1, &j.pF1, &j.pE2, &j.pF2);
	wf_next_prep(km, opt, sf, lo, hi, &j.sH, &j.sE1, &j.sF1, &j.sE2, &j.sF2, &j.sHx, &j.sHo1, &j.sHo2, &j.sE1p, &j.sF1p, &j.sE2p, &j.sF2p);
	d = wf_next_run(par, &j, &eq);
	// the bounds are tested on the ancestry stripe's new slice, as they always were here
	if (j.sH[lo] >= -1 || j.sE1[lo] >= -1 || j.sF1[lo] >= -1 || j.sE2[lo] >= -1 || j.sF2[lo] >= -1) wf->lo = lo;
	if (j.sH[hi] >= -1 || j.sE1[hi] >= -1 || j.sF1[hi] >= -1 || j.sE2[hi] >= -1 || j.sF2[hi] >= -1) wf->hi = hi;
	return d;
}

static wf_chkpt_t *wf_traceback_seg(void *km, wf_sss_t *sss, int32_t last, int32_t *n_seg)
{
	int32_t j;
	wf_chkpt_t *seg;
	*n_seg = sss->n;
	seg = Kmalloc(km, wf_chkpt_t, sss->n);
	for (j = sss->n - 1; j >= 0; --j) {
		int32_t k, m;
		wf_ss_t *p = &sss->a[j];
		for (k = 0, m = 0; k < p->n_intv; ++k) {
			if (last >= m && last < m + (int32_t)p->intv[k])
				break;
			m += (int32_t)p->intv[k];
		}
		assert(k < p->n_intv);
		seg[j].s = p->max_s - (p->n_intv - k - 1);
		seg[j].d = (int32_t)(p->intv[k]>>32) + (last - m) / 5;
		last = p->x[last];
	}
	assert(last == -1);
	return seg;
}

static wf_chkpt_t *mwf_wfa_seg(void *km, const mwf_opt_t *opt, wf_par_t *par, int32_t tl, const char *pts, int32_t ql, const char *pqs, int32_t *n_seg_)
{
	int32_t max_pen, last, n_seg, d;
	int8_t eq;
	wf_slice_t *p;
	wf_stripe_t *wf, *sf;
	wf_sss_t sss = {0,0,0};
	uint8_t *xbuf;
	wf_chkpt_t *seg;
	void *km_st;

	km_st = !(opt->flag&MWF_F_NO_KALLOC)? km_init2(km, 0) : 0;
	max_pen = opt->x;
	max_pen = max_pen > opt->o1 + opt->e1? max_pen : opt->o1 + opt->e1;
	max_pen = max_pen > opt->o2 + opt->e2? max_pen : opt->o2 + opt->e2;
	xbuf = Kcalloc(km_st, uint8_t, tl + ql + 1);
	wf = wf_stripe_init(km_st, max_pen);
	sf = wf_stripe_init(km_st, max_pen);
	assert(pts);

	p = &wf->a[wf->top];
	wf_ext_range(p->H, p->lo, p->hi, tl, pts, ql, pqs, &d, &eq); // the first wavefront
	while (d == INT32_MAX) { // until a diagonal reaches the end of the matrix
		int32_t lo, hi;
		lo = wf->lo > -tl? wf->lo - 1 : -tl;
		hi = wf->hi <  ql? wf->hi + 1 :  ql;
		if ((wf->s + 1) % opt->step == 0)
			wf_snapshot(km_st, &sss, sf);
		d = wf_next_seg(km_st, opt, par, xbuf, wf, sf, lo, hi, tl, pts, ql, pqs);
		if ((wf->s&0xff) == 0) wf_stripe_shrink(wf, tl, ql);
	}
	last = sf->a[sf->top].H[d];
	seg = wf_traceback_seg(km, &sss, last, &n_seg);
	if (km_st == 0) {
		wf_snapshot_free(km_st, &sss);
		wf_stripe_destroy(km_st, wf);
		wf_stripe_destroy(km_st, sf);
		kfree(km_st, xbuf);
	} else km_destroy(km_st);

	seg = (wf_chkpt_t*)krelocate(km, seg, n_seg * sizeof(*seg));
	*n_seg_ = n_seg;
	return seg;
}

static inline int64_t wf_gap_pen0(const mwf_opt_t *opt, int32_t len) // as wf_gap_pen(), but 0 for no gap
{
	int64_t s1, s2;
	if (len == 0) return 0;
	s1 = opt->o1 + (int64_t)opt->e1 * len, s2 = opt->o2 + (int64_t)opt->e2 * len;
	return s1 < s2? s1 : s2;
}

/*
 * Shortcut for a gap where, after trimming the exact prefix (p) and suffix (q), one side is a run of 'N' and the other
 * side has no 'N'. As 'N' matches nothing, an alignment of the two middles is k mismatches, a deletion of tm-k and an
 * insertion of qm-k, and when two gaps (k=0) are cheaper than any k>0 they are the optimal alignment, which deletes the
 * N run and inserts the other middle. With the default scoring that holds for tm,qm>=16, with score 2*o2+e2*(tm+qm);
 * with other penalties every k is checked (and a gap open must cost something, or more gaps would do as well). The
 * optimal alignment is then only ambiguous in the placement of the two gaps, which is resolved as wf_traceback() would.
 * Along a tandem repeat a gap can slide further than its own length. max_s is honored, and with the default scoring
 * so is max_iter, by bounding the number of cells the full WFA would visit. With other penalties the cap is not
 * modelled, so this can return the optimal alignment where the capped WFA would have given up. Return 0 if the
 * shortcut does not apply.
 */
static int wf_ngap(void *km, const mwf_opt_t *opt, int32_t tl, const char *ts, int32_t ql, const char *qs, mwf_rst_t *r)
{
	int32_t i, n, p, q, tm, qm, nm, nl, a, b, in_t, def;
	int64_t s;
	const char *N, *R, *T;
	wf_cigar_t c = {0,0,0};

	def = (opt->x == 4 && opt->o1 == 4 && opt->e1 == 2 && opt->o2 == 15 && opt->e2 == 1);
	if (!def && (opt->o1 <= 0 || opt->o2 <= 0)) return 0;
	in_t = (memchr(ts, 'N', tl) != 0);
	if (in_t == (memchr(qs, 'N', ql) != 0)) return 0; // exactly one side has 'N'
	for (p = 0; p < tl && p < ql && ts[p] == qs[p]; ++p) {}
	for (q = 0; p + q < tl && p + q < ql && ts[tl-1-q] == qs[ql-1-q]; ++q) {}
	tm = tl - p - q, qm = ql - p - q;
	if (def && (tm < 16 || qm < 16)) return 0; // mismatches could be cheaper than two gaps
	if (tm == 0 || qm == 0) return 0;
	if (in_t) N = ts, nl = tl, nm = tm, R = qs + p;
	else N = qs, nl = ql, nm = qm, R = ts + p;
	for (i = 0, n = 0; i < nl; ++i) n += (N[i] == 'N');
	if (n != nm) return 0; // the middle of the N side is not all 'N'
	if (def) {
		s = 2 * opt->o2 + opt->e2 * (tm + qm);
	} else {
		int32_t k, m = tm < qm? tm : qm;
		s = wf_gap_pen0(opt, tm) + wf_gap_pen0(opt, qm);
		for (k = 1; k <= m && (int64_t)k * opt->x <= s; ++k) // past that, the mismatches alone cost more than the gaps
			if ((int64_t)k * opt->x + wf_gap_pen0(opt, tm - k) + wf_gap_pen0(opt, qm - k) <= s)
				return 0; // the two gaps are not the unique optimum
		if (s > INT32_MAX) return 0;
	}
	memset(r, 0, sizeof(*r));
	if (opt->max_s > 0 && s > opt->max_s) {
		r->s = -1;
		return 1;
	}
	if (def && opt->max_iter > 0) {
		// The band grows by one diagonal per side per score until clamped, and wf_stripe_shrink() only drops a diagonal
		// after a path of the current score could have left the matrix on it. This gives an upper and a lower bound.
		int64_t lo = 0, hi = 0;
		for (i = 1; i <= s; ++i) {
			int32_t w = i >= 27? i - 15 : i >= 7? (i - 3) / 2 : 1; // max half-width at score i
			int32_t l = w < tl? -w : -tl, h = w < ql? w : ql;
			hi += h - l + 1;
			if (l < i - 14 - 2 * tm) l = i - 14 - 2 * tm;
			if (h > 2 * qm + 14 - i) h = 2 * qm + 14 - i;
			if (h >= l) lo += h - l + 1;
		}
		if (lo > opt->max_iter) {
			r->s = -1;
			return 1;
		}
		if (hi > opt->max_iter) return 0; // undecided
	}
	r->s = s;
	if (!(opt->flag & MWF_F_CIGAR)) return 1;
	T = ts + tl - q; // the suffix
	for (a = 0; a < q && T[a] == R[a]; ++a) {} // the gap after the N run may slide right by a (R runs on into the suffix)
	if (in_t) { // N run on the target: deletion, then insertion
		if (p) wf_cigar_push1(km, &c, 7, p);
		wf_cigar_push1(km, &c, 2, tm);
		if (a == q && q) wf_cigar_push1(km, &c, 7, q);
		wf_cigar_push1(km, &c, 1, qm);
		if (a < q) wf_cigar_push1(km, &c, 7, q);
	} else if (a == 0) { // N run on the query: deletion, then insertion; the deletion may slide left by b
		for (b = 0; b < p && ts[p-1-b] == R[tm-1-b]; ++b) {} // R[tm-1-b] runs back into the prefix
		if (p - b) wf_cigar_push1(km, &c, 7, p - b);
		wf_cigar_push1(km, &c, 2, tm);
		if (b) wf_cigar_push1(km, &c, 7, b);
		wf_cigar_push1(km, &c, 1, qm);
		if (q) wf_cigar_push1(km, &c, 7, q);
	} else { // N run on the query: insertion, then deletion
		if (p) wf_cigar_push1(km, &c, 7, p);
		wf_cigar_push1(km, &c, 1, qm);
		if (a == q) wf_cigar_push1(km, &c, 7, q);
		wf_cigar_push1(km, &c, 2, tm);
		if (a < q) wf_cigar_push1(km, &c, 7, q);
	}
	r->cigar = c.cigar, r->n_cigar = c.n;
	return 1;
}

static void wf_wfa_exact(void *km, const mwf_opt_t *opt, wf_par_t *par, int32_t tl, const char *ts, int32_t ql, const char *qs, mwf_rst_t *r)
{
	int32_t n_seg = 0;
	wf_chkpt_t *seg = 0;
	char *pts, *pqs;

	if (wf_ngap(km, opt, tl, ts, ql, qs, r)) return;
	wf_pad_str(km, tl, ts, ql, qs, &pts, &pqs);
	if (opt->step > 0)
		seg = mwf_wfa_seg(km, opt, par, tl, pts, ql, pqs, &n_seg);
	mwf_wfa_core(km, opt, par, tl, pts, ql, pqs, n_seg, seg, r);
	kfree(km, seg);
	kfree(km, pts);
}

void mwf_wfa_exact(void *km, const mwf_opt_t *opt, int32_t tl, const char *ts, int32_t ql, const char *qs, mwf_rst_t *r)
{
	wf_par_t par;
	wf_par_init(&par, opt);
	wf_wfa_exact(km, opt, &par, tl, ts, ql, qs, r);
	wf_par_destroy(&par);
}

/*
 * Heuristics
 */
static int32_t mg_lis_64(void *km, int32_t n, const uint64_t *a, int32_t *b)
{
	int32_t i, k, L = 0, *M, *P = b;
	KMALLOC(km, M, n+1);
	for (i = 0; i < n; ++i) {
		int32_t lo = 1, hi = L, newL;
		while (lo <= hi) {
			int32_t mid = (lo + hi + 1) >> 1;
			if (a[M[mid]] < a[i]) lo = mid + 1;
			else hi = mid - 1;
		}
		newL = lo, P[i] = M[newL - 1], M[newL] = i;
		if (newL > L) L = newL;
	}
	k = M[L];
	memcpy(M, P, n * sizeof(int32_t));
	for (i = L - 1; i >= 0; --i) b[i] = k, k = M[k];
	kfree(km, M);
	return L;
}

extern void radix_sort_gfa64(uint64_t*, uint64_t*);
extern unsigned char seq_nt4_table[256];

static int32_t mg_fc_kmer(int32_t len, const char *seq, int32_t rid, int32_t k, uint64_t *a)
{
	int32_t i, l, n;
	uint64_t x, mask = (1ULL<<k*2) - 1;
	for (i = l = 0, x = 0, n = 0; i < len; ++i) {
		int32_t c = seq_nt4_table[(uint8_t)seq[i]];
		if (c < 4) {
			x = (x << 2 | c) & mask;
			if (++l >= k) a[n++] = (x<<1|rid) << 32 | i;
		} else l = 0, x = 0;
	}
	return n;
}

static uint64_t *mg_chain(void *km, int32_t l1, const char *s1, int32_t l2, const char *s2, int32_t k, int32_t max_occ, int32_t *n_lis_)
{
	int32_t i, n_a, n_b, m_b, i0, n_lis, *lis;
	uint64_t *a, *b;

	*n_lis_ = 0;
	if (l1 < k || l2 < k) return 0;
	assert(k >= 2 && k <= 15);

	// collect k-mers
	KMALLOC(km, a, l1 + l2);
	n_a = mg_fc_kmer(l1, s1, 0, k, a);
	n_a += mg_fc_kmer(l2, s2, 1, k, &a[n_a]);
	radix_sort_gfa64(a, a + n_a);

	// collect k-mer matches
	n_b = m_b = 0, b = 0;
	for (i0 = 0, i = 1; i <= n_a; ++i) {
		if (i == n_a || a[i0]>>33 != a[i]>>33) {
			if (i - i0 >= 2) {
				int32_t j, s, t;
				for (j = i0; j < i && (a[j]>>32&1) == 0; ++j) {}
				if (j > i0 && j < i && j - i0 <= max_occ && i - j <= max_occ) {
					for (s = i0; s < j; ++s)
						for (t = j; t < i; ++t) {
							if (n_b == m_b) KEXPAND(km, b, m_b);
							b[n_b++] = a[s]<<32 | (uint32_t)a[t];
						}
				}
			}
			i0 = i;
		}
	}
	kfree(km, a);

	// find co-linear chain with LIS
	radix_sort_gfa64(b, b + n_b);
	for (i = 0; i < n_b; ++i)
		b[i] = b[i]>>32 | b[i]<<32;
	KMALLOC(km, lis, n_b);
	n_lis = mg_lis_64(km, n_b, b, lis);
	a = Kmalloc(km, uint64_t, n_lis);
	for (i = 0; i < n_lis; ++i) a[i] = b[lis[i]];
	kfree(km, lis);
	kfree(km, b);
	b = Kmalloc(km, uint64_t, n_lis);
	memcpy(b, a, sizeof(uint64_t) * n_lis);
	kfree(km, a);
	*n_lis_ = n_lis;
	for (i = 0; i < n_lis; ++i) // switch back, such that seq1 on the high bits
		b[i] = b[i]>>32 | b[i]<<32;
	return b;
}

static double mwf_ksim(void *km, int32_t l1, const char *s1, int32_t l2, const char *s2, int32_t k)
{
	int32_t i, i0, j, n_a, n1 = 0, n2 = 0, t1 = 0, t2 = 0;
	double p1, p2;
	uint64_t *a;
	if (l1 < k || l2 < k) return 0;
	assert(k >= 2 && k <= 15);
	KMALLOC(km, a, l1 + l2);
	n_a = mg_fc_kmer(l1, s1, 0, k, a);
	n_a += mg_fc_kmer(l2, s2, 1, k, &a[n_a]);
	radix_sort_gfa64(a, a + n_a);
	for (i0 = 0, i = 1; i <= n_a; ++i) {
		if (i == n_a || a[i0]>>33 != a[i]>>33) {
			int32_t m1, m2, min;
			for (j = i0; j < i && (a[j]>>32&1) == 0; ++j) {}
			m1 = j - i0, m2 = i - j;
			min = m1 < m2? m1 : m2;
			n1 += m1, n2 += m2;
			if (m1 > 0 && m2 > 0)
				t1 += min, t2 += min;
			i0 = i;
		}
	}
	kfree(km, a);
	p1 = (double)t1 / n1, p2 = (double)t2 / n2;
	return p1 > p2? p1 : p2;
}

#define kroundup32(x) (--(x), (x)|=(x)>>1, (x)|=(x)>>2, (x)|=(x)>>4, (x)|=(x)>>8, (x)|=(x)>>16, ++(x))

static void wf_cigar_push(void *km, wf_cigar_t *c, int32_t n_cigar, const uint32_t *cigar)
{
	if (n_cigar == 0) return;
	wf_cigar_push1(km, c, cigar[0]&0xf, cigar[0]>>4);
	if (c->n + n_cigar - 1 > c->m) {
		c->m = c->n + n_cigar - 1;
		kroundup32(c->m);
		c->cigar = Krealloc(km, uint32_t, c->cigar, c->m);
	}
	memcpy(&c->cigar[c->n], &cigar[1], sizeof(*cigar) * (n_cigar - 1));
	c->n += n_cigar - 1;
}

static int32_t wf_anchor_filter(int32_t n, uint64_t *a, int32_t tl, int32_t ql, int32_t k, int32_t min_l)
{
	int32_t i, st, x0, y0, x1, y1, j, l, m;
	for (i = 0, x0 = y0 = x1 = y1 = 0, st = -1, l = 0; i <= n; ++i) {
		int32_t x, y;
		if (i == n) x = tl, y = ql;
		else x = (int32_t)(a[i]>>32) + 1, y = (int32_t)a[i] + 1;
		if (x - x0 != y - y0) {
			//fprintf(stderr, "X\t%d\t(%d,%d) -> (%d,%d)\n", l, x0, y0, x, y);
			if (l < min_l)
				for (j = st > 0? st : 0; j < i; ++j)
					a[j] = 0;
			x0 = x, y0 = y, st = i, l = k;
		} else l += x - x1;
		x1 = x, y1 = y;
	}
	for (i = 0, m = 0; i < n; ++i)
		if (a[i] != 0) a[m++] = a[i];
	return m;
}

static int32_t wf_chain_anchors(void *km, const mwf_opt_t *opt, int32_t tl, const char *ts, int32_t ql, const char *qs, uint64_t **a)
{
	int32_t n_a;
	*a = mg_chain(km, tl, ts, ql, qs, opt->kmer, opt->max_occ, &n_a);
	return wf_anchor_filter(n_a, *a, tl, ql, opt->kmer, opt->min_len);
}

// Close the gaps between anchors. Without anchors, this is the exact alignment of the whole gap.
static void wf_chain_core(void *km, void *km_wfa, const mwf_opt_t *opt, wf_par_t *par, int32_t tl, const char *ts, int32_t ql, const char *qs, int32_t n_a, const uint64_t *a, mwf_rst_t *r)
{
	int32_t i, x0, y0;
	wf_cigar_t c = {0,0,0};

	r->s = 0;
	for (i = 0, x0 = y0 = 0; i <= n_a; ++i) {
		int32_t x1, y1;
		if (i == n_a) x1 = tl, y1 = ql;
		else x1 = (int32_t)(a[i]>>32) + 1, y1 = (int32_t)a[i] + 1;
		if (i < n_a && x1 - x0 == y1 - y0 && x1 - x0 <= opt->kmer) {
			if (opt->flag&MWF_F_CIGAR)
				wf_cigar_push1(km, &c, 7, x1 - x0);
		} else if (x0 < x1 && y0 < y1) {
			if (x1 - x0 >= 10000 && y1 - y0 >= 10000 && mwf_ksim(km, x1 - x0, &ts[x0], y1 - y0, &qs[y0], opt->kmer) < 0.02) {
				if (opt->flag&MWF_F_CIGAR) {
					wf_cigar_push1(km, &c, 2, x1 - x0);
					wf_cigar_push1(km, &c, 1, y1 - y0);
				}
				r->s += opt->o2 * 2 + opt->e2 * ((x1 - x0) + (y1 - y0));
			} else {
				mwf_rst_t q;
				q.s = -1;
				if (opt->step > 0 && opt->sub_iter > 0) { // try the standard mode first; it gives the same alignment when it finishes
					mwf_opt_t opt1 = *opt;
					opt1.step = 0, opt1.max_iter = opt->sub_iter;
					wf_wfa_exact(km_wfa, &opt1, par, x1 - x0, &ts[x0], y1 - y0, &qs[y0], &q);
				}
				if (q.s < 0) wf_wfa_exact(km_wfa, opt, par, x1 - x0, &ts[x0], y1 - y0, &qs[y0], &q);
				if (opt->flag&MWF_F_CIGAR)
					wf_cigar_push(km, &c, q.n_cigar, q.cigar);
				r->s += q.s;
				kfree(km_wfa, q.cigar);
			}
		} else if (x0 < x1) {
			wf_cigar_push1(km, &c, 2, x1 - x0);
			r->s += opt->o2 + (x1 - x0) * opt->e2 < opt->o1 + (x1 - x0) * opt->e1? opt->o2 + (x1 - x0) * opt->e2 : opt->o1 + (x1 - x0) * opt->e1;
		} else if (y0 < y1) {
			wf_cigar_push1(km, &c, 1, y1 - y0);
			r->s += opt->o2 + (y1 - y0) * opt->e2 < opt->o1 + (y1 - y0) * opt->e1? opt->o2 + (y1 - y0) * opt->e2 : opt->o1 + (y1 - y0) * opt->e1;
		}
		x0 = x1, y0 = y1;
	}
	r->n_cigar = c.n, r->cigar = c.cigar;
	r->cigar = (uint32_t*)krelocate(km, r->cigar, r->n_cigar * sizeof(*r->cigar));
}

/*
 * wf_chain_core() with threads: the gaps that need an alignment are aligned in parallel, the biggest first, each in
 * an arena of its own, and the CIGAR is then put together in the order of the gaps, as wf_chain_core() does. Each
 * gap's alignment depends only on the gap, so the result is the same. Once no gap is left to start, the gaps still
 * running may split their wide wavefronts across the threads the others have left (wf_gap_threads_now()), with the
 * same result again.
 */
typedef struct {
	int32_t x0, x1, y0, y1;
	int32_t s, n_cigar, di; // di: the gap is closed as a deletion and an insertion (low k-mer similarity)
	uint32_t *cigar;        // malloc'ed
} wf_gap_t;

typedef struct {
	const mwf_opt_t *opt;
	const char *ts, *qs;
	wf_gap_t *gap;
	const uint64_t *ord; // size<<32 | gap, in ascending order
	int32_t n;
	int32_t n_started, n_done; // gaps; the __atomic builtins
} wf_gap_par_t;

// The threads one gap's alignment may split its wavefronts across now (opt->n_threads_now of the gaps): none while gaps
// are still queued, then an equal part of what the whole alignment may use, among the gaps still running.
static int32_t wf_gap_threads_now(void *data)
{
	wf_gap_par_t *p = (wf_gap_par_t*)data;
	int32_t started, running, m;
	started = __atomic_load_n(&p->n_started, __ATOMIC_RELAXED);
	if (started < p->n) return 1;
	running = started - __atomic_load_n(&p->n_done, __ATOMIC_RELAXED);
	m = p->opt->n_threads_now? p->opt->n_threads_now(p->opt->n_threads_data) : p->opt->n_threads;
	if (running > 1) m /= running;
	return m < 1? 1 : m;
}

static void wf_gap_worker(void *data, long k, int tid)
{
	wf_gap_par_t *p = (wf_gap_par_t*)data;
	mwf_opt_t opt = *p->opt;
	wf_gap_t *g = &p->gap[(uint32_t)p->ord[p->n - 1 - k]];
	int32_t x0 = g->x0, x1 = g->x1, y0 = g->y0, y1 = g->y1;
	void *km = km_init2(0, 0);
	opt.n_threads_now = wf_gap_threads_now, opt.n_threads_data = p;
	__atomic_fetch_add(&p->n_started, 1, __ATOMIC_RELAXED);
	if (x1 - x0 >= 10000 && y1 - y0 >= 10000 && mwf_ksim(km, x1 - x0, &p->ts[x0], y1 - y0, &p->qs[y0], opt.kmer) < 0.02) {
		g->di = 1;
	} else {
		mwf_rst_t q;
		wf_par_t par;
		wf_par_init(&par, &opt);
		q.s = -1;
		if (opt.step > 0 && opt.sub_iter > 0) { // as in wf_chain_core()
			mwf_opt_t opt1 = opt;
			opt1.step = 0, opt1.max_iter = opt.sub_iter;
			wf_wfa_exact(km, &opt1, &par, x1 - x0, &p->ts[x0], y1 - y0, &p->qs[y0], &q);
		}
		if (q.s < 0) wf_wfa_exact(km, &opt, &par, x1 - x0, &p->ts[x0], y1 - y0, &p->qs[y0], &q);
		wf_par_destroy(&par);
		g->s = q.s, g->n_cigar = q.n_cigar;
		if (q.n_cigar > 0) {
			g->cigar = (uint32_t*)malloc(q.n_cigar * 4);
			memcpy(g->cigar, q.cigar, q.n_cigar * 4);
		}
	}
	__atomic_fetch_add(&p->n_done, 1, __ATOMIC_RELAXED);
	km_destroy(km);
}

static void wf_chain_core_par(void *km, void *km_wfa, const mwf_opt_t *opt, int32_t tl, const char *ts, int32_t ql, const char *qs, int32_t n_a, const uint64_t *a, mwf_rst_t *r, int n_threads)
{
	int32_t i, x0, y0, n_gap = 0, k;
	wf_cigar_t c = {0,0,0};
	wf_gap_t *gap;
	uint64_t *ord;
	wf_gap_par_t p;

	gap = Kcalloc(km_wfa, wf_gap_t, n_a + 1);
	for (i = 0, x0 = y0 = 0; i <= n_a; ++i) { // the gaps that wf_chain_core() aligns, in its order
		int32_t x1, y1;
		if (i == n_a) x1 = tl, y1 = ql;
		else x1 = (int32_t)(a[i]>>32) + 1, y1 = (int32_t)a[i] + 1;
		if (!(i < n_a && x1 - x0 == y1 - y0 && x1 - x0 <= opt->kmer) && x0 < x1 && y0 < y1) {
			wf_gap_t *g = &gap[n_gap++];
			g->x0 = x0, g->x1 = x1, g->y0 = y0, g->y1 = y1;
		}
		x0 = x1, y0 = y1;
	}
	ord = Kmalloc(km_wfa, uint64_t, n_gap);
	for (k = 0; k < n_gap; ++k)
		ord[k] = (uint64_t)((gap[k].x1 - gap[k].x0) + (gap[k].y1 - gap[k].y0)) << 32 | k;
	radix_sort_gfa64(ord, ord + n_gap);
	p.opt = opt, p.ts = ts, p.qs = qs, p.gap = gap, p.ord = ord, p.n = n_gap, p.n_started = p.n_done = 0;
	kt_for(n_threads, wf_gap_worker, &p, n_gap);
	kfree(km_wfa, ord);

	r->s = 0;
	for (i = 0, x0 = y0 = 0, k = 0; i <= n_a; ++i) { // the loop of wf_chain_core(), with the gaps aligned already
		int32_t x1, y1;
		if (i == n_a) x1 = tl, y1 = ql;
		else x1 = (int32_t)(a[i]>>32) + 1, y1 = (int32_t)a[i] + 1;
		if (i < n_a && x1 - x0 == y1 - y0 && x1 - x0 <= opt->kmer) {
			if (opt->flag&MWF_F_CIGAR)
				wf_cigar_push1(km, &c, 7, x1 - x0);
		} else if (x0 < x1 && y0 < y1) {
			wf_gap_t *g = &gap[k++];
			assert(g->x0 == x0 && g->y0 == y0);
			if (g->di) {
				if (opt->flag&MWF_F_CIGAR) {
					wf_cigar_push1(km, &c, 2, x1 - x0);
					wf_cigar_push1(km, &c, 1, y1 - y0);
				}
				r->s += opt->o2 * 2 + opt->e2 * ((x1 - x0) + (y1 - y0));
			} else {
				if (opt->flag&MWF_F_CIGAR)
					wf_cigar_push(km, &c, g->n_cigar, g->cigar);
				r->s += g->s;
				free(g->cigar);
			}
		} else if (x0 < x1) {
			wf_cigar_push1(km, &c, 2, x1 - x0);
			r->s += opt->o2 + (x1 - x0) * opt->e2 < opt->o1 + (x1 - x0) * opt->e1? opt->o2 + (x1 - x0) * opt->e2 : opt->o1 + (x1 - x0) * opt->e1;
		} else if (y0 < y1) {
			wf_cigar_push1(km, &c, 1, y1 - y0);
			r->s += opt->o2 + (y1 - y0) * opt->e2 < opt->o1 + (y1 - y0) * opt->e1? opt->o2 + (y1 - y0) * opt->e2 : opt->o1 + (y1 - y0) * opt->e1;
		}
		x0 = x1, y0 = y1;
	}
	assert(k == n_gap);
	kfree(km_wfa, gap);
	r->n_cigar = c.n, r->cigar = c.cigar;
	r->cigar = (uint32_t*)krelocate(km, r->cigar, r->n_cigar * sizeof(*r->cigar));
}

void mwf_wfa_chain(void *km, const mwf_opt_t *opt, int32_t tl, const char *ts, int32_t ql, const char *qs, mwf_rst_t *r)
{
	int32_t n_a;
	uint64_t *a;
	void *km_wfa;
	wf_par_t par;

	wf_par_init(&par, opt);
	km_wfa = !(opt->flag&MWF_F_NO_KALLOC)? km_init2(km, 0) : 0;
	n_a = wf_chain_anchors(km_wfa, opt, tl, ts, ql, qs, &a);
	wf_chain_core(km, km_wfa, opt, &par, tl, ts, ql, qs, n_a, a, r);
	if (km_wfa == 0) kfree(km_wfa, a);
	km_destroy(km_wfa);
	wf_par_destroy(&par);
}

static inline int64_t wf_gap_pen(const mwf_opt_t *opt, int32_t len)
{
	int64_t s1 = opt->o1 + (int64_t)opt->e1 * len, s2 = opt->o2 + (int64_t)opt->e2 * len;
	return s1 < s2? s1 : s2;
}

void mwf_wfa_auto(void *km, const mwf_opt_t *opt0, int32_t tl, const char *ts, int32_t ql, const char *qs, mwf_rst_t *r)
{
	mwf_wfa_auto_par(km, opt0, tl, ts, ql, qs, r, 1);
}

void mwf_wfa_auto_par(void *km, const mwf_opt_t *opt0, int32_t tl, const char *ts, int32_t ql, const char *qs, mwf_rst_t *r, int n_threads)
{
	mwf_opt_t opt = *opt0;
	int32_t n_a = -1;
	uint64_t *a = 0;
	void *km_wfa;
	wf_par_t par;

	wf_par_init(&par, &opt);
	km_wfa = !(opt.flag&MWF_F_NO_KALLOC)? km_init2(km, 0) : 0;
	opt.step = 0, opt.max_iter = 100000000;
	if ((wf_gap_pen(&opt, tl) + wf_gap_pen(&opt, ql)) * (tl + ql + 1) > opt.max_iter) // exact WFA may exceed max_iter; chain first
		n_a = wf_chain_anchors(km_wfa, &opt, tl, ts, ql, qs, &a);
	if (n_a == 0) memset(r, 0, sizeof(*r)), r->s = -1; // no anchors: the chain mode is the exact alignment anyway; skip the capped attempt
	else wf_wfa_exact(km, &opt, &par, tl, ts, ql, qs, r);
	if (r->s < 0) {
		if (n_a < 0) n_a = wf_chain_anchors(km_wfa, &opt, tl, ts, ql, qs, &a);
		if (opt.flag & MWF_F_CIGAR) opt.step = 5000;
		opt.max_iter = -1;
		if (n_threads > 1 && n_a > 0) wf_chain_core_par(km, km_wfa, &opt, tl, ts, ql, qs, n_a, a, r, n_threads);
		else wf_chain_core(km, km_wfa, &opt, &par, tl, ts, ql, qs, n_a, a, r);
	}
	if (km_wfa == 0) kfree(km_wfa, a);
	km_destroy(km_wfa);
	wf_par_destroy(&par);
}
