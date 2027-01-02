#include <stdlib.h>
#include "mgpriv.h"
#include "ksort.h"
#include "kthread.h"

int mg_verbose = 1;
int mg_dbg_flag = 0;
double mg_realtime0;

#define sort_key_128x(a) ((a).x)
KRADIX_SORT_INIT(128x, mg128_t, sort_key_128x, 8)

KSORT_INIT_GENERIC(uint32_t)

/*
 * radix_sort_128x() with threads, giving the same order: the in-place radix sort is not stable, so a parallel
 * sort has to do what it does. Each level is the same permutation of the range into buckets by the same byte as
 * rs_sort_128x() makes (done here by one thread; when all keys fall in one bucket it moves nothing, and is skipped),
 * after which the buckets are independent: they are sorted in parallel, the biggest first, each by rs_sort_128x()
 * or rs_insertsort_128x() as the serial sort would, and a bucket that holds much of the range the same way as the
 * range, with threads.
 */
#ifndef RS_PAR_MIN
#define RS_PAR_MIN 0x10000 // sort a range smaller than this with one thread
#endif

typedef struct {
	mg128_t *b, *e;
} rs_task_t;

typedef struct {
	int s, n_threads;
	int64_t big; // a bucket bigger than this is sorted with threads too
	rs_task_t *t;
} rs_par_t;

static void rs_sort_128x_par(mg128_t *beg, mg128_t *end, int s, int n_threads);

static void rs_par_worker(void *data, long i, int tid)
{
	rs_par_t *p = (rs_par_t*)data;
	rs_task_t *t = &p->t[i];
	int64_t n = t->e - t->b;
	if (n > p->big) rs_sort_128x_par(t->b, t->e, p->s, p->n_threads);
	else if (n > RS_MIN_SIZE) rs_sort_128x(t->b, t->e, RS_MAX_BITS, p->s);
	else if (n > 1) rs_insertsort_128x(t->b, t->e);
}

static void rs_sort_128x_par(mg128_t *beg, mg128_t *end, int s, int n_threads)
{
	const int n_bits = RS_MAX_BITS, size = 1<<RS_MAX_BITS, m = size - 1;
	mg128_t *i;
	rsbucket_128x_t *k, b[1<<RS_MAX_BITS], *be = b + size;
	rs_par_t p;
	int n_t = 0, j;
	if (end - beg < RS_PAR_MIN || n_threads <= 1) {
		rs_sort_128x(beg, end, n_bits, s);
		return;
	}
	for (;;) { // the levels at which all keys fall in one bucket
		for (k = b; k != be; ++k) k->b = k->e = beg;
		for (i = beg; i != end; ++i) ++b[sort_key_128x(*i)>>s&m].e;
		for (k = b; k != be && k->e - beg != end - beg; ++k) {}
		if (k == be) break;
		if (s == 0) return;
		s = s > n_bits? s - n_bits : 0;
	}
	// the permutation of rs_sort_128x()
	for (k = b + 1; k != be; ++k)
		k->e += (k-1)->e - beg, k->b = (k-1)->e;
	for (k = b; k != be;) {
		if (k->b != k->e) {
			rsbucket_128x_t *l;
			if ((l = b + (sort_key_128x(*k->b)>>s&m)) != k) {
				mg128_t tmp = *k->b, swap;
				do {
					swap = tmp; tmp = *l->b; *l->b++ = swap;
					l = b + (sort_key_128x(tmp)>>s&m);
				} while (l != k);
				*k->b++ = tmp;
			} else ++k->b;
		} else ++k;
	}
	for (b->b = beg, k = b + 1; k != be; ++k) k->b = (k-1)->e;
	if (s == 0) return;
	s = s > n_bits? s - n_bits : 0;
	p.s = s, p.n_threads = n_threads, p.t = (rs_task_t*)malloc(size * sizeof(rs_task_t));
	p.big = (end - beg) / n_threads > RS_PAR_MIN? (end - beg) / n_threads : RS_PAR_MIN;
	for (k = b; k != be; ++k)
		if (k->e - k->b > 1) p.t[n_t].b = k->b, p.t[n_t++].e = k->e;
	for (j = 1; j < n_t; ++j) { // the biggest bucket first
		rs_task_t t = p.t[j];
		int l;
		for (l = j; l > 0 && p.t[l-1].e - p.t[l-1].b < t.e - t.b; --l)
			p.t[l] = p.t[l-1];
		p.t[l] = t;
	}
	kt_for(n_threads < n_t? n_threads : n_t, rs_par_worker, &p, n_t);
	free(p.t);
}

void radix_sort_128x_par(mg128_t *beg, mg128_t *end, int n_threads)
{
	if (end - beg < RS_PAR_MIN || n_threads <= 1) radix_sort_128x(beg, end);
	else rs_sort_128x_par(beg, end, (8 - 1) * RS_MAX_BITS, n_threads);
}

#define sort_key_64h(a) ((uint32_t)((a)>>32))
KRADIX_SORT_INIT(64h, uint64_t, sort_key_64h, 4)

typedef struct {
	uint64_t *b, *e;
} rs_task64_t;

typedef struct {
	int s, n_threads;
	int64_t big;
	rs_task64_t *t;
} rs_par64_t;

static void rs_sort_64h_par(uint64_t *beg, uint64_t *end, int s, int n_threads);

static void rs_par64_worker(void *data, long i, int tid)
{
	rs_par64_t *p = (rs_par64_t*)data;
	rs_task64_t *t = &p->t[i];
	int64_t n = t->e - t->b;
	if (n > p->big) rs_sort_64h_par(t->b, t->e, p->s, p->n_threads);
	else if (n > RS_MIN_SIZE) rs_sort_64h(t->b, t->e, RS_MAX_BITS, p->s);
	else if (n > 1) rs_insertsort_64h(t->b, t->e);
}

static void rs_sort_64h_par(uint64_t *beg, uint64_t *end, int s, int n_threads)
{
	const int n_bits = RS_MAX_BITS, size = 1<<RS_MAX_BITS, m = size - 1;
	uint64_t *i;
	rsbucket_64h_t *k, b[1<<RS_MAX_BITS], *be = b + size;
	rs_par64_t p;
	int n_t = 0, j;
	if (end - beg < RS_PAR_MIN || n_threads <= 1) {
		rs_sort_64h(beg, end, n_bits, s);
		return;
	}
	for (;;) {
		for (k = b; k != be; ++k) k->b = k->e = beg;
		for (i = beg; i != end; ++i) ++b[sort_key_64h(*i)>>s&m].e;
		for (k = b; k != be && k->e - beg != end - beg; ++k) {}
		if (k == be) break;
		if (s == 0) return;
		s = s > n_bits? s - n_bits : 0;
	}
	for (k = b + 1; k != be; ++k)
		k->e += (k-1)->e - beg, k->b = (k-1)->e;
	for (k = b; k != be;) {
		if (k->b != k->e) {
			rsbucket_64h_t *l;
			if ((l = b + (sort_key_64h(*k->b)>>s&m)) != k) {
				uint64_t tmp = *k->b, swap;
				do {
					swap = tmp; tmp = *l->b; *l->b++ = swap;
					l = b + (sort_key_64h(tmp)>>s&m);
				} while (l != k);
				*k->b++ = tmp;
			} else ++k->b;
		} else ++k;
	}
	for (b->b = beg, k = b + 1; k != be; ++k) k->b = (k-1)->e;
	if (s == 0) return;
	s = s > n_bits? s - n_bits : 0;
	p.s = s, p.n_threads = n_threads, p.t = (rs_task64_t*)malloc(size * sizeof(rs_task64_t));
	p.big = (end - beg) / n_threads > RS_PAR_MIN? (end - beg) / n_threads : RS_PAR_MIN;
	for (k = b; k != be; ++k)
		if (k->e - k->b > 1) p.t[n_t].b = k->b, p.t[n_t++].e = k->e;
	for (j = 1; j < n_t; ++j) {
		rs_task64_t t = p.t[j];
		int l;
		for (l = j; l > 0 && p.t[l-1].e - p.t[l-1].b < t.e - t.b; --l)
			p.t[l] = p.t[l-1];
		p.t[l] = t;
	}
	kt_for(n_threads < n_t? n_threads : n_t, rs_par64_worker, &p, n_t);
	free(p.t);
}

void radix_sort_64h_par(uint64_t *beg, uint64_t *end, int n_threads)
{
	if (end - beg < RS_PAR_MIN || n_threads <= 1) radix_sort_64h(beg, end);
	else rs_sort_64h_par(beg, end, (4 - 1) * RS_MAX_BITS, n_threads);
}
