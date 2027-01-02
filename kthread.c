#define _POSIX_C_SOURCE 200112L // for clock_gettime()
#include <pthread.h>
#include <stdlib.h>
#include <limits.h>
#include <stdint.h>
#include <time.h>
#include <sched.h>
#include "kthread.h"

#if (defined(WIN32) || defined(_WIN32)) && defined(_MSC_VER)
#define __sync_fetch_and_add(ptr, addend)     _InterlockedExchangeAdd((void*)ptr, addend)
#endif

/************
 * kt_for() *
 ************/

/* Debugging: the CPU time of a thread, and of the worker threads of the kt_for() calls a thread makes while
 * kt_for_cpu_ns is set, in nanoseconds (each worker adds its own when it ends) */
__thread volatile int64_t *kt_for_cpu_ns;

int64_t kt_thread_cpu_ns(void)
{
#ifdef CLOCK_THREAD_CPUTIME_ID
	struct timespec ts;
	if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts) == 0)
		return (int64_t)ts.tv_sec * 1000000000LL + ts.tv_nsec;
#endif
	return 0;
}

struct kt_for_t;

typedef struct {
	struct kt_for_t *t;
	long i;
} ktf_worker_t;

typedef struct kt_for_t {
	int n_threads;
	long n;
	ktf_worker_t *w;
	void (*func)(void*,long,int);
	void *data;
	volatile int64_t *cpu_ns; // the caller's kt_for_cpu_ns
} kt_for_t;

static inline long steal_work(kt_for_t *t)
{
	int i, min_i = -1;
	long k, min = LONG_MAX;
	for (i = 0; i < t->n_threads; ++i)
		if (min > t->w[i].i) min = t->w[i].i, min_i = i;
	k = __sync_fetch_and_add(&t->w[min_i].i, t->n_threads);
	return k >= t->n? -1 : k;
}

static void *ktf_worker(void *data)
{
	ktf_worker_t *w = (ktf_worker_t*)data;
	long i;
	for (;;) {
		i = __sync_fetch_and_add(&w->i, w->t->n_threads);
		if (i >= w->t->n) break;
		w->t->func(w->t->data, i, w - w->t->w);
	}
	while ((i = steal_work(w->t)) >= 0)
		w->t->func(w->t->data, i, w - w->t->w);
	if (w->t->cpu_ns) __sync_fetch_and_add(w->t->cpu_ns, kt_thread_cpu_ns());
	pthread_exit(0);
}

/*****************************************************************************
 * kt_for_pool(): kt_for() whose nested kt_for() calls share its threads
 *
 * kt_for_pool(n, f, d, m) runs f(d, i, tid) for i in [0,m) on a pool of n threads, like kt_for(). A kt_for() that
 * f calls, directly or deeper, is then a job of the pool rather than a set of new threads: the caller runs its items
 * as tid 0, and the pool threads that have nothing to do join it, up to its n_threads, with the tids that are free
 * (a tid is never used by two threads at once). A pool thread takes the items of the outer loop one at a time and
 * looks for a job to join between two of them: it joins the deepest job first, then the one that comes from the
 * earliest item of the outer loop, and starts the next item of the outer loop only if no job needs a thread. So
 * the items already running are helped before new ones start, and there are never more than n busy threads. A
 * job's caller that has handed out its last item waits for the threads still in it.
 *****************************************************************************/

typedef struct kt_job_s {
	void (*func)(void*,long,int);
	void *data;
	long n;
	volatile long next;       // the next item to hand out
	int depth;                // 1 for the outer loop
	long prio;                // the item of the outer loop this job comes from
	int n_in;                 // pool threads in the job
	int n_free, *free;        // free tids
	volatile int64_t *cpu_ns; // the caller's kt_for_cpu_ns
	struct kt_job_s *prev, *nxt;
} kt_job_t;

typedef struct kt_pool_s {
	int n_threads, n_idle, stop;
	const int64_t *cost;
	int64_t max_cost, active_cost;
	pthread_mutex_t mtx;
	pthread_cond_t cv_work, cv_done;
	kt_job_t *head;           // the jobs that may have items left
	pthread_t *tid;
} kt_pool_t;

static __thread kt_pool_t *kt_pool_cur; // the pool of this thread, if it is in one
static __thread int kt_pool_depth;      // the depth of the job whose item this thread runs
static __thread long kt_pool_prio;

static kt_job_t *kt_pool_pick(kt_pool_t *p) // with p->mtx held
{
	kt_job_t *j, *best = 0;
	for (j = p->head; j; j = j->nxt) {
		if (j->next >= j->n || j->n_free == 0) continue;
		if (j->depth == 1 && p->cost && p->max_cost > 0 && j->n_in > 0 && p->active_cost + p->cost[j->next] > p->max_cost)
			continue;
		if (best == 0 || j->depth > best->depth || (j->depth == best->depth && j->prio < best->prio))
			best = j;
	}
	return best;
}

static void kt_pool_unlink(kt_pool_t *p, kt_job_t *j) // with p->mtx held
{
	if (j->prev) j->prev->nxt = j->nxt;
	else if (p->head == j) p->head = j->nxt;
	if (j->nxt) j->nxt->prev = j->prev;
	j->prev = j->nxt = 0;
}

static void kt_job_run(kt_job_t *j, int tid, int helper, int one) // run items of j until there are none left to hand out, or one
{
	long i;
	int64_t cpu = j->cpu_ns && helper? kt_thread_cpu_ns() : 0; // the caller's own CPU time is its thread's
	int depth0 = kt_pool_depth;
	long prio0 = kt_pool_prio;
	kt_pool_depth = j->depth;
	while ((i = __sync_fetch_and_add(&j->next, 1)) < j->n) {
		kt_pool_prio = j->depth == 1? i : j->prio;
		j->func(j->data, i, tid);
		if (one) break;
	}
	kt_pool_depth = depth0, kt_pool_prio = prio0;
	if (j->cpu_ns && helper) __sync_fetch_and_add(j->cpu_ns, kt_thread_cpu_ns() - cpu);
}

static void *kt_pool_worker(void *data)
{
	kt_pool_t *p = (kt_pool_t*)data;
	kt_pool_cur = p;
	pthread_mutex_lock(&p->mtx);
	for (;;) {
		kt_job_t *j = kt_pool_pick(p);
		int tid;
		if (j == 0) {
			if (p->stop) break;
			++p->n_idle;
			pthread_cond_wait(&p->cv_work, &p->mtx);
			--p->n_idle;
			continue;
		}
		tid = j->free[--j->n_free];
		++j->n_in;
		if (j->depth == 1) {
			long item = __sync_fetch_and_add(&j->next, 1);
			int64_t c;
			if (item >= j->n) {
				j->free[j->n_free++] = tid;
				if (--j->n_in == 0) pthread_cond_broadcast(&p->cv_done);
				continue;
			}
			c = (p->cost && p->max_cost > 0)? p->cost[item] : 0;
			p->active_cost += c;
			pthread_mutex_unlock(&p->mtx);
			kt_pool_depth = 1;
			kt_pool_prio = item;
			j->func(j->data, item, tid);
			kt_pool_depth = 0;
			kt_pool_prio = 0;
			pthread_mutex_lock(&p->mtx);
			p->active_cost -= c;
			j->free[j->n_free++] = tid;
			if (c > 0 && j->next < j->n && p->n_idle > 0) pthread_cond_broadcast(&p->cv_work);
			if (--j->n_in == 0) pthread_cond_broadcast(&p->cv_done);
		} else {
			pthread_mutex_unlock(&p->mtx);
			kt_job_run(j, tid, 1, 0);
			pthread_mutex_lock(&p->mtx);
			j->free[j->n_free++] = tid;
			if (--j->n_in == 0) pthread_cond_broadcast(&p->cv_done);
		}
	}
	pthread_mutex_unlock(&p->mtx);
	return 0;
}

// a job of p, with up to n_threads threads; the caller is one of them unless it is the outer loop
static void kt_pool_job(kt_pool_t *p, int outer, int n_threads, void (*func)(void*,long,int), void *data, long n)
{
	kt_job_t j;
	int i;
	j.func = func, j.data = data, j.n = n, j.next = 0;
	j.depth = outer? 1 : kt_pool_depth + 1, j.prio = outer? 0 : kt_pool_prio;
	j.n_in = 0, j.cpu_ns = outer? 0 : kt_for_cpu_ns, j.prev = 0;
	j.free = (int*)malloc(n_threads * sizeof(int));
	for (i = n_threads - 1, j.n_free = 0; i >= (outer? 0 : 1); --i) // tid 0 is the caller's, unless it is the outer loop
		j.free[j.n_free++] = i; // the lowest tids are handed out first
	pthread_mutex_lock(&p->mtx);
	j.nxt = p->head;
	if (p->head) p->head->prev = &j;
	p->head = &j;
	if (p->n_idle > 0) pthread_cond_broadcast(&p->cv_work);
	pthread_mutex_unlock(&p->mtx);
	if (!outer) kt_job_run(&j, 0, 0, 0);
	pthread_mutex_lock(&p->mtx);
	while (j.next < j.n || j.n_in > 0) // no pool thread joins once all items are handed out
		pthread_cond_wait(&p->cv_done, &p->mtx);
	kt_pool_unlink(p, &j);
	pthread_mutex_unlock(&p->mtx);
	free(j.free);
}

void kt_for_pool_lim(int n_threads, void (*func)(void*,long,int), void *data, long n, const int64_t *cost, int64_t max_cost)
{
	kt_pool_t p;
	int i;
	if (n_threads <= 1 || kt_pool_cur || n <= 0) {
		kt_for(n_threads, func, data, n);
		return;
	}
	p.n_threads = n_threads, p.n_idle = 0, p.stop = 0, p.head = 0;
	p.cost = cost, p.max_cost = max_cost, p.active_cost = 0;
	pthread_mutex_init(&p.mtx, 0);
	pthread_cond_init(&p.cv_work, 0);
	pthread_cond_init(&p.cv_done, 0);
	p.tid = (pthread_t*)calloc(n_threads, sizeof(pthread_t));
	for (i = 0; i < n_threads; ++i) pthread_create(&p.tid[i], 0, kt_pool_worker, &p);
	kt_pool_job(&p, 1, n_threads, func, data, n);
	pthread_mutex_lock(&p.mtx);
	p.stop = 1;
	pthread_cond_broadcast(&p.cv_work);
	pthread_mutex_unlock(&p.mtx);
	for (i = 0; i < n_threads; ++i) pthread_join(p.tid[i], 0);
	free(p.tid);
	pthread_mutex_destroy(&p.mtx);
	pthread_cond_destroy(&p.cv_work);
	pthread_cond_destroy(&p.cv_done);
}

void kt_for_pool(int n_threads, void (*func)(void*,long,int), void *data, long n)
{
	kt_for_pool_lim(n_threads, func, data, n, 0, 0);
}

int kt_for_in_pool(void)
{
	return kt_pool_cur != 0;
}

int kt_pool_n_idle(void)
{
	return kt_pool_cur? __atomic_load_n(&kt_pool_cur->n_idle, __ATOMIC_RELAXED) : 0;
}

void kt_pause(int *n_calls)
{
	if (++*n_calls <= 64) {
		sched_yield();
	} else {
		struct timespec ts;
		ts.tv_sec = 0, ts.tv_nsec = 20000;
		nanosleep(&ts, 0);
	}
}

void kt_for(int n_threads, void (*func)(void*,long,int), void *data, long n)
{
	if (n_threads > 1 && kt_pool_cur) {
		kt_pool_job(kt_pool_cur, 0, n_threads, func, data, n);
	} else if (n_threads > 1) {
		int i;
		kt_for_t t;
		pthread_t *tid;
		t.func = func, t.data = data, t.n_threads = n_threads, t.n = n, t.cpu_ns = kt_for_cpu_ns;
		t.w = (ktf_worker_t*)calloc(n_threads, sizeof(ktf_worker_t));
		tid = (pthread_t*)calloc(n_threads, sizeof(pthread_t));
		for (i = 0; i < n_threads; ++i)
			t.w[i].t = &t, t.w[i].i = i;
		for (i = 0; i < n_threads; ++i) pthread_create(&tid[i], 0, ktf_worker, &t.w[i]);
		for (i = 0; i < n_threads; ++i) pthread_join(tid[i], 0);
		free(tid); free(t.w);
	} else {
		long j;
		for (j = 0; j < n; ++j) func(data, j, 0);
	}
}

/*****************
 * kt_pipeline() *
 *****************/

struct ktp_t;

typedef struct {
	struct ktp_t *pl;
	int64_t index;
	int step;
	void *data;
} ktp_worker_t;

typedef struct ktp_t {
	void *shared;
	void *(*func)(void*, int, void*);
	int64_t index;
	int n_workers, n_steps;
	ktp_worker_t *workers;
	pthread_mutex_t mutex;
	pthread_cond_t cv;
} ktp_t;

static void *ktp_worker(void *data)
{
	ktp_worker_t *w = (ktp_worker_t*)data;
	ktp_t *p = w->pl;
	while (w->step < p->n_steps) {
		// test whether we can kick off the job with this worker
		pthread_mutex_lock(&p->mutex);
		for (;;) {
			int i;
			// test whether another worker is doing the same step
			for (i = 0; i < p->n_workers; ++i) {
				if (w == &p->workers[i]) continue; // ignore itself
				if (p->workers[i].step <= w->step && p->workers[i].index < w->index)
					break;
			}
			if (i == p->n_workers) break; // no workers with smaller indices are doing w->step or the previous steps
			pthread_cond_wait(&p->cv, &p->mutex);
		}
		pthread_mutex_unlock(&p->mutex);

		// working on w->step
		w->data = p->func(p->shared, w->step, w->step? w->data : 0); // for the first step, input is NULL

		// update step and let other workers know
		pthread_mutex_lock(&p->mutex);
		w->step = w->step == p->n_steps - 1 || w->data? (w->step + 1) % p->n_steps : p->n_steps;
		if (w->step == 0) w->index = p->index++;
		pthread_cond_broadcast(&p->cv);
		pthread_mutex_unlock(&p->mutex);
	}
	pthread_exit(0);
}

void kt_pipeline(int n_threads, void *(*func)(void*, int, void*), void *shared_data, int n_steps)
{
	ktp_t aux;
	pthread_t *tid;
	int i;

	if (n_threads < 1) n_threads = 1;
	aux.n_workers = n_threads;
	aux.n_steps = n_steps;
	aux.func = func;
	aux.shared = shared_data;
	aux.index = 0;
	pthread_mutex_init(&aux.mutex, 0);
	pthread_cond_init(&aux.cv, 0);

	aux.workers = (ktp_worker_t*)calloc(n_threads, sizeof(ktp_worker_t));
	for (i = 0; i < n_threads; ++i) {
		ktp_worker_t *w = &aux.workers[i];
		w->step = 0; w->pl = &aux; w->data = 0;
		w->index = aux.index++;
	}

	tid = (pthread_t*)calloc(n_threads, sizeof(pthread_t));
	for (i = 0; i < n_threads; ++i) pthread_create(&tid[i], 0, ktp_worker, &aux.workers[i]);
	for (i = 0; i < n_threads; ++i) pthread_join(tid[i], 0);
	free(tid); free(aux.workers);

	pthread_mutex_destroy(&aux.mutex);
	pthread_cond_destroy(&aux.cv);
}
