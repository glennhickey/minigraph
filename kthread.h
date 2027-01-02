#ifndef KTHREAD_H
#define KTHREAD_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

void kt_for(int n_threads, void (*func)(void*,long,int), void *data, long n);
void kt_for_pool(int n_threads, void (*func)(void*,long,int), void *data, long n); // kt_for() whose nested kt_for() calls share its threads
void kt_for_pool_lim(int n_threads, void (*func)(void*,long,int), void *data, long n, const int64_t *cost, int64_t max_cost); // limits concurrent outer cost (still admits >=1 item)
int kt_for_in_pool(void); // whether this thread runs an item of kt_for_pool()
int kt_pool_n_idle(void); // the threads of this thread's kt_for_pool() that are waiting for work (a snapshot); 0 outside one
void kt_pause(int *n_calls); // for a thread that waits for another: yields the first 64 times, then sleeps 20us; *n_calls starts at 0

extern __thread volatile int64_t *kt_for_cpu_ns; // debugging; see kthread.c
int64_t kt_thread_cpu_ns(void);
void kt_pipeline(int n_threads, void *(*func)(void*, int, void*), void *shared_data, int n_steps);

#ifdef __cplusplus
}
#endif

#endif
