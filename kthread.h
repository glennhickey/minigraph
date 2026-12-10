#ifndef KTHREAD_H
#define KTHREAD_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

void kt_for(int n_threads, void (*func)(void*,long,int), void *data, long n);

extern __thread volatile int64_t *kt_for_cpu_ns; // debugging; see kthread.c
int64_t kt_thread_cpu_ns(void);
void kt_pipeline(int n_threads, void *(*func)(void*, int, void*), void *shared_data, int n_steps);

#ifdef __cplusplus
}
#endif

#endif
