/*
 * ctools_async.h - finish a command's computation while Stata posts results
 *
 * Stata's `ereturn post, esample()` reads every observation, one after the
 * other (about 65 ms at 10M rows). An estimation command that knows its
 * sample before it has finished computing can let Stata post e(sample)
 * meanwhile: the command's first plugin call returns as soon as the data
 * are read and the sample marker written, and a second call collects the
 * results.
 *
 * ctools_async_run() runs a function on a thread of its own. Until that
 * function calls ctools_async_detach() this (Stata's) thread answers the
 * function's calls to Stata, and its reads and writes of the data run as
 * they do from OpenMP workers. After ctools_async_detach() the plugin call
 * returns, and the function must not touch the data: from then on its
 * output, scalars, matrices and macros are kept, and written by
 * ctools_async_finish() on Stata's thread in the order they were made; any
 * other call to Stata waits for ctools_async_finish() (ctools_async_stalls()
 * counts them: a stall forgoes the overlap). The job queues its releases
 * (ctools_release.h) for the plugin call that finishes it.
 *
 * Only one job exists at a time. Between the two plugin calls Stata may run
 * anything but another ctools command: the command's lifecycle cleanup
 * (ctools_runtime.c) calls ctools_async_drop() first, which asks the job to
 * stop (ctools_cancel_request()) and waits for it.
 */
#ifndef CTOOLS_ASYNC_H
#define CTOOLS_ASYNC_H

#include <stddef.h>
#include "stplugin.h"

typedef ST_retcode (*ctools_async_fn)(void *arg);

/* On Stata's thread, inside a plugin call. *started: 1 when fn detached and
 * is still running (end it with ctools_async_finish or ctools_async_drop);
 * 0 when fn returned, its result returned here. A Break pending when fn
 * detaches drops it and returns 1 with *started 0. With no thread to be had,
 * fn runs here, as a plain call. */
ST_retcode ctools_async_run(ctools_async_fn fn, void *arg, int *started);

/* On the job's thread: the job's reads and writes of the data are done. A
 * no-op where the job runs on Stata's thread. */
void ctools_async_detach(void);

/* 1 while a job runs or waits to be finished */
int ctools_async_active(void);

/* On Stata's thread: wait for the job, write what it kept, and return its
 * result (or the first error of those writes). 198 without a job. */
ST_retcode ctools_async_finish(void);

/* On Stata's thread: ask the job to stop, wait for it and discard what it
 * kept. No-op without a job. */
void ctools_async_drop(void);

/* Calls of the last job that waited for ctools_async_finish() */
size_t ctools_async_stalls(void);

/* For stata_call(): put the job's call table back where Stata reset the
 * plugin's (pginit) */
void ctools_async_reinstall(void);

#endif /* CTOOLS_ASYNC_H */
