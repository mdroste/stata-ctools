/* ctools_async: a job's calls to Stata before and after its detach. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include <assert.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdio.h>
#include <string.h>
#include <time.h>
#include "stplugin.h"
#include "ctools_async.h"
#include "ctools_cancel.h"
#include "ctools_release.h"

static ST_plugin host;
ST_plugin *_stata_ = &host;
static pthread_t stata;
static atomic_int off_thread;  /* a call reached Stata off its thread */
static atomic_int data_reads;  /* data calls, allowed on any thread before the detach */
static char log_[64][32];
static int nlog;

static void on_stata(void)
{
    if (!pthread_equal(pthread_self(), stata)) atomic_fetch_add(&off_thread, 1);
}
static ST_retcode scal_save(char *name, double value)
{
    on_stata();
    snprintf(log_[nlog++], sizeof(log_[0]), "s:%s=%g", name, value);
    return 0;
}
static ST_retcode scal_use(char *name, double *value)
{
    on_stata();
    *value = !strcmp(name, "a") ? 3 : !strcmp(name, "b") ? 5 : 0;
    return 0;
}
static ST_retcode out(char *text)
{
    on_stata();
    snprintf(log_[nlog++], sizeof(log_[0]), "o:%s", text);
    return 0;
}
static ST_retcode mat_store(char *name, ST_int i, ST_int j, double value)
{
    on_stata();
    snprintf(log_[nlog++], sizeof(log_[0]), "m:%s[%d,%d]=%g", name, i, j, value);
    return 0;
}
static ST_retcode vdata(ST_int i, ST_int j, double *value)
{
    (void)i;
    atomic_fetch_add(&data_reads, 1);
    *value = j;
    return 0;
}
static atomic_int break_pressed;
static int poll_host(void) { return atomic_load(&break_pressed); }
static void nap(void)
{
    struct timespec t = {0, 20000000L};
    nanosleep(&t, NULL);
}
static int logged(const char *entry)
{
    for (int k = 0; k < nlog; k++)
        if (!strcmp(log_[k], entry)) return k;
    return -1;
}

/* the usual job: calls before the detach answered at once; after it,
 * writes kept in order and a read that waits for the finish */
static atomic_int after_detach;
static ST_retcode job_usual(void *arg)
{
    (void)arg;
    double a = 0, x = 0;
    assert(SF_scal_use("a", &a) == 0 && a == 3);
    assert(SF_scal_save("pre", a) == 0);
    assert(SF_display("before") == 0);
    assert(SF_vdata(1, 7, &x) == 0 && x == 7);
    ctools_async_detach();
    assert(SF_scal_save("post1", 1) == 0);
    assert(SF_display("after") == 0);
    assert(SF_mat_store("M", 1, 2, 4.5) == 0);
    atomic_store(&after_detach, 1);
    double b = 0;
    assert(SF_scal_use("b", &b) == 0 && b == 5); /* waits for the finish */
    assert(SF_scal_save("post2", b) == 0);
    /* its releases go to the finishing call's session */
    void *block = malloc(64);
    assert(ctools_release_active());
    ctools_release_later(block);
    return 0;
}

static ST_retcode job_drop(void *arg)
{
    (void)arg;
    ctools_async_detach();
    assert(SF_scal_save("dropped", 1) == 0);
    assert(SF_display("dropped") == 0);
    while (!ctools_cancel_requested()) nap();
    return 1;
}

/* Break pressed while the job runs, before its detach */
static ST_retcode job_break(void *arg)
{
    (void)arg;
    atomic_store(&break_pressed, 1);
    ctools_async_detach();
    assert(SF_scal_save("broken", 1) == 0);
    while (!ctools_cancel_requested()) nap();
    return 1;
}

static ST_retcode job_early(void *arg)
{
    (void)arg;
    assert(SF_scal_save("early", 1) == 0);
    return 7;
}

int main(void)
{
    stata = pthread_self();
    host.scalsave = scal_save;
    host.scalaruse = scal_use;
    host.spoutsml = out;
    host.spouterr = out;
    host.safematstore = mat_store;
    host.matstore = mat_store;
    host.vdata = vdata;
    host.safevdata = vdata;
    ctools_cancel_begin(poll_host);

    /* a job that returns before it detaches: a plain call */
    int started = 1;
    assert(ctools_async_run(job_early, NULL, &started) == 7 && !started);
    assert(logged("s:early=1") == 0 && !ctools_async_active() && _stata_ == &host);

    /* the usual job */
    nlog = 0;
    assert(ctools_async_run(job_usual, NULL, &started) == 0 && started);
    assert(ctools_async_active() && _stata_ != &host);
    assert(logged("s:pre=3") == 0 && logged("o:before") == 1 && nlog == 2);
    assert(atomic_load(&data_reads) == 1);
    /* the read after the detach waits for the finish, and nothing of the
     * job reached Stata after its detach */
    while (!atomic_load(&after_detach) || ctools_async_stalls() == 0) nap();
    nap();
    assert(nlog == 2);
    ctools_release_open();
    assert(ctools_async_finish() == 0);
    ctools_release_end();
    ctools_release_close(NULL);
    ctools_release_wait();
    assert(logged("s:post1=1") == 2 && logged("o:after") == 3 && logged("m:M[1,2]=4.5") == 4 &&
           logged("s:post2=5") == 5 && nlog == 6);
    assert(ctools_async_stalls() == 1);
    assert(!ctools_async_active() && _stata_ == &host);
    assert(ctools_async_finish() == 198);

    /* a dropped job: asked to stop, its writes discarded */
    nlog = 0;
    assert(ctools_async_run(job_drop, NULL, &started) == 0 && started);
    ctools_async_drop();
    assert(nlog == 0 && !ctools_async_active() && _stata_ == &host);
    ctools_async_drop(); /* no job: nothing */

    /* a Break latched before the detach: the job is dropped and the call
     * reports r(1) instead of leaving the job running */
    ctools_cancel_begin(poll_host);
    nlog = 0;
    started = 1;
    assert(ctools_async_run(job_break, NULL, &started) == 1 && !started);
    assert(nlog == 0 && !ctools_async_active() && _stata_ == &host);

    assert(atomic_load(&off_thread) == 0);
    ctools_cancel_end();
    puts("async_job: passed");
    return 0;
}
