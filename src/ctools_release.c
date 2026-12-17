/*
 * ctools_release.c - return a finished command's memory on a helper thread
 * (see ctools_release.h)
 *
 * Only the thread that runs stata_call() opens a session, queues, starts and
 * joins the helper; a worker thread that reaches a release call frees at
 * once. The image is pinned (ctools_plugin.c), so the helper's code stays
 * mapped even if Stata unloads the plugin while it runs.
 */

#include "ctools_release.h"

#include <pthread.h>
#include <string.h>

typedef struct {
    void *p;
    ctools_release_fn fn;
    int kind;
} release_entry;

typedef struct {
    release_entry *items;
    size_t n, cap;
} release_queue;

static _Thread_local int session_open;
static release_queue pending;   /* filled during a session */
static release_queue handed;    /* owned by the helper while it runs */
static pthread_t helper;
static int helper_running;

/* a job's own queue on its thread (ctools_release_job_begin) */
static _Thread_local release_queue *job_queue;

int ctools_release_active(void)
{
    return session_open || job_queue != NULL;
}

static int queue_add(release_queue *q, void *p, int kind, ctools_release_fn fn)
{
    if (q->n == q->cap) {
        size_t cap = q->cap ? 2 * q->cap : 64;
        release_entry *grown = (release_entry *)realloc(q->items, cap * sizeof(*grown));
        if (!grown) return 0;
        q->items = grown;
        q->cap = cap;
    }
    q->items[q->n].p = p;
    q->items[q->n].fn = fn;
    q->items[q->n].kind = kind;
    q->n++;
    return 1;
}

int ctools_release_queue(void *p, int kind, ctools_release_fn fn)
{
    if (job_queue) return queue_add(job_queue, p, kind, fn);
    if (!session_open) return 0;
    return queue_add(&pending, p, kind, fn);
}

static void release_run(release_queue *q)
{
    for (size_t i = 0; i < q->n; i++) {
        release_entry *e = &q->items[i];
        if (e->kind == CTOOLS_RELEASE_CALL) e->fn(e->p);
        else if (e->kind == CTOOLS_RELEASE_ALIGNED) ctools_aligned_free(e->p);
        else free(e->p);
    }
    free(q->items);
    memset(q, 0, sizeof(*q));
}

static void (*helper_then)(void);  /* set before the helper starts */

static void *release_main(void *arg)
{
    release_run((release_queue *)arg);
    if (helper_then) helper_then();
    return NULL;
}

void ctools_release_wait(void)
{
    if (helper_running) {
        pthread_join(helper, NULL);
        helper_running = 0;
    }
}

void ctools_release_open(void)
{
    session_open = 1;
}

void ctools_release_end(void)
{
    session_open = 0;
}

void ctools_release_close(void (*then)(void))
{
    session_open = 0;
    if (pending.n == 0) {
        if (then) then();
        return;
    }
    ctools_release_wait();
    handed = pending;
    memset(&pending, 0, sizeof(pending));
    helper_then = then;
    if (pthread_create(&helper, NULL, release_main, &handed) == 0) {
        helper_running = 1;
        return;
    }
    release_run(&handed);
    if (then) then();
}

void *ctools_release_job_begin(void)
{
    job_queue = (release_queue *)calloc(1, sizeof(release_queue));
    return job_queue;
}

void ctools_release_job_end(void)
{
    job_queue = NULL;
}

void ctools_release_job_adopt(void *job)
{
    release_queue *q = (release_queue *)job;
    if (!q) return;
    size_t i = 0;
    for (; session_open && i < q->n; i++)
        if (!queue_add(&pending, q->items[i].p, q->items[i].kind, q->items[i].fn)) break;
    /* what the session could not take goes now */
    release_queue rest = {q->items + i, q->n - i, 0};
    for (size_t k = 0; k < rest.n; k++) {
        release_entry *e = &rest.items[k];
        if (e->kind == CTOOLS_RELEASE_CALL) e->fn(e->p);
        else if (e->kind == CTOOLS_RELEASE_ALIGNED) ctools_aligned_free(e->p);
        else free(e->p);
    }
    free(q->items);
    free(q);
}
