/*
 * ctools_async.c - finish a command's computation while Stata posts results
 * (see ctools_async.h)
 *
 * While a job exists the plugin's call table (_stata_) is a copy of Stata's
 * in which the calls to Stata that are not reads or writes of the data go
 * through here. Who may call what:
 *
 * - Stata's thread (the one in the plugin call) calls Stata directly.
 * - Before ctools_async_detach(), the job's own thread hands its calls to
 *   Stata's thread, which answers them while it waits in ctools_async_run();
 *   every other thread (the job's OpenMP and pool workers) calls Stata
 *   directly, as such workers do in any command. Reads and writes of the
 *   data call Stata directly from every thread: their table entries are
 *   Stata's own functions, so the data move at full speed.
 * - After it, Stata's thread may be posting e(sample). Output, scalars,
 *   matrices and macros are kept and written by ctools_async_finish() in the
 *   order they were made; every other call, the data's included (their
 *   entries are replaced at the detach), waits until ctools_async_finish()
 *   answers it. ctools_async_drop() answers reads and discards writes.
 *
 * One call to Stata's thread is in flight at a time. Both sides spin briefly
 * before they sleep: the job's first calls (its settings) come in a burst.
 */

#include "ctools_async.h"

#include <pthread.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "ctools_cancel.h"
#include "ctools_config.h"
#include "ctools_release.h"
#include "ctools_threads.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86)
#include <emmintrin.h>
#define async_pause() _mm_pause()
#elif defined(__aarch64__) || defined(_M_ARM64)
#define async_pause() __asm__ __volatile__("yield")
#else
#define async_pause() ((void)0)
#endif

/* About 10-20 microseconds of spinning before a side sleeps */
#define ASYNC_SPINS 4096
/* The job waits this long (ms) for an answer before it sleeps: Stata's
 * thread, asleep between calls, answers within that, and then spins for the
 * burst's next call (a job's settings, the load's questions about the
 * variables). Sleeping at once cost about 5 microseconds a call; Stata's
 * thread spinning longer slowed the job's OpenMP regions. */
#define ASYNC_BURST_MS 0.25
/* Stata's thread looks for Break this often while it waits (ms) */
#define ASYNC_POLL_MS 5

enum { ASYNC_IDLE, ASYNC_START, ASYNC_DETACHED, ASYNC_FINISH, ASYNC_DROP };

static atomic_int phase = ASYNC_IDLE;
static ST_plugin *real;            /* Stata's table */
static ST_plugin proxy;            /* the job's */
static _Thread_local int on_job;   /* the job's own thread */
static _Thread_local int on_stata; /* the thread that runs the plugin calls */

static pthread_t job;
static int job_is_thread;
static ctools_async_fn job_fn;
static void *job_arg;
static int job_threads;
static void *job_releases;         /* the job's queued releases (ctools_release.h) */

static pthread_mutex_t mx = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t cv = PTHREAD_COND_INITIALIZER;
static int job_done;               /* under mx */
static ST_retcode job_rc;
static atomic_size_t stalls;

/* the call in flight: 0 none, 1 posted, 2 answered */
static pthread_mutex_t req_lock = PTHREAD_MUTEX_INITIALIZER;
static atomic_int req;
static void (*req_thunk)(void *);
static void *req_ctx;

/* ------------------------------------------------------------------------
 * Kept writes
 * ------------------------------------------------------------------------ */
typedef enum
{
    K_OUT,
    K_OUTNOSML,
    K_ERR,
    K_FLUSH,
    K_LEVEL,
    K_MACRO,
    K_SCALAR_P,
    K_SCALAR,
    K_SAFEMAT,
    K_MAT
} kept_kind;

typedef struct
{
    kept_kind kind;
    char *name, *text;
    double value;
    ST_int i, j;
    ST_ubyte level;
} kept_call;

static kept_call *kept;
static size_t nkept, capkept;
static int kept_failed;            /* a kept call could not be stored */

static void kept_free(void)
{
    for (size_t k = 0; k < nkept; k++)
    {
        free(kept[k].name);
        free(kept[k].text);
    }
    free(kept);
    kept = NULL;
    nkept = capkept = 0;
    kept_failed = 0;
}

/* Keeps the write. 0: kept (or out of memory, reported by finish); -1: the
 * job is finishing now, call through Stata's thread instead. */
static int keep(kept_kind kind, const char *name, const char *text, double value, ST_int i,
                ST_int j, ST_ubyte level)
{
    pthread_mutex_lock(&mx);
    if (atomic_load(&phase) != ASYNC_DETACHED)
    {
        pthread_mutex_unlock(&mx);
        return -1;
    }
    if (nkept == capkept)
    {
        size_t cap = capkept ? 2 * capkept : 256;
        kept_call *grown = (kept_call *)realloc(kept, cap * sizeof(*grown));
        if (!grown)
        {
            kept_failed = 1;
            pthread_mutex_unlock(&mx);
            return 0;
        }
        kept = grown;
        capkept = cap;
    }
    kept_call *k = &kept[nkept];
    memset(k, 0, sizeof(*k));
    k->kind = kind;
    k->value = value;
    k->i = i;
    k->j = j;
    k->level = level;
    if ((name && !(k->name = strdup(name))) || (text && !(k->text = strdup(text))))
    {
        free(k->name);
        kept_failed = 1;
    }
    else
        nkept++;
    pthread_mutex_unlock(&mx);
    return 0;
}

/* The kept writes, in order, on Stata's thread: the first error */
static ST_retcode replay(kept_call *list, size_t n)
{
    ST_retcode first = 0;
    for (size_t k = 0; k < n; k++)
    {
        const kept_call *c = &list[k];
        ST_retcode rc = 0;
        switch (c->kind)
        {
        case K_OUT: rc = real->spoutsml(c->text); break;
        case K_OUTNOSML: rc = real->spoutnosml(c->text); break;
        case K_ERR: rc = real->spouterr(c->text); break;
        case K_FLUSH: real->spoutflush(); break;
        case K_LEVEL: real->set_outputlevel(c->level); break;
        case K_MACRO: rc = real->macresave(c->name, c->text); break;
        case K_SCALAR_P:
        {
            ST_double v = c->value;
            rc = real->scalarsave(c->name, &v);
            break;
        }
        case K_SCALAR: rc = real->scalsave(c->name, c->value); break;
        case K_SAFEMAT: rc = real->safematstore(c->name, c->i, c->j, c->value); break;
        case K_MAT: rc = real->matstore(c->name, c->i, c->j, c->value); break;
        }
        if (rc && !first)
            first = rc;
    }
    return first;
}

/* ------------------------------------------------------------------------
 * Calls through Stata's thread
 * ------------------------------------------------------------------------ */
static double now_ms(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec * 1e3 + t.tv_nsec * 1e-6;
}

static void wake(void)
{
    pthread_mutex_lock(&mx);
    pthread_cond_broadcast(&cv);
    pthread_mutex_unlock(&mx);
}

static void route(void (*thunk)(void *), void *ctx)
{
    pthread_mutex_lock(&req_lock);
    if (atomic_load(&phase) == ASYNC_DETACHED)
        atomic_fetch_add(&stalls, 1);
    req_thunk = thunk;
    req_ctx = ctx;
    atomic_store_explicit(&req, 1, memory_order_release);
    wake();
    const double until = now_ms() + ASYNC_BURST_MS;
    for (int s = 0; atomic_load_explicit(&req, memory_order_acquire) != 2; s++)
    {
        async_pause();
        if ((s & 255) == 255 && now_ms() > until)
            break;
    }
    if (atomic_load_explicit(&req, memory_order_acquire) != 2)
    {
        pthread_mutex_lock(&mx);
        while (atomic_load_explicit(&req, memory_order_acquire) != 2)
            pthread_cond_wait(&cv, &mx);
        pthread_mutex_unlock(&mx);
    }
    atomic_store_explicit(&req, 0, memory_order_relaxed);
    pthread_mutex_unlock(&req_lock);
}

/* 1: the calling thread must not call Stata itself */
static int must_route(void)
{
    if (on_stata)
        return 0;
    const int ph = atomic_load(&phase);
    if (ph == ASYNC_START)
        return on_job;
    return ph != ASYNC_IDLE;
}

typedef enum { W_DIRECT, W_ROUTE, W_KEEP, W_DROP } write_mode;
static write_mode writing(void)
{
    if (on_stata)
        return W_DIRECT;
    switch (atomic_load(&phase))
    {
    case ASYNC_START: return on_job ? W_ROUTE : W_DIRECT;
    case ASYNC_DETACHED: return W_KEEP;
    case ASYNC_FINISH: return W_ROUTE;
    case ASYNC_DROP: return W_DROP;
    default: return W_DIRECT;
    }
}

static int stop_started(void) { return job_done || atomic_load(&phase) != ASYNC_START; }
static int stop_done(void) { return job_done; }


/* Stata's thread: answer calls until stop() (read under mx) holds and no
 * call is pending, looking for Break every ASYNC_POLL_MS */
static void serve(int (*stop)(void))
{
    double polled = now_ms();
    for (;;)
    {
        int s = 0;
        while (s < ASYNC_SPINS && atomic_load_explicit(&req, memory_order_acquire) != 1)
        {
            async_pause();
            s++;
        }
        if (atomic_load_explicit(&req, memory_order_acquire) == 1)
        {
            req_thunk(req_ctx);
            atomic_store_explicit(&req, 2, memory_order_release);
            wake();
            continue;
        }
        pthread_mutex_lock(&mx);
        if (atomic_load(&req) != 1 && !stop())
        {
            struct timespec until;
            clock_gettime(CLOCK_REALTIME, &until);
            until.tv_nsec += 2000000L;
            if (until.tv_nsec >= 1000000000L)
            {
                until.tv_sec += 1;
                until.tv_nsec -= 1000000000L;
            }
            pthread_cond_timedwait(&cv, &mx, &until);
        }
        const int finished = stop() && atomic_load(&req) != 1;
        pthread_mutex_unlock(&mx);
        if (finished)
            return;
        if (now_ms() - polled >= ASYNC_POLL_MS)
        {
            /* on the calling thread this asks Stata, and latches a Break
             * for the job, which only reads the latch */
            (void)ctools_cancel_requested();
            polled = now_ms();
        }
    }
}

/* ------------------------------------------------------------------------
 * The job's table: reads
 * ------------------------------------------------------------------------ */
/* the call of thunk(&c) on Stata's thread, or here when this thread may */
#define ROUTE_OR(c, thunk)                                                                         \
    do                                                                                             \
    {                                                                                              \
        if (must_route())                                                                          \
            route(thunk, &(c));                                                                    \
        else                                                                                       \
            thunk(&(c));                                                                           \
    } while (0)

typedef struct { char *s; ST_int n; ST_int r; } c_si;
static void t_get_input(void *p) { c_si *c = p; c->r = real->get_input(c->s, c->n); }
static ST_int p_get_input(char *s, ST_int n) { c_si c = {s, n, 0}; ROUTE_OR(c, t_get_input); return c.r; }

typedef struct { ST_int r; } c_v;
static void t_poll(void *p) { c_v *c = p; c->r = real->pollstd(); }
static void t_pollnow(void *p) { c_v *c = p; c->r = real->pollnow(); }
/* a detached job does not wait for Stata to look for Break: the latch is
 * its answer */
static ST_int p_pollstd(void)
{
    c_v c = {0};
    if (!on_stata && atomic_load(&phase) == ASYNC_DETACHED)
        return 0;
    ROUTE_OR(c, t_poll);
    return c.r;
}
static ST_int p_pollnow(void)
{
    c_v c = {0};
    if (!on_stata && atomic_load(&phase) == ASYNC_DETACHED)
        return 0;
    ROUTE_OR(c, t_pollnow);
    return c.r;
}

typedef struct { char *a, *b; ST_double d; ST_dmkey key; char *r; } c_ssd;
static void t_reforms(void *p) { c_ssd *c = p; c->r = real->safereforms(c->a, c->b, c->d); }
static void t_reforml(void *p) { c_ssd *c = p; c->r = real->safereforml(c->a, c->b, c->d, c->key); }
static char *p_safereforms(char *a, char *b, ST_double d)
{
    c_ssd c = {a, b, d, NULL, NULL};
    ROUTE_OR(c, t_reforms);
    return c.r;
}
static char *p_safereforml(char *a, char *b, ST_double d, ST_dmkey key)
{
    c_ssd c = {a, b, d, key, NULL};
    ROUTE_OR(c, t_reforml);
    return c.r;
}

typedef struct { char *s; ST_int n; char *r; } c_ssi;
static void t_gettok(void *p) { c_ssi *c = p; c->r = real->gettok(c->s, c->n); }
static char *p_gettok(char *s, ST_int n) { c_ssi c = {s, n, NULL}; ROUTE_OR(c, t_gettok); return c.r; }

typedef struct { char *a, *b; ST_int n; ST_int r; } c_ssi2;
static void t_macuse(void *p) { c_ssi2 *c = p; c->r = real->macuse(c->a, c->b, c->n); }
static ST_int p_macuse(char *a, char *b, ST_int n) { c_ssi2 c = {a, b, n, 0}; ROUTE_OR(c, t_macuse); return c.r; }

typedef struct { char *s; ST_double *d; ST_int r; } c_sdp;
static void t_scalaruse(void *p) { c_sdp *c = p; c->r = real->scalaruse(c->s, c->d); }
static ST_int p_scalaruse(char *s, ST_double *d) { c_sdp c = {s, d, 0}; ROUTE_OR(c, t_scalaruse); return c.r; }

typedef struct { char *s; ST_int a; ST_double *d; ST_int b, c2, d2, e, f; ST_int r; } c_mstore;
static void t_matrixstore(void *p)
{
    c_mstore *c = p;
    c->r = real->matrixstore(c->s, c->a, c->d, c->b, c->c2, c->d2, c->e, c->f);
}
/* not kept: rare, and its array is the caller's */
static ST_int p_matrixstore(char *s, ST_int a, ST_double *d, ST_int b, ST_int c2, ST_int d2, ST_int e,
                            ST_int f)
{
    c_mstore c = {s, a, d, b, c2, d2, e, f, 0};
    if (writing() == W_DROP)
        return 0;
    ROUTE_OR(c, t_matrixstore);
    return c.r;
}

typedef struct { char *s; ST_double *d; ST_int n; ST_int r; } c_sdi;
static void t_matrixload(void *p) { c_sdi *c = p; c->r = real->matrixload(c->s, c->d, c->n); }
static ST_int p_matrixload(char *s, ST_double *d, ST_int n) { c_sdi c = {s, d, n, 0}; ROUTE_OR(c, t_matrixload); return c.r; }

typedef struct { char *s; ST_matinfo *m; } c_sm;
static void t_matrixinfo(void *p) { c_sm *c = p; real->matrixinfo(c->s, c->m); }
static void p_matrixinfo(char *s, ST_matinfo *m) { c_sm c = {s, m}; ROUTE_OR(c, t_matrixinfo); }

typedef struct { char *s; ST_int i, j; ST_double *d; ST_int r; } c_siid;
static void t_matrixel(void *p) { c_siid *c = p; c->r = real->matrixel(c->s, c->i, c->j, c->d); }
static void t_safematel(void *p) { c_siid *c = p; c->r = real->safematel(c->s, c->i, c->j, c->d); }
static void t_matel(void *p) { c_siid *c = p; c->r = real->matel(c->s, c->i, c->j, c->d); }
static ST_int p_matrixel(char *s, ST_int i, ST_int j, ST_double *d) { c_siid c = {s, i, j, d, 0}; ROUTE_OR(c, t_matrixel); return c.r; }
static ST_int p_safematel(char *s, ST_int i, ST_int j, ST_double *d) { c_siid c = {s, i, j, d, 0}; ROUTE_OR(c, t_safematel); return c.r; }
static ST_int p_matel(char *s, ST_int i, ST_int j, ST_double *d) { c_siid c = {s, i, j, d, 0}; ROUTE_OR(c, t_matel); return c.r; }

static void t_nobs(void *p) { c_v *c = p; c->r = real->nobs(); }
static void t_nvar(void *p) { c_v *c = p; c->r = real->nvar(); }
static void t_nobs1(void *p) { c_v *c = p; c->r = real->nobs1(); }
static void t_nobs2(void *p) { c_v *c = p; c->r = real->nobs2(); }
static void t_nvars(void *p) { c_v *c = p; c->r = real->nvars(); }
static ST_int p_nobs(void) { c_v c = {0}; ROUTE_OR(c, t_nobs); return c.r; }
static ST_int p_nvar(void) { c_v c = {0}; ROUTE_OR(c, t_nvar); return c.r; }
static ST_int p_nobs1(void) { c_v c = {0}; ROUTE_OR(c, t_nobs1); return c.r; }
static ST_int p_nobs2(void) { c_v c = {0}; ROUTE_OR(c, t_nobs2); return c.r; }
static ST_int p_nvars(void) { c_v c = {0}; ROUTE_OR(c, t_nvars); return c.r; }

static void t_stfindvar(void *p) { c_si *c = p; c->r = real->stfindvar(c->s, c->n); }
static ST_int p_stfindvar(char *s, ST_int n) { c_si c = {s, n, 0}; ROUTE_OR(c, t_stfindvar); return c.r; }

typedef struct { ST_int a, b; ST_boolean r; } c_bii;
static void t_isstr(void *p) { c_bii *c = p; c->r = real->isstr(c->a); }
static void t_isstrl(void *p) { c_bii *c = p; c->r = real->isstrl(c->a); }
static void t_selobs(void *p) { c_bii *c = p; c->r = real->selobs(c->a); }
static void t_isbinary(void *p) { c_bii *c = p; c->r = real->isbinary(c->a, c->b); }
static ST_boolean p_isstr(ST_int a) { c_bii c = {a, 0, 0}; ROUTE_OR(c, t_isstr); return c.r; }
static ST_boolean p_isstrl(ST_int a) { c_bii c = {a, 0, 0}; ROUTE_OR(c, t_isstrl); return c.r; }
static ST_boolean p_selobs(ST_int a) { c_bii c = {a, 0, 0}; ROUTE_OR(c, t_selobs); return c.r; }
static ST_boolean p_isbinary(ST_int a, ST_int b) { c_bii c = {a, b, 0}; ROUTE_OR(c, t_isbinary); return c.r; }

typedef struct { char *s; ST_double d; } c_sd;
static void t_abvarfcn(void *p) { c_sd *c = p; real->abvarfcn(c->s, c->d); }
static void p_abvarfcn(char *s, ST_double d) { c_sd c = {s, d}; ROUTE_OR(c, t_abvarfcn); }

typedef struct { ST_double r; } c_dv;
static void t_strandom(void *p) { c_dv *c = p; c->r = real->strandom(); }
static ST_double p_strandom(void) { c_dv c = {0}; ROUTE_OR(c, t_strandom); return c.r; }

typedef struct { char *s; ST_int r; } c_s;
static void t_colsof(void *p) { c_s *c = p; c->r = real->colsof(c->s); }
static void t_rowsof(void *p) { c_s *c = p; c->r = real->rowsof(c->s); }
static ST_int p_colsof(char *s) { c_s c = {s, 0}; ROUTE_OR(c, t_colsof); return c.r; }
static ST_int p_rowsof(char *s) { c_s c = {s, 0}; ROUTE_OR(c, t_rowsof); return c.r; }

typedef struct { ST_int a, b; ST_int r; } c_iii;
static void t_sdatalen(void *p) { c_iii *c = p; c->r = real->sdatalen(c->a, c->b); }
static ST_int p_sdatalen(ST_int a, ST_int b) { c_iii c = {a, b, 0}; ROUTE_OR(c, t_sdatalen); return c.r; }

typedef struct { ST_int a, b; char *s; ST_int n; ST_int r; } c_iisi;
static void t_strldata(void *p) { c_iisi *c = p; c->r = real->strldata(c->a, c->b, c->s, c->n); }
static ST_int p_strldata(ST_int a, ST_int b, char *s, ST_int n) { c_iisi c = {a, b, s, n, 0}; ROUTE_OR(c, t_strldata); return c.r; }

/* ------------------------------------------------------------------------
 * The job's table: writes (kept after the detach)
 * ------------------------------------------------------------------------ */
typedef struct { kept_kind kind; char *name, *text; ST_double value; ST_int i, j; ST_ubyte level; ST_int r; } c_w;

static void t_write(void *p)
{
    c_w *c = p;
    switch (c->kind)
    {
    case K_OUT: c->r = real->spoutsml(c->text); break;
    case K_OUTNOSML: c->r = real->spoutnosml(c->text); break;
    case K_ERR: c->r = real->spouterr(c->text); break;
    case K_FLUSH: real->spoutflush(); break;
    case K_LEVEL: real->set_outputlevel(c->level); break;
    case K_MACRO: c->r = real->macresave(c->name, c->text); break;
    case K_SCALAR_P: c->r = real->scalarsave(c->name, &c->value); break;
    case K_SCALAR: c->r = real->scalsave(c->name, c->value); break;
    case K_SAFEMAT: c->r = real->safematstore(c->name, c->i, c->j, c->value); break;
    case K_MAT: c->r = real->matstore(c->name, c->i, c->j, c->value); break;
    }
}

static ST_int write_call(c_w *c)
{
    for (;;)
    {
        switch (writing())
        {
        case W_DIRECT: t_write(c); return c->r;
        case W_ROUTE: route(t_write, c); return c->r;
        case W_DROP: return 0;
        case W_KEEP:
            if (keep(c->kind, c->name, c->text, c->value, c->i, c->j, c->level) == 0) return 0;
            continue; /* finishing now: through Stata's thread */
        }
    }
}

static ST_int p_spoutsml(char *s) { c_w c = {K_OUT, NULL, s, 0, 0, 0, 0, 0}; return write_call(&c); }
static ST_int p_spoutnosml(char *s) { c_w c = {K_OUTNOSML, NULL, s, 0, 0, 0, 0, 0}; return write_call(&c); }
static ST_int p_spouterr(char *s) { c_w c = {K_ERR, NULL, s, 0, 0, 0, 0, 0}; return write_call(&c); }
static void p_spoutflush(void) { c_w c = {K_FLUSH, NULL, NULL, 0, 0, 0, 0, 0}; (void)write_call(&c); }
static void p_set_outputlevel(ST_ubyte l) { c_w c = {K_LEVEL, NULL, NULL, 0, 0, 0, l, 0}; (void)write_call(&c); }
static ST_int p_macresave(char *n, char *t) { c_w c = {K_MACRO, n, t, 0, 0, 0, 0, 0}; return write_call(&c); }
static ST_int p_scalarsave(char *n, ST_double *d) { c_w c = {K_SCALAR_P, n, NULL, d ? *d : 0, 0, 0, 0, 0}; return write_call(&c); }
static ST_int p_scalsave(char *n, ST_double d) { c_w c = {K_SCALAR, n, NULL, d, 0, 0, 0, 0}; return write_call(&c); }
static ST_int p_safematstore(char *n, ST_int i, ST_int j, ST_double d) { c_w c = {K_SAFEMAT, n, NULL, d, i, j, 0, 0}; return write_call(&c); }
static ST_int p_matstore(char *n, ST_int i, ST_int j, ST_double d) { c_w c = {K_MAT, n, NULL, d, i, j, 0, 0}; return write_call(&c); }

/* ------------------------------------------------------------------------
 * The data, once the job has detached: through Stata's thread
 * ------------------------------------------------------------------------ */
typedef struct { ST_int i, j; ST_double d; ST_double *dp; char *s; ST_int r; ST_double v; } c_data;
static void t_data(void *p) { c_data *c = p; c->v = real->data(c->i, c->j); }
static void t_safedata(void *p) { c_data *c = p; c->v = real->safedata(c->i, c->j); }
static void t_store(void *p) { c_data *c = p; c->r = real->store(c->i, c->j, c->d); }
static void t_safestore(void *p) { c_data *c = p; c->r = real->safestore(c->i, c->j, c->d); }
static void t_sstore(void *p) { c_data *c = p; c->r = real->sstore(c->i, c->j, c->s); }
static void t_vdata(void *p) { c_data *c = p; c->r = real->vdata(c->i, c->j, c->dp); }
static void t_safevdata(void *p) { c_data *c = p; c->r = real->safevdata(c->i, c->j, c->dp); }
static void t_sdata(void *p) { c_data *c = p; c->r = real->sdata(c->i, c->j, c->s); }
static ST_double d_data(ST_int i, ST_int j) { c_data c = {i, j, 0, NULL, NULL, 0, 0}; ROUTE_OR(c, t_data); return c.v; }
static ST_double d_safedata(ST_int i, ST_int j) { c_data c = {i, j, 0, NULL, NULL, 0, 0}; ROUTE_OR(c, t_safedata); return c.v; }
static ST_int d_store(ST_int i, ST_int j, ST_double d) { c_data c = {i, j, d, NULL, NULL, 0, 0}; ROUTE_OR(c, t_store); return c.r; }
static ST_int d_safestore(ST_int i, ST_int j, ST_double d) { c_data c = {i, j, d, NULL, NULL, 0, 0}; ROUTE_OR(c, t_safestore); return c.r; }
static ST_int d_sstore(ST_int i, ST_int j, char *s) { c_data c = {i, j, 0, NULL, s, 0, 0}; ROUTE_OR(c, t_sstore); return c.r; }
static ST_int d_vdata(ST_int i, ST_int j, ST_double *d) { c_data c = {i, j, 0, d, NULL, 0, 0}; ROUTE_OR(c, t_vdata); return c.r; }
static ST_int d_safevdata(ST_int i, ST_int j, ST_double *d) { c_data c = {i, j, 0, d, NULL, 0, 0}; ROUTE_OR(c, t_safevdata); return c.r; }
static ST_int d_sdata(ST_int i, ST_int j, char *s) { c_data c = {i, j, 0, NULL, s, 0, 0}; ROUTE_OR(c, t_sdata); return c.r; }

/* ------------------------------------------------------------------------
 * Jobs
 * ------------------------------------------------------------------------ */
static void build_proxy(void)
{
    /* values, pure functions and the data: Stata's own */
    proxy = *real;
    proxy.spoutsml = p_spoutsml;
    proxy.spoutnosml = p_spoutnosml;
    proxy.spoutflush = p_spoutflush;
    proxy.set_outputlevel = p_set_outputlevel;
    proxy.get_input = p_get_input;
    proxy.pollstd = p_pollstd;
    proxy.pollnow = p_pollnow;
    proxy.safereforms = p_safereforms;
    proxy.safereforml = p_safereforml;
    proxy.gettok = p_gettok;
    proxy.macresave = p_macresave;
    proxy.macuse = p_macuse;
    proxy.scalaruse = p_scalaruse;
    proxy.scalarsave = p_scalarsave;
    proxy.matrixstore = p_matrixstore;
    proxy.matrixload = p_matrixload;
    proxy.matrixinfo = p_matrixinfo;
    proxy.matrixel = p_matrixel;
    proxy.nobs = p_nobs;
    proxy.nvar = p_nvar;
    proxy.stfindvar = p_stfindvar;
    proxy.isstr = p_isstr;
    proxy.abvarfcn = p_abvarfcn;
    proxy.strandom = p_strandom;
    proxy.selobs = p_selobs;
    proxy.nobs1 = p_nobs1;
    proxy.nobs2 = p_nobs2;
    proxy.nvars = p_nvars;
    proxy.spouterr = p_spouterr;
    proxy.safematel = p_safematel;
    proxy.safematstore = p_safematstore;
    proxy.matel = p_matel;
    proxy.matstore = p_matstore;
    proxy.colsof = p_colsof;
    proxy.rowsof = p_rowsof;
    proxy.scalsave = p_scalsave;
    proxy.isstrl = p_isstrl;
    proxy.isbinary = p_isbinary;
    proxy.sdatalen = p_sdatalen;
    proxy.strldata = p_strldata;
}

static void *job_main(void *arg)
{
    (void)arg;
    on_job = 1;
    /* a new thread starts with the runtime's default team, and Stata's
     * thread resets the command's thread count at every plugin call */
    ctools_set_thread_max_threads(job_threads);
#ifdef _OPENMP
    omp_set_num_threads(job_threads);
#endif
    job_releases = ctools_release_job_begin();
    ST_retcode rc = job_fn(job_arg);
    ctools_release_job_end();
    pthread_mutex_lock(&mx);
    job_rc = rc;
    job_done = 1;
    pthread_cond_broadcast(&cv);
    pthread_mutex_unlock(&mx);
    return NULL;
}

/* the job has returned: join it and give Stata its table back */
static void end_job(void)
{
    if (job_is_thread)
        pthread_join(job, NULL);
    job_is_thread = 0;
    _stata_ = real;
    atomic_store(&phase, ASYNC_IDLE);
    /* the job's releases go with this plugin call's (or now) */
    ctools_release_job_adopt(job_releases);
    job_releases = NULL;
}

ST_retcode ctools_async_run(ctools_async_fn fn, void *arg, int *started)
{
    *started = 0;
    if (atomic_load(&phase) != ASYNC_IDLE)
        return 198;
    real = _stata_;
    build_proxy();
    on_stata = 1;
    job_fn = fn;
    job_arg = arg;
    job_threads = ctools_get_max_threads();
    job_done = 0;
    job_rc = 0;
    job_releases = NULL;
    atomic_store(&stalls, 0);
    atomic_store(&req, 0);
    kept_free();

    pthread_attr_t attr;
    int made = 0;
    atomic_store(&phase, ASYNC_START);
    _stata_ = &proxy;
    if (ctools_worker_attr_init(&attr) == 0)
    {
        made = pthread_create(&job, &attr, job_main, NULL) == 0;
        pthread_attr_destroy(&attr);
    }
    if (!made)
    {
        _stata_ = real;
        atomic_store(&phase, ASYNC_IDLE);
        return fn(arg);
    }
    job_is_thread = 1;
    serve(stop_started);
    /* detached: ctools_async_finish writes what the job kept, also when the
     * job has returned meanwhile */
    if (atomic_load(&phase) == ASYNC_DETACHED)
    {
        /* a Break latched before the detach would be lost with this call's
         * latch: stop the job now and report the Break */
        if (ctools_cancel_requested())
        {
            ctools_async_drop();
            return 1;
        }
        *started = 1;
        return 0;
    }
    end_job();
    return job_rc;
}

void ctools_async_detach(void)
{
    if (!on_job)
        return;
    /* the data from now on only through Stata's thread (the job's writes of
     * them are done; a stray one waits for ctools_async_finish) */
    proxy.data = d_data;
    proxy.safedata = d_safedata;
    proxy.store = d_store;
    proxy.safestore = d_safestore;
    proxy.sstore = d_sstore;
    proxy.vdata = d_vdata;
    proxy.safevdata = d_safevdata;
    proxy.sdata = d_sdata;
    pthread_mutex_lock(&mx);
    atomic_store(&phase, ASYNC_DETACHED);
    pthread_cond_broadcast(&cv);
    pthread_mutex_unlock(&mx);
}

int ctools_async_active(void)
{
    return atomic_load(&phase) != ASYNC_IDLE;
}

size_t ctools_async_stalls(void)
{
    return atomic_load(&stalls);
}

void ctools_async_reinstall(void)
{
    if (atomic_load(&phase) != ASYNC_IDLE && _stata_ != &proxy)
    {
        real = _stata_;
        _stata_ = &proxy;
    }
}

ST_retcode ctools_async_finish(void)
{
    if (atomic_load(&phase) != ASYNC_DETACHED)
        return 198;
    on_stata = 1;
    pthread_mutex_lock(&mx);
    atomic_store(&phase, ASYNC_FINISH);
    kept_call *list = kept;
    const size_t n = nkept;
    const int failed = kept_failed;
    kept = NULL;
    nkept = capkept = 0;
    kept_failed = 0;
    pthread_mutex_unlock(&mx);
    ST_retcode written = replay(list, n);
    for (size_t k = 0; k < n; k++)
    {
        free(list[k].name);
        free(list[k].text);
    }
    free(list);
    serve(stop_done);
    end_job();
    if (job_rc)
        return job_rc;
    if (failed)
        return 920;
    return written;
}

void ctools_async_drop(void)
{
    const int ph = atomic_load(&phase);
    if (ph == ASYNC_IDLE)
        return;
    on_stata = 1;
    ctools_cancel_request();
    pthread_mutex_lock(&mx);
    atomic_store(&phase, ASYNC_DROP);
    pthread_mutex_unlock(&mx);
    kept_free();
    serve(stop_done);
    end_job();
}
