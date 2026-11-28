#if defined(CTOOLS_CASE_csort_recovery)
#include "spi_mock.h"
#define ctools_sort_dispatch unused_production_dispatch
#include "ctools_types.c"
#undef ctools_sort_dispatch
stata_retcode ctools_sort_dispatch(stata_data *, int *, size_t, sort_algorithm_t);
#include "ctools_rowstage.h"
static int force_columns;
static stata_retcode recovery_load(ctools_rowstage *, const int *, size_t,
                                   const int *, size_t, size_t);
#define ctools_rowstage_load recovery_load
#include "csort/csort_impl.c"
#undef ctools_rowstage_load
#include "ctools_data_io.c"
#include "ctools_transport.c"
#include "ctools_data_plan.c"
#include "ctools_data_store.c"
#include "ctools_rowstage.c"

static double values[2][70000];
static atomic_int failed;
static stata_retcode recovery_load(ctools_rowstage *rs, const int *vars, size_t nv,
                                   const int *widths, size_t first, size_t nr)
{
    /* Exercise the column fallback after a staging allocation failure. */
    if (force_columns) return STATA_ERR_MEMORY;
    return ctools_rowstage_load(rs, vars, nv, widths, first, nr);
}
stata_retcode csort_stream_sort(int *keys, size_t nk, int *vars, size_t nv,
                                sort_algorithm_t alg, size_t block, int batch,
                                const int *widths, csort_stream_timings *timings)
{
    (void)keys; (void)nk; (void)vars; (void)nv; (void)alg;
    (void)block; (void)batch; (void)widths; (void)timings;
    abort(); /* The test explicitly selects nostream. */
}
void csort_stream_set_fault(int var, size_t row) { (void)var; (void)row; }
static ST_retcode read_value(ST_int v, ST_int row, double *out)
{
    *out = values[v - 1][row - 1];
    return 0;
}
static ST_retcode write_value(ST_int v, ST_int row, double x)
{
    /* Fail once after earlier key writes. The identity rollback must repair
     * every row, including cells written concurrently by other workers. */
    if (v == 1 && row == 3 && !atomic_exchange(&failed, 1)) return 459;
    values[v - 1][row - 1] = x;
    return 0;
}
double ctools_timer_seconds(void) { return 0; }
stata_retcode ctools_sort_dispatch(stata_data *d, int *keys, size_t nk, sort_algorithm_t a)
{
    (void)keys; (void)nk; (void)a;
    /* Isolate publication from the independently tested sort engines. */
    for (size_t i = 0; i < d->nobs; i++) d->sort_order[i] = (perm_idx_t)(d->nobs - 1 - i);
    return STATA_OK;
}
int main(void)
{
    setup();
    mock.safevdata = mock.vdata = read_value;
    mock.safestore = mock.store = write_value;
    for (force_columns = 0; force_columns < 2; force_columns++) {
        for (int parallel = 0; parallel < 2; parallel++) {
            ctools_set_max_threads(parallel ? 8 : 1);
            nrows = parallel ? 70000 : 8;
            atomic_store(&failed, 0);
            for (int i = 0; i < nrows; i++) {
                values[0][i] = nrows - i;
                values[1][i] = 10 * (nrows - i);
            }
            ST_retcode rc = csort_main("1 nostream");
            assert(rc == ctools_stata_rc(STATA_ERR_STATA_WRITE) && atomic_load(&failed));
            for (int i = 0; i < nrows; i++) {
                assert(values[0][i] == nrows - i);
                assert(values[1][i] == 10 * (nrows - i));
            }
            ctools_destroy_global_pool();
        }
    }
    puts("PASS csort row-staged and column partial writes restore original rows");
}
#endif

#if defined(CTOOLS_CASE_csort_stream_recovery)
/*
    Streaming mode keeps no copy of the dataset and writes it one variable, or
    one group of staged variables, at a time. A read, write or allocation
    failure at any variable and row must leave every variable in its original
    rows and report the failure's own return code. Both streaming paths run:
    groups of staged rows (every string has a width) and columns (a string
    without a width cannot be staged), with numeric and string keys.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdatomic.h>
#if defined(_WIN32)
#include <malloc.h>
#endif
/* System headers that declare the allocators come before the macros below */
#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

/* Allocation failures: the n-th allocation made by the code under test fails. */
static atomic_int alloc_calls, alloc_fail_at;
static int alloc_fails(void)
{
    int n = atomic_fetch_add(&alloc_calls, 1) + 1;
    return n == atomic_load(&alloc_fail_at);
}
static void *t_malloc(size_t n) { return alloc_fails() ? NULL : malloc(n); }
static void *t_calloc(size_t n, size_t s) { return alloc_fails() ? NULL : calloc(n, s); }
static void *t_realloc(void *p, size_t n) { return alloc_fails() ? NULL : realloc(p, n); }
#if defined(_WIN32)
static void *t_aligned_malloc(size_t n, size_t a) { return alloc_fails() ? NULL : _aligned_malloc(n, a); }
#define _aligned_malloc t_aligned_malloc
#else
static int t_posix_memalign(void **p, size_t a, size_t n)
{
    return alloc_fails() ? 12 : posix_memalign(p, a, n);
}
#define posix_memalign t_posix_memalign
#endif
#define malloc t_malloc
#define calloc t_calloc
#define realloc t_realloc

#include "stplugin.h"
static ST_plugin mock;
ST_plugin *_stata_ = &mock;

#define ctools_sort_dispatch unused_production_dispatch
#include "ctools_types.c"
#undef ctools_sort_dispatch
stata_retcode ctools_sort_dispatch(stata_data *, int *, size_t, sort_algorithm_t);
#include "csort/csort_impl.c"
#include "csort/csort_stream.c"
#include "ctools_data_io.c"
#include "ctools_transport.c"
#include "ctools_data_plan.c"
#include "ctools_data_store.c"
#include "ctools_rowstage.c"
#undef malloc
#undef calloc
#undef realloc

#define NV 6
#define MAXROWS 70000
static int nrows = 40;
static int string_vars[NV + 1];             /* 1 = string */
static double num[NV + 1][MAXROWS];
static char str[NV + 1][MAXROWS][16];
static perm_idx_t order[MAXROWS];           /* sorted row i is original row order[i] */

enum { FAIL_NONE, FAIL_READ, FAIL_WRITE };
static int fail_kind, fail_var, fail_row;
static atomic_int fired;
static int undo_breaks;                     /* after the fault, writes to var 1 fail */
static atomic_int undo_messages;

static int fault(int kind, ST_int v, ST_int i)
{
    if (kind == FAIL_WRITE && undo_breaks && v == 1 && atomic_load(&fired)) return 1;
    return fail_kind == kind && v == fail_var && i == fail_row && !atomic_exchange(&fired, 1);
}
static ST_int m_nobs(void) { return nrows; }
static ST_int m_nvars(void) { return NV; }
static ST_int m_first(void) { return 1; }
static ST_boolean m_selected(ST_int i) { (void)i; return 1; }
static ST_boolean m_isstr(ST_int v) { assert(v >= 1 && v <= NV); return string_vars[v]; }
static ST_boolean m_isstrl(ST_int v) { (void)v; return 0; }
static ST_boolean m_isbinary(ST_int v, ST_int i) { (void)v; (void)i; return 0; }
static ST_int m_sdatalen(ST_int v, ST_int i) { return (ST_int)strlen(str[v][i - 1]); }
static ST_retcode m_strl(ST_int v, ST_int i, char *out, ST_int cap)
{
    (void)v; (void)i; (void)out; (void)cap;
    abort();
}
static ST_retcode m_message(char *s)
{
    if (strstr(s, "could not be fully restored")) atomic_fetch_add(&undo_messages, 1);
    return 0;
}
static ST_retcode m_macro(char *name, char *buf, ST_int len)
{
    (void)name; (void)len;
    buf[0] = 0;
    return 0;
}
static ST_retcode m_scalar(char *name, ST_double v) { (void)name; (void)v; return 0; }
static ST_retcode m_getnum(ST_int v, ST_int i, ST_double *out)
{
    assert(v >= 1 && v <= NV && i >= 1 && i <= nrows && !string_vars[v]);
    if (fault(FAIL_READ, v, i)) return 459;
    *out = num[v][i - 1];
    return 0;
}
static ST_retcode m_putnum(ST_int v, ST_int i, ST_double x)
{
    assert(v >= 1 && v <= NV && i >= 1 && i <= nrows && !string_vars[v]);
    if (fault(FAIL_WRITE, v, i)) return 459;
    num[v][i - 1] = x;
    return 0;
}
static ST_retcode m_getstr(ST_int v, ST_int i, char *out)
{
    assert(v >= 1 && v <= NV && i >= 1 && i <= nrows && string_vars[v]);
    if (fault(FAIL_READ, v, i)) return 459;
    strcpy(out, str[v][i - 1]);
    return 0;
}
static ST_retcode m_putstr(ST_int v, ST_int i, char *s)
{
    assert(v >= 1 && v <= NV && i >= 1 && i <= nrows && string_vars[v] && strlen(s) < 16);
    if (fault(FAIL_WRITE, v, i)) return 459;
    strcpy(str[v][i - 1], s);
    return 0;
}
double ctools_timer_seconds(void) { return 0; }
stata_retcode ctools_sort_dispatch(stata_data *d, int *keys, size_t nk, sort_algorithm_t a)
{
    (void)keys; (void)nk; (void)a;
    /* Isolate publication from the independently tested sort engines: an
       affine permutation, with several cycles and fixed points. */
    for (size_t i = 0; i < d->nobs; i++) d->sort_order[i] = order[i];
    return STATA_OK;
}

static void reset(void)
{
    for (int v = 1; v <= NV; v++)
        for (int i = 0; i < nrows; i++) {
            num[v][i] = v * 1000000.0 + i;
            snprintf(str[v][i], 16, "%d:%d", v, i);
        }
}
static void check(int sorted, const char *what)
{
    for (int v = 1; v <= NV; v++)
        for (int i = 0; i < nrows; i++) {
            int src = sorted ? (int)order[i] : i;
            int ok;
            if (string_vars[v]) {
                char expected[16];
                snprintf(expected, 16, "%d:%d", v, src);
                ok = !strcmp(str[v][i], expected);
            } else {
                ok = num[v][i] == v * 1000000.0 + src;
            }
            if (!ok) {
                fprintf(stderr, "%s: var %d row %d is not %s\n", what, v, i,
                        sorted ? "sorted" : "original");
                abort();
            }
        }
}

static const char *layouts[] = {
    /* staged groups of two, a numeric key, then a string key */
    "1 stream(2) strw:0,15,0,0,15,0",
    "2 stream(2) strw:0,15,0,0,15,0",
    /* var 5 has no width, so nothing can be staged: the column stream */
    "1 stream(2) strw:0,15,0,0,0,0",
    "2 stream(2) strw:0,15,0,0,0,0",
    /* one variable at a time, two keys */
    "3 2 stream(1) strw:0,15,0,0,15,0",
    "3 2 stream(1) strw:0,15,0,0,0,0",
};

static void run(const char *args, int kind, int var, int row, int expected_rc)
{
    char what[160];
    snprintf(what, sizeof(what), "[%s] failure %d at var %d row %d (n=%d)", args, kind, var, row,
             nrows);
    reset();
    fail_kind = kind; fail_var = var; fail_row = row;
    atomic_store(&fired, 0);
    ST_retcode rc = csort_main(args);
    fail_kind = FAIL_NONE;
    if (kind == FAIL_NONE || !atomic_load(&fired)) {
        if (rc != 0) {
            fprintf(stderr, "%s: rc %d\n", what, (int)rc);
            abort();
        }
        check(1, what);
        return;
    }
    if (rc != expected_rc) {
        fprintf(stderr, "%s: rc %d, expected %d\n", what, (int)rc, expected_rc);
        abort();
    }
    check(0, what);
}

int main(void)
{
    mock.nobs = m_nobs; mock.nvars = m_nvars; mock.nvar = m_nvars;
    mock.nobs1 = m_first; mock.nobs2 = m_nobs; mock.selobs = m_selected;
    mock.isstr = m_isstr; mock.isstrl = m_isstrl; mock.isbinary = m_isbinary;
    mock.sdatalen = m_sdatalen; mock.strldata = m_strl;
    mock.safevdata = mock.vdata = m_getnum;
    mock.safestore = mock.store = m_putnum;
    mock.sdata = m_getstr; mock.sstore = m_putstr;
    mock.macuse = m_macro; mock.scalsave = m_scalar;
    mock.spouterr = mock.spoutsml = m_message;
    mock.missval = 8.98846567431158e307;
    string_vars[2] = string_vars[5] = 1;

    const int sizes[] = {40, 70000};
    int cases = 0;
    for (int s = 0; s < 2; s++) {
        nrows = sizes[s];
        ctools_set_max_threads(s ? 8 : 1);
        for (int i = 0; i < nrows; i++) order[i] = (perm_idx_t)(((size_t)i * 11 + 3) % (size_t)nrows);
        const int rows[] = {1, nrows / 2, nrows};
        for (size_t l = 0; l < sizeof(layouts) / sizeof(layouts[0]); l++) {
            run(layouts[l], FAIL_NONE, 0, 0, 0);
            for (int v = 1; v <= NV; v++)
                for (int r = 0; r < 3; r++) {
                    run(layouts[l], FAIL_READ, v, rows[r], 459);
                    run(layouts[l], FAIL_WRITE, v, rows[r], 459);
                    cases += 2;
                }
            /* The validation hook fails a store after `row` sorted rows */
            for (int v = 1; v <= NV; v++)
                for (int r = 0; r < 3; r++) {
                    char hooked[128];
                    snprintf(hooked, sizeof(hooked), "%s fault=%d:%d", layouts[l], v,
                             r == 0 ? 0 : r == 1 ? nrows / 2 : nrows - 1);
                    reset();
                    ST_retcode rc = csort_main(hooked);
                    if (rc != 459) {
                        fprintf(stderr, "[%s]: rc %d\n", hooked, (int)rc);
                        abort();
                    }
                    check(0, hooked);
                    cases++;
                }
            /* Every allocation in turn fails, until none is left to fail */
            if (s == 0) {
                for (int k = 1;; k++) {
                    char what[160];
                    snprintf(what, sizeof(what), "[%s] allocation %d fails", layouts[l], k);
                    reset();
                    atomic_store(&alloc_calls, 0);
                    atomic_store(&alloc_fail_at, k);
                    ST_retcode rc = csort_main(layouts[l]);
                    int reached = atomic_load(&alloc_calls) >= k;
                    atomic_store(&alloc_fail_at, 0);
                    cases++;
                    if (!reached) {
                        assert(rc == 0);
                        check(1, what);
                        break;
                    }
                    if (rc == 0) {
                        check(1, what);  /* an optional buffer (a read tile) was skipped */
                    } else {
                        if (rc != 920 && rc != 459) {
                            fprintf(stderr, "%s: rc %d\n", what, (int)rc);
                            abort();
                        }
                        check(0, what);
                    }
                }
            }
            /* A restore that fails as well is reported, with the original rc */
            undo_breaks = 1;
            atomic_store(&undo_messages, 0);
            reset();
            fail_kind = FAIL_WRITE; fail_var = 6; fail_row = rows[1];
            atomic_store(&fired, 0);
            ST_retcode rc = csort_main(layouts[l]);
            fail_kind = FAIL_NONE;
            undo_breaks = 0;
            assert(rc == 459 && atomic_load(&fired) && atomic_load(&undo_messages) > 0);
        }
        ctools_destroy_global_pool();
    }
    printf("PASS csort streaming failures restore every variable (%d cases)\n", cases);
    return 0;
}
#endif
