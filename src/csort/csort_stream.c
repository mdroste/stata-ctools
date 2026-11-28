/*
    csort_stream.c
    Memory-efficient streaming permutation for large dataset sorting

    This module provides an alternative sorting approach that minimizes memory
    usage by only loading key variables into C, then applying the permutation
    to non-key variables one at a time.

    Optimizations:
    - Inverse permutation for sequential Stata reads (much faster than random)
    - Flat fixed-width string buffers, reused across variables
    - Batched SPI calls for sequential access patterns
    - Identity permutation detection for early exit

    Memory usage:
    - Standard mode: O(nobs * nvars * 8) bytes for all data
    - Memeff mode: O(nobs * nkeys * 8) + O(nobs * 8) bytes
      (keys + one variable buffer at a time)

    Every buffer the non-key pass needs is allocated before the sorted keys
    are written, so an allocation failure leaves the dataset untouched. A
    failure after the first write (an SPI read or write, or an allocation for
    a later group of staged rows) puts every variable back in its original
    rows before the error is returned; see Rollback below.
*/

#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/* SIMD support for scatter operations and non-temporal stores */
#if defined(__x86_64__) || defined(_M_X64)
    #include <immintrin.h>
    /* AVX-512 scatter: compile-time or runtime detection (see below) */
    #ifdef __AVX512F__
        #define HAVE_AVX512_SCATTER 1
    #endif
    /* Runtime AVX-512 detection on GCC/Clang without compile-time -mavx512f */
    #if !defined(HAVE_AVX512_SCATTER) && (defined(__GNUC__) || defined(__clang__))
        #define HAVE_AVX512_RUNTIME 1
    #endif
#elif defined(__aarch64__) || defined(_M_ARM64)
    #include <arm_neon.h>
#endif

/* Non-temporal prefetch hint macro for reads that won't be reused */
#if defined(__GNUC__) || defined(__clang__)
    #define CTOOLS_PREFETCH_NTA(addr) __builtin_prefetch((addr), 0, 0)  /* Non-temporal access */
#else
    #define CTOOLS_PREFETCH_NTA(addr) ((void)0)
#endif

/* Direct SPI reads and stores resolve positions in the plugin varlist, even
 * after estimation has introduced internal Stata variables. */
#define SD_SAFEMODE
#include "stplugin.h"
#include "ctools_types.h"
#include "ctools_config.h"
#include "ctools_runtime.h"
#include "ctools_spi.h"
#include "ctools_rowstage.h"
#include "csort_stream.h"

/* ============================================================================
   SIMD Scatter for Phase 1 (AVX-512 only)

   Scatters 8 doubles to random locations via permutation indices.
   Falls back to scalar for non-AVX512 systems.
   ============================================================================ */

#ifdef HAVE_AVX512_SCATTER
/*
    AVX-512 scatter: write 8 doubles to scattered locations in one instruction.
    indices: 8 destination offsets (32-bit, will be scaled by 8 for double*)
    values:  8 double values to scatter
    base:    base pointer of destination array
*/
static inline void scatter_8_doubles_avx512(
    double *base,
    const perm_idx_t *indices,
    const double *values)
{
    /* Load 8 indices into 256-bit register (perm_idx_t is uint32_t) */
    __m256i idx = _mm256_loadu_si256((const __m256i *)indices);

    /* Load 8 values into 512-bit register */
    __m512d vals = _mm512_loadu_pd(values);

    /* Scatter: base[indices[i]] = values[i] for i=0..7 */
    /* Scale of 8 because each double is 8 bytes */
    _mm512_i32scatter_pd(base, idx, vals, 8);
}
#endif

#ifdef HAVE_AVX512_RUNTIME
/*
    Runtime-dispatched AVX-512 scatter: compiled with target attribute so it
    can coexist in a binary built with -mavx2. Dispatched via function pointer
    after checking __builtin_cpu_supports("avx512f") at init time.
*/
__attribute__((target("avx512f")))
static void scatter_8_avx512_rt(
    double *base,
    const perm_idx_t *indices,
    const double *values)
{
    __m256i idx = _mm256_loadu_si256((const __m256i *)indices);
    __m512d vals = _mm512_loadu_pd(values);
    _mm512_i32scatter_pd(base, idx, vals, 8);
}

static void scatter_8_scalar(
    double *base,
    const perm_idx_t *indices,
    const double *values)
{
    for (int i = 0; i < 8; i++) base[indices[i]] = values[i];
}

typedef void (*scatter_fn_t)(double *, const perm_idx_t *, const double *);
static scatter_fn_t scatter_fn = NULL;

static void init_scatter_fn(void)
{
    if (scatter_fn) return;
    if (__builtin_cpu_supports("avx512f"))
        scatter_fn = scatter_8_avx512_rt;
    else
        scatter_fn = scatter_8_scalar;
}
#endif

/* ============================================================================
   Inverse Permutation Builder + Identity Detection

   Given perm[] where sorted[i] = original[perm[i]], compute inv[] where
   inv[perm[i]] = i, so we can read Stata sequentially: read original[j],
   store at buffer[inv[j]].

   Returns 1 if permutation is identity (already sorted), 0 otherwise.

   Optimizations:
   - Parallel construction with OpenMP
   - Vectorized identity check
   ============================================================================ */

static int build_inverse_permutation(
    const perm_idx_t *perm,
    perm_idx_t *inv,
    size_t nobs)
{
    int is_identity = 1;

    #ifdef _OPENMP
    /* Parallel inverse permutation build - each thread handles a chunk */
    #pragma omp parallel
    {
        int local_is_identity = 1;

        #pragma omp for schedule(static) nowait
        for (size_t i = 0; i < nobs; i++) {
            inv[perm[i]] = (perm_idx_t)i;
            if (perm[i] != i) {
                local_is_identity = 0;
            }
        }

        /* Reduce identity flag */
        if (!local_is_identity) {
            #pragma omp atomic write
            is_identity = 0;
        }
    }
    #else
    /* Sequential fallback */
    for (size_t i = 0; i < nobs; i++) {
        inv[perm[i]] = (perm_idx_t)i;
        if (perm[i] != i) {
            is_identity = 0;
        }
    }
    #endif

    return is_identity;
}

/* ============================================================================
   Rollback

   Streaming writes the dataset one variable, or one group of variables, at a
   time and holds no copy of it, so a failure can come after some variables
   were reordered and before others were. On any failure every variable goes
   back to its original rows:
   - a variable whose sorted values are all in Stata is moved back in Stata
     itself, by walking each cycle of the permutation once. Every such
     variable moves in the same walk, so each step touches one observation;
   - a variable written in part is restored from the copy C still holds (its
     staged rows, its column buffer, or the loaded keys).
   stream_undo holds what the walk needs. It is allocated before the first
   write, so a restore never needs memory. A restore that itself fails is
   reported as such (the data may then be inconsistent); the error returned
   stays the one that stopped the sort.
   ============================================================================ */

/* Validation hook (plugin argument fault=<var>:<row>): the store of plugin
   variable var fails after its first row output rows are written. */
static int fault_var;
static size_t fault_row;

void csort_stream_set_fault(int var, size_t row)
{
    fault_var = var;
    fault_row = row;
}

/* Rows of variable var to store before the hook fails it (nobs: all). */
static size_t stream_fault_end(int var, size_t nobs)
{
    return var == fault_var && fault_var > 0 && fault_row < nobs ? fault_row : nobs;
}

typedef struct {
    int *vars;               /* [cap] 1-based Stata variables to move back */
    int *slot;               /* [cap] 0 = numeric, else string slot bytes */
    size_t *offset;          /* [cap] byte offset in carry */
    size_t n, cap, carry_used, carry_bytes;
    char *carry;             /* the walk's held observation of every variable */
    unsigned char *visited;  /* one bit per row */
    int failed;              /* a restoring read or write failed */
} stream_undo;

/* Bytes of carry a variable needs: numeric 8, a string its width (the
   longest a str# can hold when no usable width is known) plus the
   terminator, rounded up to 8 so numeric slots stay aligned. */
static size_t stream_undo_slot(ST_int var, int width)
{
    if (!SF_var_is_string(var)) return 0;
    if (width < 1 || width > CTOOLS_MAX_STRING_LEN) width = CTOOLS_MAX_STRING_LEN;
    return ((size_t)width + 1 + 7) & ~(size_t)7;
}

static void stream_undo_free(stream_undo *u)
{
    free(u->vars);
    free(u->slot);
    free(u->offset);
    free(u->carry);
    free(u->visited);
    memset(u, 0, sizeof(*u));
}

static stata_retcode stream_undo_alloc(stream_undo *u, size_t nobs, size_t cap, size_t carry_bytes)
{
    memset(u, 0, sizeof(*u));
    u->vars = (int *)ctools_safe_malloc2(cap ? cap : 1, sizeof(int));
    u->slot = (int *)ctools_safe_malloc2(cap ? cap : 1, sizeof(int));
    u->offset = (size_t *)ctools_safe_malloc2(cap ? cap : 1, sizeof(size_t));
    u->carry = (char *)malloc(carry_bytes ? carry_bytes : 8);
    u->visited = (unsigned char *)malloc(nobs / 8 + 1);
    if (!u->vars || !u->slot || !u->offset || !u->carry || !u->visited) {
        stream_undo_free(u);
        return STATA_ERR_MEMORY;
    }
    u->cap = cap;
    u->carry_bytes = carry_bytes ? carry_bytes : 8;
    return STATA_OK;
}

/* Add a variable whose sorted values are all in Stata to the walk. */
static void stream_undo_add(stream_undo *u, ST_int var, int width)
{
    size_t slot = stream_undo_slot(var, width);
    size_t bytes = slot ? slot : sizeof(double);
    if (u->n >= u->cap || bytes > u->carry_bytes - u->carry_used) {
        u->failed = 1;  /* sized up front for every variable; never reached */
        return;
    }
    u->vars[u->n] = (int)var;
    u->slot[u->n] = (int)slot;
    u->offset[u->n] = u->carry_used;
    u->carry_used += bytes;
    u->n++;
}

#define UNDO_SEEN(u, i) ((u)->visited[(i) >> 3] & (1u << ((i) & 7)))
#define UNDO_MARK(u, i) ((u)->visited[(i) >> 3] |= (unsigned char)(1u << ((i) & 7)))

/* One string cell: a str# holds at most CTOOLS_MAX_STRING_LEN bytes. */
typedef struct { char text[CTOOLS_MAX_STRING_LEN + 3]; } stream_cell;

static void stream_undo_read_row(stream_undo *u, ST_int obs)
{
    for (size_t k = 0; k < u->n; k++) {
        char *slot = u->carry + u->offset[k];
        if (!u->slot[k]) {
            double value = SV_missval;
            if (SF_vdata(u->vars[k], obs, &value)) u->failed = 1;
            memcpy(slot, &value, sizeof(value));
            continue;
        }
        stream_cell cell;
        cell.text[0] = '\0';
        if (SF_sdata(u->vars[k], obs, cell.text)) {
            u->failed = 1;
            cell.text[0] = '\0';
        }
        size_t len = strlen(cell.text);
        if (len >= (size_t)u->slot[k]) {
            u->failed = 1;
            len = (size_t)u->slot[k] - 1;
        }
        memcpy(slot, cell.text, len);
        slot[len] = '\0';
    }
}

static void stream_undo_write_row(stream_undo *u, ST_int obs)
{
    for (size_t k = 0; k < u->n; k++) {
        char *slot = u->carry + u->offset[k];
        if (!u->slot[k]) {
            double value;
            memcpy(&value, slot, sizeof(value));
            if (SF_vstore(u->vars[k], obs, value)) u->failed = 1;
        } else if (SF_sstore(u->vars[k], obs, slot)) {
            u->failed = 1;
        }
    }
}

static void stream_undo_move(stream_undo *u, ST_int from, ST_int to)
{
    for (size_t k = 0; k < u->n; k++) {
        if (!u->slot[k]) {
            double value;
            if (SF_vdata(u->vars[k], from, &value) || SF_vstore(u->vars[k], to, value))
                u->failed = 1;
        } else {
            stream_cell cell;
            cell.text[0] = '\0';
            if (SF_sdata(u->vars[k], from, cell.text) || SF_sstore(u->vars[k], to, cell.text))
                u->failed = 1;
        }
    }
}

/*
    Move the walk's variables back: row obs_map[i] holds the sorted value
    whose original row is perm[i], so inv[j] (the sorted position of original
    row j) names the row whose value j gets back. Each cycle of inv is walked
    once, holding only its first row in carry.
*/
static void stream_undo_walk(stream_undo *u, const perm_idx_t *inv,
                             const perm_idx_t *obs_map, size_t nobs)
{
    if (u->n == 0) return;
    memset(u->visited, 0, nobs / 8 + 1);
    for (size_t start = 0; start < nobs; start++) {
        if (UNDO_SEEN(u, start)) continue;
        UNDO_MARK(u, start);
        if (inv[start] == start) continue;
        stream_undo_read_row(u, (ST_int)obs_map[start]);
        size_t pos = start;
        for (;;) {
            size_t src = inv[pos];
            if (src == start) {
                stream_undo_write_row(u, (ST_int)obs_map[pos]);
                break;
            }
            UNDO_MARK(u, src);
            stream_undo_move(u, (ST_int)obs_map[src], (ST_int)obs_map[pos]);
            pos = src;
        }
    }
}

/* Invert a permutation in place (p becomes its inverse), using the walk's
   bit set; needs no memory, so it can run after a failed allocation. */
static void stream_undo_invert(stream_undo *u, perm_idx_t *p, size_t nobs)
{
    memset(u->visited, 0, nobs / 8 + 1);
    for (size_t start = 0; start < nobs; start++) {
        if (UNDO_SEEN(u, start)) continue;
        UNDO_MARK(u, start);
        perm_idx_t prev = (perm_idx_t)start, cur = p[start];
        while (cur != start) {
            perm_idx_t next = p[cur];
            p[cur] = prev;
            UNDO_MARK(u, cur);
            prev = cur;
            cur = next;
        }
        p[start] = prev;
    }
}

/* Put back the first `written` sorted rows of a numeric column whose sorted
   values buf still holds (buf[inv[j]] is the value of original row j). */
static int stream_restore_numeric(ST_int var, const double *buf, const perm_idx_t *inv,
                                  const perm_idx_t *obs_map, size_t written)
{
    int failed = 0;
    for (size_t i = 0; i < written; i++)
        if (SF_vstore(var, (ST_int)obs_map[i], buf[inv[i]])) failed = 1;
    return failed;
}

static int stream_restore_string(ST_int var, const char *buf, size_t stride,
                                 const perm_idx_t *inv, const perm_idx_t *obs_map, size_t written)
{
    int failed = 0;
    for (size_t i = 0; i < written; i++)
        if (SF_sstore(var, (ST_int)obs_map[i], (char *)buf + (size_t)inv[i] * stride)) failed = 1;
    return failed;
}

static void stream_report_undo_failure(void)
{
    SF_error("csort: the sort failed and the original order could not be fully restored;\n");
    SF_error("csort: the dataset may be inconsistent (rows no longer line up); reload it\n");
}

/* ============================================================================
   Optimized Streaming Permutation

   Key optimizations:
   1. Parallel variable processing - each thread handles different variables
   2. Multi-variable batching - process multiple variables per block to amortize
      permutation lookups
   3. Prefetching for permutation array and destination buffers
   4. Cache-blocked processing for better memory locality

   Memory access pattern:
   - Sequential reads from Stata (cache-friendly on Stata side)
   - Scattered writes to local buffer via inverse permutation
   - Sequential writes back to Stata
   ============================================================================ */

/* A string variable and the slot width its flat buffer needs. */
typedef struct {
    int var;      /* 1-based Stata variable index */
    int width;    /* str# width, from the ado's hint or measured */
} stream_string_var;

/*
    Everything the non-key pass needs. csort_stream_sort allocates all of it
    (stream_plan_inverse, stream_plan_buffers) before it writes anything to
    Stata, so once the first sorted key is stored only SPI calls remain.

    The buffer pool serves both phases, which run one after the other:
    numeric batch slot b uses bufs[b] as nobs doubles, and string worker t
    uses bufs[t] as nobs slots of strings[t].width + 1 bytes. Strings are
    sorted widest first and worker t handles variables t, t + team, ..., so
    its buffer fits every variable it meets.
*/
typedef struct {
    perm_idx_t *inv_perm;          /* inv_perm[j] = sorted position of row j */
    int is_identity;               /* already sorted: nothing to move */
    double build_inv_time;
    int *numeric_vars;
    size_t n_numeric;
    stream_string_var *strings;    /* widest first */
    size_t n_string;
    char **bufs;
    int nbufs;
    int batch_size;                /* numeric variables per batch */
    int string_threads;            /* string workers */
    /* Rollback state, kept by stream_plan_run */
    unsigned char *string_done;    /* [n_string] all rows written */
    size_t numeric_done;           /* numeric variables with all rows written */
    int stop;                      /* a string worker failed: start no more */
    int undo_failed;               /* restoring a partly written variable failed */
} stream_plan;

static void stream_plan_free(stream_plan *plan)
{
    for (int b = 0; plan->bufs && b < plan->nbufs; b++) {
        ctools_aligned_free(plan->bufs[b]);
    }
    free(plan->bufs);
    free(plan->numeric_vars);
    free(plan->strings);
    free(plan->string_done);
    ctools_aligned_free(plan->inv_perm);
    memset(plan, 0, sizeof(*plan));
}

/* Build the inverse permutation once (shared across all variables). */
static stata_retcode stream_plan_inverse(stream_plan *plan, const perm_idx_t *perm, size_t nobs)
{
    double t_phase = ctools_timer_seconds();

    plan->inv_perm = (perm_idx_t *)ctools_safe_aligned_alloc2(CACHE_LINE_SIZE,
                                                               nobs, sizeof(perm_idx_t));
    if (!plan->inv_perm) {
        return STATA_ERR_MEMORY;
    }
    plan->is_identity = build_inverse_permutation(perm, plan->inv_perm, nobs);
    plan->build_inv_time = ctools_timer_seconds() - t_phase;
    return STATA_OK;
}

/*
    Width of the longest value of a string variable that came without a
    usable width hint (strL was rejected before any of this). Reads only.
*/
static int stream_measure_string_width(ST_int stata_var, size_t nobs, const perm_idx_t *obs_map)
{
    char strbuf[2048];
    size_t width = 1;

    for (size_t i = 0; i < nobs; i++) {
        strbuf[0] = '\0';
        if (SF_sdata(stata_var, (ST_int)obs_map[i], strbuf)) return -1;
        size_t len = strlen(strbuf);
        if (len > width) width = len;
    }
    return (int)width;
}

/* Widest first; equal widths in variable order. */
static int stream_compare_string_vars(const void *a, const void *b)
{
    const stream_string_var *x = (const stream_string_var *)a;
    const stream_string_var *y = (const stream_string_var *)b;
    if (x->width != y->width) return x->width > y->width ? -1 : 1;
    return (x->var > y->var) - (x->var < y->var);
}

/*
    Split the non-key variables into numeric and string lists and allocate the
    buffer pool. If not every buffer fits, batches hold fewer numeric variables
    and fewer string workers run; only a pool without a single buffer fails.
*/
static stata_retcode stream_plan_buffers(
    stream_plan *plan,
    size_t nobs,
    const int *nonkey_var_indices,
    size_t nvars_nonkey,
    const perm_idx_t *obs_map,
    int vars_per_batch,
    const int *nonkey_str_widths)
{
    size_t v;
    int b;

    plan->numeric_vars = (int *)ctools_safe_malloc2(nvars_nonkey, sizeof(int));
    plan->strings = (stream_string_var *)ctools_safe_malloc2(nvars_nonkey,
                                                             sizeof(stream_string_var));
    plan->string_done = (unsigned char *)calloc(nvars_nonkey, 1);
    if (!plan->numeric_vars || !plan->strings || !plan->string_done) {
        return STATA_ERR_MEMORY;
    }

    for (v = 0; v < nvars_nonkey; v++) {
        ST_int stata_var = (ST_int)nonkey_var_indices[v];
        if (SF_var_is_string(stata_var)) {
            int w = nonkey_str_widths ? nonkey_str_widths[v] : 0;
            if (w < 1 || w > CTOOLS_MAX_STRING_LEN) {
                w = stream_measure_string_width(stata_var, nobs, obs_map);
                if (w < 0) return STATA_ERR_STATA_READ;
            }
            plan->strings[plan->n_string].var = (int)stata_var;
            plan->strings[plan->n_string].width = w;
            plan->n_string++;
        } else {
            plan->numeric_vars[plan->n_numeric++] = (int)stata_var;
        }
    }
    qsort(plan->strings, plan->n_string, sizeof(stream_string_var), stream_compare_string_vars);

    /* vars_per_batch controls how many numeric variables are loaded at a time */
    int batch_size = vars_per_batch < 1 ? 1 : (vars_per_batch > 16 ? 16 : vars_per_batch);
    if ((size_t)batch_size > plan->n_numeric) batch_size = (int)plan->n_numeric;
    int string_threads = 0;
    if (plan->n_string > 0) {
        string_threads = ctools_get_max_threads();
        if ((size_t)string_threads > plan->n_string) string_threads = (int)plan->n_string;
        if (string_threads < 1) string_threads = 1;
    }
#ifndef _OPENMP
    /* Non-OpenMP build: one buffer, reused for every variable in turn */
    if (batch_size > 1) batch_size = 1;
    if (string_threads > 1) string_threads = 1;
#endif

    int nbufs = batch_size > string_threads ? batch_size : string_threads;
    if (nbufs == 0) {
        return STATA_OK;
    }
    plan->bufs = (char **)calloc((size_t)nbufs, sizeof(char *));
    if (!plan->bufs) {
        return STATA_ERR_MEMORY;
    }
    for (b = 0; b < nbufs; b++) {
        size_t bytes = 0, string_bytes = 0;
        if (b < batch_size && ctools_safe_mul_size(nobs, sizeof(double), &bytes) != 0) break;
        if (b < string_threads &&
            ctools_safe_mul_size(nobs, (size_t)plan->strings[b].width + 1, &string_bytes) != 0) break;
        if (string_bytes > bytes) bytes = string_bytes;
        plan->bufs[b] = (char *)ctools_aligned_alloc(CACHE_LINE_SIZE, bytes);
        if (!plan->bufs[b]) break;
    }
    plan->nbufs = b;
    if (b == 0) {
        return STATA_ERR_MEMORY;
    }
    plan->batch_size = batch_size < b ? batch_size : b;
    plan->string_threads = string_threads < b ? string_threads : b;
    return STATA_OK;
}

/*
    Permute a fixed-width string variable through a flat buffer of nobs slots
    of max_width + 1 bytes, scattering and gathering slots directly (no arena,
    strlen or pointer indirection). Stata's SPI reports only whether a
    variable is a string, so max_width is the ado's width hint or measured.
*/
static stata_retcode stream_permute_string_var_flat(
    ST_int stata_var, const perm_idx_t *inv_perm, size_t nobs,
    const perm_idx_t *obs_map, int max_width, char *buf, int *undo_failed)
{
    size_t stride = (size_t)max_width + 1;
    for (size_t i = 0; i < nobs; i++) {
        int rc = SF_sdata(stata_var, (ST_int)obs_map[i], buf + inv_perm[i] * stride);
        if (rc) return ctools_spi_status(rc, STATA_ERR_STATA_READ);
    }
    size_t end = stream_fault_end((int)stata_var, nobs);
    for (size_t i = 0; i < end; i++) {
        int rc = SF_sstore(stata_var, (ST_int)obs_map[i], buf + i * stride);
        if (rc) {
            /* buf still holds every sorted value: put back the rows written */
            if (stream_restore_string(stata_var, buf, stride, inv_perm, obs_map, i))
                *undo_failed = 1;
            return ctools_spi_status(rc, STATA_ERR_STATA_WRITE);
        }
    }
    if (end < nobs) {
        if (stream_restore_string(stata_var, buf, stride, inv_perm, obs_map, end))
            *undo_failed = 1;
        return STATA_ERR_STATA_WRITE;
    }
    return STATA_OK;
}

/* No copy of the dataset exists while this runs: the ado keeps none, and
 * streaming never holds the non-key columns in C. Every buffer is allocated
 * before the first write, so only an SPI transfer can fail from here on. A
 * failed transfer stops the pass. Variables written in part are restored
 * from their buffers here; the caller walks the ones written in full back
 * (plan->numeric_done, plan->string_done). */
static stata_retcode stream_plan_run(
    stream_plan *plan, size_t nobs, const perm_idx_t *obs_map,
    csort_stream_timings *timings)
{
    int error = STATA_OK;
    double scatter = 0.0, writeback = 0.0, start;
    if (timings) {
        timings->stream_build_inv_time = plan->build_inv_time;
        timings->n_numeric_vars = plan->n_numeric;
        timings->n_string_vars = plan->n_string;
    }
    plan->numeric_done = 0;
    if (plan->is_identity) return STATA_OK;
#ifdef HAVE_AVX512_RUNTIME
    init_scatter_fn();
#endif
    for (size_t first = 0; first < plan->n_numeric; first += (size_t)plan->batch_size) {
        int count = plan->batch_size;
        if (first + (size_t)count > plan->n_numeric) count = (int)(plan->n_numeric - first);
        start = ctools_timer_seconds();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(count) reduction(max:error)
#endif
        for (int b = 0; b < count; b++) {
            ST_int var = (ST_int)plan->numeric_vars[first + b];
            double *buf = (double *)(void *)plan->bufs[b];
            size_t i = 0;
            int read_error = 0;
            for (; i + 8 <= nobs && !read_error; i += 8) {
                double values[8];
                for (int j = 0; j < 8; j++) {
                    read_error = SF_vdata(var, (ST_int)obs_map[i + j], &values[j]);
                    if (read_error) break;
                }
                if (read_error) break;
#ifdef HAVE_AVX512_SCATTER
                scatter_8_doubles_avx512(buf, &plan->inv_perm[i], values);
#elif defined(HAVE_AVX512_RUNTIME)
                scatter_fn(buf, &plan->inv_perm[i], values);
#else
                for (int j = 0; j < 8; j++) buf[plan->inv_perm[i + j]] = values[j];
#endif
            }
            for (; i < nobs && !read_error; i++) {
                double value;
                read_error = SF_vdata(var, (ST_int)obs_map[i], &value);
                if (!read_error) buf[plan->inv_perm[i]] = value;
            }
            if (read_error) error = ctools_spi_status(read_error, STATA_ERR_STATA_READ);
        }
        scatter += ctools_timer_seconds() - start;
        if (error) return (stata_retcode)error;
        start = ctools_timer_seconds();
        /* Rows each variable of the batch has written */
        size_t written[16];
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(count) reduction(max:error)
#endif
        for (int b = 0; b < count; b++) {
            ST_int var = (ST_int)plan->numeric_vars[first + b];
            const double *buf = (const double *)(const void *)plan->bufs[b];
            size_t i = 0, end = stream_fault_end((int)var, nobs);
            for (; i < end; i++) {
                int rc = SF_vstore(var, (ST_int)obs_map[i], buf[i]);
                if (rc) { error = ctools_spi_status(rc, STATA_ERR_STATA_WRITE); break; }
            }
            if (i == end && end < nobs) error = STATA_ERR_STATA_WRITE;
            written[b] = i;
        }
        writeback += ctools_timer_seconds() - start;
        if (error) {
            /* Every buffer of the batch still holds its sorted column */
            for (int b = 0; b < count; b++) {
                if (stream_restore_numeric((ST_int)plan->numeric_vars[first + b],
                                           (const double *)(const void *)plan->bufs[b],
                                           plan->inv_perm, obs_map, written[b]))
                    plan->undo_failed = 1;
            }
            return (stata_retcode)error;
        }
        plan->numeric_done = first + (size_t)count;
    }
    start = ctools_timer_seconds();
#ifdef _OPENMP
    if (plan->n_string) {
        int undo_failed = 0;
#pragma omp parallel num_threads(plan->string_threads) reduction(max:error) reduction(|:undo_failed)
        {
            error = STATA_OK;
            size_t tid = (size_t)omp_get_thread_num(), team = (size_t)omp_get_num_threads();
            for (size_t v = tid; v < plan->n_string && !error; v += team) {
                int stop;
#pragma omp atomic read
                stop = plan->stop;
                if (stop) break;
                error = stream_permute_string_var_flat((ST_int)plan->strings[v].var,
                    plan->inv_perm, nobs, obs_map, plan->strings[v].width, plan->bufs[tid],
                    &undo_failed);
                if (error) {
#pragma omp atomic write
                    plan->stop = 1;
                } else {
                    plan->string_done[v] = 1;
                }
            }
        }
        if (undo_failed) plan->undo_failed = 1;
    }
#else
    for (size_t v = 0; v < plan->n_string && !error; v++) {
        error = stream_permute_string_var_flat((ST_int)plan->strings[v].var,
            plan->inv_perm, nobs, obs_map, plan->strings[v].width, plan->bufs[0],
            &plan->undo_failed);
        if (!error) plan->string_done[v] = 1;
    }
#endif
    if (timings) {
        timings->stream_scatter_time = scatter;
        timings->stream_writeback_time = writeback;
        timings->stream_string_time = ctools_timer_seconds() - start;
    }
    return (stata_retcode)error;
}

/* The walk for the column stream: room for the keys (str_widths is indexed
   by plugin variable minus one, or NULL) and every non-key variable. */
static stata_retcode stream_plan_undo_alloc(const stream_plan *plan, stream_undo *u, size_t nobs,
                                            const int *keys, size_t nkeys, const int *str_widths)
{
    size_t bytes = plan->n_numeric * sizeof(double);
    for (size_t k = 0; k < nkeys; k++) {
        size_t slot = stream_undo_slot((ST_int)keys[k], str_widths ? str_widths[keys[k] - 1] : 0);
        bytes += slot ? slot : sizeof(double);
    }
    for (size_t v = 0; v < plan->n_string; v++)
        bytes += stream_undo_slot((ST_int)plan->strings[v].var, plan->strings[v].width);
    return stream_undo_alloc(u, nobs, nkeys + plan->n_numeric + plan->n_string, bytes);
}

/* After stream_plan_run failed: walk back the keys (all written) and every
   non-key variable it wrote in full. Partly written ones were restored. */
static void stream_plan_undo(const stream_plan *plan, stream_undo *u, size_t nobs,
                             const perm_idx_t *obs_map, const int *keys, size_t nkeys,
                             const int *str_widths)
{
    for (size_t k = 0; k < nkeys; k++)
        stream_undo_add(u, (ST_int)keys[k], str_widths ? str_widths[keys[k] - 1] : 0);
    for (size_t v = 0; v < plan->numeric_done; v++)
        stream_undo_add(u, (ST_int)plan->numeric_vars[v], 0);
    for (size_t v = 0; v < plan->n_string; v++)
        if (plan->string_done[v])
            stream_undo_add(u, (ST_int)plan->strings[v].var, plan->strings[v].width);
    stream_undo_walk(u, plan->inv_perm, obs_map, nobs);
}

stata_retcode csort_stream_apply_permutation(
    const perm_idx_t *perm,
    size_t nobs,
    int *nonkey_var_indices,
    size_t nvars_nonkey,
    const perm_idx_t *obs_map,
    size_t block_size,
    int vars_per_batch,
    const int *nonkey_str_widths,
    csort_stream_timings *timings)
{
    stream_plan plan;
    stream_undo undo;
    stata_retcode rc;
    (void)block_size;

    if (nvars_nonkey == 0 || nobs == 0) {
        return STATA_OK;
    }

    /* Allocate everything before the first write, then permute */
    memset(&plan, 0, sizeof(plan));
    memset(&undo, 0, sizeof(undo));
    rc = stream_plan_inverse(&plan, perm, nobs);
    if (rc == STATA_OK && !plan.is_identity) {
        rc = stream_plan_buffers(&plan, nobs, nonkey_var_indices, nvars_nonkey, obs_map,
                                 vars_per_batch, nonkey_str_widths);
    }
    if (rc == STATA_OK && !plan.is_identity) {
        rc = stream_plan_undo_alloc(&plan, &undo, nobs, NULL, 0, NULL);
    }
    if (rc == STATA_OK) {
        rc = stream_plan_run(&plan, nobs, obs_map, timings);
        if (rc != STATA_OK) {
            stream_plan_undo(&plan, &undo, nobs, obs_map, NULL, 0, NULL);
            if (plan.undo_failed || undo.failed) stream_report_undo_failure();
        }
    }
    stream_undo_free(&undo);
    stream_plan_free(&plan);
    return rc;
}

/* Stream in groups of variables: each group of vars_per_batch variables, in
 * dataset order and keys included, is staged row by row and written back in
 * sorted order before the next group is read. Reading or writing one variable
 * walks every Stata observation, so moving a group of them in one row-tiled
 * pass replaces two walks per variable with two per group, while C still holds
 * one group at a time.
 *
 * On a failure the failed group's original observations, if any were
 * overwritten, are still staged and go back with an in-order store (which
 * allocates nothing); the groups already written are walked back in Stata.
 * The walk's memory is allocated before the first write. order is consumed:
 * a rollback inverts it in place. */
static stata_retcode stream_rowstaged(const int *all_vars, size_t nvars, const int *str_widths,
                                      perm_idx_t *order, const perm_idx_t *obs_map,
                                      size_t obs1, size_t nobs, int vars_per_batch)
{
    size_t batch = vars_per_batch > 0 ? (size_t)vars_per_batch : 1;
    size_t carry = 0;
    for (size_t j = 0; j < nvars; j++) {
        size_t slot = stream_undo_slot((ST_int)all_vars[j],
                                       str_widths ? str_widths[all_vars[j] - 1] : 0);
        carry += slot ? slot : sizeof(double);
    }
    stream_undo undo;
    stata_retcode rc = stream_undo_alloc(&undo, nobs, nvars, carry);
    if (rc != STATA_OK) return rc;

    size_t first = 0;
    for (; first < nvars; first += batch) {
        size_t count = nvars - first < batch ? nvars - first : batch;
        ctools_rowstage rs;
        rc = ctools_rowstage_load(&rs, all_vars + first, count, str_widths, obs1, nobs);
        if (rc != STATA_OK) break;
        size_t end = nobs;
        for (size_t j = 0; j < count; j++) {
            size_t e = stream_fault_end(all_vars[first + j], nobs);
            if (e < end) end = e;
        }
        rc = ctools_rowstage_store(&rs, order, end, obs1);
        if (rc == STATA_OK && end < nobs) rc = STATA_ERR_STATA_WRITE;
        if (rc != STATA_OK && ctools_rowstage_store(&rs, NULL, nobs, obs1) != STATA_OK)
            undo.failed = 1;
        ctools_rowstage_free(&rs);
        if (rc != STATA_OK) break;
    }
    if (rc != STATA_OK) {
        /* Groups before `first` hold their sorted values in full */
        for (size_t j = 0; j < first; j++)
            stream_undo_add(&undo, (ST_int)all_vars[j],
                            str_widths ? str_widths[all_vars[j] - 1] : 0);
        if (undo.n) {
            stream_undo_invert(&undo, order, nobs);
            stream_undo_walk(&undo, order, obs_map, nobs);
        }
        if (undo.failed) stream_report_undo_failure();
    }
    stream_undo_free(&undo);
    return rc;
}

/* ============================================================================
   Main Entry Point
   ============================================================================ */

stata_retcode csort_stream_sort(
    int *key_var_indices,
    size_t nkeys,
    int *all_var_indices,
    size_t nvars,
    sort_algorithm_t algorithm,
    size_t block_size,
    int vars_per_batch,
    const int *str_widths,
    csort_stream_timings *timings)
{
    for (ST_int v = 1; v <= SF_nvars(); v++) {
        if (SF_var_is_string(v) && SF_var_is_strl(v)) {
            SF_error("csort: strL I/O is unsupported; recast to str2045 when lossless\n");
            return STATA_ERR_UNSUPPORTED_TYPE;
        }
    }

    ctools_filtered_data key_filtered;
    perm_idx_t *obs_map = NULL;
    stata_retcode rc;
    double t_start, t_phase;
    double t_plan = 0.0;
    size_t nobs = 0;
    size_t nvars_nonkey = 0;
    size_t i, j;
    int *nonkey_var_indices = NULL;
    int *nonkey_str_widths = NULL;
    int *local_sort_vars = NULL;
    stream_plan plan;
    stream_undo undo;

    csort_stream_timings local_timings = {0};
    t_start = ctools_timer_seconds();
    memset(&plan, 0, sizeof(plan));
    memset(&undo, 0, sizeof(undo));

    /* ================================================================
       Phase 1: Load only key variables using filtered loading
       ================================================================ */
    t_phase = ctools_timer_seconds();

    ctools_filtered_data_init(&key_filtered);
    rc = ctools_data_load(&key_filtered, key_var_indices, nkeys, 0, 0, 0);

    local_timings.load_keys_time = ctools_timer_seconds() - t_phase;

    if (rc != STATA_OK) {
        goto cleanup;
    }

    /* Get filtered observation count and obs_map */
    nobs = key_filtered.data.nobs;
    obs_map = key_filtered.obs_map;

    if (nobs == 0) {
        /* No observations to sort */
        ctools_filtered_data_free(&key_filtered);
        if (timings) *timings = local_timings;
        return STATA_OK;
    }

    /* Non-key variables: the listed variables that are not keys. They are
       counted, not taken as nvars - nkeys, which a key listed twice (or more
       keys than variables) would make too large or wrap. */
    nonkey_var_indices = (int *)ctools_safe_malloc2(nvars ? nvars : 1, sizeof(int));
    nonkey_str_widths = (int *)ctools_safe_calloc2(nvars ? nvars : 1, sizeof(int));
    if (!nonkey_var_indices || !nonkey_str_widths) {
        rc = STATA_ERR_MEMORY;
        goto cleanup;
    }
    for (i = 0; i < nvars; i++) {
        int is_key = 0;
        for (j = 0; j < nkeys; j++) {
            if (all_var_indices[i] == key_var_indices[j]) {
                is_key = 1;
                break;
            }
        }
        if (!is_key) {
            nonkey_var_indices[nvars_nonkey] = all_var_indices[i];
            /* Map global var index to str_widths: all_var_indices[i] is
               1-based, str_widths is 0-based indexed by variable position */
            if (str_widths) {
                nonkey_str_widths[nvars_nonkey] = str_widths[all_var_indices[i] - 1];
            }
            nvars_nonkey++;
        }
    }

    /* ================================================================
       Phase 2: Sort key variables (compute permutation only)
       ================================================================ */
    t_phase = ctools_timer_seconds();

    local_sort_vars = (int *)malloc(nkeys * sizeof(int));
    if (!local_sort_vars) {
        rc = STATA_ERR_MEMORY;
        goto cleanup;
    }
    for (i = 0; i < nkeys; i++) {
        local_sort_vars[i] = (int)(i + 1);
    }

    /* Call unified sort dispatcher (computes sort_order only) */
    rc = ctools_sort_dispatch(&key_filtered.data, local_sort_vars, nkeys, algorithm);

    local_timings.sort_time = ctools_timer_seconds() - t_phase;

    if (rc != STATA_OK) {
        goto cleanup;
    }

    /* Every column can be staged and the observations are one range: move
       the dataset in groups of staged variables (keys included). */
    if (!key_filtered.was_filtered &&
        ctools_rowstage_supported(all_var_indices, nvars, str_widths, nobs)) {
        t_phase = ctools_timer_seconds();
        perm_idx_t *order = key_filtered.data.sort_order;
        int identity = 1;
        for (i = 0; i < nobs && identity; i++) identity = order[i] == (perm_idx_t)i;
        if (!identity) {
            rc = stream_rowstaged(all_var_indices, nvars, str_widths, order, obs_map,
                                  (size_t)obs_map[0], nobs, vars_per_batch);
        }
        local_timings.stream_nonkeys_time = ctools_timer_seconds() - t_phase;
        goto cleanup;
    }

    /* ================================================================
       Phase 2.5: Invert the permutation before applying it (Phase 3
       resets sort_order). The keys' rollback needs it too.
       ================================================================ */
    t_phase = ctools_timer_seconds();
    rc = stream_plan_inverse(&plan, key_filtered.data.sort_order, nobs);
    t_plan += ctools_timer_seconds() - t_phase;
    if (rc != STATA_OK) {
        goto cleanup;
    }

    /* ================================================================
       Phase 3: Apply permutation to key variables (in C memory)
       ================================================================ */
    t_phase = ctools_timer_seconds();

    rc = ctools_apply_permutation(&key_filtered.data);

    local_timings.permute_keys_time = ctools_timer_seconds() - t_phase;

    if (rc != STATA_OK) {
        goto cleanup;
    }

    /* ================================================================
       Phase 3.5: Allocate every buffer Phase 5 needs. Nothing has been
       written to Stata yet, so a failure up to here leaves the dataset
       untouched; from Phase 4 on only SPI calls remain.
       ================================================================ */
    if (nvars_nonkey > 0 && !plan.is_identity) {
        t_phase = ctools_timer_seconds();
        rc = stream_plan_buffers(&plan, nobs, nonkey_var_indices, nvars_nonkey, obs_map,
                                 vars_per_batch, nonkey_str_widths);
        if (rc == STATA_OK) {
            rc = stream_plan_undo_alloc(&plan, &undo, nobs, key_var_indices, nkeys, str_widths);
        }
        t_plan += ctools_timer_seconds() - t_phase;
        if (rc != STATA_OK) {
            goto cleanup;
        }
    }

    /* ================================================================
       Phase 4: Write sorted key variables back to Stata using obs_map
       ================================================================ */
    t_phase = ctools_timer_seconds();

    /* Store each key variable using obs_map */
    size_t keys_touched = 0;
    for (size_t k = 0; k < nkeys && rc == STATA_OK; k++) {
        size_t end = stream_fault_end(key_var_indices[k], nobs);
        keys_touched = k + 1;
        if (key_filtered.data.vars[k].type == STATA_TYPE_STRING) {
            rc = ctools_store_filtered_str(key_filtered.data.vars[k].data.str,
                                           end, key_var_indices[k], obs_map);
        } else {
            rc = ctools_store_filtered(key_filtered.data.vars[k].data.dbl,
                                       end, key_var_indices[k], obs_map);
        }
        if (rc == STATA_OK && end < nobs) rc = STATA_ERR_STATA_WRITE;
    }

    local_timings.store_keys_time = ctools_timer_seconds() - t_phase;

    if (rc != STATA_OK) {
        /* The sorted keys are still loaded: put back every row of each key
           the store reached (original row j holds sorted value inv[j]). */
        int failed = 0;
        for (size_t k = 0; k < keys_touched; k++) {
            ST_int var = (ST_int)key_var_indices[k];
            const stata_variable *kv = &key_filtered.data.vars[k];
            for (size_t r = 0; r < nobs; r++) {
                size_t src = plan.inv_perm[r];
                if (kv->type == STATA_TYPE_STRING) {
                    char *text = kv->data.str[src];
                    if (SF_sstore(var, (ST_int)obs_map[r], text ? text : (char *)"")) failed = 1;
                } else if (SF_vstore(var, (ST_int)obs_map[r], kv->data.dbl[src])) {
                    failed = 1;
                }
            }
        }
        if (failed) stream_report_undo_failure();
        goto cleanup;
    }

    /* DEBUG: Verify first key is sorted in Stata after store */
    #ifdef CSORT_DEBUG_VERIFY
    {
        double prev_val, curr_val;
        int sorted_ok = 1;
        SF_vdata(key_var_indices[0], (ST_int)obs_map[0], &prev_val);
        for (size_t check_i = 1; check_i < nobs && sorted_ok; check_i++) {
            SF_vdata(key_var_indices[0], (ST_int)obs_map[check_i], &curr_val);
            if (curr_val < prev_val) {
                char msg[256];
                snprintf(msg, sizeof(msg),
                    "csort DEBUG: Key not sorted at row %zu: prev=%.2f, curr=%.2f\n",
                    check_i, prev_val, curr_val);
                SF_display(msg);
                sorted_ok = 0;
            }
            prev_val = curr_val;
        }
        if (sorted_ok) {
            SF_display("csort DEBUG: Keys verified sorted after store\n");
        }
    }
    #endif

    /* Take ownership of obs_map before freeing key_filtered, since
     * ctools_filtered_data_free would free it but we still need it for
     * stream-permuting non-key variables. */
    key_filtered.obs_map = NULL;  /* Prevent free */
    ctools_filtered_data_free(&key_filtered);
    stata_data_init(&key_filtered.data);

    /* ================================================================
       Phase 5: Stream-permute non-key variables
       ================================================================ */
    t_phase = ctools_timer_seconds();

    if (nvars_nonkey > 0) {
        rc = stream_plan_run(&plan, nobs, obs_map, &local_timings);
        if (rc != STATA_OK) {
            /* The keys and the non-key variables already written are in
               sorted order in full; partly written ones were restored. */
            stream_plan_undo(&plan, &undo, nobs, obs_map, key_var_indices, nkeys, str_widths);
            if (plan.undo_failed || undo.failed) stream_report_undo_failure();
        }
    }

    /* Includes planning (inverse permutation and buffers) done before Phase 4 */
    local_timings.stream_nonkeys_time = t_plan + (ctools_timer_seconds() - t_phase);

cleanup:
    stream_undo_free(&undo);
    stream_plan_free(&plan);
    free(local_sort_vars);
    free(nonkey_var_indices);
    free(nonkey_str_widths);
    if (obs_map) ctools_aligned_free(obs_map);  /* We took ownership from key_filtered */
    key_filtered.obs_map = NULL;  /* Prevent double-free by ctools_filtered_data_free */
    ctools_filtered_data_free(&key_filtered);

    local_timings.total_time = ctools_timer_seconds() - t_start;
    local_timings.block_size = block_size ? block_size : CSORT_STREAM_DEFAULT_BLOCK_SIZE;
    local_timings.num_blocks = (nobs + local_timings.block_size - 1) / local_timings.block_size;

    if (timings) {
        *timings = local_timings;
    }

    /* Save timing scalars for Stata */
    SF_scal_save("_csort_stream_time_load_keys", local_timings.load_keys_time);
    SF_scal_save("_csort_stream_time_sort", local_timings.sort_time);
    SF_scal_save("_csort_stream_time_permute_keys", local_timings.permute_keys_time);
    SF_scal_save("_csort_stream_time_store_keys", local_timings.store_keys_time);
    SF_scal_save("_csort_stream_time_stream_nonkeys", local_timings.stream_nonkeys_time);
    /* Detailed breakdown of stream_nonkeys phase */
    SF_scal_save("_csort_stream_time_build_inv", local_timings.stream_build_inv_time);
    SF_scal_save("_csort_stream_time_scatter", local_timings.stream_scatter_time);
    SF_scal_save("_csort_stream_time_writeback", local_timings.stream_writeback_time);
    SF_scal_save("_csort_stream_time_strings", local_timings.stream_string_time);
    SF_scal_save("_csort_stream_n_numeric", (double)local_timings.n_numeric_vars);
    SF_scal_save("_csort_stream_n_string", (double)local_timings.n_string_vars);
    SF_scal_save("_csort_stream_time_total", local_timings.total_time);

    return rc;
}
