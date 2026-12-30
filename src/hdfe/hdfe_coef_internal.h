/*
 * hdfe_coef_internal.h
 *
 * Private interfaces of the coefficient-space projection (hdfe_coef.h)
 * Part of the ctools Stata plugin suite
 *
 * Conventions: levels are 1-based as in FE_Factor; coefficient vectors are
 * 0-based and hold the K columns of a batch interleaved, [level * K + k].
 * Every function is reentrant. Allocations use malloc/calloc/free only (the
 * native harnesses interpose exactly those).
 */

#ifndef CTOOLS_HDFE_COEF_INTERNAL_H
#define CTOOLS_HDFE_COEF_INTERNAL_H

#include <stddef.h>
#include <stdint.h>

#include "hdfe_coef.h"
#include "../ctools_cancel.h"

/* Columns solved in one batch: bounds the interleaved vectors and the
 * kernels' stack arrays. More columns run in successive batches on the same
 * structure. */
#define HDFE_COEF_KMAX 16

/* Private per-chunk buffers of level sums may use this much memory. */
#define HDFE_COEF_BUFFER_BYTES ((size_t)32 << 20)

/* Doubles between the private scratch of two chunks that different threads
 * work on at once: two cache lines. */
#define HDFE_COEF_PAD 16

/* Loops shorter than this many element operations run on one thread. */
#define HDFE_COEF_PARALLEL_MIN 100000

/* A gather by row numbers in no order asks for the entry this many places
 * ahead */
#define HDFE_COEF_PREFETCH 16
#if defined(__GNUC__) || defined(__clang__)
#define HDFE_COEF_PREFETCH_READ(p) __builtin_prefetch((p), 0, 1)
#else
#define HDFE_COEF_PREFETCH_READ(p) ((void)0)
#endif

#if defined(__GNUC__) || defined(__clang__)
#define HDFE_COEF_KERNEL static inline __attribute__((always_inline))
#else
#define HDFE_COEF_KERNEL static inline
#endif

/* Run CALL with KK a compile-time constant equal to K, so that the kernels'
 * loops over the columns of a batch have fixed trip counts. */
#define HDFE_COEF_K_CASE(n, CALL)                                                                  \
    case n:                                                                                        \
    {                                                                                              \
        enum                                                                                       \
        {                                                                                          \
            KK = n                                                                                 \
        };                                                                                         \
        CALL;                                                                                      \
    }                                                                                              \
    break;
#define HDFE_COEF_K_DISPATCH(K, CALL)                                                              \
    switch (K)                                                                                     \
    {                                                                                              \
        HDFE_COEF_K_CASE(1, CALL)                                                                  \
        HDFE_COEF_K_CASE(2, CALL)                                                                  \
        HDFE_COEF_K_CASE(3, CALL)                                                                  \
        HDFE_COEF_K_CASE(4, CALL)                                                                  \
        HDFE_COEF_K_CASE(5, CALL)                                                                  \
        HDFE_COEF_K_CASE(6, CALL)                                                                  \
        HDFE_COEF_K_CASE(7, CALL)                                                                  \
        HDFE_COEF_K_CASE(8, CALL)                                                                  \
        HDFE_COEF_K_CASE(9, CALL)                                                                  \
        HDFE_COEF_K_CASE(10, CALL)                                                                 \
        HDFE_COEF_K_CASE(11, CALL)                                                                 \
        HDFE_COEF_K_CASE(12, CALL)                                                                 \
        HDFE_COEF_K_CASE(13, CALL)                                                                 \
        HDFE_COEF_K_CASE(14, CALL)                                                                 \
        HDFE_COEF_K_CASE(15, CALL)                                                                 \
    default:                                                                                       \
    {                                                                                              \
        enum                                                                                       \
        {                                                                                          \
            KK = HDFE_COEF_KMAX                                                                    \
        };                                                                                         \
        CALL;                                                                                      \
    }                                                                                              \
    break;                                                                                         \
    }

/*
 * y[j] += v * u[j] for j < n, eight entries at a time: up to seven entries
 * past n, though none at or past cap, get the same update. For the rows of
 * a lower triangle whose entries beyond the diagonal are never read: the
 * rows are as short as one entry, and a loop over exactly n of them spends
 * most of a short row in the remainder of its vectorized form. Every entry
 * below n gets the one product and the one sum it would get singly.
 * (y[j] -= v * u[j] is this with -v, to the bit.)
 */
HDFE_COEF_KERNEL void hdfe_coef_row_add(ST_double *RESTRICT y, const ST_double *RESTRICT u,
                                        const ST_double v, const ST_int n, const ST_int cap)
{
    ST_int lim = (n + 7) & ~(ST_int)7;
    if (lim > cap)
        lim = cap;
    ST_int j = 0;
    for (; j + 8 <= lim; j += 8)
    {
        y[j] += v * u[j];
        y[j + 1] += v * u[j + 1];
        y[j + 2] += v * u[j + 2];
        y[j + 3] += v * u[j + 3];
        y[j + 4] += v * u[j + 4];
        y[j + 5] += v * u[j + 5];
        y[j + 6] += v * u[j + 6];
        y[j + 7] += v * u[j + 7];
    }
    for (; j < lim; j++)
        y[j] += v * u[j];
}

/* Vectors that hdfe_coef_rows_add() adds at once */
#define HDFE_COEF_ROW_BATCH 32

/* The entries j..j+KK-1 of hdfe_coef_rows_add() */
#define HDFE_COEF_ROWS_ADD_BLOCK(KK)                                                               \
    {                                                                                              \
        ST_double acc[KK];                                                                         \
        const ST_double *RESTRICT uj = U + j;                                                      \
        for (int c = 0; c < KK; c++)                                                               \
            acc[c] = y[j + c];                                                                     \
        for (int x = 0; x < F; x++)                                                                \
        {                                                                                          \
            const ST_double lx = l[x];                                                             \
            for (int c = 0; c < KK; c++)                                                           \
                acc[c] += lx * uj[(size_t)x * w + c];                                              \
        }                                                                                          \
        for (int c = 0; c < KK; c++)                                                               \
            y[j + c] = acc[c];                                                                     \
        j += KK;                                                                                   \
    }

/*
 * y[j] += sum over x < F of l[x] * U[x * w + j] for j < n, every entry's
 * terms added in the order of x: to the bit what hdfe_coef_row_add(y,
 * U + x * w, l[x], n, cap) gives for x = 0..F-1 in turn. There every vector
 * reads and writes y; here the sums of sixteen entries (or eight) are carried
 * in registers across the vectors, and y is read and written once. As
 * there, entries past n, though none at or past cap, may get the same
 * update.
 */
HDFE_COEF_KERNEL void hdfe_coef_rows_add(ST_double *RESTRICT y, const ST_double *RESTRICT U,
                                         const ST_int w, const ST_double *RESTRICT l, const int F,
                                         const ST_int n, const ST_int cap)
{
    ST_int j = 0;
    while (j < n)
    {
        if (n - j > 8 && cap - j >= 16)
            HDFE_COEF_ROWS_ADD_BLOCK(16)
        else if (cap - j >= 8)
            HDFE_COEF_ROWS_ADD_BLOCK(8)
        else
        {
            /* the last columns of a matrix whose order is no multiple of eight */
            ST_double acc = y[j];
            for (int x = 0; x < F; x++)
                acc += l[x] * U[(size_t)x * w + j];
            y[j++] = acc;
        }
    }
}
#undef HDFE_COEF_ROWS_ADD_BLOCK

/* A kernel compiled once more for AVX2 (no fused multiply-add: every lane's
 * products and sums are the baseline's, and so are the results) and chosen
 * at run time by HDFE_COEF_HAS_AVX2() */
#if (defined(__GNUC__) || defined(__clang__)) && (defined(__x86_64__) || defined(__i386__))
#define HDFE_COEF_AVX2 1
#define HDFE_COEF_AVX2_TARGET __attribute__((target("avx2")))
#define HDFE_COEF_HAS_AVX2() (__builtin_cpu_supports("avx2") != 0)
#else
#define HDFE_COEF_AVX2 0
#endif

/* Phase times on stderr when compiled with -DHDFE_COEF_TRACE (benchmarks/
 * benchmark_hdfe_coef.c); nothing otherwise */
#ifdef HDFE_COEF_TRACE
#include <stdio.h>
#include <time.h>
static inline double hdfe_coef_trace_now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}
#define HDFE_TRACE_T0() double trace_t_ = hdfe_coef_trace_now()
#define HDFE_TRACE(...)                                                                            \
    do                                                                                             \
    {                                                                                              \
        const double trace_now_ = hdfe_coef_trace_now();                                           \
        fprintf(stderr, "  trace %8.4f  ", trace_now_ - trace_t_);                                 \
        fprintf(stderr, __VA_ARGS__);                                                              \
        fputc('\n', stderr);                                                                       \
        trace_t_ = hdfe_coef_trace_now();                                                          \
    } while (0)
#else
#define HDFE_TRACE_T0() ((void)0)
#define HDFE_TRACE(...) ((void)0)
#endif

/* Threads a parallel region opened here would get */
static inline int hdfe_coef_threads(void)
{
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

/* ------------------------------------------------------------------------
 * Rows grouped by one effect
 * ---------------------------------------------------------------------- */

/*
 * rowptr (nlev + 1, owned by the caller afterwards): the rows of level l
 * occupy positions rowptr[l-1] .. rowptr[l]-1 of the grouped order, in their
 * original order. When the rows already arrive grouped in ascending level
 * order, *sorted is 1 and *dest is NULL; otherwise dest[i] (N, owned by the
 * caller) is the grouped position of row i.
 *
 * With second != NULL the same pass checks 1 <= second[i] <= nsecond and
 * sets *increasing when, within every level of an already grouped input, the
 * second effect's levels strictly increase (so no cell repeats).
 *
 * Returns 0, 198 (a level out of range) or 920.
 */
ST_retcode hdfe_coef_group_rows(ST_int N, const ST_int *levels, ST_int nlev, const ST_int *second,
                                ST_int nsecond, ST_int **rowptr, ST_int **dest, int *sorted,
                                int *increasing);

/*
 * Fields of the rows that hdfe_coef_group_move() carries to the grouped
 * order: nint integer columns, optionally one of doubles and the number of
 * the row itself. The destinations are allocated there when the rows have to
 * be moved, and are the caller's to free.
 */
typedef struct
{
    int nint;                                  /* integer columns, 0..HDFE_COEF_MAX_EFFECTS */
    const ST_int *isrc[HDFE_COEF_MAX_EFFECTS]; /* N each */
    const ST_double *dsrc;                     /* N, or NULL */
    int want_order;
    const ST_int *validated_nlev; /* checked upper bound per integer field, or NULL */
    ST_int *idst[HDFE_COEF_MAX_EFFECTS]; /* out: idst[a][position] = isrc[a][row] */
    ST_double *ddst;                     /* out: ddst[position] = dsrc[row] */
    ST_int *order;                       /* out: order[position] = row (want_order) */
} hdfe_coef_fields;

/*
 * hdfe_coef_group_rows() for callers that want the rows' fields in the
 * grouped order rather than the positions: the same rowptr, *sorted and
 * *increasing, and, when the rows do not arrive grouped, F's destinations
 * filled as F.idst[a][dest[i]] = F.isrc[a][i] would with the positions dest
 * of that function (rows grouped: every destination stays NULL).
 *
 * From a few million rows on, the rows are first dealt into ranges of
 * consecutive levels, a few hundred of them, and each range is then put in
 * order by itself, within the cache: a direct scatter by level writes to as
 * many places at once as there are levels, most of them out of the cache.
 *
 * Returns 0, 198 or 920; on failure nothing is allocated.
 */
ST_retcode hdfe_coef_group_move(ST_int N, const ST_int *levels, ST_int nlev, const ST_int *second,
                                ST_int nsecond, hdfe_coef_fields *F, ST_int **rowptr, int *sorted,
                                int *increasing);

/* ------------------------------------------------------------------------
 * Cross-tabulation of two effects: one entry per distinct cell
 * ---------------------------------------------------------------------- */

typedef struct
{
    ST_int nrow, ncol;    /* levels of the row effect and of the column effect */
    ST_int nnz;           /* distinct cells */
    ST_int *rowptr;       /* nrow + 1 */
    const ST_int *col;    /* 1-based level of the column effect of each cell */
    const ST_double *val; /* cell weights; NULL when every cell weighs one */
    ST_int *col_own;      /* storage behind col, NULL when it borrows the level array */
    ST_double *val_own;   /* likewise for val */
    int sorted;           /* the rows arrived grouped by the row effect */
} hdfe_crosstab;

/* Cells of (row_levels, col_levels) with weights w (NULL: counts). The
 * result borrows col_levels and w when the rows arrive grouped by the row
 * effect and no cell repeats: both must outlive it. Returns 0, 198 or 920;
 * C is freed on failure. */
ST_retcode hdfe_crosstab_build(hdfe_crosstab *C, ST_int N, const ST_int *row_levels, ST_int nrow,
                               const ST_int *col_levels, ST_int ncol, const ST_double *w);
void hdfe_crosstab_free(hdfe_crosstab *C);

/* Fixed boundaries (nchunks + 1 entries, owned by the caller) that split
 * rows[0..n) (or 0..n-1 when rows == NULL) into chunks with about equal
 * numbers of cells of rowptr. NULL on allocation failure. */
ST_int *hdfe_coef_chunks(const ST_int *rowptr, const ST_int *rows, ST_int n, int nchunks);

/* ------------------------------------------------------------------------
 * A cross-tabulation kept while the weights change (hdfe_coef_plan)
 *
 * The cells of two effects depend on their levels alone; only the cell
 * weights follow the row weights. hdfe_crossplan_build() finds the cells
 * once and records where every row goes, and hdfe_crossplan_values() then
 * gives, for any row weights, the cross-tabulation hdfe_crosstab_build()
 * would return for them: the same cells in the same order, every cell's
 * weight the sum of its rows' in the same order.
 * ---------------------------------------------------------------------- */

typedef struct
{
    hdfe_crosstab C;   /* a view: its arrays are the ones below or the caller's */
    ST_int N;
    ST_int *grouprow;  /* nrow + 1: the rows of each level of the row effect, grouped */
    ST_int *cellptr;   /* nrow + 1 when cells repeat (then C.rowptr), else NULL */
    ST_int *order;     /* N: the row at each grouped position; NULL: rows arrive grouped */
    ST_int *cell;      /* N: the cell of each grouped position; NULL: one row per cell */
    ST_int *col;       /* storage behind C.col, NULL when it borrows the level array */
    ST_double *val;    /* storage behind C.val, NULL when it borrows the weights */
    ST_int *chunk;     /* nchunk + 1: levels of the row effect, about equal rows each */
    int nchunk;
} hdfe_crossplan;

/* Returns 0, 198 or 920; P is freed on failure. col_levels must outlive P. */
ST_retcode hdfe_crossplan_build(hdfe_crossplan *P, ST_int N, const ST_int *row_levels,
                                ST_int nrow, const ST_int *col_levels, ST_int ncol);
/* Sets P->C.val for the row weights w (N, not NULL; borrowed when the rows
 * arrive grouped and no cell repeats, so w must outlive the use of P->C) */
void hdfe_crossplan_values(hdfe_crossplan *P, const ST_double *w);
void hdfe_crossplan_free(hdfe_crossplan *P);

/* A buffer that grows to the largest size asked of it; contents are not kept */
typedef struct
{
    void *p;
    size_t bytes;
} hdfe_coef_buf;
static inline void *hdfe_coef_buf_get(hdfe_coef_buf *b, size_t bytes)
{
    if (!b->p || bytes > b->bytes)
    {
        free(b->p);
        b->p = malloc(bytes ? bytes : 1);
        b->bytes = b->p ? bytes : 0;
    }
    return b->p;
}
static inline void hdfe_coef_buf_free(hdfe_coef_buf *b)
{
    free(b->p);
    b->p = NULL;
    b->bytes = 0;
}

/* What hdfe_coef_partial_out_plan() keeps between calls: the factors it was
 * built for, and the structure of the two-effect or the multi-effect solver
 * with its release function. */
struct hdfe_coef_plan
{
    ST_int N;
    int G;
    const ST_int *levels[HDFE_COEF_MAX_EFFECTS];
    ST_int nlev[HDFE_COEF_MAX_EFFECTS];
    void *kept;
    void (*kept_free)(void *kept);
    unsigned long long weights_id; /* hdfe_coef_plan_weights_id(); 0: none */
    /* whether the weights range_w numbered range_id span a range
     * hdfe_coef_applies() accepts */
    unsigned long long range_id;
    const ST_double *range_w;
    int range_ok;
    /* three or more effects under weights of any range (hdfe_coef.c): what
     * that path keeps, beside kept and whatever becomes of it. It names the
     * factors it is of itself. */
    void *wide;
    void (*wide_free)(void *wide);
};
/* Records S's factors as the ones plan->kept describes; plan->wide stays */
void hdfe_coef_plan_bind(hdfe_coef_plan *plan, const HDFE_State *S, void *kept,
                         void (*kept_free)(void *kept));

/* ------------------------------------------------------------------------
 * Passes over the data rows
 *
 * B is the eliminated effect; the coefficients of the nk kept effects are
 * stacked, effect h starting at off[h], m = off[nk] in all.
 * ---------------------------------------------------------------------- */

typedef struct
{
    ST_int N, nB, m;
    int nk;
    int sorted;                               /* rows arrive grouped by B */
    const ST_int *lvB;                        /* 1-based level of B of every row */
    const ST_int *lvk[HDFE_COEF_MAX_EFFECTS]; /* 1-based level of each kept effect */
    ST_int off[HDFE_COEF_MAX_EFFECTS + 1];
    const ST_double *w;    /* row weights, NULL when unweighted */
    const ST_double *invB; /* nB: 1 / weighted count of each level */
} hdfe_coef_rows;

/* Chunks of rows that accumulate level sums into private buffers */
#define HDFE_COEF_ROW_CHUNKS 64
#define HDFE_COEF_ROW_CHUNK_ROWS 16384

/* How the accumulating passes run for batches of up to K columns: over
 * fixed chunks of rows, each with a private buffer of level sums, while
 * those buffers fit HDFE_COEF_BUFFER_BYTES; otherwise one column per
 * thread. Either way every sum is added in row order within a chunk (or
 * column) and the chunks are combined in order, so the results do not depend
 * on the thread count. */
typedef struct
{
    int nrc; /* chunks of rows; 0: one column per thread */
    ST_int bound[HDFE_COEF_ROW_CHUNKS + 1];
    int private_b;    /* the level sums of B need a buffer per chunk (rows not grouped) */
    ST_double *tbuf;  /* nrc * nB * K when private_b */
    ST_double *gbuf;  /* nrc * m * K, or (nB + m) * K column-major when nrc == 0 */
    ST_double *ssbuf; /* nrc * 2 * K */
    size_t tbytes, gbytes, ssbytes; /* what the three buffers hold */
} hdfe_coef_rowplan;

/* R is all zeros before its first use. Initializing it again (for another K,
 * on the same rows) keeps the buffers that are large enough; on failure
 * (920) R is freed. */
ST_retcode hdfe_coef_rowplan_init(hdfe_coef_rowplan *R, const hdfe_coef_rows *D, int K);
void hdfe_coef_rowplan_free(hdfe_coef_rowplan *R);

/* For K columns X (column-major, N rows): a0 (nB x K) = level means of B,
 * g (m x K) = Dk' W (x - D_B a0), f0[k] = (x - D_B a0)' W (x - D_B a0) and
 * scale[k] = x' W x. Working on the B-demeaned column keeps level means much
 * larger than the within variation from costing digits. */
void hdfe_coef_rows_rhs(const hdfe_coef_rows *D, const hdfe_coef_rowplan *R, const ST_double *X,
                        int K, ST_double *a0, ST_double *g, ST_double *f0, ST_double *scale);

/* x -= a[level of B] + the coefficients of the row's kept levels */
HDFE_COEF_KERNEL void hdfe_coef_residual_block(const hdfe_coef_rows *D, ST_double *RESTRICT X,
                                               ST_int i0, ST_int i1, const ST_double *RESTRICT a,
                                               const ST_double *RESTRICT beta, const int nk,
                                               const int K)
{
    const ST_int *RESTRICT lvB = D->lvB;
    const size_t N = (size_t)D->N;
    ST_double s[HDFE_COEF_KMAX];
    for (ST_int i = i0; i < i1; i++)
    {
        const ST_double *af = a + (size_t)(lvB[i] - 1) * K;
        for (int k = 0; k < K; k++)
            s[k] = af[k];
        for (int h = 0; h < nk; h++)
        {
            const ST_double *bj = beta + (size_t)(D->off[h] + D->lvk[h][i] - 1) * K;
            for (int k = 0; k < K; k++)
                s[k] += bj[k];
        }
        for (int k = 0; k < K; k++)
            X[(size_t)k * N + i] -= s[k];
    }
}

/* X -= D_B a + Dk beta */
void hdfe_coef_rows_residual(const hdfe_coef_rows *D, ST_double *X, int K, const ST_double *a,
                             const ST_double *beta);

/* ------------------------------------------------------------------------
 * Preconditioned conjugate gradients for several right-hand sides
 * ---------------------------------------------------------------------- */

/* out = A in; both n x K interleaved */
typedef void (*hdfe_coef_apply_fn)(void *ctx, const ST_double *in, ST_double *out);

typedef struct
{
    ST_int n;                 /* unknowns per column */
    int K;                    /* columns */
    hdfe_coef_apply_fn apply; /* out = S in */
    void *apply_ctx;
    hdfe_coef_apply_fn precond; /* out = M^-1 in; NULL: the diagonal minv */
    void *precond_ctx;
    const ST_double *minv; /* n, used when precond == NULL */
    ST_double tolerance;
    ST_int maxiter;
    int warm; /* x holds a starting point; otherwise it is zeroed */
    /* Iterations allowed beyond maxiter while every unfinished column is
     * within HDFE_COEF_NEAR of its stopping rule (a trial run that is about
     * to finish is not cut short) */
    ST_int extend;
    /* Nonzero: the run goes on past maxiter (to maxiter + extend) when every
     * unfinished column's rate over its last HDFE_COEF_RATE_STEPS decreases
     * says it reaches its stopping rule within this many more iterations.
     * Judged at maxiter (and again with review), not at every iteration:
     * a column's decreases stall now and then, and a stall later on would
     * stop a run that was going to finish. */
    int predict;
    /* With predict, when some column is not expected to finish in time:
     * called at maxiter with the most iterations expected for one (HUGE_VAL
     * when its decreases stalled); nonzero stops the run there (to go on
     * with something better), zero lets it go on to maxiter + extend.
     * NULL: the run stops. */
    int (*escalate)(void *ctx, ST_double need);
    void *escalate_ctx;
    /* With predict, nonzero: the columns are judged again the same way this
     * many iterations after maxiter, and then after twice as many more each
     * time (review, 3 review, 7 review, ... after maxiter); escalate is
     * called again whenever some column is not expected to finish in time.
     * A run that looked like finishing and then slowed down, or for which an
     * earlier call found nothing better within its means, gets further
     * chances, at a cost that stays a fraction of the iterations done. */
    ST_int review;
    /* NULL, or apply together with the products the iteration takes next:
     * out = S in and part[blk * K + k] = the sum over the block's levels j,
     * in their order, of in[j,k] * out[j,k], for the blocks of
     * HDFE_COEF_PCG_BLOCK levels (what the iteration would sum itself in a
     * pass of its own over both vectors, to the bit) */
    void (*apply_dot)(void *ctx, const ST_double *in, ST_double *out, ST_double *part);
    /* Optional last step. Compute p' S p directly for the active columns.
     * single >= 0 names the sole active column. Otherwise inactive columns
     * have zero directions and their energies are ignored.
     * Return S p in q only for column keep (if any), zero elsewhere. */
    void (*finish)(void *ctx, const ST_double *p, ST_double *q, ST_double *energy, int single,
                   int keep);
} hdfe_coef_pcg_problem;

/* Steps over which predict measures a column's rate of convergence */
#define HDFE_COEF_RATE_STEPS 8

/* A column is about to converge when its last step's decrease is at most
 * this multiple of what the stopping rule accepts: two orders of magnitude
 * in the error, a dozen steps of an iteration that needs sixty in all. */
#define HDFE_COEF_NEAR 1e4

/* Doubles of scratch hdfe_coef_pcg() needs */
#ifndef HDFE_COEF_PCG_BLOCK
#define HDFE_COEF_PCG_BLOCK 8192
#endif
#define HDFE_COEF_PCG_WORK(n, K)                                                                   \
    ((size_t)4 * (size_t)(n) * (size_t)(K) +                                                       \
     (((size_t)(n) + HDFE_COEF_PCG_BLOCK - 1) / HDFE_COEF_PCG_BLOCK) * (size_t)(K))

/*
 * How the solve of one column of a batch ended. A solve in coefficient
 * space carries rounding relative to the column it starts from, while the
 * tolerance is relative to what is left once the effects are removed. A
 * column that the effects explain almost entirely (level means far larger
 * than the within variation, say) therefore reaches its rounding first
 * (ROUNDING); solving once more from the residuals just written, a much
 * smaller column, recovers the digits. The drivers do that for at most
 * HDFE_COEF_ROUNDS rounds.
 */
/* not finished */
#define HDFE_COEF_COLUMN_ACTIVE 0
/* to the tolerance, or to rounding where no further round can help */
#define HDFE_COEF_COLUMN_CONVERGED 1
/* to rounding; another round would gain digits */
#define HDFE_COEF_COLUMN_ROUNDING 2
#define HDFE_COEF_ROUNDS 3

/*
 * Solves S x = g for the K columns. f0[k] is the residual sum of squares of
 * column k at x = 0, the reference of the stopping rule (hdfe_coef.h), and
 * scale[k] the sum of squares of the column the right-hand side was formed
 * from, the reference of its rounding.
 * state (K) holds one of the values above per column: a column that is not
 * ACTIVE on entry is left as it is (its x too); on return every column
 * that finished has its outcome. work is HDFE_COEF_PCG_WORK(n, K) doubles
 * of scratch. Polls for cancellation once per iteration. Returns 0, 430
 * (maxiter reached with columns still ACTIVE; x holds the last iterate) or
 * 1; *iterations is the largest count over the columns.
 */
ST_retcode hdfe_coef_pcg(const hdfe_coef_pcg_problem *P, const ST_double *g, ST_double *x,
                         const ST_double *f0, const ST_double *scale, ST_double *work,
                         unsigned char *state, ST_int *iterations);

/* The outcome of a direct solve b of S b = g, for each of K columns:
 * weakest is the factor's smallest pivot relative to its diagonal. */
void hdfe_coef_direct_state(ST_int n, int K, const ST_double *g, const ST_double *b,
                            const ST_double *f0, const ST_double *scale, ST_double tolerance,
                            ST_double weakest, unsigned char *state);

/* The contiguous range of columns that covers every ROUNDING column of
 * state[0..K): on return *first is advanced to its start and *count is its
 * length. Returns 0 when there is none. */
int hdfe_coef_refine_span(const unsigned char *state, int K, int *first, int *count);

/* ------------------------------------------------------------------------
 * Dense Cholesky of a positive semidefinite matrix
 * ---------------------------------------------------------------------- */

/*
 * A: row-major n x n, lower triangle read and overwritten with the factor.
 * pin (n, or NULL): rows marked 1 are fixed at zero (the caller's choice of
 * one level per connected component). A row whose pivot falls to rounding
 * level is fixed at zero as well. dead[j] (n) receives 1 for every fixed row.
 * *weakest receives the smallest ratio of a pivot to its row's diagonal
 * before elimination (1 when no row is left free). Returns 0 or 920.
 */
ST_retcode hdfe_coef_chol_factor(ST_double *A, ST_int n, const unsigned char *pin,
                                 unsigned char *dead, ST_double *weakest);

/* Solves L L' x = b in place for K interleaved columns, with fixed rows zero. */
void hdfe_coef_chol_solve(const ST_double *L, ST_int n, const unsigned char *dead, ST_double *x,
                          int K);

/* ------------------------------------------------------------------------
 * Approximate Cholesky factor of a graph Laplacian
 * ---------------------------------------------------------------------- */

typedef struct hdfe_lap hdfe_lap;

/* Factor of the Laplacian with edges (eu[e], ev[e]) of weight ew[e] > 0 on
 * vertices 0..n-1. The edge arrays are scratch (they are rewritten).
 * Deterministic: the sampling uses a fixed seed. NULL when memory runs out,
 * or (max_entries > 0) with *over set: before the factor is made when the
 * merged graph has more than max_entries / 2 edges, or as it is made once it
 * holds more than max_entries entries: graphs of firms in regions or along
 * chains end with 1.2-1.8 entries per edge, well-connected graphs fill in to
 * 3-8, and their factors cost more to make and apply than they save.
 * max_entries is the limit of a factor made by parts, which several threads
 * make and apply (hdfe_coef_lap.c); a graph without parts is factored in
 * turn and held to a quarter of it, or half when it is too small for
 * parts and has few edges to a vertex, and is not started with more than
 * 1 / 1.2 of that in merged edges. */
hdfe_lap *hdfe_lap_factor_limited(ST_int n, ST_int m, ST_int *eu, ST_int *ev, ST_double *ew,
                                  size_t max_entries, int *over);
void hdfe_lap_free(hdfe_lap *L);
/* The entries a factor holds */
size_t hdfe_lap_entries(const hdfe_lap *L);
/* The parts whose columns a solve runs side by side when it may open a team;
 * 0: the factor was made in turn and a solve is one thread's */
int hdfe_lap_parts(const hdfe_lap *L);

/* y = (approximate) pseudo-inverse of the Laplacian times y, in place, for K
 * interleaved columns. One vertex of each component is held at zero. */
void hdfe_lap_solve(const hdfe_lap *L, ST_double *y, int K);

/* The sampling rule of the factorization for a star: writes the len - 1
 * edges that replace the star with leaves cs[].row and weights cs[].val
 * (sorted ascending by weight on return) into eu/ev/ew and returns their
 * number. state is the generator's state. */
typedef struct
{
    ST_int entry;
    ST_int row;
    ST_double val;
} hdfe_lap_leaf;
ST_int hdfe_lap_sample_star(hdfe_lap_leaf *cs, ST_double *cum, ST_int len, uint64_t *state,
                            ST_int *eu, ST_int *ev, ST_double *ew);

/* The generator's state before each of n chunks of stars sampled in turn
 * from the state `first`, when the stars of chunk c have draws[c] edges
 * between them (a star of len leaves draws len - 1 times): state[c] is
 * `first` after draws[0] + ... + draws[c - 1] draws. Chunks sampled side by
 * side from these states give the edges that one thread gives in turn. */
void hdfe_lap_skip_states(uint64_t first, const long long *draws, ST_int n, uint64_t *state);

/* ------------------------------------------------------------------------
 * The system of two effects (hdfe_coef.c): B eliminated, S kept,
 * S = N_S - C' N_B^-1 C applied through the cells of their cross-tabulation
 * ---------------------------------------------------------------------- */

typedef struct
{
    ST_int N, nB, nS;
    const ST_int *lvB, *lvS; /* 1-based levels of every row */
    const ST_double *w;      /* row weights, NULL when unweighted */
    hdfe_crosstab C;         /* rows B, columns S */
    ST_double *invB;         /* nB: 1 / weighted count (0 for an empty level) */
    ST_double *nSw;          /* nS: weighted counts */
    ST_double *dS;           /* nS: nSw less the single-cell rows (fused sweep) */
    ST_double *diag;         /* nS: diagonal of S */
    ST_int nact, nnz_act;    /* rows of B with two or more cells */
    ST_int *act;
    int twopass; /* gather-only sweep through the cells by column */
    int nch;     /* chunks of the fused sweep */
    ST_int *ch_act, *ch_all;
    ST_int *cptr, *crow; /* two-pass: cells grouped by level of S */
    ST_double *cval;
    hdfe_coef_rows D; /* the data rows, for the accumulating passes */
    /* S written out (hdfe_coef.c): the sweep is one gather per stored entry,
     * q[j] = diag[j] p[j] - sum of sval[e] p[scol[e]] over the entries of j */
    int merged;      /* the sweep uses it (twopass is then 0) */
    int svalued;     /* sval was written with the entries (not for a plan's structure) */
    ST_int *sptr;    /* nS + 1 */
    ST_int *scol;    /* 0-based level of S of each entry off the diagonal */
    ST_double *sval; /* minus the entry: c c' / n summed over the rows of B that meet both
                        (products of weights, none negative, added up: no subtraction) */
    ST_double *sdiag; /* nS: the sum of each level's sval in stored order, the diagonal
                         that makes every row of the stored S sum to zero */
    int sdiag_sweep;  /* nonzero: the sweep takes sdiag for the diagonal, not diag (which
                         is count - single - square and cancels when one cell holds nearly
                         all of a level of B); 0 unless a caller sets it */
    ST_int *sblk;    /* nsblk + 1: levels of S, about equal numbers of entries between them */
    int nsblk;
} hc2_system;

typedef struct
{
    const hc2_system *M;
    int K;          /* columns in the batch */
    ST_double *buf; /* fused sweep: nch * nS * K */
    ST_double *tB;  /* two-pass sweep: nB * K */
} hc2_sweep;

typedef struct
{
    const hdfe_lap *L;
    ST_int n;
    int K;
} hc2_lap_ctx;

/* The system of the effects with levels lvB (eliminated; nB levels) and lvS
 * (kept; nS) of the N rows with weights w (NULL: none), ready for hc2_apply():
 * the cells, the level counts and the diagonal of S. allow_twopass: the sweep
 * may gather twice instead of scattering (not for the dense path). The level
 * arrays and w must outlive M. Returns 0, 198 or 920; free with
 * hc2_system_free() either way. */
ST_retcode hc2_system_build_levels(hc2_system *M, ST_int N, const ST_int *lvB, ST_int nB,
                                   const ST_int *lvS, ST_int nS, const ST_double *w,
                                   int allow_twopass);
void hc2_system_free(hc2_system *M);
/* Refresh a reduced system's weights. The plan owns M, *perm and scratch,
 * initially zeroed. Supply the same distinct (B,S) cells in the same order
 * on each call. The level and weight arrays remain owned by the plan. */
ST_retcode hc2_refresh_cells(hc2_system *M, ST_int N, const ST_int *lvB, ST_int nB,
                             const ST_int *lvS, ST_int nS, const ST_double *w, ST_int **perm,
                             hdfe_coef_buf *scratch);
/* Doubles of scratch a hc2_sweep of K columns needs (tB or buf, as M->twopass;
 * K that are not used when S is written out) */
size_t hc2_sweep_doubles(const hc2_system *M, int K);
/* q = S p (both nS x K interleaved); ctx is a hc2_sweep */
void hc2_apply(void *ctx, const ST_double *p, ST_double *q);
/* a = a0 - N_B^-1 C b, in place in a0 (nB x K) */
void hc2_eliminated(const hc2_system *M, int K, ST_double *a0, const ST_double *b);
/* The approximate Cholesky factor of S's graph (see hdfe_coef.c) and its use
 * as a preconditioner; ctx is a hc2_lap_ctx */
hdfe_lap *hc2_laplacian(const hc2_system *M, size_t most, int *oversize);
void hc2_lap_apply(void *ctx, const ST_double *r, ST_double *z);

/* ------------------------------------------------------------------------
 * Three or more effects (hdfe_coef_multi.c)
 * ---------------------------------------------------------------------- */

/* plan: NULL, or the plan to keep the structure in (S has weights then) */
HDFE_SolveResult hdfe_coef_multi_partial_out(const HDFE_State *S, hdfe_coef_plan *plan,
                                             ST_double *data, ST_int N, ST_int K,
                                             hdfe_coef_method method);

/* The same projection in two steps (hdfe_coef_prepare()): what does not read
 * the columns, for K of them, then the columns. NULL with *rc set (1, 198 or
 * 920) when the first step fails. */
void *hdfe_coef_multi_prepare(const HDFE_State *S, ST_int K, hdfe_coef_method method,
                              ST_retcode *rc);
HDFE_SolveResult hdfe_coef_multi_solve(void *prepared, const HDFE_State *S, ST_double *data,
                                       ST_int N, ST_int K);
void hdfe_coef_multi_free(void *prepared);

#endif /* CTOOLS_HDFE_COEF_INTERNAL_H */
