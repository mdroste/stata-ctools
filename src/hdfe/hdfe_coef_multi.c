/*
 * hdfe_coef_multi.c
 *
 * Coefficient-space projection on three or more fixed effects (hdfe_coef.h)
 * Part of the ctools Stata plugin suite
 *
 * B, the effect with the most levels, is eliminated; the coefficients of
 * the other effects are stacked in one vector beta and solve
 *
 *     S beta = Dk' W M_B x,     S = Dk' W M_B Dk.
 *
 * S is applied through the rows grouped by B: within a level of B, every
 * row's sum of coefficients less the level's weighted mean of those sums,
 * scattered back to the row's kept levels. A level of B with one row
 * contributes nothing and is skipped.
 *
 * When the kept effects have few levels in total and S costs less to
 * assemble and factor than an iteration is expected to (hcm_choose), S is
 * assembled and factored. Otherwise conjugate gradients solve for all
 * columns in one sweep, preconditioned by the diagonal of S, as for two
 * effects (hdfe_coef.c; an effect of few levels has its constant filled in,
 * hcm_diag), and are left for that factor when they turn out slow and it
 * costs less than what is left of them (hcm_probe_escalate). The diagonal
 * discounts what B absorbs of every level; the level counts, or the
 * cross-tabulations of the kept effects, do not, and
 * where B absorbs most of a level (workers who rarely change firm) they
 * misjudge it badly: a symmetric block Gauss-Seidel sweep on Dk' W Dk took
 * up to twice the iterations of the diagonal and, on effects crossed at
 * random, moved more data per iteration than the sweep over the rows
 * (benchmarks/benchmark_hdfe_coef.c). Where the diagonal is slow (kept
 * effects poorly connected through B), the iteration goes on with an
 * approximate Cholesky factor of each large kept effect's block of S, the
 * preconditioner of two effects applied effect by effect (see "The block
 * preconditioner" below).
 *
 * The sweep over the rows reads the levels in the order of B and adds into
 * the kept levels in no order. A thread's additions go to a private copy of
 * the kept levels' sums, chunk by chunk, and the copies are added up in
 * chunk order. An effect with many levels (HCM_BIN_LEVELS; half as many
 * when its levels change from row to row within a level of B,
 * HCM_BIN_SCATTERED) would make those copies large: every addition then
 * misses the cache and the copies have to be cleared and added up at every
 * sweep. Its terms are written instead
 * to bins, one per block of consecutive levels and chunk,
 * in the order of the rows; each block is then added up by one thread from
 * its bins in chunk order (propagation blocking), the additions within the
 * cache. Where every term lands is fixed by the levels, so the plan of the
 * bins is made once and the sums do not depend on the thread count.
 *
 * When no kept effect is binned and the kept effects have at most 65,536
 * levels in all, the sweep reads a row's kept levels as 16-bit cells of cell
 * tables, kept side by side for the row: a table is one effect's levels, or
 * the combinations of the levels of several effects with few (group by
 * year). The coefficients are laid out by cell before a sweep and the cells'
 * sums added up by level after it, so a row reads and adds to one entry for
 * all the effects of a table, and the unknowns stay the effects'
 * coefficients.
 */

#include "hdfe_coef_internal.h"

/* As HDFE_COEF_DENSE_MAX in hdfe_coef.c; the budget of the dense path, see
 * hcm_choose() */
#define HDFE_COEF_MULTI_DENSE_MAX 1000
#ifndef HDFE_COEF_MULTI_DENSE_SWEEPS
#define HDFE_COEF_MULTI_DENSE_SWEEPS 3.5
#endif
#ifndef HDFE_COEF_MULTI_SWEEP_FIXED
#define HDFE_COEF_MULTI_SWEEP_FIXED 3.0
#endif
#ifndef HCM_DENSE_NEAR_LEVELS
#define HCM_DENSE_NEAR_LEVELS 256
#endif
#ifndef HCM_DENSE_FAR
#define HCM_DENSE_FAR 8.0
#endif
/* Chunks that the dense path's passes over ungrouped rows need to be worth
 * it (hcm_setup) */
#ifndef HCM_ROWS_RHS_CHUNKS
#define HCM_ROWS_RHS_CHUNKS 16
#endif
/* Values a chunk keeps of the rows of a level of B between the two loops of
 * the sweep (the rows' sums of coefficients, or the columns' values); the
 * rows of a level with more are read twice */
#ifndef HCM_KEEP_VALUES
#define HCM_KEEP_VALUES 8192
#endif
#define HDFE_COEF_MULTI_CHUNKS 32
#define HDFE_COEF_MULTI_CHUNK_ROWS 16384
/* Chunks of the sweep at most. Threads take them in turn, so the sweep ends
 * within one chunk's time of the moment the rows run out, and where cores
 * differ in speed that chunk is a slow core's: many more chunks than threads
 * keep it short. HDFE_COEF_MULTI_CHUNKS are doubled only while what every
 * chunk has of its own (the private sums, and the scratch for the rows of a
 * level of B) stays small beside the rows. */
#ifndef HCM_SWEEP_CHUNKS
#define HCM_SWEEP_CHUNKS 128
#endif
/* Kept effects with at least this many levels go to bins */
#ifndef HCM_BIN_LEVELS
#define HCM_BIN_LEVELS ((ST_int)1 << 17)
#endif
/* And so do those with at least this many that are scattered: the rows of a
 * level of B have, more often than not, a level each (a teacher by year
 * within a student, a county by year within a worker), so every addition
 * goes to another entry of the private sums and, from a megabyte or so of
 * them per chunk, misses the cache. An effect that stays with the level of B
 * (a worker's firm) adds to the entry it has just used and is as fast
 * without bins until it has twice as many levels. Three columns, 12
 * threads, benchmarks/benchmark_hdfe_coef.c with BENCH_SCRAMBLE=2, seconds
 * without and with bins: students with teacher by year, grade and year
 * (s_cgy) at 2,000,000 rows (129,687 levels) 0.083 and 0.056, at 1,500,000
 * (97,291) 0.055 and 0.043, at 1,000,000 (64,844) 0.030 and 0.030, at
 * 500,000 (32,407) 0.019 and 0.021; with a school and a neighbourhood as
 * well (s_chgyn) 0.165 and 0.104, 0.121 and 0.085, 0.071 and 0.054, 0.033
 * and 0.035. Workers with a firm of 97,460 levels, year and occupation
 * (p_yo, BENCH_FIRMS=20, 2,000,000 rows) 0.133 and 0.141; with a firm of
 * 100,000, year and 1,000 groups at 10,000,000 rows (p_yg, BENCH_FIRMS=100)
 * 0.47 and 0.61. */
#ifndef HCM_BIN_SCATTERED
#define HCM_BIN_SCATTERED ((ST_int)1 << 16)
#endif
/* The rows read to tell (hcm_scattered), about */
#define HCM_SCATTER_ROWS ((ST_int)1 << 17)
/* Levels per block of a binned effect: 2^13 levels of 16 columns are a
 * megabyte, within the second-level cache */
#define HCM_BIN_SHIFT 13
#define HCM_STREAM_SHIFT 12
#define HCM_STREAM_ROWS 16
#define HCM_STREAM_BINS 32
#define HCM_GATHER_ROWS 512
#define HCM_GATHER_AHEAD 64
#if defined(__APPLE__) && defined(__aarch64__) && defined(__clang__)
#define HCM_STREAM_STORES 1
#else
#define HCM_STREAM_STORES 0
#endif
/* The bins of a batch of columns may take this much memory, or as much as
 * eight bytes per row and column for four columns when that is more; more
 * columns run in further batches */
#define HCM_BIN_BYTES ((size_t)1 << 30)
/* The effects that are not binned have at most this many levels in all;
 * beyond it the largest of them are binned as well (a chunk's private sums
 * of 2^18 levels and three columns are 6 MB, about what one core's share of
 * the last-level cache holds) */
#define HCM_SMALL_LEVELS ((ST_int)1 << 18)
/* The sweep reads the rows' levels through cell tables when no kept effect
 * is binned and the tables have at most this many cells in all: a row's cell
 * of a table is then 16 bits, kept beside its cells of the others */
#ifndef HCM_CELL_LEVELS
#define HCM_CELL_LEVELS 65536
#endif
/* Effects with few levels share a cell table, whose cells are the
 * combinations of their levels, at most this many: a row then reads and adds
 * to one entry for all of them. The tables have to stay in the first-level
 * cache for that to pay: the kept effects have at most as many levels in
 * all, or those with more are read in runs (hcm_in_runs()). With a random
 * group of 40,000 levels a shared table of 1,000 cells kept losing its place
 * there, and the sweep took 46% longer than with a table per effect; beside
 * the firm of a worker's rows, sharing gained 31% (benchmarks/
 * benchmark_hdfe_coef.c, u5 and wfygg at 10M rows). */
#ifndef HCM_FUSE_CELLS
#define HCM_FUSE_CELLS 4096
#endif
/* Integers between the bins' cursors of two chunks: every row of a chunk
 * moves one of its cursors, and a line shared with the next chunk's would
 * pass between two threads all the time */
#define HCM_CURSOR_PAD 64
/* Rows ahead whose entries of the effects with more than HCM_PREFETCH_BYTES
 * of coefficients are fetched early */
#define HCM_PREFETCH 16
#define HCM_PREFETCH_BYTES ((size_t)256 << 10)
#if defined(__GNUC__) || defined(__clang__)
#define HCM_PREFETCH_WRITE(p) __builtin_prefetch((p), 1, 3)
#else
#define HCM_PREFETCH_WRITE(p) ((void)0)
#endif
/* Rows of a level of B whose levels are told apart by comparison (more are
 * sorted) when the diagonal of S is formed */
#define HCM_DISTINCT_SCAN 32
/* Beyond that, a kept effect's levels within a level of B are told apart
 * through a table of the effect's levels, one per thread: the rows' weights
 * are added into it, and the first row of every level takes the sum and
 * leaves zero. The tables of an effect may take this much memory, or
 * that of one column of the data when that is more; an effect with more
 * levels has its rows sorted instead. */
#define HCM_TABLE_BYTES ((size_t)32 << 20)
/* Effects with at most this many levels get the diagonal of their block with
 * its constant filled in (hcm_diag); a level of a larger effect holds too
 * small a share of the weight for it to matter */
#ifndef HCM_FILL_LEVELS
#define HCM_FILL_LEVELS 4096
#endif
/* As HDFE_COEF_PIVOT_TOL in hdfe_coef_core.c: the rank deficiency of S is
 * found by the factorization here */

typedef struct
{
    hdfe_coef_rows D; /* the data rows */
    int nk;
    ST_int m;
    ST_int nlev[HDFE_COEF_MAX_EFFECTS];
    ST_int *rowptr;                          /* nB + 1: rows grouped by B */
    const ST_int *gk[HDFE_COEF_MAX_EFFECTS]; /* kept levels in grouped order */
    ST_int *gk_own[HDFE_COEF_MAX_EFFECTS];   /* storage unless the rows arrive grouped */
    const ST_double *gw;                     /* weights in grouped order, NULL: one */
    ST_double *gw_own;
    ST_double *invB;      /* nB */
    ST_int nact, nnz_act; /* levels of B with two or more rows */
    ST_double rows2;      /* the sum of their squared numbers of rows */
    ST_int *act;
    int nch;
    ST_int *ch_act;
    const ST_int *order; /* N: the row at each grouped position, NULL: grouped */
    ST_int *order_own;
    ST_double *minv; /* m: 1 / the diagonal of S, 0 where S has none */
    /* The sweep's layout (hcm_bins_build): binned effects, and the private
     * sums of the others, effect h's from soff[h] on (msmall in all) */
    int bins_ready;
    int bin_shift; /* log2 of the number of levels per block, shared by all sweeps */
    int nbig;
    int big[HDFE_COEF_MAX_EFFECTS];  /* binned effect of each kept one, -1: none */
    int bigh[HDFE_COEF_MAX_EFFECTS]; /* kept effect of each binned one */
    ST_int soff[HDFE_COEF_MAX_EFFECTS];
    ST_int msmall;
    /* Cell tables (hcm_cells_build), when no kept effect is binned and the
     * tables' cells are at most HCM_CELL_LEVELS in all (msweep): a row
     * reaches its kept levels through 16-bit cells. Effects with few levels
     * share a table, its cells the combinations of their levels (the last
     * effect's level moving fastest); any other has a table of its own, its
     * cells the effect's levels. The cells of all tables are numbered on
     * end, table t's from ctoff[t]: a chunk's private sums of a sweep are
     * then the cells'. Otherwise there is no table (nct is 0, as before the
     * layout is made): every effect is read by its levels, and a sweep's
     * private sums are the diagonal's, the unbinned effects' levels (soff,
     * msmall = msweep). */
    int nct;
    int ctn[HDFE_COEF_MAX_EFFECTS];                        /* effects of each table */
    int cth[HDFE_COEF_MAX_EFFECTS][HDFE_COEF_MAX_EFFECTS]; /* which, ascending */
    ST_int ctcells[HDFE_COEF_MAX_EFFECTS];
    ST_int ctoff[HDFE_COEF_MAX_EFFECTS];
    uint16_t *code; /* N * nct: every row's cell of each table, in grouped order */
    ST_int msweep;
    ST_int nblk[HDFE_COEF_MAX_EFFECTS];  /* blocks of each binned effect */
    ST_int *seg[HDFE_COEF_MAX_EFFECTS];  /* nblk * nch + 1: bins, block-major */
    uint16_t *lvl[HDFE_COEF_MAX_EFFECTS]; /* nnz_act: level within its block, by bin */
    ST_int ncur;                          /* sum of nblk: cursors per chunk */
    ST_int curoff[HDFE_COEF_MAX_EFFECTS]; /* first cursor of each binned effect */
    int ench;                             /* chunks of the sweep */
    ST_int *ch_eng;                       /* ench + 1, over act */
    ST_int maxrows;                       /* rows of the largest level of B */
    /* hcm_dense_pairs_within(): the count (pairs_known), or as far as one got */
    int pairs_known;
    ST_double pairs, pairs_floor;
} hcm_system;

static void hcm_system_free(hcm_system *M)
{
    free(M->rowptr);
    free(M->gw_own);
    free(M->invB);
    free(M->act);
    free(M->ch_act);
    free(M->order_own);
    free(M->minv);
    free(M->ch_eng);
    free(M->code);
    for (int a = 0; a < HDFE_COEF_MAX_EFFECTS; a++)
    {
        free(M->gk_own[a]);
        free(M->seg[a]);
        free(M->lvl[a]);
    }
}

/* The effect that is eliminated (the one with the most levels) and the
 * layout of the others' coefficients */
static ST_retcode hcm_system_open(hcm_system *M, const HDFE_State *S)
{
    memset(M, 0, sizeof(*M));
    const ST_int N = S->N;
    const int G = (int)S->G;
    int b = 0;
    for (int g = 1; g < G; g++)
    {
        if (S->factors[g].num_levels > S->factors[b].num_levels)
            b = g;
    }
    hdfe_coef_rows *D = &M->D;
    D->N = N;
    D->nB = S->factors[b].num_levels;
    D->lvB = S->factors[b].levels;
    D->w = S->weights;
    int nk = 0;
    ST_int m = 0;
    for (int g = 0; g < G; g++)
    {
        if (g == b)
            continue;
        D->lvk[nk] = S->factors[g].levels;
        D->off[nk] = m;
        M->nlev[nk] = S->factors[g].num_levels;
        if (M->nlev[nk] > 2147483647 - m)
            return 920;
        m += M->nlev[nk];
        nk++;
    }
    D->off[nk] = m;
    D->nk = nk;
    D->m = m;
    M->nk = nk;
    M->m = m;
    return 0;
}

/* The rows grouped by B (M->rowptr, D->sorted) after a check of the kept
 * levels. Unless the rows arrive grouped, the kept levels of every row are
 * moved to the grouped order (M->gk_own), and with them what the caller set
 * in F: the weights (F->dsrc) or the rows' numbers (F->want_order), which
 * come back in F->ddst and F->order, the caller's to free. */
static ST_retcode hcm_system_group(hcm_system *M, hdfe_coef_fields *F)
{
    hdfe_coef_rows *D = &M->D;
    const ST_int N = D->N;
    const int nk = M->nk;
    const int par = N > HDFE_COEF_PARALLEL_MIN;
    int sorted = 0;
    F->nint = nk;
    for (int h = 0; h < nk; h++)
        F->isrc[h] = D->lvk[h];
    int bad = 0;
    /* Check all kept effects with one team, even for short columns. */
    const int blocks = (N - 1) / 16384 + 1;
#pragma omp parallel for schedule(dynamic, 1) reduction(| : bad) if (par)
    for (int b = 0; b < nk * blocks; b++)
    {
        const int h = b / blocks;
        const ST_int *RESTRICT lv = D->lvk[h];
        const ST_int most = M->nlev[h];
        const ST_int lo = (b % blocks) * 16384;
        const ST_int hi = N - lo > 16384 ? lo + 16384 : N;
        for (ST_int i = lo; i < hi; i++)
            bad |= (lv[i] < 1) | (lv[i] > most);
    }
    if (bad)
        return 198;
    F->validated_nlev = M->nlev;
    ST_retcode rc = hdfe_coef_group_move(N, D->lvB, D->nB, NULL, 0, F, &M->rowptr, &sorted, NULL);
    if (rc)
        return rc;
    D->sorted = sorted;
    for (int h = 0; h < nk; h++)
    {
        M->gk_own[h] = F->idst[h];
        M->gk[h] = sorted ? D->lvk[h] : M->gk_own[h];
    }
    return 0;
}

/* The storage of the level counts */
static ST_retcode hcm_system_alloc(hcm_system *M)
{
    M->invB = (ST_double *)malloc((size_t)M->D.nB * sizeof(ST_double));
    M->act = (ST_int *)malloc((size_t)M->D.nB * sizeof(ST_int));
    if (!M->invB || !M->act)
        return 920;
    M->D.invB = M->invB;
    return 0;
}

/* The inverse weighted counts of B, from the weights in grouped order
 * (M->gw) */
static void hcm_system_counts(hcm_system *M)
{
    const ST_int nB = M->D.nB;
    const int par = M->D.N > HDFE_COEF_PARALLEL_MIN;
    const ST_int *rowptr = M->rowptr;
    const ST_double *gw = M->gw;
    ST_double *invB = M->invB;
#pragma omp parallel for schedule(static) if (par)
    for (ST_int f = 0; f < nB; f++)
    {
        ST_double total = 0.0;
        if (gw)
        {
            for (ST_int e = rowptr[f]; e < rowptr[f + 1]; e++)
                total += gw[e];
        }
        else
            total = (ST_double)(rowptr[f + 1] - rowptr[f]);
        invB[f] = total > 0.0 ? 1.0 / total : 0.0;
    }
}

/* The levels of B that link rows, and the chunks of the sweep */
static ST_retcode hcm_system_sweeps(hcm_system *M)
{
    const ST_int nB = M->D.nB, m = M->m;
    const int nk = M->nk;
    const ST_int *rowptr = M->rowptr;
    ST_int nact = 0, nnz_act = 0, maxrows = 0;
    ST_double rows2 = 0.0;
    /* With singletons dropped and levels remapped, the active list is
     * usually the identity. Build it in parallel on large panels. The
     * sum of squares fits in N^2. Require exact conversion to preserve
     * the serial cost estimate used to choose the solver. */
    if (nB > HDFE_COEF_PARALLEL_MIN)
    {
        ST_int minrows = M->D.N;
        long long squared = 0;
#pragma omp parallel for schedule(static) reduction(min : minrows) reduction(max : maxrows)       \
    reduction(+ : squared)
        for (ST_int f = 0; f < nB; f++)
        {
            const ST_int rows = rowptr[f + 1] - rowptr[f];
            M->act[f] = f;
            if (rows < minrows)
                minrows = rows;
            if (rows > maxrows)
                maxrows = rows;
            squared += (long long)rows * rows;
        }
        if (minrows >= 2 && squared <= (1LL << 53))
        {
            nact = nB;
            nnz_act = M->D.N;
            rows2 = (ST_double)squared;
        }
    }
    if (!nact)
    {
        maxrows = 0;
        for (ST_int f = 0; f < nB; f++)
        {
            const ST_int rows = rowptr[f + 1] - rowptr[f];
            if (rows >= 2)
            {
                M->act[nact++] = f;
                nnz_act += rows;
                rows2 += (ST_double)rows * (ST_double)rows;
                if (rows > maxrows)
                    maxrows = rows;
            }
        }
    }
    M->maxrows = maxrows;
    M->nact = nact;
    M->nnz_act = nnz_act;
    M->rows2 = rows2;
    int nch = nnz_act / HDFE_COEF_MULTI_CHUNK_ROWS;
    if (nch > HDFE_COEF_MULTI_CHUNKS)
        nch = HDFE_COEF_MULTI_CHUNKS;
    if (nch < 1)
        nch = 1;
    while (nch > 1 && (long long)m * nch * 2 > (long long)nnz_act * nk)
        nch /= 2;
    M->nch = nch;
    M->ch_act = hdfe_coef_chunks(rowptr, nact == nB ? NULL : M->act, nact, nch);
    return M->ch_act ? 0 : 920;
}

/* ========================================================================
 * The sweep over the rows: its layout
 * ======================================================================== */

/* A row of a level of B and its level of one kept effect, for sorting */
typedef struct
{
    ST_int level, at;
} hcm_pair;

static int hcm_pair_cmp(const void *a, const void *b)
{
    const hcm_pair *x = (const hcm_pair *)a, *y = (const hcm_pair *)b;
    if (x->level != y->level)
        return x->level < y->level ? -1 : 1;
    return (x->at > y->at) - (x->at < y->at);
}

/* The scratch of a sweep: private sums, bins, cursors, and for the
 * diagonal a place to tell the levels of a level of B apart. width is the
 * most columns (or, for the diagonal, values) a row's term may have. */
typedef struct
{
    const hcm_system *M;
    int K;
    /* Nonzero step selects two groups of chunks. The offsets translate
     * each block's full positions into this group's scratch storage. */
    int step, lo, hi;
    int scattered; /* use windows for scattered rows in a two-wave solve */
    ST_int bias[256];
    ST_double *buf;                         /* ench * stride: the chunks' private sums */
    ST_double *bins[HDFE_COEF_MAX_EFFECTS]; /* nnz_act * width each, or one group of chunks */
    ST_int *cur;                            /* ench * cstride */
    size_t cstride;
    hcm_pair *pairs;                        /* ench * maxrows when maxrows > HCM_DISTINCT_SCAN */
    ST_double *du;                          /* ench * hcm_du_stride() */
    size_t stride;                          /* of buf, per chunk */
    ST_double *keep;                        /* ench * kstride: grouped rows between two loops */
    size_t kstride;
    ST_int keep_values;                     /* values a chunk's part of keep holds */
    ST_double *cells;                       /* msweep * width: the cell tables, all chunks' */
    /* For the K columns of the sweeps to come (hcm_sweep_columns): a bit for
     * every cell table, or without tables effect, whose entries are fetched
     * ahead */
    unsigned ahead;
    /* The diagonal's tables (HCM_TABLE_BYTES): ntab of tstride doubles, all
     * zero between two levels of B, for the effects of at most tab_levels
     * levels. ntab 0: none. */
    ST_double *tab;
    int ntab;
    size_t tstride;
    ST_int tab_levels;
} hcm_sweep;

static size_t hcm_du_stride(const hcm_system *M)
{
    const size_t rows = (size_t)M->maxrows > HCM_DISTINCT_SCAN ? (size_t)M->maxrows
                                                                : (size_t)HCM_DISTINCT_SCAN;
    return 2 * rows + HDFE_COEF_PAD;
}

/* The ways of dealing effects into shared cell tables, tried in turn */
typedef struct
{
    const ST_int *nlev;
    int ncand, cand[HDFE_COEF_MAX_EFFECTS]; /* the effects that may share a table */
    int table[HDFE_COEF_MAX_EFFECTS];       /* of each, in this way */
    ST_int cells[HDFE_COEF_MAX_EFFECTS];    /* of each table, so far */
    int best_tables, best[HDFE_COEF_MAX_EFFECTS];
    long long best_cells;
} hcm_share_ways;

/* Candidate `at` in each of the n tables so far that has room for it, or in
 * a new one; with every candidate placed, the way with the fewest tables,
 * then the fewest cells, is kept (877 ways of seven effects at most) */
static void hcm_share_search(hcm_share_ways *T, int at, int n)
{
    if (at == T->ncand)
    {
        long long total = 0;
        for (int g = 0; g < n; g++)
            total += T->cells[g];
        if (T->best_tables < 0 || n < T->best_tables ||
            (n == T->best_tables && total < T->best_cells))
        {
            T->best_tables = n;
            T->best_cells = total;
            memcpy(T->best, T->table, sizeof(T->best));
        }
        return;
    }
    const ST_int levels = T->nlev[T->cand[at]];
    for (int g = 0; g <= n; g++)
    {
        const ST_int before = g < n ? T->cells[g] : 1;
        if ((long long)before * levels > HCM_FUSE_CELLS)
            continue;
        T->cells[g] = before * levels;
        T->table[at] = g;
        hcm_share_search(T, at + 1, g < n ? n : n + 1);
        T->cells[g] = before;
    }
}

/* Whether kept effect h is read in runs: at least half of the rows, in the
 * order of B, have the level of the row before */
static int hcm_in_runs(const hcm_system *M, int h)
{
    const ST_int N = M->D.N;
    const ST_int *RESTRICT gk = M->gk[h];
    long long same = 0;
#pragma omp parallel for schedule(static) reduction(+ : same) if (N > HDFE_COEF_PARALLEL_MIN)
    for (ST_int e = 1; e < N; e++)
        same += gk[e] == gk[e - 1];
    return 2 * same >= (long long)N;
}

/* The cell tables (M->big and M->msmall are set), every row's cell of each,
 * and the layout of a sweep's private sums */
static ST_retcode hcm_cells_build(hcm_system *M)
{
    const int nk = M->nk;
    const ST_int N = M->D.N;
    hcm_share_ways T;
    int way[HDFE_COEF_MAX_EFFECTS], placed[HDFE_COEF_MAX_EFFECTS] = {0};
    int every = 1;
    memset(&T, 0, sizeof(T));
    T.nlev = M->nlev;
    T.best_tables = -1;
    for (int h = 0; h < nk; h++)
    {
        way[h] = -1;
        if (M->big[h] >= 0 || M->nlev[h] > HCM_CELL_LEVELS)
            every = 0;
        else if (M->nlev[h] <= HCM_FUSE_CELLS / 2)
            T.cand[T.ncand++] = h;
    }
    M->nct = 0;
    M->msweep = M->msmall;
    if (!every)
        return 0;
    /* shared tables: see HCM_FUSE_CELLS */
    int share = T.ncand > 1;
    for (int h = 0; h < nk && share && M->msmall > HCM_FUSE_CELLS; h++)
    {
        if (M->nlev[h] > HCM_FUSE_CELLS / 2)
            share = hcm_in_runs(M, h);
    }
    if (share)
    {
        hcm_share_search(&T, 0, 0);
        for (int x = 0; x < T.ncand; x++)
            way[T.cand[x]] = T.best[x];
    }
    int nct = 0;
    long long at = 0;
    for (int h = 0; h < nk; h++)
    {
        if (placed[h])
            continue;
        /* a table of h and of the later effects dealt with it */
        int n = 0;
        ST_int cells = 1;
        for (int h2 = h; h2 < nk; h2++)
        {
            if (h2 != h && (way[h] < 0 || way[h2] != way[h]))
                continue;
            placed[h2] = 1;
            M->cth[nct][n++] = h2;
            cells *= M->nlev[h2];
        }
        M->ctn[nct] = n;
        M->ctcells[nct] = cells;
        M->ctoff[nct] = (ST_int)at;
        at += cells;
        nct++;
    }
    if (at > HCM_CELL_LEVELS)
        return 0;
    M->nct = nct;
    M->msweep = (ST_int)at;
    M->code = (uint16_t *)malloc((size_t)N * (size_t)nct * sizeof(uint16_t));
    if (!M->code)
        return 920;
    /* a block of rows at a time, table by table within it */
    const ST_int nblk = (N - 1) / 16384 + 1;
#pragma omp parallel for schedule(dynamic, 1) if (N > HDFE_COEF_PARALLEL_MIN)
    for (ST_int blk = 0; blk < nblk; blk++)
    {
        const ST_int e0 = blk * 16384, n = N - e0 > 16384 ? 16384 : N - e0;
        for (int t = 0; t < nct; t++)
        {
            const int *th = M->cth[t];
            const int members = M->ctn[t];
            const ST_int *RESTRICT g0 = M->gk[th[0]] + e0;
            const ST_int first = M->ctoff[t];
            uint16_t *RESTRICT out = M->code + (size_t)e0 * nct + t;
            if (members == 1)
            {
                for (ST_int j = 0; j < n; j++)
                    out[(size_t)j * nct] = (uint16_t)(first + g0[j] - 1);
                continue;
            }
            const ST_int *RESTRICT g1 = M->gk[th[1]] + e0;
            const ST_int n1 = M->nlev[th[1]];
            for (ST_int j = 0; j < n; j++)
            {
                ST_int cell = (g0[j] - 1) * n1 + g1[j] - 1;
                for (int i = 2; i < members; i++)
                    cell = cell * M->nlev[th[i]] + M->gk[th[i]][e0 + j] - 1;
                out[(size_t)j * nct] = (uint16_t)(first + cell);
            }
        }
    }
    return 0;
}

/* Whether kept effect h is scattered: of the rows of a level of B, more
 * than half bring a level of the effect that the level of B has not had.
 * Counted exactly over one level of B in every few, about HCM_SCATTER_ROWS
 * rows in all, so the answer depends on the levels alone. */
static ST_retcode hcm_scattered(const hcm_system *M, int h, int *scattered)
{
    const ST_int *RESTRICT gk = M->gk[h];
    const ST_int *RESTRICT rowptr = M->rowptr;
    const ST_int nact = M->nact;
    *scattered = 0;
    if (nact < 1)
        return 0;
    /* seen[l]: the last level of B read (plus one) that had level l */
    ST_int *seen = (ST_int *)calloc((size_t)M->nlev[h], sizeof(ST_int));
    if (!seen)
        return 920;
    const ST_int mean = M->nnz_act / nact + 1;
    const ST_int want = HCM_SCATTER_ROWS / mean + 64;
    const ST_int step = nact / want + 1;
    long long rows = 0, fresh = 0;
    for (ST_int a = 0; a < nact; a += step)
    {
        const ST_int b = M->act[a];
        for (ST_int e = rowptr[b]; e < rowptr[b + 1]; e++)
        {
            const ST_int l = gk[e] - 1;
            fresh += seen[l] != a + 1;
            seen[l] = a + 1;
        }
        rows += rowptr[b + 1] - rowptr[b];
    }
    free(seen);
    *scattered = 2 * fresh > rows;
    return 0;
}

/* One binned effect, with the short groups and private sums that fit
 * hcm_apply_binned. Only unweighted sweeps can also split the bins. */
static int hcm_bin_shape(const hcm_system *M)
{
    return M->nbig == 1 && M->big[0] == 0 && M->maxrows <= 64 &&
           M->nk >= 2 && M->nk <= 4 && M->msmall <= 4096;
}

static int hcm_wave_shape(const hcm_system *M)
{
    return !M->gw && hcm_bin_shape(M);
}

/* Which kept effects are binned, the cell tables when none is, the chunks
 * of the sweep, and the plan of the bins: the bin of every row's term (block
 * by block, chunks in order within a block, rows in order within a chunk)
 * and its level within the block. A reusable plan keeps the default block
 * size across changes of weights and column count. */
static ST_retcode hcm_bins_build(hcm_system *M, int split_six)
{
    if (M->bins_ready)
        return 0;
    const int nk = M->nk;
    const ST_int *rowptr = M->rowptr;
    const ST_int nnz = M->nnz_act;
    int nch = nnz / HDFE_COEF_MULTI_CHUNK_ROWS;
    const int row_limit = nch;
    if (nch > HDFE_COEF_MULTI_CHUNKS)
        nch = HDFE_COEF_MULTI_CHUNKS;
    if (nch < 1)
        nch = 1;
    /* Binned: the effects with HCM_BIN_LEVELS levels or more, the scattered
     * ones with HCM_BIN_SCATTERED or more and, the largest first, as many
     * others as bring the rest within HCM_SMALL_LEVELS */
    ST_int msmall = M->m;
    int looked[HDFE_COEF_MAX_EFFECTS] = {0};
    M->nbig = 0;
    for (int h = 0; h < nk; h++)
        M->big[h] = -1;
    for (int round = 0; round < nk; round++)
    {
        int pick = -1;
        for (int h = 0; h < nk; h++)
        {
            if (!looked[h] && (pick < 0 || M->nlev[h] > M->nlev[pick]))
                pick = h;
        }
        looked[pick] = 1;
        if (msmall <= HCM_SMALL_LEVELS)
        {
            if (M->nlev[pick] < HCM_BIN_SCATTERED)
                break;
            if (M->nlev[pick] < HCM_BIN_LEVELS)
            {
                int scattered;
                const ST_retcode rc = hcm_scattered(M, pick, &scattered);
                if (rc)
                    return rc;
                if (!scattered)
                    continue;
            }
        }
        M->big[pick] = M->nbig;
        M->bigh[M->nbig++] = pick;
        msmall -= M->nlev[pick];
    }
    M->msmall = msmall;
    {
        const ST_retcode rc = hcm_cells_build(M);
        if (rc)
            return rc;
    }
    const ST_int mprivate = msmall > M->msweep ? msmall : M->msweep;
    while (nch > 1 && (long long)mprivate * nch * 2 > (long long)nnz * nk)
        nch /= 2;
    /* A reduction waits for every chunk in its wave. Give each half
     * the same opportunity to balance work as an unsplit sweep. The
     * row and private-storage limits still apply to the whole solve. */
    const int waves = split_six && hcm_wave_shape(M) ? 2 : 1;
    const int cap = waves * HCM_SWEEP_CHUNKS;
    const int most = row_limit < cap ? row_limit : cap;
    /* twice as many while every chunk's own part stays small (HCM_SWEEP_CHUNKS) */
    while (2 * nch <= most && (long long)mprivate * nch * 64 <= (long long)nnz * nk &&
           (long long)M->maxrows * nch * 32 <= (long long)nnz)
        nch *= 2;
    M->ench = nch;
    for (int h = 0, at = 0; h < nk; h++)
    {
        M->soff[h] = at;
        if (M->big[h] < 0)
            at += M->nlev[h];
    }
    M->ch_eng = hdfe_coef_chunks(rowptr, M->nact == M->D.nB ? NULL : M->act, M->nact, nch);
    if (!M->ch_eng)
        return 920;
    /* Smaller blocks expose more independent reductions. Only split
     * when the staging area still covers every resulting write stream. */
    M->bin_shift = HCM_BIN_SHIFT;
    if (HCM_STREAM_STORES && split_six && hcm_wave_shape(M) &&
        M->nlev[0] <= (HCM_STREAM_BINS << HCM_STREAM_SHIFT))
        M->bin_shift = HCM_STREAM_SHIFT;
    ST_int ncur = 0;
    for (int x = 0; x < M->nbig; x++)
    {
        const int h = M->bigh[x];
        M->nblk[x] = (M->nlev[h] + ((ST_int)1 << M->bin_shift) - 1) >> M->bin_shift;
        M->curoff[x] = ncur;
        ncur += M->nblk[x];
        M->seg[x] = (ST_int *)malloc(((size_t)M->nblk[x] * nch + 1) * sizeof(ST_int));
        M->lvl[x] = (uint16_t *)malloc((size_t)(nnz > 0 ? nnz : 1) * sizeof(uint16_t));
        if (!M->seg[x] || !M->lvl[x])
            return 920;
    }
    M->ncur = ncur;
    if (M->nbig)
    {
        const int par = nnz > HDFE_COEF_PARALLEL_MIN;
        const ST_int mask = ((ST_int)1 << M->bin_shift) - 1;
        /* a chunk's counts (then cursors) a few lines from the next one's */
        const size_t cs = (size_t)ncur + HCM_CURSOR_PAD;
        ST_int *count = (ST_int *)calloc((size_t)nch * cs, sizeof(ST_int));
        if (!count)
            return 920;
        /* the rows of every chunk in each block */
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
        for (int c = 0; c < nch; c++)
        {
            ST_int *RESTRICT mine = count + (size_t)c * cs;
            for (int x = 0; x < M->nbig; x++)
            {
                const ST_int *RESTRICT gk = M->gk[M->bigh[x]];
                ST_int *RESTRICT cx = mine + M->curoff[x];
                if (M->nnz_act == M->D.N && M->ch_eng[c] < M->ch_eng[c + 1])
                {
                    const ST_int end = rowptr[M->act[M->ch_eng[c + 1] - 1] + 1];
                    for (ST_int e = rowptr[M->act[M->ch_eng[c]]]; e < end; e++)
                        cx[(gk[e] - 1) >> M->bin_shift]++;
                    continue;
                }
                for (ST_int a = M->ch_eng[c]; a < M->ch_eng[c + 1]; a++)
                {
                    const ST_int f = M->act[a];
                    for (ST_int e = rowptr[f]; e < rowptr[f + 1]; e++)
                        cx[(gk[e] - 1) >> M->bin_shift]++;
                }
            }
        }
        for (int x = 0; x < M->nbig; x++)
        {
            ST_int run = 0;
            for (ST_int b = 0; b < M->nblk[x]; b++)
            {
                for (int c = 0; c < nch; c++)
                {
                    M->seg[x][(size_t)b * nch + c] = run;
                    run += count[(size_t)c * cs + M->curoff[x] + b];
                }
            }
            M->seg[x][(size_t)M->nblk[x] * nch] = run;
        }
        /* every row's level within its block, at its place in the bins */
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
        for (int c = 0; c < nch; c++)
        {
            ST_int *RESTRICT cur = count + (size_t)c * cs;
            for (int x = 0; x < M->nbig; x++)
            {
                const ST_int *RESTRICT gk = M->gk[M->bigh[x]];
                uint16_t *RESTRICT lv = M->lvl[x];
                ST_int *RESTRICT cx = cur + M->curoff[x];
                for (ST_int b = 0; b < M->nblk[x]; b++)
                    cx[b] = M->seg[x][(size_t)b * nch + c];
                if (M->nnz_act == M->D.N && M->ch_eng[c] < M->ch_eng[c + 1])
                {
                    const ST_int end = rowptr[M->act[M->ch_eng[c + 1] - 1] + 1];
                    for (ST_int e = rowptr[M->act[M->ch_eng[c]]]; e < end; e++)
                    {
                        const ST_int l = gk[e] - 1;
                        lv[cx[l >> M->bin_shift]++] = (uint16_t)(l & mask);
                    }
                    continue;
                }
                for (ST_int a = M->ch_eng[c]; a < M->ch_eng[c + 1]; a++)
                {
                    const ST_int f = M->act[a];
                    for (ST_int e = rowptr[f]; e < rowptr[f + 1]; e++)
                    {
                        const ST_int l = gk[e] - 1;
                        lv[cx[l >> M->bin_shift]++] = (uint16_t)(l & mask);
                    }
                }
            }
        }
        free(count);
    }
    M->bins_ready = 1;
    return 0;
}

/* Skip the two sequential passes when the grouped rows are already
 * local. Sample adjacent rows at regular intervals through the gather. */
static int hcm_rhs_scattered(const hcm_system *M)
{
    if (!M->order)
        return 0;
    const size_t N = M->D.N, step = N / 1024 + 1;
    int far = 0, seen = 0;
    for (size_t i = 1; i < N; i += step)
    {
        far += abs(M->order[i] - M->order[i - 1]) > 4096;
        seen++;
    }
    return 2 * far > seen;
}

/* The scratch of the sweeps for batches of up to width columns, from the
 * buffers bufs: private sums, cursors, du, pairs, tables, kept rows, cell
 * tables, then the bins */
static ST_retcode hcm_sweep_open(hcm_sweep *W, const hcm_system *M, int width, hdfe_coef_buf *bufs,
                                 size_t wave_rows)
{
    memset(W, 0, sizeof(*W));
    W->M = M;
    if (width < 2)
        width = 2; /* the diagonal's two values */
    const size_t active = M->nnz_act > 0 ? (size_t)M->nnz_act : 1;
    size_t max_bin = active * (size_t)width;
    if (wave_rows)
    {
        W->step = (M->ench + 1) / 2;
        max_bin = wave_rows * (size_t)width;
        if (max_bin < 2 * active)
            max_bin = 2 * active;
    }
    const int nch = M->ench;
    W->stride = (size_t)(M->msmall > M->msweep ? M->msmall : M->msweep) * (size_t)width +
                HDFE_COEF_PAD;
    W->buf = (ST_double *)hdfe_coef_buf_get(&bufs[0], (size_t)nch * W->stride * sizeof(ST_double));
    W->cstride = (size_t)M->ncur + HCM_CURSOR_PAD;
    W->cur = (ST_int *)hdfe_coef_buf_get(&bufs[1], (size_t)nch * W->cstride * sizeof(ST_int));
    W->du = (ST_double *)hdfe_coef_buf_get(&bufs[2], (size_t)nch * hcm_du_stride(M) *
                                                         sizeof(ST_double));
    W->keep_values = HCM_KEEP_VALUES;
    if ((long long)M->maxrows * width < W->keep_values)
        W->keep_values = M->maxrows * width;
    /* The two-wave gather also holds several consecutive groups. */
    W->scattered = wave_rows && hcm_rhs_scattered(M);
    if (W->scattered && W->keep_values < 6 * HCM_GATHER_ROWS)
        W->keep_values = 6 * HCM_GATHER_ROWS;
    W->kstride = (size_t)W->keep_values + 8 * HDFE_COEF_PAD;
    W->keep = (ST_double *)hdfe_coef_buf_get(&bufs[5], (size_t)nch * W->kstride * sizeof(ST_double));
    W->cells = (ST_double *)hdfe_coef_buf_get(&bufs[6], ((size_t)M->msweep * (size_t)width + 1) *
                                                            sizeof(ST_double));
    if (!W->buf || !W->cur || !W->du || !W->keep || !W->cells)
        return 920;
    if (M->maxrows > HCM_DISTINCT_SCAN)
    {
        W->pairs = (hcm_pair *)hdfe_coef_buf_get(&bufs[3], (size_t)nch * (size_t)M->maxrows *
                                                               sizeof(hcm_pair));
        if (!W->pairs)
            return 920;
    }
    if (M->maxrows >= 4)
    {
        /* one table per thread that can work on a chunk; without the memory
         * for them the rows are sorted, as for an effect with too many levels */
        int threads = hdfe_coef_threads();
        if (threads > nch)
            threads = nch;
        if (threads < 1)
            threads = 1;
        size_t cap = (size_t)M->D.N * sizeof(ST_double);
        if (cap < HCM_TABLE_BYTES)
            cap = HCM_TABLE_BYTES;
        cap /= (size_t)threads * sizeof(ST_double);
        ST_int most = 0;
        for (int h = 0; h < M->nk; h++)
        {
            if ((size_t)M->nlev[h] <= cap && M->nlev[h] > most)
                most = M->nlev[h];
        }
        if (most > 0)
        {
            const size_t tstride = (size_t)most + HDFE_COEF_PAD;
            W->tab = (ST_double *)hdfe_coef_buf_get(&bufs[4], (size_t)threads * tstride *
                                                                  sizeof(ST_double));
            if (W->tab)
            {
                W->ntab = threads;
                W->tstride = tstride;
                W->tab_levels = most;
            }
        }
    }
    for (int x = 0; x < M->nbig; x++)
    {
        W->bins[x] = (ST_double *)hdfe_coef_buf_get(&bufs[7 + x], max_bin * sizeof(ST_double));
        if (!W->bins[x])
            return 920;
    }
    return 0;
}

/* Chunk c's cursors: where its next term of each block goes */
static void hcm_cursors(const hcm_system *M, int c, ST_int *RESTRICT cur)
{
    for (int x = 0; x < M->nbig; x++)
    {
        for (ST_int b = 0; b < M->nblk[x]; b++)
            cur[M->curoff[x] + b] = M->seg[x][(size_t)b * M->ench + c];
    }
}

/* Rebase only the values written by this group of chunks. The level
 * indices and chunk boundaries retain their full-sample offsets. */
static void hcm_set_wave(hcm_sweep *W, int lo)
{
    const hcm_system *M = W->M;
    W->lo = lo;
    W->hi = W->step && lo + W->step < M->ench ? lo + W->step : M->ench;
    if (W->step)
    {
        ST_int at = 0;
        for (int b = 0; b < M->nblk[0]; b++)
        {
            const int start = M->seg[0][(size_t)b * M->ench + lo];
            W->bias[b] = start - at;
            at += M->seg[0][(size_t)b * M->ench + W->hi] - start;
        }
    }
}
static void hcm_wave_cursors(const hcm_sweep *W, int c, ST_int *cur)
{
    const hcm_system *M = W->M;
    hcm_cursors(M, c, cur);
    if (W->step)
        for (int b = 0; b < M->nblk[0]; b++)
            cur[b] -= W->bias[b];
}
/* A row's term t (K values) to the sums of its kept levels: of its cells ci
 * of the nt cell tables, or of its levels of the np effects when there is
 * no table */
HDFE_COEF_KERNEL void hcm_emit(const hcm_system *M, ST_int e, const uint16_t *RESTRICT ci,
                               const ST_double *RESTRICT t, ST_double *RESTRICT sums,
                               ST_double *const *bins, ST_int *RESTRICT cur, const int nt,
                               const int np, const int K)
{
    for (int x = 0; x < nt; x++)
    {
        ST_double *RESTRICT sj = sums + (size_t)ci[x] * K;
        for (int k = 0; k < K; k++)
            sj[k] += t[k];
    }
    for (int h = 0; h < np; h++)
    {
        const ST_int l = M->gk[h][e] - 1;
        const int x = M->big[h];
        if (x >= 0)
        {
            const ST_int pos = cur[M->curoff[x] + (l >> M->bin_shift)]++;
            ST_double *RESTRICT bv = bins[x] + (size_t)pos * K;
            for (int k = 0; k < K; k++)
                bv[k] = t[k];
        }
        else
        {
            ST_double *RESTRICT sj = sums + (size_t)(M->soff[h] + l) * K;
            for (int k = 0; k < K; k++)
                sj[k] += t[k];
        }
    }
}

/* Block b of binned effect x: q over its levels, from its bins in order */
HDFE_COEF_KERNEL void hcm_block_sum(const hcm_sweep *W, int x, ST_int b,
                                    const ST_double *RESTRICT val, ST_double *RESTRICT q,
                                    const int K)
{
    const hcm_system *M = W->M;
    const int h = M->bigh[x], nch = M->ench;
    const ST_int l0 = b << M->bin_shift;
    const ST_int left = M->nlev[h] - l0;
    const ST_int nl = left < ((ST_int)1 << M->bin_shift) ? left : ((ST_int)1 << M->bin_shift);
    ST_double *RESTRICT qb = q + (size_t)(M->D.off[h] + l0) * K;
    if (!W->lo)
        memset(qb, 0, (size_t)nl * K * sizeof(ST_double));
    const uint16_t *RESTRICT lv = M->lvl[x];
    const ST_int s0 = M->seg[x][(size_t)b * nch + W->lo],
                 s1 = M->seg[x][(size_t)b * nch + (W->hi ? W->hi : nch)];
    const int bias = W->hi && W->step ? W->bias[b] : 0;
    for (ST_int pos = s0; pos < s1; pos++)
    {
        ST_double *RESTRICT qj = qb + (size_t)lv[pos] * K;
        const ST_double *RESTRICT vv = val + (size_t)(pos - bias) * K;
        for (int k = 0; k < K; k++)
            qj[k] += vv[k];
    }
}

/* With two effects per table the second level is the inner index.
 * Expand and fold in the same order as the general mixed-radix walk,
 * without decoding a cell or changing either level's sum order. */
HDFE_COEF_KERNEL void hcm_cell_pair(ST_double *RESTRICT cell, const ST_double *RESTRICT p,
                                    ST_double *RESTRICT q, ST_int n0, ST_int n1,
                                    ST_int off0, ST_int off1, int K)
{
    for (ST_int i = 0; i < n0; i++)
    {
        const size_t a = (size_t)(off0 + i) * K;
        ST_double row[HDFE_COEF_KMAX] = {0};
        for (ST_int j = 0; j < n1; j++, cell += K)
        {
            const size_t b = (size_t)(off1 + j) * K;
            for (int k = 0; k < K; k++)
            {
                if (p)
                    cell[k] = p[a + k] + p[b + k];
                else
                {
                    row[k] += cell[k];
                    q[b + k] += cell[k];
                }
            }
        }
        if (!p)
            memcpy(q + a, row, (size_t)K * sizeof(*q));
    }
}

/* The cell tables of the coefficients p (m x K), in W->cells: a cell holds
 * the sum of its levels' coefficients, the effects in ascending order */
static void hcm_cells_expand(const hcm_sweep *W, const ST_double *RESTRICT p, int K)
{
    const hcm_system *M = W->M;
    for (int t = 0; t < M->nct; t++)
    {
        const int n = M->ctn[t];
        const int *th = M->cth[t];
        ST_int level[HDFE_COEF_MAX_EFFECTS] = {0};
        ST_double *RESTRICT cell = W->cells + (size_t)M->ctoff[t] * K;
        if (n == 1)
        {
            memcpy(cell, p + (size_t)M->D.off[th[0]] * K,
                   (size_t)M->ctcells[t] * K * sizeof(ST_double));
            continue;
        }
        if (n == 2)
        {
            HDFE_COEF_K_DISPATCH(K, hcm_cell_pair(cell, p, NULL, M->nlev[th[0]],
                                                  M->nlev[th[1]], M->D.off[th[0]],
                                                  M->D.off[th[1]], KK))
            continue;
        }
        for (ST_int c = 0; c < M->ctcells[t]; c++, cell += K)
        {
            const ST_double *p0 = p + (size_t)(M->D.off[th[0]] + level[0]) * K;
            for (int k = 0; k < K; k++)
                cell[k] = p0[k];
            for (int i = 1; i < n; i++)
            {
                const ST_double *ph = p + (size_t)(M->D.off[th[i]] + level[i]) * K;
                for (int k = 0; k < K; k++)
                    cell[k] += ph[k];
            }
            /* the next cell's levels */
            for (int i = n - 1; i >= 0 && ++level[i] == M->nlev[th[i]]; i--)
                level[i] = 0;
        }
    }
}

/* q's levels of the effects of shared cell table t: the sums of their cells
 * (cell, ctcells x K), added in the order of the cells */
static void hcm_cells_fold(const hcm_system *M, int t, ST_double *RESTRICT cell,
                           ST_double *RESTRICT q, int K)
{
    const int n = M->ctn[t];
    const int *th = M->cth[t];
    ST_int level[HDFE_COEF_MAX_EFFECTS] = {0};
    for (int i = 0; i < n; i++)
        memset(q + (size_t)M->D.off[th[i]] * K, 0, (size_t)M->nlev[th[i]] * K * sizeof(ST_double));
    if (n == 2)
    {
        HDFE_COEF_K_DISPATCH(K, hcm_cell_pair(cell, NULL, q, M->nlev[th[0]],
                                              M->nlev[th[1]], M->D.off[th[0]],
                                              M->D.off[th[1]], KK))
        return;
    }
    for (ST_int c = 0; c < M->ctcells[t]; c++, cell += K)
    {
        for (int i = 0; i < n; i++)
        {
            ST_double *RESTRICT qj = q + (size_t)(M->D.off[th[i]] + level[i]) * K;
            for (int k = 0; k < K; k++)
                qj[k] += cell[k];
        }
        for (int i = n - 1; i >= 0 && ++level[i] == M->nlev[th[i]]; i--)
            level[i] = 0;
    }
}

/* For unweighted short levels the number of observations r within a
 * level of B and the number u having this kept level both fit a byte.
 * Encode each pair in two bytes in the regular bins instead of 16. */
static int hcm_diag_short(const hcm_sweep *W)
{
    const hcm_system *M = W->M;
    return !M->gw && M->maxrows <= 255 && M->nbig == 1 && M->big[0] == 0 &&
           W->ntab >= hdfe_coef_threads() && W->tab_levels >= M->nlev[0] && M->msmall <= M->nlev[0];
}

static void hcm_diag_short_sum(const hcm_system *M, ST_int b, const ST_double *bin, ST_double *q)
{
    const ST_int start = b << M->bin_shift;
    const ST_int left = M->nlev[0] - start;
    const ST_int n = left < (1 << M->bin_shift) ? left : (1 << M->bin_shift);
    const unsigned char *pair = (const unsigned char *)bin;
    ST_double inv[256];
    for (int i = 1; i <= M->maxrows; ++i)
        inv[i] = 1.0 / (ST_double)i;
    ST_double *out = q + 2 * (size_t)start;
    memset(out, 0, 2 * (size_t)n * sizeof(ST_double));
    const ST_int end = M->seg[0][(size_t)(b + 1) * M->ench];
    for (ST_int e = M->seg[0][(size_t)b * M->ench]; e < end; ++e)
    {
        ST_double *entry = out + 2 * (size_t)M->lvl[0][e];
        const ST_double u = pair[2 * (size_t)e];
        const ST_double ib = inv[pair[2 * (size_t)e + 1]];
        entry[0] += u - u * u * ib;
        entry[1] += u;
    }
}

/* Reduce a short table on the calling thread. Sixteen independent
 * sums fit in registers, with each sum still visiting chunks in order.
 * Larger tables share the work across cores. */
static void hcm_table_sum(const ST_double *RESTRICT buf, size_t stride, int nch,
                          ST_double *RESTRICT dest, size_t len)
{
    size_t start = 0;
    for (; start + 16 <= len; start += 16)
    {
        ST_double acc[16] = {0};
        for (int c = 0; c < nch; c++)
            for (int j = 0; j < 16; j++)
                acc[j] += buf[(size_t)c * stride + start + j];
        memcpy(dest + start, acc, sizeof(acc));
    }
    for (; start < len; start++)
    {
        ST_double v = 0.0;
        for (int c = 0; c < nch; c++)
            v += buf[(size_t)c * stride + start];
        dest[start] = v;
    }
}

/* q (m x K) = the sums of the terms a sweep wrote: binned effects block by
 * block, the others over the chunks' private sums in chunk order. sweep: the
 * terms are a sweep's, written to the cell tables when there are tables; the
 * diagonal's are written to the unbinned effects' levels. */
static void hcm_sweep_sums(const hcm_sweep *W, ST_double *q, int K, int par, int sweep, int compact)
{
    const hcm_system *M = W->M;
    const int nch = M->ench;
    const int cells = sweep && M->nct > 0;
    ST_int tasks = 0;
    for (int x = 0; x < M->nbig; x++)
        tasks += M->nblk[x];
    const int tail = !cells && M->nbig == 1 && M->big[0] == 0 && (!W->hi || W->hi == nch);
    const size_t len = tail ? (size_t)M->msmall * K : 0;
    const ST_int jobs = tasks + (ST_int)((len + 127) / 128);
    if (jobs)
    {
#pragma omp parallel for schedule(dynamic, 1) if (par && jobs > 1)
        for (ST_int t = 0; t < jobs; t++)
        {
            if (t >= tasks)
            {
                const size_t start = (size_t)(t - tasks) * 128;
                const size_t take = len - start < 128 ? len - start : 128;
                ST_double acc[128] = {0};
                for (int c = 0; c < nch; ++c)
                    for (size_t j = 0; j < take; ++j)
                        acc[j] += W->buf[(size_t)c * W->stride + start + j];
                memcpy(q + (size_t)M->nlev[0] * K + start, acc, take * sizeof(*acc));
                continue;
            }
            int x = 0;
            ST_int b = t;
            while (b >= M->nblk[x])
                b -= M->nblk[x++];
            if (compact)
                hcm_diag_short_sum(M, b, W->bins[0], q);
            else
            {
                HDFE_COEF_K_DISPATCH(K, hcm_block_sum(W, x, b, W->bins[x], q, KK))
            }
        }
    }
    if (tail || (W->hi && W->hi < nch))
        return;
    const ST_int ms = cells ? M->msweep : M->msmall;
    const ST_double *RESTRICT buf = W->buf;
    const size_t stride = W->stride;
    /* In a shared table sum adjacent cells together in the same order
     * as the levels in an unshared one. The input coefficients in cells
     * are no longer needed after the sweep. */
    if (!M->nbig)
    {
        const int shared = cells && M->nct != M->nk;
        ST_double *RESTRICT dest = shared ? W->cells : q;
        const size_t len = (size_t)ms * K;
        if (!par || len <= 4096 || len <= 262144 / (size_t)nch)
            hcm_table_sum(buf, stride, nch, dest, len);
        else
        {
#pragma omp parallel for schedule(static)
            for (size_t start = 0; start < len; start += 128)
            {
                const size_t take = len - start < 128 ? len - start : 128;
                hcm_table_sum(buf + start, stride, nch, dest + start, take);
            }
        }
        if (shared)
            for (int t = 0; t < M->nct; t++)
            {
                ST_double *cell = dest + (size_t)M->ctoff[t] * K;
                if (M->ctn[t] > 1)
                    hcm_cells_fold(M, t, cell, q, K);
                else
                    memcpy(q + (size_t)M->D.off[M->cth[t][0]] * K, cell,
                           (size_t)M->ctcells[t] * K * sizeof(*cell));
            }
        return;
    }
#pragma omp parallel for schedule(static) if (par && (size_t)ms * K > 4096)
    for (ST_int js = 0; js < ms; js++)
    {
        int h = 0;
        while (M->big[h] >= 0 || js >= M->soff[h] + M->nlev[h])
            h++;
        ST_double *RESTRICT qj = q + (size_t)(M->D.off[h] + js - M->soff[h]) * K;
        for (int k = 0; k < K; k++)
        {
            ST_double acc = 0.0;
            for (int c = 0; c < nch; c++)
                acc += buf[(size_t)c * stride + (size_t)js * K + k];
            qj[k] = acc;
        }
    }
}

/* ========================================================================
 * The diagonal of S
 * ======================================================================== */

static void hcm_diag_short_chunk(const hcm_sweep *W, int c)
{
    const hcm_system *M = W->M;
    ST_double *sums = W->buf + (size_t)c * W->stride;
    ST_int *cur = W->cur + (size_t)c * W->cstride;
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    unsigned char *tab = (unsigned char *)(W->tab + (size_t)tid * W->tstride);
    unsigned char *pair = (unsigned char *)W->bins[0];
    memset(sums, 0, (size_t)M->msmall * 2 * sizeof(ST_double));
    hcm_cursors(M, c, cur);
    for (ST_int a = M->ch_eng[c]; a < M->ch_eng[c + 1]; ++a)
    {
        const ST_int f = M->act[a];
        const ST_int start = M->rowptr[f], end = M->rowptr[f + 1];
        const ST_int *first = M->gk[0];
        for (ST_int e = start; e < end; ++e)
            ++tab[first[e] - 1];
        for (ST_int e = start; e < end; ++e)
        {
            const ST_int j = first[e] - 1;
            const ST_int pos = cur[j >> M->bin_shift]++;
            pair[2 * (size_t)pos] = tab[j];
            pair[2 * (size_t)pos + 1] = (unsigned char)(end - start);
            tab[j] = 0;
        }
        const ST_double ib = M->invB[f];
        for (int h = 1; h < M->nk; ++h)
        {
            const ST_int *gk = M->gk[h];
            ST_double *sh = sums + 2 * (size_t)M->soff[h];
            for (ST_int e = start; e < end; ++e)
                ++tab[gk[e] - 1];
            for (ST_int e = start; e < end; ++e)
            {
                const ST_int j = gk[e] - 1;
                const ST_double u = tab[j];
                tab[j] = 0;
                sh[2 * (size_t)j] += u - u * u * ib;
                sh[2 * (size_t)j + 1] += u;
            }
        }
    }
}

/* Chunk c's part of the diagonal: for every level f of B with two or more
 * rows and every kept effect, each level met, with u its rows' weight in f,
 * gives u - u^2 / W_f (and u: the weight it is compared with). Written as a
 * row's two-value term to the row of the level's first row in f; the other
 * rows of that level get zeros. */
static void hcm_diag_chunk(const hcm_sweep *W, int c)
{
    const hcm_system *M = W->M;
    const ST_int *rowptr = M->rowptr;
    const ST_double *gw = M->gw;
    const int nk = M->nk;
    ST_double *RESTRICT sums = W->buf + (size_t)c * W->stride;
    ST_int *RESTRICT cur = W->cur + (size_t)c * W->cstride;
    hcm_pair *RESTRICT pairs = W->pairs ? W->pairs + (size_t)c * M->maxrows : NULL;
    ST_double *RESTRICT du = W->du + (size_t)c * hcm_du_stride(M);
    /* this thread's table, zero whenever a level of B has been worked on */
    ST_double *RESTRICT tab = NULL;
    if (W->ntab)
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        if (tid < W->ntab)
            tab = W->tab + (size_t)tid * W->tstride;
    }
    memset(sums, 0, (size_t)M->msmall * 2 * sizeof(ST_double));
    hcm_cursors(M, c, cur);
    for (ST_int a = M->ch_eng[c]; a < M->ch_eng[c + 1]; a++)
    {
        const ST_int f = M->act[a];
        const ST_int e0 = rowptr[f], r = rowptr[f + 1] - e0;
        const ST_double ib = M->invB[f];
        const ST_double *RESTRICT wf = gw ? gw + e0 : NULL;
        for (int h = 0; h < nk; h++)
        {
            const ST_int *RESTRICT gk = M->gk[h] + e0;
            const int x = M->big[h];
            if (r >= 4 && tab && M->nlev[h] <= W->tab_levels)
            {
                /* The weight u of each level's rows, added in the rows'
                 * order as the sorted rows are below; the level's first row
                 * takes it and leaves zero, which the level's other rows
                 * find and the next level of B needs. The same terms as
                 * below (a zero changes no sum), so the same sums. */
                if (wf)
                {
                    for (ST_int i = 0; i < r; i++)
                        tab[gk[i] - 1] += wf[i];
                }
                else
                {
                    for (ST_int i = 0; i < r; i++)
                        tab[gk[i] - 1] += 1.0;
                }
                if (x < 0 && M->nlev[h] <= r && isfinite(ib))
                {
                    /* One term per level of this effect within f. Visiting
                     * the whole table avoids rereading the level codes and
                     * leaves each level's terms in their original order. */
                    ST_double *RESTRICT sh = sums + 2 * (size_t)M->soff[h];
                    for (ST_int l = 0; l < M->nlev[h]; l++)
                    {
                        const ST_double u = tab[l];
                        tab[l] = 0.0;
                        sh[2 * (size_t)l] += u - u * u * ib;
                        sh[2 * (size_t)l + 1] += u;
                    }
                }
                else if (x >= 0)
                {
                    ST_double *RESTRICT bx = W->bins[x];
                    ST_int *RESTRICT cx = cur + M->curoff[x];
                    for (ST_int i = 0; i < r; i++)
                    {
                        const ST_int l = gk[i] - 1;
                        const ST_double u = tab[l];
                        const ST_int pos = cx[l >> M->bin_shift]++;
                        tab[l] = 0.0;
                        bx[2 * (size_t)pos] = u - u * u * ib;
                        bx[2 * (size_t)pos + 1] = u;
                    }
                }
                else
                {
                    ST_double *RESTRICT sh = sums + 2 * (size_t)M->soff[h];
                    for (ST_int i = 0; i < r; i++)
                    {
                        const ST_int l = gk[i] - 1;
                        const ST_double u = tab[l];
                        tab[l] = 0.0;
                        sh[2 * (size_t)l] += u - u * u * ib;
                        sh[2 * (size_t)l + 1] += u;
                    }
                }
                continue;
            }
            if (r <= HCM_DISTINCT_SCAN)
            {
                for (ST_int i = 0; i < r; i++)
                {
                    const ST_int l = gk[i];
                    int first = 1;
                    for (ST_int i2 = 0; i2 < i; i2++)
                    {
                        if (gk[i2] == l)
                        {
                            first = 0;
                            break;
                        }
                    }
                    ST_double u = 0.0;
                    if (first)
                    {
                        for (ST_int i2 = i; i2 < r; i2++)
                        {
                            if (gk[i2] == l)
                                u += wf ? wf[i2] : 1.0;
                        }
                    }
                    du[2 * i] = first ? u - u * u * ib : 0.0;
                    du[2 * i + 1] = u;
                }
            }
            else
            {
                for (ST_int i = 0; i < r; i++)
                {
                    pairs[i].level = gk[i];
                    pairs[i].at = i;
                }
                qsort(pairs, (size_t)r, sizeof(hcm_pair), hcm_pair_cmp);
                for (ST_int s = 0; s < r;)
                {
                    ST_int t = s;
                    ST_double u = 0.0;
                    while (t < r && pairs[t].level == pairs[s].level)
                    {
                        u += wf ? wf[pairs[t].at] : 1.0;
                        du[2 * pairs[t].at] = 0.0;
                        du[2 * pairs[t].at + 1] = 0.0;
                        t++;
                    }
                    du[2 * pairs[s].at] = u - u * u * ib;
                    du[2 * pairs[s].at + 1] = u;
                    s = t;
                }
            }
            if (x >= 0)
            {
                ST_double *RESTRICT bx = W->bins[x];
                ST_int *RESTRICT cx = cur + M->curoff[x];
                for (ST_int i = 0; i < r; i++)
                {
                    const ST_int pos = cx[(gk[i] - 1) >> M->bin_shift]++;
                    bx[2 * (size_t)pos] = du[2 * i];
                    bx[2 * (size_t)pos + 1] = du[2 * i + 1];
                }
            }
            else
            {
                ST_double *RESTRICT sh = sums + 2 * (size_t)M->soff[h];
                for (ST_int i = 0; i < r; i++)
                {
                    sh[2 * (size_t)(gk[i] - 1)] += du[2 * i];
                    sh[2 * (size_t)(gk[i] - 1) + 1] += du[2 * i + 1];
                }
            }
        }
    }
}

/* M->minv = 1 / the diagonal of S, from the weights in grouped order (M->gw)
 * and the levels' counts of B (M->invB). A level whose diagonal is within
 * rounding of zero (it shares no level of B with any other row, or only
 * through rows that weigh nothing) gets 0: no direction moves it. dd: m x 2
 * doubles of scratch.
 *
 * An effect of few levels gets the diagonal of its block with the block's
 * constant filled in. B absorbs a constant over the levels of one kept
 * effect, so the effect's block of S, scaled by its levels' weights n (N in
 * all), has the eigenvalue zero at sqrt(n / N) whatever the data, and its
 * diagonal understates the other eigenvalues by the share n / N of each
 * level: by 5% for twenty years, by half for two groups. The effects then
 * sit at different scales, and each scale costs the iteration a step.
 * Adding theta n n' / N to the block, theta the mean of its other eigenvalues
 * (the trace of the scaled block over its levels less one), leaves those
 * eigenvalues where they are and puts the diagonal at d + theta n^2 / N: the
 * level's weight when B absorbs no more than the constant, and next to d
 * when B absorbs most of every level (theta is small then). Any positive
 * diagonal is a valid preconditioner; this one took an iteration less on
 * designs with a year or group effect among larger ones and the same number
 * elsewhere (benchmarks/benchmark_hdfe_coef.c). */
static ST_retcode hcm_diag(hcm_system *M, hcm_sweep *W, ST_double *dd)
{
    const ST_int m = M->m;
    const int nch = M->ench;
    const int par = (size_t)M->nnz_act * (size_t)M->nk > HDFE_COEF_PARALLEL_MIN;
    if (!M->minv)
    {
        M->minv = (ST_double *)malloc((size_t)(m > 0 ? m : 1) * sizeof(ST_double));
        if (!M->minv)
            return 920;
    }
    if (W->ntab)
        memset(W->tab, 0, (size_t)W->ntab * W->tstride * sizeof(ST_double));
    const int compact = hcm_diag_short(W);
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
    for (int c = 0; c < nch; c++)
    {
        if (compact)
            hcm_diag_short_chunk(W, c);
        else
            hcm_diag_chunk(W, c);
    }
    hcm_sweep_sums(W, dd, 2, par, 0, compact);
#pragma omp parallel for schedule(static) if (m > HDFE_COEF_PARALLEL_MIN)
    for (ST_int j = 0; j < m; j++)
    {
        const ST_double d = dd[2 * (size_t)j], u = dd[2 * (size_t)j + 1];
        M->minv[j] = (d > 1e-12 * u && d > 0.0) ? 1.0 / d : 0.0;
    }
    for (int h = 0; h < M->nk; h++)
    {
        if (M->nlev[h] > HCM_FILL_LEVELS)
            continue;
        const ST_int j0 = M->D.off[h], j1 = M->D.off[h + 1];
        ST_double total = 0.0, trace = 0.0;
        ST_int live = 0;
        for (ST_int j = j0; j < j1; j++)
        {
            total += dd[2 * (size_t)j + 1];
            if (M->minv[j] > 0.0)
            {
                trace += dd[2 * (size_t)j] / dd[2 * (size_t)j + 1];
                live++;
            }
        }
        if (live < 2 || !(total > 0.0))
            continue;
        ST_double theta = trace / (ST_double)(live - 1);
        if (theta > 1.0)
            theta = 1.0;
        for (ST_int j = j0; j < j1; j++)
        {
            const ST_double d = dd[2 * (size_t)j], u = dd[2 * (size_t)j + 1];
            if (M->minv[j] > 0.0)
                M->minv[j] = 1.0 / (d + theta * u * (u / total));
        }
    }
    return 0;
}

/* ========================================================================
 * The block preconditioner of poorly connected effects
 *
 * S's diagonal block of kept effect h is the Laplacian of the graph that
 * links two of its levels whenever a level f of B meets both: f adds
 * diag(u) - u u' / W_f, with u the weight of each level's rows in f (the
 * clique that eliminating f from the star of its rows leaves). Solving that
 * block exactly is what the iteration on the diagonal does slowly when the
 * graph is poorly connected (workers who rarely change firm, firms in a
 * chain), and it is the system the two-effect solver preconditions with an
 * approximate Cholesky factor (hdfe_coef_lap.c). Each kept effect whose
 * graph is sparse gets that factor of its block, built from the same sampled
 * stars as for two effects, and the blocks are applied side by side (block
 * Jacobi); an effect whose graph or factor would be too large keeps the
 * diagonal (one that changes within most levels of B, like the year of a
 * worker's rows or a group drawn for every row: B absorbs little of it, the
 * diagonal serves it well, and its factor would fill in and cost seconds).
 * How many levels the effect has does not tell the two apart. An occupation
 * of 300 levels that 3% of a worker's rows change, to a neighbouring one,
 * has a graph of 2,200 edges that takes 0.1 ms to factor, and on the
 * diagonal it holds the whole solve back: worker, firm, year and occupation
 * at 2M rows take 110 iterations and 0.28 s with the firms' block factored
 * alone, 27 and 0.09 s with the occupations' as well; with a county, 112
 * and 0.45 s against 28 and 0.15 s; a state of 50 levels beside them, 59
 * against 30 (benchmarks/benchmark_hdfe_coef.c, designs p_yo, p_yoc and
 * p_yose with BENCH_FIRMS=100 BENCH_SCRAMBLE=2, three columns, 12 threads).
 * Exact dense factors of the blocks of effects that vary within B (year)
 * took as many iterations as the diagonal and up to twice the time
 * (worker-firm-year designs). A constant over a connected component of one
 * effect's graph is absorbed by B (every level of B meets one component
 * only), so the level the factor holds at zero in each component costs the
 * iteration nothing.
 * ======================================================================== */

enum
{
    HCM_BLOCK_DIAG = 0,
    HCM_BLOCK_LAP
};

/* Effects with at most this many levels keep the diagonal: two levels are
 * one edge, which the diagonal solves. An effect of five levels (education,
 * 1% of the rows move up one) still saves two iterations of thirty when
 * factored (design p_yose) and its factor costs nothing to make or apply. */
#ifndef HCM_BLOCK_MIN_LEVELS
#define HCM_BLOCK_MIN_LEVELS 2
#endif
/* The automatic method iterates on the diagonal for HCM_PROBE_ITERATIONS
 * and then judges, from each column's rate over its last steps
 * (hdfe_coef_pcg_problem.predict), whether it finishes within
 * HCM_PROBE_NEED more. If so, or if no factor fits the budget below, it goes
 * on as the diagonal alone would (the same arithmetic, so the same result),
 * to be judged again later (HCM_PROBE_REVIEW); otherwise it goes on from
 * there with the blocks. The rate
 * overstates what is left (conjugate gradients speed up). After 14
 * iterations the worker-firm-year designs of benchmarks/benchmark_hdfe_coef.c
 * (2M and 10M rows) that finish in 36 to 42 are expected to need 25 to 30
 * more, those that take hundreds 110 to 130, and the one between them, a
 * third effect crossed at random over firms that move within regions (wfyr:
 * 74 iterations on the diagonal, 28 when the blocks take over at 14, each
 * of them a slow sweep) 42 to 46: hence 40. Weights move the expectations
 * (36 to 44 for the first group at 2M rows, 41 for wfyr), so designs near
 * the line fall on either side of it; what a needless factor costs is
 * bounded by the budget below. */
#ifndef HCM_PROBE_ITERATIONS
#define HCM_PROBE_ITERATIONS 14
#endif
#ifndef HCM_PROBE_NEED
#define HCM_PROBE_NEED 40
#endif
/* A run that the probe let go on is judged again after this many more
 * iterations, and then after twice as many more each time (at 60, 152, 336,
 * ... as for two effects, hdfe_coef.h), by the same rule and with the
 * iterations it has taken as the least it is expected to take again. The
 * rate over a few early steps says little on poorly connected data: judged
 * once, after 8 iterations instead of 14, the low-mobility designs q_yoc and
 * wfyhg of benchmarks/benchmark_hdfe_coef.c (2M rows, BENCH_FIRMS=100
 * BENCH_SCRAMBLE=2) were expected to finish in time and ran 904 and 717
 * iterations on the diagonal, where the blocks need 41 and 37. */
#ifndef HCM_PROBE_REVIEW
#define HCM_PROBE_REVIEW 46
#endif
/* With few kept levels (HDFE_COEF_MULTI_DENSE_MAX) what the iteration may be
 * left for is the factor of S itself, which often costs a few sweeps: the
 * end of the probe then asks from HCM_PROBE_NEED_DENSE expected iterations
 * on, and makes the factor when it costs less than they do. A column whose
 * decreases stalled counts as HCM_PROBE_MOST iterations. */
#define HCM_PROBE_NEED_DENSE 4
#define HCM_PROBE_MOST 1000.0
/* An effect whose sampled graph has more edges than this many per row of
 * the data keeps the diagonal without sampling them (effects crossed at
 * random have about one edge per row; poorly connected ones a tenth of
 * that) */
#define HCM_BLOCK_EDGES_PER_ROW 0.5
/* The budget of the factors. An entry of a factor made by parts
 * (hdfe_coef_lap.c) costs 8 to 14 ns to make with 12 threads and about 2 ns
 * per solve (the blocks of the effects are solved side by side, each by one
 * thread), against about 0.25 ns per row and effect for a sweep of the data
 * with 16 threads; with blocks a design takes about HCM_BLOCK_ITERATIONS
 * more iterations. So escalating when the diagonal is expected to need
 * `need` more pays while the factors hold at most HCM_BLOCK_ENTRY_RATE *
 * (need - HCM_BLOCK_ITERATIONS) entries per row and effect,
 * HCM_BLOCK_ENTRIES_PER_ROW at most. A graph without parts is factored in
 * turn at 35 to 140 ns an entry, and hdfe_lap_factor_limited() holds it to
 * a quarter of its limit (half for a graph too small for parts with few
 * edges to a vertex). An effect whose merged graph has more edges than
 * what is left of the budget gets no factor, and one whose factor grows
 * past twice it is given up: an effect crossed at random fills in to
 * several entries per edge and gains nothing over the diagonal, while firms
 * that rarely move, or move along a chain, end with 1.2-1.8 entries per
 * edge, a few hundredths per row, and save hundreds of iterations. Fewer
 * threads make sweeps dearer and the rule more cautious than it need be. */
#define HCM_BLOCK_ITERATIONS 20
#define HCM_BLOCK_ENTRY_RATE 0.004
#define HCM_BLOCK_ENTRIES_PER_ROW 4.0

typedef struct
{
    const hcm_system *M;
    int K;
    int kind[HDFE_COEF_MAX_EFFECTS];
    hdfe_lap *lap[HDFE_COEF_MAX_EFFECTS];
    int nlap; /* effects with a factor; none: the diagonal is all there is */
} hcm_blocks;

static void hcm_blocks_free(hcm_blocks *P)
{
    if (!P)
        return;
    for (int h = 0; h < HDFE_COEF_MAX_EFFECTS; h++)
        hdfe_lap_free(P->lap[h]);
    free(P);
}

/* The distinct levels (0-based) of one kept effect among the r rows of a
 * level of B that start at gk (weights wf, NULL: one), and the weight of
 * each one's rows, rows in order; levels whose rows weigh nothing are left
 * out. pairs: r entries of scratch when r > HCM_DISTINCT_SCAN. Returns
 * their number. */
static ST_int hcm_unit_levels(const ST_int *RESTRICT gk, const ST_double *RESTRICT wf, ST_int r,
                              hcm_pair *RESTRICT pairs, ST_int *RESTRICT lev,
                              ST_double *RESTRICT u)
{
    ST_int n = 0;
    if (r <= HCM_DISTINCT_SCAN)
    {
        for (ST_int i = 0; i < r; i++)
        {
            const ST_int l = gk[i] - 1;
            const ST_double w = wf ? wf[i] : 1.0;
            ST_int x = 0;
            while (x < n && lev[x] != l)
                x++;
            if (x == n)
            {
                lev[n] = l;
                u[n++] = w;
            }
            else
                u[x] += w;
        }
    }
    else
    {
        for (ST_int i = 0; i < r; i++)
        {
            pairs[i].level = gk[i];
            pairs[i].at = i;
        }
        qsort(pairs, (size_t)r, sizeof(hcm_pair), hcm_pair_cmp);
        for (ST_int s = 0; s < r;)
        {
            ST_int t = s;
            ST_double w = 0.0;
            while (t < r && pairs[t].level == pairs[s].level)
            {
                w += wf ? wf[pairs[t].at] : 1.0;
                t++;
            }
            lev[n] = pairs[s].level - 1;
            u[n++] = w;
            s = t;
        }
    }
    /* levels whose rows weigh nothing link nothing */
    ST_int kept = 0;
    for (ST_int x = 0; x < n; x++)
    {
        if (u[x] > 0.0)
        {
            lev[kept] = lev[x];
            u[kept++] = u[x];
        }
    }
    return kept;
}

/* Scratch of one chunk while the blocks are formed */
typedef struct
{
    hcm_pair *pairs;
    ST_int *lev;
    ST_double *u;
    hdfe_lap_leaf *cs;
    ST_double *cum;
} hcm_unit_scratch;

static void hcm_unit_scratch_free(hcm_unit_scratch *U, int n)
{
    if (!U)
        return;
    for (int c = 0; c < n; c++)
    {
        free(U[c].pairs);
        free(U[c].lev);
        free(U[c].u);
        free(U[c].cs);
        free(U[c].cum);
    }
    free(U);
}

static hcm_unit_scratch *hcm_unit_scratch_new(int n, ST_int maxrows)
{
    hcm_unit_scratch *U = (hcm_unit_scratch *)calloc((size_t)n, sizeof(*U));
    if (!U)
        return NULL;
    const size_t rows = (size_t)(maxrows > 0 ? maxrows : 1);
    for (int c = 0; c < n; c++)
    {
        U[c].pairs = (hcm_pair *)malloc(rows * sizeof(hcm_pair));
        U[c].lev = (ST_int *)malloc(rows * sizeof(ST_int));
        U[c].u = (ST_double *)malloc(rows * sizeof(ST_double));
        U[c].cs = (hdfe_lap_leaf *)malloc(rows * sizeof(hdfe_lap_leaf));
        U[c].cum = (ST_double *)malloc(rows * sizeof(ST_double));
        if (!U[c].pairs || !U[c].lev || !U[c].u || !U[c].cs || !U[c].cum)
        {
            hcm_unit_scratch_free(U, n);
            return NULL;
        }
    }
    return U;
}

/* The approximate factor of effect h's block, from every level of B's star
 * of levels: exact for up to four levels, sampled by the rule of the
 * factorization otherwise, each chunk with its own generator. *skipped is
 * set (and nothing kept) when the graph is too large to be worth it
 * (HCM_BLOCK_EDGES_PER_ROW) or the factor would hold more than *budget
 * entries (SIZE_MAX: no limit), which a kept factor's entries come off. */
static ST_retcode hcm_block_lap(const hcm_system *M, int h, hcm_blocks *P, hcm_unit_scratch *U,
                                size_t *budget, int *skipped)
{
    const int nch = M->ench;
    const ST_int *rowptr = M->rowptr;
    const ST_double *gw = M->gw;
    const int par = (size_t)M->nnz_act > HDFE_COEF_PARALLEL_MIN;
    *skipped = 0;
    long long *count = (long long *)calloc((size_t)nch + 1, sizeof(long long));
    if (!count)
        return 920;
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
    for (int c = 0; c < nch; c++)
    {
        hcm_unit_scratch *Uc = &U[c];
        long long edges = 0;
        for (ST_int a = M->ch_eng[c]; a < M->ch_eng[c + 1]; a++)
        {
            const ST_int f = M->act[a];
            const ST_int e0 = rowptr[f], r = rowptr[f + 1] - e0;
            const ST_int k = hcm_unit_levels(M->gk[h] + e0, gw ? gw + e0 : NULL, r, Uc->pairs,
                                             Uc->lev, Uc->u);
            edges += k <= 4 ? (long long)k * (k - 1) / 2 : k - 1;
        }
        count[c + 1] = edges;
    }
    for (int c = 0; c < nch; c++)
        count[c + 1] += count[c];
    const long long m = count[nch];
    if (m > (long long)(HCM_BLOCK_EDGES_PER_ROW * (double)M->D.N) || m > 2147483647LL / 2)
    {
        free(count);
        *skipped = 1;
        return 0;
    }
    const size_t mm = (size_t)(m > 0 ? m : 1);
    ST_int *eu = (ST_int *)malloc(mm * sizeof(ST_int));
    ST_int *ev = (ST_int *)malloc(mm * sizeof(ST_int));
    ST_double *ew = (ST_double *)malloc(mm * sizeof(ST_double));
    if (!eu || !ev || !ew)
    {
        free(count);
        free(eu);
        free(ev);
        free(ew);
        return 920;
    }
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
    for (int c = 0; c < nch; c++)
    {
        hcm_unit_scratch *Uc = &U[c];
        uint64_t state = UINT64_C(0xD1B54A32D192ED03) ^ ((uint64_t)(c + 1) * UINT64_C(0x9E3779B97F4A7C15));
        ST_int ne = (ST_int)count[c];
        for (ST_int a = M->ch_eng[c]; a < M->ch_eng[c + 1]; a++)
        {
            const ST_int f = M->act[a];
            const ST_int e0 = rowptr[f], r = rowptr[f + 1] - e0;
            const ST_double ib = M->invB[f];
            const ST_int k = hcm_unit_levels(M->gk[h] + e0, gw ? gw + e0 : NULL, r, Uc->pairs,
                                             Uc->lev, Uc->u);
            if (k <= 4)
            {
                for (ST_int x = 0; x < k; x++)
                {
                    for (ST_int y = x + 1; y < k; y++)
                    {
                        eu[ne] = Uc->lev[x];
                        ev[ne] = Uc->lev[y];
                        ew[ne] = Uc->u[x] * Uc->u[y] * ib;
                        ne++;
                    }
                }
                continue;
            }
            for (ST_int x = 0; x < k; x++)
            {
                Uc->cs[x].entry = x;
                Uc->cs[x].row = Uc->lev[x];
                Uc->cs[x].val = Uc->u[x];
            }
            ne += hdfe_lap_sample_star(Uc->cs, Uc->cum, k, &state, eu + ne, ev + ne, ew + ne);
        }
    }
    free(count);
    /* the merged graph must fit the budget, and the factor twice it: firms'
     * factors end with up to 1.8 entries per edge, and giving one up near
     * its end would waste most of what it cost */
    int over = 0;
    const size_t most = *budget == SIZE_MAX ? 0 : (*budget > SIZE_MAX / 2 ? SIZE_MAX : 2 * *budget);
    P->lap[h] = hdfe_lap_factor_limited(M->nlev[h], (ST_int)m, eu, ev, ew, most, &over);
    free(eu);
    free(ev);
    free(ew);
    if (!P->lap[h])
    {
        if (!over)
            return ctools_cancel_requested() ? 1 : 920; /* Break, or no memory */
        *skipped = 1;
        return 0;
    }
    P->kind[h] = HCM_BLOCK_LAP;
    P->nlap++;
    if (*budget != SIZE_MAX)
    {
        const size_t used = hdfe_lap_entries(P->lap[h]);
        *budget = used < *budget ? *budget - used : 0;
    }
    return 0;
}

/* The block preconditioner for the weights in grouped order (M->gw), its
 * factors holding at most budget entries in all (SIZE_MAX: no limit): NULL
 * with *rc set when memory runs out */
static hcm_blocks *hcm_blocks_build(const hcm_system *M, size_t budget, ST_retcode *rc)
{
    *rc = 0;
    hcm_blocks *P = (hcm_blocks *)calloc(1, sizeof(*P));
    const int nu = M->ench;
    hcm_unit_scratch *U = P ? hcm_unit_scratch_new(nu, M->maxrows) : NULL;
    if (!P || !U)
    {
        free(P);
        *rc = 920;
        return NULL;
    }
    P->M = M;
    for (int h = 0; h < M->nk && !*rc; h++)
    {
        P->kind[h] = HCM_BLOCK_DIAG;
        /* its graph has about as many edges as levels, or more */
        if (M->nlev[h] > HCM_BLOCK_MIN_LEVELS && (size_t)M->nlev[h] < budget)
        {
            int skipped = 0;
            *rc = hcm_block_lap(M, h, P, U, &budget, &skipped);
        }
        if (!*rc && ctools_cancel_requested())
            *rc = 1;
    }
    hcm_unit_scratch_free(U, nu);
    if (*rc)
    {
        hcm_blocks_free(P);
        return NULL;
    }
    return P;
}

/* z = M^-1 r (m x K): every effect's block solved by itself. A block that
 * was factored by parts is solved after the others, one such block after
 * the other: there its solve may open a team for the parts, which inside
 * the loop over the effects one thread would run in turn (a solve by parts
 * with 12 threads takes a quarter of the time of one thread's). The values
 * are the same either way. */
static void hcm_blocks_apply(void *ctx, const ST_double *r, ST_double *z)
{
    const hcm_blocks *P = (const hcm_blocks *)ctx;
    const hcm_system *M = P->M;
    const int K = P->K, nk = M->nk;
#pragma omp parallel for schedule(dynamic, 1) if ((size_t)M->m * (size_t)K > HDFE_COEF_PARALLEL_MIN)
    for (int h = 0; h < nk; h++)
    {
        const ST_int off = M->D.off[h], n = M->nlev[h];
        const ST_double *RESTRICT rh = r + (size_t)off * K;
        ST_double *RESTRICT zh = z + (size_t)off * K;
        if (P->kind[h] == HCM_BLOCK_DIAG)
        {
            for (ST_int j = 0; j < n; j++)
            {
                const ST_double mj = M->minv[off + j];
                for (int k = 0; k < K; k++)
                    zh[(size_t)j * K + k] = mj * rh[(size_t)j * K + k];
            }
            continue;
        }
        memcpy(zh, rh, (size_t)n * (size_t)K * sizeof(ST_double));
        if (hdfe_lap_parts(P->lap[h]) == 0)
            hdfe_lap_solve(P->lap[h], zh, K);
    }
    for (int h = 0; h < nk; h++)
    {
        if (P->kind[h] != HCM_BLOCK_DIAG && hdfe_lap_parts(P->lap[h]) > 0)
            hdfe_lap_solve(P->lap[h], z + (size_t)M->D.off[h] * K, K);
    }
}

/* The system for one projection: nothing is kept. The caller adds the
 * layout of the sweep (hcm_bins_build) and the diagonal of S (hcm_diag)
 * once it knows that it iterates. */
static ST_retcode hcm_system_build(hcm_system *M, const HDFE_State *S)
{
    ST_retcode rc = hcm_system_open(M, S);
    if (rc)
        return rc;
    hdfe_coef_rows *D = &M->D;
    const ST_double *w = D->w;
    /* the rows in the order of B, their weights with them, and where each
     * came from: the iteration reads the columns in that order */
    hdfe_coef_fields moved;
    memset(&moved, 0, sizeof(moved));
    moved.dsrc = w;
    moved.want_order = 1;
    if ((rc = hcm_system_group(M, &moved)))
        return rc;
    M->gw_own = moved.ddst;
    M->gw = D->sorted ? w : M->gw_own;
    M->order_own = moved.order;
    M->order = M->order_own;

    if ((rc = hcm_system_alloc(M)))
        return rc;
    hcm_system_counts(M);
    return hcm_system_sweeps(M);
}

/* ========================================================================
 * The system kept between projections (hdfe_coef_plan)
 * ======================================================================== */

enum
{
    HCM_BUF_A0,
    HCM_BUF_G,
    HCM_BUF_BETA,
    HCM_BUF_DENSE,
    HCM_BUF_DEAD,
    HCM_BUF_PIN,
    HCM_BUF_PCG,
    HCM_BUF_SUMS,  /* hcm_dense()'s chunk matrices */
    HCM_BUF_LEVEL, /* its level sums, */
    HCM_BUF_LISTS, /* lists */
    HCM_BUF_MARKS, /* and marks */
    HCM_BUF_DIAG,  /* hcm_diag()'s sums */
    HCM_BUF_PART,  /* hcm_rhs()'s sums of squares */
    /* the reduced system (hdfe_coef_reduced.inc): the cells of B and the
     * large effect (levels of each, weights, and which levels of B), S_Ls,
     * the factor of S_ss with its fixed levels and their choice, the
     * diagonal, the cells' levels of B and weights by level of L, the sweep
     * of the two-effect system, the small effects' vectors and the reduced
     * right-hand side */
    HCM_BUF_R_CB,
    HCM_BUF_R_CL,
    HCM_BUF_R_CW,
    HCM_BUF_R_MOVER,
    HCM_BUF_R_SLS,
    HCM_BUF_R_SSS,
    HCM_BUF_R_DEAD,
    HCM_BUF_R_PIN,
    HCM_BUF_R_MINV,
    HCM_BUF_R_CROW,
    HCM_BUF_R_CVAL,
    HCM_BUF_R_SWEEP,
    HCM_BUF_R_SMALL,
    HCM_BUF_R_RHS,
    HCM_BUF_SWEEP, /* hcm_sweep_open(): private sums, cursors, du, pairs, tables, kept
                      rows, cell tables, */
    HCM_BUF_BINS = HCM_BUF_SWEEP + 7, /* and the bins */
    HCM_BUFS = HCM_BUF_BINS + HDFE_COEF_MAX_EFFECTS
};

typedef struct
{
    hcm_system M;
    hdfe_coef_rowplan R;
    hdfe_coef_buf buf[HCM_BUFS];
    /* the weights (hdfe_coef_plan_weights_id) that the values, the
     * diagonal of S and the dense factor are of; 0: unidentified */
    unsigned long long values_id, iterate_id, factor_id;
    const ST_double *values_w;
    ST_double weakest; /* of the dense factor */
    /* the block preconditioner of the weights blocks_id, made within
     * blocks_budget entries */
    hcm_blocks *blocks;
    unsigned long long blocks_id;
    size_t blocks_budget;
    /* The large kept effect of a reduced solve is fixed by the levels. */
    hc2_system reduced_graph;
    ST_int *reduced_perm;
    hdfe_coef_buf reduced_scratch;
    long long reduced_work;
    int short_rows;
    ST_int *by_level, *by_dest;
} hcm_kept;

static void hcm_kept_free(void *kept)
{
    hcm_kept *T = (hcm_kept *)kept;
    if (!T)
        return;
    hcm_blocks_free(T->blocks);
    hc2_system_free(&T->reduced_graph);
    free(T->reduced_perm);
    free(T->by_level);
    free(T->by_dest);
    hdfe_coef_buf_free(&T->reduced_scratch);
    hcm_system_free(&T->M);
    hdfe_coef_rowplan_free(&T->R);
    for (int i = 0; i < HCM_BUFS; i++)
        hdfe_coef_buf_free(&T->buf[i]);
    free(T);
}

/* The levels' part, once. NULL with *rc set on failure. */
static hcm_kept *hcm_kept_build(const HDFE_State *S, ST_retcode *rc)
{
    hcm_kept *T = (hcm_kept *)calloc(1, sizeof(*T));
    if (!T)
    {
        *rc = 920;
        return NULL;
    }
    hcm_system *M = &T->M;
    hdfe_coef_rows *D = &M->D;
    /* the rows in the order of B, and where each came from: the weights
     * follow by that order at every call */
    hdfe_coef_fields moved;
    memset(&moved, 0, sizeof(moved));
    moved.want_order = 1;
    if ((*rc = hcm_system_open(M, S)) || (*rc = hcm_system_group(M, &moved)))
        goto fail;
    M->order_own = moved.order;
    M->order = M->order_own;
    const ST_int N = D->N;
    if (!D->sorted)
    {
        M->gw_own = (ST_double *)malloc((size_t)N * sizeof(ST_double));
        if (!M->gw_own)
        {
            *rc = 920;
            goto fail;
        }
    }
    if ((*rc = hcm_system_alloc(M)) || (*rc = hcm_system_sweeps(M)))
        goto fail;
    return T;

fail:
    hcm_kept_free(T);
    return NULL;
}

/* The weights' part. With the id of the weights it has (see
 * hdfe_coef_plan_weights_id), what stands is not formed again. */
static void hcm_kept_values(hcm_kept *T, const HDFE_State *S, unsigned long long id)
{
    hcm_system *M = &T->M;
    const ST_double *RESTRICT w = S->weights;
    const ST_int N = M->D.N;
    if (id && T->values_id == id && T->values_w == w)
        return;
    T->values_id = T->iterate_id = T->factor_id = 0;
    M->D.w = w;
    /* With many short levels, gather the updated weights and sum
     * each level in the same pass. Each count keeps the grouped order.
     * Long or very uneven levels keep the parallel gather by row. */
    const int gather_counts = M->order && w && N > HDFE_COEF_PARALLEL_MIN &&
                              M->D.nB >= 256 && M->rows2 <= 512.0 * N;
    if (gather_counts)
    {
        const ST_int *RESTRICT order = M->order;
        ST_double *RESTRICT gw = M->gw_own;
        const ST_int *RESTRICT ptr = M->rowptr;
#pragma omp parallel for schedule(dynamic, 16)
        for (ST_int f = 0; f < M->D.nB; f++)
        {
            ST_double sum = 0;
            for (ST_int e = ptr[f]; e < ptr[f + 1]; e++)
            {
                const ST_double v = w[order[e]];
                gw[e] = v;
                sum += v;
            }
            M->invB[f] = sum > 0.0 ? 1.0 / sum : 0.0;
        }
        M->gw = gw;
    }
    else if (M->order && w)
    {
        const ST_int *RESTRICT order = M->order;
        ST_double *RESTRICT gw = M->gw_own;
#pragma omp parallel for schedule(static) if (N > HDFE_COEF_PARALLEL_MIN)
        for (ST_int e = 0; e < N; e++)
        {
            if (e + HDFE_COEF_PREFETCH < N)
                HDFE_COEF_PREFETCH_READ(w + order[e + HDFE_COEF_PREFETCH]);
            gw[e] = w[order[e]];
        }
        M->gw = gw;
    }
    else
        M->gw = w;
    if (!gather_counts)
        hcm_system_counts(M);
    T->values_id = id;
    T->values_w = w;
}

/* ========================================================================
 * S applied by a sweep over the rows, and the right-hand side
 * ======================================================================== */

/* The sweeps to come are of K columns. The cell tables, or without tables
 * the effects, whose K columns of coefficients do not fit in a core's cache
 * (more than HCM_PREFETCH_BYTES) have their entries for a row fetched
 * HCM_PREFETCH rows ahead. */
static void hcm_sweep_columns(hcm_sweep *W, int K)
{
    const hcm_system *M = W->M;
    const int n = M->nct ? M->nct : M->nk;
    W->K = K;
    W->ahead = 0;
    for (int x = 0; x < n; x++)
    {
        const size_t entries = (size_t)(M->nct ? M->ctcells[x] : M->nlev[x]);
        if (entries * (size_t)K * sizeof(ST_double) > HCM_PREFETCH_BYTES)
            W->ahead |= 1u << x;
    }
}

/* Row e's cells of the nt cell tables (NULL: there is none) */
HDFE_COEF_KERNEL const uint16_t *hcm_row_cells(const uint16_t *code, ST_int e, const int nt)
{
    return nt ? code + (size_t)e * nt : NULL;
}

/* Row e's entries of the cell tables (its cells are ci), or without tables
 * of the effects, that have a bit in ahead: the coefficients (in the tables
 * pc, or p; NULL: none) and the private sums; a binned effect's terms go to
 * its bins in order and need no fetch */
HDFE_COEF_KERNEL void hcm_prefetch(const hcm_system *M, ST_int e, const uint16_t *ci,
                                   const ST_double *pc, const ST_double *p, const ST_double *sums,
                                   const unsigned ahead, const int nt, const int np, const int K)
{
    for (int t = 0; t < nt; t++)
    {
        if (!(ahead >> t & 1))
            continue;
        if (pc)
            HDFE_COEF_PREFETCH_READ(pc + (size_t)ci[t] * K);
        HCM_PREFETCH_WRITE(sums + (size_t)ci[t] * K);
    }
    for (int h = 0; h < np; h++)
    {
        if (!(ahead >> h & 1))
            continue;
        const ST_int l = M->gk[h][e] - 1;
        if (p)
            HDFE_COEF_PREFETCH_READ(p + (size_t)(M->D.off[h] + l) * K);
        if (M->big[h] < 0)
            HCM_PREFETCH_WRITE(sums + (size_t)(M->soff[h] + l) * K);
    }
}

/* Row e's sum v (K values) of its kept levels' coefficients: of its cells
 * ci of the nt cell tables (pc), or of its levels of the np effects (p)
 * when there is no table */
HDFE_COEF_KERNEL void hcm_gather(const hcm_system *M, ST_int e, const uint16_t *RESTRICT ci,
                                 const ST_double *RESTRICT pc, const ST_double *RESTRICT p,
                                 ST_double *RESTRICT v, const int nt, const int np, const int K)
{
    if (nt > 0)
    {
        const ST_double *p0 = pc + (size_t)ci[0] * K;
        for (int k = 0; k < K; k++)
            v[k] = p0[k];
        for (int x = 1; x < nt; x++)
        {
            const ST_double *px = pc + (size_t)ci[x] * K;
            for (int k = 0; k < K; k++)
                v[k] += px[k];
        }
    }
    else
    {
        const ST_int *off = M->D.off;
        const ST_double *p0 = p + (size_t)(off[0] + M->gk[0][e] - 1) * K;
        for (int k = 0; k < K; k++)
            v[k] = p0[k];
        for (int h = 1; h < np; h++)
        {
            const ST_double *ph = p + (size_t)(off[h] + M->gk[h][e] - 1) * K;
            for (int k = 0; k < K; k++)
                v[k] += ph[k];
        }
    }
}

/* Chunk c's terms of S p: within each level f of B with two or more rows,
 * every row's sum v of its kept levels' coefficients less the weighted mean
 * of those sums, times the row's weight. nt: the cell tables (M->nct), or
 * 0 and np the kept effects; wt: whether the rows have weights. */
HDFE_COEF_KERNEL void hcm_apply_chunk(const hcm_sweep *W, int c, const ST_double *RESTRICT p,
                                      const int nt, const int np, const int wt, const int K)
{
    const hcm_system *M = W->M;
    const ST_int *RESTRICT rowptr = M->rowptr;
    const ST_double *RESTRICT gw = M->gw, *RESTRICT invB = M->invB;
    const uint16_t *RESTRICT code = M->code;
    ST_double *RESTRICT sums = W->buf + (size_t)c * W->stride;
    ST_double *RESTRICT keep = W->keep + (size_t)c * W->kstride;
    ST_int *RESTRICT cur = W->cur + (size_t)c * W->cstride;
    const ST_int keeps = W->keep_values / K;
    /* One table per effect has the same layout as the coefficients. */
    const ST_double *pc = M->nct == M->nk ? p : W->cells;
    const unsigned ahead = W->ahead;
    ST_double s[HDFE_COEF_KMAX], v[HDFE_COEF_KMAX];
    memset(sums, 0, (size_t)M->msweep * K * sizeof(ST_double));
    hcm_wave_cursors(W, c, cur);
    const ST_int a0 = M->ch_eng[c], a1 = M->ch_eng[c + 1];
    /* the rows before this one have entries fetched ahead; none: no row has */
    const ST_int elast = a1 > a0 && ahead ? rowptr[M->act[a1 - 1] + 1] : 0;
    for (ST_int a = a0; a < a1; a++)
    {
        const ST_int f = M->act[a];
        const ST_int e0 = rowptr[f], e1 = rowptr[f + 1];
        const int small = e1 - e0 <= keeps;
        for (int k = 0; k < K; k++)
            s[k] = 0.0;
        for (ST_int e = e0; e < e1; e++)
        {
            const uint16_t *RESTRICT ci = hcm_row_cells(code, e, nt);
            const ST_double we = wt ? gw[e] : 1.0;
            if (e + HCM_PREFETCH < elast)
                hcm_prefetch(M, e + HCM_PREFETCH, hcm_row_cells(code, e + HCM_PREFETCH, nt), pc, p,
                             sums, ahead, nt, np, K);
            hcm_gather(M, e, ci, pc, p, v, nt, np, K);
            for (int k = 0; k < K; k++)
                s[k] += we * v[k];
            if (small)
            {
                for (int k = 0; k < K; k++)
                    keep[(size_t)(e - e0) * K + k] = v[k];
            }
        }
        const ST_double ib = invB[f];
        for (int k = 0; k < K; k++)
            s[k] *= ib;
        for (ST_int e = e0; e < e1; e++)
        {
            const uint16_t *RESTRICT ci = hcm_row_cells(code, e, nt);
            const ST_double we = wt ? gw[e] : 1.0;
            if (small)
            {
                for (int k = 0; k < K; k++)
                    v[k] = keep[(size_t)(e - e0) * K + k];
            }
            else
                hcm_gather(M, e, ci, pc, p, v, nt, np, K);
            for (int k = 0; k < K; k++)
                v[k] = we * (v[k] - s[k]);
            hcm_emit(M, e, ci, v, sums, W->bins, cur, nt, np, K);
        }
    }
}

/* Run CALL with NT the number of cell tables, NP that of the kept effects
 * when there is no table (else 0) and WT whether the rows have weights.
 * HCM_SHAPE_REST: no table, or any number of them, in variables but for the
 * zero. HCM_SHAPE_DISPATCH: NT and WT constants for up to three tables (the
 * loops over the tables then have fixed trip counts, and rows without
 * weights no products with them). */
#define HCM_SHAPE_REST(M, CALL)                                                                    \
    case 0:                                                                                        \
    {                                                                                              \
        enum                                                                                       \
        {                                                                                          \
            NT = 0                                                                                 \
        };                                                                                         \
        const int NP = (M)->nk, WT = (M)->gw != NULL;                                              \
        CALL;                                                                                      \
    }                                                                                              \
    break;                                                                                         \
    default:                                                                                       \
    {                                                                                              \
        enum                                                                                       \
        {                                                                                          \
            NP = 0                                                                                 \
        };                                                                                         \
        const int NT = (M)->nct, WT = (M)->gw != NULL;                                             \
        CALL;                                                                                      \
    }                                                                                              \
    break;
#define HCM_SHAPE_CASE(M, n, CALL)                                                                 \
    case n:                                                                                        \
        if ((M)->gw)                                                                               \
        {                                                                                          \
            enum                                                                                   \
            {                                                                                      \
                NT = n,                                                                            \
                NP = 0,                                                                            \
                WT = 1                                                                             \
            };                                                                                     \
            CALL;                                                                                  \
        }                                                                                          \
        else                                                                                       \
        {                                                                                          \
            enum                                                                                   \
            {                                                                                      \
                NT = n,                                                                            \
                NP = 0,                                                                            \
                WT = 0                                                                             \
            };                                                                                     \
            CALL;                                                                                  \
        }                                                                                          \
        break;
#define HCM_SHAPE_DISPATCH(M, CALL)                                                                \
    switch ((M)->nct)                                                                              \
    {                                                                                              \
        HCM_SHAPE_CASE(M, 1, CALL)                                                                 \
        HCM_SHAPE_CASE(M, 2, CALL)                                                                 \
        HCM_SHAPE_CASE(M, 3, CALL)                                                                 \
        HCM_SHAPE_REST(M, CALL)                                                                    \
    }

/* Constants for batches of at most HCM_SHAPE_COLUMNS columns: a row's work
 * is then little beside what the loops over the tables add (8 to 14% of a
 * projection with one or three columns, 1% with eight; benchmarks/
 * benchmark_hdfe_coef.c, readme4 and readme5 at 10M and 25M rows) */
#define HCM_SHAPE_COLUMNS 4

/* Specialized table sweep for 20 observations per active unit.
 * Keep each unit's 20 coefficient sums local, and reuse the same
 * pair/triple of cell indices in the scatter. */
HDFE_COEF_KERNEL void hcm_apply20(const hcm_sweep *W, int c, const ST_double *p,
                                  const int nt, const int wt, const int K)
{
    const hcm_system *M = W->M;
    const ST_double *RESTRICT pc = M->nct == M->nk ? p : W->cells;
    ST_double *RESTRICT sums = W->buf + (size_t)c * W->stride;
    const ST_double *RESTRICT gw = M->gw;
    const ST_int *RESTRICT rowptr = M->rowptr;
    const uint16_t *RESTRICT code = M->code;
    const ST_int stop = M->ch_eng[c + 1];
    memset(sums, 0, (size_t)M->msweep * K * sizeof(*sums));
    for (ST_int a = M->ch_eng[c]; a < stop; ++a)
    {
        const ST_int f = M->act[a];
        const ST_int e0 = rowptr[f];
        const uint16_t *ids = code + (size_t)nt * e0;
        ST_double avg[5] = {0}, keep[20 * 5];
#if defined(__clang__)
#pragma clang loop unroll_count(4)
#endif
        for (int i = 0; i < 20; ++i)
        {
            const uint16_t *ci = ids + i * nt;
            const ST_double *x = pc + (size_t)ci[0] * K;
            const ST_double *y = pc + (size_t)ci[1] * K;
            const ST_double w = wt ? gw[e0 + i] : 1.0;
            for (int k = 0; k < K; k++)
            {
                ST_double v = x[k] + y[k];
                if (nt == 3)
                    v += pc[(size_t)ci[2] * K + k];
                keep[i * K + k] = v;
                avg[k] += w * v;
            }
        }
        const ST_double inv = M->invB[f];
        for (int k = 0; k < K; k++)
            avg[k] *= inv;
#if defined(__clang__)
#pragma clang loop unroll_count(4)
#endif
        for (int i = 0; i < 20; ++i)
        {
            const uint16_t *ci = ids + i * nt;
            const ST_double w = wt ? gw[e0 + i] : 1.0;
            ST_double *x = sums + (size_t)ci[0] * K;
            ST_double *y = sums + (size_t)ci[1] * K;
            for (int k = 0; k < K; k++)
            {
                const ST_double d = w * (keep[i * K + k] - avg[k]);
                x[k] += d;
                y[k] += d;
                if (nt == 3)
                    sums[(size_t)ci[2] * K + k] += d;
            }
        }
    }
}

/* Buffer each of the chunk's interleaved write streams locally. On
 * Apple silicon a run of 16 six-column terms can bypass the cache used
 * by the coefficient gathers. Keep at most 24 KiB per worker and leave
 * the last partial run to an ordinary copy. */
HDFE_COEF_KERNEL void hcm_stream_bin(ST_double *RESTRICT dst, const ST_double *RESTRICT src)
{
#if HCM_STREAM_STORES
    typedef double pair __attribute__((vector_size(16), aligned(8), may_alias));
    for (int j = 0; j < HCM_STREAM_ROWS * 6; j += 2)
        __builtin_nontemporal_store(*(const pair *)(src + j), (pair *)(dst + j));
#else
    memcpy(dst, src, HCM_STREAM_ROWS * 6 * sizeof(*dst));
#endif
}

typedef ST_double hcm_run[HCM_STREAM_ROWS * 6];

HDFE_COEF_KERNEL void hcm_stage(hcm_run *batch, int *used, ST_double *bins, ST_int *cur, ST_int b)
{
    if (++used[b] == HCM_STREAM_ROWS)
    {
        hcm_stream_bin(bins + (size_t)cur[b] * 6, batch[b]);
        cur[b] += HCM_STREAM_ROWS;
        used[b] = 0;
    }
}

HDFE_COEF_KERNEL void hcm_flush(hcm_run *batch, const int *used, ST_double *bins,
                                const ST_int *cur, ST_int nblk)
{
    for (ST_int b = 0; b < nblk; b++)
        if (used[b])
            memcpy(bins + (size_t)cur[b] * 6, batch[b], (size_t)used[b] * 6 * sizeof(*bins));
}

/* One binned first effect and up to three kept effects with private
 * sums. The order of additions for each entry stays that of hcm_apply_chunk. */
HDFE_COEF_KERNEL void hcm_apply_binned(const hcm_sweep *W, int c, const ST_double *p, const int nk,
                                       const int K, hcm_run *batch, const int compact,
                                       ST_double *energy, int retain, const ST_double *weights)
{
    const hcm_system *M = W->M;
    ST_double *RESTRICT sums = W->buf + (size_t)c * W->stride;
    ST_int *RESTRICT cur = W->cur + (size_t)c * W->cstride;
    const ST_int *RESTRICT first = M->gk[0];
    const ST_double *RESTRICT small = p + (size_t)M->nlev[0] * K;
    ST_double *RESTRICT bins = W->bins[0];
    const ST_int stop = M->ch_eng[c + 1];
    ST_double keep[64 * 6];
    /* A single private effect has at most 4096 levels. Save the
     * destination and bin while reading the direction, so emission
     * needs just one local code per row. */
    uint32_t dest[64];
    int used[HCM_STREAM_BINS];
    if (batch)
        memset(used, 0, sizeof(used));
    const int width = energy ? 1 : K;
    ST_double total[6] = {0};
    if (!energy || retain >= 0)
    {
        memset(sums, 0, (size_t)M->msweep * width * sizeof(ST_double));
        hcm_wave_cursors(W, c, cur);
    }
    for (ST_int a = M->ch_eng[c]; a < stop; ++a)
    {
        const ST_int f = M->act[a];
        const ST_int start = M->rowptr[f], end = M->rowptr[f + 1];
        ST_double avg[6] = {0};
        for (ST_int i = start; i < end; ++i)
        {
            const ST_int l = first[i] - 1;
            if (i < M->D.N - HCM_PREFETCH)
                HDFE_COEF_PREFETCH_READ(p + (size_t)(first[i + HCM_PREFETCH] - 1) * K);
            const ST_double *x = p + (size_t)l * K;
            ST_double v[6];
            for (int k = 0; k < K; ++k)
                v[k] = x[k];
            for (int h = 1; h < nk; h++)
            {
                const ST_int j = M->soff[h] + (M->gk[h][i] - 1);
                if (compact)
                    dest[i - start] = ((uint32_t)(l >> HCM_STREAM_SHIFT) << 12) | (uint32_t)j;
                const ST_double *y = small + (size_t)j * K;
                for (int k = 0; k < K; ++k)
                    v[k] += y[k];
            }
            for (int k = 0; k < K; ++k)
            {
                keep[(i - start) * K + k] = v[k];
                avg[k] += (weights ? weights[i] : 1.0) * v[k];
            }
        }
        for (int k = 0; k < K; ++k)
            avg[k] *= M->invB[f];
        /* p' S p is the weighted squared norm of the row directions
         * less their group means. Center before squaring, even for nearly
         * constant directions. Only a continuing column needs bins. */
        if (energy)
        {
            ST_double ss[6] = {0};
            for (ST_int i = start; i < end; ++i)
            {
                const ST_double *t = keep + (i - start) * K;
                const ST_double wi = weights ? weights[i] : 1.0;
                for (int k = 0; k < K; ++k)
                {
                    const ST_double v = t[k] - avg[k];
                    ss[k] += wi * v * v;
                }
                if (retain >= 0)
                {
                    const ST_double v = wi * (t[retain] - avg[retain]);
                    const ST_int b = (first[i] - 1) >> M->bin_shift;
                    bins[cur[b]++] = v;
                    for (int h = 1; h < nk; ++h)
                        sums[M->soff[h] + (M->gk[h][i] - 1)] += v;
                }
            }
            for (int k = 0; k < K; ++k)
                total[k] += ss[k];
            continue;
        }
        for (ST_int i = start; i < end; ++i)
        {
            const ST_int b = compact ? (ST_int)(dest[i - start] >> 12)
                                     : (first[i] - 1) >> M->bin_shift;
            ST_double *x = batch ? batch[b] + used[b] * 6 : bins + (size_t)cur[b]++ * K;
            ST_double v[6];
            for (int k = 0; k < K; ++k)
            {
                v[k] = (weights ? weights[i] : 1.0) * (keep[(i - start) * K + k] - avg[k]);
                x[k] = v[k];
            }
            if (batch)
                hcm_stage(batch, used, bins, cur, b);
            for (int h = 1; h < nk; h++)
            {
                const ST_int j = compact ? (ST_int)(dest[i - start] & 4095)
                                         : M->soff[h] + (M->gk[h][i] - 1);
                ST_double *y = sums + (size_t)j * K;
                for (int k = 0; k < K; ++k)
                    y[k] += v[k];
            }
        }
    }
    if (energy)
        memcpy(energy, total, (size_t)K * sizeof(*total));
    if (batch)
        hcm_flush(batch, used, bins, cur, M->nblk[0]);
}

/* Even a split bin buffer can hold one column for all rows. Store the
 * energies in the idle per-chunk scratch and fold them in chunk order.
 * A sole direction in a wider batch packs into q. */
static void hcm_finish(void *ctx, const ST_double *p, ST_double *q, ST_double *energy, int single,
                       int retain)
{
    hcm_sweep wave = *(const hcm_sweep *)ctx;
    const hcm_system *M = wave.M;
    const int K = single >= 0 ? 1 : wave.K;
    wave.step = 0;
    hcm_set_wave(&wave, 0);
    if (single >= 0 && wave.K > 1)
    {
        for (ST_int j = 0; j < M->m; j++)
            q[j] = p[(size_t)j * wave.K + single];
        p = q;
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (int c = 0; c < M->ench; ++c)
    {
        ST_double *part = wave.keep + (size_t)c * wave.kstride;
        HDFE_COEF_K_DISPATCH(K, {
            if (KK <= 6)
            {
                if (M->nk == 2)
                    hcm_apply_binned(&wave, c, p, 2, KK, NULL, 0, part, retain, M->gw);
                else
                    hcm_apply_binned(&wave, c, p, M->nk, KK, NULL, 0, part, retain, M->gw);
            }
        })
    }
    memset(energy, 0, (size_t)wave.K * sizeof(*energy));
    hcm_table_sum(wave.keep, wave.kstride, M->ench, energy + (single >= 0 ? single : 0), K);
    if (retain < 0)
        memset(q, 0, (size_t)M->m * wave.K * sizeof(*q));
    else
    {
        hcm_sweep_sums(&wave, q, 1, 1, 1, 0);
        for (ST_int j = M->m; j-- > 0;)
        {
            const ST_double value = q[j];
            for (int k = 0; k < wave.K; ++k)
                q[(size_t)j * wave.K + k] = k == retain ? value : 0.0;
        }
    }
}

/* Allocate the staging area only for the six-column sweep. */
static void hcm_apply_streamed(const hcm_sweep *W, int c, const ST_double *p)
{
    hcm_run batch[HCM_STREAM_BINS];
    if (W->M->nk == 2 && W->M->bin_shift == HCM_STREAM_SHIFT && W->scattered)
        hcm_apply_binned(W, c, p, 2, 6, batch, 1, NULL, -1, NULL);
    else if (W->M->nk == 2)
        hcm_apply_binned(W, c, p, 2, 6, batch, 0, NULL, -1, NULL);
    else if (W->M->nk == 3)
        hcm_apply_binned(W, c, p, 3, 6, batch, 0, NULL, -1, NULL);
    else
        hcm_apply_binned(W, c, p, 4, 6, batch, 0, NULL, -1, NULL);
}

HDFE_COEF_KERNEL void hcm_apply_shape(const hcm_sweep *W, int c, const ST_double *p, const int K)
{
    const hcm_system *M = W->M;
    if (K <= 6 && hcm_bin_shape(M))
    {
        if (HCM_STREAM_STORES && K == 6 && W->step && M->nblk[0] <= HCM_STREAM_BINS)
            hcm_apply_streamed(W, c, p);
        else if (M->nk == 2)
            hcm_apply_binned(W, c, p, 2, K, NULL, 0, NULL, -1, M->gw);
        else if (M->nk == 3)
            hcm_apply_binned(W, c, p, 3, K, NULL, 0, NULL, -1, M->gw);
        else
            hcm_apply_binned(W, c, p, 4, K, NULL, 0, NULL, -1, M->gw);
    }
    else if (K <= 5 && (M->nct == 2 || M->nct == 3) && M->maxrows == 20 &&
             M->nnz_act == 20LL * M->nact && !W->ahead)
    {
        switch (M->nct)
        {
            HCM_SHAPE_CASE(M, 2, hcm_apply20(W, c, p, NT, WT, K))
            HCM_SHAPE_CASE(M, 3, hcm_apply20(W, c, p, NT, WT, K))
        }
    }
    else if (K <= 6 && !M->nct && M->nk == 2)
        hcm_apply_chunk(W, c, p, 0, 2, M->gw != NULL, K);
    else if (K <= 5 && !M->nct && M->nk == 3)
        hcm_apply_chunk(W, c, p, 0, 3, M->gw != NULL, K);
    else if (K <= 5 && M->nct == 4)
        hcm_apply_chunk(W, c, p, 4, 0, M->gw != NULL, K);
    else if (K <= HCM_SHAPE_COLUMNS)
    {
        HCM_SHAPE_DISPATCH(M, hcm_apply_chunk(W, c, p, NT, NP, WT, K))
    }
    else
    {
        switch (M->nct)
        {
            HCM_SHAPE_REST(M, hcm_apply_chunk(W, c, p, NT, NP, WT, K))
        }
    }
}

/* q = S p (both m x K) */
static void hcm_apply(void *ctx, const ST_double *p, ST_double *q)
{
    const hcm_sweep *W = (const hcm_sweep *)ctx;
    const hcm_system *M = W->M;
    const int width = W->K, nk = M->nk, nch = M->ench;
    /* PCG zeros a column's direction once it has converged. Check the
     * whole column before omitting it, including on a warm start. */
    int K = width, live[HDFE_COEF_KMAX];
    if (width > 1 && (W->step || (M->nct && M->m <= M->nnz_act / 32)))
    {
        K = 0;
        for (int k = 0; k < width; k++)
        {
            ST_int j = 0;
            while (j < M->m && p[(size_t)j * width + k] == 0.0)
                j++;
            if (j < M->m)
                live[K++] = k;
        }
        /* Two waves reserve six columns for the larger half of the
         * active rows. Up to three live columns fit all rows at once.
         * Otherwise the first reduction would overwrite packed p in q
         * before the second wave could read it. */
        if (W->step && K > 3)
            K = width;
        if (!K)
        {
            memset(q, 0, (size_t)M->m * width * sizeof(*q));
            return;
        }
    }
    const int par = (size_t)M->nnz_act * (size_t)K * (size_t)nk > HDFE_COEF_PARALLEL_MIN;
    if (K < width)
    {
        /* Shared tables expand the direction before writing q. With
         * one table per effect the cells themselves are spare. */
        ST_double *packed = M->nct == M->nk ? W->cells : q;
        for (ST_int j = 0; j < M->m; j++)
            for (int k = 0; k < K; k++)
                packed[(size_t)j * K + k] = p[(size_t)j * width + live[k]];
        p = packed;
    }
    if (M->nct != M->nk)
        hcm_cells_expand(W, p, K);
    for (int lo = 0; lo < nch;)
    {
        hcm_sweep wave = *W;
        if (K < width)
            wave.step = 0;
        hcm_set_wave(&wave, lo);
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
        for (int c = wave.lo; c < wave.hi; c++)
        {
            HDFE_COEF_K_DISPATCH(K, hcm_apply_shape(&wave, c, p, KK))
        }
        hcm_sweep_sums(&wave, q, K, par, 1, 0);
        lo = wave.hi;
    }
    if (K < width)
    {
        /* Every packed index is at or below its destination. */
        for (ST_int j = M->m; j-- > 0;)
        {
            int src = K;
            for (int k = width; k-- > 0;)
                q[(size_t)j * width + k] =
                    src && k == live[src - 1] ? q[(size_t)j * K + --src] : 0.0;
        }
    }
}

/* In a large shuffled projection the grouped gather can fetch six cache
 * lines for six doubles. Transpose each complete six-row tile in place
 * so those doubles are adjacent. The same operation restores the columns;
 * the last zero to five rows stay column-major throughout. */
HDFE_COEF_KERNEL void hcm_transpose_range(ST_double *X, size_t N, size_t lo, size_t hi)
{
    for (size_t i = lo; hi - i >= 6; i += 6)
    {
        ST_double tile[6][6];
        for (int k = 0; k < 6; k++)
            for (int j = 0; j < 6; j++)
                tile[j][k] = X[(size_t)k * N + i + j];
        for (int k = 0; k < 6; k++)
            memcpy(X + (size_t)k * N + i, tile[k], sizeof(tile[k]));
    }
}

/* On the return pass, consume each block while its columns are hot.
 * With no coefficients this is just the transpose, also used on error. */
static void hcm_transpose_tiles(const hdfe_coef_rows *D, ST_double *X, const ST_double *a,
                                const ST_double *beta)
{
    const ST_int N = D->N, rows = 6 * HCM_GATHER_ROWS;
    const ST_int blocks = 1 + (N - 1) / rows;
#pragma omp parallel for schedule(dynamic, 1)
    for (ST_int b = 0; b < blocks; ++b)
    {
        const ST_int lo = b * rows, hi = N - lo > rows ? lo + rows : N;
        hcm_transpose_range(X, N, lo, hi);
        if (a)
        {
            if (D->nk == 2)
                hdfe_coef_residual_block(D, X, lo, hi, a, beta, 2, 6);
            else if (D->nk == 3)
                hdfe_coef_residual_block(D, X, lo, hi, a, beta, 3, 6);
            else
                hdfe_coef_residual_block(D, X, lo, hi, a, beta, D->nk, 6);
        }
    }
}

HDFE_COEF_KERNEL size_t hcm_tile_row(size_t i, size_t N)
{
    return (i % 6) * N + (i - i % 6);
}

/* Gather a window independently of the group lengths so many random
 * reads can be outstanding together. Only the incomplete tile at the end
 * still needs six separate loads. */
HDFE_COEF_KERNEL void hcm_gather6(const ST_double *RESTRICT X, size_t N,
                                  const ST_int *RESTRICT order, ST_int lo, ST_int hi,
                                  ST_int stop, ST_double *RESTRICT keep)
{
    const size_t full = N - N % 6;
    for (ST_int e = lo; e < hi; e++)
    {
        if (stop - e > HCM_GATHER_AHEAD)
        {
            const size_t next = (size_t)order[e + HCM_GATHER_AHEAD];
            if (next < full)
                HDFE_COEF_PREFETCH_READ(X + hcm_tile_row(next, N));
        }
        const size_t i = (size_t)order[e];
        ST_double *row = keep + (e - lo) * 6;
        if (i < full)
            memcpy(row, X + hcm_tile_row(i, N), 6 * sizeof(*row));
        else
            for (int k = 0; k < 6; k++)
                row[k] = X[(size_t)k * N + i];
    }
}

/* Chunk c's part of the right-hand side: the means a0 of the K columns X
 * (column-major, in the rows' own order) over each level of B with two or
 * more rows, the terms w (x - a0) of its rows, and their sums of squares:
 * ss[k] of w (x - a0)^2, ss[K + k] of w x^2. nt, np and wt as in
 * hcm_apply_chunk(). */
HDFE_COEF_KERNEL void hcm_rhs_chunk(const hcm_sweep *W, int c, const ST_double *RESTRICT X,
                                    ST_double *RESTRICT a0, ST_double *RESTRICT ss, const int nt,
                                    const int np, const int wt, const int K, const int short_groups,
                                    const int packed, hcm_run *batch)
{
    const hcm_system *M = W->M;
    const ST_int *RESTRICT rowptr = M->rowptr;
    const ST_int *RESTRICT order = batch && !packed ? NULL : M->order;
    const ST_double *RESTRICT gw = M->gw, *RESTRICT invB = M->invB;
    const uint16_t *RESTRICT code = M->code;
    const size_t N = (size_t)M->D.N;
    ST_double *RESTRICT sums = W->buf + (size_t)c * W->stride;
    ST_double *RESTRICT keep = W->keep + (size_t)c * W->kstride;
    ST_int *RESTRICT cur = W->cur + (size_t)c * W->cstride;
    const ST_int keeps = W->keep_values / K;
    const unsigned ahead = short_groups ? 0 : W->ahead;
    ST_double s[HDFE_COEF_KMAX], t[HDFE_COEF_KMAX];
    memset(sums, 0, (size_t)M->msweep * K * sizeof(ST_double));
    for (int k = 0; k < 2 * K; k++)
        ss[k] = 0.0;
    int used[HCM_STREAM_BINS];
    if (batch)
        memset(used, 0, sizeof(used));
    hcm_wave_cursors(W, c, cur);
    const ST_int ch0 = M->ch_eng[c], ch1 = M->ch_eng[c + 1];
    const ST_int elast = ch1 > ch0 ? rowptr[M->act[ch1 - 1] + 1] : 0;
    ST_int lo = 0, hi = 0;
    for (ST_int a = ch0; a < ch1; a++)
    {
        const ST_int f = M->act[a];
        const ST_int e0 = rowptr[f], e1 = rowptr[f + 1];
        /* A streamed group in input order can reread the same short
         * span of each column directly. Packed rows must use keep. */
        const int small = batch ? packed : (short_groups || e1 - e0 <= keeps);
        for (int k = 0; k < K; k++)
            s[k] = 0.0;
        /* Start a fresh window at a group boundary. A partial group
         * from the preceding window has not yet contributed to any sum. */
        if (packed && e1 > hi)
        {
            lo = e0;
            hi = elast - lo > HCM_GATHER_ROWS ? lo + HCM_GATHER_ROWS : elast;
            hcm_gather6(X, N, order, lo, hi, elast, keep);
        }
        ST_double *rows = packed ? keep + (e0 - lo) * 6 : keep;
        for (ST_int e = e0; e < e1; e++)
        {
            if (packed)
            {
                for (int k = 0; k < K; k++)
                    s[k] += rows[(e - e0) * K + k];
                continue;
            }
            const size_t i = order ? (size_t)order[e] : (size_t)e;
            const ST_double we = wt ? gw[e] : 1.0;
            if (e + HCM_PREFETCH < elast)
            {
                if (ahead)
                    hcm_prefetch(M, e + HCM_PREFETCH, hcm_row_cells(code, e + HCM_PREFETCH, nt),
                                 NULL, NULL, sums, ahead, nt, np, K);
                if (order)
                {
                    /* the columns in the rows' own order: read in no order */
                    const size_t ia = (size_t)order[e + HCM_PREFETCH];
                    for (int k = 0; k < K; k++)
                        HDFE_COEF_PREFETCH_READ(X + (size_t)k * N + ia);
                }
            }
            for (int k = 0; k < K; k++)
            {
                const ST_double x = X[(size_t)k * N + i];
                s[k] += we * x;
                if (small)
                    keep[(size_t)(e - e0) * K + k] = x;
            }
        }
        ST_double *af = a0 + (size_t)f * K;
        const ST_double ib = invB[f];
        for (int k = 0; k < K; k++)
            af[k] = s[k] * ib;
        for (ST_int e = e0; e < e1; e++)
        {
            const size_t i = order ? (size_t)order[e] : (size_t)e;
            const ST_double we = wt ? gw[e] : 1.0;
            for (int k = 0; k < K; k++)
            {
                const ST_double x = small ? rows[(size_t)(e - e0) * K + k] : X[(size_t)k * N + i];
                const ST_double d = x - af[k];
                t[k] = we * d;
                ss[k] += t[k] * d;
                ss[K + k] += we * x * x;
            }
            if (batch)
            {
                const ST_int b = (M->gk[0][e] - 1) >> HCM_STREAM_SHIFT;
                memcpy(batch[b] + 6 * used[b], t, 6 * sizeof(*t));
                hcm_stage(batch, used, W->bins[0], cur, b);
                ST_double *y = sums + (size_t)(M->gk[1][e] - 1) * 6;
                for (int k = 0; k < 6; k++)
                    y[k] += t[k];
            }
            else
                hcm_emit(M, e, hcm_row_cells(code, e, nt), t, sums, W->bins, cur, nt, np, K);
        }
    }
    if (batch)
        hcm_flush(batch, used, W->bins[0], cur, M->nblk[0]);
}

/* Reuse the sweep buffer layout with one binned and one private effect.
 * Specialize both the windowed gather and the already grouped read. */
static void hcm_rhs_streamed(const hcm_sweep *W, int c, const ST_double *X, ST_double *a0,
                             ST_double *ss, int packed)
{
    hcm_run batch[HCM_STREAM_BINS];
    if (packed)
        hcm_rhs_chunk(W, c, X, a0, ss, 0, 2, 0, 6, 1, 1, batch);
    else
        hcm_rhs_chunk(W, c, X, a0, ss, 0, 2, 0, 6, 1, 0, batch);
}

/* One pass over the rows: the number of tables stays a variable */
HDFE_COEF_KERNEL void hcm_rhs_shape(const hcm_sweep *W, int c, const ST_double *X, ST_double *a0,
                                    ST_double *ss, const int K)
{
    const hcm_system *M = W->M;
    if (K <= 3 && (M->nct == 2 || M->nct == 3) && M->maxrows <= W->keep_values / K &&
        !W->ahead)
    {
        switch (M->nct)
        {
            HCM_SHAPE_CASE(M, 2, hcm_rhs_chunk(W, c, X, a0, ss, NT, NP, WT, K, 1, 0, NULL))
            HCM_SHAPE_CASE(M, 3, hcm_rhs_chunk(W, c, X, a0, ss, NT, NP, WT, K, 1, 0, NULL))
        }
        return;
    }
    if (K <= 6 && !M->nct && M->nbig == 1 && M->big[0] == 0 && M->msmall <= 4096 &&
        M->maxrows <= W->keep_values / K)
    {
        switch (M->nk)
        {
        case 2:
            hcm_rhs_chunk(W, c, X, a0, ss, 0, 2, M->gw != NULL, K, 1, 0, NULL);
            return;
        case 3:
            hcm_rhs_chunk(W, c, X, a0, ss, 0, 3, M->gw != NULL, K, 1, 0, NULL);
            return;
        case 4:
            hcm_rhs_chunk(W, c, X, a0, ss, 0, 4, M->gw != NULL, K, 1, 0, NULL);
            return;
        }
    }
    switch (M->nct)
    {
        HCM_SHAPE_REST(M, hcm_rhs_chunk(W, c, X, a0, ss, NT, NP, WT, K, 0, 0, NULL))
    }
}

/* Levels of B per block of hcm_rhs_single() */
#define HCM_SINGLE_BLOCK 65536

/* The levels of B with at most one row, levels f0..f1-1: their means (the
 * row's value, or 0 for a level without rows) and the sums of squares of
 * their rows, as in hcm_rhs_chunk() */
HDFE_COEF_KERNEL void hcm_rhs_single(const hcm_system *M, ST_int f0, ST_int f1,
                                     const ST_double *RESTRICT X, ST_double *RESTRICT a0,
                                     ST_double *RESTRICT ss, const int K)
{
    const ST_int *RESTRICT rowptr = M->rowptr, *RESTRICT order = M->order;
    const ST_double *RESTRICT gw = M->gw, *RESTRICT invB = M->invB;
    const size_t N = (size_t)M->D.N;
    for (int k = 0; k < 2 * K; k++)
        ss[k] = 0.0;
    for (ST_int f = f0; f < f1; f++)
    {
        const ST_int e0 = rowptr[f], rows = rowptr[f + 1] - e0;
        if (rows >= 2)
            continue;
        ST_double *af = a0 + (size_t)f * K;
        if (rows == 0)
        {
            for (int k = 0; k < K; k++)
                af[k] = 0.0;
            continue;
        }
        const size_t i = order ? (size_t)order[e0] : (size_t)e0;
        const ST_double we = gw ? gw[e0] : 1.0, ib = invB[f];
        for (int k = 0; k < K; k++)
        {
            const ST_double x = X[(size_t)k * N + i];
            af[k] = we * x * ib;
            const ST_double d = x - af[k];
            ss[k] += we * d * d;
            ss[K + k] += we * x * x;
        }
    }
}

/* The right-hand side of the K columns X (column-major, rows in their own
 * order): a0 (nB x K) the levels' means of B, g (m x K) = Dk' W M_B X, f0
 * the sums of squares of the B-demeaned columns and scale those of the raw
 * ones. part: (ench + single blocks) x 2K doubles of scratch. Returns
 * one when the caller must restore the six-column tiles. */
static int hcm_rhs(hcm_sweep *W, ST_double *X, int K, ST_double *a0, ST_double *g,
                    ST_double *f0, ST_double *scale, ST_double *part)
{
    const hcm_system *M = W->M;
    const int nch = M->ench;
    const ST_int nB = M->D.nB;
    const ST_int nsb = (nB + HCM_SINGLE_BLOCK - 1) / HCM_SINGLE_BLOCK;
    const int par = (size_t)M->D.N * (size_t)K > HDFE_COEF_PARALLEL_MIN;
    hcm_sweep_columns(W, K);
    /* The two-wave setup guarantees one binned effect, no cell tables
     * and unit weights. Every active group must fit in keep so the
     * second loop never rereads X in column order. */
    const int packed = W->scattered && K == 6 && M->maxrows <= W->keep_values / K;
    if (packed)
        hcm_transpose_tiles(&M->D, X, NULL, NULL);
    for (int lo = 0; lo < nch;)
    {
        hcm_sweep wave = *W;
        hcm_set_wave(&wave, lo);
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
        for (int c = wave.lo; c < wave.hi; c++)
        {
            ST_double *ss = part + (size_t)c * 2 * K;
            if (HCM_STREAM_STORES && K == 6 && W->step && M->nk == 2 &&
                M->bin_shift == HCM_STREAM_SHIFT && (packed || !M->order))
                hcm_rhs_streamed(&wave, c, X, a0, ss, packed);
            else if (packed)
                hcm_rhs_chunk(&wave, c, X, a0, ss, 0, M->nk, 0, 6, 1, 1, NULL);
            else
                HDFE_COEF_K_DISPATCH(K, hcm_rhs_shape(&wave, c, X, a0, ss, KK))
        }
        hcm_sweep_sums(&wave, g, K, par, 1, 0);
        lo = wave.hi;
    }
    /* Singletons still read X in column order. Otherwise the solver
     * needs only the means and right-hand side until the residual. */
    const int deferred = packed && M->nnz_act == M->D.N;
    if (packed && !deferred)
        hcm_transpose_tiles(&M->D, X, NULL, NULL);
#pragma omp parallel for schedule(dynamic, 1) if (par && nsb > 1)
    for (ST_int b = 0; b < nsb; b++)
    {
        const ST_int f1 = nB - b * HCM_SINGLE_BLOCK > HCM_SINGLE_BLOCK ? (b + 1) * HCM_SINGLE_BLOCK
                                                                       : nB;
        HDFE_COEF_K_DISPATCH(K, hcm_rhs_single(M, b * HCM_SINGLE_BLOCK, f1, X, a0,
                                               part + ((size_t)nch + (size_t)b) * 2 * K, KK))
    }

    for (int k = 0; k < K; k++)
    {
        ST_double centred = 0.0, raw = 0.0;
        for (ST_int c = 0; c < (ST_int)nch + nsb; c++)
        {
            centred += part[(size_t)c * 2 * K + k];
            raw += part[(size_t)c * 2 * K + K + k];
        }
        f0[k] = centred;
        scale[k] = raw;
    }
    return deferred;
}

/* a[f] -= (sum over the rows of level f of w * the row's coefficients) / n_f:
 * the coefficients of a row's cells of the nt cell tables (bc), or of its
 * levels of the np effects (beta) when there is no table */
HDFE_COEF_KERNEL void hcm_rows_eliminated(const hcm_system *M, ST_int f0, ST_int f1,
                                          const ST_double *RESTRICT beta,
                                          const ST_double *RESTRICT bc, ST_double *RESTRICT a,
                                          const int nt, const int np, const int K,
                                          const int weighted)
{
    const ST_int *RESTRICT rowptr = M->rowptr;
    const ST_double *RESTRICT gw = M->gw;
    const uint16_t *RESTRICT code = M->code;
    const ST_int *off = M->D.off;
    ST_double s[HDFE_COEF_KMAX];
    /* A sum has a long dependency chain, especially with several
     * tables per row. For equally sized groups, advance four independent
     * sums together. Each still visits rows and tables in the same order.
     * maxrows bounds every group, so equality proves the common stride. */
    const ST_int width = M->maxrows;
    if ((nt == 2 || nt == 3) && K <= 3 && width >= 32 &&
        (long long)width * M->D.nB == M->D.N)
    {
        enum { batch = 4 };
        for (; f1 - f0 >= batch; f0 += batch)
        {
            ST_double sum[batch][3] = {0};
            for (ST_int i = 0; i < width; i++)
                for (int j = 0; j < batch; j++)
                {
                    const ST_int e = (f0 + j) * width + i;
                    const uint16_t *ci = code + (size_t)e * nt;
                    for (int x = 0; x < nt; x++)
                    {
                        const ST_double *bj = bc + (size_t)ci[x] * K;
                        for (int k = 0; k < K; k++)
                            sum[j][k] += (weighted ? gw[e] : 1.0) * bj[k];
                    }
                }
            for (int j = 0; j < batch; j++)
                for (int k = 0; k < K; k++)
                    a[(size_t)(f0 + j) * K + k] -= sum[j][k] * M->invB[f0 + j];
        }
    }
    for (ST_int f = f0; f < f1; f++)
    {
        for (int k = 0; k < K; k++)
            s[k] = 0.0;
        for (ST_int e = rowptr[f]; e < rowptr[f + 1]; e++)
        {
            const ST_double we = weighted ? gw[e] : 1.0;
            for (int x = 0; x < nt; x++)
            {
                const ST_double *bj = bc + (size_t)code[(size_t)e * nt + x] * K;
                for (int k = 0; k < K; k++)
                    s[k] += we * bj[k];
            }
            for (int h = 0; h < np; h++)
            {
                const ST_double *bj = beta + (size_t)(off[h] + M->gk[h][e] - 1) * K;
                for (int k = 0; k < K; k++)
                    s[k] += we * bj[k];
            }
        }
        ST_double *af = a + (size_t)f * K;
        const ST_double ib = M->invB[f];
        for (int k = 0; k < K; k++)
            af[k] -= s[k] * ib;
    }
}

/* W: the sweep of the system, with its scratch when it iterates; without
 * (the dense factor needs none), every effect is read by its levels */
HDFE_COEF_KERNEL void hcm_eliminated_shape(const hcm_system *M, ST_int f0, ST_int f1,
                                           const ST_double *beta, const ST_double *bc,
                                           ST_double *a0, const int nt, const int np, const int K)
{
    if (K <= 3 && (nt == 2 || nt == 3))
    {
        switch (nt)
        {
            HCM_SHAPE_CASE(M, 2, hcm_rows_eliminated(M, f0, f1, beta, bc, a0, NT, NP, K, WT))
            HCM_SHAPE_CASE(M, 3, hcm_rows_eliminated(M, f0, f1, beta, bc, a0, NT, NP, K, WT))
        }
        return;
    }
    if (K <= 6 && !nt && !M->gw)
    {
        switch (np)
        {
        case 2:
            hcm_rows_eliminated(M, f0, f1, beta, NULL, a0, 0, 2, K, 0);
            return;
        case 3:
            hcm_rows_eliminated(M, f0, f1, beta, NULL, a0, 0, 3, K, 0);
            return;
        case 4:
            hcm_rows_eliminated(M, f0, f1, beta, NULL, a0, 0, 4, K, 0);
            return;
        }
    }
    hcm_rows_eliminated(M, f0, f1, beta, bc, a0, nt, np, K, M->gw != NULL);
}

/* For a grouped six-column sweep with two kept effects, the rows
 * covered by a tile are contiguous. If given the columns, subtract
 * their fit while the tile's coefficients are still local. */
static void hcm_eliminated(const hcm_sweep *W, int K, ST_double *a0, const ST_double *beta,
                           ST_double *col)
{
    const hcm_system *M = W->M;
    const ST_int nB = M->D.nB;
    const int tile = nB < 4096 ? 16 : nB < 16384 ? 64 : 512;
    const ST_int nbB = nB / tile + (nB % tile != 0);
    const int nt = W->cells ? M->nct : 0, np = nt ? 0 : M->nk;
    if (nt)
        hcm_cells_expand(W, beta, K);
#pragma omp parallel for schedule(dynamic,                                                         \
                                      1) if ((size_t)M->D.N * (size_t)K > HDFE_COEF_PARALLEL_MIN)
    for (ST_int blk = 0; blk < nbB; blk++)
    {
        const ST_int f0 = blk * tile, f1 = nB - f0 > tile ? f0 + tile : nB;
        HDFE_COEF_K_DISPATCH(K, hcm_eliminated_shape(M, f0, f1, beta, W->cells, a0, nt, np, KK))
        if (col)
            hdfe_coef_residual_block(&M->D, col, M->rowptr[f0], M->rowptr[f1], a0, beta, 2, 6);
    }
}

/* ========================================================================
 * Dense S
 * ======================================================================== */

/*
 * The rank-one terms that n levels of B held back (hcm_dense_chunk_body)
 * still owe: for every pair of levels of the same kept effect, j2 < j1,
 * B[j1][j2] -= u[j1] u[j2] / n_f, level after level in their order. U holds
 * the levels' sums u (m each, one after the other) and is zeroed again; ib
 * their 1 / n_f.
 */
HDFE_COEF_KERNEL void hcm_dense_held(const hcm_system *M, const ST_double *ib, int n,
                                     ST_double *RESTRICT B, ST_double *RESTRICT U)
{
    const ST_int m = M->m;
    const ST_int *off = M->D.off;
    ST_double l[HDFE_COEF_ROW_BATCH];
    for (int h = 0; h < M->nk; h++)
    {
        const ST_int first = off[h];
        for (ST_int j1 = first + 1; j1 < off[h + 1]; j1++)
        {
            int any = 0;
            for (int x = 0; x < n; x++)
            {
                l[x] = -(U[(size_t)x * m + j1] * ib[x]);
                any |= l[x] != 0.0;
            }
            if (any)
            {
                /* Permit vector updates past the last off-diagonal
                 * entry. Only the diagonal there is used again. */
                ST_double *RESTRICT row = B + (size_t)j1 * m;
                const ST_double d = row[j1];
                hdfe_coef_rows_add(row + first, U + first, m, l, n, j1 - first, m - first);
                row[j1] = d;
            }
        }
    }
    memset(U, 0, (size_t)n * (size_t)m * sizeof(ST_double));
}

/* One rank-one update on the n occupied levels, in ascending order.
 * Four rows share the same indirect column lookups up to the first
 * diagonal. Finish the small triangle between their diagonals separately. */
HDFE_COEF_KERNEL void hcm_dense_sparse(ST_double *RESTRICT B, ST_int m,
                                       const ST_int *RESTRICT order, const ST_double *RESTRICT us,
                                       ST_int n, ST_double ib)
{
    ST_int x = 0;
    for (; x + 4 <= n; x += 4)
    {
        ST_double *row[4], v[4];
        for (int t = 0; t < 4; t++)
        {
            row[t] = B + (size_t)order[x + t] * m;
            v[t] = us[x + t] * ib;
        }
        for (ST_int y = 0; y <= x; y++)
            for (int t = 0; t < 4; t++)
                row[t][order[y]] -= v[t] * us[y];
        for (int t = 1; t < 4; t++)
            for (int j = 1; j <= t; j++)
                row[t][order[x + j]] -= v[t] * us[x + j];
    }
    for (; x < n; x++)
    {
        const ST_double v1 = us[x] * ib;
        ST_double *RESTRICT Bj = B + (size_t)order[x] * m;
        for (ST_int y = 0; y <= x; y++)
            Bj[order[y]] -= v1 * us[y];
    }
}

/*
 * One chunk of hcm_dense(): B (m x m, zeroed here) = lower triangle of S
 * over the active levels of B a0..a1-1. sums: (1 + HDFE_COEF_ROW_BATCH) m
 * doubles, all but the first m zero (and left so); list: 2 m + nk integers;
 * seen: m marks, zero.
 *
 * An entry of two levels of the same kept effect gets rank-one terms only
 * (no row lies in two levels of one effect). A level of B that meets most
 * kept levels holds those terms back, and HDFE_COEF_ROW_BATCH such levels
 * add them at once (hcm_dense_held); the other entries, to which the rows of
 * the next level add, get the level's term at once. Every entry thus gets
 * its terms in the order of the levels of B.
 */
HDFE_COEF_KERNEL void hcm_dense_chunk_body(const hcm_system *M, ST_int a0, ST_int a1,
                                           ST_double *RESTRICT B, ST_double *RESTRICT sums,
                                           ST_int *RESTRICT list, unsigned char *RESTRICT seen)
{
    const ST_int m = M->m;
    const int nk = M->nk;
    const size_t m2 = (size_t)m * (size_t)m;
    const ST_int *rowptr = M->rowptr, *off = M->D.off;
    const ST_double *gw = M->gw;
    ST_double *RESTRICT us = sums, *RESTRICT held = sums + m;
    ST_int *RESTRICT order = list + m + nk;
    /* 1 / n_f of the levels of B whose sums are held */
    ST_double hib[HDFE_COEF_ROW_BATCH];
    int nheld = 0;
    memset(B, 0, m2 * sizeof(ST_double));
    for (ST_int a = a0; a < a1; a++)
    {
        const ST_int f = M->act[a];
        const ST_int r0 = rowptr[f], r1 = rowptr[f + 1];
        const ST_double ib = M->invB[f];
        /* the level's sums: zero, and zeroed again unless they are held */
        ST_double *RESTRICT u = held + (size_t)nheld * m;
        /* For small systems with two kept effects, accumulate both
         * diagonal blocks and the cross block together. Below half
         * the matrix width, four masks give the occupied levels in
         * ascending order without sorting a list. For intermediate
         * sizes the lists below save enough products to pay for themselves. */
        const ST_int rows = r1 - r0;
        const int track = m <= 256 && 2LL * rows < m && ib > 0.0;
        if (nk == 2 && m <= HCM_DENSE_NEAR_LEVELS && (track || rows >= m) && isfinite(ib))
        {
            uint64_t met[4] = {0};
            const ST_int *RESTRICT g0 = M->gk[0], *RESTRICT g1 = M->gk[1];
            const ST_int split = off[1];
            for (ST_int e = r0; e < r1; e++)
            {
                const ST_int i = g0[e] - 1, j = split + g1[e] - 1;
                const ST_double w = gw ? gw[e] : 1.0;
                u[i] += w;
                u[j] += w;
                if (track)
                {
                    met[i >> 6] |= UINT64_C(1) << (i & 63);
                    met[j >> 6] |= UINT64_C(1) << (j & 63);
                }
                B[(size_t)i * m + i] += w;
                B[(size_t)j * m + j] += w;
                B[(size_t)j * m + i] += w;
            }
            /* At most two new levels per row. Otherwise count the
             * occupied levels to make the same choice as the lists. */
            if (track && (rows <= m / 4 ||
                          2 * (__builtin_popcountll(met[0]) + __builtin_popcountll(met[1]) +
                               __builtin_popcountll(met[2]) + __builtin_popcountll(met[3])) <= m))
            {
                if (nheld)
                {
                    /* The pending sums precede u. Flush only those rows. */
                    hcm_dense_held(M, hib, nheld, B, held);
                    nheld = 0;
                }
                ST_int n = 0;
                for (int i = 0; i < 4; i++)
                    for (uint64_t mask = met[i]; mask; mask &= mask - 1)
                    {
                        const ST_int j = 64 * i + __builtin_ctzll(mask);
                        order[n] = j;
                        us[n++] = u[j];
                        u[j] = 0.0;
                    }
                hcm_dense_sparse(B, m, order, us, n, ib);
                continue;
            }
            for (ST_int j = 0; j < m; j++)
            {
                const ST_double v = u[j] * ib;
                ST_double *RESTRICT Bj = B + (size_t)j * m;
                if (j >= split)
                    hdfe_coef_row_add(Bj, u, -v, split, split);
                Bj[j] += -v * u[j];
            }
            hib[nheld++] = ib;
            if (nheld == HDFE_COEF_ROW_BATCH)
            {
                hcm_dense_held(M, hib, nheld, B, held);
                nheld = 0;
            }
            continue;
        }
        /* The levels of each kept effect that this level of B meets, in the
         * order they turn up (effect h's from list[off[h] + h] on: a row
         * writes its level behind the ones met, and the place moves on when
         * the level is new, so the list holds one entry more than the
         * effect has levels), and whether that order ascends. Whether a row's
         * level is new is not to be predicted, so no branch is taken on it.
         * With them Dk' W Dk, an entry's rows in their order: the effect's
         * own block, then its blocks with the effects before it (whose
         * levels all lie below its own). */
        ST_int met[HDFE_COEF_MAX_EFFECTS];
        int ascends[HDFE_COEF_MAX_EFFECTS];
        for (int h = 0; h < nk; h++)
        {
            const ST_int *RESTRICT gh = M->gk[h];
            const ST_int base = off[h] - 1;
            ST_int *RESTRICT mine = list + off[h] + h;
            ST_int n = 0, last = -1;
            int asc = 1;
            for (ST_int e = r0; e < r1; e++)
            {
                const ST_int j = base + gh[e];
                const ST_double we = gw ? gw[e] : 1.0;
                const int fresh = !seen[j];
                seen[j] = 1;
                mine[n] = j;
                asc &= !(fresh & (j < last));
                last = fresh ? j : last;
                n += fresh;
                u[j] += we;
                B[(size_t)j * m + j] += we;
            }
            met[h] = n;
            ascends[h] = asc;
            for (int g = 0; g < h; g++)
            {
                const ST_int *RESTRICT gg = M->gk[g];
                const ST_int baseg = off[g] - 1;
                for (ST_int e = r0; e < r1; e++)
                    B[(size_t)(base + gh[e]) * m + baseg + gg[e]] += gw ? gw[e] : 1.0;
            }
        }
        ST_int distinct = 0;
        for (int h = 0; h < nk; h++)
            distinct += met[h];
        /* less the level's rank-one term */
        if (2 * distinct > m)
        {
            /* now: the diagonal and the entries with the levels of the
             * effects before; later: those with levels of the same effect */
            for (int h = 0; h < nk; h++)
            {
                const ST_int *RESTRICT mine = list + off[h] + h;
                for (ST_int x = 0; x < met[h]; x++)
                {
                    const ST_int j1 = mine[x];
                    const ST_double v1 = u[j1] * ib;
                    ST_double *RESTRICT Bj = B + (size_t)j1 * m;
                    seen[j1] = 0;
                    if (v1 == 0.0)
                        continue;
                    hdfe_coef_row_add(Bj, u, -v1, off[h], off[h]);
                    Bj[j1] += -v1 * u[j1];
                }
            }
            hib[nheld++] = ib;
            if (nheld == HDFE_COEF_ROW_BATCH)
            {
                hcm_dense_held(M, hib, nheld, B, held);
                nheld = 0;
            }
            continue;
        }
        /* the terms held back first: an entry's terms in the levels' order */
        if (nheld)
        {
            hcm_dense_held(M, hib, nheld, B, held);
            nheld = 0;
        }
        {
            /* Every pair (j1, j2), j2 <= j1, of the levels met gets its one
             * product. An effect's levels all lie below the next effect's,
             * so the effects' lists, each in ascending order, are the levels
             * met in ascending order when laid end to end: the pairs are then
             * each level with those up to it, and no entry has to be
             * compared (taken in the order met, half of the comparisons
             * failed, unpredictably). */
            ST_int n = 0;
            for (int h = 0; h < nk; h++)
            {
                ST_int *RESTRICT mine = list + off[h] + h;
                const ST_int count = met[h];
                if (!ascends[h])
                {
                    for (ST_int x = 1; x < count; x++)
                    {
                        const ST_int j = mine[x];
                        ST_int y = x;
                        while (y > 0 && mine[y - 1] > j)
                        {
                            mine[y] = mine[y - 1];
                            y--;
                        }
                        mine[y] = j;
                    }
                }
                for (ST_int x = 0; x < count; x++)
                {
                    order[n] = mine[x];
                    us[n] = u[mine[x]];
                    n++;
                }
            }
            hcm_dense_sparse(B, m, order, us, n, ib);
        }
        for (int h = 0; h < nk; h++)
        {
            const ST_int *RESTRICT mine = list + off[h] + h;
            for (ST_int x = 0; x < met[h]; x++)
            {
                u[mine[x]] = 0.0;
                seen[mine[x]] = 0;
            }
        }
    }
    if (nheld)
        hcm_dense_held(M, hib, nheld, B, held);
}

static void hcm_dense_chunk_base(const hcm_system *M, ST_int a0, ST_int a1, ST_double *B,
                                 ST_double *u, ST_int *list, unsigned char *seen)
{
    hcm_dense_chunk_body(M, a0, a1, B, u, list, seen);
}

#if HDFE_COEF_AVX2
HDFE_COEF_AVX2_TARGET static void hcm_dense_chunk_avx2(const hcm_system *M, ST_int a0, ST_int a1,
                                                       ST_double *B, ST_double *u, ST_int *list,
                                                       unsigned char *seen)
{
    hcm_dense_chunk_body(M, a0, a1, B, u, list, seen);
}
#endif

static void hcm_dense_chunk(const hcm_system *M, ST_int a0, ST_int a1, ST_double *B, ST_double *u,
                            ST_int *list, unsigned char *seen)
{
#if HDFE_COEF_AVX2
    if (HDFE_COEF_HAS_AVX2())
    {
        hcm_dense_chunk_avx2(M, a0, a1, B, u, list, seen);
        return;
    }
#endif
    hcm_dense_chunk_base(M, a0, a1, B, u, list, seen);
}

/* Lower triangle of S (row-major m x m). work: buffers of the caller's
 * (HCM_BUF_SUMS .. HCM_BUF_MARKS), which a plan keeps so that no iteration
 * maps new pages. */
static ST_retcode hcm_dense(const hcm_system *M, ST_double *Sd, hdfe_coef_buf *work)
{
    const ST_int m = M->m;
    const size_t m2 = (size_t)m * (size_t)m;
    const ST_int *rowptr = M->rowptr;
    int nch = M->nch;
    while (nch > 1 && m2 * (size_t)nch * sizeof(ST_double) > 2 * HDFE_COEF_BUFFER_BYTES)
        nch /= 2;
    /* the chunks of the sweep when their number stands */
    ST_int *bound_own = nch == M->nch ? NULL : hdfe_coef_chunks(rowptr, M->act, M->nact, nch);
    const ST_int *bound = bound_own ? bound_own : (nch == M->nch ? M->ch_act : NULL);
    /* a chunk's scratch is one thread's: HDFE_COEF_PAD entries, or the
     * bytes of as many doubles, keep it off the next chunk's lines. sums:
     * the values of the levels a level of B meets laid side by side, then
     * the sums u of the levels of B that hold terms back and of the one at
     * hand; lists: the levels met by kept effect (effect h's from
     * off[h] + h on), then all of them in ascending order. */
    const size_t bstride = m2 + HDFE_COEF_PAD;
    const size_t ustride = (size_t)(1 + HDFE_COEF_ROW_BATCH) * (size_t)m + HDFE_COEF_PAD;
    const size_t lstride = 2 * (size_t)m + HDFE_COEF_MAX_EFFECTS + 2 * HDFE_COEF_PAD;
    const size_t sstride = (size_t)m + 8 * HDFE_COEF_PAD;
    ST_double *buf = (ST_double *)hdfe_coef_buf_get(&work[HCM_BUF_SUMS],
                                                   bstride * (size_t)nch * sizeof(ST_double));
    ST_double *sums = (ST_double *)hdfe_coef_buf_get(&work[HCM_BUF_LEVEL],
                                                    ustride * (size_t)nch * sizeof(ST_double));
    ST_int *lists = (ST_int *)hdfe_coef_buf_get(&work[HCM_BUF_LISTS],
                                                lstride * (size_t)nch * sizeof(ST_int));
    unsigned char *marks = (unsigned char *)hdfe_coef_buf_get(&work[HCM_BUF_MARKS],
                                                              sstride * (size_t)nch);
    if (!bound || !buf || !sums || !lists || !marks)
    {
        free(bound_own);
        return 920;
    }
    memset(sums, 0, ustride * (size_t)nch * sizeof(ST_double));
    memset(marks, 0, sstride * (size_t)nch);
#pragma omp parallel for schedule(dynamic, 1) if (nch > 1)
    for (int c = 0; c < nch; c++)
        hcm_dense_chunk(M, bound[c], bound[c + 1], buf + (size_t)c * bstride,
                        sums + (size_t)c * ustride, lists + (size_t)c * lstride,
                        marks + (size_t)c * sstride);
    /* Adjacent entries use the same source chunks in the same order. */
#pragma omp parallel for schedule(static) if (m2 > 8192)
    for (ST_int j1 = 0; j1 < m; j1++)
    {
        ST_double *row = Sd + (size_t)j1 * m;
        memset(row, 0, (size_t)(j1 + 1) * sizeof(*row));
        for (int c = 0; c < nch; c++)
        {
            const ST_double *RESTRICT from = buf + (size_t)c * bstride + (size_t)j1 * m;
            for (ST_int j2 = 0; j2 <= j1; j2++)
                row[j2] += from[j2];
        }
    }
    free(bound_own);
    return 0;
}

/* ========================================================================
 * Driver
 * ======================================================================== */

/* Whether the products that the rank-one terms of the dense S take
 * (hcm_dense_chunk_body) are at most limit: over the levels of B with two or
 * more rows, d (d + 1) / 2 with d the number of distinct kept levels the
 * level meets. Counted from the rows' grouping alone: a sixteenth of every
 * chunk's levels, then up to a quarter, then all of them, stopping once the
 * count has passed the limit (it only grows). The full count is kept
 * (pairs_known), and otherwise the count reached (pairs_floor). Returns 1,
 * 0, or -1 when memory runs out. */
static int hcm_dense_pairs_within(hcm_system *M, ST_double limit)
{
    if (M->pairs_known)
        return M->pairs <= limit;
    if (M->pairs_floor > limit)
        return 0;
    const int nch = M->nch, nk = M->nk;
    const ST_int *rowptr = M->rowptr, *off = M->D.off;
    /* a chunk's marks: the level of B that last met each kept level */
    const size_t stride = (size_t)M->m + HDFE_COEF_PAD;
    ST_int *marks = (ST_int *)calloc(stride * (size_t)nch, sizeof(ST_int));
    ST_double *part = (ST_double *)calloc((size_t)nch * HDFE_COEF_PAD + 1, sizeof(ST_double));
    if (!marks || !part)
    {
        free(marks);
        free(part);
        return -1;
    }
    const ST_int share[3] = {16, 4, 1};
    ST_double pairs = 0.0;
    for (int stage = 0; stage < 3; stage++)
    {
#pragma omp parallel for schedule(dynamic, 1) if (nch > 1 && M->nnz_act > HDFE_COEF_PARALLEL_MIN)
        for (int c = 0; c < nch; c++)
        {
            const ST_int lo = M->ch_act[c], levels = M->ch_act[c + 1] - lo;
            const ST_int a0 = stage ? lo + levels / share[stage - 1] : lo;
            const ST_int a1 = lo + levels / share[stage];
            ST_int *RESTRICT mine = marks + (size_t)c * stride;
            ST_double sum = 0.0;
            for (ST_int a = a0; a < a1; a++)
            {
                const ST_int f = M->act[a], e0 = rowptr[f], e1 = rowptr[f + 1];
                ST_int distinct = 0;
                for (int h = 0; h < nk; h++)
                {
                    const ST_int *RESTRICT gk = M->gk[h];
                    ST_int *RESTRICT mh = mine + off[h];
                    for (ST_int e = e0; e < e1; e++)
                    {
                        const ST_int l = gk[e] - 1;
                        distinct += mh[l] != a + 1;
                        mh[l] = a + 1;
                    }
                }
                sum += 0.5 * (ST_double)distinct * (ST_double)(distinct + 1);
            }
            part[(size_t)c * HDFE_COEF_PAD] += sum;
        }
        /* whole numbers below 2^53: their sum does not depend on the order */
        pairs = 0.0;
        for (int c = 0; c < nch; c++)
            pairs += part[(size_t)c * HDFE_COEF_PAD];
        if (pairs > limit)
            break;
        if (stage == 2)
        {
            M->pairs = pairs;
            M->pairs_known = 1;
        }
    }
    free(marks);
    free(part);
    if (!M->pairs_known && pairs > M->pairs_floor)
        M->pairs_floor = pairs;
    return pairs <= limit;
}

/* The dense work that does not depend on the levels met: the factorization
 * and Dk' W Dk */
static ST_double hcm_dense_fixed(const hcm_system *M)
{
    const ST_double m = (ST_double)M->m;
    const int nk = M->nk;
    const ST_double far = M->m > HCM_DENSE_NEAR_LEVELS ? HCM_DENSE_FAR : 1.0;
    return m * m * m / 3.0 + far * (ST_double)M->nnz_act * (0.5 * nk * (nk + 1));
}

/* What sweeps sweeps of K columns cost, in products of the dense work */
static ST_double hcm_sweeps_cost(const hcm_system *M, ST_int K, ST_double sweeps)
{
    return sweeps * (ST_double)M->nnz_act * M->nk * ((ST_double)K + HDFE_COEF_MULTI_SWEEP_FIXED);
}

/* Dense when assembling and factoring S costs no more than the iteration is
 * expected to. The work: the factorization, m^3 / 3; a product per row and
 * pair of kept effects for Dk' W Dk; and the products of the rank-one terms,
 * d (d + 1) / 2 for a level of B that meets d distinct kept levels. d is at
 * most the level's rows, and the levels of an effect, summed over the
 * effects; where that bound does not decide, the levels are counted
 * (hcm_dense_pairs_within): a level of B of many rows that meets few kept
 * levels (firms whose workers hold a few occupations) is cheap to assemble,
 * and is the kind of design on which the diagonal iterates for hundreds of
 * sweeps. The products of Dk' W Dk land all over a chunk's matrix, a row at
 * a time, while a rank-one term stays among the levels it meets: once the
 * matrix has more than HCM_DENSE_NEAR_LEVELS levels (half a megabyte), each
 * of the former costs HCM_DENSE_FAR times as much (0.6 ns against 0.08 ns
 * at 620 levels, 12 threads).
 *
 * The budget is that of HDFE_COEF_MULTI_DENSE_SWEEPS sweeps: a sweep of K
 * columns costs about as much as K + HDFE_COEF_MULTI_SWEEP_FIXED columns'
 * worth of gathers and scatters (the levels are read once whatever K is), a
 * product of the dense work about as much as one of those, and an iteration
 * on data crossed at random needs the diagonal of S, 1 to 2 sweeps' worth,
 * and 4 to 8 sweeps (benchmarks/benchmark_hdfe_coef.c at 10M rows and three
 * columns: with 120 kept levels dense is a fifth faster for firms of 200
 * rows; with 620, the iteration is a tenth to a quarter faster for firms of
 * 5 to 20 rows, and dense forty times faster for firms that meet three of
 * 500 occupations). Data on which the iteration turns out slow get the
 * factor later (hcm_probe_escalate). *rc is set (920) when the count runs
 * out of memory. */
static hdfe_coef_method hcm_choose(hcm_system *M, ST_int K, hdfe_coef_method method,
                                   ST_retcode *rc)
{
    *rc = 0;
    if (method == HDFE_COEF_DENSE)
        return HDFE_COEF_DENSE;
    if (method == HDFE_COEF_PCG_LAP)
        return HDFE_COEF_PCG_LAP;
    if (method != HDFE_COEF_AUTO || M->m > HDFE_COEF_MULTI_DENSE_MAX)
        return HDFE_COEF_PCG;
    const int nk = M->nk;
    const ST_double budget = hcm_sweeps_cost(M, K, HDFE_COEF_MULTI_DENSE_SWEEPS) + 2e6;
    const ST_double fixed = hcm_dense_fixed(M);
    if (fixed > budget)
        return HDFE_COEF_PCG;
    /* every row a level of its own in every effect: d = nk rows */
    if (fixed + 0.5 * ((ST_double)nk * nk * M->rows2 + (ST_double)nk * (ST_double)M->nnz_act) <=
        budget)
        return HDFE_COEF_DENSE;
    ST_double bound = fixed;
    for (ST_int a = 0; a < M->nact && bound <= budget; a++)
    {
        const ST_int rows = M->rowptr[M->act[a] + 1] - M->rowptr[M->act[a]];
        ST_double d = 0.0;
        for (int h = 0; h < nk; h++)
            d += (ST_double)(rows < M->nlev[h] ? rows : M->nlev[h]);
        bound += 0.5 * d * (d + 1.0);
    }
    if (bound <= budget)
        return HDFE_COEF_DENSE;
    const int within = hcm_dense_pairs_within(M, budget - fixed);
    if (within < 0)
        *rc = 920;
    return within > 0 ? HDFE_COEF_DENSE : HDFE_COEF_PCG;
}

#include "hdfe_coef_reduced.inc"

/*
 * A projection in two steps, as in hdfe_coef.c: hcm_setup() does what the
 * levels and the weights decide and reads no column, hcm_solve() projects
 * the columns. A context is used where it lies (its sweep points into it)
 * and is released with hcm_context_free() whatever the steps returned.
 */
typedef struct
{
    hcm_system M;
    hcm_kept *T; /* the plan's system, of which M is then a view; NULL: M is the context's own */
    hdfe_coef_rowplan R_once, *R;
    hdfe_coef_buf buf_once[HCM_BUFS], *buf;
    hcm_sweep W;
    ST_double *a0, *g, *beta, *pcg, *Sd, *part;
    ST_double weakest;
    unsigned char *dead, *pin;
    hdfe_coef_method method, chosen;
    int KB;
    int grouped_rhs; /* the right-hand side by hcm_rhs(), not hdfe_coef_rows_rhs() */
    int direct;      /* Sd and dead hold the factor of S: chosen, or made when the
                        iteration turned out slow (hcm_probe_escalate) */
    int no_dense;    /* memory ran out for that factor: the diagonal goes on */
    /* the block preconditioner: the context's own (own_blocks) or the kept
     * system's; NULL until an iteration needs it */
    hcm_blocks *blocks;
    int own_blocks;
    /* the reduced system (hdfe_coef_reduced.inc), when the iteration runs on
     * one kept effect alone (reduced): made for this context's weights at
     * every call, its arrays in buf */
    hcm_reduced red;
    int reduced;
} hcm_context;

static void hcm_context_free(hcm_context *X)
{
    if (X->own_blocks)
        hcm_blocks_free(X->blocks);
    X->blocks = NULL;
    X->own_blocks = 0;
    hcr_free(&X->red);
    if (!X->T)
    {
        /* a plan keeps its system, row plan and scratch */
        hdfe_coef_rowplan_free(&X->R_once);
        for (int i = 0; i < HCM_BUFS; i++)
            hdfe_coef_buf_free(&X->buf_once[i]);
        hcm_system_free(&X->M);
    }
}

/* Whether any kept effect is large enough for a block of its own */
static int hcm_blockable(const hcm_system *M)
{
    for (int h = 0; h < M->nk; h++)
    {
        if (M->nlev[h] > HCM_BLOCK_MIN_LEVELS)
            return 1;
    }
    return 0;
}

/* The factor of S for X's weights (X->Sd, X->dead, X->weakest; X->direct is
 * set), taken over from the kept system when it has the one of these weights */
static ST_retcode hcm_dense_factor(hcm_context *X)
{
    const hcm_system *M = &X->M;
    hcm_kept *T = X->T;
    hdfe_coef_buf *buf = X->buf;
    const ST_int m = M->m;
    ST_double *Sd = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_DENSE],
                                                   (size_t)m * (size_t)m * sizeof(ST_double));
    unsigned char *dead = (unsigned char *)hdfe_coef_buf_get(&buf[HCM_BUF_DEAD], (size_t)m);
    unsigned char *pin = (unsigned char *)hdfe_coef_buf_get(&buf[HCM_BUF_PIN], (size_t)m);
    X->Sd = Sd;
    X->dead = dead;
    X->pin = pin;
    if (!Sd || !dead || !pin)
        return 920;
    if (T && T->factor_id && T->factor_id == T->values_id)
    {
        X->weakest = T->weakest; /* Sd and dead hold the factor */
        X->direct = 1;
        return 0;
    }
    if (T)
        T->factor_id = 0;
    memset(pin, 0, (size_t)m);
    ST_retcode rc = hcm_dense(M, Sd, buf);
    if (rc)
        return rc;
    /* A constant added to every level of one kept effect is absorbed by
     * B, so S is singular at least once per kept effect whatever the
     * data. Holding one level of each at zero by name leaves the pivot
     * threshold to find only what the data add (nested or disconnected
     * effects). The last level with a nonzero diagonal is the one the
     * elimination would reach with nothing left. */
    for (int h = 0; h < M->nk; h++)
    {
        for (ST_int j = M->D.off[h + 1] - 1; j >= M->D.off[h]; j--)
        {
            if (Sd[(size_t)j * m + j] > 0.0)
            {
                pin[j] = 1;
                break;
            }
        }
    }
    if ((rc = hdfe_coef_chol_factor(Sd, m, pin, dead, &X->weakest)))
        return rc;
    if (T)
    {
        T->factor_id = T->values_id;
        T->weakest = X->weakest;
    }
    X->direct = 1;
    return 0;
}

/* The block preconditioner of X's weights, its factors holding at most
 * budget entries (SIZE_MAX: no limit), kept in the kept system when there is
 * one (for as long as its weights stand). The kept system's own is taken
 * over when it was made for these weights within this budget: the budget
 * decides which effects get a factor and how each is made, so only then is
 * it the one that this call would make. */
static ST_retcode hcm_escalate(hcm_context *X, size_t budget)
{
    ST_retcode rc = 0;
    hcm_kept *T = X->T;
    if (T && T->blocks && T->values_id && T->blocks_id == T->values_id &&
        T->blocks_budget == budget)
    {
        X->blocks = T->blocks;
        return 0;
    }
    hcm_blocks *P = hcm_blocks_build(T ? &T->M : &X->M, budget, &rc);
    if (!P)
        return rc;
    if (T)
    {
        hcm_blocks_free(T->blocks);
        T->blocks = P;
        T->blocks_id = T->values_id;
        T->blocks_budget = budget;
    }
    else
        X->own_blocks = 1;
    X->blocks = P;
    return 0;
}

/* hdfe_coef_pcg_problem.escalate at the end of the probe, called with the
 * iterations the diagonal is expected to need. Few kept levels: the factor
 * of S itself when making it costs less than those iterations (dense is
 * set; the levels that each level of B meets are counted for it). Otherwise
 * the blocks, within the budget that those iterations pay for. Stops the
 * run when there is something to go on with (or memory ran out, in rc). */
typedef struct
{
    hcm_context *X;
    ST_retcode rc;
    int dense;
} hcm_probe;

static int hcm_probe_escalate(void *ctx, ST_double need)
{
    hcm_probe *E = (hcm_probe *)ctx;
    hcm_system *M = E->X->T ? &E->X->T->M : &E->X->M;
    if (M->m <= HDFE_COEF_MULTI_DENSE_MAX)
    {
        if (E->X->no_dense)
            return 0;
        const ST_double pays =
            hcm_sweeps_cost(M, E->X->W.K, need < HCM_PROBE_MOST ? need : HCM_PROBE_MOST);
        const ST_double fixed = hcm_dense_fixed(M);
        const int within = fixed <= pays ? hcm_dense_pairs_within(M, pays - fixed) : 0;
        if (within < 0)
            return 0; /* no memory for the count: the diagonal goes on */
        E->dense = within;
        return E->dense;
    }
    const double rows = (double)M->D.N;
    double most = HCM_BLOCK_ENTRIES_PER_ROW * rows;
    if (need < 1e9)
    {
        const double pays =
            HCM_BLOCK_ENTRY_RATE * (need - HCM_BLOCK_ITERATIONS) * rows * (double)(M->nk + 1);
        if (pays < most)
            most = pays;
    }
    HDFE_TRACE_T0();
    HDFE_TRACE("hcm probe: need %.0f, budget %.0f entries", need, most);
    if (!(most >= 1.0))
        return 0;
    /* a review after a call that found no factor within its means: that
     * call's blocks, which hold none, make way for this one's */
    if (E->X->blocks && !E->X->T)
    {
        hcm_blocks_free(E->X->blocks);
        E->X->blocks = NULL;
        E->X->own_blocks = 0;
    }
    /* the blocks are an accelerator: without memory for them the diagonal
     * goes on rather than stop a solvable model with r(920) */
    ST_retcode erc = hcm_escalate(E->X, (size_t)most);
    HDFE_TRACE("hcm probe: blocks rc %d, factors %d", (int)erc,
               !erc && E->X->blocks ? E->X->blocks->nlap : 0);
    if (erc == 920)
        return 0;
    if ((E->rc = erc))
        return 1;
    return E->X->blocks->nlap > 0;
}

/* plan: NULL (nothing is kept), or the plan that holds, or will hold, the
 * system of S's effects. Returns 0, 1, 198 or 920. */
static ST_retcode hcm_setup(hcm_context *X, const HDFE_State *S, hdfe_coef_plan *plan, ST_int K,
                            hdfe_coef_method method)
{
    memset(X, 0, sizeof(*X));
    X->R = &X->R_once;
    X->buf = X->buf_once;
    X->weakest = 1.0;
    hcm_system *M = &X->M;
    HDFE_TRACE_T0();

    /* The diagonal of S serves the iteration only, and the layout of the
     * sweep the iteration and the right-hand side of rows that do not
     * arrive grouped: they are formed once the method is chosen
     * (hcm_choose() reads the rows' grouping alone, which a kept system has
     * from its first call), in the kept system when there is one */
    ST_retcode rc = 0;
    hdfe_coef_method chosen = HDFE_COEF_PCG;
    hcm_kept *T = NULL;
    hcm_system *home = M;
    if (plan)
    {
        T = (hcm_kept *)plan->kept;
        if (!T)
        {
            T = hcm_kept_build(S, &rc);
            if (!T)
                return rc;
            hdfe_coef_plan_bind(plan, S, T, hcm_kept_free);
        }
        chosen = hcm_choose(&T->M, K, method, &rc);
        if (rc)
            return rc;
        hcm_kept_values(T, S, plan->weights_id);
        home = &T->M;
        X->R = &T->R;
        X->buf = T->buf;
    }
    else
        rc = hcm_system_build(M, S);
    if (rc)
        return rc;
    const ST_int nB = home->D.nB, m = home->m;
    HDFE_TRACE("hcm system nB=%d m=%d nk=%d active=%d rows_act=%d sorted=%d", (int)nB, (int)m,
               home->nk, (int)home->nact, (int)home->nnz_act, home->D.sorted);
    if (method == HDFE_COEF_DENSE && m > 46340)
        return 198;
    if (!T)
    {
        chosen = hcm_choose(M, K, method, &rc);
        if (rc)
            return rc;
    }
    X->method = method;
    X->chosen = chosen;
    if (ctools_cancel_requested())
        return 1;

    hdfe_coef_buf *buf = X->buf;
    int KB = K < HDFE_COEF_KMAX ? (int)K : HDFE_COEF_KMAX;
    /* One large kept effect beside small ones: the iteration on that effect
     * alone, when the automatic method iterates and the cells are few
     * (hdfe_coef_reduced.inc). It needs neither the sweep over the rows nor
     * the diagonal of S. */
    if (method == HDFE_COEF_AUTO && chosen == HDFE_COEF_PCG && hcr_applies(home, K, &X->red))
    {
        X->red.kept = T;
        if ((rc = hcr_build(&X->red, home, buf, &X->reduced)))
            return rc;
        if (!T)
        {
            /* the cells by level of L served the assembly only: a call
             * without a plan does not hold them through the solve */
            hdfe_coef_buf_free(&buf[HCM_BUF_R_CROW]);
            hdfe_coef_buf_free(&buf[HCM_BUF_R_CVAL]);
        }
        if (ctools_cancel_requested())
            return 1;
    }
    /* the sweep over the rows is not needed to solve */
    const int rows_only = chosen == HDFE_COEF_DENSE || X->reduced;
    /* The right-hand side of the dense path is formed by passes over the
     * rows in their own order (hdfe_coef_rows_rhs), which keep a copy of
     * B's level sums per chunk when the rows do not arrive grouped. Where
     * those copies leave fewer than HCM_ROWS_RHS_CHUNKS chunks
     * (hdfe_coef_rowplan_init), it is formed like the iteration's, by the
     * sweep's chunks of the grouped rows (hcm_rhs): with 8 chunks for 12
     * threads the passes took a fifth longer, and with one column per
     * thread six times as long (benchmarks/benchmark_hdfe_coef.c, readme3
     * at 25M rows and rd5 at 10M). The reduced system does the same. */
    X->grouped_rhs = !rows_only ||
                     (!home->D.sorted && (size_t)nB * (size_t)KB * sizeof(ST_double) >
                                             HDFE_COEF_BUFFER_BYTES / HCM_ROWS_RHS_CHUNKS);
    if (X->grouped_rhs)
    {
        size_t wave_rows = 0;
        size_t cap = (size_t)4 * (size_t)home->D.N * sizeof(ST_double);
        if (cap < HCM_BIN_BYTES)
            cap = HCM_BIN_BYTES;
        const int split_six = !plan && K == 6 && (size_t)home->nnz_act > cap / sizeof(ST_double) / 6;
        rc = hcm_bins_build(home, split_six);
        HDFE_TRACE("hcm bins and cell tables");
        if (!rc && home->nbig)
        {
            /* the bins of a batch within HCM_BIN_BYTES, or four columns' worth */
            const size_t per = (size_t)home->nbig *
                               (size_t)(home->nnz_act > 0 ? home->nnz_act : 1) * sizeof(ST_double);
            while (KB > 2 && per > cap / (size_t)KB)
                KB--;
            /* If one bin per term would split six columns, try two
             * consecutive groups of chunks. A block's second group
             * continues the first group's sum in the original order. */
            if (K == 6 && KB < 6 && hcm_wave_shape(home) && home->nblk[0] <= 256 && home->ench >= 64)
            {
                const int mid = (home->ench + 1) / 2;
                const size_t n = (size_t)home->nnz_act;
                size_t first = 0;
                for (ST_int b = 0; b < home->nblk[0]; b++)
                {
                    const ST_int *seg = home->seg[0] + (size_t)b * home->ench;
                    first += (size_t)(seg[mid] - seg[0]);
                }
                const size_t most = first > n - first ? first : n - first;
                if (most <= cap / sizeof(ST_double) / 6 && n <= cap / sizeof(ST_double) / 2)
                {
                    wave_rows = most;
                    KB = 6;
                }
            }
        }
        if (!rc)
            rc = hcm_sweep_open(&X->W, home, KB, buf + HCM_BUF_SWEEP, wave_rows);
        if (!rc && !rows_only && !(T && T->values_id && T->iterate_id == T->values_id))
        {
            ST_double *dd = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_DIAG],
                                                           ((size_t)m * 2 + 1) * sizeof(ST_double));
            rc = dd ? hcm_diag(home, &X->W, dd) : 920;
            if (!rc && T)
                T->iterate_id = T->values_id;
        }
        if (rc)
        {
            /* a kept system is dropped whole: its layout may be half made */
            if (T)
            {
                /* Release the reduced view while its owner is still alive. */
                hcr_free(&X->red);
                X->red.kept = NULL;
                hdfe_coef_plan_bind(plan, S, NULL, NULL);
            }
            memset(&X->W, 0, sizeof(X->W));
            X->R = &X->R_once;
            X->buf = X->buf_once;
            return rc;
        }
    }
    if (T)
    {
        X->T = T;
        /* a copy that shares the kept arrays: nothing of it is freed here */
        *M = T->M;
        if (T->blocks && !(T->values_id && T->blocks_id == T->values_id))
        {
            hcm_blocks_free(T->blocks);
            T->blocks = NULL;
        }
        /* kept blocks wait in T for the point at which a call without a
         * plan would make them (hcm_escalate): the iteration must take the
         * same steps before it turns to them, or the residuals would not
         * be that call's to the bit */
        X->blocks = NULL;
    }
    X->W.M = M;
    if (chosen == HDFE_COEF_PCG_LAP && !X->blocks && (rc = hcm_escalate(X, SIZE_MAX)))
        return rc;
    X->KB = KB;
    X->a0 = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_A0],
                                           (size_t)nB * (size_t)KB * sizeof(ST_double));
    X->g = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_G],
                                          (size_t)m * (size_t)KB * sizeof(ST_double));
    X->beta = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_BETA],
                                             (size_t)m * (size_t)KB * sizeof(ST_double));
    if (!X->a0 || !X->g || !X->beta)
        return 920;
    if (X->grouped_rhs)
    {
        const ST_int nsb = (nB + HCM_SINGLE_BLOCK - 1) / HCM_SINGLE_BLOCK;
        X->part = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_PART],
                                                 ((size_t)M->ench + (size_t)nsb) * 2 * (size_t)KB *
                                                     sizeof(ST_double));
        if (!X->part)
            return 920;
    }
    if (rows_only && !X->grouped_rhs && (rc = hdfe_coef_rowplan_init(X->R, &M->D, KB)))
        return rc;
    if (chosen == HDFE_COEF_DENSE)
    {
        if ((rc = hcm_dense_factor(X)))
            return rc;
    }
    else
    {
        /* the iteration's vectors: of all kept levels, or of L's */
        const ST_int unknowns = X->reduced ? X->red.nL : m;
        X->pcg = (ST_double *)hdfe_coef_buf_get(
            &buf[HCM_BUF_PCG], HDFE_COEF_PCG_WORK(unknowns, KB) * sizeof(ST_double));
        if (!X->pcg)
            return 920;
        if (X->reduced && (rc = hcr_scratch(&X->red, KB, buf)))
            return rc;
    }
    HDFE_TRACE("hcm setup rest, method %d%s, tables %d, binned %d, chunks %d", (int)chosen,
               X->reduced ? " reduced" : "", M->nct, M->nbig, M->ench);
    return ctools_cancel_requested() ? 1 : 0;
}

/* The residuals of the K columns of data, after a hcm_setup() for K that
 * returned 0 */
static HDFE_SolveResult hcm_solve(hcm_context *X, const HDFE_State *S, ST_double *data, ST_int N,
                                  ST_int K)
{
    HDFE_SolveResult result = {0, 1, 0};
    hcm_system *M = &X->M;
    hcm_sweep *W = &X->W;
    const hdfe_coef_rowplan *R = X->R;
    ST_double *a0 = X->a0, *g = X->g, *beta = X->beta, *pcg = X->pcg;
    const ST_int m = M->m;
    const int KB = X->KB;
    ST_retcode rc = 0;
    ST_double *tiled = NULL;

    for (ST_int k0 = 0; k0 < K; k0 += KB)
    {
        /* The columns first..first+kb-1 of the batch; after the first round,
         * those that stopped at their rounding (hdfe_coef_internal.h) */
        int first = 0, kb = K - k0 < KB ? (int)(K - k0) : KB;
        ST_int total = 0;
        for (int round = 0; round < HDFE_COEF_ROUNDS; round++)
        {
            ST_double *col = data + (size_t)(k0 + first) * (size_t)N;
            ST_double f0[HDFE_COEF_KMAX], scale[HDFE_COEF_KMAX];
            unsigned char state[HDFE_COEF_KMAX] = {0};
            ST_int iterations = 0;
            W->K = kb;
            HDFE_TRACE_T0();
            if (X->grouped_rhs)
            {
                if (hcm_rhs(W, col, kb, a0, g, f0, scale, X->part))
                    tiled = col;
            }
            else
                hdfe_coef_rows_rhs(&M->D, R, col, kb, a0, g, f0, scale);
            HDFE_TRACE("hcm rhs round %d kb=%d", round, kb);
            if (ctools_cancel_requested())
            {
                rc = 1;
                goto done;
            }
            if (X->reduced)
            {
                ST_retcode solve = 0;
                if ((rc = hcr_solve(&X->red, &M->D, S, kb, g, beta, f0, scale, pcg, state,
                                    &iterations, &solve)))
                    goto done;
                if (solve == 430)
                    result.converged = 0;
            }
            else if (!X->direct)
            {
                hdfe_coef_pcg_problem P = {m,       kb,           hcm_apply,  W, NULL, NULL,
                                           M->minv, S->tolerance, S->maxiter, 0, 0, 0, NULL, NULL,
                                           0,       NULL,         NULL};
                if (kb <= 6 && hcm_bin_shape(M))
                    P.finish = hcm_finish;
                ST_retcode solve = 430;
                ST_int used = 0;
                int resume = X->blocks != NULL;
                iterations = 0;
                if (!X->blocks)
                {
                    /* automatic: a short run on the diagonal settles well
                     * connected data, as for two effects; data that it does
                     * not are left for the factor of S (few kept levels) or
                     * the blocks, when those cost less than what is left */
                    const int few = M->m <= HDFE_COEF_MULTI_DENSE_MAX;
                    const int probe = X->method == HDFE_COEF_AUTO &&
                                      S->maxiter > HCM_PROBE_ITERATIONS &&
                                      (few || hcm_blockable(M));
                    hcm_probe E = {X, 0, 0};
                    if (probe)
                    {
                        P.maxiter = HCM_PROBE_ITERATIONS;
                        P.review = HCM_PROBE_REVIEW;
                        P.extend = S->maxiter - HCM_PROBE_ITERATIONS;
                        P.predict = few ? HCM_PROBE_NEED_DENSE : HCM_PROBE_NEED;
                        P.escalate = hcm_probe_escalate;
                        P.escalate_ctx = &E;
                    }
                    solve = hdfe_coef_pcg(&P, g, beta, f0, scale, pcg, state, &used);
                    iterations = used;
                    HDFE_TRACE("hcm pcg plain: %d iterations (rc %d, blocks %s)", (int)used,
                               (int)solve, X->blocks && X->blocks->nlap ? "made" : "none");
                    P.extend = 0;
                    P.review = 0;
                    P.predict = 0;
                    P.escalate = NULL;
                    if (E.rc)
                    {
                        rc = E.rc;
                        goto done;
                    }
                    if (E.dense)
                    {
                        /* stopped at the end of the probe for the factor of S */
                        rc = hcm_dense_factor(X);
                        if (rc == 920 && !X->direct)
                        {
                            /* the factor is an accelerator: without memory
                             * for it, the diagonal goes on from where the
                             * probe stopped, and no later probe tries it */
                            rc = 0;
                            X->no_dense = 1;
                            P.warm = 1;
                            P.maxiter =
                                S->maxiter - iterations > 0 ? S->maxiter - iterations : 1;
                            solve = hdfe_coef_pcg(&P, g, beta, f0, scale, pcg, state, &used);
                            iterations += used;
                        }
                        else if (rc)
                            goto done;
                        else
                            solve = 0;
                    }
                    /* stopped at a judgement of the probe for blocks with a
                     * factor (blocks made there and found without one let
                     * the run go on) */
                    else if (solve == 430 && probe && X->blocks && X->blocks->nlap)
                    {
                        P.warm = 1;
                        resume = 1;
                    }
                }
                if (resume && solve == 430)
                {
                    /* from where the diagonal stopped, with the blocks (or,
                     * when no effect got a factor, on the diagonal); what
                     * that run used counts against the limit */
                    X->blocks->K = kb;
                    if (X->blocks->nlap)
                    {
                        P.precond = hcm_blocks_apply;
                        P.precond_ctx = X->blocks;
                        P.minv = NULL;
                    }
                    P.maxiter = S->maxiter - iterations > 0 ? S->maxiter - iterations : 1;
                    solve = hdfe_coef_pcg(&P, g, beta, f0, scale, pcg, state, &used);
                    iterations += used;
                    HDFE_TRACE("hcm pcg blocks: %d iterations, %d factors", (int)used,
                               X->blocks->nlap);
                }
                if (solve == 1)
                {
                    rc = 1;
                    goto done;
                }
                if (solve == 430)
                    result.converged = 0;
            }
            if (X->direct)
            {
                /* every column of the batch, whatever an iteration left of it */
                memcpy(beta, g, (size_t)m * (size_t)kb * sizeof(ST_double));
                hdfe_coef_chol_solve(X->Sd, m, X->dead, beta, kb);
                hdfe_coef_direct_state(m, kb, g, beta, f0, scale, S->tolerance, X->weakest, state);
                iterations++;
                HDFE_TRACE("hcm dense solve");
            }
            /* a round counts as one iteration even when nothing was left
             * for the kept effects to explain */
            total += iterations > 1 ? iterations : 1;
            if (ctools_cancel_requested())
            {
                rc = 1;
                goto done;
            }
            const int grouped = W->step && M->D.sorted && kb == 6 && M->nk == 2;
            hcm_eliminated(W, kb, a0, beta, grouped ? col : NULL);
            HDFE_TRACE("hcm eliminated");
            if (tiled)
            {
                hcm_transpose_tiles(&M->D, tiled, a0, beta);
                tiled = NULL;
            }
            else if (!grouped)
                hdfe_coef_rows_residual(&M->D, col, kb, a0, beta);
            HDFE_TRACE("hcm residual");
            if (!hdfe_coef_refine_span(state, kb, &first, &kb))
                break;
        }
        if (total > result.iterations)
            result.iterations = total;
    }

done:
    if (tiled)
        hcm_transpose_tiles(&M->D, tiled, NULL, NULL);
    if (rc)
    {
        result.status = rc;
        result.converged = 0;
    }
    else if (!result.converged)
        result.status = 430;
    return result;
}

HDFE_SolveResult hdfe_coef_multi_partial_out(const HDFE_State *S, hdfe_coef_plan *plan,
                                             ST_double *data, ST_int N, ST_int K,
                                             hdfe_coef_method method)
{
    hcm_context X;
    HDFE_SolveResult result = {0, 0, 0};
    const ST_retcode rc = hcm_setup(&X, S, plan, K, method);
    if (rc)
        result.status = rc;
    else
        result = hcm_solve(&X, S, data, N, K);
    hcm_context_free(&X);
    return result;
}

void *hdfe_coef_multi_prepare(const HDFE_State *S, ST_int K, hdfe_coef_method method,
                              ST_retcode *rc)
{
    hcm_context *X = (hcm_context *)malloc(sizeof(*X));
    if (!X)
    {
        *rc = 920;
        return NULL;
    }
    *rc = hcm_setup(X, S, NULL, K, method);
    if (*rc)
    {
        hcm_context_free(X);
        free(X);
        return NULL;
    }
    return X;
}

HDFE_SolveResult hdfe_coef_multi_solve(void *prepared, const HDFE_State *S, ST_double *data,
                                       ST_int N, ST_int K)
{
    return hcm_solve((hcm_context *)prepared, S, data, N, K);
}

void hdfe_coef_multi_free(void *prepared)
{
    if (!prepared)
        return;
    hcm_context_free((hcm_context *)prepared);
    free(prepared);
}
