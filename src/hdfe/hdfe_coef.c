/*
 * hdfe_coef.c
 *
 * Coefficient-space projection on two fixed effects, and the entry point
 * of the module (hdfe_coef.h)
 * Part of the ctools Stata plugin suite
 *
 * B is the effect with more levels and is eliminated; S is kept. With C the
 * cross-tabulation (rows B, columns S), N_B and N_S the weighted level
 * counts,
 *
 *     S = N_S - C' N_B^-1 C
 *
 * is applied through the cells. A row of C with a single cell (a worker
 * who never changes firm) links nothing: it only lowers the diagonal, so
 * the sweeps skip it.
 *
 * For each batch of columns:
 *   1. a0 = level means of B                       (one pass over the rows)
 *   2. g = D_S' W (x - D_B a0), f0 = |x - D_B a0|^2 (one pass over the rows)
 *   3. S b = g                                      (cells only)
 *   4. a = a0 - N_B^-1 C b, x <- x - a - b          (one pass over the rows)
 * Step 2 works on the B-demeaned column so that level means much larger
 * than the within variation cost no digits.
 */

#include <float.h>

#include "hdfe_coef_internal.h"

/* Largest kept effect solved by dense Cholesky: the factorization is n^3/3
 * operations on one core's worth of dot products (0.03 s at 1,000). */
#define HDFE_COEF_DENSE_MAX 1000

/* The dense path is taken when assembling and factoring S costs no more
 * than about a dozen sweeps of the iteration: one unit of dense work costs
 * 0.6 of one cell-column of a sweep (benchmarks/
 * benchmark_hdfe_coef.c, 10M rows: 2.5e8 units in 8 ms against 4 sweeps of
 * 4.3M cells and 3 columns in 4 ms). */
#define HDFE_COEF_DENSE_SWEEPS 20.0

/* Chunks of rows of B that scatter into private buffers in the fused sweep */
#define HDFE_COEF_SWEEP_CHUNKS 32
/* Cells per chunk below which more chunks only add overhead */
#define HDFE_COEF_CHUNK_CELLS 16384

void hc2_system_free(hc2_system *M)
{
    hdfe_crosstab_free(&M->C);
    free(M->invB);
    free(M->nSw);
    free(M->dS);
    free(M->diag);
    free(M->act);
    free(M->ch_act);
    free(M->ch_all);
    free(M->cptr);
    free(M->crow);
    free(M->cval);
    free(M->sptr);
    free(M->scol);
    free(M->sval);
    free(M->sdiag);
    free(M->sblk);
}

/* ========================================================================
 * Sweeps over the cells
 * ======================================================================== */

/* buf (nS x K, zeroed here) = sum over the rows a0..a1-1 of rows[] of
 * c_f (c_f' p) / n_f, with c_f the row's cells */
HDFE_COEF_KERNEL void hc2_chunk_scatter(const hc2_system *M, const ST_int *rows, ST_int a0,
                                        ST_int a1, const ST_double *RESTRICT p,
                                        ST_double *RESTRICT buf, const int K)
{
    const ST_int *RESTRICT rowptr = M->C.rowptr, *RESTRICT col = M->C.col;
    const ST_double *RESTRICT val = M->C.val, *RESTRICT invB = M->invB;
    ST_double s[HDFE_COEF_KMAX];
    memset(buf, 0, (size_t)M->nS * K * sizeof(ST_double));
    for (ST_int a = a0; a < a1; a++)
    {
        const ST_int f = rows[a];
        const ST_int e0 = rowptr[f], e1 = rowptr[f + 1];
        for (int k = 0; k < K; k++)
            s[k] = 0.0;
        if (val)
        {
            for (ST_int e = e0; e < e1; e++)
            {
                const ST_double *pj = p + (size_t)(col[e] - 1) * K;
                const ST_double v = val[e];
                for (int k = 0; k < K; k++)
                    s[k] += v * pj[k];
            }
        }
        else
        {
            for (ST_int e = e0; e < e1; e++)
            {
                const ST_double *pj = p + (size_t)(col[e] - 1) * K;
                for (int k = 0; k < K; k++)
                    s[k] += pj[k];
            }
        }
        const ST_double ib = invB[f];
        for (int k = 0; k < K; k++)
            s[k] *= ib;
        if (val)
        {
            for (ST_int e = e0; e < e1; e++)
            {
                ST_double *bj = buf + (size_t)(col[e] - 1) * K;
                const ST_double v = val[e];
                for (int k = 0; k < K; k++)
                    bj[k] += v * s[k];
            }
        }
        else
        {
            for (ST_int e = e0; e < e1; e++)
            {
                ST_double *bj = buf + (size_t)(col[e] - 1) * K;
                for (int k = 0; k < K; k++)
                    bj[k] += s[k];
            }
        }
    }
}

/* t[f] = (c_f' p) / n_f for the rows f0..f1-1 of B; with subtract,
 * t[f] -= (c_f' p) / n_f */
HDFE_COEF_KERNEL void hc2_rows_gather(const hc2_system *M, ST_int f0, ST_int f1,
                                      const ST_double *RESTRICT p, ST_double *RESTRICT t,
                                      const int subtract, const int K)
{
    const ST_int *RESTRICT rowptr = M->C.rowptr, *RESTRICT col = M->C.col;
    const ST_double *RESTRICT val = M->C.val, *RESTRICT invB = M->invB;
    ST_double s[HDFE_COEF_KMAX];
    for (ST_int f = f0; f < f1; f++)
    {
        for (int k = 0; k < K; k++)
            s[k] = 0.0;
        if (val)
        {
            for (ST_int e = rowptr[f]; e < rowptr[f + 1]; e++)
            {
                const ST_double *pj = p + (size_t)(col[e] - 1) * K;
                const ST_double v = val[e];
                for (int k = 0; k < K; k++)
                    s[k] += v * pj[k];
            }
        }
        else
        {
            for (ST_int e = rowptr[f]; e < rowptr[f + 1]; e++)
            {
                const ST_double *pj = p + (size_t)(col[e] - 1) * K;
                for (int k = 0; k < K; k++)
                    s[k] += pj[k];
            }
        }
        ST_double *tf = t + (size_t)f * K;
        const ST_double ib = invB[f];
        if (subtract)
        {
            for (int k = 0; k < K; k++)
                tf[k] -= s[k] * ib;
        }
        else
        {
            for (int k = 0; k < K; k++)
                tf[k] = s[k] * ib;
        }
    }
}

/* q[j] = n_j p[j] - sum over the cells of level j of c t[row] */
HDFE_COEF_KERNEL void hc2_cols_gather(const hc2_system *M, ST_int j0, ST_int j1,
                                      const ST_double *RESTRICT p, const ST_double *RESTRICT t,
                                      ST_double *RESTRICT q, const int K)
{
    const ST_int *RESTRICT cptr = M->cptr, *RESTRICT crow = M->crow;
    const ST_double *RESTRICT cval = M->cval;
    ST_double s[HDFE_COEF_KMAX];
    for (ST_int j = j0; j < j1; j++)
    {
        for (int k = 0; k < K; k++)
            s[k] = 0.0;
        if (cval)
        {
            for (ST_int e = cptr[j]; e < cptr[j + 1]; e++)
            {
                const ST_double *tf = t + (size_t)crow[e] * K;
                const ST_double v = cval[e];
                for (int k = 0; k < K; k++)
                    s[k] += v * tf[k];
            }
        }
        else
        {
            for (ST_int e = cptr[j]; e < cptr[j + 1]; e++)
            {
                const ST_double *tf = t + (size_t)crow[e] * K;
                for (int k = 0; k < K; k++)
                    s[k] += tf[k];
            }
        }
        const ST_double nj = M->nSw[j];
        const ST_double *pj = p + (size_t)j * K;
        ST_double *qj = q + (size_t)j * K;
        for (int k = 0; k < K; k++)
            qj[k] = nj * pj[k] - s[k];
    }
}

/* S written out: q[j] = diag[j] p[j] - sum over the entries of level j of
 * sval p[scol], for the levels j0..j1-1; a level's entries in stored order.
 * With M->sdiag_sweep the diagonal is M->sdiag, the sum of those sval. */
HDFE_COEF_KERNEL void hc2_merged_gather(const hc2_system *M, ST_int j0, ST_int j1,
                                        const ST_double *RESTRICT p, ST_double *RESTRICT q,
                                        const int K)
{
    const ST_int *RESTRICT sptr = M->sptr, *RESTRICT scol = M->scol;
    const ST_double *RESTRICT sval = M->sval;
    const ST_double *RESTRICT diag = M->sdiag_sweep ? M->sdiag : M->diag;
    ST_double s[HDFE_COEF_KMAX];
    for (ST_int j = j0; j < j1; j++)
    {
        for (int k = 0; k < K; k++)
            s[k] = 0.0;
        for (ST_int e = sptr[j]; e < sptr[j + 1]; e++)
        {
            const ST_double *pi = p + (size_t)scol[e] * K;
            const ST_double v = sval[e];
            for (int k = 0; k < K; k++)
                s[k] += v * pi[k];
        }
        const ST_double dj = diag[j];
        const ST_double *pj = p + (size_t)j * K;
        ST_double *qj = q + (size_t)j * K;
        for (int k = 0; k < K; k++)
            qj[k] = dj * pj[k] - s[k];
    }
}

/* hc2_merged_gather() and acc[k] += p[j,k] q[j,k], the levels in order */
HDFE_COEF_KERNEL void hc2_merged_gather_dot(const hc2_system *M, ST_int j0, ST_int j1,
                                            const ST_double *RESTRICT p, ST_double *RESTRICT q,
                                            ST_double *RESTRICT sums, const int K)
{
    const ST_int *RESTRICT sptr = M->sptr, *RESTRICT scol = M->scol;
    const ST_double *RESTRICT sval = M->sval;
    const ST_double *RESTRICT diag = M->sdiag_sweep ? M->sdiag : M->diag;
    ST_double s[HDFE_COEF_KMAX], acc[HDFE_COEF_KMAX];
    for (int k = 0; k < K; k++)
        acc[k] = 0.0;
    for (ST_int j = j0; j < j1; j++)
    {
        for (int k = 0; k < K; k++)
            s[k] = 0.0;
        for (ST_int e = sptr[j]; e < sptr[j + 1]; e++)
        {
            const ST_double *pi = p + (size_t)scol[e] * K;
            const ST_double v = sval[e];
            for (int k = 0; k < K; k++)
                s[k] += v * pi[k];
        }
        const ST_double dj = diag[j];
        const ST_double *pj = p + (size_t)j * K;
        ST_double *qj = q + (size_t)j * K;
        for (int k = 0; k < K; k++)
        {
            const ST_double v = dj * pj[k] - s[k];
            qj[k] = v;
            acc[k] += pj[k] * v;
        }
    }
    for (int k = 0; k < K; k++)
        sums[k] = acc[k];
}

/* Levels of S from which the sweep of S written out also takes the products
 * of the iteration (hdfe_coef_pcg_problem.apply_dot): its blocks are then
 * the iteration's, of HDFE_COEF_PCG_BLOCK levels, and below this there are
 * too few of them to share out */
#define HC2_MERGED_DOT_LEVELS (16 * HDFE_COEF_PCG_BLOCK)

/* q = S p with S written out, and the blocks' sums of p'q */
static void hc2_apply_dot(void *ctx, const ST_double *p, ST_double *q, ST_double *part)
{
    const hc2_sweep *W = (const hc2_sweep *)ctx;
    const hc2_system *M = W->M;
    const int K = W->K;
    const ST_int nS = M->nS;
    const ST_int nblk = (nS + HDFE_COEF_PCG_BLOCK - 1) / HDFE_COEF_PCG_BLOCK;
#pragma omp parallel for schedule(dynamic, 1)
    for (ST_int blk = 0; blk < nblk; blk++)
    {
        const ST_int j0 = blk * HDFE_COEF_PCG_BLOCK;
        const ST_int j1 = nS - j0 > HDFE_COEF_PCG_BLOCK ? j0 + HDFE_COEF_PCG_BLOCK : nS;
        HDFE_COEF_K_DISPATCH(
            K, hc2_merged_gather_dot(M, j0, j1, p, q, part + (size_t)blk * (size_t)K, KK))
    }
}

/* q = S p (both nS x K) */
void hc2_apply(void *ctx, const ST_double *p, ST_double *q)
{
    const hc2_sweep *W = (const hc2_sweep *)ctx;
    const hc2_system *M = W->M;
    const int K = W->K;
    const ST_int nS = M->nS, nB = M->nB;
    if (M->merged)
    {
        const int nsblk = M->nsblk;
        const ST_int *sblk = M->sblk;
        const int mpar =
            ((size_t)M->sptr[nS] + (size_t)nS) * (size_t)K > HDFE_COEF_PARALLEL_MIN && nsblk > 1;
        /* Reuse each worker for several contiguous runs of nonzeros.
         * Short products otherwise spend much of each PCG step joining
         * a team of which some workers receive no runs. */
        const int available = hdfe_coef_threads();
        const int blocks = (nsblk + 4) / 5;
        const int useful = blocks < 2 ? 2 : blocks;
        const int team = available < useful ? available : useful;
#pragma omp parallel for schedule(dynamic, 1) num_threads(team) if (mpar && team > 1)
        for (int c = 0; c < nsblk; c++)
        {
            HDFE_COEF_K_DISPATCH(K, hc2_merged_gather(M, sblk[c], sblk[c + 1], p, q, KK))
        }
        return;
    }
    const int par = (size_t)M->nnz_act * (size_t)K > HDFE_COEF_PARALLEL_MIN;
    if (!M->twopass)
    {
        const int nch = M->nch;
        const size_t stride = (size_t)nS * (size_t)K;
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
        for (int c = 0; c < nch; c++)
        {
            HDFE_COEF_K_DISPATCH(K, hc2_chunk_scatter(M, M->act, M->ch_act[c], M->ch_act[c + 1], p,
                                                      W->buf + (size_t)c * stride, KK))
        }
        /* chunks added in order */
#pragma omp parallel for schedule(static) if (par && stride > 4096)
        for (ST_int j = 0; j < nS; j++)
        {
            const ST_double dj = M->dS[j];
            for (int k = 0; k < K; k++)
            {
                const size_t ix = (size_t)j * K + k;
                ST_double acc = 0.0;
                for (int c = 0; c < nch; c++)
                    acc += W->buf[(size_t)c * stride + ix];
                q[ix] = dj * p[ix] - acc;
            }
        }
    }
    else
    {
        const ST_int nbB = (nB + 4095) / 4096, nbS = (nS + 1023) / 1024;
#pragma omp parallel for schedule(dynamic, 4) if (par)
        for (ST_int blk = 0; blk < nbB; blk++)
        {
            const ST_int f0 = blk * 4096, f1 = nB - f0 > 4096 ? f0 + 4096 : nB;
            HDFE_COEF_K_DISPATCH(K, hc2_rows_gather(M, f0, f1, p, W->tB, 0, KK))
        }
#pragma omp parallel for schedule(dynamic, 4) if (par)
        for (ST_int blk = 0; blk < nbS; blk++)
        {
            const ST_int j0 = blk * 1024, j1 = nS - j0 > 1024 ? j0 + 1024 : nS;
            HDFE_COEF_K_DISPATCH(K, hc2_cols_gather(M, j0, j1, p, W->tB, q, KK))
        }
    }
}

/* ========================================================================
 * Building the system
 * ======================================================================== */

/* Cells grouped by level of S (rows of B ascending within a level), for the
 * two-pass sweep and for writing S out: where they go. *dest_out receives
 * the position of each cell in that order (NULL when they arrive in it), for
 * hc2_by_column_values(); the caller frees it. */
static ST_retcode hc2_by_column(hc2_system *M, ST_int **dest_out)
{
    const hdfe_crosstab *C = &M->C;
    const ST_int nnz = C->nnz, nB = M->nB;
    ST_int *dest = NULL;
    int sorted = 0;
    *dest_out = NULL;
    ST_retcode rc =
        hdfe_coef_group_rows(nnz, C->col, M->nS, NULL, 0, &M->cptr, &dest, &sorted, NULL);
    if (rc)
        return rc;
    M->crow = (ST_int *)malloc((size_t)nnz * sizeof(ST_int));
    if (!M->crow)
    {
        free(dest);
        return 920;
    }
    ST_int *crow = M->crow;
#pragma omp parallel for schedule(dynamic, 1024) if (nnz > HDFE_COEF_PARALLEL_MIN)
    for (ST_int f = 0; f < nB; f++)
    {
        for (ST_int e = C->rowptr[f]; e < C->rowptr[f + 1]; e++)
            crow[dest ? dest[e] : e] = f;
    }
    *dest_out = dest;
    return 0;
}

/* The cells' weights in the order by column */
static void hc2_by_column_values(hc2_system *M, const ST_int *dest)
{
    const hdfe_crosstab *C = &M->C;
    const ST_int nnz = C->nnz;
    const ST_double *RESTRICT val = C->val;
    ST_double *RESTRICT cval = M->cval;
#pragma omp parallel for schedule(static) if (nnz > HDFE_COEF_PARALLEL_MIN)
    for (ST_int e = 0; e < nnz; e++)
        cval[dest ? dest[e] : e] = val[e];
}

/* ========================================================================
 * S written out
 *
 * A row of B with the cells (j1 .. jc) of weights (v1 .. vc) and 1 / n its
 * invB takes vx vy / n from the entry (jx, jy) of S for every pair of its
 * cells. Summed over the rows of B, those are the entries of S off its
 * diagonal: each is stored once per level, however many rows of B link the
 * two levels, and the sweep is one gather per stored entry from the vector
 * itself (nothing of the size of B is read or written).
 *
 * Level j owns its entries: the cells of column j, rows of B ascending,
 * and for each of them the other cells of that row in their order. A level
 * met for the first time opens an entry (so the entries of j are in the
 * order their levels first appear) and every later meeting adds to it, in
 * that same order. Nothing depends on the threads: a level is one thread's
 * work from start to end. Every stored value is a sum of products of
 * weights, none negative: nothing is subtracted in it, and the entries
 * (j, i) and (i, j) are the same bits.
 * ======================================================================== */

/* S is written out when the pairs of cells of the rows of B, counted both
 * ways (as many entries at most), are at most HC2_MERGED_KEEP times the
 * cells of those rows. Up to HC2_MERGED_PAIRS times, it is written out when
 * the pairs merge into that few entries (teachers of a school shared by
 * hundreds of students), which a sixteenth of the levels is asked first.
 *
 * An entry costs one gather from a vector of the kept effect; a cell costs
 * the sweeps two (and the two-pass sweep a vector of the eliminated effect).
 * At 10M rows, 3 columns, 12 threads (benchmarks/benchmark_hdfe_coef.c): with
 * 0.6 to 0.7 entries per cell (akmreg, school, school6) an iteration takes a
 * fifth to a seventh of the time, with 2.3 (sparse: two and three rows to a
 * level, at random) three quarters; writing S out costs what five to eight
 * of the sweeps it replaces did, the cells by column included. With 3.2
 * entries per cell (sparse5) the sweeps are no cheaper, and counting all the
 * entries to find that out cost 7% of the projection: hence the sample.
 *
 * Kept, S takes 12 bytes an entry, at most 30 a row of the data; while it is
 * built, 16 more an entry in the threads' blocks. */
#ifndef HC2_MERGED_KEEP
#define HC2_MERGED_KEEP 2.5
#endif
#ifndef HC2_MERGED_PAIRS
#define HC2_MERGED_PAIRS 6.0
#endif
/* The levels asked: the first HC2_MERGED_SAMPLE_LEVELS of every
 * HC2_MERGED_SAMPLE_EVERY */
#define HC2_MERGED_SAMPLE_EVERY 256
#define HC2_MERGED_SAMPLE_LEVELS 16
/* S is written out for more kept levels than this (the dense path's limit:
 * below it the automatic method may factor S, which works on the cells) */
#ifndef HC2_MERGED_MIN_LEVELS
#define HC2_MERGED_MIN_LEVELS HDFE_COEF_DENSE_MAX
#endif
/* Levels of S per stretch of the loops that build it */
#define HC2_MERGED_STRETCH 256
/* Merging does several operations per cell. Starting at 16,384 cells,
 * with shorter stretches and smaller teams for sparse products, cut
 * projection time by a third on akmreg (benchmarks/benchmark_hdfe_coef.c,
 * 500,000 rows, three columns, 12 threads, 100 rows per firm). */
#define HC2_MERGED_PARALLEL_MIN 16384
/* Entries and levels of S per block of the sweep */
#define HC2_MERGED_BLOCK 4096
/* The threads' arrays over the levels of S may use this much memory together
 * while S is built */
#define HC2_MERGED_SCRATCH_BYTES ((size_t)256 << 20)
/* Entries of a block that a thread writes levels into, one after the other */
#define HC2_MERGED_ARENA 65536

/* Threads that may each hold an array over the levels of S, `each` bytes a level */
static int hc2_merged_threads(ST_int nS, size_t each)
{
    int t = hdfe_coef_threads();
    while (t > 1 && (size_t)nS * each * (size_t)t > HC2_MERGED_SCRATCH_BYTES)
        t--;
    return t;
}

/* The number of the calling thread in its team */
static inline int hc2_merged_thread(void)
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

/* 1 / n of row f of B and the weight of its cell of level j, from its cells
 * x0..x1-1: n added up as hc2_system_values() adds it, so *ib is M->invB[f]
 * to the bit before that is set */
HDFE_COEF_KERNEL void hc2_merged_row(const ST_int *RESTRICT col, const ST_double *RESTRICT val,
                                     ST_int x0, ST_int x1, ST_int j, ST_double *ib, ST_double *vj)
{
    if (!val)
    {
        *vj = 1.0;
        *ib = 1.0 / (ST_double)(x1 - x0);
        return;
    }
    ST_double total = 0.0, mine = 0.0;
    for (ST_int x = x0; x < x1; x++)
    {
        total += val[x];
        mine = col[x] - 1 == j ? val[x] : mine;
    }
    *vj = mine;
    *ib = total > 0.0 ? 1.0 / total : 0.0;
}

/* An entry while S is written out, and what a level of S was last met for:
 * the level it was met for (the low half) and the place of the entry (the
 * high half), in one word */
typedef struct
{
    ST_double val;
    ST_int col;
} hc2_entry;
#define HC2_MARK(tag, slot) (((uint64_t)(uint32_t)(slot) << 32) | (uint64_t)(uint32_t)(tag))

/* The levels other than j that the rows of B of level j's cells meet: their
 * number. tag marks level j (no other level's, and not a mark's starting
 * value). With out != NULL the entries are written there in the order their
 * levels first appear, with their values when valued. */
HDFE_COEF_KERNEL ST_int hc2_merged_level(const hc2_system *M, ST_int j, uint64_t *RESTRICT mark,
                                         const uint32_t tag, hc2_entry *RESTRICT out,
                                         const int valued, const int weighted)
{
    const ST_int *RESTRICT rowptr = M->C.rowptr, *RESTRICT col = M->C.col;
    const ST_double *RESTRICT val = weighted ? M->C.val : NULL;
    const ST_int *RESTRICT cptr = M->cptr, *RESTRICT crow = M->crow;
    ST_int n = 0;
    for (ST_int e = cptr[j]; e < cptr[j + 1]; e++)
    {
        const ST_int f = crow[e], x0 = rowptr[f], x1 = rowptr[f + 1];
        if (x1 - x0 < 2)
            continue;
        ST_double ib = 0.0, vj = 0.0;
        if (valued)
            hc2_merged_row(col, val, x0, x1, j, &ib, &vj);
        for (ST_int x = x0; x < x1; x++)
        {
            const ST_int i = col[x] - 1;
            if (i == j)
                continue;
            const uint64_t was = mark[i];
            const int fresh = (uint32_t)was != tag;
            const ST_int at = fresh ? n : (ST_int)(uint32_t)(was >> 32);
            mark[i] = HC2_MARK(tag, at);
            n += fresh;
            if (!out)
                continue;
            out[at].col = i;
            if (valued)
            {
                const ST_double add = val ? val[x] * vj * ib : ib;
                out[at].val = (fresh ? 0.0 : out[at].val) + add;
            }
        }
    }
    return n;
}

/* The values of the entries of level j, already listed: every pair of cells'
 * vx vy / n added in the order of hc2_merged_level(). pos (nS) is scratch of
 * the calling thread. */
HDFE_COEF_KERNEL void hc2_merged_level_values(const hc2_system *M, ST_int j, ST_int *RESTRICT pos)
{
    const ST_int *RESTRICT rowptr = M->C.rowptr, *RESTRICT col = M->C.col;
    const ST_double *RESTRICT val = M->C.val;
    const ST_int *RESTRICT cptr = M->cptr, *RESTRICT crow = M->crow;
    const ST_int *RESTRICT scol = M->scol;
    ST_double *RESTRICT sval = M->sval;
    for (ST_int e = M->sptr[j]; e < M->sptr[j + 1]; e++)
    {
        pos[scol[e]] = e;
        sval[e] = 0.0;
    }
    for (ST_int e = cptr[j]; e < cptr[j + 1]; e++)
    {
        const ST_int f = crow[e], x0 = rowptr[f], x1 = rowptr[f + 1];
        if (x1 - x0 < 2)
            continue;
        ST_double ib, vj;
        hc2_merged_row(col, val, x0, x1, j, &ib, &vj);
        for (ST_int x = x0; x < x1; x++)
        {
            const ST_int i = col[x] - 1;
            if (i != j)
                sval[pos[i]] += val ? val[x] * vj * ib : ib;
        }
    }
}

/* sdiag[j] = the sum of level j's stored values, in stored order */
HDFE_COEF_KERNEL void hc2_merged_level_sum(const hc2_system *M, ST_int j)
{
    ST_double total = 0.0;
    for (ST_int e = M->sptr[j]; e < M->sptr[j + 1]; e++)
        total += M->sval[e];
    M->sdiag[j] = total;
}

/* A thread's entries while S is written out: blocks, the newest first, each
 * a header and then its entries */
typedef union hc2_block
{
    union hc2_block *next;
    hc2_entry align_; /* the entries that follow are aligned as this one */
} hc2_block;
typedef struct
{
    hc2_block *blocks;
    hc2_entry *at; /* where the next level's entries go */
    ST_int left;   /* entries the newest block still takes */
    char pad_[HDFE_COEF_PAD * sizeof(ST_double)];
} hc2_arena;

/* Room for n more entries in a row: 0 when memory runs out */
static int hc2_arena_room(hc2_arena *a, ST_int n)
{
    if (n <= a->left)
        return 1;
    const ST_int cap = n > HC2_MERGED_ARENA ? n : HC2_MERGED_ARENA;
    hc2_block *b = (hc2_block *)malloc(sizeof(hc2_block) + (size_t)cap * sizeof(hc2_entry));
    if (!b)
        return 0;
    b->next = a->blocks;
    a->blocks = b;
    a->at = (hc2_entry *)(b + 1);
    a->left = cap;
    return 1;
}

/*
 * The entries of S off its diagonal, from the cells by column (M->cptr,
 * M->crow); with valued, their values from the cell weights (M->C.val, the
 * weights hc2_system_values() will be given). M->merged is set when S is
 * kept: it is given up (nothing of it stays allocated, 0 is returned) when
 * it has more than `most` entries. `pairs` is the number of pairs of cells
 * of the rows of B, both ways: with no more of them than `most` there cannot
 * be too many entries, and otherwise the sampled levels say first whether
 * the pairs merge into few enough (if they mislead, S is given up once it
 * is listed). Returns 0 or 920.
 *
 * One pass lists a level's entries, in a block of the thread that works on
 * it (a level's entries are at most the other cells of its rows of B, which
 * the pass counts first: that also brings those rows into the cache); the
 * levels' entries are then copied to their places.
 */
static ST_retcode hc2_merged_build(hc2_system *M, long long pairs, long long most, int valued)
{
    const ST_int nS = M->nS, nnz = M->C.nnz;
    const ST_int *rowptr = M->C.rowptr, *cptr = M->cptr, *crow = M->crow;
    const int weighted = valued && M->C.val != NULL;
    const int stretch = nS < 32768 ? 64 : HC2_MERGED_STRETCH;
    const int tuse = nnz > HC2_MERGED_PARALLEL_MIN ? hc2_merged_threads(nS, sizeof(uint64_t)) : 1;
    ST_retcode rc = 0;
    long long total = 0;
    int failed = 0;
    ST_int *sptr = (ST_int *)malloc(((size_t)nS + 1) * sizeof(ST_int));
    hc2_entry **where = NULL;
    hc2_arena *arena = NULL;
    if (!sptr)
    {
        rc = 920;
        goto done;
    }

    /* every thread marks the levels in an array of its own */
    if (pairs > most)
    {
        /* entries and pairs of the sampled levels */
        long long seen = 0, of = 0;
        const ST_int nsample = (nS - 1) / HC2_MERGED_SAMPLE_EVERY + 1;
#pragma omp parallel num_threads(tuse) reduction(+ : seen, of) reduction(| : failed) if (tuse > 1)
        {
            uint64_t *mark = (uint64_t *)malloc((size_t)nS * sizeof(uint64_t));
            if (!mark)
                failed = 1;
            else
                memset(mark, 0xFF, (size_t)nS * sizeof(uint64_t));
#pragma omp for schedule(dynamic, 16)
            for (ST_int s = 0; s < nsample; s++)
            {
                const ST_int j0 = s * HC2_MERGED_SAMPLE_EVERY;
                const ST_int j1 = nS - j0 > HC2_MERGED_SAMPLE_LEVELS ? j0 + HC2_MERGED_SAMPLE_LEVELS : nS;
                for (ST_int j = j0; mark && j < j1; j++)
                {
                    seen += hc2_merged_level(M, j, mark, (uint32_t)j, NULL, 0, 0);
                    for (ST_int e = cptr[j]; e < cptr[j + 1]; e++)
                        of += rowptr[crow[e] + 1] - rowptr[crow[e]] - 1;
                }
            }
            free(mark);
        }
        if (failed)
        {
            rc = 920;
            goto done;
        }
        /* as many entries a pair in every level as in the sampled ones: too many? */
        if ((ST_double)seen * (ST_double)pairs > (ST_double)most * (ST_double)of)
            goto done;
    }

    where = (hc2_entry **)malloc((size_t)nS * sizeof(*where));
    arena = (hc2_arena *)calloc((size_t)tuse, sizeof(*arena));
    if (!where || !arena)
    {
        rc = 920;
        goto done;
    }
#pragma omp parallel num_threads(tuse) reduction(+ : total) reduction(| : failed) if (tuse > 1)
    {
        hc2_arena *a = &arena[hc2_merged_thread()];
        uint64_t *mark = (uint64_t *)malloc((size_t)nS * sizeof(uint64_t));
        if (!mark)
            failed = 1;
        else
            memset(mark, 0xFF, (size_t)nS * sizeof(uint64_t));
#pragma omp for schedule(dynamic, stretch)
        for (ST_int j = 0; j < nS; j++)
        {
            if (failed)
                continue;
            long long bound = 0;
            for (ST_int e = cptr[j]; e < cptr[j + 1]; e++)
            {
                if (e + HDFE_COEF_PREFETCH < nnz)
                    HDFE_COEF_PREFETCH_READ(rowptr + crow[e + HDFE_COEF_PREFETCH]);
                const ST_int x0 = rowptr[crow[e]];
                HDFE_COEF_PREFETCH_READ(M->C.col + x0);
                if (weighted)
                    HDFE_COEF_PREFETCH_READ(M->C.val + x0);
                bound += rowptr[crow[e] + 1] - x0 - 1;
            }
            if (bound > nS - 1)
                bound = nS - 1;
            if (!hc2_arena_room(a, (ST_int)bound))
            {
                failed = 1;
                continue;
            }
            const ST_int n = weighted ? hc2_merged_level(M, j, mark, (uint32_t)j, a->at, valued, 1)
                                      : hc2_merged_level(M, j, mark, (uint32_t)j, a->at, valued, 0);
            where[j] = a->at;
            sptr[j + 1] = n;
            if (n > 0)
            {
                a->at += n;
                a->left -= n;
            }
            total += n;
        }
        free(mark);
    }
    if (failed || total > most || total > 2147483647LL)
    {
        rc = failed ? 920 : 0;
        goto done;
    }
    sptr[0] = 0;
    for (ST_int j = 0; j < nS; j++)
        sptr[j + 1] += sptr[j];
    M->scol = (ST_int *)malloc((size_t)(total > 0 ? total : 1) * sizeof(ST_int));
    M->sval = (ST_double *)malloc((size_t)(total > 0 ? total : 1) * sizeof(ST_double));
    M->sdiag = (ST_double *)malloc((size_t)nS * sizeof(ST_double));
    int nsblk = (int)((total + nS) / HC2_MERGED_BLOCK);
    if (nsblk < 1)
        nsblk = 1;
    M->nsblk = nsblk;
    M->sblk = hdfe_coef_chunks(sptr, NULL, nS, nsblk);
    if (!M->scol || !M->sval || !M->sdiag || !M->sblk)
    {
        rc = 920;
        goto done;
    }
    M->sptr = sptr;
    sptr = NULL;
    {
        ST_int *RESTRICT scol = M->scol;
        ST_double *RESTRICT sval = M->sval;
        const ST_int *RESTRICT ptr = M->sptr;
#pragma omp parallel for schedule(dynamic, stretch) if (tuse > 1)
        for (ST_int j = 0; j < nS; j++)
        {
            const hc2_entry *RESTRICT from = where[j];
            const ST_int s0 = ptr[j], n = ptr[j + 1] - s0;
            for (ST_int x = 0; x < n; x++)
                scol[s0 + x] = from[x].col;
            if (valued)
            {
                for (ST_int x = 0; x < n; x++)
                    sval[s0 + x] = from[x].val;
                hc2_merged_level_sum(M, j);
            }
        }
    }
    M->merged = 1;
    M->svalued = valued;

done:
    for (int t = 0; arena && t < tuse; t++)
    {
        while (arena[t].blocks)
        {
            hc2_block *b = arena[t].blocks;
            arena[t].blocks = b->next;
            free(b);
        }
    }
    free(arena);
    free(where);
    free(sptr);
    return rc;
}

/* The values of the entries, and their sums, from the cell weights. Returns
 * 0 or 920. */
static ST_retcode hc2_merged_values(hc2_system *M)
{
    const ST_int nS = M->nS;
    const int stretch = nS < 32768 ? 64 : HC2_MERGED_STRETCH;
    const int tuse = M->C.nnz > HC2_MERGED_PARALLEL_MIN ? hc2_merged_threads(nS, sizeof(ST_int)) : 1;
    /* every level writes the positions it reads: no starting values */
    ST_int *slots = (ST_int *)malloc((size_t)tuse * (size_t)nS * sizeof(ST_int));
    if (!slots)
        return 920;
#pragma omp parallel num_threads(tuse) if (tuse > 1)
    {
        ST_int *pos = slots + (size_t)hc2_merged_thread() * (size_t)nS;
#pragma omp for schedule(dynamic, stretch)
        for (ST_int j = 0; j < nS; j++)
        {
            hc2_merged_level_values(M, j, pos);
            hc2_merged_level_sum(M, j);
        }
    }
    free(slots);
    return 0;
}

/* The effect that is eliminated (the one with more levels) and the one kept */
static void hc2_system_open(hc2_system *M, const HDFE_State *S)
{
    memset(M, 0, sizeof(*M));
    const int b = S->factors[1].num_levels > S->factors[0].num_levels ? 1 : 0;
    const FE_Factor *fB = &S->factors[b], *fS = &S->factors[1 - b];
    M->N = S->N;
    M->nB = fB->num_levels;
    M->nS = fS->num_levels;
    M->lvB = fB->levels;
    M->lvS = fS->levels;
}

/* What the cells of M->C decide whatever their weights: the storage of the
 * weights' part, the rows of B that link levels, the plan of the sweeps.
 * weighted: the cells will carry weights; kept: they do not carry them yet
 * (a plan's structure, whose weights come with every call). *cdest is
 * hc2_by_column()'s. */
static ST_retcode hc2_system_structure(hc2_system *M, int allow_twopass, int weighted, int kept,
                                       ST_int **cdest)
{
    const ST_int N = M->N, nB = M->nB, nS = M->nS;
    const hdfe_crosstab *C = &M->C;
    const ST_int *rowptr = C->rowptr;
    *cdest = NULL;

    M->invB = (ST_double *)malloc((size_t)nB * sizeof(ST_double));
    M->nSw = (ST_double *)malloc((size_t)nS * sizeof(ST_double));
    M->dS = (ST_double *)malloc((size_t)nS * sizeof(ST_double));
    M->diag = (ST_double *)malloc((size_t)nS * sizeof(ST_double));
    M->act = (ST_int *)malloc((size_t)nB * sizeof(ST_int));
    if (!M->invB || !M->nSw || !M->dS || !M->diag || !M->act)
        return 920;

    ST_int nact = 0, nnz_act = 0;
    long long pairs = 0; /* of cells in a row of B, both ways */
    for (ST_int f = 0; f < nB; f++)
    {
        const ST_int cells = rowptr[f + 1] - rowptr[f];
        if (cells >= 2)
        {
            M->act[nact++] = f;
            nnz_act += cells;
            pairs += (long long)cells * (cells - 1);
        }
    }
    M->nact = nact;
    M->nnz_act = nnz_act;

    /* The fused sweep scatters into one private buffer per chunk; it is
     * used while those buffers stay small next to the cells they replace.
     * Otherwise the sweep gathers twice, by row and then by column. */
    int nch = nnz_act / HDFE_COEF_CHUNK_CELLS;
    if (nch > HDFE_COEF_SWEEP_CHUNKS)
        nch = HDFE_COEF_SWEEP_CHUNKS;
    if (nch < 1)
        nch = 1;
    const int wanted = nch;
    while (nch > 1 && (long long)nS * nch * 4 > (long long)nnz_act)
        nch /= 2;
    M->twopass = allow_twopass && nch < wanted && nch < 8 && nnz_act >= 200000;
    M->nch = nch;
    M->ch_act = hdfe_coef_chunks(rowptr, M->act, nact, nch);
    M->ch_all = hdfe_coef_chunks(rowptr, NULL, nB, nch);
    if (!M->ch_act || !M->ch_all)
        return 920;

    M->D.N = N;
    M->D.nB = nB;
    M->D.m = nS;
    M->D.nk = 1;
    M->D.sorted = C->sorted;
    M->D.lvB = M->lvB;
    M->D.lvk[0] = M->lvS;
    M->D.off[0] = 0;
    M->D.off[1] = nS;
    M->D.invB = M->invB;

    /* S written out, when the pairs of cells are few enough to list (stars
     * of two to four cells: workers and their firms, students and their
     * teachers) and merge into few enough entries. The dense path keeps the
     * cells (allow_twopass is 0 for it, and the automatic method takes it
     * only up to HDFE_COEF_DENSE_MAX levels). */
    const int candidate = allow_twopass && nS > HC2_MERGED_MIN_LEVELS && nact > 0 &&
                          (ST_double)pairs <= HC2_MERGED_PAIRS * (ST_double)nnz_act &&
                          pairs <= 2147483647LL;
    if (!M->twopass && !candidate)
        return 0;
    ST_int *dest = NULL;
    HDFE_TRACE_T0();
    ST_retcode rc = hc2_by_column(M, &dest);
    HDFE_TRACE("hc2 cells by column");
    if (!rc && candidate)
    {
        const long long most = (long long)(HC2_MERGED_KEEP * (ST_double)nnz_act);
        rc = hc2_merged_build(M, pairs, most, !kept);
        HDFE_TRACE("hc2 merged: pairs=%lld kept=%d entries=%d", pairs, M->merged,
                   M->merged ? (int)M->sptr[nS] : 0);
    }
    if (!rc && M->merged)
    {
        M->twopass = 0;
        /* A changing set of weights will be read by kept level. Retain
         * the cell number, in the order of crow, instead of the forward
         * permutation used by the two-pass sweep. */
        if (kept && C->nnz >= HC2_MERGED_PARALLEL_MIN)
        {
            const ST_int nnz = C->nnz;
            ST_int *rev = (ST_int *)malloc((size_t)nnz * sizeof(ST_int));
            if (rev)
            {
#pragma omp parallel for schedule(static) if (nnz > HDFE_COEF_PARALLEL_MIN)
                for (ST_int x = 0; x < nnz; x++)
                    rev[dest ? dest[x] : x] = x;
                *cdest = rev;
            }
        }
    }
    else if (!rc && M->twopass)
    {
        if (weighted)
        {
            M->cval = (ST_double *)malloc((size_t)C->nnz * sizeof(ST_double));
            if (!M->cval)
                rc = 920;
            *cdest = dest;
            dest = NULL;
        }
    }
    else if (!rc)
    {
        /* the fused sweep after all */
        free(M->cptr);
        free(M->crow);
        M->cptr = M->crow = NULL;
    }
    free(dest);
    return rc;
}

/* A kept level owns its counts, diagonal, and every entry of its
 * row of the graph. The rows of B in crow are ascending, so consuming
 * them through the same chunk boundaries gives the exact same sums
 * as the private count arrays. ch_all can include empty chunks.
 * Each cell contributes its weight once and its off-diagonal products
 * in the order of hc2_merged_level_values. */
static ST_retcode hc2_kept_levels(hc2_system *M, const ST_int *RESTRICT cell,
                                  hdfe_coef_buf *scratch)
{
    const ST_int nS = M->nS;
    const int threads = hc2_merged_threads(nS, sizeof(ST_int));
    const ST_int *RESTRICT rowptr = M->C.rowptr, *RESTRICT col = M->C.col;
    const ST_int *RESTRICT cptr = M->cptr, *RESTRICT crow = M->crow;
    const ST_int *RESTRICT sptr = M->sptr, *RESTRICT scol = M->scol;
    const ST_double *RESTRICT val = M->C.val, *RESTRICT invB = M->invB;
    ST_double *RESTRICT sval = M->sval;
    ST_int *slots = (ST_int *)hdfe_coef_buf_get(scratch, (size_t)threads * nS * sizeof(ST_int));
    if (!slots)
        return 920;
#pragma omp parallel num_threads(threads) if (threads > 1)
    {
        ST_int *RESTRICT pos = slots + (size_t)hc2_merged_thread() * nS;
#pragma omp for schedule(dynamic, 64)
        for (ST_int j = 0; j < nS; j++)
        {
            for (ST_int e = sptr[j]; e < sptr[j + 1]; e++)
            {
                pos[scol[e]] = e;
                sval[e] = 0.0;
            }
            ST_double count = 0.0, single = 0.0, square = 0.0;
            ST_int e = cptr[j], end = cptr[j + 1];
            for (int c = 0; c < M->nch; c++)
            {
                const ST_int f1 = M->ch_all[c + 1];
                ST_double nc = 0.0, ns = 0.0, sq = 0.0;
                while (e < end && crow[e] < f1)
                {
                    const ST_int f = crow[e], me = cell[e++];
                    const ST_int x0 = rowptr[f], x1 = rowptr[f + 1];
                    const ST_double v = val[me];
                    nc += v;
                    if (x1 - x0 == 1)
                    {
                        ns += v;
                        continue;
                    }
                    const ST_double ib = invB[f];
                    sq += v * v * ib;
                    for (ST_int x = x0; x < x1; x++)
                        if (x != me)
                            sval[pos[col[x] - 1]] += val[x] * v * ib;
                }
                count += nc;
                single += ns;
                square += sq;
            }
            M->nSw[j] = count;
            M->dS[j] = count - single;
            M->diag[j] = count - single - square;
            ST_double total = 0.0;
            for (ST_int x = sptr[j]; x < sptr[j + 1]; x++)
                total += sval[x];
            M->sdiag[j] = total;
        }
    }
    return 0;
}

/* What follows the weights, from the cell weights M->C.val (NULL: every cell
 * weighs one) and the row weights w: the level counts of both effects, the
 * diagonal of S and the cells by column. scratch holds the chunks' sums.
 * Returns 0 or 920. */
static ST_retcode hc2_system_values(hc2_system *M, const ST_double *w, const ST_int *cdest,
                                    hdfe_coef_buf *scratch)
{
    const ST_int nB = M->nB, nS = M->nS;
    const hdfe_crosstab *C = &M->C;
    const ST_int *rowptr = C->rowptr, *col = C->col;
    const ST_double *val = C->val;
    const int par = C->nnz > HDFE_COEF_PARALLEL_MIN;
    const int nch = M->nch;
    M->w = w;
    M->D.w = w;

    /* weighted counts of B, each over its cells in order */
    ST_double *invB = M->invB;
#pragma omp parallel for schedule(static) if (par)
    for (ST_int f = 0; f < nB; f++)
    {
        ST_double total = 0.0;
        if (val)
        {
            for (ST_int e = rowptr[f]; e < rowptr[f + 1]; e++)
                total += val[e];
        }
        else
            total = (ST_double)(rowptr[f + 1] - rowptr[f]);
        invB[f] = total > 0.0 ? 1.0 / total : 0.0;
    }

    if (M->merged && !M->svalued && cdest && val)
        return hc2_kept_levels(M, cdest, scratch);

    /* Weighted counts of S, the part of them in single-cell rows and the
     * diagonal of S: per chunk, then chunks in order. */
    {
        const size_t stride = (size_t)3 * (size_t)nS;
        ST_double *acc =
            (ST_double *)hdfe_coef_buf_get(scratch, (size_t)nch * stride * sizeof(ST_double));
        if (!acc)
            return 920;
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
        for (int c = 0; c < nch; c++)
        {
            ST_double *RESTRICT count = acc + (size_t)c * stride;
            ST_double *RESTRICT single = count + nS, *RESTRICT square = count + 2 * (size_t)nS;
            memset(count, 0, stride * sizeof(ST_double));
            for (ST_int f = M->ch_all[c]; f < M->ch_all[c + 1]; f++)
            {
                const ST_int e0 = rowptr[f], e1 = rowptr[f + 1];
                if (e1 - e0 == 1)
                {
                    const ST_double v = val ? val[e0] : 1.0;
                    count[col[e0] - 1] += v;
                    single[col[e0] - 1] += v;
                    continue;
                }
                const ST_double ib = invB[f];
                for (ST_int e = e0; e < e1; e++)
                {
                    const ST_double v = val ? val[e] : 1.0;
                    count[col[e] - 1] += v;
                    square[col[e] - 1] += v * v * ib;
                }
            }
        }
        for (ST_int j = 0; j < nS; j++)
        {
            ST_double count = 0.0, single = 0.0, square = 0.0;
            for (int c = 0; c < nch; c++)
            {
                const ST_double *a = acc + (size_t)c * stride;
                count += a[j];
                single += a[(size_t)nS + j];
                square += a[2 * (size_t)nS + j];
            }
            M->nSw[j] = count;
            M->dS[j] = count - single;
            M->diag[j] = count - single - square;
        }
    }
    if (M->twopass && M->cval)
        hc2_by_column_values(M, cdest);
    if (M->merged && !M->svalued)
    {
        HDFE_TRACE_T0();
        const ST_retcode rc = hc2_merged_values(M);
        HDFE_TRACE("hc2 merged values");
        return rc;
    }
    return 0;
}

ST_retcode hc2_system_build_levels(hc2_system *M, ST_int N, const ST_int *lvB, ST_int nB,
                                   const ST_int *lvS, ST_int nS, const ST_double *w,
                                   int allow_twopass)
{
    memset(M, 0, sizeof(*M));
    M->N = N;
    M->nB = nB;
    M->nS = nS;
    M->lvB = lvB;
    M->lvS = lvS;
    ST_retcode rc = hdfe_crosstab_build(&M->C, N, lvB, nB, lvS, nS, w);
    if (rc)
        return rc;
    ST_int *cdest = NULL;
    hdfe_coef_buf scratch = {NULL, 0};
    rc = hc2_system_structure(M, allow_twopass, M->C.val != NULL, 0, &cdest);
    if (!rc)
        rc = hc2_system_values(M, w, cdest, &scratch);
    free(cdest);
    hdfe_coef_buf_free(&scratch);
    if (M->merged)
    {
        /* the cells by column have served: nothing derives values again */
        free(M->cptr);
        free(M->crow);
        M->cptr = M->crow = NULL;
    }
    return rc;
}

/* Cells in B order with one weight per distinct (B,S), as produced
 * by the reduced system. Keep the graph but refresh every value. */
ST_retcode hc2_refresh_cells(hc2_system *M, ST_int N, const ST_int *lvB, ST_int nB,
                              const ST_int *lvS, ST_int nS, const ST_double *w, ST_int **perm,
                              hdfe_coef_buf *scratch)
{
    if (!M->C.rowptr)
    {
        M->N = N;
        M->nB = nB;
        M->nS = nS;
        M->lvB = lvB;
        M->lvS = lvS;
        ST_retcode rc = hdfe_crosstab_build(&M->C, N, lvB, nB, lvS, nS, w);
        if (!rc)
            rc = hc2_system_structure(M, 1, 1, 1, perm);
        if (rc)
        {
            hc2_system_free(M);
            memset(M, 0, sizeof(*M));
            free(*perm);
            *perm = NULL;
            return rc;
        }
    }
    M->C.val = w;
    return hc2_system_values(M, w, *perm, scratch);
}

size_t hc2_sweep_doubles(const hc2_system *M, int K)
{
    if (M->merged)
        return (size_t)K;
    return (M->twopass ? (size_t)M->nB : (size_t)M->nch * (size_t)M->nS) * (size_t)K;
}

/* The system for one projection: nothing is kept */
static ST_retcode hc2_system_build(hc2_system *M, const HDFE_State *S, int allow_twopass)
{
    hc2_system_open(M, S);
    return hc2_system_build_levels(M, M->N, M->lvB, M->nB, M->lvS, M->nS, S->weights,
                                   allow_twopass);
}

/* ========================================================================
 * The system kept between projections (hdfe_coef_plan)
 * ======================================================================== */

enum
{
    HC2_BUF_COUNTS, /* hc2_system_values' chunk sums */
    HC2_BUF_A0,
    HC2_BUF_G,
    HC2_BUF_B,
    HC2_BUF_DENSE,
    HC2_BUF_DEAD,
    HC2_BUF_SWEEP,
    HC2_BUF_PCG,
    HC2_BUF_MINV,
    HC2_BUF_SUMS, /* hc2_dense_sum()'s chunk matrices */
    HC2_BUF_ROWS, /* and dense rows */
    HC2_BUF_CELLS, /* weights of any range: the cells' sums of a batch */
    HC2_BUF_AFTER, /* and every thread's sums over the later cells of a row of B */
    HC2_BUFS
};

/* What a kept system holds besides for weights of any range ("Weights of any
 * range" below): the cells in the order by level of S, every cell's rest,
 * and S written out where that pays and the kept system does not hold it. */
typedef struct
{
    int state; /* 0: not asked for yet; 1: S is written out; 2: the sweep takes the cells */
    int own;   /* the kept system does not hold S written out: the cells by level and, in
                  state 1, the entries are the arrays below */
    ST_int *cptr, *crow; /* own: cells by level of S, rows of B ascending within a level */
    ST_int *sptr, *scol; /* own, state 1: as hc2_system's */
    ST_double *sval;
    ST_int *sblk;
    int nsblk;
    ST_double *sdiag; /* own: nS, the diagonal of S as a sum (of the level's entries in state
                         1, of its cells' c rest / n in state 2) */
    ST_int *ccell;    /* nnz: the cell at each place of the order by level of S */
    ST_double *rest;  /* nnz: the summed weight of the other cells of the cell's row of B */
    ST_int longest;   /* the most cells of a row of B (at least 1) */
    /* the weights (hdfe_coef_plan_weights_id) sval, sdiag and rest are of; 0: unidentified */
    unsigned long long values_id;
    const ST_double *values_w;
} hc2_wide;

typedef struct
{
    hc2_system M;      /* M.C is a view of X.C */
    hdfe_crossplan X;  /* the cells, and where every row's weight goes */
    ST_int *cdest;     /* two-pass: forward cell permutation. Merged: inverse. */
    int allow_twopass; /* as the structure was built */
    hdfe_coef_rowplan R;
    hdfe_coef_buf buf[HC2_BUFS];
    /* the weights (hdfe_coef_plan_weights_id) the values and the dense
     * factor are of; 0: unidentified */
    unsigned long long values_id, factor_id;
    const ST_double *values_w;
    ST_double weakest; /* of the dense factor */
    hc2_wide wide;
} hc2_kept;

static void hc2_kept_free(void *kept)
{
    hc2_kept *T = (hc2_kept *)kept;
    if (!T)
        return;
    memset(&T->M.C, 0, sizeof(T->M.C)); /* X's arrays */
    hc2_system_free(&T->M);
    hdfe_crossplan_free(&T->X);
    free(T->cdest);
    free(T->wide.cptr);
    free(T->wide.crow);
    free(T->wide.sptr);
    free(T->wide.scol);
    free(T->wide.sval);
    free(T->wide.sdiag);
    free(T->wide.sblk);
    free(T->wide.ccell);
    free(T->wide.rest);
    hdfe_coef_rowplan_free(&T->R);
    for (int i = 0; i < HC2_BUFS; i++)
        hdfe_coef_buf_free(&T->buf[i]);
    free(T);
}

/* The levels' part, once. NULL with *rc set on failure. */
static hc2_kept *hc2_kept_build(const HDFE_State *S, int allow_twopass, ST_retcode *rc)
{
    hc2_kept *T = (hc2_kept *)calloc(1, sizeof(*T));
    if (!T)
    {
        *rc = 920;
        return NULL;
    }
    hc2_system *M = &T->M;
    hc2_system_open(M, S);
    T->allow_twopass = allow_twopass;
    *rc = hdfe_crossplan_build(&T->X, M->N, M->lvB, M->nB, M->lvS, M->nS);
    if (!*rc)
    {
        M->C = T->X.C;
        *rc = hc2_system_structure(M, allow_twopass, 1, 1, &T->cdest);
    }
    if (*rc)
    {
        hc2_kept_free(T);
        return NULL;
    }
    return T;
}

/* The weights' part, every call */
static ST_retcode hc2_kept_values(hc2_kept *T, const HDFE_State *S)
{
    hdfe_crossplan_values(&T->X, S->weights);
    T->M.C.val = T->X.C.val;
    return hc2_system_values(&T->M, S->weights, T->cdest, &T->buf[HC2_BUF_COUNTS]);
}

/* ========================================================================
 * Weights of any range
 *
 * Three subtractions above lose the light cells of a row of B once one of
 * its cells holds nearly all of its weight (a worker whose other spells
 * weigh 1e-13 of the main one): the diagonal count - single - square, the
 * sweep N_S p - C' N_B^-1 C p, and the right-hand side, the sum over a
 * level's rows of w (x - mean of the row of B), which within the heavy cell
 * is the rounding of that cell's own sum. A level of S that such cells alone
 * tie to the others keeps a diagonal and a right-hand side of rounding, and
 * its coefficient is then anything.
 *
 * None of the three is needed. With c the cells of a row of B and n their
 * sum:
 *   - the entry (j, i) of S is minus the sum of c_j c_i / n over the rows of
 *     B that meet both levels, and the diagonal is the sum of the level's
 *     entries. That is S written out (above), swept with M->sdiag for the
 *     diagonal; the preconditioner divides by the same sum, and a level is
 *     linked exactly when it is positive.
 *   - what a cell adds to the right-hand side, c (the mean of its rows less
 *     the mean of the row of B), is (rest V - c Vrest) / n: V the cell's sum
 *     of w (x - a0), rest and Vrest the sums of c and of V over the row's
 *     other cells, each taken as the cells before plus the cells after,
 *     never as the total less the cell's own. Any a0 gives that value. With
 *     the mean of the row of B for it, the rounding of V is relative to the
 *     variation within the row, and the heavy cell's, the largest, meets
 *     the light rest.
 * Only products of weights are added, and the differences that remain are
 * between the means of cells, which the data decide. Everything else (the
 * iteration, its stopping rule, the Laplacian factor, whose edges are such
 * products already, the eliminated effect, the residuals) is as above.
 *
 * S is written out by the rule of hc2_system_structure(), here whatever the
 * number of its levels. Where that rule says no (many cells to a row of B
 * that merge into few entries only at a price: a dense panel), the sweep
 * takes the cells the way the right-hand side does, with c p in place of V:
 * three passes over the cells instead of one gather per entry, and no
 * system these weights are declined for.
 * ======================================================================== */

/* The cells' sums of a batch may take this much memory: more cells, fewer
 * columns in a batch (one at least) */
#define HC2_WIDE_CELL_BYTES ((size_t)256 << 20)

/* The levels' part, once for a kept system. Returns 0, 1 or 920. */
static ST_retcode hc2_wide_structure(hc2_kept *T)
{
    hc2_wide *W = &T->wide;
    const hc2_system *M = &T->M;
    const ST_int nnz = M->C.nnz, nB = M->nB, nS = M->nS;
    const ST_int *rowptr = M->C.rowptr, *col = M->C.col;
    const size_t cells = (size_t)(nnz > 0 ? nnz : 1);
    ST_retcode rc = 0;
    int state = 0;

    long long pairs = 0;
    ST_int longest = 1;
    for (ST_int f = 0; f < nB; f++)
    {
        const ST_int here = rowptr[f + 1] - rowptr[f];
        pairs += (long long)here * (here - 1);
        if (here > longest)
            longest = here;
    }
    W->longest = longest;
    W->own = !M->merged;

    /* the cells by level of S, rows of B ascending within a level: where the
     * kept system has that order, the same places */
    ST_int *at = (ST_int *)malloc(((size_t)nS + 1) * sizeof(ST_int));
    W->ccell = (ST_int *)malloc(cells * sizeof(ST_int));
    W->rest = (ST_double *)malloc(cells * sizeof(ST_double));
    if (W->own)
    {
        W->cptr = (ST_int *)calloc((size_t)nS + 1, sizeof(ST_int));
        W->crow = (ST_int *)malloc(cells * sizeof(ST_int));
        W->sdiag = (ST_double *)malloc((size_t)nS * sizeof(ST_double));
    }
    if (!at || !W->ccell || !W->rest || (W->own && (!W->cptr || !W->crow || !W->sdiag)))
    {
        rc = 920;
        goto done;
    }
    if (W->own)
    {
        for (ST_int e = 0; e < nnz; e++)
            W->cptr[col[e]]++;
        for (ST_int j = 0; j < nS; j++)
            W->cptr[j + 1] += W->cptr[j];
    }
    memcpy(at, W->own ? W->cptr : M->cptr, (size_t)nS * sizeof(ST_int));
    for (ST_int f = 0; f < nB; f++)
    {
        for (ST_int e = rowptr[f]; e < rowptr[f + 1]; e++)
        {
            const ST_int to = at[col[e] - 1]++;
            W->ccell[to] = e;
            if (W->own)
                W->crow[to] = f;
        }
    }
    if (ctools_cancel_requested())
    {
        rc = 1;
        goto done;
    }
    state = M->merged ? 1 : 2;
    /* S written out here, by the rule of hc2_system_structure() without its
     * floor on the levels of S (the dense path, which that floor leaves the
     * cells to, is not taken for these weights). Where that rule was asked
     * and said no, the sweep takes the cells. */
    if (W->own && M->nact > 0 && !(T->allow_twopass && nS > HC2_MERGED_MIN_LEVELS) &&
        (ST_double)pairs <= HC2_MERGED_PAIRS * (ST_double)M->nnz_act && pairs <= 2147483647LL)
    {
        /* a view for hc2_merged_build(): the cells by level, and nothing of S yet */
        hc2_system V = *M;
        V.cptr = W->cptr;
        V.crow = W->crow;
        V.sptr = V.scol = V.sblk = NULL;
        V.sval = V.sdiag = NULL;
        V.merged = V.svalued = V.nsblk = 0;
        HDFE_TRACE_T0();
        rc = hc2_merged_build(&V, pairs, (long long)(HC2_MERGED_KEEP * (ST_double)M->nnz_act), 0);
        HDFE_TRACE("hc2 wide: S written out, pairs=%lld kept=%d entries=%d", pairs, V.merged,
                   V.merged ? (int)V.sptr[nS] : 0);
        if (!rc && V.merged)
        {
            W->sptr = V.sptr;
            W->scol = V.scol;
            W->sval = V.sval;
            W->sblk = V.sblk;
            W->nsblk = V.nsblk;
            V.sptr = V.scol = V.sblk = NULL;
            V.sval = NULL;
            state = 1;
        }
        /* the sums of the entries go where the diagonal already is */
        free(V.sptr);
        free(V.scol);
        free(V.sval);
        free(V.sdiag);
        free(V.sblk);
    }

done:
    free(at);
    if (rc)
    {
        /* nothing is kept of a structure that failed */
        free(W->cptr);
        free(W->crow);
        free(W->sdiag);
        free(W->ccell);
        free(W->rest);
        W->cptr = W->crow = W->ccell = NULL;
        W->sdiag = W->rest = NULL;
        return rc;
    }
    W->state = state;
    return 0;
}

/* The system that the path for weights of any range works on: T's, with S
 * written out where T or hc2_wide_structure() wrote it, and the diagonal
 * that is a sum */
static void hc2_wide_view(const hc2_kept *T, hc2_system *V)
{
    const hc2_wide *W = &T->wide;
    *V = T->M;
    if (W->own)
    {
        V->cptr = W->cptr;
        V->crow = W->crow;
        V->sptr = W->sptr;
        V->scol = W->scol;
        V->sval = W->sval;
        V->sdiag = W->sdiag;
        V->sblk = W->sblk;
        V->nsblk = W->nsblk;
    }
    V->merged = W->state == 1;
    V->svalued = 0;
    V->twopass = 0;
    V->sdiag_sweep = 1;
}

/* The weights' part, after hc2_kept_values(): every cell's rest and, where
 * T's system does not hold them, the entries of S and the diagonal. Returns
 * 0 or 920. */
static ST_retcode hc2_wide_values(hc2_kept *T)
{
    hc2_wide *W = &T->wide;
    const hc2_system *M = &T->M;
    const ST_int nS = M->nS;
    const ST_int *RESTRICT rowptr = M->C.rowptr;
    const ST_double *RESTRICT val = M->C.val, *RESTRICT invB = M->invB;
    ST_double *RESTRICT rest = W->rest;
    const ST_int *chunk = T->X.chunk;
    const int nchunk = T->X.nchunk;
    const int par = M->C.nnz > HDFE_COEF_PARALLEL_MIN;
#pragma omp parallel for schedule(dynamic, 1) if (par && nchunk > 1)
    for (int c = 0; c < nchunk; c++)
    {
        for (ST_int f = chunk[c]; f < chunk[c + 1]; f++)
        {
            /* the cells after, then the cells before: each in their order */
            const ST_int x0 = rowptr[f], x1 = rowptr[f + 1];
            ST_double acc = 0.0;
            for (ST_int x = x1 - 1; x >= x0; x--)
            {
                rest[x] = acc;
                acc += val[x];
            }
            acc = 0.0;
            for (ST_int x = x0; x < x1; x++)
            {
                rest[x] += acc;
                acc += val[x];
            }
        }
    }
    if (!W->own)
        return 0;
    if (W->state == 1)
    {
        hc2_system V;
        hc2_wide_view(T, &V);
        HDFE_TRACE_T0();
        const ST_retcode rc = hc2_merged_values(&V);
        HDFE_TRACE("hc2 wide values");
        return rc;
    }
    /* the diagonal through the cells: a level's c rest / n, rows of B ascending */
    const ST_int *RESTRICT cptr = W->cptr, *RESTRICT crow = W->crow, *RESTRICT ccell = W->ccell;
    ST_double *RESTRICT sdiag = W->sdiag;
    const ST_int nblk = (nS + 1023) / 1024;
#pragma omp parallel for schedule(dynamic, 4) if (par)
    for (ST_int blk = 0; blk < nblk; blk++)
    {
        const ST_int j0 = blk * 1024, j1 = nS - j0 > 1024 ? j0 + 1024 : nS;
        for (ST_int j = j0; j < j1; j++)
        {
            ST_double total = 0.0;
            for (ST_int e = cptr[j]; e < cptr[j + 1]; e++)
                total += val[ccell[e]] * rest[ccell[e]] * invB[crow[e]];
            sdiag[j] = total;
        }
    }
    return 0;
}

/* V[cell] = the sum over the cell's rows of w (x - a0[row of B]), a cell's
 * rows in their order, for the rows r0..r1-1 of B */
HDFE_COEF_KERNEL void hc2_wide_cells(const hdfe_crossplan *P, const ST_double *RESTRICT w,
                                     const ST_double *RESTRICT X, ST_int r0, ST_int r1,
                                     const ST_double *RESTRICT a0, ST_double *RESTRICT V,
                                     const int K)
{
    const ST_int *RESTRICT grouprow = P->grouprow, *RESTRICT order = P->order;
    const ST_int *RESTRICT cell = P->cell, *RESTRICT cellptr = P->C.rowptr;
    const size_t N = (size_t)P->N;
    if (cell)
        memset(V + (size_t)cellptr[r0] * K, 0,
               (size_t)(cellptr[r1] - cellptr[r0]) * K * sizeof(ST_double));
    for (ST_int r = r0; r < r1; r++)
    {
        const ST_double *af = a0 + (size_t)r * K;
        const ST_int end = grouprow[r + 1];
        for (ST_int e = grouprow[r]; e < end; e++)
        {
            const ST_int i = order ? order[e] : e;
            const ST_double wi = w[i];
            if (cell)
            {
                ST_double *v = V + (size_t)cell[e] * K;
                for (int k = 0; k < K; k++)
                    v[k] += wi * (X[(size_t)k * N + i] - af[k]);
            }
            else
            {
                ST_double *v = V + (size_t)e * K;
                for (int k = 0; k < K; k++)
                    v[k] = wi * (X[(size_t)k * N + i] - af[k]);
            }
        }
    }
}

/* The cells' sums V of the rows f0..f1-1 of B become what the cells add to
 * the right-hand side: (rest V - c Vrest) / n, Vrest the cells of the row
 * before plus those after. A row of one cell adds nothing, and the two cells
 * of a row add opposite values, to the bit. after (the longest row's cells
 * x K) is scratch. */
HDFE_COEF_KERNEL void hc2_wide_rows(const hc2_system *M, const ST_double *RESTRICT rest, ST_int f0,
                                    ST_int f1, ST_double *RESTRICT V, ST_double *RESTRICT after,
                                    const int K)
{
    const ST_int *RESTRICT rowptr = M->C.rowptr;
    const ST_double *RESTRICT val = M->C.val, *RESTRICT invB = M->invB;
    ST_double before[HDFE_COEF_KMAX];
    for (ST_int f = f0; f < f1; f++)
    {
        const ST_int x0 = rowptr[f], cells = rowptr[f + 1] - x0;
        ST_double *RESTRICT v = V + (size_t)x0 * K;
        if (cells < 2)
        {
            for (int k = 0; k < K * cells; k++)
                v[k] = 0.0;
            continue;
        }
        const ST_double ib = invB[f];
        for (int k = 0; k < K; k++)
        {
            after[(size_t)(cells - 1) * K + k] = 0.0;
            before[k] = 0.0;
        }
        for (ST_int y = cells - 1; y > 0; y--)
        {
            for (int k = 0; k < K; k++)
                after[(size_t)(y - 1) * K + k] = after[(size_t)y * K + k] + v[(size_t)y * K + k];
        }
        for (ST_int y = 0; y < cells; y++)
        {
            const ST_double cy = val[x0 + y], ry = rest[x0 + y];
            for (int k = 0; k < K; k++)
            {
                const ST_double own = v[(size_t)y * K + k];
                v[(size_t)y * K + k] =
                    (ry * own - cy * (before[k] + after[(size_t)y * K + k])) * ib;
                before[k] += own;
            }
        }
    }
}

/* g[j] = the sum of V over the cells of level j, rows of B ascending, for
 * the levels j0..j1-1 */
HDFE_COEF_KERNEL void hc2_wide_gather(const ST_int *RESTRICT cptr, const ST_int *RESTRICT ccell,
                                      ST_int j0, ST_int j1, const ST_double *RESTRICT V,
                                      ST_double *RESTRICT g, const int K)
{
    ST_double s[HDFE_COEF_KMAX];
    for (ST_int j = j0; j < j1; j++)
    {
        for (int k = 0; k < K; k++)
            s[k] = 0.0;
        for (ST_int e = cptr[j]; e < cptr[j + 1]; e++)
        {
            const ST_double *v = V + (size_t)ccell[e] * K;
            for (int k = 0; k < K; k++)
                s[k] += v[k];
        }
        for (int k = 0; k < K; k++)
            g[(size_t)j * K + k] = s[k];
    }
}

/* V[cell] = c p[level of S of the cell], for the rows f0..f1-1 of B */
HDFE_COEF_KERNEL void hc2_wide_spread(const hc2_system *M, ST_int f0, ST_int f1,
                                      const ST_double *RESTRICT p, ST_double *RESTRICT V,
                                      const int K)
{
    const ST_int *RESTRICT col = M->C.col;
    const ST_double *RESTRICT val = M->C.val;
    for (ST_int e = M->C.rowptr[f0]; e < M->C.rowptr[f1]; e++)
    {
        const ST_double *pj = p + (size_t)(col[e] - 1) * K;
        const ST_double c = val[e];
        for (int k = 0; k < K; k++)
            V[(size_t)e * K + k] = c * pj[k];
    }
}

/* What the two uses below share. From the cells' sums V, of w (x - a0) over
 * the cells' rows for the K columns X (p == NULL) or of c p (p != NULL):
 * out[j] (nS x K) = the sum over the cells of level j of (rest V - c Vrest)
 * / n. V (cells x K) and after (threads x T->wide.longest x K) are scratch.
 * Every sum is one cell's, one row's of B or one level's of S, in a fixed
 * order: the threads decide nothing. */
static void hc2_wide_sums(const hc2_kept *T, const hc2_system *M, int K, const ST_double *X,
                          const ST_double *a0, const ST_double *p, ST_double *out, ST_double *V,
                          ST_double *after, int threads)
{
    const hc2_wide *W = &T->wide;
    const hdfe_crossplan *P = &T->X;
    const ST_int nS = M->nS;
    const ST_int *chunk = P->chunk;
    const int nchunk = P->nchunk;
    const size_t stride = (size_t)W->longest * (size_t)K;
    const int par =
        (size_t)(p ? M->C.nnz : M->N) * (size_t)K > HDFE_COEF_PARALLEL_MIN && threads > 1;
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if (par && nchunk > 1)
    for (int c = 0; c < nchunk; c++)
    {
        ST_double *mine = after + (size_t)hc2_merged_thread() * stride;
        if (p)
        {
            HDFE_COEF_K_DISPATCH(K, hc2_wide_spread(M, chunk[c], chunk[c + 1], p, V, KK))
        }
        else
        {
            HDFE_COEF_K_DISPATCH(K, hc2_wide_cells(P, M->w, X, chunk[c], chunk[c + 1], a0, V, KK))
        }
        HDFE_COEF_K_DISPATCH(K, hc2_wide_rows(M, W->rest, chunk[c], chunk[c + 1], V, mine, KK))
    }
    const ST_int *cptr = W->own ? W->cptr : M->cptr;
    const ST_int nblk = (nS + 1023) / 1024;
#pragma omp parallel for schedule(dynamic, 4) num_threads(threads) if (par)
    for (ST_int blk = 0; blk < nblk; blk++)
    {
        const ST_int j0 = blk * 1024, j1 = nS - j0 > 1024 ? j0 + 1024 : nS;
        HDFE_COEF_K_DISPATCH(K, hc2_wide_gather(cptr, W->ccell, j0, j1, V, out, KK))
    }
}

/* g (nS x K) = D_S' W (x - D_B a0) for the K columns X and the level means
 * a0 of B: the value hdfe_coef_rows_rhs() means, with every cell's part
 * taken against the rest of its row of B (see above) */
static void hc2_wide_rhs(const hc2_kept *T, const hc2_system *M, const ST_double *X, int K,
                         const ST_double *a0, ST_double *g, ST_double *V, ST_double *after,
                         int threads)
{
    hc2_wide_sums(T, M, K, X, a0, NULL, g, V, after, threads);
}

/* q = S p through the cells, for a system whose S is not written out: c p of
 * every cell against the rest of its row of B. The products that leave a
 * constant p are sums of the same weights in the same order, so what is
 * left of it is the rounding of the level's own links, as with S written
 * out. ctx is a hc2_wide_sweep. */
typedef struct
{
    const hc2_kept *T;
    const hc2_system *M;
    int K, threads;
    ST_double *V, *after;
} hc2_wide_sweep;

static void hc2_wide_apply(void *ctx, const ST_double *p, ST_double *q)
{
    const hc2_wide_sweep *W = (const hc2_wide_sweep *)ctx;
    hc2_wide_sums(W->T, W->M, W->K, NULL, NULL, p, q, W->V, W->after, W->threads);
}

/* ========================================================================
 * Dense S
 * ======================================================================== */

/* B += lower triangle of c c' / n for the n rows of B held[] (at most
 * HDFE_COEF_ROW_BATCH, in ascending order) whose cells are written out
 * densely in rows (nS each, one after the other), which are zeroed again.
 * Every entry of B gets the rows' terms one by one in their order; a row
 * that does not meet a level adds zeros to that level's entries. */
HDFE_COEF_KERNEL void hc2_dense_rows(const hc2_system *M, const ST_int *held, int n,
                                     ST_double *RESTRICT B, ST_double *RESTRICT rows)
{
    const ST_int nS = M->nS;
    const ST_int *rowptr = M->C.rowptr, *col = M->C.col;
    ST_double ib[HDFE_COEF_ROW_BATCH], l[HDFE_COEF_ROW_BATCH];
    for (int x = 0; x < n; x++)
        ib[x] = M->invB[held[x]];
    for (ST_int j1 = 0; j1 < nS; j1++)
    {
        int any = 0;
        for (int x = 0; x < n; x++)
        {
            l[x] = rows[(size_t)x * nS + j1] * ib[x];
            any |= l[x] != 0.0;
        }
        if (any)
            hdfe_coef_rows_add(B + (size_t)j1 * nS, rows, nS, l, n, j1 + 1, nS);
    }
    for (int x = 0; x < n; x++)
    {
        ST_double *RESTRICT row = rows + (size_t)x * nS;
        for (ST_int e = rowptr[held[x]]; e < rowptr[held[x] + 1]; e++)
            row[col[e] - 1] = 0.0;
    }
}

/* B (nS x nS, zeroed here) += lower triangle of c c' / n over the active
 * rows a0..a1-1. rows: HDFE_COEF_ROW_BATCH * nS zeros, left zero. */
HDFE_COEF_KERNEL void hc2_dense_chunk_body(const hc2_system *M, ST_int a0, ST_int a1,
                                           ST_double *RESTRICT B, ST_double *RESTRICT rows)
{
    const ST_int nS = M->nS;
    const ST_int *rowptr = M->C.rowptr, *col = M->C.col;
    const ST_double *val = M->C.val;
    /* rows of B that meet most levels, written out densely and not yet added */
    ST_int held[HDFE_COEF_ROW_BATCH];
    int nheld = 0;
    memset(B, 0, (size_t)nS * (size_t)nS * sizeof(ST_double));
    for (ST_int a = a0; a < a1; a++)
    {
        const ST_int f = M->act[a];
        const ST_int e0 = rowptr[f], e1 = rowptr[f + 1], cells = e1 - e0;
        const ST_double ib = M->invB[f];
        if (2 * cells > nS)
        {
            /* a row that meets most levels: rank-one update on the row
             * written out densely, HDFE_COEF_ROW_BATCH of them at once */
            ST_double *RESTRICT row = rows + (size_t)nheld * nS;
            for (ST_int e = e0; e < e1; e++)
                row[col[e] - 1] = val ? val[e] : 1.0;
            held[nheld++] = f;
            if (nheld == HDFE_COEF_ROW_BATCH)
            {
                hc2_dense_rows(M, held, nheld, B, rows);
                nheld = 0;
            }
        }
        else
        {
            /* the rows before this one first: an entry's terms in row order */
            if (nheld)
            {
                hc2_dense_rows(M, held, nheld, B, rows);
                nheld = 0;
            }
            for (ST_int x = e0; x < e1; x++)
            {
                const ST_int j1 = col[x] - 1;
                const ST_double v1 = val ? val[x] : 1.0;
                /* Each cell occurs once. Visit each unordered pair once,
                 * using the larger column for the first multiplication
                 * just as in the lower triangle of the dense update. */
                for (ST_int y = e0; y <= x; y++)
                {
                    const ST_int j2 = col[y] - 1;
                    const ST_double v2 = val ? val[y] : 1.0;
                    const int lower = j1 >= j2;
                    const ST_int hi = lower ? j1 : j2, lo = lower ? j2 : j1;
                    B[(size_t)hi * nS + lo] += ((lower ? v1 : v2) * ib) * (lower ? v2 : v1);
                }
            }
        }
    }
    if (nheld)
        hc2_dense_rows(M, held, nheld, B, rows);
}

static void hc2_dense_chunk_base(const hc2_system *M, ST_int a0, ST_int a1, ST_double *B,
                                 ST_double *row)
{
    hc2_dense_chunk_body(M, a0, a1, B, row);
}

#if HDFE_COEF_AVX2
HDFE_COEF_AVX2_TARGET static void hc2_dense_chunk_avx2(const hc2_system *M, ST_int a0, ST_int a1,
                                                       ST_double *B, ST_double *row)
{
    hc2_dense_chunk_body(M, a0, a1, B, row);
}
#endif

static void hc2_dense_chunk(const hc2_system *M, ST_int a0, ST_int a1, ST_double *B, ST_double *row)
{
#if HDFE_COEF_AVX2
    if (HDFE_COEF_HAS_AVX2())
    {
        hc2_dense_chunk_avx2(M, a0, a1, B, row);
        return;
    }
#endif
    hc2_dense_chunk_base(M, a0, a1, B, row);
}

/* Lower triangle of sum over the active rows of c c' / n (row-major nS x nS).
 * work: two buffers of the caller's (HC2_BUF_SUMS, HC2_BUF_ROWS), which a
 * plan keeps so that no iteration maps new pages. */
static ST_retcode hc2_dense_sum(const hc2_system *M, ST_double *Sd, hdfe_coef_buf *work)
{
    const ST_int nS = M->nS;
    const size_t n2 = (size_t)nS * (size_t)nS;
    const ST_int *rowptr = M->C.rowptr;
    int nch = M->nch;
    while (nch > 1 && n2 * (size_t)nch * sizeof(ST_double) > 2 * HDFE_COEF_BUFFER_BYTES)
        nch /= 2;
    /* Unit cells from a complete rectangular panel all contribute
     * the same term to every entry. Reproduce the chunk sums in order. */
    if (!M->C.val && M->nact == M->nB && (long long)nS * M->nB == M->C.nnz &&
        nch == M->nch)
    {
        ST_double total = 0.0;
        for (int c = 0; c < nch; c++)
        {
            ST_double acc = 0.0;
            for (ST_int t = M->ch_act[c]; t < M->ch_act[c + 1]; ++t)
                acc += M->invB[M->act[t]];
            total += acc;
        }
        for (size_t j = 0; j < n2; j++)
            Sd[j] = total;
        return 0;
    }
    /* the chunks of the sweep when their number stands */
    ST_int *bound_own = nch == M->nch ? NULL : hdfe_coef_chunks(rowptr, M->act, M->nact, nch);
    const ST_int *bound = bound_own ? bound_own : (nch == M->nch ? M->ch_act : NULL);
    /* A chunk's sums and its row are one thread's while the chunks run:
     * each chunk's lie HDFE_COEF_PAD entries from the next one's, or the
     * threads would share the lines where they meet (a row of twenty
     * levels is two and a half lines) */
    const size_t bstride = n2 + HDFE_COEF_PAD;
    const size_t rstride = (size_t)HDFE_COEF_ROW_BATCH * (size_t)nS + HDFE_COEF_PAD;
    ST_double *buf = (ST_double *)hdfe_coef_buf_get(&work[HC2_BUF_SUMS],
                                                   bstride * (size_t)nch * sizeof(ST_double));
    ST_double *dense = (ST_double *)hdfe_coef_buf_get(&work[HC2_BUF_ROWS],
                                                     rstride * (size_t)nch * sizeof(ST_double));
    if (!bound || !buf || !dense)
    {
        free(bound_own);
        return 920;
    }
    memset(dense, 0, rstride * (size_t)nch * sizeof(ST_double));
#pragma omp parallel for schedule(dynamic, 1) if (nch > 1)
    for (int c = 0; c < nch; c++)
    {
        if (!M->C.val && nS <= 64 && 2LL * M->nnz_act <= (long long)M->nact * nS)
        {
            /* Each cell occurs once within f. Visit each unordered pair
             * exactly once, retaining the level order of each sum. */
            ST_double *B = buf + (size_t)c * bstride;
            memset(B, 0, n2 * sizeof(*B));
            for (ST_int t = bound[c]; t < bound[c + 1]; t++)
            {
                const ST_int f = M->act[t], end = rowptr[f + 1];
                const ST_double ib = M->invB[f];
                for (ST_int x = rowptr[f]; x < end; x++)
                {
                    const ST_int j = M->C.col[x] - 1;
                    for (ST_int y = rowptr[f]; y <= x; y++)
                    {
                        const ST_int k = M->C.col[y] - 1;
                        B[(size_t)(j > k ? j : k) * nS + (j > k ? k : j)] += ib;
                    }
                }
            }
        }
        else
            hc2_dense_chunk(M, bound[c], bound[c + 1], buf + (size_t)c * bstride,
                            dense + (size_t)c * rstride);
    }
    /* Adjacent entries use the same source chunks in the same order. */
#pragma omp parallel for schedule(static) if (n2 > 8192)
    for (ST_int j1 = 0; j1 < nS; j1++)
    {
        ST_double *row = Sd + (size_t)j1 * nS;
        memset(row, 0, (size_t)(j1 + 1) * sizeof(*row));
        for (int c = 0; c < nch; c++)
        {
            const ST_double *RESTRICT from = buf + (size_t)c * bstride + (size_t)j1 * nS;
            for (ST_int j2 = 0; j2 <= j1; j2++)
                row[j2] += from[j2];
        }
    }
    free(bound_own);
    return 0;
}

static ST_int hc2_find(ST_int *parent, ST_int x)
{
    while (parent[x] != x)
    {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    return x;
}

/* Factor of S in Sd (nS x nS) with one level of each connected component
 * held at zero; dead marks those levels. */
static ST_retcode hc2_dense_factor(const hc2_system *M, ST_double *Sd, unsigned char *dead,
                                   ST_double *weakest, hdfe_coef_buf *work)
{
    const ST_int nS = M->nS;
    ST_retcode rc = hc2_dense_sum(M, Sd, work);
    if (rc)
        return rc;
    ST_int *parent = (ST_int *)malloc((size_t)nS * sizeof(ST_int));
    unsigned char *pin = (unsigned char *)calloc((size_t)nS, 1);
    if (!parent || !pin)
    {
        free(parent);
        free(pin);
        return 920;
    }
    /* Two levels are linked when some row of B meets both. The level with
     * the largest index in each component is the one a Cholesky sweep would
     * find with a zero pivot; fixing it by name avoids a threshold. */
    for (ST_int j = 0; j < nS; j++)
        parent[j] = j;
    for (ST_int j1 = 1; j1 < nS; j1++)
    {
        for (ST_int j2 = 0; j2 < j1; j2++)
        {
            if (Sd[(size_t)j1 * nS + j2] != 0.0)
            {
                const ST_int r1 = hc2_find(parent, j1), r2 = hc2_find(parent, j2);
                if (r1 != r2)
                    parent[r1 < r2 ? r1 : r2] = r1 < r2 ? r2 : r1;
            }
        }
    }
    /* a root is the largest index of its component */
    for (ST_int j = 0; j < nS; j++)
        pin[j] = hc2_find(parent, j) == j;
    for (ST_int j1 = 0; j1 < nS; j1++)
    {
        for (ST_int j2 = 0; j2 < j1; j2++)
            Sd[(size_t)j1 * nS + j2] = -Sd[(size_t)j1 * nS + j2];
        Sd[(size_t)j1 * nS + j1] = M->dS[j1] - Sd[(size_t)j1 * nS + j1];
    }
    rc = hdfe_coef_chol_factor(Sd, nS, pin, dead, weakest);
    free(parent);
    free(pin);
    return rc;
}

/* ========================================================================
 * Approximate Cholesky of S
 * ======================================================================== */

/* Every row of B is a star centred on it. Eliminating the centre exactly
 * links all pairs of its cells; stars of up to four cells are eliminated
 * exactly and larger ones by the factorization's own sampling. NULL when
 * memory runs out, or with *oversize set when the graph has more edges than
 * the factorization can index, or (most > 0) when its merged graph or its
 * factor is over the limit that hdfe_lap_factor_limited() holds it to
 * (the plain iteration then carries on). */
hdfe_lap *hc2_laplacian(const hc2_system *M, size_t most, int *oversize)
{
    const ST_int *rowptr = M->C.rowptr, *col = M->C.col;
    const ST_double *val = M->C.val;
    const ST_int nact = M->nact;
    /* The rows are taken 4096 at a time. A chunk of them writes its edges
     * where those of the chunks before it end and starts its draws where
     * theirs end, so a team shares the chunks and the edges are those that
     * one thread writes in turn. */
    const ST_int rows = 4096;
    const ST_int nchunk = nact / rows + (nact % rows != 0);
    long long m = 0;
    ST_int longest = 0;
    *oversize = 0;
    /* of every chunk: the edges before it, its draws, the generator's state
     * before them and its longest row */
    long long *at = (long long *)malloc(((size_t)nchunk + 1) * sizeof(long long));
    long long *draws = (long long *)malloc(((size_t)nchunk + 1) * sizeof(long long));
    uint64_t *state = (uint64_t *)malloc(((size_t)nchunk + 1) * sizeof(uint64_t));
    ST_int *len = (ST_int *)malloc(((size_t)nchunk + 1) * sizeof(ST_int));
    ST_int *eu = NULL, *ev = NULL;
    ST_double *ew = NULL;
    hdfe_lap *L = NULL;
    if (!at || !draws || !state || !len)
        goto done;
    at[0] = 0;
#pragma omp parallel for schedule(static) if (nact > HDFE_COEF_PARALLEL_MIN && omp_get_level() == 0)
    for (ST_int c = 0; c < nchunk; c++)
    {
        const ST_int a0 = c * rows, a1 = nact - a0 < rows ? nact : a0 + rows;
        long long mc = 0, dc = 0;
        ST_int lc = 0;
        for (ST_int a = a0; a < a1; a++)
        {
            const ST_int cells = rowptr[M->act[a] + 1] - rowptr[M->act[a]];
            if (cells <= 4)
                mc += (long long)cells * (cells - 1) / 2;
            else
                dc += cells - 1;
            if (cells > lc)
                lc = cells;
        }
        at[c + 1] = mc + dc;
        draws[c] = dc;
        len[c] = lc;
    }
    for (ST_int c = 0; c < nchunk; c++)
    {
        at[c + 1] += at[c];
        if (len[c] > longest)
            longest = len[c];
    }
    m = at[nchunk];
    if (m > 2147483647LL / 2)
    {
        *oversize = 1;
        goto done;
    }
    hdfe_lap_skip_states(UINT64_C(0xD1B54A32D192ED03), draws, nchunk, state);
    {
        const size_t mm = (size_t)(m > 0 ? m : 1);
        eu = (ST_int *)malloc(mm * sizeof(ST_int));
        ev = (ST_int *)malloc(mm * sizeof(ST_int));
        ew = (ST_double *)malloc(mm * sizeof(ST_double));
    }
    if (eu && ev && ew)
    {
        int failed = 0;
#pragma omp parallel if (nact > HDFE_COEF_PARALLEL_MIN && omp_get_level() == 0)
        {
            /* a thread's own room for the cells of a row that is sampled */
            hdfe_lap_leaf *cs =
                (hdfe_lap_leaf *)malloc((size_t)(longest > 0 ? longest : 1) * sizeof(*cs));
            ST_double *cum =
                (ST_double *)malloc((size_t)(longest > 0 ? longest : 1) * sizeof(ST_double));
            if (!cs || !cum)
            {
#pragma omp atomic write
                failed = 1;
            }
#pragma omp for schedule(dynamic, 1)
            for (ST_int c = 0; c < nchunk; c++)
            {
                if (!cs || !cum)
                    continue;
                const ST_int a0 = c * rows, a1 = nact - a0 < rows ? nact : a0 + rows;
                uint64_t st = state[c];
                ST_int ne = (ST_int)at[c];
                for (ST_int a = a0; a < a1; a++)
                {
                    const ST_int f = M->act[a], e0 = rowptr[f], cells = rowptr[f + 1] - e0;
                    if (cells <= 4)
                    {
                        const ST_double ib = M->invB[f];
                        for (ST_int x = 0; x < cells; x++)
                        {
                            for (ST_int y = x + 1; y < cells; y++)
                            {
                                eu[ne] = col[e0 + x] - 1;
                                ev[ne] = col[e0 + y] - 1;
                                ew[ne] = (val ? val[e0 + x] * val[e0 + y] : 1.0) * ib;
                                ne++;
                            }
                        }
                        continue;
                    }
                    for (ST_int x = 0; x < cells; x++)
                    {
                        cs[x].entry = x;
                        cs[x].row = col[e0 + x] - 1;
                        cs[x].val = val ? val[e0 + x] : 1.0;
                    }
                    ne += hdfe_lap_sample_star(cs, cum, cells, &st, eu + ne, ev + ne, ew + ne);
                }
            }
            free(cs);
            free(cum);
        }
        if (!failed)
            L = hdfe_lap_factor_limited(M->nS, (ST_int)m, eu, ev, ew, most, oversize);
    }
done:
    free(at);
    free(draws);
    free(state);
    free(len);
    free(eu);
    free(ev);
    free(ew);
    return L;
}

void hc2_lap_apply(void *ctx, const ST_double *r, ST_double *z)
{
    const hc2_lap_ctx *P = (const hc2_lap_ctx *)ctx;
    memcpy(z, r, (size_t)P->n * (size_t)P->K * sizeof(ST_double));
    hdfe_lap_solve(P->L, z, P->K);
}

/* ========================================================================
 * The eliminated effect's coefficients
 * ======================================================================== */

/* a = a0 - N_B^-1 C b, in place in a0 */
void hc2_eliminated(const hc2_system *M, int K, ST_double *a0, const ST_double *b)
{
    const ST_int nB = M->nB;
    /* A few thousand firms may still own a million cells. */
    const int tile = nB < 16384 ? 128 : 512;
    const ST_int nbB = nB / tile + (nB % tile != 0);
#pragma omp parallel for schedule(dynamic, 1) if ((size_t)M->C.nnz * (size_t)K >                   \
                                                      HDFE_COEF_PARALLEL_MIN)
    for (ST_int blk = 0; blk < nbB; blk++)
    {
        const ST_int f0 = blk * tile, f1 = nB - f0 > tile ? f0 + tile : nB;
        HDFE_COEF_K_DISPATCH(K, hc2_rows_gather(M, f0, f1, b, a0, 1, KK))
    }
}

/* ========================================================================
 * Driver
 * ======================================================================== */

/* The automatic method judges the plain iteration after
 * HDFE_COEF_PROBE_EARLY iterations, again at HDFE_COEF_PROBE_ITERATIONS
 * (hdfe_coef.h) and then every time the iterations since have doubled, each
 * time from every column's rate over its last steps
 * (hdfe_coef_pcg_problem.predict). A column expected to need more than
 * HDFE_COEF_PROBE_NEED further iterations sends the run to the Laplacian
 * preconditioner, when a factor fits what those iterations would cost;
 * otherwise the plain iteration goes on (the same arithmetic as without a
 * probe, so the same result). Poorly connected worker-firm graphs are
 * predicted to need 120 to 540 more after 14 iterations and regional,
 * school and sparse random graphs 18 to 53 (benchmarks/benchmark_hdfe_coef.c,
 * 2M and 10M rows without weights, 2M with); the rate overstates what is
 * left of a run that converges by up to 1.6 times and understates what is
 * left of one that does not. */
#define HDFE_COEF_PROBE_NEED 60
/* The budget of the factor. With it a design takes about
 * HDFE_COEF_LAP_ITERATIONS more iterations (17 to 38), each of them a sweep
 * of the cells and a solve with the factor. An entry of a factor made by
 * parts (hdfe_coef_lap.c) costs 8 to 14 ns to make and 0.8 ns per solve of
 * three columns with 12 threads, against 1.5 to 2.3 ns per cell of a sweep:
 * such a factor pays while it holds at most HDFE_COEF_LAP_ENTRY_RATE entries
 * per cell of the sweep and iteration saved (and it never holds more than
 * HDFE_COEF_LAP_ENTRIES_PER_ROW per row of the data). A graph without parts
 * is factored in turn, at 35 to 140 ns an entry and 2.4 to 3.2 ns per
 * solve, and hdfe_lap_factor_limited() holds it to a quarter of the budget
 * (half for a graph too small for parts with few edges to a vertex). A
 * factor by parts is not started when the merged graph has more edges than
 * half the budget, one in turn when it has more than 1 / 1.2 of its share,
 * and a factor that grows past its limit is given up. The graphs of firms
 * that workers
 * rarely leave end with 1.2 to 1.7 entries per edge and fit; a sparse graph
 * crossed at random has about as many edges as the sweep has cells, fills
 * in to five entries per edge and costs more to factor than the hundreds of
 * plain iterations it needs: it is declined, and iterates on. A graph
 * declined for a prediction that was too low is taken at a later judgement,
 * when more iterations are expected. */
#define HDFE_COEF_LAP_ITERATIONS 20
#define HDFE_COEF_LAP_ENTRY_RATE 0.032
#define HDFE_COEF_LAP_ENTRIES_PER_ROW 16.0

static hdfe_coef_method hc2_choose(const hc2_system *M, ST_int K, hdfe_coef_method method)
{
    if (method != HDFE_COEF_AUTO)
        return method;
    if (M->nS > HDFE_COEF_DENSE_MAX)
        return HDFE_COEF_PCG;
    const ST_double nS = (ST_double)M->nS;
    ST_double work = nS * nS * nS / 3.0;
    for (ST_int a = 0; a < M->nact; a++)
    {
        const ST_double cells = (ST_double)(M->C.rowptr[M->act[a] + 1] - M->C.rowptr[M->act[a]]);
        work += 2.0 * cells > nS ? 0.5 * nS * nS : cells * cells;
    }
    return work <= HDFE_COEF_DENSE_SWEEPS * (ST_double)M->nnz_act * (ST_double)K + 2e6
               ? HDFE_COEF_DENSE
               : HDFE_COEF_PCG;
}

/*
 * A projection in two steps. hc2_setup() does what the levels and the
 * weights decide (the system, the choice of method, the factor or the
 * preconditioner's diagonal, the scratch) and reads no column; hc2_solve()
 * projects the columns. A context is used where it lies (its sweep points
 * into it) and is released with hc2_context_free() whatever the steps
 * returned.
 */
typedef struct
{
    hc2_system M;
    hc2_kept *T; /* the plan's system, of which M is then a view; NULL: M is the context's own */
    hdfe_coef_rowplan R_once, *R;
    hdfe_coef_buf buf_once[HC2_BUFS], *buf;
    hc2_sweep W;
    ST_double *a0, *g, *b, *pcg, *Sd, *minv;
    ST_double weakest;
    unsigned char *dead;
    hdfe_lap *lap;
    hdfe_coef_method method, chosen;
    ST_int K; /* columns the choice and the scratch were made for */
    int KB;
    /* weights of any range: T->wide.state. M is then hc2_wide_view()'s, the
     * right-hand side hc2_wide_rhs()'s and, in state 2, the sweep
     * hc2_wide_apply(), with the cells' sums and the threads' scratch here */
    int wide, threads;
    ST_double *cells, *after;
} hc2_context;

static void hc2_context_free(hc2_context *X)
{
    hdfe_lap_free(X->lap);
    X->lap = NULL;
    if (!X->T)
    {
        /* a plan keeps its system, row plan and scratch */
        hdfe_coef_rowplan_free(&X->R_once);
        for (int i = 0; i < HC2_BUFS; i++)
            hdfe_coef_buf_free(&X->buf_once[i]);
        hc2_system_free(&X->M);
    }
}

/* hdfe_coef_pcg_problem.escalate of the probe: the Laplacian factor, within
 * the budget that the iterations the plain run is expected to need pay for;
 * stops the run when there is one (or Break came, in rc). declined: the
 * largest budget the graph did not fit so far (it fits no smaller one). */
typedef struct
{
    hc2_context *X;
    ST_retcode rc;
    double declined;
} hc2_probe;

static int hc2_probe_escalate(void *ctx, ST_double need)
{
    hc2_probe *E = (hc2_probe *)ctx;
    const hc2_system *M = &E->X->M;
    double most = HDFE_COEF_LAP_ENTRIES_PER_ROW * (double)M->N;
    if (need < 1e9)
    {
        const double pays =
            HDFE_COEF_LAP_ENTRY_RATE * (need - HDFE_COEF_LAP_ITERATIONS) * (double)M->nnz_act;
        if (pays < most)
            most = pays;
    }
    HDFE_TRACE_T0();
    HDFE_TRACE("hc2 probe: need %.0f, budget %.0f entries (declined so far %.0f)", need, most,
               E->declined);
    if (!(most >= 2.0) || most <= E->declined)
        return 0;
    int oversize = 0;
    E->X->lap = hc2_laplacian(M, (size_t)most, &oversize);
    HDFE_TRACE("hc2 probe: factor %s", E->X->lap ? "made" : oversize ? "over the budget" : "failed");
    if (!E->X->lap)
    {
        if (!oversize && ctools_cancel_requested())
        {
            E->rc = 1; /* Break during the factorization */
            return 1;
        }
        /* the factor is optional: when memory runs out for it, the plain
         * iteration, which needs no more, carries on, and no later review
         * tries a factor again */
        E->declined = oversize ? most : HUGE_VAL;
        return 0;
    }
    return E->X->lap != NULL;
}

/* plan: NULL (nothing is kept: the system is built for this context and
 * freed with it), or the plan that holds, or will hold, the system of S's
 * two effects. wide (with a plan and weights): the path for weights of any
 * range. Returns 0, 1, 198 or 920. */
static ST_retcode hc2_setup(hc2_context *X, const HDFE_State *S, hdfe_coef_plan *plan, ST_int K,
                            hdfe_coef_method method, int wide)
{
    memset(X, 0, sizeof(*X));
    X->R = &X->R_once;
    X->buf = X->buf_once;
    X->W.M = &X->M;
    X->weakest = 1.0;
    X->method = method;
    X->K = K;
    hc2_system *M = &X->M;
    HDFE_TRACE_T0();

    /* the dense path needs the fused bookkeeping, which is all it uses */
    const int allow_twopass = method != HDFE_COEF_DENSE;
    ST_retcode rc = 0;
    if (plan)
    {
        hc2_kept *T = (hc2_kept *)plan->kept;
        if (T && T->allow_twopass != allow_twopass)
        {
            hdfe_coef_plan_bind(plan, S, NULL, NULL);
            T = NULL;
        }
        if (!T)
        {
            T = hc2_kept_build(S, allow_twopass, &rc);
            if (!T)
                return rc;
            hdfe_coef_plan_bind(plan, S, T, hc2_kept_free);
        }
        X->T = T;
        /* the same weights as at the last call: what follows them stands */
        if (!(plan->weights_id && T->values_id == plan->weights_id && T->values_w == S->weights))
        {
            T->values_id = T->factor_id = 0;
            rc = hc2_kept_values(T, S);
            if (!rc)
            {
                T->values_id = plan->weights_id;
                T->values_w = S->weights;
            }
        }
        /* a copy that shares the kept arrays: nothing of it is freed here */
        *M = T->M;
        X->R = &T->R;
        X->buf = T->buf;
    }
    else
        rc = hc2_system_build(M, S, allow_twopass);
    if (rc)
        return rc;
    if (wide)
    {
        hc2_kept *T = X->T;
        if (!T->wide.state && (rc = hc2_wide_structure(T)))
            return rc;
        if (!(plan->weights_id && T->wide.values_id == plan->weights_id &&
              T->wide.values_w == S->weights))
        {
            T->wide.values_id = 0;
            if ((rc = hc2_wide_values(T)))
                return rc;
            T->wide.values_id = plan->weights_id;
            T->wide.values_w = S->weights;
        }
        hc2_wide_view(T, M);
        X->wide = T->wide.state;
        X->threads = hdfe_coef_threads();
    }
    const ST_int nB = M->nB, nS = M->nS;
    HDFE_TRACE("hc2 system nB=%d nS=%d cells=%d active=%d cells_act=%d twopass=%d merged=%d nch=%d"
               " wide=%d",
               (int)nB, (int)nS, (int)M->C.nnz, (int)M->nact, (int)M->nnz_act, M->twopass,
               M->merged, M->nch, wide);
    hdfe_coef_method chosen = hc2_choose(M, K, method);
    /* the dense factor is of the diagonal that cancels: weights of any range iterate */
    if (chosen == HDFE_COEF_DENSE && (M->twopass || wide))
        chosen = HDFE_COEF_PCG;
    X->chosen = chosen;
    if (ctools_cancel_requested())
        return 1;

    hdfe_coef_buf *buf = X->buf;
    int KB = K < HDFE_COEF_KMAX ? (int)K : HDFE_COEF_KMAX;
    if (wide)
    {
        const size_t per_column = (size_t)(M->C.nnz > 0 ? M->C.nnz : 1) * sizeof(ST_double);
        while (KB > 1 && (size_t)KB * per_column > HC2_WIDE_CELL_BYTES)
            KB--;
        X->cells = (ST_double *)hdfe_coef_buf_get(&buf[HC2_BUF_CELLS], (size_t)KB * per_column);
        X->after = (ST_double *)hdfe_coef_buf_get(&buf[HC2_BUF_AFTER],
                                                  (size_t)X->threads * (size_t)X->T->wide.longest *
                                                      (size_t)KB * sizeof(ST_double));
        if (!X->cells || !X->after)
            return 920;
    }
    const size_t per_s = (size_t)nS * (size_t)KB * sizeof(ST_double);
    X->KB = KB;
    X->a0 = (ST_double *)hdfe_coef_buf_get(&buf[HC2_BUF_A0],
                                           (size_t)nB * (size_t)KB * sizeof(ST_double));
    X->g = (ST_double *)hdfe_coef_buf_get(&buf[HC2_BUF_G], per_s);
    X->b = (ST_double *)hdfe_coef_buf_get(&buf[HC2_BUF_B], per_s);
    if (!X->a0 || !X->g || !X->b)
        return 920;
    if ((rc = hdfe_coef_rowplan_init(X->R, &M->D, KB)))
        return rc;
    if (chosen == HDFE_COEF_DENSE)
    {
        X->Sd = (ST_double *)hdfe_coef_buf_get(&buf[HC2_BUF_DENSE],
                                               (size_t)nS * (size_t)nS * sizeof(ST_double));
        X->dead = (unsigned char *)hdfe_coef_buf_get(&buf[HC2_BUF_DEAD], (size_t)nS);
        if (!X->Sd || !X->dead)
            return 920;
        hc2_kept *T = X->T;
        if (T && T->factor_id && T->factor_id == T->values_id)
            X->weakest = T->weakest; /* Sd and dead hold the factor */
        else
        {
            if (T)
                T->factor_id = 0;
            if ((rc = hc2_dense_factor(M, X->Sd, X->dead, &X->weakest, buf)))
                return rc;
            if (T)
            {
                T->factor_id = T->values_id;
                T->weakest = X->weakest;
            }
        }
    }
    else
    {
        /* the sweep through the cells of weights of any range has its scratch */
        ST_double *sweep = (ST_double *)hdfe_coef_buf_get(
            &buf[HC2_BUF_SWEEP],
            (X->wide == 2 ? (size_t)1 : hc2_sweep_doubles(M, KB)) * sizeof(ST_double));
        if (M->twopass)
            X->W.tB = sweep;
        else
            X->W.buf = sweep;
        X->pcg = (ST_double *)hdfe_coef_buf_get(&buf[HC2_BUF_PCG],
                                                HDFE_COEF_PCG_WORK(nS, KB) * sizeof(ST_double));
        X->minv = (ST_double *)hdfe_coef_buf_get(&buf[HC2_BUF_MINV], (size_t)nS * sizeof(ST_double));
        if (!sweep || !X->pcg || !X->minv)
            return 920;
        /* The diagonal of S, not the level counts that the row-space sweep
         * uses implicitly: where most rows of B have a single cell the two
         * differ widely across levels, and the diagonal needs 25 to 40%
         * fewer iterations (benchmark_hdfe_coef.c, worker-firm graphs). A
         * level whose diagonal is rounding is not linked to any other. */
        const ST_double *scale = (M->twopass || M->merged) ? M->nSw : M->dS;
        ST_double *minv = X->minv;
        if (wide)
        {
            /* the sum of the level's entries: positive exactly when the
             * level is linked, however lightly (one that is not normal has
             * no inverse to speak of, and the level is left out) */
            for (ST_int j = 0; j < nS; j++)
                minv[j] = M->sdiag[j] >= DBL_MIN ? 1.0 / M->sdiag[j] : 0.0;
        }
        else
        {
            for (ST_int j = 0; j < nS; j++)
                minv[j] =
                    (M->diag[j] > 1e-12 * scale[j] && M->diag[j] > 0.0) ? 1.0 / M->diag[j] : 0.0;
        }
        if (chosen == HDFE_COEF_PCG_LAP)
        {
            int oversize = 0;
            X->lap = hc2_laplacian(M, 0, &oversize);
            if (!X->lap)
                return oversize ? 198 : ctools_cancel_requested() ? 1 : 920;
        }
    }
    HDFE_TRACE("hc2 setup rest, method %d", (int)chosen);
    return ctools_cancel_requested() ? 1 : 0;
}

/* The residuals of the K columns of data, after a hc2_setup() for K that
 * returned 0 */
static HDFE_SolveResult hc2_solve(hc2_context *X, const HDFE_State *S, ST_double *data, ST_int N,
                                  ST_int K)
{
    HDFE_SolveResult result = {0, 1, 0};
    hc2_system *M = &X->M;
    hc2_sweep *W = &X->W;
    const hdfe_coef_rowplan *R = X->R;
    const hdfe_coef_method method = X->method, chosen = X->chosen;
    ST_double *a0 = X->a0, *g = X->g, *b = X->b, *pcg = X->pcg, *Sd = X->Sd, *minv = X->minv;
    const ST_double weakest = X->weakest;
    const unsigned char *dead = X->dead;
    const ST_int nS = M->nS;
    const int KB = X->KB;
    ST_retcode rc = 0;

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
            hdfe_coef_rows_rhs(&M->D, R, col, kb, a0, g, f0, scale);
            if (X->wide)
                hc2_wide_rhs(X->T, M, col, kb, a0, g, X->cells, X->after, X->threads);
            HDFE_TRACE("hc2 rhs round %d kb=%d", round, kb);
            if (ctools_cancel_requested())
            {
                rc = 1;
                goto done;
            }
            if (chosen == HDFE_COEF_DENSE)
            {
                memcpy(b, g, (size_t)nS * (size_t)kb * sizeof(ST_double));
                hdfe_coef_chol_solve(Sd, nS, dead, b, kb);
                hdfe_coef_direct_state(nS, kb, g, b, f0, scale, S->tolerance, weakest, state);
                HDFE_TRACE("hc2 dense solve");
            }
            else
            {
                hc2_lap_ctx lap_ctx = {X->lap, nS, kb};
                hdfe_coef_pcg_problem P = {nS,   kb,           hc2_apply,  W, NULL, NULL,
                                           minv, S->tolerance, S->maxiter, 0, 0, 0, NULL, NULL,
                                           0,    NULL,         NULL};
                if (M->merged && nS >= HC2_MERGED_DOT_LEVELS)
                    P.apply_dot = hc2_apply_dot;
                hc2_wide_sweep cells = {X->T, M, kb, X->threads, X->cells, X->after};
                if (X->wide == 2)
                {
                    P.apply = hc2_wide_apply;
                    P.apply_ctx = &cells;
                }
                ST_retcode solve = 430;
                ST_int used = 0;
                int resume = X->lap != NULL;
                if (!X->lap)
                {
                    /* automatic: a short plain run settles well connected
                     * data, and is left for the factor when it is expected
                     * to take long and the factor fits its budget */
                    const int probe =
                        method == HDFE_COEF_AUTO && S->maxiter > HDFE_COEF_PROBE_ITERATIONS;
                    hc2_probe E = {X, 0, 0.0};
                    if (probe)
                    {
                        P.maxiter = HDFE_COEF_PROBE_EARLY;
                        P.review = HDFE_COEF_PROBE_ITERATIONS - HDFE_COEF_PROBE_EARLY;
                        P.extend = S->maxiter - HDFE_COEF_PROBE_EARLY;
                        P.predict = HDFE_COEF_PROBE_NEED;
                        P.escalate = hc2_probe_escalate;
                        P.escalate_ctx = &E;
                    }
                    solve = hdfe_coef_pcg(&P, g, b, f0, scale, pcg, state, &used);
                    iterations = used;
                    HDFE_TRACE("hc2 pcg plain: %d iterations (rc %d, factor %s)", (int)used,
                               (int)solve, X->lap ? "made" : "none");
                    P.extend = 0;
                    P.review = 0;
                    P.predict = 0;
                    P.escalate = NULL;
                    if (E.rc)
                    {
                        rc = E.rc;
                        goto done;
                    }
                    /* stopped at a judgement of the probe for the factor */
                    if (solve == 430 && X->lap)
                    {
                        lap_ctx.L = X->lap;
                        P.warm = 1;
                        resume = 1;
                    }
                }
                if (resume && solve == 430)
                {
                    /* from where the plain run stopped, with the factor;
                     * what that run used counts against the limit */
                    P.precond = hc2_lap_apply;
                    P.precond_ctx = &lap_ctx;
                    P.minv = NULL;
                    P.maxiter = S->maxiter - iterations > 0 ? S->maxiter - iterations : 1;
                    solve = hdfe_coef_pcg(&P, g, b, f0, scale, pcg, state, &used);
                    iterations += used;
                    HDFE_TRACE("hc2 pcg factor: %d iterations, %zu entries", (int)used,
                               hdfe_lap_entries(X->lap));
                }
                if (solve == 1)
                {
                    rc = 1;
                    goto done;
                }
                if (solve == 430)
                    result.converged = 0;
            }
            /* a round counts as one iteration even when nothing was left
             * for the kept effect to explain */
            total += iterations > 1 ? iterations : 1;
            if (ctools_cancel_requested())
            {
                rc = 1;
                goto done;
            }
            hc2_eliminated(M, kb, a0, b);
            hdfe_coef_rows_residual(&M->D, col, kb, a0, b);
            HDFE_TRACE("hc2 residual");
            if (!hdfe_coef_refine_span(state, kb, &first, &kb))
                break;
        }
        if (total > result.iterations)
            result.iterations = total;
    }

done:
    if (rc)
    {
        result.status = rc;
        result.converged = 0;
    }
    else if (!result.converged)
        result.status = 430;
    return result;
}

/* plan: NULL (nothing is kept: the system is built for this call and freed),
 * or the plan that holds, or will hold, the system of S's two effects.
 * wide: the path for weights of any range (S has weights). */
static HDFE_SolveResult hc2_partial_out(const HDFE_State *S, hdfe_coef_plan *plan,
                                        ST_double *data, ST_int N, ST_int K,
                                        hdfe_coef_method method, int wide)
{
    hc2_context X;
    HDFE_SolveResult result = {0, 0, 0};
    /* that path works on a kept system: without a plan, one of this call */
    hdfe_coef_plan once;
    memset(&once, 0, sizeof(once));
    if (wide && !plan)
        plan = &once;
    const ST_retcode rc = hc2_setup(&X, S, plan, K, method, wide);
    if (rc)
        result.status = rc;
    else
        result = hc2_solve(&X, S, data, N, K);
    hc2_context_free(&X);
    if (once.kept && once.kept_free)
        once.kept_free(once.kept);
    return result;
}

/* ========================================================================
 * Three or more effects under weights of any range
 *
 * B and F are the two effects with the most levels, M the weighted
 * projection off both (the path above for two effects), and D the
 * indicators of the levels of the other effects, one level of each left
 * out. By Frisch-Waugh-Lovell the residual of a column x on all the effects
 * is
 *
 *     r = M (x - D g),    (D' W M D) g = D' W M x
 *
 *   1. the indicators are projected off B and F, a batch at a time, and
 *      while a batch is in hand its sums are taken: G = D' W (M D), the
 *      squared norms |M d|^2 for G's diagonal, and c = (M D)' W x;
 *   2. (G + G') / 2, scaled by the levels' own weights, is factored with
 *      its largest pivot first, as far as the pivots are above the error
 *      of step 1. A level left is settled on its own (2b): its indicator
 *      less the combination of the levels taken is projected as a column
 *      is in steps 3 and 4, and what is left of it, q, is a vector off B, F
 *      and those levels. The level is held at zero when q'Wq is rounding,
 *      and is otherwise solved for through q, with the system Q'WQ of
 *      these vectors beside the factor;
 *   3. x <- x - D g and one solve for B and F give r;
 *   4. D' W r, and Q' W r, are taken from the rows and solved for the step
 *      dg they ask for. A column is done when that step would lower its
 *      weighted residual sum of squares by no more than tolerance^2 of it,
 *      the rule of the iteration (hdfe_coef.h) with the whole of what the
 *      other effects could still explain in place of one step's decrease.
 *      Otherwise x <- r - D dg is solved for B and F again.
 *
 * G of step 1 is of the projected indicators as the iteration left them:
 * its entries are off by the tolerance of those solves, relative to the
 * levels' weights, and its squared norms by the square of that. A pivot of
 * the factor is a difference of such entries and is known to the first
 * power only; q'Wq of step 2b is a squared norm, known to the second. Step
 * 4 measures r itself and removes what that error left.
 * ======================================================================== */

/* Levels of the other effects, less one for each of them, up to which the
 * composition is taken: its cost is one solve of B and F for every level,
 * beside two or three for the columns. Timed up to this many
 * (benchmarks/benchmark_hdfe_coef.c, designs wfyl and wfyhl with
 * BENCH_LEVELS, 200,000 rows, three columns, twelve threads): at 256 levels
 * the composition takes 0.08 s where the iteration on the rows takes 0.16
 * to 0.49 s (workers who move, 54 to 178 iterations) and 0.07 s where it
 * takes 0.49 to 3.5 s (workers who seldom move, 173 to 1,250 iterations);
 * a level costs 0.3 ms there, so the two would meet near 500 levels on the
 * first design and beyond 1,700 on the second. */
#define HC3_MAX_LEVELS HDFE_COEF_COMPOSE_LEVELS

/* The indicators are projected to this tolerance, or the call's when that
 * is tighter: G is then known to 1e-8 of the levels' weights whatever the
 * call asks of its columns. */
#define HC3_TOLERANCE 1e-8

/* A pivot that is at most this multiple of the indicators' tolerance, as a
 * share of its level's weight, is not known to be positive: the factor
 * does not take it, and its level is settled by a projection of its own
 * (hc3_partial_out, step 2b). Combinations of levels that B and F explain
 * to the last digit leave pivots of 4e-16 to 3e-11 in either sign at a
 * tolerance of 1e-8, and levels that rows place leave them down to 1e-14
 * (benchmark_hdfe_coef.c, designs wfyn and wfyu, and wfyt and wfyocs): no
 * threshold on the pivot parts the two. */
#define HC3_PIVOT 100.0

/* A level the factor did not take is held at zero when no more than this
 * share of its weight is left of its indicator: of its own off B and F, or,
 * projected again (hc3_partial_out, step 2b), off B, F and the levels
 * taken. Combinations that B and F explain to the last digit leave 3e-22
 * to 6e-20 there, and a year placed by rows 1e-13 as heavy as its own
 * keeps 1e-14 and is solved (benchmark_hdfe_coef.c, designs wfyn and wfyu,
 * and wfyt with BENCH_TIE=1e-13; weights 5 and 6, 200,000 rows). A level
 * held with this share would move a column by the root of it, 3e-8, times
 * what the level weighs in the column. */
#define HC3_NULL 1e-15

/* Solves of the columns after the first, each to HC3_TIGHTER of the
 * tolerance of the one before, though no tighter than HC3_TIGHTEST */
#define HC3_ROUNDS 3
#define HC3_TIGHTER 0.1
#define HC3_TIGHTEST 1e-13

/* Below this share of a column's weighted sum of squares what is left of it
 * is its rounding, and nothing is asked of it (the iteration's floor,
 * hdfe_coef_core.c) */
#define HC3_FLOOR 1e-14

/* The first HC3_PROBE indicators are projected alone, and tell whether the
 * composition pays. B and F that take no more than HC3_EASY iterations for
 * them are well connected under these weights: the iteration on the rows
 * then needs about as few (4 to 9 against 4 to 8, designs rry, fgy, pyg,
 * readme3 to readme5 of benchmark_hdfe_coef.c), and a solve for every level
 * costs 3 to 40 times what it does (16 to 256 levels, design rrl). Where
 * the iteration of B and F did not turn to its factor (hc2_probe_escalate),
 * the rows take about as many iterations as it does, or a few times as
 * many (15 against 14, design binrows; 54 against 37, wfy), and more levels
 * than HC3_LEVELS_PER_ITERATION for each of those iterations are left to
 * them as well: 99 levels at 14 iterations take the composition 0.19 s and
 * the rows 0.016 s (binrows), 256 at 37 take 0.08 s and 0.16 s (wfyl).
 * Where it did turn to the factor, the rows take hundreds of iterations
 * and every number of levels up to HC3_MAX_LEVELS is composed. */
#ifndef HC3_PROBE
#define HC3_PROBE 4
#endif
#ifndef HC3_EASY
#define HC3_EASY 8
#endif
#ifndef HC3_LEVELS_PER_ITERATION
#define HC3_LEVELS_PER_ITERATION 4
#endif

/* A batch of projected indicators: as many as the iteration of B and F
 * takes at once (HDFE_COEF_KMAX), within this much memory, or
 * HC3_BATCH_FLOOR of them when they take more */
#define HC3_BATCH_BYTES ((size_t)256 << 20)
#define HC3_BATCH_FLOOR 4

/* Rows whose products are formed at once */
#define HC3_BLOCK 1024

/* Which effects are solved together and which by their indicators */
typedef struct
{
    int b, f; /* S->factors of the two effects with the most levels, b < f */
    int nr;   /* the others, in their order */
    const ST_int *lev[HDFE_COEF_MAX_EFFECTS];
    ST_int off[HDFE_COEF_MAX_EFFECTS + 1]; /* where each one's levels start among all of them */
} hc3_split;

/* The levels of the other effects in all, less one for each */
static long long hc3_levels(const HDFE_State *S, int *b_out, int *f_out)
{
    int b = 0;
    for (int g = 1; g < (int)S->G; g++)
    {
        if (S->factors[g].num_levels > S->factors[b].num_levels)
            b = g;
    }
    int f = b ? 0 : 1;
    for (int g = 0; g < (int)S->G; g++)
    {
        if (g != b && S->factors[g].num_levels > S->factors[f].num_levels)
            f = g;
    }
    long long levels = 0;
    for (int g = 0; g < (int)S->G; g++)
    {
        if (g != b && g != f)
            levels += (long long)S->factors[g].num_levels - 1;
    }
    *b_out = b < f ? b : f;
    *f_out = b < f ? f : b;
    return levels;
}

/* S, whose factors the module solves for, is one the composition takes when
 * its weights span more than hdfe_coef_applies() accepts: up to `levels`
 * levels of the other effects, and no more than the caller may ask for */
static int hc3_applies(const HDFE_State *S, ST_int levels)
{
    int b, f;
    if (levels > HDFE_COEF_COMPOSE_LEVELS_MOST)
        levels = HDFE_COEF_COMPOSE_LEVELS_MOST;
    return S->G >= 3 && S->has_weights && S->weights && levels > 0 &&
           hc3_levels(S, &b, &f) <= levels;
}

static void hc3_split_of(const HDFE_State *S, hc3_split *Y)
{
    (void)hc3_levels(S, &Y->b, &Y->f);
    Y->nr = 0;
    Y->off[0] = 0;
    for (int g = 0; g < (int)S->G; g++)
    {
        if (g == Y->b || g == Y->f)
            continue;
        Y->lev[Y->nr] = S->factors[g].levels;
        Y->off[Y->nr + 1] = Y->off[Y->nr] + S->factors[g].num_levels;
        Y->nr++;
    }
}

enum
{
    HC3_BUF_BATCH, /* the projected indicators of a batch */
    HC3_BUF_SUMS,  /* the chunks' private sums */
    HC3_BUF_SMALL, /* G, its factor and the vectors by level */
    HC3_BUF_INDEX, /* the levels' columns and their order */
    HC3_BUF_OWN,   /* the projected indicators of the levels kept through them */
    HC3_BUF_DOUBT, /* their combinations, their system and its vectors */
    HC3_BUFS
};

/* What a plan keeps of the composition: the plan of the two effects solved
 * together, with the factors it is of, and the scratch */
typedef struct
{
    hdfe_coef_plan sub;
    ST_int N;
    int G;
    const ST_int *levels[HDFE_COEF_MAX_EFFECTS];
    ST_int nlev[HDFE_COEF_MAX_EFFECTS];
    hdfe_coef_buf buf[HC3_BUFS];
    /* the weights, by their number, under which the first indicators,
     * projected to left_tol, left the state to the rows; 0: none */
    unsigned long long left_id;
    const ST_double *left_w;
    ST_double left_tol;
    /* of the last call that composed: the levels the factor took, those
     * kept through vectors of their own, and those held at zero */
    ST_int taken, own, held;
} hc3_kept;

static void hc3_kept_clear(hc3_kept *T)
{
    if (T->sub.kept && T->sub.kept_free)
        T->sub.kept_free(T->sub.kept);
    for (int i = 0; i < HC3_BUFS; i++)
        hdfe_coef_buf_free(&T->buf[i]);
    memset(T, 0, sizeof(*T));
}

static void hc3_kept_free(void *kept)
{
    if (!kept)
        return;
    hc3_kept_clear((hc3_kept *)kept);
    free(kept);
}

/* The tolerance of the indicators' solves in a call for S */
static ST_double hc3_tolerance(const HDFE_State *S)
{
    return S->tolerance < HC3_TOLERANCE ? S->tolerance : HC3_TOLERANCE;
}

/* The plan (may be NULL) has seen the first indicators of S leave it to the
 * rows under the weights as it has them numbered: they would again */
static int hc3_known_left(const HDFE_State *S, const hdfe_coef_plan *plan)
{
    const hc3_kept *T = plan ? (const hc3_kept *)plan->wide : NULL;
    if (!T || !plan->weights_id || T->left_id != plan->weights_id || T->left_w != S->weights ||
        T->N != S->N || T->G != (int)S->G || T->left_tol != hc3_tolerance(S))
        return 0;
    for (int g = 0; g < (int)S->G; g++)
    {
        if (T->levels[g] != S->factors[g].levels || T->nlev[g] != S->factors[g].num_levels)
            return 0;
    }
    return 1;
}

/* The rows in fixed chunks, each with sums of its own that are added in the
 * order of the chunks: the same totals whatever the threads */
typedef struct
{
    const hc3_split *Y;
    ST_int N, nl;
    const ST_double *w;
    int nchunk, par;
    ST_int bound[HDFE_COEF_ROW_CHUNKS + 1];
} hc3_rows;

static void hc3_rows_open(hc3_rows *R, const hc3_split *Y, const HDFE_State *S)
{
    const ST_int N = S->N;
    int nchunk = (int)(N / HDFE_COEF_ROW_CHUNK_ROWS);
    if (nchunk > HDFE_COEF_ROW_CHUNKS)
        nchunk = HDFE_COEF_ROW_CHUNKS;
    if (nchunk < 1)
        nchunk = 1;
    R->Y = Y;
    R->N = N;
    R->nl = Y->off[Y->nr];
    R->w = S->weights;
    R->nchunk = nchunk;
    R->par = N > HDFE_COEF_PARALLEL_MIN;
    for (int c = 0; c <= nchunk; c++)
        R->bound[c] = (ST_int)((long long)N * c / nchunk);
}

/* we[j] = w[j] * v[j] for j < n; returns the sum of we[j] * v[j] */
HDFE_COEF_KERNEL ST_double hc3_weigh(const ST_double *RESTRICT w, const ST_double *RESTRICT v,
                                     ST_double *RESTRICT we, const ST_int n)
{
    ST_double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    ST_int j = 0;
    for (; j + 4 <= n; j += 4)
    {
        const ST_double a0 = w[j] * v[j], a1 = w[j + 1] * v[j + 1];
        const ST_double a2 = w[j + 2] * v[j + 2], a3 = w[j + 3] * v[j + 3];
        we[j] = a0;
        we[j + 1] = a1;
        we[j + 2] = a2;
        we[j + 3] = a3;
        s0 += a0 * v[j];
        s1 += a1 * v[j + 1];
        s2 += a2 * v[j + 2];
        s3 += a3 * v[j + 3];
    }
    for (; j < n; j++)
    {
        const ST_double a = w[j] * v[j];
        we[j] = a;
        s0 += a * v[j];
    }
    return (s0 + s1) + (s2 + s3);
}

/* The sum of a[j] * b[j] for j < n */
HDFE_COEF_KERNEL ST_double hc3_dot(const ST_double *RESTRICT a, const ST_double *RESTRICT b,
                                   const ST_int n)
{
    ST_double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    ST_int j = 0;
    for (; j + 4 <= n; j += 4)
    {
        s0 += a[j] * b[j];
        s1 += a[j + 1] * b[j + 1];
        s2 += a[j + 2] * b[j + 2];
        s3 += a[j + 3] * b[j + 3];
    }
    for (; j < n; j++)
        s0 += a[j] * b[j];
    return (s0 + s1) + (s2 + s3);
}

/* The weight of every level of the other effects: Wt (nl) */
static void hc3_level_weights(const hc3_rows *R, ST_double *sums, ST_double *Wt)
{
    const hc3_split *Y = R->Y;
    const ST_int nl = R->nl;
    const ST_double *RESTRICT w = R->w;
#pragma omp parallel for schedule(dynamic, 1) if (R->par)
    for (int c = 0; c < R->nchunk; c++)
    {
        ST_double *RESTRICT p = sums + (size_t)c * (size_t)nl;
        memset(p, 0, (size_t)nl * sizeof(ST_double));
        for (int r = 0; r < Y->nr; r++)
        {
            ST_double *RESTRICT acc = p + Y->off[r];
            const ST_int *RESTRICT lev = Y->lev[r];
            for (ST_int i = R->bound[c]; i < R->bound[c + 1]; i++)
                acc[lev[i] - 1] += w[i];
        }
    }
    memset(Wt, 0, (size_t)nl * sizeof(ST_double));
    for (int c = 0; c < R->nchunk; c++)
    {
        const ST_double *p = sums + (size_t)c * (size_t)nl;
        for (ST_int t = 0; t < nl; t++)
            Wt[t] += p[t];
    }
}

/*
 * Of the nv columns V (N each): the weighted sums by level of the other
 * effects, A[v * nl + t] (A may be NULL), the weighted products with the nx
 * columns X, P[v * nx + x], and the weighted sums of squares, ss[v].
 * sums: nchunk * nv * (nl + nx + 1) doubles.
 */
static void hc3_sums(const hc3_rows *R, const ST_double *V, ST_int nv, const ST_double *X,
                     ST_int nx, ST_double *sums, ST_double *A, ST_double *P, ST_double *ss)
{
    const hc3_split *Y = R->Y;
    const ST_int N = R->N, nl = R->nl;
    const size_t each = (size_t)nl + (size_t)nx + 1, per = (size_t)nv * each;
    const ST_double *RESTRICT w = R->w;
#pragma omp parallel for schedule(dynamic, 1) if (R->par)
    for (int c = 0; c < R->nchunk; c++)
    {
        ST_double *p = sums + (size_t)c * per;
        ST_double we[HC3_BLOCK];
        memset(p, 0, per * sizeof(ST_double));
        for (ST_int i0 = R->bound[c]; i0 < R->bound[c + 1]; i0 += HC3_BLOCK)
        {
            const ST_int len =
                R->bound[c + 1] - i0 < HC3_BLOCK ? R->bound[c + 1] - i0 : (ST_int)HC3_BLOCK;
            for (ST_int v = 0; v < nv; v++)
            {
                ST_double *RESTRICT pv = p + (size_t)v * each;
                pv[nl + nx] += hc3_weigh(w + i0, V + (size_t)v * (size_t)N + i0, we, len);
                for (ST_int x = 0; x < nx; x++)
                    pv[nl + x] += hc3_dot(we, X + (size_t)x * (size_t)N + i0, len);
                if (!A)
                    continue;
                for (int r = 0; r < Y->nr; r++)
                {
                    ST_double *RESTRICT acc = pv + Y->off[r];
                    const ST_int *RESTRICT lev = Y->lev[r] + i0;
                    for (ST_int j = 0; j < len; j++)
                        acc[lev[j] - 1] += we[j];
                }
            }
        }
    }
    if (A)
        memset(A, 0, (size_t)nv * (size_t)nl * sizeof(ST_double));
    if (nx)
        memset(P, 0, (size_t)nv * (size_t)nx * sizeof(ST_double));
    memset(ss, 0, (size_t)nv * sizeof(ST_double));
    for (int c = 0; c < R->nchunk; c++)
    {
        const ST_double *p = sums + (size_t)c * per;
        for (ST_int v = 0; v < nv; v++)
        {
            const ST_double *pv = p + (size_t)v * each;
            if (A)
            {
                for (ST_int t = 0; t < nl; t++)
                    A[(size_t)v * nl + t] += pv[t];
            }
            for (ST_int x = 0; x < nx; x++)
                P[(size_t)v * nx + x] += pv[nl + x];
            ss[v] += pv[nl + nx];
        }
    }
}

/* E (N x cnt): the indicators of the levels whose columns are u0..u0+cnt-1
 * (column[t]: the column of level t, or -1) */
static void hc3_indicators(const hc3_rows *R, const ST_int *column, ST_int u0, ST_int cnt,
                           ST_double *E)
{
    const hc3_split *Y = R->Y;
    const ST_int N = R->N;
    const ST_int nblk = (N + 4 * HC3_BLOCK - 1) / (4 * HC3_BLOCK);
#pragma omp parallel for schedule(static) if (R->par)
    for (ST_int blk = 0; blk < nblk; blk++)
    {
        const ST_int i0 = blk * (4 * HC3_BLOCK);
        const ST_int i1 = N - i0 > 4 * HC3_BLOCK ? i0 + 4 * HC3_BLOCK : N;
        for (ST_int u = 0; u < cnt; u++)
            memset(E + (size_t)u * (size_t)N + i0, 0, (size_t)(i1 - i0) * sizeof(ST_double));
        for (int r = 0; r < Y->nr; r++)
        {
            const ST_int *RESTRICT col = column + Y->off[r];
            const ST_int *RESTRICT lev = Y->lev[r];
            for (ST_int i = i0; i < i1; i++)
            {
                const ST_int u = col[lev[i] - 1] - u0;
                if (u >= 0 && u < cnt)
                    E[(size_t)u * (size_t)N + i] = 1.0;
            }
        }
    }
}

/* The K columns less the coefficients gl[k * nl + t] of their rows' levels */
static void hc3_subtract(const hc3_rows *R, ST_double *cols, ST_int K, const ST_double *gl)
{
    const hc3_split *Y = R->Y;
    const ST_int N = R->N, nl = R->nl;
    const ST_int nblk = (N + 4 * HC3_BLOCK - 1) / (4 * HC3_BLOCK);
#pragma omp parallel for schedule(static) if (R->par)
    for (ST_int blk = 0; blk < nblk; blk++)
    {
        const ST_int i0 = blk * (4 * HC3_BLOCK);
        const ST_int i1 = N - i0 > 4 * HC3_BLOCK ? i0 + 4 * HC3_BLOCK : N;
        for (ST_int k = 0; k < K; k++)
        {
            ST_double *RESTRICT x = cols + (size_t)k * (size_t)N;
            for (int r = 0; r < Y->nr; r++)
            {
                const ST_double *RESTRICT tab = gl + (size_t)k * nl + Y->off[r];
                const ST_int *RESTRICT lev = Y->lev[r];
                for (ST_int i = i0; i < i1; i++)
                    x[i] -= tab[lev[i] - 1];
            }
        }
    }
}

/*
 * The Cholesky factor of A (L x L, symmetric, both triangles; overwritten),
 * the largest pivot first and the lower level on a tie. F[i * L + j] is the
 * entry of level i in the column of step j, and order[j] the level of step
 * j. Stops at the first pivot that is not above floor: the levels left are
 * held at zero. Returns the number of steps; *weakest is the last pivot
 * taken (1 when none) and *dropped the first one refused (0 when none).
 */
static ST_int hc3_factor(ST_double *A, ST_int L, ST_double floor, ST_double *F, ST_int *order,
                         ST_double *weakest, ST_double *dropped)
{
    for (ST_int j = 0; j < L; j++)
        order[j] = j;
    memset(F, 0, (size_t)L * (size_t)L * sizeof(ST_double));
    *weakest = 1.0;
    *dropped = 0.0;
    ST_int rank = 0;
    for (ST_int j = 0; j < L; j++)
    {
        ST_int best = j;
        for (ST_int p = j + 1; p < L; p++)
        {
            const ST_double dp = A[(size_t)order[p] * L + order[p]];
            const ST_double db = A[(size_t)order[best] * L + order[best]];
            if (dp > db || (dp == db && order[p] < order[best]))
                best = p;
        }
        const ST_int q = order[best];
        const ST_double pivot = A[(size_t)q * L + q];
        if (!(pivot > floor))
        {
            *dropped = pivot;
            break;
        }
        order[best] = order[j];
        order[j] = q;
        *weakest = pivot;
        const ST_double root = sqrt(pivot);
        F[(size_t)q * L + j] = root;
        for (ST_int p = j + 1; p < L; p++)
        {
            const ST_int i = order[p];
            F[(size_t)i * L + j] = A[(size_t)i * L + q] / root;
        }
        for (ST_int p = j + 1; p < L; p++)
        {
            const ST_int i = order[p];
            const ST_double li = F[(size_t)i * L + j];
            for (ST_int s = j + 1; s < L; s++)
            {
                const ST_int m = order[s];
                A[(size_t)i * L + m] -= li * F[(size_t)m * L + j];
            }
        }
        rank = j + 1;
    }
    return rank;
}

/* v = the solution of the factored system for y, zero at the levels held
 * (z: L doubles of scratch); returns y'v, what the step v would explain */
static ST_double hc3_solve(const ST_double *F, ST_int L, ST_int rank, const ST_int *order,
                           const ST_double *y, ST_double *z, ST_double *v)
{
    ST_double explained = 0.0;
    for (ST_int j = 0; j < rank; j++)
    {
        const ST_int q = order[j];
        ST_double s = y[q];
        for (ST_int t = 0; t < j; t++)
            s -= F[(size_t)q * L + t] * z[t];
        z[j] = s / F[(size_t)q * L + j];
        explained += z[j] * z[j];
    }
    for (ST_int i = 0; i < L; i++)
        v[i] = 0.0;
    for (ST_int j = rank; j-- > 0;)
    {
        const ST_int q = order[j];
        ST_double s = z[j];
        for (ST_int t = j + 1; t < rank; t++)
            s -= F[(size_t)order[t] * L + j] * v[order[t]];
        v[q] = s / F[(size_t)q * L + j];
    }
    return explained;
}

/* What steps 3 and 4 work with: the rows, the solve of B and F, the factor
 * of G, and the levels that are kept through vectors of their own
 * (hc3_partial_out, step 2b; nq 0: none) */
typedef struct
{
    const hc3_rows *R;
    hc2_context *X;
    const HDFE_State *S2; /* B and F */
    ST_int N, nl, L, rank;
    const ST_int *level, *order;
    const ST_double *scale, *F;
    ST_double *sums, *y, *z, *v;
    /* Q (N x nq): the indicators of those levels less the combination Hq
     * (nq x nl) of the others, off B and F; Fq, orderq, rankq: the factor of
     * Q'WQ in units of the levels' weights (scaleq) */
    ST_int nq, rankq;
    const ST_double *Q, *Hq, *Fq, *scaleq;
    const ST_int *levelq, *orderq;
    ST_double *pq, *sq, *yq, *zq, *vq;
} hc3_work;

/* What the levels of Q explain of a column whose weighted products with
 * them are pq[u * stride]; their coefficients are added to glk (nl), which
 * holds the column's coefficients by level */
static ST_double hc3_own(const hc3_work *C, const ST_double *pq, ST_int stride, ST_double *glk)
{
    for (ST_int u = 0; u < C->nq; u++)
        C->yq[u] = pq[(size_t)u * (size_t)stride] * C->scaleq[u];
    const ST_double explained = hc3_solve(C->Fq, C->nq, C->rankq, C->orderq, C->yq, C->zq, C->vq);
    for (ST_int u = 0; u < C->nq; u++)
    {
        const ST_double g = C->vq[u] * C->scaleq[u];
        if (g == 0.0)
            continue;
        const ST_double *RESTRICT h = C->Hq + (size_t)u * (size_t)C->nl;
        for (ST_int t = 0; t < C->nl; t++)
            glk[t] -= g * h[t];
        glk[C->levelq[u]] += g;
    }
    return explained;
}

/*
 * Steps 3 and 4 for the K columns cols (N each), whose coefficients by
 * level of step 2 are gl (K x nl; overwritten, as are cl, K x nl, and pot,
 * K): the columns less D gl are solved for B and F to `tolerance`, and
 * again, each time HC3_TIGHTER of it, while what the levels still explain
 * of a column is above tol2 of what is left of it (s0: the columns' sums of
 * squares as they came). share > 0: a column of which no more than that
 * share of s0 is left is done whatever the levels explain of it.
 *
 * H (K x nl, or NULL) gains all that was subtracted; left (K, or NULL)
 * receives the columns' sums of squares. open (K, or NULL): where a column
 * is still not done after HC3_ROUNDS further solves, its entry is set and
 * the return is 0; without it the return is then 430. Returns 0, 1, 920 or
 * 430 (also: a solve of B and F ran out of iterations); *iterations is the
 * sum of the solves' counts.
 */
static ST_retcode hc3_columns(const hc3_work *C, ST_double *cols, ST_int K, ST_double *gl,
                              ST_double *cl, ST_double *pot, const ST_double *s0,
                              ST_double tolerance, ST_double tol2, ST_double share, ST_double *H,
                              ST_double *left_ss, unsigned char *open, ST_int *iterations)
{
    const hc3_rows *R = C->R;
    const ST_int N = C->N, L = C->L, rank = C->rank;
    const size_t nlz = (size_t)C->nl;
    const ST_int *level = C->level, *order = C->order;
    const ST_double *scale = C->scale, *F = C->F;
    ST_double *sums = C->sums, *y = C->y, *z = C->z, *v = C->v;
    HDFE_State S2 = *C->S2;
    S2.tolerance = tolerance;
    ST_int first = 0, count = K, total = 0;
    HDFE_TRACE_T0();
    *iterations = 0;
    if (open)
        memset(open, 0, (size_t)K);
    for (int round = 0;; round++)
    {
        if (L > 0)
            hc3_subtract(R, cols + (size_t)first * (size_t)N, count, gl);
        if (H)
        {
            ST_double *RESTRICT h = H + (size_t)first * nlz;
            for (size_t i = 0; i < (size_t)count * nlz; i++)
                h[i] += gl[i];
        }
        /* What a solve of B and F leaves of its own error along D is
         * weighed by the inverse of G's pivots in step 4: every further
         * solve is ten times as tight as the one before */
        if (round)
            S2.tolerance = S2.tolerance * HC3_TIGHTER > HC3_TIGHTEST ? S2.tolerance * HC3_TIGHTER
                           : S2.tolerance < HC3_TIGHTEST             ? S2.tolerance
                                                                     : HC3_TIGHTEST;
        const HDFE_SolveResult part =
            hc2_solve(C->X, &S2, cols + (size_t)first * (size_t)N, N, count);
        if (part.status)
            return part.status;
        total += part.iterations;
        hc3_sums(R, cols + (size_t)first * (size_t)N, count, NULL, 0, sums, cl, NULL, pot);
        if (C->nq)
            hc3_sums(R, C->Q, C->nq, cols + (size_t)first * (size_t)N, count, sums, NULL, C->pq,
                     C->sq);
        if (ctools_cancel_requested())
            return 1;
        ST_int lo = count, hi = -1;
        ST_double worst = 0.0;
        for (ST_int k = 0; k < count; k++)
        {
            for (ST_int u = 0; u < L; u++)
                y[u] = cl[(size_t)k * nlz + level[u]] * scale[u];
            ST_double explained = hc3_solve(F, L, rank, order, y, z, v);
            memset(gl + (size_t)k * nlz, 0, nlz * sizeof(ST_double));
            for (ST_int u = 0; u < L; u++)
                gl[(size_t)k * nlz + level[u]] = v[u] * scale[u];
            if (C->nq)
                explained += hc3_own(C, C->pq + k, count, gl + (size_t)k * nlz);
            const ST_double least = HC3_FLOOR * s0[first + k];
            const ST_double left = pot[k] > least ? pot[k] : least;
            if (left_ss)
                left_ss[first + k] = pot[k];
            const int more =
                explained > tol2 * left && !(share > 0.0 && pot[k] <= share * s0[first + k]);
            if (open)
                open[first + k] = (unsigned char)more;
            if (more)
            {
                if (k < lo)
                    lo = k;
                hi = k;
            }
            if (left > 0.0 && explained / left > worst)
                worst = explained / left;
        }
        HDFE_TRACE("hc3 round %d: %d columns, %d iterations, %d left, explained %.3e of the "
                   "rest (asked %.3e)",
                   round, (int)count, (int)part.iterations, hi < 0 ? 0 : (int)(hi - lo + 1),
                   worst, tol2);
        if (hi < 0)
            break;
        if (round == HC3_ROUNDS)
        {
            if (!open)
                return 430;
            break;
        }
        /* the columns from the first to the last that is not done */
        if (lo > 0)
            memmove(gl, gl + (size_t)lo * nlz, (size_t)(hi - lo + 1) * nlz * sizeof(ST_double));
        first += lo;
        count = hi - lo + 1;
    }
    *iterations = total;
    return 0;
}

/*
 * S passed hc3_applies() and its weights span more than hdfe_coef_applies()
 * accepts; plan may be NULL. *declined is set, with status 0, when the
 * composition is left to the iteration on the rows: by the first indicators
 * (HC3_PROBE) or because levels in doubt were not settled (more of them to
 * keep through their vectors than a batch holds, or one whose projection
 * step 2b still does not accept after HC3_ROUNDS further solves), with the
 * columns as they came; or because it did not finish, a solve of B and F
 * that ran out of iterations or columns that step 4 still does not accept
 * after HC3_ROUNDS further solves. What was subtracted from the columns by
 * then lies in the span of the effects, so that the iteration on the rows
 * starts from them as well as from the columns as they came.
 */
static HDFE_SolveResult hc3_partial_out(const HDFE_State *S, hdfe_coef_plan *plan,
                                        ST_double *data, ST_int N, ST_int K, int *declined)
{
    HDFE_SolveResult result = {0, 0, 0};
    if (!data || N != S->N || K < 1 || S->maxiter < 1 || !isfinite(S->tolerance) ||
        S->tolerance <= 0)
        return (HDFE_SolveResult){198, 0, 0};
    if (hc3_known_left(S, plan))
    {
        *declined = 1;
        return result;
    }
    HDFE_TRACE_T0();
    hc3_split Y;
    hc3_split_of(S, &Y);
    const ST_int nl = Y.off[Y.nr], most = nl - Y.nr;

    /* what the plan keeps; without one, the same for this call alone */
    hc3_kept once, *T = &once;
    memset(&once, 0, sizeof(once));
    if (plan)
    {
        T = (hc3_kept *)plan->wide;
        if (!T)
        {
            T = (hc3_kept *)calloc(1, sizeof(*T));
            if (!T)
                return (HDFE_SolveResult){920, 0, 0};
            plan->wide = T;
            plan->wide_free = hc3_kept_free;
        }
    }
    int same = T->sub.kept != NULL && T->N == S->N && T->G == (int)S->G;
    for (int g = 0; same && g < (int)S->G; g++)
        same = T->levels[g] == S->factors[g].levels && T->nlev[g] == S->factors[g].num_levels;
    if (!same)
    {
        /* other factors than the ones the kept structure describes */
        hc3_kept_clear(T);
        T->N = S->N;
        T->G = (int)S->G;
        for (int g = 0; g < (int)S->G; g++)
        {
            T->levels[g] = S->factors[g].levels;
            T->nlev[g] = S->factors[g].num_levels;
        }
    }
    T->sub.weights_id = plan ? plan->weights_id : 0;

    /* B and F as a state of two effects: the columns to the call's
     * tolerance, the indicators to their own */
    FE_Factor two[2] = {S->factors[Y.b], S->factors[Y.f]};
    HDFE_State S2 = *S;
    S2.G = 2;
    S2.factors = two;
    HDFE_State S2d = S2;
    S2d.tolerance = hc3_tolerance(S);
    const ST_double tol2 = S->tolerance * S->tolerance;

    hc2_context X;
    memset(&X, 0, sizeof(X));
    hc3_work work;
    memset(&work, 0, sizeof(work));
    ST_retcode rc = 0;
    int unfinished = 0;
    ST_int iterations = 0;

    hc3_rows R;
    hc3_rows_open(&R, &Y, S);
    /* a batch of indicators */
    size_t fit = HC3_BATCH_BYTES / ((size_t)N * sizeof(ST_double));
    if (fit > HDFE_COEF_KMAX)
        fit = HDFE_COEF_KMAX;
    if (fit < HC3_BATCH_FLOOR)
        fit = HC3_BATCH_FLOOR;
    const ST_int nb = most < 1 ? 1 : fit < (size_t)most ? (ST_int)fit : most;
    {
        size_t each = (size_t)nb * ((size_t)nl + (size_t)(K > nb ? K : nb) + 1);
        if (each < (size_t)K * ((size_t)nl + 1))
            each = (size_t)K * ((size_t)nl + 1);
        if (each < (size_t)nl)
            each = (size_t)nl;
        if (!hdfe_coef_buf_get(&T->buf[HC3_BUF_SUMS], (size_t)R.nchunk * each * sizeof(ST_double)))
            rc = 920;
    }
    ST_double *sums = (ST_double *)T->buf[HC3_BUF_SUMS].p;
    const size_t Lm = (size_t)(most > 0 ? most : 1), Kz = (size_t)K, nlz = (size_t)nl;
    /* by level: the weights, the columns' sums and their coefficients; by
     * column of G: the scale, the sums of step 1, G and its factor, the
     * vectors of a solve; by column of the data: the sums of squares */
    const size_t small =
        nlz + 2 * Kz * nlz + 3 * Kz + Lm * (nlz + Kz + 5) + 2 * Lm * Lm;
    ST_double *Wt = rc ? NULL
                       : (ST_double *)hdfe_coef_buf_get(&T->buf[HC3_BUF_SMALL],
                                                        small * sizeof(ST_double));
    ST_int *column = rc ? NULL
                        : (ST_int *)hdfe_coef_buf_get(&T->buf[HC3_BUF_INDEX],
                                                      (2 * nlz + 5 * Lm) * sizeof(ST_int));
    if (!Wt || !column)
    {
        rc = 920;
        goto done;
    }
    ST_double *cl = Wt + nlz, *gl = cl + Kz * nlz, *s0 = gl + Kz * nlz, *pot = s0 + Kz;
    ST_double *scale = pot + 2 * Kz, *A = scale + Lm, *c0 = A + Lm * nlz, *d2 = c0 + Lm * Kz;
    ST_double *y = d2 + Lm, *z = y + Lm, *v = z + Lm, *Gs = v + Lm, *F = Gs + Lm * Lm;
    ST_int *level = column + nlz, *order = level + Lm;
    /* of the levels in doubt: their columns, which of G's they are, and of
     * those kept through their own vectors the level and the order */
    ST_int *columnq = order + Lm, *doubt = columnq + nlz, *levelq = doubt + Lm,
           *orderq = levelq + Lm;

    /* The columns of G: every level that has weight but the heaviest of
     * its effect (the lower one on a tie), which is the one left out */
    hc3_level_weights(&R, sums, Wt);
    ST_int L = 0;
    for (int r = 0; r < Y.nr; r++)
    {
        ST_int ref = Y.off[r];
        for (ST_int t = Y.off[r] + 1; t < Y.off[r + 1]; t++)
        {
            if (Wt[t] > Wt[ref])
                ref = t;
        }
        for (ST_int t = Y.off[r]; t < Y.off[r + 1]; t++)
        {
            column[t] = -1;
            if (t != ref && Wt[t] >= DBL_MIN)
            {
                column[t] = L;
                level[L] = t;
                scale[L] = 1.0 / sqrt(Wt[t]);
                L++;
            }
        }
    }
    HDFE_TRACE("hc3 open: G=%d K=%d levels=%d columns=%d batch=%d", (int)S->G, (int)K, (int)nl,
               (int)L, (int)nb);
    if (ctools_cancel_requested())
    {
        rc = 1;
        goto done;
    }

    /* the two effects' system of these weights, for every solve of the call */
    {
        const ST_int widest = K > nb ? K : nb;
        if ((rc = hc2_setup(&X, &S2, &T->sub, widest, HDFE_COEF_AUTO, 1)))
            goto done;
    }

    /* 1. the indicators off B and F, and their sums */
    ST_double *E = NULL;
    if (L > 0)
    {
        E = (ST_double *)hdfe_coef_buf_get(
            &T->buf[HC3_BUF_BATCH],
            (size_t)(L < nb ? L : nb) * (size_t)N * sizeof(ST_double));
        if (!E)
        {
            rc = 920;
            goto done;
        }
        for (ST_int u0 = 0, cnt = 0; u0 < L; u0 += cnt)
        {
            /* the first few on their own: they tell how B and F iterate */
            cnt = L - u0 < nb ? L - u0 : nb;
            if (!u0 && cnt > HC3_PROBE)
                cnt = HC3_PROBE;
            hc3_indicators(&R, column, u0, cnt, E);
            const HDFE_SolveResult part = hc2_solve(&X, &S2d, E, N, cnt);
            HDFE_TRACE("hc3 indicators %d..%d: %d iterations, status %d", (int)u0,
                       (int)(u0 + cnt - 1), (int)part.iterations, (int)part.status);
            if (!part.status && !u0 &&
                (part.iterations <= HC3_EASY ||
                 (!X.lap &&
                  (double)L > (double)HC3_LEVELS_PER_ITERATION * (double)part.iterations)))
            {
                /* the same weights give the same iterations: once is enough */
                if (plan && plan->weights_id)
                {
                    T->left_id = plan->weights_id;
                    T->left_w = S->weights;
                    T->left_tol = S2d.tolerance;
                }
                unfinished = 1;
                goto done;
            }
            if (part.status == 430)
            {
                unfinished = 1;
                goto done;
            }
            if (part.status)
            {
                rc = part.status;
                goto done;
            }
            if (part.iterations > iterations)
                iterations = part.iterations;
            hc3_sums(&R, E, cnt, data, K, sums, A + (size_t)u0 * nlz, c0 + (size_t)u0 * Kz,
                     d2 + u0);
            if (ctools_cancel_requested())
            {
                rc = 1;
                goto done;
            }
        }
    }

    /* the columns' weighted sums of squares as they came */
    hc3_sums(&R, data, K, NULL, 0, sums, NULL, NULL, s0);

    /* 2. G in units of its levels' weights, and its factor */
    for (ST_int u = 0; u < L; u++)
    {
        for (ST_int m = 0; m < u; m++)
        {
            const ST_double sym =
                0.5 * (A[(size_t)u * nlz + level[m]] + A[(size_t)m * nlz + level[u]]) * scale[u] *
                scale[m];
            Gs[(size_t)u * L + m] = sym;
            Gs[(size_t)m * L + u] = sym;
        }
        Gs[(size_t)u * L + u] = d2[u] * scale[u] * scale[u];
    }
    ST_double weakest = 1.0, dropped = 0.0;
    const ST_int rank = hc3_factor(Gs, L, HC3_PIVOT * S2d.tolerance, F, order, &weakest, &dropped);
    HDFE_TRACE("hc3 factor: %d of %d columns, weakest pivot %.3e, first held %.3e", (int)rank,
               (int)L, weakest, dropped);

    work.R = &R;
    work.X = &X;
    work.S2 = &S2;
    work.N = N;
    work.nl = nl;
    work.L = L;
    work.rank = rank;
    work.level = level;
    work.order = order;
    work.scale = scale;
    work.F = F;
    work.sums = sums;
    work.y = y;
    work.z = z;
    work.v = v;

    /* 2b. The levels the factor did not take. One whose own indicator B
     * and F leave nothing of is held. Any other is in doubt: its pivot is
     * the small difference of sums that are known to the indicators'
     * tolerance, and says nothing below that. Its indicator less the
     * combination of the levels taken that the factor gives is therefore
     * projected in its own right, as a column is in steps 3 and 4. What is
     * left of it is a vector off B, F and those levels whose squared norm
     * is the pivot, with an error of second order: the level is held when
     * that is no more than HC3_NULL of its weight, and kept through that
     * vector otherwise. */
    if (rank < L)
    {
        /* those whose own indicator leaves something, in the levels' order */
        ST_int nd = 0;
        for (ST_int t = 0; t < nl; t++)
            columnq[t] = -1;
        for (ST_int j = rank; j < L; j++)
        {
            const ST_int u = order[j];
            if (d2[u] * scale[u] * scale[u] > HC3_NULL)
                columnq[level[u]] = 0;
        }
        for (ST_int u = 0; u < L; u++)
        {
            if (columnq[level[u]] == 0)
            {
                columnq[level[u]] = nd;
                doubt[nd++] = u;
            }
        }
        HDFE_TRACE("hc3 doubt: %d levels not taken, %d projected again", (int)(L - rank), (int)nd);
        const ST_int cap = nd < nb ? nd : nb;
        if (nd > 0)
        {
            const size_t cz = (size_t)cap, wide = (size_t)(K > cap ? K : cap);
            ST_double *own = (ST_double *)hdfe_coef_buf_get(
                &T->buf[HC3_BUF_DOUBT],
                (4 * cz * nlz + 2 * cz * cz + cz * wide + 8 * cz) * sizeof(ST_double));
            ST_double *Q = own ? (ST_double *)hdfe_coef_buf_get(&T->buf[HC3_BUF_OWN],
                                                                cz * (size_t)N * sizeof(ST_double))
                               : NULL;
            if (!own || !Q)
            {
                rc = 920;
                goto done;
            }
            ST_double *glq = own, *clq = glq + cz * nlz, *Hb = clq + cz * nlz, *Hq = Hb + cz * nlz;
            ST_double *Gq = Hq + cz * nlz, *Fq = Gq + cz * cz, *pq = Fq + cz * cz;
            ST_double *scaleq = pq + cz * wide, *sq = scaleq + cz, *yq = sq + cz, *zq = yq + cz;
            ST_double *vq = zq + cz, *potq = vq + cz, *s0q = potq + cz, *leftq = s0q + cz;
            const ST_double tolq = S2d.tolerance, tolq2 = tolq * tolq;
            ST_int nq = 0;
            for (ST_int i0 = 0, cnt = 0; i0 < nd; i0 += cnt)
            {
                unsigned char open[HDFE_COEF_KMAX];
                cnt = nd - i0 < cap ? nd - i0 : cap;
                hc3_indicators(&R, columnq, i0, cnt, E);
                memset(glq, 0, (size_t)cnt * nlz * sizeof(ST_double));
                memset(Hb, 0, (size_t)cnt * nlz * sizeof(ST_double));
                for (ST_int i = 0; i < cnt; i++)
                {
                    const ST_int u = doubt[i0 + i];
                    for (ST_int m = 0; m < L; m++)
                        y[m] = 0.5 *
                               (A[(size_t)u * nlz + level[m]] + A[(size_t)m * nlz + level[u]]) *
                               scale[m];
                    (void)hc3_solve(F, L, rank, order, y, z, v);
                    for (ST_int m = 0; m < L; m++)
                        glq[(size_t)i * nlz + level[m]] = v[m] * scale[m];
                    s0q[i] = Wt[level[u]];
                }
                ST_int its = 0;
                const ST_retcode went = hc3_columns(&work, E, cnt, glq, clq, potq, s0q, tolq, tolq2,
                                                    HC3_NULL, Hb, leftq, open, &its);
                if (went == 430)
                {
                    unfinished = 1;
                    goto done;
                }
                if (went)
                {
                    rc = went;
                    goto done;
                }
                if (its > iterations)
                    iterations = its;
                for (ST_int i = 0; i < cnt; i++)
                {
                    const ST_int u = doubt[i0 + i];
                    HDFE_TRACE("hc3 doubt: level %d keeps %.3e of its weight%s", (int)level[u],
                               leftq[i] / s0q[i], open[i] ? " (not settled)" : "");
                    if (leftq[i] <= HC3_NULL * s0q[i])
                        continue;
                    /* neither null nor known: not this path's to report */
                    if (open[i] || nq == cap)
                    {
                        unfinished = 1;
                        goto done;
                    }
                    memcpy(Q + (size_t)nq * (size_t)N, E + (size_t)i * (size_t)N,
                           (size_t)N * sizeof(ST_double));
                    memcpy(Hq + (size_t)nq * nlz, Hb + (size_t)i * nlz, nlz * sizeof(ST_double));
                    levelq[nq] = level[u];
                    scaleq[nq] = scale[u];
                    nq++;
                }
            }
            if (nq > 0)
            {
                /* their own system, from the vectors themselves */
                hc3_sums(&R, Q, nq, Q, nq, sums, NULL, pq, sq);
                for (ST_int u = 0; u < nq; u++)
                {
                    for (ST_int m = 0; m < u; m++)
                    {
                        const ST_double sym = 0.5 *
                                              (pq[(size_t)u * nq + m] + pq[(size_t)m * nq + u]) *
                                              scaleq[u] * scaleq[m];
                        Gq[(size_t)u * nq + m] = sym;
                        Gq[(size_t)m * nq + u] = sym;
                    }
                    Gq[(size_t)u * nq + u] = sq[u] * scaleq[u] * scaleq[u];
                }
                ST_double weakq = 1.0, dropq = 0.0;
                work.rankq = hc3_factor(Gq, nq, HC3_NULL, Fq, orderq, &weakq, &dropq);
                HDFE_TRACE("hc3 doubt: %d of %d kept, weakest pivot %.3e, first held %.3e",
                           (int)work.rankq, (int)nq, weakq, dropq);
                work.nq = nq;
                work.Q = Q;
                work.Hq = Hq;
                work.Fq = Fq;
                work.scaleq = scaleq;
                work.levelq = levelq;
                work.orderq = orderq;
                work.pq = pq;
                work.sq = sq;
                work.yq = yq;
                work.zq = zq;
                work.vq = vq;
            }
            if (ctools_cancel_requested())
            {
                rc = 1;
                goto done;
            }
        }
    }

    /* 3. the columns less D g, off B and F; 4. what D still explains of
     * the result, and again while that is above the rule */
    memset(gl, 0, Kz * nlz * sizeof(ST_double));
    for (ST_int k = 0; k < K; k++)
    {
        for (ST_int u = 0; u < L; u++)
            y[u] = c0[(size_t)u * Kz + k] * scale[u];
        (void)hc3_solve(F, L, rank, order, y, z, v);
        for (ST_int u = 0; u < L; u++)
            gl[(size_t)k * nlz + level[u]] = v[u] * scale[u];
    }
    if (work.nq)
    {
        /* the levels kept through their own vectors, from the columns as
         * they came */
        hc3_sums(&R, work.Q, work.nq, data, K, sums, NULL, work.pq, work.sq);
        for (ST_int k = 0; k < K; k++)
            (void)hc3_own(&work, work.pq + k, K, gl + (size_t)k * nlz);
        if (ctools_cancel_requested())
        {
            rc = 1;
            goto done;
        }
    }
    {
        ST_int total = 0;
        const ST_retcode went = hc3_columns(&work, data, K, gl, cl, pot, s0, S2.tolerance, tol2,
                                            0.0, NULL, NULL, NULL, &total);
        if (went == 430)
        {
            unfinished = 1;
            goto done;
        }
        if (went)
        {
            rc = went;
            goto done;
        }
        if (total > iterations)
            iterations = total;
    }
    result.converged = 1;
    result.iterations = iterations;
    T->taken = rank;
    T->own = work.rankq;
    T->held = L - rank - work.rankq;

done:
    hc2_context_free(&X);
    if (T == &once)
        hc3_kept_clear(&once);
    if (rc)
        return (HDFE_SolveResult){rc, 0, 0};
    if (unfinished)
    {
        HDFE_TRACE("hc3 unfinished: left to the rows");
        *declined = 1;
        return (HDFE_SolveResult){0, 0, 0};
    }
    return result;
}

/* ========================================================================
 * Entry point
 * ======================================================================== */

/* The factors are ones this module solves for */
static int hdfe_coef_factors_apply(const HDFE_State *S)
{
    if (!S || !S->factors || S->G < 2 || S->G > HDFE_COEF_MAX_EFFECTS || S->N < 1)
        return 0;
    for (ST_int g = 0; g < S->G; g++)
    {
        const FE_Factor *f = &S->factors[g];
        if (f->slope || !f->levels || f->num_levels < 1)
            return 0;
    }
    return 1;
}

/* Positive weights from lightest to heaviest span a range the module takes */
static int hdfe_coef_span_ok(ST_double lightest, ST_double heaviest)
{
    return !(heaviest > 0.0 && !(lightest * HDFE_COEF_WEIGHT_SPAN >= heaviest));
}

static int hdfe_coef_weights_apply(const HDFE_State *S)
{
    /* Positive weights that span more than HDFE_COEF_WEIGHT_SPAN: a level
     * tied to the others only through the lightest rows has a pivot near
     * rounding, the solve holds it at zero, and those rows' residuals are
     * then wrong while the solve reports success. The iteration on the rows
     * handles that case (it solves it or reports a breakdown). */
    if (S->has_weights && S->weights)
    {
        /* min and max are exact in any order: rows in parallel */
        const ST_double *RESTRICT wts = S->weights;
        const ST_int N = S->N;
        ST_double lightest = INFINITY, heaviest = 0.0;
#pragma omp parallel for schedule(static) reduction(min : lightest) reduction(max : heaviest)  \
    if (N > HDFE_COEF_PARALLEL_MIN && omp_get_level() == 0)
        for (ST_int i = 0; i < N; i++)
        {
            const ST_double w = wts[i];
            if (w > 0.0)
            {
                if (w < lightest)
                    lightest = w;
                if (w > heaviest)
                    heaviest = w;
            }
        }
        if (!hdfe_coef_span_ok(lightest, heaviest))
            return 0;
    }
    return 1;
}

int hdfe_coef_applies(const HDFE_State *S)
{
    return hdfe_coef_factors_apply(S) && hdfe_coef_weights_apply(S);
}

/* S passed hdfe_coef_applies(), or has two effects, weights and wide set (the
 * path for weights of any range); plan may be NULL */
static HDFE_SolveResult hdfe_coef_solve(const HDFE_State *S, hdfe_coef_plan *plan,
                                        ST_double *data, ST_int N, ST_int K,
                                        hdfe_coef_method method, int wide)
{
    if (!data || N != S->N || K < 1 || S->maxiter < 1 || !isfinite(S->tolerance) ||
        S->tolerance <= 0)
        return (HDFE_SolveResult){198, 0, 0};
    if (S->G == 2 && method == HDFE_COEF_DENSE && S->factors[0].num_levels > 46340 &&
        S->factors[1].num_levels > 46340)
        return (HDFE_SolveResult){198, 0, 0};
    if (plan)
    {
        /* other factors than the ones the kept structure describes: start over */
        int same = plan->kept != NULL && plan->N == S->N && plan->G == (int)S->G;
        for (ST_int g = 0; same && g < S->G; g++)
            same = plan->levels[g] == S->factors[g].levels &&
                   plan->nlev[g] == S->factors[g].num_levels;
        if (!same)
            hdfe_coef_plan_bind(plan, S, NULL, NULL);
    }
    if (S->G > 2)
        return hdfe_coef_multi_partial_out(S, plan, data, N, K, method);
    return hc2_partial_out(S, plan, data, N, K, method, wide);
}

HDFE_SolveResult hdfe_coef_partial_out(const HDFE_State *S, ST_double *data, ST_int N, ST_int K,
                                       hdfe_coef_method method)
{
    if (!hdfe_coef_applies(S))
        return (HDFE_SolveResult){198, 0, 0};
    return hdfe_coef_solve(S, NULL, data, N, K, method, 0);
}

/* hdfe_coef_weights_apply() for a state whose factors apply, from what the
 * plan (may be NULL) knows of the weights' range when it knows it */
static int hdfe_coef_plan_weights_apply(const HDFE_State *S, hdfe_coef_plan *plan)
{
    if (plan && plan->weights_id && plan->range_id == plan->weights_id &&
        plan->range_w == S->weights && S->has_weights)
        return plan->range_ok;
    const int applies = hdfe_coef_weights_apply(S);
    if (plan && plan->weights_id && S->has_weights && S->weights)
    {
        plan->range_id = plan->weights_id;
        plan->range_w = S->weights;
        plan->range_ok = applies;
    }
    return applies;
}

HDFE_SolveResult hdfe_coef_partial_out_plan(const HDFE_State *S, hdfe_coef_plan *plan,
                                            ST_double *data, ST_int N, ST_int K,
                                            hdfe_coef_method method, int *declined)
{
    *declined = 0;
    if (!(hdfe_coef_factors_apply(S) && hdfe_coef_plan_weights_apply(S, plan)))
    {
        *declined = 1;
        return (HDFE_SolveResult){0, 0, 0};
    }
    /* the kept structure is the weighted one */
    return hdfe_coef_solve(S, S->weights ? plan : NULL, data, N, K, method, 0);
}

hdfe_coef_wide_route hdfe_coef_wide_route_levels(const HDFE_State *S, hdfe_coef_plan *plan,
                                                 ST_int levels)
{
    if (!hdfe_coef_factors_apply(S))
        return HDFE_COEF_WIDE_ROWS;
    if (S->G == 2 || hdfe_coef_plan_weights_apply(S, plan))
        return HDFE_COEF_WIDE_SOLVED;
    if (!hc3_applies(S, levels) || hc3_known_left(S, plan))
        return HDFE_COEF_WIDE_ROWS;
    return HDFE_COEF_WIDE_COMPOSED;
}

hdfe_coef_wide_route hdfe_coef_wide_route_of(const HDFE_State *S, hdfe_coef_plan *plan)
{
    return hdfe_coef_wide_route_levels(S, plan, HC3_MAX_LEVELS);
}

int hdfe_coef_applies_wide(const HDFE_State *S)
{
    return hdfe_coef_wide_route_of(S, NULL) != HDFE_COEF_WIDE_ROWS;
}

HDFE_SolveResult hdfe_coef_partial_out_wide(const HDFE_State *S, hdfe_coef_plan *plan,
                                            ST_double *data, ST_int N, ST_int K, int *declined)
{
    return hdfe_coef_partial_out_wide_levels(S, plan, data, N, K, HC3_MAX_LEVELS, declined);
}

HDFE_SolveResult hdfe_coef_partial_out_wide_levels(const HDFE_State *S, hdfe_coef_plan *plan,
                                                   ST_double *data, ST_int N, ST_int K,
                                                   ST_int levels, int *declined)
{
    *declined = 0;
    if (!hdfe_coef_factors_apply(S))
    {
        *declined = 1;
        return (HDFE_SolveResult){0, 0, 0};
    }
    /* weights the module takes anyway: the same call, the same bits */
    if (hdfe_coef_plan_weights_apply(S, plan))
        return hdfe_coef_solve(S, S->weights ? plan : NULL, data, N, K, HDFE_COEF_AUTO, 0);
    if (S->G != 2)
    {
        if (hc3_applies(S, levels))
            return hc3_partial_out(S, plan, data, N, K, declined);
        *declined = 1;
        return (HDFE_SolveResult){0, 0, 0};
    }
    return hdfe_coef_solve(S, plan, data, N, K, HDFE_COEF_AUTO, 1);
}

/* ========================================================================
 * A projection prepared ahead of its columns
 * ======================================================================== */

struct hdfe_coef_prepared
{
    int G;
    ST_int N, K;
    hc2_context two; /* two effects */
    void *multi;     /* three or more: hdfe_coef_multi_prepare()'s */
};

hdfe_coef_prepared *hdfe_coef_prepare(const HDFE_State *S, ST_int K, hdfe_coef_method method)
{
    /* as hdfe_coef_partial_out() and hdfe_coef_solve() refuse */
    if (!hdfe_coef_applies(S) || K < 1 || S->maxiter < 1 || !isfinite(S->tolerance) ||
        S->tolerance <= 0)
        return NULL;
    if (S->G == 2 && method == HDFE_COEF_DENSE && S->factors[0].num_levels > 46340 &&
        S->factors[1].num_levels > 46340)
        return NULL;
    hdfe_coef_prepared *P = (hdfe_coef_prepared *)calloc(1, sizeof(*P));
    if (!P)
        return NULL;
    P->G = (int)S->G;
    P->N = S->N;
    P->K = K;
    ST_retcode rc = 0;
    if (S->G > 2)
        P->multi = hdfe_coef_multi_prepare(S, K, method, &rc);
    else
        rc = hc2_setup(&P->two, S, NULL, K, method, 0);
    if (rc)
    {
        hdfe_coef_prepared_free(P);
        return NULL;
    }
    return P;
}

HDFE_SolveResult hdfe_coef_partial_out_prepared(const HDFE_State *S, hdfe_coef_prepared *prepared,
                                                ST_double *data, ST_int N, ST_int K)
{
    if (!prepared || !S || !data || N != S->N || N != prepared->N || K != prepared->K ||
        (int)S->G != prepared->G)
        return (HDFE_SolveResult){198, 0, 0};
    if (prepared->G > 2)
        return hdfe_coef_multi_solve(prepared->multi, S, data, N, K);
    return hc2_solve(&prepared->two, S, data, N, K);
}

void hdfe_coef_prepared_free(hdfe_coef_prepared *prepared)
{
    if (!prepared)
        return;
    /* a context that was never set up is all zeros, and frees nothing */
    hc2_context_free(&prepared->two);
    hdfe_coef_multi_free(prepared->multi);
    free(prepared);
}

hdfe_coef_plan *hdfe_coef_plan_create(void)
{
    return (hdfe_coef_plan *)calloc(1, sizeof(hdfe_coef_plan));
}

void hdfe_coef_plan_bind(hdfe_coef_plan *plan, const HDFE_State *S, void *kept,
                         void (*kept_free)(void *kept))
{
    if (plan->kept && plan->kept != kept && plan->kept_free)
        plan->kept_free(plan->kept);
    const unsigned long long weights_id = plan->weights_id, range_id = plan->range_id;
    const ST_double *range_w = plan->range_w;
    const int range_ok = plan->range_ok;
    void *wide = plan->wide;
    void (*wide_free)(void *) = plan->wide_free;
    memset(plan, 0, sizeof(*plan));
    plan->weights_id = weights_id;
    plan->range_id = range_id;
    plan->range_w = range_w;
    plan->range_ok = range_ok;
    plan->wide = wide;
    plan->wide_free = wide_free;
    plan->kept = kept;
    plan->kept_free = kept_free;
    if (!kept)
        return;
    plan->N = S->N;
    plan->G = (int)S->G;
    for (ST_int g = 0; g < S->G && g < HDFE_COEF_MAX_EFFECTS; g++)
    {
        plan->levels[g] = S->factors[g].levels;
        plan->nlev[g] = S->factors[g].num_levels;
    }
}

void hdfe_coef_plan_weights_id(hdfe_coef_plan *plan, unsigned long long id)
{
    if (plan)
        plan->weights_id = id;
}

void hdfe_coef_plan_weights_range(hdfe_coef_plan *plan, const ST_double *w, unsigned long long id,
                                  ST_double lightest, ST_double heaviest)
{
    if (!plan || !id || !w)
        return;
    plan->range_id = id;
    plan->range_w = w;
    plan->range_ok = hdfe_coef_span_ok(lightest, heaviest);
}

void hdfe_coef_plan_free(hdfe_coef_plan *plan)
{
    if (!plan)
        return;
    if (plan->kept && plan->kept_free)
        plan->kept_free(plan->kept);
    if (plan->wide && plan->wide_free)
        plan->wide_free(plan->wide);
    free(plan);
}

#include "hdfe_coef_slope.inc"
