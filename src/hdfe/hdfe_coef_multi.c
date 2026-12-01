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
 * When the kept effects have few levels in total, S is assembled and
 * factored. Otherwise conjugate gradients solve for all columns in one
 * sweep, preconditioned by the diagonal of S, as for two effects
 * (hdfe_coef.c). The diagonal discounts what B absorbs of every level; the
 * level counts, or the cross-tabulations of the kept effects, do not, and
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
 * chunk order. An effect with many levels (HCM_BIN_LEVELS) would make those
 * copies large: every addition then misses the cache and the copies have
 * to be cleared and added up at every sweep. Its terms are written instead
 * to bins, one per block of 2^HCM_BIN_SHIFT consecutive levels and chunk,
 * in the order of the rows; each block is then added up by one thread from
 * its bins in chunk order (propagation blocking), the additions within the
 * cache. Where every term lands is fixed by the levels, so the plan of the
 * bins is made once and the sums do not depend on the thread count.
 */

#include "hdfe_coef_internal.h"

/* As HDFE_COEF_DENSE_MAX and HDFE_COEF_DENSE_SWEEPS in hdfe_coef.c */
#define HDFE_COEF_MULTI_DENSE_MAX 1000
#define HDFE_COEF_MULTI_DENSE_SWEEPS 20.0
/* Rows of a level of B whose sums of coefficients are kept between the two
 * loops of the sweep rather than gathered twice */
#define HDFE_COEF_MULTI_ROWBUF 64
#define HDFE_COEF_MULTI_CHUNKS 32
#define HDFE_COEF_MULTI_CHUNK_ROWS 16384
/* Kept effects with at least this many levels go to bins */
#ifndef HCM_BIN_LEVELS
#define HCM_BIN_LEVELS ((ST_int)1 << 17)
#endif
/* Levels per block of a binned effect: 2^13 levels of 16 columns are a
 * megabyte, within the second-level cache */
#define HCM_BIN_SHIFT 13
/* The bins of a batch of columns may take this much memory, or as much as
 * eight bytes per row and column for four columns when that is more; more
 * columns run in further batches */
#define HCM_BIN_BYTES ((size_t)1 << 30)
/* The effects that are not binned have at most this many levels in all;
 * beyond it the largest of them are binned as well (a chunk's private sums
 * of 2^18 levels and three columns are 6 MB, about what one core's share of
 * the last-level cache holds) */
#define HCM_SMALL_LEVELS ((ST_int)1 << 18)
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
    ST_int *act;
    int nch;
    ST_int *ch_act;
    const ST_int *order; /* N: the row at each grouped position, NULL: grouped */
    ST_int *order_own;
    ST_double *minv; /* m: 1 / the diagonal of S, 0 where S has none */
    /* The sweep's layout (hcm_bins_build): binned effects, and the private
     * sums of the others, effect h's from soff[h] on (msmall in all) */
    int bins_ready;
    int nbig;
    int big[HDFE_COEF_MAX_EFFECTS];  /* binned effect of each kept one, -1: none */
    int bigh[HDFE_COEF_MAX_EFFECTS]; /* kept effect of each binned one */
    ST_int soff[HDFE_COEF_MAX_EFFECTS];
    ST_int msmall;
    ST_int nblk[HDFE_COEF_MAX_EFFECTS];  /* blocks of each binned effect */
    ST_int *seg[HDFE_COEF_MAX_EFFECTS];  /* nblk * nch + 1: bins, block-major */
    uint16_t *lvl[HDFE_COEF_MAX_EFFECTS]; /* nnz_act: level within its block, by bin */
    ST_int ncur;                          /* sum of nblk: cursors per chunk */
    ST_int curoff[HDFE_COEF_MAX_EFFECTS]; /* first cursor of each binned effect */
    int ench;                             /* chunks of the sweep */
    ST_int *ch_eng;                       /* ench + 1, over act */
    ST_int maxrows;                       /* rows of the largest level of B */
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
    ST_retcode rc = hdfe_coef_group_move(N, D->lvB, D->nB, NULL, 0, F, &M->rowptr, &sorted, NULL);
    if (rc)
        return rc;
    D->sorted = sorted;
    for (int h = 0; h < nk; h++)
    {
        M->gk_own[h] = F->idst[h];
        M->gk[h] = sorted ? D->lvk[h] : M->gk_own[h];
    }
    int bad = 0;
#pragma omp parallel for schedule(static) reduction(| : bad) if (par)
    for (ST_int i = 0; i < N; i++)
    {
        for (int h = 0; h < nk; h++)
        {
            const ST_int l = D->lvk[h][i];
            if (l < 1 || l > M->nlev[h])
                bad |= 1;
        }
    }
    if (bad)
    {
        free(F->ddst);
        free(F->order);
        F->ddst = NULL;
        F->order = NULL;
        return 198;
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
    ST_int nact = 0, nnz_act = 0;
    for (ST_int f = 0; f < nB; f++)
    {
        const ST_int rows = rowptr[f + 1] - rowptr[f];
        if (rows >= 2)
        {
            M->act[nact++] = f;
            nnz_act += rows;
        }
    }
    M->nact = nact;
    M->nnz_act = nnz_act;
    int nch = nnz_act / HDFE_COEF_MULTI_CHUNK_ROWS;
    if (nch > HDFE_COEF_MULTI_CHUNKS)
        nch = HDFE_COEF_MULTI_CHUNKS;
    if (nch < 1)
        nch = 1;
    while (nch > 1 && (long long)m * nch * 2 > (long long)nnz_act * nk)
        nch /= 2;
    M->nch = nch;
    M->ch_act = hdfe_coef_chunks(rowptr, M->act, nact, nch);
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
    int K;                                  /* columns of this sweep */
    ST_double *buf;                         /* ench * (msmall * width + PAD) */
    ST_double *bins[HDFE_COEF_MAX_EFFECTS]; /* nnz_act * width each */
    ST_int *cur;                            /* ench * ncur */
    hcm_pair *pairs;                        /* ench * maxrows when maxrows > HCM_DISTINCT_SCAN */
    ST_double *du;                          /* ench * hcm_du_stride() */
    size_t stride;                          /* of buf, per chunk */
} hcm_sweep;

static size_t hcm_du_stride(const hcm_system *M)
{
    const size_t rows = (size_t)M->maxrows > HCM_DISTINCT_SCAN ? (size_t)M->maxrows
                                                                : (size_t)HCM_DISTINCT_SCAN;
    return 2 * rows + HDFE_COEF_PAD;
}

/* Which kept effects are binned, the chunks of the sweep, and the plan of
 * the bins: the bin of every row's term (block by block, chunks in order
 * within a block, rows in order within a chunk) and its level within the
 * block. It depends on the levels alone and is made once, by the first
 * projection that iterates. */
static ST_retcode hcm_bins_build(hcm_system *M)
{
    if (M->bins_ready)
        return 0;
    const int nk = M->nk;
    const ST_int *rowptr = M->rowptr;
    const ST_int nnz = M->nnz_act;
    int nch = nnz / HDFE_COEF_MULTI_CHUNK_ROWS;
    if (nch > HDFE_COEF_MULTI_CHUNKS)
        nch = HDFE_COEF_MULTI_CHUNKS;
    if (nch < 1)
        nch = 1;
    /* Binned: the effects with HCM_BIN_LEVELS levels or more and then, the
     * largest first, as many others as bring the rest within
     * HCM_SMALL_LEVELS */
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
        if (M->nlev[pick] < HCM_BIN_LEVELS && msmall <= HCM_SMALL_LEVELS)
            break;
        M->big[pick] = M->nbig;
        M->bigh[M->nbig++] = pick;
        msmall -= M->nlev[pick];
    }
    while (nch > 1 && (long long)msmall * nch * 2 > (long long)nnz * nk)
        nch /= 2;
    M->ench = nch;
    M->msmall = msmall;
    for (int h = 0, at = 0; h < nk; h++)
    {
        M->soff[h] = at;
        if (M->big[h] < 0)
            at += M->nlev[h];
    }
    M->ch_eng = hdfe_coef_chunks(rowptr, M->act, M->nact, nch);
    if (!M->ch_eng)
        return 920;
    ST_int maxrows = 0;
    for (ST_int a = 0; a < M->nact; a++)
    {
        const ST_int r = rowptr[M->act[a] + 1] - rowptr[M->act[a]];
        if (r > maxrows)
            maxrows = r;
    }
    M->maxrows = maxrows;
    ST_int ncur = 0;
    for (int x = 0; x < M->nbig; x++)
    {
        const int h = M->bigh[x];
        M->nblk[x] = (M->nlev[h] + ((ST_int)1 << HCM_BIN_SHIFT) - 1) >> HCM_BIN_SHIFT;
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
        const ST_int mask = ((ST_int)1 << HCM_BIN_SHIFT) - 1;
        ST_int *count = (ST_int *)calloc((size_t)nch * ncur + HDFE_COEF_PAD, sizeof(ST_int));
        if (!count)
            return 920;
        /* the rows of every chunk in each block */
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
        for (int c = 0; c < nch; c++)
        {
            ST_int *RESTRICT mine = count + (size_t)c * ncur;
            for (int x = 0; x < M->nbig; x++)
            {
                const ST_int *RESTRICT gk = M->gk[M->bigh[x]];
                ST_int *RESTRICT cx = mine + M->curoff[x];
                for (ST_int a = M->ch_eng[c]; a < M->ch_eng[c + 1]; a++)
                {
                    const ST_int f = M->act[a];
                    for (ST_int e = rowptr[f]; e < rowptr[f + 1]; e++)
                        cx[(gk[e] - 1) >> HCM_BIN_SHIFT]++;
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
                    run += count[(size_t)c * ncur + M->curoff[x] + b];
                }
            }
            M->seg[x][(size_t)M->nblk[x] * nch] = run;
        }
        /* every row's level within its block, at its place in the bins */
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
        for (int c = 0; c < nch; c++)
        {
            ST_int *RESTRICT cur = count + (size_t)c * ncur;
            for (int x = 0; x < M->nbig; x++)
            {
                const ST_int *RESTRICT gk = M->gk[M->bigh[x]];
                uint16_t *RESTRICT lv = M->lvl[x];
                ST_int *RESTRICT cx = cur + M->curoff[x];
                for (ST_int b = 0; b < M->nblk[x]; b++)
                    cx[b] = M->seg[x][(size_t)b * nch + c];
                for (ST_int a = M->ch_eng[c]; a < M->ch_eng[c + 1]; a++)
                {
                    const ST_int f = M->act[a];
                    for (ST_int e = rowptr[f]; e < rowptr[f + 1]; e++)
                    {
                        const ST_int l = gk[e] - 1;
                        lv[cx[l >> HCM_BIN_SHIFT]++] = (uint16_t)(l & mask);
                    }
                }
            }
        }
        free(count);
    }
    M->bins_ready = 1;
    return 0;
}

/* The scratch of the sweeps for batches of up to width columns, from the
 * buffers bufs: private sums, cursors, du, pairs, then the bins */
static ST_retcode hcm_sweep_open(hcm_sweep *W, const hcm_system *M, int width, hdfe_coef_buf *bufs)
{
    memset(W, 0, sizeof(*W));
    W->M = M;
    if (width < 2)
        width = 2; /* the diagonal's two values */
    const int nch = M->ench;
    W->stride = (size_t)M->msmall * (size_t)width + HDFE_COEF_PAD;
    W->buf = (ST_double *)hdfe_coef_buf_get(&bufs[0], (size_t)nch * W->stride * sizeof(ST_double));
    W->cur = (ST_int *)hdfe_coef_buf_get(&bufs[1], ((size_t)nch * (size_t)M->ncur + 1) *
                                                       sizeof(ST_int));
    W->du = (ST_double *)hdfe_coef_buf_get(&bufs[2], (size_t)nch * hcm_du_stride(M) *
                                                         sizeof(ST_double));
    if (!W->buf || !W->cur || !W->du)
        return 920;
    if (M->maxrows > HCM_DISTINCT_SCAN)
    {
        W->pairs = (hcm_pair *)hdfe_coef_buf_get(&bufs[3], (size_t)nch * (size_t)M->maxrows *
                                                               sizeof(hcm_pair));
        if (!W->pairs)
            return 920;
    }
    for (int x = 0; x < M->nbig; x++)
    {
        W->bins[x] = (ST_double *)hdfe_coef_buf_get(
            &bufs[4 + x], (size_t)(M->nnz_act > 0 ? M->nnz_act : 1) * (size_t)width *
                              sizeof(ST_double));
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

/* A row's term t (K values) to the sums of its kept levels */
HDFE_COEF_KERNEL void hcm_emit(const hcm_system *M, ST_int e, const ST_double *RESTRICT t,
                               ST_double *RESTRICT sums, ST_double *const *bins,
                               ST_int *RESTRICT cur, const int nk, const int K)
{
    for (int h = 0; h < nk; h++)
    {
        const ST_int l = M->gk[h][e] - 1;
        const int x = M->big[h];
        if (x >= 0)
        {
            const ST_int pos = cur[M->curoff[x] + (l >> HCM_BIN_SHIFT)]++;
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
HDFE_COEF_KERNEL void hcm_block_sum(const hcm_system *M, int x, ST_int b,
                                    const ST_double *RESTRICT val, ST_double *RESTRICT q,
                                    const int K)
{
    const int h = M->bigh[x], nch = M->ench;
    const ST_int l0 = b << HCM_BIN_SHIFT;
    const ST_int left = M->nlev[h] - l0;
    const ST_int nl = left < ((ST_int)1 << HCM_BIN_SHIFT) ? left : ((ST_int)1 << HCM_BIN_SHIFT);
    ST_double *RESTRICT qb = q + (size_t)(M->D.off[h] + l0) * K;
    memset(qb, 0, (size_t)nl * K * sizeof(ST_double));
    const uint16_t *RESTRICT lv = M->lvl[x];
    const ST_int s0 = M->seg[x][(size_t)b * nch], s1 = M->seg[x][(size_t)(b + 1) * nch];
    for (ST_int pos = s0; pos < s1; pos++)
    {
        ST_double *RESTRICT qj = qb + (size_t)lv[pos] * K;
        const ST_double *RESTRICT vv = val + (size_t)pos * K;
        for (int k = 0; k < K; k++)
            qj[k] += vv[k];
    }
}

/* q (m x K) = the sums of the terms a sweep wrote: binned effects block by
 * block, the others over the chunks' private sums in chunk order */
static void hcm_sweep_sums(const hcm_sweep *W, ST_double *q, int K, int par)
{
    const hcm_system *M = W->M;
    const int nch = M->ench;
    ST_int tasks = 0;
    for (int x = 0; x < M->nbig; x++)
        tasks += M->nblk[x];
#pragma omp parallel for schedule(dynamic, 1) if (par && tasks > 1)
    for (ST_int t = 0; t < tasks; t++)
    {
        int x = 0;
        ST_int b = t;
        while (b >= M->nblk[x])
            b -= M->nblk[x++];
        HDFE_COEF_K_DISPATCH(K, hcm_block_sum(M, x, b, W->bins[x], q, KK))
    }
    const ST_int ms = M->msmall;
    const ST_double *RESTRICT buf = W->buf;
    const size_t stride = W->stride;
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
    ST_int *RESTRICT cur = W->cur + (size_t)c * M->ncur;
    hcm_pair *RESTRICT pairs = W->pairs ? W->pairs + (size_t)c * M->maxrows : NULL;
    ST_double *RESTRICT du = W->du + (size_t)c * hcm_du_stride(M);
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
            const int x = M->big[h];
            if (x >= 0)
            {
                ST_double *RESTRICT bx = W->bins[x];
                ST_int *RESTRICT cx = cur + M->curoff[x];
                for (ST_int i = 0; i < r; i++)
                {
                    const ST_int pos = cx[(gk[i] - 1) >> HCM_BIN_SHIFT]++;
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
 * doubles of scratch. */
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
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
    for (int c = 0; c < nch; c++)
        hcm_diag_chunk(W, c);
    hcm_sweep_sums(W, dd, 2, par);
#pragma omp parallel for schedule(static) if (m > HDFE_COEF_PARALLEL_MIN)
    for (ST_int j = 0; j < m; j++)
    {
        const ST_double d = dd[2 * (size_t)j], u = dd[2 * (size_t)j + 1];
        M->minv[j] = (d > 1e-12 * u && d > 0.0) ? 1.0 / d : 0.0;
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
 * approximate Cholesky factor (hdfe_coef_lap.c). Each kept effect with
 * many levels gets that factor of its block, built from the same sampled
 * stars as for two effects, and the blocks are applied side by side (block
 * Jacobi); an effect with few levels (year, industry), or whose graph or
 * factor would be too large (an effect crossed at random fills in: its
 * factor would cost seconds and gain nothing over the diagonal), keeps the
 * diagonal. Exact dense factors of the
 * small effects' blocks took as many iterations and up to twice the time
 * (benchmarks/benchmark_hdfe_coef.c, worker-firm-year designs). A constant
 * over a connected component of one effect's graph is absorbed by B (every
 * level of B meets one component only), so the level the factor holds at
 * zero in each component costs the iteration nothing.
 * ======================================================================== */

enum
{
    HCM_BLOCK_DIAG = 0,
    HCM_BLOCK_LAP
};

/* Effects with at most this many levels keep the diagonal */
#ifndef HCM_BLOCK_MIN_LEVELS
#define HCM_BLOCK_MIN_LEVELS 2048
#endif
/* The automatic method iterates on the diagonal for HCM_PROBE_ITERATIONS
 * and then judges once, from each column's rate over its last steps
 * (hdfe_coef_pcg_problem.predict), whether it finishes within
 * HCM_PROBE_NEED more. If so, or if no factor fits the budget below, it goes
 * on to the end as the diagonal alone would (the same arithmetic, so the
 * same result); otherwise it goes on from there with the blocks. The rate
 * overstated what was left by up to 1.6 times (conjugate gradients speed
 * up), and escalating pays from some 40 iterations left, hence 60
 * (benchmarks/benchmark_hdfe_coef.c, worker-firm-year designs from 20 to 600
 * iterations). */
#ifndef HCM_PROBE_ITERATIONS
#define HCM_PROBE_ITERATIONS 20
#endif
#ifndef HCM_PROBE_NEED
#define HCM_PROBE_NEED 60
#endif
/* An effect whose sampled graph has more edges than this many per row of
 * the data keeps the diagonal without sampling them (effects crossed at
 * random have about one edge per row; poorly connected ones a tenth of
 * that) */
#define HCM_BLOCK_EDGES_PER_ROW 0.5
/* The budget of the factors. A factor's entries cost about 150-300 ns each
 * to make on one thread and a few ns each per solve, against about 0.25 ns
 * per row and effect for a sweep of the data with 16 threads; with blocks a
 * design takes about HCM_BLOCK_ITERATIONS more iterations. So escalating
 * when the diagonal is expected to need `need` more pays while the factors
 * hold at most HCM_BLOCK_ENTRY_RATE * (need - HCM_BLOCK_ITERATIONS) entries
 * per row and effect, HCM_BLOCK_ENTRIES_PER_ROW at most. An effect whose
 * merged graph has more edges than what is left of that gets no factor, and
 * one whose factor grows past twice it is given up: an effect crossed at
 * random fills in to several entries per edge and gains nothing over the
 * diagonal, while firms that rarely move, or move along a chain, end with
 * 1.2-1.8 entries per edge, a few hundredths per row, and save hundreds of
 * iterations. Fewer threads make sweeps dearer and the rule more cautious
 * than it need be. */
#define HCM_BLOCK_ITERATIONS 20
#define HCM_BLOCK_ENTRY_RATE 0.001
#define HCM_BLOCK_ENTRIES_PER_ROW 1.0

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
            return 920;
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

/* z = M^-1 r (m x K): every effect's block solved by itself */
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
        hdfe_lap_solve(P->lap[h], zh, K);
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
    HCM_BUF_SWEEP, /* hcm_sweep_open(): private sums, cursors, du, pairs, */
    HCM_BUF_BINS = HCM_BUF_SWEEP + 4, /* and the bins */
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
    hcm_blocks *blocks; /* the block preconditioner of the weights blocks_id */
    unsigned long long blocks_id;
} hcm_kept;

static void hcm_kept_free(void *kept)
{
    hcm_kept *T = (hcm_kept *)kept;
    if (!T)
        return;
    hcm_blocks_free(T->blocks);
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
    if (M->order && w)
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
    hcm_system_counts(M);
    T->values_id = id;
    T->values_w = w;
}

/* ========================================================================
 * S applied by a sweep over the rows, and the right-hand side
 * ======================================================================== */

/* The kept effects whose K columns of coefficients do not fit in a core's
 * cache (more than HCM_PREFETCH_BYTES): their entries for a row are fetched
 * HCM_PREFETCH rows ahead */
static int hcm_wide_effects(const hcm_system *M, int K, int *wide)
{
    int n = 0;
    for (int h = 0; h < M->nk; h++)
    {
        if ((size_t)M->nlev[h] * (size_t)K * sizeof(ST_double) > HCM_PREFETCH_BYTES)
            wide[n++] = h;
    }
    return n;
}

/* Row e's coefficients (p, NULL: none) and private sums of the wide effects:
 * a binned effect's terms go to its bins in order and need no fetch */
HDFE_COEF_KERNEL void hcm_prefetch(const hcm_system *M, ST_int e, const ST_double *p,
                                   const ST_double *sums, const int *wide, int nwide, int K)
{
    for (int x = 0; x < nwide; x++)
    {
        const int h = wide[x];
        const ST_int l = M->gk[h][e] - 1;
        if (p)
            HDFE_COEF_PREFETCH_READ(p + (size_t)(M->D.off[h] + l) * K);
        if (M->big[h] < 0)
            HCM_PREFETCH_WRITE(sums + (size_t)(M->soff[h] + l) * K);
    }
}

/* Chunk c's terms of S p: within each level f of B with two or more rows,
 * every row's sum v of its kept levels' coefficients less the weighted mean
 * of those sums, times the row's weight */
HDFE_COEF_KERNEL void hcm_apply_chunk(const hcm_sweep *W, int c, const ST_double *RESTRICT p,
                                      const int nk, const int K)
{
    const hcm_system *M = W->M;
    const ST_int *RESTRICT rowptr = M->rowptr;
    const ST_double *RESTRICT gw = M->gw, *RESTRICT invB = M->invB;
    const ST_int *off = M->D.off;
    ST_double *RESTRICT sums = W->buf + (size_t)c * W->stride;
    ST_int *RESTRICT cur = W->cur + (size_t)c * M->ncur;
    ST_double s[HDFE_COEF_KMAX], v[HDFE_COEF_KMAX];
    ST_double kept[HDFE_COEF_MULTI_ROWBUF * HDFE_COEF_KMAX];
    memset(sums, 0, (size_t)M->msmall * K * sizeof(ST_double));
    hcm_cursors(M, c, cur);
    const ST_int a0 = M->ch_eng[c], a1 = M->ch_eng[c + 1];
    const ST_int elast = a1 > a0 ? rowptr[M->act[a1 - 1] + 1] : 0;
    int wide[HDFE_COEF_MAX_EFFECTS];
    const int nwide = hcm_wide_effects(M, K, wide);
    for (ST_int a = a0; a < a1; a++)
    {
        const ST_int f = M->act[a];
        const ST_int e0 = rowptr[f], e1 = rowptr[f + 1];
        const int small = e1 - e0 <= HDFE_COEF_MULTI_ROWBUF;
        for (int k = 0; k < K; k++)
            s[k] = 0.0;
        for (ST_int e = e0; e < e1; e++)
        {
            const ST_double we = gw ? gw[e] : 1.0;
            if (e + HCM_PREFETCH < elast)
                hcm_prefetch(M, e + HCM_PREFETCH, p, sums, wide, nwide, K);
            const ST_double *p0 = p + (size_t)(off[0] + M->gk[0][e] - 1) * K;
            for (int k = 0; k < K; k++)
                v[k] = p0[k];
            for (int h = 1; h < nk; h++)
            {
                const ST_double *ph = p + (size_t)(off[h] + M->gk[h][e] - 1) * K;
                for (int k = 0; k < K; k++)
                    v[k] += ph[k];
            }
            for (int k = 0; k < K; k++)
                s[k] += we * v[k];
            if (small)
            {
                for (int k = 0; k < K; k++)
                    kept[(size_t)(e - e0) * K + k] = v[k];
            }
        }
        const ST_double ib = invB[f];
        for (int k = 0; k < K; k++)
            s[k] *= ib;
        for (ST_int e = e0; e < e1; e++)
        {
            const ST_double we = gw ? gw[e] : 1.0;
            if (small)
            {
                for (int k = 0; k < K; k++)
                    v[k] = kept[(size_t)(e - e0) * K + k];
            }
            else
            {
                const ST_double *p0 = p + (size_t)(off[0] + M->gk[0][e] - 1) * K;
                for (int k = 0; k < K; k++)
                    v[k] = p0[k];
                for (int h = 1; h < nk; h++)
                {
                    const ST_double *ph = p + (size_t)(off[h] + M->gk[h][e] - 1) * K;
                    for (int k = 0; k < K; k++)
                        v[k] += ph[k];
                }
            }
            for (int k = 0; k < K; k++)
                v[k] = we * (v[k] - s[k]);
            hcm_emit(M, e, v, sums, W->bins, cur, nk, K);
        }
    }
}

/* q = S p (both m x K) */
static void hcm_apply(void *ctx, const ST_double *p, ST_double *q)
{
    const hcm_sweep *W = (const hcm_sweep *)ctx;
    const hcm_system *M = W->M;
    const int K = W->K, nk = M->nk, nch = M->ench;
    const int par = (size_t)M->nnz_act * (size_t)K * (size_t)nk > HDFE_COEF_PARALLEL_MIN;
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
    for (int c = 0; c < nch; c++)
    {
        HDFE_COEF_K_DISPATCH(K, hcm_apply_chunk(W, c, p, nk, KK))
    }
    hcm_sweep_sums(W, q, K, par);
}

/* Chunk c's part of the right-hand side: the means a0 of the K columns X
 * (column-major, in the rows' own order) over each level of B with two or
 * more rows, the terms w (x - a0) of its rows, and their sums of squares:
 * ss[k] of w (x - a0)^2, ss[K + k] of w x^2. */
HDFE_COEF_KERNEL void hcm_rhs_chunk(const hcm_sweep *W, int c, const ST_double *RESTRICT X,
                                    ST_double *RESTRICT a0, ST_double *RESTRICT ss, const int nk,
                                    const int K)
{
    const hcm_system *M = W->M;
    const ST_int *RESTRICT rowptr = M->rowptr, *RESTRICT order = M->order;
    const ST_double *RESTRICT gw = M->gw, *RESTRICT invB = M->invB;
    const size_t N = (size_t)M->D.N;
    ST_double *RESTRICT sums = W->buf + (size_t)c * W->stride;
    ST_int *RESTRICT cur = W->cur + (size_t)c * M->ncur;
    ST_double s[HDFE_COEF_KMAX], t[HDFE_COEF_KMAX];
    ST_double kept[HDFE_COEF_MULTI_ROWBUF * HDFE_COEF_KMAX];
    memset(sums, 0, (size_t)M->msmall * K * sizeof(ST_double));
    for (int k = 0; k < 2 * K; k++)
        ss[k] = 0.0;
    hcm_cursors(M, c, cur);
    const ST_int ch0 = M->ch_eng[c], ch1 = M->ch_eng[c + 1];
    const ST_int elast = ch1 > ch0 ? rowptr[M->act[ch1 - 1] + 1] : 0;
    int wide[HDFE_COEF_MAX_EFFECTS];
    const int nwide = hcm_wide_effects(M, K, wide);
    for (ST_int a = ch0; a < ch1; a++)
    {
        const ST_int f = M->act[a];
        const ST_int e0 = rowptr[f], e1 = rowptr[f + 1];
        const int small = e1 - e0 <= HDFE_COEF_MULTI_ROWBUF;
        for (int k = 0; k < K; k++)
            s[k] = 0.0;
        for (ST_int e = e0; e < e1; e++)
        {
            const size_t i = order ? (size_t)order[e] : (size_t)e;
            const ST_double we = gw ? gw[e] : 1.0;
            if (e + HCM_PREFETCH < elast)
            {
                hcm_prefetch(M, e + HCM_PREFETCH, NULL, sums, wide, nwide, K);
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
                    kept[(size_t)(e - e0) * K + k] = x;
            }
        }
        ST_double *af = a0 + (size_t)f * K;
        const ST_double ib = invB[f];
        for (int k = 0; k < K; k++)
            af[k] = s[k] * ib;
        for (ST_int e = e0; e < e1; e++)
        {
            const size_t i = order ? (size_t)order[e] : (size_t)e;
            const ST_double we = gw ? gw[e] : 1.0;
            for (int k = 0; k < K; k++)
            {
                const ST_double x = small ? kept[(size_t)(e - e0) * K + k] : X[(size_t)k * N + i];
                const ST_double d = x - af[k];
                t[k] = we * d;
                ss[k] += t[k] * d;
                ss[K + k] += we * x * x;
            }
            hcm_emit(M, e, t, sums, W->bins, cur, nk, K);
        }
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
 * ones. part: (ench + single blocks) x 2K doubles of scratch. */
static void hcm_rhs(hcm_sweep *W, const ST_double *X, int K, ST_double *a0, ST_double *g,
                    ST_double *f0, ST_double *scale, ST_double *part)
{
    const hcm_system *M = W->M;
    const int nk = M->nk, nch = M->ench;
    const ST_int nB = M->D.nB;
    const ST_int nsb = (nB + HCM_SINGLE_BLOCK - 1) / HCM_SINGLE_BLOCK;
    const int par = (size_t)M->D.N * (size_t)K > HDFE_COEF_PARALLEL_MIN;
    W->K = K;
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
    for (int c = 0; c < nch; c++)
    {
        HDFE_COEF_K_DISPATCH(K, hcm_rhs_chunk(W, c, X, a0, part + (size_t)c * 2 * K, nk, KK))
    }
#pragma omp parallel for schedule(dynamic, 1) if (par && nsb > 1)
    for (ST_int b = 0; b < nsb; b++)
    {
        const ST_int f1 = nB - b * HCM_SINGLE_BLOCK > HCM_SINGLE_BLOCK ? (b + 1) * HCM_SINGLE_BLOCK
                                                                       : nB;
        HDFE_COEF_K_DISPATCH(K, hcm_rhs_single(M, b * HCM_SINGLE_BLOCK, f1, X, a0,
                                               part + ((size_t)nch + (size_t)b) * 2 * K, KK))
    }
    hcm_sweep_sums(W, g, K, par);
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
}

/* a[f] -= (sum over the rows of level f of w * the row's coefficients) / n_f */
HDFE_COEF_KERNEL void hcm_rows_eliminated(const hcm_system *M, ST_int f0, ST_int f1,
                                          const ST_double *RESTRICT beta, ST_double *RESTRICT a,
                                          const int nk, const int K)
{
    const ST_int *RESTRICT rowptr = M->rowptr;
    const ST_double *RESTRICT gw = M->gw;
    const ST_int *off = M->D.off;
    ST_double s[HDFE_COEF_KMAX];
    for (ST_int f = f0; f < f1; f++)
    {
        for (int k = 0; k < K; k++)
            s[k] = 0.0;
        for (ST_int e = rowptr[f]; e < rowptr[f + 1]; e++)
        {
            const ST_double we = gw ? gw[e] : 1.0;
            for (int h = 0; h < nk; h++)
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

static void hcm_eliminated(const hcm_system *M, int K, ST_double *a0, const ST_double *beta)
{
    const ST_int nB = M->D.nB;
    const int nk = M->nk;
    const ST_int nbB = (nB + 4095) / 4096;
#pragma omp parallel for schedule(dynamic,                                                         \
                                      4) if ((size_t)M->D.N * (size_t)K > HDFE_COEF_PARALLEL_MIN)
    for (ST_int blk = 0; blk < nbB; blk++)
    {
        const ST_int f0 = blk * 4096, f1 = nB - f0 > 4096 ? f0 + 4096 : nB;
        HDFE_COEF_K_DISPATCH(K, hcm_rows_eliminated(M, f0, f1, beta, a0, nk, KK))
    }
}

/* ========================================================================
 * Dense S
 * ======================================================================== */

/* One chunk of hcm_dense(): B (m x m, zeroed here) = lower triangle of S
 * over the active levels of B a0..a1-1. u: 2 m doubles, the first m zero;
 * list: 2 m integers; seen: m marks, zero. */
HDFE_COEF_KERNEL void hcm_dense_chunk_body(const hcm_system *M, ST_int a0, ST_int a1,
                                           ST_double *RESTRICT B, ST_double *RESTRICT u,
                                           ST_int *RESTRICT list, unsigned char *RESTRICT seen)
{
    const ST_int m = M->m;
    const int nk = M->nk;
    const size_t m2 = (size_t)m * (size_t)m;
    const ST_int *rowptr = M->rowptr, *off = M->D.off;
    const ST_double *gw = M->gw;
    ST_double *RESTRICT us = u + m;
    ST_int *RESTRICT order = list + m;
    memset(B, 0, m2 * sizeof(ST_double));
    for (ST_int a = a0; a < a1; a++)
    {
        const ST_int f = M->act[a];
        const ST_double ib = M->invB[f];
        /* the levels of each kept effect that this level of B meets, in the
         * order they turn up, and whether that order ascends */
        ST_int met[HDFE_COEF_MAX_EFFECTS] = {0};
        int ascends[HDFE_COEF_MAX_EFFECTS];
        for (int h = 0; h < nk; h++)
            ascends[h] = 1;
        for (ST_int e = rowptr[f]; e < rowptr[f + 1]; e++)
        {
            const ST_double we = gw ? gw[e] : 1.0;
            ST_int at[HDFE_COEF_MAX_EFFECTS];
            for (int h = 0; h < nk; h++)
            {
                const ST_int j = off[h] + M->gk[h][e] - 1;
                at[h] = j;
                if (!seen[j])
                {
                    ST_int *RESTRICT mine = list + off[h];
                    seen[j] = 1;
                    if (met[h] > 0 && j < mine[met[h] - 1])
                        ascends[h] = 0;
                    mine[met[h]++] = j;
                }
                u[j] += we;
            }
            /* Dk' W Dk */
            for (int h = 0; h < nk; h++)
            {
                for (int g = 0; g <= h; g++)
                {
                    const ST_int hi = at[h] > at[g] ? at[h] : at[g];
                    const ST_int lo = at[h] > at[g] ? at[g] : at[h];
                    B[(size_t)hi * m + lo] += we;
                }
            }
        }
        ST_int distinct = 0;
        for (int h = 0; h < nk; h++)
            distinct += met[h];
        /* less the level's rank-one term */
        if (2 * distinct > m)
        {
            for (ST_int j1 = 0; j1 < m; j1++)
            {
                const ST_double v1 = u[j1] * ib;
                if (v1 == 0.0)
                    continue;
                hdfe_coef_row_add(B + (size_t)j1 * m, u, -v1, j1 + 1, m);
            }
        }
        else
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
                ST_int *RESTRICT mine = list + off[h];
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
            for (ST_int x = 0; x < n; x++)
            {
                const ST_double v1 = us[x] * ib;
                ST_double *RESTRICT Bj = B + (size_t)order[x] * m;
                for (ST_int y = 0; y <= x; y++)
                    Bj[order[y]] -= v1 * us[y];
            }
        }
        for (int h = 0; h < nk; h++)
        {
            const ST_int *RESTRICT mine = list + off[h];
            for (ST_int x = 0; x < met[h]; x++)
            {
                u[mine[x]] = 0.0;
                seen[mine[x]] = 0;
            }
        }
    }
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
     * the level's sums u, then the values of the levels it meets laid side
     * by side; lists: those levels by kept effect (effect h's from off[h]
     * on), then all of them in ascending order. */
    const size_t bstride = m2 + HDFE_COEF_PAD, ustride = 2 * (size_t)m + HDFE_COEF_PAD;
    const size_t lstride = 2 * (size_t)m + 2 * HDFE_COEF_PAD;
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
#pragma omp parallel for schedule(static) if (m2 > HDFE_COEF_PARALLEL_MIN)
    for (ST_int j1 = 0; j1 < m; j1++)
    {
        for (ST_int j2 = 0; j2 <= j1; j2++)
        {
            ST_double total = 0.0;
            for (int c = 0; c < nch; c++)
                total += buf[(size_t)c * bstride + (size_t)j1 * m + j2];
            Sd[(size_t)j1 * m + j2] = total;
        }
    }
    free(bound_own);
    return 0;
}

/* ========================================================================
 * Driver
 * ======================================================================== */

static hdfe_coef_method hcm_choose(const hcm_system *M, ST_int K, hdfe_coef_method method)
{
    if (method == HDFE_COEF_DENSE)
        return HDFE_COEF_DENSE;
    if (method == HDFE_COEF_PCG_LAP)
        return HDFE_COEF_PCG_LAP;
    if (method != HDFE_COEF_AUTO || M->m > HDFE_COEF_MULTI_DENSE_MAX)
        return HDFE_COEF_PCG;
    const ST_double m = (ST_double)M->m;
    ST_double work = m * m * m / 3.0;
    for (ST_int a = 0; a < M->nact; a++)
    {
        ST_double cells = (ST_double)(M->rowptr[M->act[a] + 1] - M->rowptr[M->act[a]]) * M->nk;
        if (cells > m)
            cells = m;
        work += cells * cells;
    }
    return work <= HDFE_COEF_MULTI_DENSE_SWEEPS * (ST_double)M->nnz_act * M->nk * (ST_double)K + 2e6
               ? HDFE_COEF_DENSE
               : HDFE_COEF_PCG;
}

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
    /* the block preconditioner: the context's own (own_blocks) or the kept
     * system's; NULL until an iteration needs it */
    hcm_blocks *blocks;
    int own_blocks;
} hcm_context;

static void hcm_context_free(hcm_context *X)
{
    if (X->own_blocks)
        hcm_blocks_free(X->blocks);
    X->blocks = NULL;
    X->own_blocks = 0;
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

/* The block preconditioner of X's weights, its factors holding at most
 * budget entries (SIZE_MAX: no limit), kept in the kept system when there is
 * one (for as long as its weights stand) */
static ST_retcode hcm_escalate(hcm_context *X, size_t budget)
{
    ST_retcode rc = 0;
    hcm_kept *T = X->T;
    hcm_blocks *P = hcm_blocks_build(T ? &T->M : &X->M, budget, &rc);
    if (!P)
        return rc;
    if (T)
    {
        hcm_blocks_free(T->blocks);
        T->blocks = P;
        T->blocks_id = T->values_id;
    }
    else
        X->own_blocks = 1;
    X->blocks = P;
    return 0;
}

/* hdfe_coef_pcg_problem.escalate at the end of the probe: the blocks, within
 * the budget that the iterations the diagonal is expected to need pay for;
 * stops the run when they hold a factor (or memory ran out, in rc) */
typedef struct
{
    hcm_context *X;
    ST_retcode rc;
} hcm_probe;

static int hcm_probe_escalate(void *ctx, ST_double need)
{
    hcm_probe *E = (hcm_probe *)ctx;
    const hcm_system *M = E->X->T ? &E->X->T->M : &E->X->M;
    const double rows = (double)M->D.N;
    double most = HCM_BLOCK_ENTRIES_PER_ROW * rows;
    if (need < 1e9)
    {
        const double pays =
            HCM_BLOCK_ENTRY_RATE * (need - HCM_BLOCK_ITERATIONS) * rows * (double)(M->nk + 1);
        if (pays < most)
            most = pays;
    }
    if (!(most >= 1.0))
        return 0;
    if ((E->rc = hcm_escalate(E->X, (size_t)most)))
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

    /* The layout of the sweep and the diagonal of S serve the iteration
     * only: they are formed when it is chosen (hcm_choose() reads the rows'
     * grouping alone, which a kept system has from its first call), in the
     * kept system when there is one */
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
        chosen = hcm_choose(&T->M, K, method);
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
    if (method == HDFE_COEF_DENSE && m > 46340)
        return 198;
    if (!T)
        chosen = hcm_choose(M, K, method);
    X->method = method;
    X->chosen = chosen;
    if (ctools_cancel_requested())
        return 1;

    hdfe_coef_buf *buf = X->buf;
    int KB = K < HDFE_COEF_KMAX ? (int)K : HDFE_COEF_KMAX;
    if (chosen != HDFE_COEF_DENSE)
    {
        rc = hcm_bins_build(home);
        if (!rc && home->nbig)
        {
            /* the bins of a batch within HCM_BIN_BYTES, or four columns' worth */
            const size_t per = (size_t)home->nbig *
                               (size_t)(home->nnz_act > 0 ? home->nnz_act : 1) * sizeof(ST_double);
            size_t cap = (size_t)4 * (size_t)home->D.N * sizeof(ST_double);
            if (cap < HCM_BIN_BYTES)
                cap = HCM_BIN_BYTES;
            while (KB > 2 && per * (size_t)KB > cap)
                KB--;
        }
        if (!rc)
            rc = hcm_sweep_open(&X->W, home, KB, buf + HCM_BUF_SWEEP);
        if (!rc && !(T && T->values_id && T->iterate_id == T->values_id))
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
                hdfe_coef_plan_bind(plan, S, NULL, NULL);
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
        X->blocks = T->blocks;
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
    if (chosen == HDFE_COEF_DENSE)
    {
        if ((rc = hdfe_coef_rowplan_init(X->R, &M->D, KB)))
            return rc;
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
            return ctools_cancel_requested() ? 1 : 0;
        }
        if (T)
            T->factor_id = 0;
        memset(pin, 0, (size_t)m);
        if ((rc = hcm_dense(M, Sd, buf)))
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
    }
    else
    {
        const ST_int nsb = (nB + HCM_SINGLE_BLOCK - 1) / HCM_SINGLE_BLOCK;
        X->part = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_PART],
                                                 ((size_t)M->ench + (size_t)nsb) * 2 * (size_t)KB *
                                                     sizeof(ST_double));
        X->pcg = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_PCG],
                                                HDFE_COEF_PCG_WORK(m, KB) * sizeof(ST_double));
        if (!X->part || !X->pcg)
            return 920;
    }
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
    const hdfe_coef_method chosen = X->chosen;
    ST_double *a0 = X->a0, *g = X->g, *beta = X->beta, *pcg = X->pcg, *Sd = X->Sd;
    const ST_double weakest = X->weakest;
    const unsigned char *dead = X->dead;
    const ST_int m = M->m;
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
            ST_int iterations = 1;
            W->K = kb;
            if (chosen == HDFE_COEF_DENSE)
                hdfe_coef_rows_rhs(&M->D, R, col, kb, a0, g, f0, scale);
            else
                hcm_rhs(W, col, kb, a0, g, f0, scale, X->part);
            if (ctools_cancel_requested())
            {
                rc = 1;
                goto done;
            }
            if (chosen == HDFE_COEF_DENSE)
            {
                memcpy(beta, g, (size_t)m * (size_t)kb * sizeof(ST_double));
                hdfe_coef_chol_solve(Sd, m, dead, beta, kb);
                hdfe_coef_direct_state(m, kb, g, beta, f0, scale, S->tolerance, weakest, state);
            }
            else
            {
                hdfe_coef_pcg_problem P = {m,       kb,           hcm_apply,  W, NULL, NULL,
                                           M->minv, S->tolerance, S->maxiter, 0, 0, 0, NULL, NULL};
                ST_retcode solve = 430;
                ST_int used = 0;
                int resume = X->blocks != NULL;
                iterations = 0;
                if (!X->blocks)
                {
                    /* automatic: a short run on the diagonal settles well
                     * connected data, as for two effects */
                    const int probe = X->method == HDFE_COEF_AUTO &&
                                      S->maxiter > HCM_PROBE_ITERATIONS && hcm_blockable(M);
                    hcm_probe E = {X, 0};
                    if (probe)
                    {
                        P.maxiter = HCM_PROBE_ITERATIONS;
                        P.extend = S->maxiter - HCM_PROBE_ITERATIONS;
                        P.predict = HCM_PROBE_NEED;
                        P.escalate = hcm_probe_escalate;
                        P.escalate_ctx = &E;
                    }
                    solve = hdfe_coef_pcg(&P, g, beta, f0, scale, pcg, state, &used);
                    iterations = used;
                    P.extend = 0;
                    P.predict = 0;
                    P.escalate = NULL;
                    if (E.rc)
                    {
                        rc = E.rc;
                        goto done;
                    }
                    /* stopped at the end of the probe for blocks with a factor */
                    if (solve == 430 && probe && used == HCM_PROBE_ITERATIONS && X->blocks &&
                        X->blocks->nlap)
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
             * for the kept effects to explain */
            total += iterations > 1 ? iterations : 1;
            if (ctools_cancel_requested())
            {
                rc = 1;
                goto done;
            }
            hcm_eliminated(M, kb, a0, beta);
            hdfe_coef_rows_residual(&M->D, col, kb, a0, beta);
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
