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
 * The preconditioner is one symmetric block Gauss-Seidel sweep over the kept
 * effects on Dk' W Dk (its diagonal blocks are the level counts, the others
 * the cross-tabulations of pairs of kept effects). In exact arithmetic that
 * is the conjugate-gradient iteration of the row-space solver for the sweep
 * that starts with B. When the kept effects have few levels in total, S is
 * assembled and factored instead.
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
    ST_double *invk;      /* m: 1 / weighted count of each kept level */
    ST_int nact, nnz_act; /* levels of B with two or more rows */
    ST_int *act;
    int nch;
    ST_int *ch_act;
    /* cross-tabulations of the kept effects: rows a, columns b (a != b) */
    hdfe_crosstab X[HDFE_COEF_MAX_EFFECTS][HDFE_COEF_MAX_EFFECTS];
} hcm_system;

typedef struct
{
    const hcm_system *M;
    int K;
    ST_double *buf; /* nch * m * K */
} hcm_sweep;

static void hcm_system_free(hcm_system *M)
{
    free(M->rowptr);
    free(M->gw_own);
    free(M->invB);
    free(M->invk);
    free(M->act);
    free(M->ch_act);
    for (int a = 0; a < HDFE_COEF_MAX_EFFECTS; a++)
    {
        free(M->gk_own[a]);
        for (int b = 0; b < HDFE_COEF_MAX_EFFECTS; b++)
            hdfe_crosstab_free(&M->X[a][b]);
    }
}

/* T = A with rows and columns exchanged: where the cells go. weighted: the
 * cells carry weights, which hcm_transpose_values() moves. *dest_out (the
 * caller's to free) is the place in T of each cell of A, NULL when the cells
 * arrive in T's order. */
static ST_retcode hcm_transpose(const hdfe_crosstab *A, int weighted, hdfe_crosstab *T,
                                ST_int **dest_out)
{
    memset(T, 0, sizeof(*T));
    *dest_out = NULL;
    T->nrow = A->ncol;
    T->ncol = A->nrow;
    T->nnz = A->nnz;
    ST_int *dest = NULL;
    int sorted = 0;
    ST_retcode rc =
        hdfe_coef_group_rows(A->nnz, A->col, A->ncol, NULL, 0, &T->rowptr, &dest, &sorted, NULL);
    if (rc)
        return rc;
    T->col_own = (ST_int *)malloc((size_t)A->nnz * sizeof(ST_int));
    T->val_own = weighted ? (ST_double *)malloc((size_t)A->nnz * sizeof(ST_double)) : NULL;
    if (!T->col_own || (weighted && !T->val_own))
    {
        free(dest);
        hdfe_crosstab_free(T);
        return 920;
    }
    ST_int *tcol = T->col_own;
#pragma omp parallel for schedule(dynamic, 1024) if (A->nnz > HDFE_COEF_PARALLEL_MIN)
    for (ST_int r = 0; r < A->nrow; r++)
    {
        for (ST_int e = A->rowptr[r]; e < A->rowptr[r + 1]; e++)
            tcol[dest ? dest[e] : e] = r + 1;
    }
    T->col = T->col_own;
    T->val = T->val_own;
    *dest_out = dest;
    return 0;
}

/* The weights of A's cells in T's order */
static void hcm_transpose_values(const hdfe_crosstab *A, hdfe_crosstab *T, const ST_int *dest)
{
    ST_double *RESTRICT tval = T->val_own;
    const ST_double *RESTRICT aval = A->val;
    const ST_int nnz = A->nnz;
    if (!tval)
        return;
#pragma omp parallel for schedule(static) if (nnz > HDFE_COEF_PARALLEL_MIN)
    for (ST_int e = 0; e < nnz; e++)
        tval[dest ? dest[e] : e] = aval[e];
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
    M->invk = (ST_double *)calloc((size_t)M->m, sizeof(ST_double));
    M->act = (ST_int *)malloc((size_t)M->D.nB * sizeof(ST_int));
    if (!M->invB || !M->invk || !M->act)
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

/* The inverse weighted counts of the kept levels (M->invk), from the weights
 * in row order (D->w). The preconditioner of the iteration reads them; the
 * dense solve does not. */
static void hcm_system_kept_counts(hcm_system *M)
{
    const hdfe_coef_rows *D = &M->D;
    const ST_int N = D->N;
    const int nk = M->nk;
    const ST_double *w = D->w;
    const int par = N > HDFE_COEF_PARALLEL_MIN;
    ST_double *invk = M->invk;
    if (!w && par && hdfe_coef_threads() > 1)
    {
        /* Without weights a level's count is its number of rows, the same
         * whole number in whatever order they are counted: every thread
         * counts a stretch of the rows, and the counts are added up. */
        const int team = hdfe_coef_threads();
        const ST_int m = M->m;
        ST_int *part = NULL;
        if ((size_t)team * (size_t)m <= HDFE_COEF_BUFFER_BYTES / sizeof(ST_int))
            part = (ST_int *)calloc((size_t)team * (size_t)m + HDFE_COEF_PAD, sizeof(ST_int));
        if (part)
        {
            const ST_int *off = D->off;
            int crowded = 0;
#pragma omp parallel reduction(| : crowded)
            {
                int tid = 0, nt = 1;
#ifdef _OPENMP
                tid = omp_get_thread_num();
                nt = omp_get_num_threads();
#endif
                if (nt > team)
                    crowded |= 1; /* more threads than counted on: the loop below */
                else
                {
                    ST_int *RESTRICT mine = part + (size_t)tid * (size_t)m;
                    const ST_int i0 = (ST_int)((long long)N * tid / nt);
                    const ST_int i1 = (ST_int)((long long)N * (tid + 1) / nt);
                    for (ST_int i = i0; i < i1; i++)
                    {
                        for (int h = 0; h < nk; h++)
                            mine[off[h] + D->lvk[h][i] - 1]++;
                    }
                }
            }
            if (!crowded)
            {
#pragma omp parallel for schedule(static) if ((size_t)team * (size_t)m > HDFE_COEF_PARALLEL_MIN)
                for (ST_int j = 0; j < m; j++)
                {
                    ST_int total = 0;
                    for (int t = 0; t < team; t++)
                        total += part[(size_t)t * (size_t)m + j];
                    invk[j] = total > 0 ? 1.0 / (ST_double)total : 0.0;
                }
                free(part);
                return;
            }
            free(part);
        }
    }
    /* weighted counts of the kept levels: one effect per thread, in row order */
#pragma omp parallel for schedule(dynamic, 1) if (par)
    for (int h = 0; h < nk; h++)
    {
        ST_double *count = invk + D->off[h];
        const ST_int *lv = D->lvk[h];
        memset(count, 0, (size_t)M->nlev[h] * sizeof(ST_double));
        for (ST_int i = 0; i < N; i++)
            count[lv[i] - 1] += w ? w[i] : 1.0;
        for (ST_int j = 0; j < M->nlev[h]; j++)
            count[j] = count[j] > 0.0 ? 1.0 / count[j] : 0.0;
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

/* The cross-tabulations of the kept effects, which the preconditioner of the
 * iteration sweeps over (the dense solve has no use for them) */
static ST_retcode hcm_system_crosstabs(hcm_system *M)
{
    const hdfe_coef_rows *D = &M->D;
    const int nk = M->nk;
    for (int a = 0; a < nk; a++)
    {
        for (int c = a + 1; c < nk; c++)
        {
            ST_int *tdest = NULL;
            ST_retcode rc = hdfe_crosstab_build(&M->X[a][c], D->N, D->lvk[a], M->nlev[a],
                                                D->lvk[c], M->nlev[c], D->w);
            if (!rc)
                rc = hcm_transpose(&M->X[a][c], M->X[a][c].val != NULL, &M->X[c][a], &tdest);
            if (!rc)
                hcm_transpose_values(&M->X[a][c], &M->X[c][a], tdest);
            free(tdest);
            if (rc)
                return rc;
        }
    }
    return 0;
}

/* The system for one projection: nothing is kept. The caller adds the kept
 * levels' counts (hcm_system_kept_counts) and the cross-tabulations
 * (hcm_system_crosstabs) once it knows that it iterates. */
static ST_retcode hcm_system_build(hcm_system *M, const HDFE_State *S)
{
    ST_retcode rc = hcm_system_open(M, S);
    if (rc)
        return rc;
    hdfe_coef_rows *D = &M->D;
    const ST_double *w = D->w;
    /* the rows in the order of B, their weights with them */
    hdfe_coef_fields moved;
    memset(&moved, 0, sizeof(moved));
    moved.dsrc = w;
    if ((rc = hcm_system_group(M, &moved)))
        return rc;
    M->gw_own = moved.ddst;
    M->gw = D->sorted ? w : M->gw_own;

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
    HCM_BUF_SWEEP,
    HCM_BUF_PCG,
    HCM_BUF_SUMS,  /* hcm_dense()'s chunk matrices */
    HCM_BUF_LEVEL, /* its level sums, */
    HCM_BUF_LISTS, /* lists */
    HCM_BUF_MARKS, /* and marks */
    HCM_BUFS
};

typedef struct
{
    hcm_system M;       /* M.X[a][c], a < c, are views of P[a][c].C */
    ST_int *order;      /* N: the row at each position grouped by B; NULL: grouped */
    int have_crosstabs; /* built by the first call that iterated */
    hdfe_crossplan P[HDFE_COEF_MAX_EFFECTS][HDFE_COEF_MAX_EFFECTS];
    ST_int *tdest[HDFE_COEF_MAX_EFFECTS][HDFE_COEF_MAX_EFFECTS]; /* [c][a]: hcm_transpose()'s */
    hdfe_coef_rowplan R;
    hdfe_coef_buf buf[HCM_BUFS];
    /* the weights (hdfe_coef_plan_weights_id) that the values, what only
     * the iteration reads and the dense factor are of; 0: unidentified */
    unsigned long long values_id, iterate_id, factor_id;
    const ST_double *values_w;
    ST_double weakest; /* of the dense factor */
} hcm_kept;

static void hcm_kept_free(void *kept)
{
    hcm_kept *T = (hcm_kept *)kept;
    if (!T)
        return;
    for (int a = 0; a < HDFE_COEF_MAX_EFFECTS; a++)
    {
        for (int c = a + 1; c < HDFE_COEF_MAX_EFFECTS; c++)
        {
            memset(&T->M.X[a][c], 0, sizeof(T->M.X[a][c])); /* P's arrays */
            hdfe_crossplan_free(&T->P[a][c]);
            free(T->tdest[c][a]);
        }
    }
    hcm_system_free(&T->M);
    free(T->order);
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
    T->order = moved.order;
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

/* The cross-tabulations of a kept system, for the first call that iterates.
 * On failure the caller drops the whole system. */
static ST_retcode hcm_kept_crosstabs(hcm_kept *T)
{
    hcm_system *M = &T->M;
    const hdfe_coef_rows *D = &M->D;
    const int nk = M->nk;
    for (int a = 0; a < nk; a++)
    {
        for (int c = a + 1; c < nk; c++)
        {
            ST_retcode rc = hdfe_crossplan_build(&T->P[a][c], D->N, D->lvk[a], M->nlev[a],
                                                 D->lvk[c], M->nlev[c]);
            if (rc)
                return rc;
            M->X[a][c] = T->P[a][c].C;
            rc = hcm_transpose(&M->X[a][c], 1, &M->X[c][a], &T->tdest[c][a]);
            if (rc)
                return rc;
        }
    }
    T->have_crosstabs = 1;
    return 0;
}

/* The weights' part; iterate: what only the iteration reads as well (the
 * cross-tabulations exist then). With the id of the weights it has (see
 * hdfe_coef_plan_weights_id), what stands is not formed again. */
static void hcm_kept_values(hcm_kept *T, const HDFE_State *S, int iterate, unsigned long long id)
{
    hcm_system *M = &T->M;
    const ST_double *RESTRICT w = S->weights;
    const ST_int N = M->D.N;
    if (!(id && T->values_id == id && T->values_w == w))
    {
        T->values_id = T->iterate_id = T->factor_id = 0;
        M->D.w = w;
        if (T->order)
        {
            const ST_int *RESTRICT order = T->order;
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
    if (!iterate || (T->values_id && T->iterate_id == T->values_id))
        return;
    hcm_system_kept_counts(M);
    for (int a = 0; a < M->nk; a++)
    {
        for (int c = a + 1; c < M->nk; c++)
        {
            hdfe_crossplan_values(&T->P[a][c], w);
            M->X[a][c].val = T->P[a][c].C.val;
            hcm_transpose_values(&M->X[a][c], &M->X[c][a], T->tdest[c][a]);
        }
    }
    T->iterate_id = T->values_id;
}

/* ========================================================================
 * Sweep and preconditioner
 * ======================================================================== */

/* buf (m x K, zeroed here) = S p restricted to the levels a0..a1-1 of act */
HDFE_COEF_KERNEL void hcm_chunk_scatter(const hcm_system *M, ST_int a0, ST_int a1,
                                        const ST_double *RESTRICT p, ST_double *RESTRICT buf,
                                        const int nk, const int K)
{
    const ST_int *RESTRICT rowptr = M->rowptr;
    const ST_double *RESTRICT gw = M->gw, *RESTRICT invB = M->invB;
    const ST_int *off = M->D.off;
    ST_double s[HDFE_COEF_KMAX], v[HDFE_COEF_KMAX];
    ST_double kept[HDFE_COEF_MULTI_ROWBUF * HDFE_COEF_KMAX];
    memset(buf, 0, (size_t)M->m * K * sizeof(ST_double));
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
            for (int h = 0; h < nk; h++)
            {
                ST_double *bj = buf + (size_t)(off[h] + M->gk[h][e] - 1) * K;
                for (int k = 0; k < K; k++)
                    bj[k] += v[k];
            }
        }
    }
}

/* q = S p (both m x K) */
static void hcm_apply(void *ctx, const ST_double *p, ST_double *q)
{
    const hcm_sweep *W = (const hcm_sweep *)ctx;
    const hcm_system *M = W->M;
    const int K = W->K, nk = M->nk, nch = M->nch;
    const size_t stride = (size_t)M->m * (size_t)K;
    const int par = (size_t)M->nnz_act * (size_t)K * (size_t)nk > HDFE_COEF_PARALLEL_MIN;
#pragma omp parallel for schedule(dynamic, 1) if (par && nch > 1)
    for (int c = 0; c < nch; c++)
    {
        HDFE_COEF_K_DISPATCH(K, hcm_chunk_scatter(M, M->ch_act[c], M->ch_act[c + 1], p,
                                                  W->buf + (size_t)c * stride, nk, KK))
    }
#pragma omp parallel for schedule(static) if (par && stride > 4096)
    for (ST_int j = 0; j < M->m; j++)
    {
        for (int k = 0; k < K; k++)
        {
            const size_t ix = (size_t)j * K + k;
            ST_double acc = 0.0;
            for (int c = 0; c < nch; c++)
                acc += W->buf[(size_t)c * stride + ix];
            q[ix] = acc;
        }
    }
}

/* One block of the Gauss-Seidel sweep: forward, z_a = N_a^-1 (r_a - sum
 * over earlier effects of C_ab z_b); backward, z_a -= N_a^-1 (sum over
 * later effects of C_ab z_b). Each level is computed by one thread. */
HDFE_COEF_KERNEL void hcm_sgs_block(const hcm_system *M, int a, int backward,
                                    const ST_double *RESTRICT r, ST_double *z, const int K)
{
    const ST_int na = M->nlev[a], off = M->D.off[a];
    const int nk = M->nk;
    const int b0 = backward ? a + 1 : 0, b1 = backward ? nk : a;
#pragma omp parallel for schedule(static) if ((size_t)na * (size_t)K > 20000)
    for (ST_int j = 0; j < na; j++)
    {
        ST_double acc[HDFE_COEF_KMAX];
        for (int k = 0; k < K; k++)
            acc[k] = 0.0;
        for (int b = b0; b < b1; b++)
        {
            const hdfe_crosstab *X = &M->X[a][b];
            const ST_int boff = M->D.off[b];
            for (ST_int e = X->rowptr[j]; e < X->rowptr[j + 1]; e++)
            {
                const ST_double *zc = z + (size_t)(boff + X->col[e] - 1) * K;
                const ST_double v = X->val ? X->val[e] : 1.0;
                for (int k = 0; k < K; k++)
                    acc[k] += v * zc[k];
            }
        }
        const ST_double inv = M->invk[off + j];
        ST_double *zj = z + (size_t)(off + j) * K;
        if (backward)
        {
            for (int k = 0; k < K; k++)
                zj[k] -= inv * acc[k];
        }
        else
        {
            const ST_double *rj = r + (size_t)(off + j) * K;
            for (int k = 0; k < K; k++)
                zj[k] = (rj[k] - acc[k]) * inv;
        }
    }
}

/* z = (N + L)^-T N (N + L)^-1 r over the kept effects */
static void hcm_sgs(void *ctx, const ST_double *r, ST_double *z)
{
    const hcm_sweep *W = (const hcm_sweep *)ctx;
    const hcm_system *M = W->M;
    const int K = W->K;
    for (int a = 0; a < M->nk; a++)
    {
        HDFE_COEF_K_DISPATCH(K, hcm_sgs_block(M, a, 0, r, z, KK))
    }
    for (int a = M->nk - 2; a >= 0; a--)
    {
        HDFE_COEF_K_DISPATCH(K, hcm_sgs_block(M, a, 1, r, z, KK))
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
    ST_double *a0, *g, *beta, *pcg, *Sd;
    ST_double weakest;
    unsigned char *dead, *pin;
    hdfe_coef_method chosen;
    int KB;
} hcm_context;

static void hcm_context_free(hcm_context *X)
{
    if (!X->T)
    {
        /* a plan keeps its system, row plan and scratch */
        hdfe_coef_rowplan_free(&X->R_once);
        for (int i = 0; i < HCM_BUFS; i++)
            hdfe_coef_buf_free(&X->buf_once[i]);
        hcm_system_free(&X->M);
    }
}

/* plan: NULL (nothing is kept), or the plan that holds, or will hold, the
 * system of S's effects. Returns 0, 1, 198 or 920. */
static ST_retcode hcm_setup(hcm_context *X, const HDFE_State *S, hdfe_coef_plan *plan, ST_int K,
                            hdfe_coef_method method)
{
    memset(X, 0, sizeof(*X));
    X->R = &X->R_once;
    X->buf = X->buf_once;
    X->W.M = &X->M;
    X->weakest = 1.0;
    hcm_system *M = &X->M;

    /* The kept levels' counts and the cross-tabulations serve the iteration
     * only: they are formed when it is chosen (hcm_choose() reads the rows'
     * grouping alone, which a kept system has from its first call) */
    ST_retcode rc = 0;
    hdfe_coef_method chosen = HDFE_COEF_PCG;
    if (plan)
    {
        hcm_kept *T = (hcm_kept *)plan->kept;
        if (!T)
        {
            T = hcm_kept_build(S, &rc);
            if (!T)
                return rc;
            hdfe_coef_plan_bind(plan, S, T, hcm_kept_free);
        }
        chosen = hcm_choose(&T->M, K, method);
        if (chosen != HDFE_COEF_DENSE && !T->have_crosstabs && (rc = hcm_kept_crosstabs(T)))
        {
            hdfe_coef_plan_bind(plan, S, NULL, NULL);
            return rc;
        }
        X->T = T;
        hcm_kept_values(T, S, chosen != HDFE_COEF_DENSE, plan->weights_id);
        /* a copy that shares the kept arrays: nothing of it is freed here */
        *M = T->M;
        X->R = &T->R;
        X->buf = T->buf;
    }
    else
        rc = hcm_system_build(M, S);
    if (rc)
        return rc;
    const ST_int nB = M->D.nB, m = M->m;
    if (method == HDFE_COEF_DENSE && m > 46340)
        return 198;
    if (!X->T)
        chosen = hcm_choose(M, K, method);
    X->chosen = chosen;
    if (!X->T && chosen != HDFE_COEF_DENSE)
    {
        hcm_system_kept_counts(M);
        if ((rc = hcm_system_crosstabs(M)))
            return rc;
    }
    if (ctools_cancel_requested())
        return 1;

    hdfe_coef_buf *buf = X->buf;
    const int KB = K < HDFE_COEF_KMAX ? (int)K : HDFE_COEF_KMAX;
    X->KB = KB;
    X->a0 = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_A0],
                                           (size_t)nB * (size_t)KB * sizeof(ST_double));
    X->g = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_G],
                                          (size_t)m * (size_t)KB * sizeof(ST_double));
    X->beta = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_BETA],
                                             (size_t)m * (size_t)KB * sizeof(ST_double));
    if (!X->a0 || !X->g || !X->beta)
        return 920;
    if ((rc = hdfe_coef_rowplan_init(X->R, &M->D, KB)))
        return rc;
    if (chosen == HDFE_COEF_DENSE)
    {
        ST_double *Sd = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_DENSE],
                                                       (size_t)m * (size_t)m * sizeof(ST_double));
        unsigned char *dead = (unsigned char *)hdfe_coef_buf_get(&buf[HCM_BUF_DEAD], (size_t)m);
        unsigned char *pin = (unsigned char *)hdfe_coef_buf_get(&buf[HCM_BUF_PIN], (size_t)m);
        X->Sd = Sd;
        X->dead = dead;
        X->pin = pin;
        if (!Sd || !dead || !pin)
            return 920;
        hcm_kept *T = X->T;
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
        X->W.buf = (ST_double *)hdfe_coef_buf_get(
            &buf[HCM_BUF_SWEEP], (size_t)M->nch * (size_t)m * (size_t)KB * sizeof(ST_double));
        X->pcg = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_PCG],
                                                HDFE_COEF_PCG_WORK(m, KB) * sizeof(ST_double));
        if (!X->W.buf || !X->pcg)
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
            hdfe_coef_rows_rhs(&M->D, R, col, kb, a0, g, f0, scale);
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
                const hdfe_coef_pcg_problem P = {m,    kb,           hcm_apply,  W, hcm_sgs, W,
                                                 NULL, S->tolerance, S->maxiter, 0, 0};
                const ST_retcode solve =
                    hdfe_coef_pcg(&P, g, beta, f0, scale, pcg, state, &iterations);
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
