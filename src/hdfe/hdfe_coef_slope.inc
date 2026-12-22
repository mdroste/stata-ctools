/*
 * hdfe_coef_slope.inc (part of hdfe_coef.c)
 *
 * The projection on fixed effects with heterogeneous slopes (firm##c.x), solved
 * for the effects' coefficients like the categorical effects of hdfe_coef.c
 * Part of the ctools Stata plugin suite
 *
 * One categorical effect B, the one with the most levels, is eliminated: the
 * rows are taken level by level of B, and within a level its mean is removed.
 * A slope on B's own levels goes with it (its loading is centred in the level,
 * so the two are orthogonal). The other effects are the unknowns b, one per
 * level, with loadings l (1 for an intercept, the centred regressor for a
 * slope): conjugate gradients (hdfe_coef_pcg) solve
 *     D' W M_B D b = D' W M_B x
 * for all columns of a batch at once, each product two passes over the rows of
 * every level of B. The iteration on the rows in hdfe_solver.c, which this
 * replaces for large samples, gives each column to one thread.
 *
 * Determinism: the rows are split into chunks of whole levels of B that depend
 * on the data only; each chunk has its own sums and the chunks are added in
 * order.
 */

/* Rows below which the iteration on the rows is kept */
#define HCS_MIN_ROWS 50000
/* Kept effects, chunks, and the memory of the chunks' sums */
#define HCS_KEPT 16
#define HCS_CHUNKS 48
#define HCS_CHUNKS_LEAST 6
#define HCS_BYTES ((size_t)256 << 20)
/* Rows of a level whose sums are kept between a sweep's two loops */
#define HCS_KEEP 1024

typedef struct
{
    ST_int N, nB, m;
    int nk;
    const ST_int *levB;             /* level of B of every row, 1-based */
    ST_int *rowptr;                 /* nB + 1: the grouped rows of each level */
    ST_int *order;                  /* grouped row -> row; NULL: the same */
    const ST_double *invB, *invz;   /* 1 / sum w and, with zB, 1 / sum w z^2 */
    ST_double *zB;                  /* loading of the slope eliminated with B, or NULL */
    ST_double *w;                   /* weights of the grouped rows, or NULL */
    ST_int *at[HCS_KEPT];           /* unknown of each grouped row, per kept effect */
    ST_double *ld[HCS_KEPT];        /* its loading; NULL: 1 */
    int nch;
    ST_int chunk[HCS_CHUNKS + 1];   /* levels of B */
    int K;
    ST_double *sums;                /* nch x m x K */
    ST_double *part;                /* nch x 2 x K */
    ST_double *keep;                /* nch x HCS_KEEP x K */
} hcs_system;

static void hcs_free(hcs_system *M)
{
    free(M->rowptr);
    free(M->order);
    free(M->zB);
    free(M->w);
    for (int h = 0; h < HCS_KEPT; h++)
    {
        free(M->at[h]);
        free(M->ld[h]);
    }
    free(M->sums);
    free(M->part);
    free(M->keep);
}

/* A slope of f on the levels of the categorical factor b, centred in them */
static int hcs_goes_with(const FE_Factor *f, const FE_Factor *b, ST_int N)
{
    if (!f->slope || !f->slope_center || f->num_levels != b->num_levels)
        return 0;
    if (f->levels == b->levels)
        return 1;
    int differ = 0;
#pragma omp parallel for schedule(static) reduction(| : differ)
    for (ST_int i = 0; i < N; i++)
        differ |= f->levels[i] != b->levels[i];
    return !differ;
}

/* The categorical factor to eliminate, or -1 when this solver does not take S */
static int hcs_choose(const HDFE_State *S)
{
    int b = -1, slopes = 0;
    if (S->G < 2 || S->G > HCS_KEPT || S->N < HCS_MIN_ROWS || !S->factors)
        return -1;
    for (ST_int g = 0; g < S->G; g++)
    {
        const FE_Factor *f = &S->factors[g];
        const ST_double *inv = S->has_weights && S->weights ? f->inv_weighted_counts : f->inv_counts;
        if (!f->levels || f->num_levels < 1 || !inv)
            return -1;
        if (f->slope)
            slopes++;
        else if (b < 0 || f->num_levels > S->factors[b].num_levels)
            b = (int)g;
    }
    return slopes ? b : -1;
}

int hdfe_coef_slopes_apply(const HDFE_State *S)
{
    return S && hcs_choose(S) >= 0 && hdfe_coef_weights_apply(S);
}

/* Stable grouping of the rows by B's levels: rowptr, and order unless the rows
 * come grouped already */
static ST_retcode hcs_group(hcs_system *M)
{
    const ST_int N = M->N, nB = M->nB, *lev = M->levB;
    const int B = ctools_hdfe_row_blocks(N);
    int down = 0;
    M->rowptr = (ST_int *)calloc((size_t)nB + 2, sizeof(ST_int));
    ST_int *count = (ST_int *)calloc((size_t)B * ((size_t)nB + 1), sizeof(ST_int));
    if (!M->rowptr || !count)
    {
        free(count);
        return 920;
    }
    int b;
#pragma omp parallel for schedule(static) reduction(| : down)
    for (b = 0; b < B; b++)
    {
        ST_int i0, i1, *c = count + (size_t)b * ((size_t)nB + 1);
        ctools_hdfe_block_range(N, B, b, &i0, &i1);
        for (ST_int i = i0; i < i1; i++)
        {
            c[lev[i] - 1]++;
            down |= i > 0 && lev[i] < lev[i - 1];
        }
    }
    ST_int at = 0;
    for (ST_int f = 0; f < nB; f++)
    {
        M->rowptr[f] = at;
        for (b = 0; b < B; b++)
        {
            ST_int *c = count + (size_t)b * ((size_t)nB + 1) + f;
            const ST_int n = *c;
            *c = at;
            at += n;
        }
    }
    M->rowptr[nB] = at;
    if (down)
    {
        M->order = (ST_int *)malloc((size_t)N * sizeof(ST_int));
        if (!M->order)
        {
            free(count);
            return 920;
        }
#pragma omp parallel for schedule(static)
        for (b = 0; b < B; b++)
        {
            ST_int i0, i1, *c = count + (size_t)b * ((size_t)nB + 1);
            ctools_hdfe_block_range(N, B, b, &i0, &i1);
            for (ST_int i = i0; i < i1; i++)
                M->order[c[lev[i] - 1]++] = i;
        }
    }
    free(count);
    return 0;
}

/* The loading of f in every grouped row, its regressor less the level's mean */
static ST_double *hcs_loading(const hcs_system *M, const FE_Factor *f)
{
    ST_double *l = (ST_double *)malloc((size_t)M->N * sizeof(ST_double));
    if (!l)
        return NULL;
    ST_int e;
#pragma omp parallel for schedule(static)
    for (e = 0; e < M->N; e++)
    {
        const ST_int i = M->order ? M->order[e] : e;
        l[e] = f->slope[i] - (f->slope_center ? f->slope_center[f->levels[i] - 1] : 0.0);
    }
    return l;
}

static ST_retcode hcs_setup(hcs_system *M, const HDFE_State *S, int K)
{
    memset(M, 0, sizeof(*M));
    const int b = hcs_choose(S);
    const FE_Factor *fb = &S->factors[b];
    const ST_double *weights = S->has_weights ? S->weights : NULL;
    const ST_int N = S->N;
    int with = -1;
    size_t m = 0;
    M->N = N;
    M->nB = fb->num_levels;
    M->levB = fb->levels;
    M->invB = weights ? fb->inv_weighted_counts : fb->inv_counts;
    M->K = K;
    for (ST_int g = 0; g < S->G; g++)
    {
        if (g == b)
            continue;
        if (with < 0 && hcs_goes_with(&S->factors[g], fb, N))
            with = (int)g;
        else
            m += (size_t)S->factors[g].num_levels;
    }
    if (m > 1000000000)
        return 198;
    M->m = (ST_int)m;
    /* chunks of whole levels, as many as their sums' memory allows */
    size_t most = m ? HCS_BYTES / (m * (size_t)K * sizeof(ST_double)) : HCS_CHUNKS;
    M->nch = most > HCS_CHUNKS ? HCS_CHUNKS : (int)most;
    if (M->nch < HCS_CHUNKS_LEAST)
        return 198;

    ST_retcode rc = hcs_group(M);
    if (rc)
        return rc;
    for (int c = 0; c <= M->nch; c++)
    {
        /* the first level that starts at or after the chunk's share of rows */
        const ST_int row = (ST_int)((long long)N * c / M->nch);
        ST_int lo = 0, hi = M->nB;
        while (lo < hi)
        {
            const ST_int mid = lo + (hi - lo) / 2;
            if (M->rowptr[mid] < row)
                lo = mid + 1;
            else
                hi = mid;
        }
        M->chunk[c] = c == M->nch ? M->nB : lo;
    }
    if (with >= 0)
    {
        const FE_Factor *f = &S->factors[with];
        M->invz = weights ? f->inv_weighted_counts : f->inv_counts;
        if (!(M->zB = hcs_loading(M, f)))
            return 920;
    }
    if (weights)
    {
        if (!(M->w = (ST_double *)malloc((size_t)N * sizeof(ST_double))))
            return 920;
        ST_int e;
#pragma omp parallel for schedule(static)
        for (e = 0; e < N; e++)
            M->w[e] = weights[M->order ? M->order[e] : e];
    }
    ST_int off = 0;
    for (ST_int g = 0; g < S->G; g++)
    {
        if (g == b || g == with)
            continue;
        const FE_Factor *f = &S->factors[g];
        const int h = M->nk++;
        ST_int *at = M->at[h] = (ST_int *)malloc((size_t)N * sizeof(ST_int));
        if (!at || (f->slope && !(M->ld[h] = hcs_loading(M, f))))
            return 920;
        ST_int e;
#pragma omp parallel for schedule(static)
        for (e = 0; e < N; e++)
            at[e] = off + f->levels[M->order ? M->order[e] : e] - 1;
        off += f->num_levels;
    }
    M->sums = (ST_double *)malloc((size_t)M->nch * (m ? m : 1) * (size_t)K * sizeof(ST_double));
    M->part = (ST_double *)malloc((size_t)M->nch * 2 * (size_t)K * sizeof(ST_double));
    M->keep = (ST_double *)malloc((size_t)M->nch * HCS_KEEP * (size_t)K * sizeof(ST_double));
    return M->sums && M->part && M->keep ? 0 : 920;
}

/* q = the chunks' sums, in chunk order */
static void hcs_total(const hcs_system *M, int K, ST_double *q)
{
    const size_t len = (size_t)M->m * (size_t)K;
    const ptrdiff_t block = 4096, blocks = (ptrdiff_t)((len + (size_t)block - 1) / (size_t)block);
    ptrdiff_t b;
#pragma omp parallel for schedule(static) if (len * (size_t)M->nch > HDFE_COEF_PARALLEL_MIN)
    for (b = 0; b < blocks; b++)
    {
        const size_t j0 = (size_t)(b * block), j1 = len - j0 < (size_t)block ? len : j0 + (size_t)block;
        memcpy(q + j0, M->sums + j0, (j1 - j0) * sizeof(ST_double));
        for (int c = 1; c < M->nch; c++)
        {
            const ST_double *RESTRICT from = M->sums + (size_t)c * len;
            for (size_t j = j0; j < j1; j++)
                q[j] += from[j];
        }
    }
}

/* v = the kept effects' fit of grouped row e at coefficients p */
HDFE_COEF_KERNEL void hcs_fit(const hcs_system *M, ST_int e, const ST_double *RESTRICT p,
                              ST_double *RESTRICT v, const int K)
{
    for (int k = 0; k < K; k++)
        v[k] = 0.0;
    for (int h = 0; h < M->nk; h++)
    {
        const ST_double *ph = p + (size_t)M->at[h][e] * K;
        if (M->ld[h])
        {
            const ST_double l = M->ld[h][e];
            for (int k = 0; k < K; k++)
                v[k] += l * ph[k];
        }
        else
        {
            for (int k = 0; k < K; k++)
                v[k] += ph[k];
        }
    }
}

/* sums += the loadings of grouped row e times t */
HDFE_COEF_KERNEL void hcs_add(const hcs_system *M, ST_int e, const ST_double *RESTRICT t,
                              ST_double *RESTRICT sums, const int K)
{
    for (int h = 0; h < M->nk; h++)
    {
        ST_double *sh = sums + (size_t)M->at[h][e] * K;
        if (M->ld[h])
        {
            const ST_double l = M->ld[h][e];
            for (int k = 0; k < K; k++)
                sh[k] += l * t[k];
        }
        else
        {
            for (int k = 0; k < K; k++)
                sh[k] += t[k];
        }
    }
}

/* What the passes over a chunk do: S p; the right-hand side of the columns X
 * (and their sums of squares in part); X less the whole fit at p */
enum { HCS_APPLY, HCS_RHS, HCS_RESIDUAL };

HDFE_COEF_KERNEL void hcs_chunk(const hcs_system *M, int c, const int what,
                                const ST_double *RESTRICT p, ST_double *RESTRICT X, const int K)
{
    const size_t N = (size_t)M->N;
    ST_double *RESTRICT sums = M->sums + (size_t)c * (size_t)M->m * K;
    ST_double *RESTRICT ss = M->part + (size_t)c * 2 * K;
    ST_double *RESTRICT keep = M->keep + (size_t)c * HCS_KEEP * K;
    const ST_double *RESTRICT w = M->w, *RESTRICT z = M->zB;
    ST_double s[HDFE_COEF_KMAX], sz[HDFE_COEF_KMAX], v[HDFE_COEF_KMAX], t[HDFE_COEF_KMAX];
    if (what != HCS_RESIDUAL)
        memset(sums, 0, (size_t)M->m * K * sizeof(ST_double));
    for (int k = 0; k < 2 * K; k++)
        ss[k] = 0.0;
    for (ST_int f = M->chunk[c]; f < M->chunk[c + 1]; f++)
    {
        const ST_int e0 = M->rowptr[f], e1 = M->rowptr[f + 1];
        const int small = e1 - e0 <= HCS_KEEP;
        for (int k = 0; k < K; k++)
            s[k] = sz[k] = 0.0;
        for (int pass = 0; pass < 2; pass++)
        {
            for (ST_int e = e0; e < e1; e++)
            {
                const size_t i = M->order ? (size_t)M->order[e] : (size_t)e;
                const ST_double we = w ? w[e] : 1.0;
                if (pass && small)
                {
                    for (int k = 0; k < K; k++)
                        v[k] = keep[(size_t)(e - e0) * K + k];
                }
                else
                {
                    if (what != HCS_APPLY && M->order && (size_t)e + HDFE_COEF_PREFETCH < N)
                    {
                        const size_t ia = (size_t)M->order[e + HDFE_COEF_PREFETCH];
                        for (int k = 0; k < K; k++)
                            HDFE_COEF_PREFETCH_READ(X + (size_t)k * N + ia);
                    }
                    if (what == HCS_RHS)
                    {
                        for (int k = 0; k < K; k++)
                            v[k] = X[(size_t)k * N + i];
                    }
                    else
                    {
                        hcs_fit(M, e, p, v, K);
                        if (what == HCS_RESIDUAL)
                        {
                            for (int k = 0; k < K; k++)
                                v[k] = X[(size_t)k * N + i] - v[k];
                        }
                    }
                }
                if (!pass)
                {
                    for (int k = 0; k < K; k++)
                        s[k] += we * v[k];
                    if (z)
                    {
                        const ST_double wz = we * z[e];
                        for (int k = 0; k < K; k++)
                            sz[k] += wz * v[k];
                    }
                    if (small)
                    {
                        for (int k = 0; k < K; k++)
                            keep[(size_t)(e - e0) * K + k] = v[k];
                    }
                    continue;
                }
                /* less the level's mean and slope */
                const ST_double ze = z ? z[e] : 0.0;
                for (int k = 0; k < K; k++)
                    t[k] = v[k] - s[k] - ze * sz[k];
                if (what == HCS_RESIDUAL)
                {
                    for (int k = 0; k < K; k++)
                        X[(size_t)k * N + i] = t[k];
                    continue;
                }
                if (what == HCS_RHS)
                {
                    for (int k = 0; k < K; k++)
                    {
                        ss[k] += we * t[k] * t[k];
                        ss[K + k] += we * v[k] * v[k];
                    }
                }
                for (int k = 0; k < K; k++)
                    t[k] *= we;
                hcs_add(M, e, t, sums, K);
            }
            if (!pass)
            {
                const ST_double ib = M->invB[f], iz = z ? M->invz[f] : 0.0;
                for (int k = 0; k < K; k++)
                {
                    s[k] *= ib;
                    sz[k] *= iz;
                }
            }
        }
    }
}

static void hcs_run(const hcs_system *M, const int what, const ST_double *p, ST_double *X, int K)
{
    int c;
    switch (what)
    {
    case HCS_APPLY:
#pragma omp parallel for schedule(dynamic, 1)
        for (c = 0; c < M->nch; c++)
        {
            HDFE_COEF_K_DISPATCH(K, hcs_chunk(M, c, HCS_APPLY, p, X, KK))
        }
        break;
    case HCS_RHS:
#pragma omp parallel for schedule(dynamic, 1)
        for (c = 0; c < M->nch; c++)
        {
            HDFE_COEF_K_DISPATCH(K, hcs_chunk(M, c, HCS_RHS, p, X, KK))
        }
        break;
    default:
#pragma omp parallel for schedule(dynamic, 1)
        for (c = 0; c < M->nch; c++)
        {
            HDFE_COEF_K_DISPATCH(K, hcs_chunk(M, c, HCS_RESIDUAL, p, X, KK))
        }
    }
}

static void hcs_apply(void *ctx, const ST_double *p, ST_double *q)
{
    const hcs_system *M = (const hcs_system *)ctx;
    hcs_run(M, HCS_APPLY, p, NULL, M->K);
    hcs_total(M, M->K, q);
}

/* minv (m) = 1 / the diagonal of S: sum w l^2 less, for each level of B, the
 * squares of the unknown's weighted sums there over the level's own. 0 where
 * nothing is left (an unknown that B explains). Returns 0 or 920. */
static ST_retcode hcs_diagonal(const hcs_system *M, ST_double *minv)
{
    const size_t m = (size_t)M->m;
    int c, failed = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(| : failed)
    for (c = 0; c < M->nch; c++)
    {
        ST_double *diag = M->sums + (size_t)c * m; /* K >= 1 vectors fit */
        ST_double *own = (ST_double *)calloc(2 * m, sizeof(ST_double));
        memset(diag, 0, m * sizeof(ST_double));
        if (!own)
        {
            failed = 1;
            continue;
        }
        ST_double *own_z = own + m;
        for (ST_int f = M->chunk[c]; f < M->chunk[c + 1]; f++)
        {
            const ST_int e0 = M->rowptr[f], e1 = M->rowptr[f + 1];
            for (ST_int e = e0; e < e1; e++)
            {
                const ST_double we = M->w ? M->w[e] : 1.0;
                for (int h = 0; h < M->nk; h++)
                {
                    const ST_double l = M->ld[h] ? M->ld[h][e] : 1.0;
                    const ST_int j = M->at[h][e];
                    diag[j] += we * l * l;
                    own[j] += we * l;
                    if (M->zB)
                        own_z[j] += we * l * M->zB[e];
                }
            }
            for (ST_int e = e0; e < e1; e++)
                for (int h = 0; h < M->nk; h++)
                {
                    const ST_int j = M->at[h][e];
                    /* zeroed at its first row, so taken once */
                    diag[j] -= own[j] * own[j] * M->invB[f];
                    if (M->zB)
                        diag[j] -= own_z[j] * own_z[j] * M->invz[f];
                    own[j] = own_z[j] = 0.0;
                }
        }
        free(own);
    }
    if (failed)
        return 920;
    for (size_t j = 0; j < m; j++)
    {
        ST_double d = 0.0;
        for (c = 0; c < M->nch; c++)
            d += M->sums[(size_t)c * m + j];
        minv[j] = d;
    }
    ST_double top = 0.0;
    for (size_t j = 0; j < m; j++)
        if (minv[j] > top)
            top = minv[j];
    for (size_t j = 0; j < m; j++)
        minv[j] = minv[j] > 1e-14 * top ? 1.0 / minv[j] : 0.0;
    return 0;
}

HDFE_SolveResult hdfe_coef_slope_partial_out(const HDFE_State *S, ST_double *data, ST_int N, ST_int K)
{
    HDFE_SolveResult result = {0, 1, 0};
    if (!data || N != S->N || K < 1)
        return (HDFE_SolveResult){198, 0, 0};
    const int KB = K < HDFE_COEF_KMAX ? (int)K : HDFE_COEF_KMAX;
    hcs_system M;
    ST_double *vec = NULL, *work = NULL;
    ST_retcode rc = hcs_setup(&M, S, KB);
    const size_t m = (size_t)M.m;
    if (!rc)
    {
        vec = (ST_double *)malloc((m + 2 * m * (size_t)KB + 1) * sizeof(ST_double));
        work = (ST_double *)malloc((HDFE_COEF_PCG_WORK(M.m, KB) + 1) * sizeof(ST_double));
        if (!vec || !work)
            rc = 920;
    }
    if (!rc)
        rc = hcs_diagonal(&M, vec);
    ST_double *g = vec ? vec + m : NULL, *beta = g ? g + m * (size_t)KB : NULL;
    for (ST_int k0 = 0; k0 < K && !rc; k0 += KB)
    {
        int first = 0, kb = K - k0 < KB ? (int)(K - k0) : KB;
        ST_int total = 0;
        for (int round = 0; round < HDFE_COEF_ROUNDS && !rc; round++)
        {
            ST_double *col = data + (size_t)(k0 + first) * (size_t)N;
            ST_double f0[HDFE_COEF_KMAX], scale[HDFE_COEF_KMAX];
            unsigned char state[HDFE_COEF_KMAX] = {0};
            ST_int used = 0;
            M.K = kb;
            hcs_run(&M, HCS_RHS, NULL, col, kb);
            hcs_total(&M, kb, g);
            for (int k = 0; k < kb; k++)
            {
                f0[k] = scale[k] = 0.0;
                for (int c = 0; c < M.nch; c++)
                {
                    f0[k] += M.part[(size_t)c * 2 * kb + k];
                    scale[k] += M.part[(size_t)c * 2 * kb + kb + k];
                }
            }
            hdfe_coef_pcg_problem P;
            memset(&P, 0, sizeof(P));
            P.n = M.m;
            P.K = kb;
            P.apply = hcs_apply;
            P.apply_ctx = &M;
            P.minv = vec;
            P.tolerance = S->tolerance;
            P.maxiter = S->maxiter;
            const ST_retcode solve = hdfe_coef_pcg(&P, g, beta, f0, scale, work, state, &used);
            if (solve == 1 || ctools_cancel_requested())
            {
                rc = 1;
                break;
            }
            if (solve)
                result.converged = 0;
            total += used > 1 ? used : 1;
            hcs_run(&M, HCS_RESIDUAL, beta, col, kb);
            if (!hdfe_coef_refine_span(state, kb, &first, &kb))
                break;
        }
        if (total > result.iterations)
            result.iterations = total;
    }
    free(vec);
    free(work);
    hcs_free(&M);
    if (rc)
        return (HDFE_SolveResult){rc, 0, result.iterations};
    if (!result.converged)
        result.status = 430;
    return result;
}
