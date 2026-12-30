/*
 * hdfe_coef_reduced.inc (part of hdfe_coef_multi.c)
 *
 * Three or more fixed effects of which one kept effect is large and the
 * others are small: the small ones are eliminated exactly, and the iteration
 * runs on the large one alone, through the cells it shares with B
 * Part of the ctools Stata plugin suite
 *
 * With B eliminated, hdfe_coef_multi.c iterates on all kept effects stacked
 * and applies S by a sweep over the rows, whatever the effects. For worker,
 * firm and year that is ten million rows per iteration for the sake of twenty
 * years, where the system of worker and firm alone is applied through the 1.4
 * million cells of the workers who changed firm (hdfe_coef.c).
 *
 * Split the kept effects into L, the one with the most levels (nL), and s,
 * all the others (ms levels in all). In blocks
 *
 *     S_LL = N_L - C_LB N_B^-1 C_BL    the system of the two effects B and L
 *     S_Ls = D_L' W M_B D_s            nL x ms, dense
 *     S_ss = D_s' W M_B D_s            ms x ms, dense
 *
 * and with s eliminated (the Schur complement of S_ss)
 *
 *     (S_LL - S_Ls S_ss^+ S_sL) b_L = g_L - S_Ls S_ss^+ g_s
 *     b_s = S_ss^+ (g_s - S_sL b_L).
 *
 * S_LL p is hc2_apply() on the cells of (B, L); the correction is two
 * products with S_Ls and a solve with the Cholesky factor of S_ss per
 * iteration. S_ss is singular (B absorbs a constant over every kept effect):
 * it is factored like the dense S of hcm_dense_factor(), one level of each
 * small effect held at zero and whatever else the data make dependent found
 * by the pivots, which gives a symmetric generalized inverse; the reduced
 * system does not depend on which, because S is positive semidefinite. It is
 * singular and consistent like S itself (a constant over L), which conjugate
 * gradients take as they do for two effects.
 *
 * The stopping rule is that of hdfe_coef.h on the reduced energy. For a
 * given b_L the best b_s leaves the residual sum of squares
 *
 *     E(b_L) = (f0 - g_s' S_ss^+ g_s) - 2 b_L' g_r + b_L' S_r b_L,
 *
 * with g_r and S_r the reduced right-hand side and operator: hdfe_coef_pcg()
 * is given the constant in brackets as f0, so its decreases are those of the
 * residual sum of squares and its potential is the one of the full system at
 * (b_L, b_s(b_L)).
 *
 * Preconditioner: the diagonal of the reduced operator, diag(S_LL) less the
 * rows' quadratic forms in S_ss^+; and for a graph of L that is poorly
 * connected the approximate Cholesky factor of S_LL (hc2_laplacian), after
 * the same probe as for two effects (hdfe_coef.c). Preconditioned with S_LL
 * exactly, the reduced operator has at most ms eigenvalues away from one.
 */

/*
 * When the reduced system is taken (hcr_applies). The numbers are of
 * benchmarks/benchmark_hdfe_coef.c at 10M rows, three columns and 12
 * threads: a million workers of ten rows, 50,000 firms in regions of twenty
 * and overlapping spells of ten years (wfy, wfym and, for other shares of
 * moves and numbers of years, wfyx). A sweep of the rows takes 4.4 ms there,
 * 0.44 ns per row. The rows' times are those of a build with HCR_DISABLE
 * defined, and the times beyond a limit those of a build with that limit
 * defined away.
 */
/* The small effects have at most this many levels in all: the order of the
 * dense S_ss, as HDFE_COEF_MULTI_DENSE_MAX is of the dense S. (A row of S_Ls
 * is solved on the stack once, hcr_coupling. The limits below are met
 * first unless the rows are many.) */
#ifndef HCR_SMALL_LEVELS
#define HCR_SMALL_LEVELS 1000
#endif
/* Rows of the data per entry of S_Ls at least. Every iteration reads S_Ls
 * twice, 0.13 ns per entry, where a sweep of the rows takes about a
 * nanosecond a row: with two entries per row the reduced system is still
 * two to three times as fast as the rows (wfyx with a move in ten rows, 10M
 * rows, three columns, 12 threads: 20 rows per firm and 20 years, an entry
 * per row, 0.62 s on the rows and 0.20 s reduced; 10 rows per firm, two
 * entries per row, 0.86 s and 0.30 s; 2M rows: 0.106 and 0.044 s, 0.130 and
 * 0.063 s). S_Ls then takes 16 bytes per row of the data. With four entries
 * per row (5 rows per firm) it is 1.5 times as fast and takes 32 bytes per
 * row: that is left to the rows. */
#ifndef HCR_COUPLING_ROWS
#define HCR_COUPLING_ROWS 0.5
#endif
/* Rows of the data per entry of S_ss at least: the two solves with its
 * factor per iteration are one thread's, 0.7 ns per entry and column (0.39 ms
 * per iteration with 300 levels), so with an entry per forty rows they stay
 * under a quarter of a sweep */
#ifndef HCR_SOLVE_ROWS
#define HCR_SOLVE_ROWS 40
#endif
/* The cells of (B, L) in levels of B with two or more of them, as a share of
 * the rows a sweep reads, at most. hc2_apply() gathers twice per cell from
 * vectors that do not fit the cache, where a sweep of the rows reads its
 * cells in order: with 14% of the rows such cells (a move in ten rows) an
 * iteration takes 1.2 ms and the design is solved 2.3 times as fast as on
 * the rows; with 49% (a move in two) 2.2 ms and 1.5 times; with 66% 1.2
 * times; with 81% (every row a move) 1.07 times. The cells also take some 40
 * bytes each and 44 per level of B that has them, which the sweep of the
 * rows does without: the rows keep the designs whose gain would be small. */
#ifndef HCR_CELLS_SHARE
#define HCR_CELLS_SHARE 0.5
#endif
/* The assembly of S_ss, S_Ls and the diagonal may cost this many sweeps of
 * the rows, in the products of hcm_sweeps_cost(): it then takes at most a
 * tenth of the forty iterations of a well connected design (15 ms of the
 * 88 ms of wfy; with 100 years 25 ms, and with 300, which this refuses,
 * 120 ms) */
#ifndef HCR_ASSEMBLY_SWEEPS
#define HCR_ASSEMBLY_SWEEPS 4.0
#endif
/* What a cell of (B, L) costs the assembly of S_Ls besides its rows: the
 * rows of its level of B are not in the cache */
#define HCR_CELL_WORK 16.0
/* The estimate reads the first levels of B of every chunk of the system:
 * one in HCR_SAMPLE of them, HCR_SAMPLE_LEVELS at least */
#define HCR_SAMPLE 16
#define HCR_SAMPLE_LEVELS 256
/* How far the count of the cells, once they are made, may exceed what the
 * estimate allowed before the system is given up */
#define HCR_SLACK 1.25
/* Levels of L per block of the products with S_Ls: a block's sums are one
 * thread's, and the blocks are added in order */
#define HCR_BLOCK 512
/* Cells ahead whose rows the assembly of S_Ls asks for */
#ifndef HCR_AHEAD
#define HCR_AHEAD 4
#endif
/* The probe and the budget of the factor, as HDFE_COEF_PROBE_NEED and
 * HDFE_COEF_LAP_* in hdfe_coef.c: an iteration here is one there plus the
 * products with S_Ls */
#define HCR_PROBE_NEED 60
#define HCR_LAP_ITERATIONS 20
#define HCR_LAP_ENTRY_RATE 0.032
#define HCR_LAP_ENTRIES_PER_ROW 16.0

typedef struct
{
    int hL;                                 /* the kept effect that is iterated on */
    int ns;                                 /* the kept effects eliminated with B */
    int hs[HDFE_COEF_MAX_EFFECTS];          /* which, ascending */
    ST_int soff[HDFE_COEF_MAX_EFFECTS + 1]; /* their first levels among the small levels */
    ST_int nL, ms;
    ST_int N;                /* rows of the data */
    ST_double budget, fixed; /* of the assembly, and its part that the cells do not decide */
    /* The cells of (B, L) in the levels of B that meet two or more levels of
     * L, level after level and by level of L within one: the level of B
     * numbered among those levels (cb, 1-based), the level of L (cl,
     * 1-based) and the weight of the cell's rows (cw). mover: the level of B
     * (0-based) of each of the nmove numbered ones. */
    ST_int ncell, nmove;
    ST_int *cb, *cl, *mover;
    ST_double *cw;
    hc2_system M2; /* those cells as its rows: S_LL */
    hcm_kept *kept; /* when non-NULL M2 borrows the plan's graph */
    hc2_sweep W2;
    ST_double *SLs;      /* nL x ms, row-major */
    ST_double *Sss;      /* ms x ms: the factor of S_ss */
    unsigned char *dead; /* ms: its levels held at zero */
    ST_double weakest;   /* its weakest pivot */
    ST_double *minv;     /* nL: 1 / the diagonal of the reduced operator */
    ST_int nblk;         /* blocks of the levels of L */
    size_t pstride;      /* doubles of a block's sums */
    ST_double *part;     /* nblk * pstride */
    ST_double *ts;       /* ms x K: scratch of the operator */
    ST_double *ys;       /* ms x K: S_ss^+ g_s */
    ST_double *gs;       /* ms x K: g_s */
    ST_double *gr;       /* nL x K: the reduced right-hand side */
    hdfe_lap *lap;       /* the factor of S_LL's graph, once an iteration asked for it */
} hcm_reduced;

/* What R owns besides the caller's buffers */
static void hcr_free(hcm_reduced *R)
{
    hdfe_lap_free(R->lap);
    R->lap = NULL;
    if (!R->kept)
        hc2_system_free(&R->M2);
    memset(&R->M2, 0, sizeof(R->M2));
}

/* The distinct levels among the r that start at gl, for a level of B of few
 * rows; the changes of level along the rows, plus one, for a longer one
 * (rows in the order of time: a worker who returns to a firm counts twice) */
static ST_int hcr_cells_of(const ST_int *RESTRICT gl, ST_int r)
{
    ST_int n = 1;
    if (r <= HCM_DISTINCT_SCAN)
    {
        ST_int seen[HCM_DISTINCT_SCAN];
        seen[0] = gl[0];
        for (ST_int i = 1; i < r; i++)
        {
            ST_int x = 0;
            while (x < n && seen[x] != gl[i])
                x++;
            if (x == n)
                seen[n++] = gl[i];
        }
        return n;
    }
    for (ST_int i = 1; i < r; i++)
        n += gl[i] != gl[i - 1];
    return n;
}

/*
 * Whether M is solved through the reduced system, and if so which effect is
 * L (R is filled in; nothing is allocated). It is when
 *   - the kept effects are too many for the dense S, one of them alone is,
 *     and the others together are not (HCR_SMALL_LEVELS);
 *   - S_Ls and S_ss are small beside the rows (HCR_COUPLING_ROWS,
 *     HCR_SOLVE_ROWS);
 *   - few of the rows are cells of (B, L) that link levels of L
 *     (HCR_CELLS_SHARE): the iteration then costs a fraction of a sweep;
 *   - S_ss, S_Ls and the diagonal cost at most HCR_ASSEMBLY_SWEEPS sweeps
 *     to assemble: m^3 / 3 and the products of hcm_dense() for S_ss on the
 *     small effects, nL ms^2 / 2 for the diagonal, and for S_Ls a product
 *     per cell, row of the cell's level of B and small effect.
 * The cells are not known before they are made: they are estimated from a
 * sample of the levels of B (the same levels whatever the thread count),
 * which costs nothing to speak of, and counted before anything is built
 * (hcr_cells).
 */
static int hcr_applies(const hcm_system *M, ST_int K, hcm_reduced *R)
{
    memset(R, 0, sizeof(*R));
#ifdef HCR_DISABLE
    (void)M;
    (void)K;
    return 0;
#else
    const int nk = M->nk;
    if (nk < 2 || M->m <= HDFE_COEF_MULTI_DENSE_MAX || M->nnz_act < 2)
        return 0;
    int hL = 0;
    for (int h = 1; h < nk; h++)
    {
        if (M->nlev[h] > M->nlev[hL])
            hL = h;
    }
    const ST_int nL = M->nlev[hL], ms = M->m - nL;
    if (nL <= HDFE_COEF_MULTI_DENSE_MAX || ms > HCR_SMALL_LEVELS)
        return 0;
    if ((ST_double)nL * (ST_double)ms * HCR_COUPLING_ROWS > (ST_double)M->D.N ||
        (ST_double)ms * (ST_double)ms * HCR_SOLVE_ROWS > (ST_double)M->D.N)
        return 0;
    int ns = 0;
    ST_int at = 0;
    for (int h = 0; h < nk; h++)
    {
        if (h == hL)
            continue;
        R->hs[ns] = h;
        R->soff[ns] = at;
        at += M->nlev[h];
        ns++;
    }
    R->soff[ns] = at;
    R->ns = ns;
    R->hL = hL;
    R->nL = nL;
    R->ms = ms;

    const ST_double budget = hcm_sweeps_cost(M, K, HCR_ASSEMBLY_SWEEPS);
    const ST_double far = ms > HCM_DENSE_NEAR_LEVELS ? HCM_DENSE_FAR : 1.0;
    const ST_double fixed = (ST_double)ms * ms * ms / 3.0 +
                            far * (ST_double)M->nnz_act * (0.5 * ns * (ns + 1)) +
                            0.5 * (ST_double)nL * (ST_double)ms * (ST_double)ms;
    R->budget = budget;
    R->fixed = fixed;
    if (fixed > budget)
        return 0;

    /* the sample: rows, cells in levels of B with two or more, cells times
     * rows of those, and the rank-one products of S_ss (every row another
     * level of every small effect). Whole numbers: their sums do not depend
     * on the order. */
    const int nch = M->nch;
    const ST_int *rowptr = M->rowptr;
    const ST_int *RESTRICT gl = M->gk[hL];
    long long rows = 0, cells = 0, pairs = 0, dense = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : rows, cells, pairs, dense)             \
    if (nch > 1 && M->nnz_act > HDFE_COEF_PARALLEL_MIN)
    for (int c = 0; c < nch; c++)
    {
        const ST_int lo = M->ch_act[c], levels = M->ch_act[c + 1] - lo;
        ST_int take = levels / HCR_SAMPLE;
        if (take < HCR_SAMPLE_LEVELS)
            take = levels < HCR_SAMPLE_LEVELS ? levels : HCR_SAMPLE_LEVELS;
        for (ST_int a = lo; a < lo + take; a++)
        {
            const ST_int f = M->act[a], e0 = rowptr[f], r = rowptr[f + 1] - e0;
            const ST_int met = hcr_cells_of(gl + e0, r);
            long long d = 0;
            for (int x = 0; x < ns; x++)
                d += r < M->nlev[R->hs[x]] ? r : M->nlev[R->hs[x]];
            rows += r;
            dense += d * (d + 1) / 2;
            if (met >= 2)
            {
                cells += met;
                pairs += (long long)met * r;
            }
        }
    }
    if (rows < 1 || (ST_double)cells > HCR_CELLS_SHARE * (ST_double)rows)
        return 0;
    const ST_double scale = (ST_double)M->nnz_act / (ST_double)rows;
    R->fixed = fixed + scale * (ST_double)dense;
    const ST_double cost =
        R->fixed + scale * ((ST_double)ns * (ST_double)pairs + HCR_CELL_WORK * (ST_double)cells);
    return cost <= budget;
#endif
}

/* The factor of S_ss for M's weights: hcm_dense() on a view of the system
 * that keeps the small effects only, then as hcm_dense_factor() */
static ST_retcode hcr_small_factor(hcm_reduced *R, const hcm_system *M, hdfe_coef_buf *buf)
{
    const ST_int ms = R->ms;
    const int ns = R->ns;
    hcm_system V;
    memset(&V, 0, sizeof(V));
    V.D = M->D;
    V.D.nk = ns;
    V.D.m = ms;
    V.nk = ns;
    V.m = ms;
    for (int x = 0; x < ns; x++)
    {
        V.D.lvk[x] = M->D.lvk[R->hs[x]];
        V.D.off[x] = R->soff[x];
        V.nlev[x] = M->nlev[R->hs[x]];
        V.gk[x] = M->gk[R->hs[x]];
    }
    V.D.off[ns] = ms;
    V.rowptr = M->rowptr;
    V.gw = M->gw;
    V.invB = M->invB;
    V.nact = M->nact;
    V.nnz_act = M->nnz_act;
    V.rows2 = M->rows2;
    V.act = M->act;
    V.nch = M->nch;
    V.ch_act = M->ch_act;

    ST_double *Sss = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_R_SSS],
                                                    (size_t)ms * (size_t)ms * sizeof(ST_double));
    unsigned char *dead = (unsigned char *)hdfe_coef_buf_get(&buf[HCM_BUF_R_DEAD], (size_t)ms);
    unsigned char *pin = (unsigned char *)hdfe_coef_buf_get(&buf[HCM_BUF_R_PIN], (size_t)ms);
    R->Sss = Sss;
    R->dead = dead;
    if (!Sss || !dead || !pin)
        return 920;
    ST_retcode rc = hcm_dense(&V, Sss, buf);
    if (rc)
        return rc;
    /* one level of each small effect by name, as hcm_dense_factor() */
    memset(pin, 0, (size_t)ms);
    for (int x = 0; x < ns; x++)
    {
        for (ST_int j = R->soff[x + 1] - 1; j >= R->soff[x]; j--)
        {
            if (Sss[(size_t)j * ms + j] > 0.0)
            {
                pin[j] = 1;
                break;
            }
        }
    }
    return hdfe_coef_chol_factor(Sss, ms, pin, dead, &R->weakest);
}

/* The number of distinct levels among the r that start at gl. pairs: r
 * entries of scratch when r > HCM_DISTINCT_SCAN. */
static ST_int hcr_level_count(const ST_int *RESTRICT gl, ST_int r, hcm_pair *RESTRICT pairs)
{
    ST_int n = 1;
    if (r <= HCM_DISTINCT_SCAN)
    {
        ST_int seen[HCM_DISTINCT_SCAN];
        seen[0] = gl[0];
        for (ST_int i = 1; i < r; i++)
        {
            ST_int x = 0;
            while (x < n && seen[x] != gl[i])
                x++;
            if (x == n)
                seen[n++] = gl[i];
        }
        return n;
    }
    for (ST_int i = 0; i < r; i++)
    {
        pairs[i].level = gl[i];
        pairs[i].at = i;
    }
    qsort(pairs, (size_t)r, sizeof(hcm_pair), hcm_pair_cmp);
    for (ST_int i = 1; i < r; i++)
        n += pairs[i].level != pairs[i - 1].level;
    return n;
}

/* Those levels in ascending order (lev) and the weight of each one's rows
 * (u; wf NULL: their number), a level's rows added in their order. Returns
 * their number, hcr_level_count()'s. */
static ST_int hcr_level_cells(const ST_int *RESTRICT gl, const ST_double *RESTRICT wf, ST_int r,
                              hcm_pair *RESTRICT pairs, ST_int *RESTRICT lev, ST_double *RESTRICT u)
{
    ST_int n = 0;
    if (r <= HCM_DISTINCT_SCAN)
    {
        for (ST_int i = 0; i < r; i++)
        {
            const ST_int l = gl[i];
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
        for (ST_int x = 1; x < n; x++)
        {
            const ST_int l = lev[x];
            const ST_double w = u[x];
            ST_int y = x;
            while (y > 0 && lev[y - 1] > l)
            {
                lev[y] = lev[y - 1];
                u[y] = u[y - 1];
                y--;
            }
            lev[y] = l;
            u[y] = w;
        }
        return n;
    }
    for (ST_int i = 0; i < r; i++)
    {
        pairs[i].level = gl[i];
        pairs[i].at = i;
    }
    qsort(pairs, (size_t)r, sizeof(hcm_pair), hcm_pair_cmp);
    for (ST_int s0 = 0; s0 < r;)
    {
        ST_int t = s0;
        ST_double w = 0.0;
        while (t < r && pairs[t].level == pairs[s0].level)
        {
            w += wf ? wf[pairs[t].at] : 1.0;
            t++;
        }
        lev[n] = pairs[s0].level;
        u[n++] = w;
        s0 = t;
    }
    return n;
}

/*
 * The cells of (B, L) that link levels of L (R->cb, cl, cw, mover), from the
 * rows grouped by B. A level of B that meets one level of L links nothing:
 * it adds nothing to S_LL or to S_Ls, and is left out here, so that the
 * two-effect system made of the cells neither stores nor sweeps it. Counted
 * per chunk of the system first, which settles where every chunk writes and
 * gives the count that hcr_applies() estimated: *taken is 0 when the cells
 * are too many after all, or none. Returns 0 or 920.
 */
static ST_retcode hcr_cells(hcm_reduced *R, const hcm_system *M, hdfe_coef_buf *buf, int *taken)
{
    const int nch = M->nch;
    const ST_int *rowptr = M->rowptr;
    const ST_int *RESTRICT gl = M->gk[R->hL];
    const ST_double *RESTRICT gw = M->gw;
    const int par = nch > 1 && M->nnz_act > HDFE_COEF_PARALLEL_MIN;
    *taken = 0;
    hcm_kept *T = R->kept;
    if (T && T->short_rows && T->reduced_graph.C.rowptr)
    {
        /* The budget can differ for another batch width. Rerun the
         * decision using exactly the original cell and work counts. */
        const hc2_system *G = &T->reduced_graph;
        const ST_double cells = (ST_double)G->N;
        if (R->fixed + (ST_double)R->ns * (ST_double)T->reduced_work + HCR_CELL_WORK * cells >
            HCR_SLACK * R->budget)
            return 0;
        R->ncell = G->N;
        R->nmove = G->nB;
        R->cb = (ST_int *)buf[HCM_BUF_R_CB].p;
        R->cl = (ST_int *)buf[HCM_BUF_R_CL].p;
        R->cw = (ST_double *)buf[HCM_BUF_R_CW].p;
        R->mover = (ST_int *)buf[HCM_BUF_R_MOVER].p;
        /* Only workers who moved contribute. Keep the cell summation
         * order of hcr_level_cells, including the first assignment. */
#pragma omp parallel for schedule(dynamic, 256) if (par)
        for (ST_int l = 0; l < G->nB; l++)
        {
            const ST_int f = R->mover[l], e0 = rowptr[f], r = rowptr[f + 1] - e0;
            const ST_int at = G->C.rowptr[l];
            hcr_level_cells(gl + e0, gw ? gw + e0 : NULL, r, NULL, R->cl + at, R->cw + at);
        }
        *taken = 1;
        return 0;
    }
    /* per chunk: its cells and levels (then where they start), and the
     * scratch that its longest level needs */
    const size_t nc = (size_t)nch + 1;
    long long *count = (long long *)calloc(3 * nc, sizeof(long long));
    if (!count)
        return 920;
    long long *ncell = count, *nmove = count + nc, *spot = count + 2 * nc;
#pragma omp parallel for schedule(dynamic, 1) if (par)
    for (int c = 0; c < nch; c++)
    {
        ST_int longest = 0;
        for (ST_int a = M->ch_act[c]; a < M->ch_act[c + 1]; a++)
        {
            const ST_int r = rowptr[M->act[a] + 1] - rowptr[M->act[a]];
            if (r > longest)
                longest = r;
        }
        spot[c + 1] = longest > HCM_DISTINCT_SCAN ? longest : 0;
    }
    for (int c = 0; c < nch; c++)
        spot[c + 1] += spot[c];
    hcm_pair *pairs = NULL;
    if (spot[nch] > 0)
    {
        pairs = (hcm_pair *)malloc((size_t)spot[nch] * sizeof(hcm_pair));
        if (!pairs)
        {
            free(count);
            return 920;
        }
    }
    long long work = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : work) if (par)
    for (int c = 0; c < nch; c++)
    {
        hcm_pair *RESTRICT mine = pairs ? pairs + spot[c] : NULL;
        long long cells = 0, levels = 0;
        for (ST_int a = M->ch_act[c]; a < M->ch_act[c + 1]; a++)
        {
            const ST_int f = M->act[a], e0 = rowptr[f], r = rowptr[f + 1] - e0;
            /* most levels of B stay with one level of L */
            ST_int i = 1;
            while (i < r && gl[e0 + i] == gl[e0])
                i++;
            if (i == r)
                continue;
            const ST_int n = hcr_level_count(gl + e0, r, mine);
            cells += n;
            levels++;
            work += (long long)n * r;
        }
        ncell[c + 1] = cells;
        nmove[c + 1] = levels;
    }
    for (int c = 0; c < nch; c++)
    {
        ncell[c + 1] += ncell[c];
        nmove[c + 1] += nmove[c];
    }
    const ST_double cells = (ST_double)ncell[nch];
    HDFE_TRACE_T0();
    HDFE_TRACE("hcr count: %lld cells in %lld levels, of %d rows", ncell[nch], nmove[nch],
               (int)M->nnz_act);
    if (ncell[nch] < 2 || ncell[nch] > 2147483647LL ||
        cells > HCR_SLACK * HCR_CELLS_SHARE * (ST_double)M->nnz_act ||
        R->fixed + (ST_double)R->ns * (ST_double)work + HCR_CELL_WORK * cells >
            HCR_SLACK * R->budget)
    {
        free(count);
        free(pairs);
        return 0;
    }
    if (T)
    {
        T->reduced_work = work;
        T->short_rows = spot[nch] == 0;
    }
    R->ncell = (ST_int)ncell[nch];
    R->nmove = (ST_int)nmove[nch];
    R->cb = (ST_int *)hdfe_coef_buf_get(&buf[HCM_BUF_R_CB], (size_t)R->ncell * sizeof(ST_int));
    R->cl = (ST_int *)hdfe_coef_buf_get(&buf[HCM_BUF_R_CL], (size_t)R->ncell * sizeof(ST_int));
    R->cw =
        (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_R_CW], (size_t)R->ncell * sizeof(ST_double));
    R->mover =
        (ST_int *)hdfe_coef_buf_get(&buf[HCM_BUF_R_MOVER], (size_t)R->nmove * sizeof(ST_int));
    if (!R->cb || !R->cl || !R->cw || !R->mover)
    {
        free(count);
        free(pairs);
        return 920;
    }
    ST_int *RESTRICT cb = R->cb, *RESTRICT cl = R->cl, *RESTRICT mover = R->mover;
    ST_double *RESTRICT cw = R->cw;
#pragma omp parallel for schedule(dynamic, 1) if (par)
    for (int c = 0; c < nch; c++)
    {
        hcm_pair *RESTRICT mine = pairs ? pairs + spot[c] : NULL;
        ST_int at = (ST_int)ncell[c], level = (ST_int)nmove[c];
        for (ST_int a = M->ch_act[c]; a < M->ch_act[c + 1]; a++)
        {
            const ST_int f = M->act[a], e0 = rowptr[f], r = rowptr[f + 1] - e0;
            /* most levels of B stay with one level of L */
            ST_int i = 1;
            while (i < r && gl[e0 + i] == gl[e0])
                i++;
            if (i == r)
                continue;
            const ST_int n =
                hcr_level_cells(gl + e0, gw ? gw + e0 : NULL, r, mine, cl + at, cw + at);
            mover[level++] = f;
            for (ST_int x = 0; x < n; x++)
                cb[at + x] = level;
            at += n;
        }
    }
    free(count);
    free(pairs);
    *taken = 1;
    return 0;
}

/*
 * S_Ls and the diagonal of the reduced operator (R->SLs, R->minv). Per cell
 * (b, f), of weight c, every row i of the cell's level b of B adds
 *
 *     w_i ([L(i) = f] - c / n_b)
 *
 * to the entry of f and the row's level of each small effect. The cells are
 * taken by level of L: row f of S_Ls is one thread's, its terms added in
 * the order of the levels of B and of their rows, so nothing is private and
 * the sums do not depend on the thread count. With the row in the cache, its
 * quadratic form in S_ss^+ comes off the diagonal of S_LL.
 */
static ST_retcode hcr_coupling(hcm_reduced *R, const hcm_system *M, hdfe_coef_buf *buf)
{
    const hc2_system *M2 = &R->M2;
    const ST_int nL = R->nL, ms = R->ms, ncell = R->ncell;
    const int ns = R->ns;
    HDFE_TRACE_T0();
    R->SLs = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_R_SLS],
                                            (size_t)nL * (size_t)ms * sizeof(ST_double));
    R->minv = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_R_MINV], (size_t)nL * sizeof(ST_double));
    ST_int *RESTRICT crow =
        (ST_int *)hdfe_coef_buf_get(&buf[HCM_BUF_R_CROW], (size_t)ncell * sizeof(ST_int));
    ST_double *RESTRICT cval =
        (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_R_CVAL], (size_t)ncell * sizeof(ST_double));
    if (!R->SLs || !R->minv || !crow || !cval)
        return 920;
    /* the cells by level of L, each with its level of B and its weight */
    ST_int *cptr = NULL, *dest = NULL;
    int sorted = 0;
    if (R->kept && R->kept->by_level)
    {
        cptr = R->kept->by_level;
        dest = R->kept->by_dest;
    }
    else
    {
        ST_retcode rc = hdfe_coef_group_rows(ncell, R->cl, nL, NULL, 0, &cptr, &dest, &sorted, NULL);
        if (rc)
            return rc;
        if (R->kept)
        {
            R->kept->by_level = cptr;
            R->kept->by_dest = dest;
        }
    }
    {
        const ST_int *RESTRICT cb = R->cb, *RESTRICT mover = R->mover;
        const ST_double *RESTRICT cw = R->cw;
#pragma omp parallel for schedule(static) if (ncell > HDFE_COEF_PARALLEL_MIN)
        for (ST_int e = 0; e < ncell; e++)
        {
            const ST_int at = dest ? dest[e] : e;
            crow[at] = mover[cb[e] - 1];
            cval[at] = cw[e];
        }
    }
    if (!R->kept)
        free(dest);
    HDFE_TRACE("hcr cells by level of L");

    const ST_int *RESTRICT rowptr = M->rowptr;
    const ST_int *RESTRICT gl = M->gk[R->hL], *RESTRICT g0 = M->gk[R->hs[0]];
    const ST_double *RESTRICT gw = M->gw, *RESTRICT invB = M->invB;
    const ST_double *RESTRICT Sss = R->Sss;
    const unsigned char *RESTRICT dead = R->dead;
    ST_double *RESTRICT SLs = R->SLs, *RESTRICT minv = R->minv;
    const ST_int nblk = (nL + 63) / 64;
#pragma omp parallel for schedule(dynamic, 4) if ((size_t)ncell + (size_t)nL * (size_t)ms >        \
                                                      HDFE_COEF_PARALLEL_MIN)
    for (ST_int blk = 0; blk < nblk; blk++)
    {
        ST_double v[HCR_SMALL_LEVELS];
        const ST_int f1 = nL - blk * 64 > 64 ? (blk + 1) * 64 : nL;
        for (ST_int f = blk * 64; f < f1; f++)
        {
            ST_double *RESTRICT row = SLs + (size_t)f * ms;
            const ST_int c1 = cptr[f + 1];
            memset(row, 0, (size_t)ms * sizeof(ST_double));
            for (ST_int ce = cptr[f]; ce < c1; ce++)
            {
                /* the rows of a cell's level of B lie anywhere: where they
                 * start is asked for early, then the rows themselves (the
                 * cells of the next levels of L follow this one's) */
                if (ce + 2 * HCR_AHEAD < ncell)
                    HDFE_COEF_PREFETCH_READ(rowptr + crow[ce + 2 * HCR_AHEAD]);
                if (ce + HCR_AHEAD < ncell)
                {
                    const ST_int ahead = rowptr[crow[ce + HCR_AHEAD]];
                    HDFE_COEF_PREFETCH_READ(gl + ahead);
                    HDFE_COEF_PREFETCH_READ(g0 + ahead);
                    if (gw)
                        HDFE_COEF_PREFETCH_READ(gw + ahead);
                }
                const ST_int b = crow[ce];
                const ST_int e0 = rowptr[b], e1 = rowptr[b + 1];
                const ST_double share = cval[ce] * invB[b];
                for (int x = 0; x < ns; x++)
                {
                    const ST_int *RESTRICT gx = M->gk[R->hs[x]];
                    ST_double *RESTRICT rx = row + R->soff[x] - 1;
                    for (ST_int e = e0; e < e1; e++)
                    {
                        const ST_double in = gl[e] == f + 1 ? 1.0 : 0.0;
                        rx[gx[e]] += (gw ? gw[e] : 1.0) * (in - share);
                    }
                }
            }
            /* v = R^-1 (row), R the factor of S_ss: the row's quadratic form
             * in S_ss^+ is v'v */
            ST_double corr = 0.0;
            for (ST_int i = 0; i < ms; i++)
            {
                if (dead[i])
                {
                    v[i] = 0.0;
                    continue;
                }
                const ST_double *RESTRICT Li = Sss + (size_t)i * ms;
                ST_double sum = row[i];
                for (ST_int j = 0; j < i; j++)
                    sum -= Li[j] * v[j];
                v[i] = sum / Li[i];
                corr += v[i] * v[i];
            }
            /* guarded as the diagonal of two effects (hc2_setup) */
            const ST_double d = M2->diag[f] - corr;
            minv[f] = (d > 1e-12 * M2->nSw[f] && d > 0.0) ? 1.0 / d : 0.0;
        }
    }
    if (!R->kept)
        free(cptr);
    HDFE_TRACE("hcr coupling and diagonal");
    return 0;
}

/*
 * The reduced system of M for its weights, after hcr_applies(): the cells
 * of (B, L) and their two-effect system, the factor of S_ss, S_Ls and the
 * preconditioner's diagonal. *taken is 0 when the cells, once counted, are
 * too many after all (the estimate was of a sample): nothing of M was
 * changed, and the caller goes on as if hcr_applies() had declined. The
 * arrays are the buffers' (HCM_BUF_R_*). A plan owns the two-effect
 * system when present, otherwise R owns it. Returns 0, 1, 198 or 920.
 */
static ST_retcode hcr_build(hcm_reduced *R, const hcm_system *M, hdfe_coef_buf *buf, int *taken)
{
    *taken = 0;
    R->N = M->D.N;
    HDFE_TRACE_T0();
    int few = 0;
    ST_retcode rc = hcr_cells(R, M, buf, &few);
    if (rc || !few)
        return rc;
    HDFE_TRACE("hcr cells");
    /* The cells are its rows: grouped by B, the levels of L ascending within
     * a level of B, so they are taken as they are */
    if (R->kept)
    {
        hcm_kept *T = R->kept;
        rc = hc2_refresh_cells(&T->reduced_graph, R->ncell, R->cb, R->nmove, R->cl, R->nL,
                               R->cw, &T->reduced_perm, &T->reduced_scratch);
        if (rc)
            return rc;
        R->M2 = T->reduced_graph;
    }
    else if ((rc = hc2_system_build_levels(&R->M2, R->ncell, R->cb, R->nmove, R->cl, R->nL,
                                           R->cw, 1)))
        return rc;
    HDFE_TRACE("hcr two-effect system: nL=%d ms=%d cells=%d levels=%d", (int)R->nL, (int)R->ms,
               (int)R->M2.C.nnz, (int)R->nmove);
    if (ctools_cancel_requested())
        return 1;
    if ((rc = hcr_small_factor(R, M, buf)))
        return rc;
    HDFE_TRACE("hcr small factor, weakest %.2e", R->weakest);
    if (ctools_cancel_requested())
        return 1;
    if ((rc = hcr_coupling(R, M, buf)))
        return rc;
    *taken = 1;
    return 0;
}

/* The scratch of the solves for batches of up to KB columns */
static ST_retcode hcr_scratch(hcm_reduced *R, int KB, hdfe_coef_buf *buf)
{
    const size_t small = (size_t)R->ms * (size_t)KB;
    R->nblk = (R->nL + HCR_BLOCK - 1) / HCR_BLOCK;
    R->pstride = small + HDFE_COEF_PAD;
    ST_double *sweep = (ST_double *)hdfe_coef_buf_get(
        &buf[HCM_BUF_R_SWEEP], (hc2_sweep_doubles(&R->M2, KB) + 1) * sizeof(ST_double));
    ST_double *sm = (ST_double *)hdfe_coef_buf_get(
        &buf[HCM_BUF_R_SMALL], (3 * small + (size_t)R->nblk * R->pstride) * sizeof(ST_double));
    R->gr = (ST_double *)hdfe_coef_buf_get(&buf[HCM_BUF_R_RHS],
                                           (size_t)R->nL * (size_t)KB * sizeof(ST_double));
    if (!sweep || !sm || !R->gr)
        return 920;
    /* whichever of the two the sweep of M2 uses */
    R->W2.M = &R->M2;
    R->W2.buf = sweep;
    R->W2.tB = sweep;
    R->ts = sm;
    R->ys = sm + small;
    R->gs = sm + 2 * small;
    R->part = sm + 3 * small;
    return 0;
}

/* t (K x ms, column k from t + k * ms; zeroed here) = the levels f0..f1-1's
 * part of S_sL p, levels in order */
HDFE_COEF_KERNEL void hcr_small_block(const ST_double *RESTRICT SLs, const ST_int ms, ST_int f0,
                                      ST_int f1, const ST_double *RESTRICT p, ST_double *RESTRICT t,
                                      const int K)
{
    memset(t, 0, (size_t)ms * K * sizeof(ST_double));
    for (ST_int f = f0; f < f1; f++)
    {
        const ST_double *RESTRICT row = SLs + (size_t)f * ms;
        const ST_double *RESTRICT pf = p + (size_t)f * K;
        for (int k = 0; k < K; k++)
        {
            const ST_double pk = pf[k];
            ST_double *RESTRICT tk = t + (size_t)k * ms;
            for (ST_int s = 0; s < ms; s++)
                tk[s] += row[s] * pk;
        }
    }
}

/* out (ms x K) = S_sL p, p being nL x K: blocks of levels, added in order */
static void hcr_small_product(const hcm_reduced *R, const ST_double *p, ST_double *out, int K)
{
    const ST_int nL = R->nL, ms = R->ms, nblk = R->nblk;
    const size_t stride = R->pstride;
    ST_double *part = R->part;
#pragma omp parallel for schedule(dynamic, 1)                                                      \
    if (nblk > 1 && (size_t)nL * (size_t)ms * (size_t)K > HDFE_COEF_PARALLEL_MIN)
    for (ST_int blk = 0; blk < nblk; blk++)
    {
        const ST_int f0 = blk * HCR_BLOCK, f1 = nL - f0 > HCR_BLOCK ? f0 + HCR_BLOCK : nL;
        HDFE_COEF_K_DISPATCH(
            K, hcr_small_block(R->SLs, ms, f0, f1, p, part + (size_t)blk * stride, KK))
    }
    for (ST_int s = 0; s < ms; s++)
    {
        for (int k = 0; k < K; k++)
        {
            ST_double acc = 0.0;
            for (ST_int blk = 0; blk < nblk; blk++)
                acc += part[(size_t)blk * stride + (size_t)k * ms + s];
            out[(size_t)s * K + k] = acc;
        }
    }
}

/* q[f] -= S_Ls[f, .] y for the levels f0..f1-1 (y: ms x K) */
HDFE_COEF_KERNEL void hcr_large_block(const ST_double *RESTRICT SLs, const ST_int ms, ST_int f0,
                                      ST_int f1, const ST_double *RESTRICT y, ST_double *RESTRICT q,
                                      const int K)
{
    for (ST_int f = f0; f < f1; f++)
    {
        const ST_double *RESTRICT row = SLs + (size_t)f * ms;
        ST_double acc[HDFE_COEF_KMAX];
        for (int k = 0; k < K; k++)
            acc[k] = 0.0;
        for (ST_int s = 0; s < ms; s++)
        {
            const ST_double v = row[s];
            const ST_double *RESTRICT ysk = y + (size_t)s * K;
            for (int k = 0; k < K; k++)
                acc[k] += v * ysk[k];
        }
        ST_double *RESTRICT qf = q + (size_t)f * K;
        for (int k = 0; k < K; k++)
            qf[k] -= acc[k];
    }
}

/* q -= S_Ls y */
static void hcr_large_subtract(const hcm_reduced *R, const ST_double *y, ST_double *q, int K)
{
    const ST_int nL = R->nL, ms = R->ms, nblk = R->nblk;
#pragma omp parallel for schedule(dynamic, 1)                                                      \
    if (nblk > 1 && (size_t)nL * (size_t)ms * (size_t)K > HDFE_COEF_PARALLEL_MIN)
    for (ST_int blk = 0; blk < nblk; blk++)
    {
        const ST_int f0 = blk * HCR_BLOCK, f1 = nL - f0 > HCR_BLOCK ? f0 + HCR_BLOCK : nL;
        HDFE_COEF_K_DISPATCH(K, hcr_large_block(R->SLs, ms, f0, f1, y, q, KK))
    }
}

/* q = (S_LL - S_Ls S_ss^+ S_sL) p; ctx is the hcm_reduced, its W2.K the
 * columns */
static void hcr_apply(void *ctx, const ST_double *p, ST_double *q)
{
    hcm_reduced *R = (hcm_reduced *)ctx;
    const int K = R->W2.K;
    hc2_apply(&R->W2, p, q);
    hcr_small_product(R, p, R->ts, K);
    hdfe_coef_chol_solve(R->Sss, R->ms, R->dead, R->ts, K);
    hcr_large_subtract(R, R->ts, q, K);
}

/* hdfe_coef_pcg_problem.escalate of the probe, as hc2_probe_escalate(): the
 * factor of S_LL's graph within the budget that the iterations the diagonal
 * is expected to need pay for */
typedef struct
{
    hcm_reduced *R;
    ST_retcode rc;
    double declined;
} hcr_probe;

static int hcr_probe_escalate(void *ctx, ST_double need)
{
    hcr_probe *E = (hcr_probe *)ctx;
    const hc2_system *M2 = &E->R->M2;
    double most = HCR_LAP_ENTRIES_PER_ROW * (double)E->R->N;
    if (need < 1e9)
    {
        const double pays = HCR_LAP_ENTRY_RATE * (need - HCR_LAP_ITERATIONS) * (double)M2->nnz_act;
        if (pays < most)
            most = pays;
    }
    if (!(most >= 2.0) || most <= E->declined)
        return 0;
    int oversize = 0;
    HDFE_TRACE_T0();
    E->R->lap = hc2_laplacian(M2, (size_t)most, &oversize);
    HDFE_TRACE("hcr factor for %.0f iterations expected: budget %.0f entries, %s", need, most,
               E->R->lap ? "made" : oversize ? "too large" : "none");
    if (!E->R->lap)
    {
        if (!oversize && ctools_cancel_requested())
        {
            E->rc = 1; /* Break during the factorization */
            return 1;
        }
        /* the factor is optional: without memory for it the diagonal goes
         * on, and no later review tries again */
        E->declined = oversize ? most : HUGE_VAL;
        return 0;
    }
    return 1;
}

/*
 * One round of a batch of kb columns: from the stacked right-hand side g
 * (m x kb) to the stacked coefficients beta, with f0 and scale as
 * hdfe_coef_pcg() takes them and state as it leaves it. D: the layout of the
 * stack. *solve is the iteration's status (0, or 430 with the last iterate in
 * beta). Returns 0 or 1 (Break).
 */
static ST_retcode hcr_solve(hcm_reduced *R, const hdfe_coef_rows *D, const HDFE_State *S, int kb,
                            const ST_double *g, ST_double *beta, const ST_double *f0,
                            const ST_double *scale, ST_double *pcg, unsigned char *state,
                            ST_int *iterations, ST_retcode *solve)
{
    const ST_int nL = R->nL, ms = R->ms;
    const size_t small = (size_t)ms * (size_t)kb;
    ST_double *gs = R->gs, *ys = R->ys, *ts = R->ts, *gr = R->gr;
    ST_double *bL = beta + (size_t)D->off[R->hL] * kb;
    ST_double reduced[HDFE_COEF_KMAX];
    R->W2.K = kb;
    HDFE_TRACE_T0();

    /* y = S_ss^+ g_s; what the small effects explain by themselves comes
     * off f0, and S_Ls y off g_L */
    for (int x = 0; x < R->ns; x++)
        memcpy(gs + (size_t)R->soff[x] * kb, g + (size_t)D->off[R->hs[x]] * kb,
               (size_t)(R->soff[x + 1] - R->soff[x]) * kb * sizeof(ST_double));
    memcpy(ys, gs, small * sizeof(ST_double));
    hdfe_coef_chol_solve(R->Sss, ms, R->dead, ys, kb);
    for (int k = 0; k < kb; k++)
    {
        ST_double explained = 0.0;
        for (ST_int s = 0; s < ms; s++)
            explained += gs[(size_t)s * kb + k] * ys[(size_t)s * kb + k];
        if (!(explained > 0.0))
            explained = 0.0;
        reduced[k] = f0[k] > explained ? f0[k] - explained : 0.0;
    }
    memcpy(gr, g + (size_t)D->off[R->hL] * kb, (size_t)nL * kb * sizeof(ST_double));
    hcr_large_subtract(R, ys, gr, kb);
    HDFE_TRACE("hcr reduced right-hand side");

    {
        hc2_lap_ctx lap_ctx = {R->lap, nL, kb};
        hdfe_coef_pcg_problem P = {nL,         kb, hcr_apply, R, NULL, NULL, R->minv, S->tolerance,
                                   S->maxiter, 0,  0,         0, NULL, NULL, 0, NULL, NULL};
        ST_int used = 0;
        int resume = R->lap != NULL;
        *solve = 430;
        *iterations = 0;
        if (!R->lap)
        {
            /* a short run on the diagonal settles well connected data; one
             * that is expected to take long is left for the factor of S_LL
             * when that fits its budget (hc2_solve) */
            const int probe = S->maxiter > HDFE_COEF_PROBE_ITERATIONS;
            hcr_probe E = {R, 0, 0.0};
            if (probe)
            {
                P.maxiter = HDFE_COEF_PROBE_EARLY;
                P.review = HDFE_COEF_PROBE_ITERATIONS - HDFE_COEF_PROBE_EARLY;
                P.extend = S->maxiter - HDFE_COEF_PROBE_EARLY;
                P.predict = HCR_PROBE_NEED;
                P.escalate = hcr_probe_escalate;
                P.escalate_ctx = &E;
            }
            *solve = hdfe_coef_pcg(&P, gr, bL, reduced, scale, pcg, state, &used);
            *iterations = used;
            HDFE_TRACE("hcr pcg plain: %d iterations (rc %d, factor %s)", (int)used, (int)*solve,
                       R->lap ? "made" : "none");
            P.extend = 0;
            P.review = 0;
            P.predict = 0;
            P.escalate = NULL;
            if (E.rc)
                return E.rc;
            /* stopped at a judgement of the probe for the factor */
            if (*solve == 430 && R->lap)
            {
                lap_ctx.L = R->lap;
                P.warm = 1;
                resume = 1;
            }
        }
        if (resume && *solve == 430)
        {
            P.precond = hc2_lap_apply;
            P.precond_ctx = &lap_ctx;
            P.minv = NULL;
            P.maxiter = S->maxiter - *iterations > 0 ? S->maxiter - *iterations : 1;
            *solve = hdfe_coef_pcg(&P, gr, bL, reduced, scale, pcg, state, &used);
            *iterations += used;
            HDFE_TRACE("hcr pcg factor: %d iterations, %zu entries", (int)used,
                       hdfe_lap_entries(R->lap));
        }
        if (*solve == 1)
            return 1;
    }

    /* b_s = S_ss^+ (g_s - S_sL b_L), to its place in the stack */
    hcr_small_product(R, bL, ts, kb);
    for (size_t j = 0; j < small; j++)
        ts[j] = gs[j] - ts[j];
    hdfe_coef_chol_solve(R->Sss, ms, R->dead, ts, kb);
    for (int x = 0; x < R->ns; x++)
        memcpy(beta + (size_t)D->off[R->hs[x]] * kb, ts + (size_t)R->soff[x] * kb,
               (size_t)(R->soff[x + 1] - R->soff[x]) * kb * sizeof(ST_double));

    /* The solves with the factor of S_ss carry their own rounding, relative
     * to what they explain and growing with its weakest pivot: a column the
     * iteration took for finished is solved once more from its residuals
     * when the direct solve of all of S would be (hdfe_coef_direct_state) */
    {
        unsigned char direct[HDFE_COEF_KMAX];
        hdfe_coef_direct_state(D->m, kb, g, beta, f0, scale, S->tolerance, R->weakest, direct);
        for (int k = 0; k < kb; k++)
        {
            if (state[k] == HDFE_COEF_COLUMN_CONVERGED && direct[k] == HDFE_COEF_COLUMN_ROUNDING)
                state[k] = HDFE_COEF_COLUMN_ROUNDING;
        }
    }
    return 0;
}
