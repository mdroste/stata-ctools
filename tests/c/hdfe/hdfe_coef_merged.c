/* Two effects with S written out (hdfe_coef.c): the stored entries against
 * the sweep over the cells, the residuals against the dense factor, a plan
 * and the two-step call against the one-shot call bit for bit, every
 * allocation failure, and the same bits on one thread and on four. */
/* S is written out from five kept levels on (1,001 in the plugin), so that
 * small designs take the path */
#define HC2_MERGED_MIN_LEVELS 4
#include "../support/newcommands_mock.h"
void ctools_msg(const char *m, const char *f, ...)
{
    (void)m;
    (void)f;
}
#include "ctools_hdfe_utils.c"
#include "hdfe/hdfe_solver.c"

typedef struct
{
    int N, nlev[2];
    int *lv[2]; /* 0-based: workers, firms */
    double *w;  /* NULL: unweighted */
} design;

static uint64_t rng = UINT64_C(0x9E3779B97F4A7C15);
static double uniform(void)
{
    rng ^= rng << 13;
    rng ^= rng >> 7;
    rng ^= rng << 17;
    return (double)(rng >> 11) / 9007199254740992.0;
}
static int below(int n)
{
    return (int)(uniform() * n);
}

static void design_free(design *d)
{
    free(d->lv[0]);
    free(d->lv[1]);
    free(d->w);
    memset(d, 0, sizeof(*d));
}

/* Workers with one to `most` spells of one to three rows, each spell in a
 * firm of the worker's region of `region` firms (a firm may come back: the
 * cell then repeats), or with probability 0.05 in any firm. shuffled: the
 * rows in a random order. weights 0: none, 1: positive, 2: a third of the
 * rows weigh nothing. */
static void design_make(design *d, int workers, int firms, int most, int region, int shuffled,
                        int weights)
{
    memset(d, 0, sizeof(*d));
    const int cap = workers * most * 3;
    d->lv[0] = malloc((size_t)cap * sizeof(int));
    d->lv[1] = malloc((size_t)cap * sizeof(int));
    assert(d->lv[0] && d->lv[1]);
    int N = 0;
    for (int wk = 0; wk < workers; wk++)
    {
        const int home = below(firms) / region * region;
        const int spells = 1 + below(most);
        for (int s = 0; s < spells; s++)
        {
            int firm = uniform() < 0.05 ? below(firms) : home + below(region);
            if (firm >= firms)
                firm = firms - 1;
            const int rows = 1 + below(3);
            for (int r = 0; r < rows; r++, N++)
            {
                d->lv[0][N] = wk;
                d->lv[1][N] = firm;
            }
        }
    }
    d->N = N;
    d->nlev[0] = workers;
    d->nlev[1] = firms;
    if (shuffled)
    {
        for (int i = N - 1; i > 0; i--)
        {
            const int j = below(i + 1);
            for (int g = 0; g < 2; g++)
            {
                const int t = d->lv[g][i];
                d->lv[g][i] = d->lv[g][j];
                d->lv[g][j] = t;
            }
        }
    }
    if (weights)
    {
        d->w = malloc((size_t)N * sizeof(double));
        assert(d->w);
        for (int i = 0; i < N; i++)
            d->w[i] = weights == 2 && below(3) == 0 ? 0.0 : 0.25 + 3 * uniform();
    }
}

/* Workers of five firms each. The firms the build asks first (the first
 * HC2_MERGED_SAMPLE_LEVELS of every HC2_MERGED_SAMPLE_EVERY) have workers of
 * their own, who move among the sixteen of a stretch: few entries a pair.
 * The other firms have workers who meet five of them at random: an entry a
 * pair, more than S may have. */
static void design_lopsided(design *d, int weights)
{
    memset(d, 0, sizeof(*d));
    const int every = HC2_MERGED_SAMPLE_EVERY, asked = HC2_MERGED_SAMPLE_LEVELS;
    const int firms = 4 * every, others = 4 * (every - asked);
    const int inside = 600, outside = 2000;
    const int cap = (inside + outside) * 5 * 2;
    d->lv[0] = malloc((size_t)cap * sizeof(int));
    d->lv[1] = malloc((size_t)cap * sizeof(int));
    assert(d->lv[0] && d->lv[1] && asked == 16);
    int N = 0;
    for (int wk = 0; wk < inside + outside; wk++)
    {
        const int first = below(wk < inside ? asked : others);
        const int stretch = below(4), step = 1 + below(others / 5 - 1);
        for (int k = 0; k < 5; k++)
        {
            int firm;
            if (wk < inside)
                firm = stretch * every + (first + 3 * k) % asked;
            else
            {
                const int u = (first + k * step) % others;
                firm = u / (every - asked) * every + asked + u % (every - asked);
            }
            const int rows = 1 + below(2);
            for (int r = 0; r < rows; r++, N++)
            {
                d->lv[0][N] = wk;
                d->lv[1][N] = firm;
            }
        }
    }
    d->N = N;
    d->nlev[0] = inside + outside;
    d->nlev[1] = firms;
    if (weights)
    {
        d->w = malloc((size_t)N * sizeof(double));
        assert(d->w);
        for (int i = 0; i < N; i++)
            d->w[i] = 0.25 + 3 * uniform();
    }
}

/* Whether the firms asked first say that S has few enough entries, and
 * whether it has: the build's two questions, answered from the rows */
static void lopsided_answers(const design *d, int *asked_few, int *few)
{
    const int firms = d->nlev[1];
    unsigned char *met = calloc((size_t)firms * firms, 1);
    int *at = malloc((size_t)d->nlev[0] * 5 * sizeof(int));
    int *held = calloc((size_t)d->nlev[0], sizeof(int));
    assert(met && at && held);
    for (int i = 0; i < d->N; i++)
    {
        const int wk = d->lv[0][i];
        int known = 0;
        for (int k = 0; k < held[wk]; k++)
            known |= at[wk * 5 + k] == d->lv[1][i];
        if (!known)
            at[wk * 5 + held[wk]++] = d->lv[1][i];
    }
    double cells = 0, pairs = 0, seen = 0, of = 0, entries = 0;
    for (int wk = 0; wk < d->nlev[0]; wk++)
    {
        assert(held[wk] == 5);
        cells += 5;
        pairs += 20;
        for (int a = 0; a < 5; a++)
            for (int b = 0; b < 5; b++)
            {
                const int j = at[wk * 5 + a], i = at[wk * 5 + b];
                if (a == b)
                    continue;
                const int sampled = j % HC2_MERGED_SAMPLE_EVERY < HC2_MERGED_SAMPLE_LEVELS;
                of += sampled;
                if (!met[(size_t)j * firms + i])
                {
                    met[(size_t)j * firms + i] = 1;
                    entries += 1;
                    seen += sampled;
                }
            }
    }
    const double most = floor(HC2_MERGED_KEEP * cells);
    *asked_few = seen * pairs <= most * of;
    *few = entries <= most;
    free(met);
    free(at);
    free(held);
}

static void reweigh(design *d, int zeros)
{
    for (int i = 0; i < d->N; i++)
        d->w[i] = zeros && below(3) == 0 ? 0.0 : 0.25 + 3 * uniform();
}

/* K columns: noise, effects of both levels, and in every third column level
 * means a million times the noise */
static double *columns_make(const design *d, int K)
{
    double *X = malloc((size_t)d->N * K * sizeof(double));
    assert(X);
    for (int k = 0; k < K; k++)
    {
        for (int i = 0; i < d->N; i++)
        {
            double v = uniform() + uniform() + uniform() - 1.5;
            for (int g = 0; g < 2; g++)
                v += sin(0.7 * (k + 1) * (d->lv[g][i] + 1) + g);
            if (k % 3 == 2)
                v += 1e6 * (1 + d->lv[0][i] % 5) + 3e5 * (d->lv[1][i] % 3);
            X[(size_t)k * d->N + i] = v;
        }
    }
    return X;
}

static void state_open(HDFE_State *S, const design *d, int K, double tolerance)
{
    memset(S, 0, sizeof(*S));
    S->G = 2;
    S->N = d->N;
    S->K = K;
    S->maxiter = 100000;
    S->tolerance = tolerance;
    S->num_threads = threads < K ? threads : K;
    S->has_weights = d->w != NULL;
    S->weight_type = d->w ? 1 : 0;
    S->weights = d->w;
    S->factors = calloc(2, sizeof(FE_Factor));
    S->factors_initialized = 1;
    assert(S->factors);
    for (int g = 0; g < 2; g++)
    {
        FE_Factor *f = &S->factors[g];
        f->num_levels = f->max_level = d->nlev[g];
        f->has_intercept = 1;
        f->levels = malloc((size_t)d->N * sizeof(ST_int));
        f->counts = calloc((size_t)d->nlev[g], sizeof(ST_double));
        f->weighted_counts = d->w ? calloc((size_t)d->nlev[g], sizeof(ST_double)) : NULL;
        assert(f->levels && f->counts && (!d->w || f->weighted_counts));
        for (int i = 0; i < d->N; i++)
        {
            f->levels[i] = d->lv[g][i] + 1;
            f->counts[d->lv[g][i]] += 1;
            if (d->w)
                f->weighted_counts[d->lv[g][i]] += d->w[i];
        }
    }
    assert(!ctools_hdfe_alloc_buffers(S, 0, K));
}
static void state_close(HDFE_State *S)
{
    S->weights = NULL; /* the design's */
    ctools_hdfe_state_cleanup(S);
}

/* Largest over the columns of the weighted distance of got from want
 * relative to want's weighted norm */
static double distance(const design *d, const double *got, const double *want, const double *X,
                       int K)
{
    double worst = 0;
    for (int k = 0; k < K; k++)
    {
        double num = 0, den = 0, raw = 0;
        for (int i = 0; i < d->N; i++)
        {
            const double wi = d->w ? d->w[i] : 1.0;
            const double e = got[(size_t)k * d->N + i] - want[(size_t)k * d->N + i];
            num += wi * e * e;
            den += wi * want[(size_t)k * d->N + i] * want[(size_t)k * d->N + i];
            raw += wi * X[(size_t)k * d->N + i] * X[(size_t)k * d->N + i];
        }
        den += 1e-12 * raw;
        const double rel = den > 0 ? sqrt(num / den) : sqrt(num);
        if (rel > worst)
            worst = rel;
    }
    return worst;
}

/* The pairs of cells of the rows of B, both ways, per cell of the rows with
 * several: what decides whether S is written out at once, after some of its
 * levels were asked, or not at all */
static double pairs_per_cell;

/* The stored entries are S: symmetric to the bit, rows that sum to the
 * diagonal, and the sweep through them gives what the sweep over the cells
 * gives. The sums of the stored rows are a diagonal too: with it, the sweep
 * of a constant is zero to the bit. Returns whether S was written out. */
static int entries(const design *d, const HDFE_State *S, int expect)
{
    const int K = 3;
    const ST_int nS = d->nlev[1];
    hc2_system M, C;
    assert(!hc2_system_build_levels(&M, d->N, S->factors[0].levels, d->nlev[0],
                                    S->factors[1].levels, nS, d->w, 1));
    assert(!hc2_system_build_levels(&C, d->N, S->factors[0].levels, d->nlev[0],
                                    S->factors[1].levels, nS, d->w, 0));
    assert(!C.merged && !C.twopass);
    double pairs = 0, cells = 0;
    for (ST_int f = 0; f < C.nB; f++)
    {
        const double c = C.C.rowptr[f + 1] - C.C.rowptr[f];
        if (c >= 2)
        {
            pairs += c * (c - 1);
            cells += c;
        }
    }
    pairs_per_cell = cells > 0 ? pairs / cells : 0;
    const int merged = M.merged;
    assert(expect < 0 || merged == expect);
    if (merged)
    {
        assert(!M.twopass && M.sptr[0] == 0 && !M.sdiag_sweep);
        for (ST_int j = 0; j < nS; j++)
        {
            double total = 0;
            for (ST_int e = M.sptr[j]; e < M.sptr[j + 1]; e++)
            {
                const ST_int i = M.scol[e];
                assert(i >= 0 && i < nS && i != j && M.sval[e] >= 0);
                total += M.sval[e];
                /* once per level, and the same bits from the other side */
                int twin = 0;
                for (ST_int x = M.sptr[j]; x < M.sptr[j + 1]; x++)
                    assert(x == e || M.scol[x] != i);
                for (ST_int x = M.sptr[i]; x < M.sptr[i + 1]; x++)
                    twin += M.scol[x] == j && !memcmp(&M.sval[x], &M.sval[e], sizeof(double));
                assert(twin == 1);
            }
            assert(fabs(total - M.diag[j]) <= 1e-12 * (M.nSw[j] + 1e-300));
            assert(!memcmp(&total, &M.sdiag[j], sizeof(double)));
        }
        ST_double *p = malloc((size_t)nS * K * sizeof(ST_double));
        ST_double *q = malloc((size_t)nS * K * sizeof(ST_double));
        ST_double *want = malloc((size_t)nS * K * sizeof(ST_double));
        ST_double *scratch = malloc(hc2_sweep_doubles(&C, K) * sizeof(ST_double));
        assert(p && q && want && scratch);
        for (size_t x = 0; x < (size_t)nS * K; x++)
            p[x] = uniform() - 0.5;
        hc2_sweep WM = {&M, K, NULL, NULL}, WC = {&C, K, scratch, NULL};
        hc2_apply(&WM, p, q);
        hc2_apply(&WC, p, want);
        for (ST_int j = 0; j < nS; j++)
        {
            for (int k = 0; k < K; k++)
                assert(fabs(q[(size_t)j * K + k] - want[(size_t)j * K + k]) <=
                       1e-12 * (M.nSw[j] + 1e-300));
        }
        /* the diagonal of the stored rows' sums: the same sweep, and nothing
         * left of a constant (powers of two, whose products are exact) */
        M.sdiag_sweep = 1;
        hc2_apply(&WM, p, q);
        for (ST_int j = 0; j < nS; j++)
        {
            for (int k = 0; k < K; k++)
                assert(fabs(q[(size_t)j * K + k] - want[(size_t)j * K + k]) <=
                       1e-12 * (M.nSw[j] + 1e-300));
        }
        for (size_t x = 0; x < (size_t)nS * K; x++)
            p[x] = ldexp(1.0, (int)(x % K) - 1);
        hc2_apply(&WM, p, q);
        for (size_t x = 0; x < (size_t)nS * K; x++)
            assert(q[x] == 0);
        free(p);
        free(q);
        free(want);
        free(scratch);
    }
    hc2_system_free(&M);
    hc2_system_free(&C);
    return merged;
}

/* One projection with the plan and one without: the same bits */
static void plan_agrees(HDFE_State *S, hdfe_coef_plan *plan, const design *d, const double *X,
                        int K, hdfe_coef_method method)
{
    const size_t bytes = (size_t)d->N * K * sizeof(double);
    double *want = malloc(bytes), *got = malloc(bytes);
    assert(want && got);
    memcpy(want, X, bytes);
    memcpy(got, X, bytes);
    const HDFE_SolveResult r0 = hdfe_coef_partial_out(S, want, d->N, K, method);
    int declined = -1;
    const HDFE_SolveResult r1 =
        hdfe_coef_partial_out_plan(S, plan, got, d->N, K, method, &declined);
    assert(!declined && !r0.status && r1.status == r0.status && r1.converged == r0.converged &&
           r1.iterations == r0.iterations);
    assert(!memcmp(got, want, bytes));
    free(want);
    free(got);
}

/* Every allocation fails in turn: r(920) or the same residuals, never a leak */
static void allocation_failures(const design *d, int K, hdfe_coef_method method)
{
    const size_t bytes = (size_t)d->N * K * sizeof(double);
    double *X = columns_make(d, K);
    double *want = malloc(bytes), *got = malloc(bytes);
    assert(want && got);
    HDFE_State S;
    state_open(&S, d, K, 1e-9);
    memcpy(want, X, bytes);
    assert(!hdfe_coef_partial_out(&S, want, d->N, K, method).status);
    const int base = live;
    for (int n = 1;; n++)
    {
        memcpy(got, X, bytes);
        allocations = 0;
        fail_alloc = n;
        const HDFE_SolveResult r = hdfe_coef_partial_out(&S, got, d->N, K, method);
        const int reached = allocations >= n;
        fail_alloc = 0;
        assert(live == base);
        if (!reached)
        {
            assert(!r.status && n > 8);
            break;
        }
        assert(r.status == 920 || !r.status);
        if (!r.status)
            assert(!memcmp(got, want, bytes));
        else
            assert(!r.converged);
    }
    /* and with a plan, new (its structure is being built) or used (only
     * the weights' part and the scratch remain): the plan survives */
    for (int used = 0; d->w && used < 2; used++)
    {
        for (int n = 1;; n++)
        {
            int declined = 0;
            hdfe_coef_plan *plan = hdfe_coef_plan_create();
            assert(plan);
            if (used)
            {
                memcpy(got, X, bytes);
                assert(!hdfe_coef_partial_out_plan(&S, plan, got, d->N, 1, method, &declined)
                            .status);
            }
            memcpy(got, X, bytes);
            allocations = 0;
            fail_alloc = n;
            const HDFE_SolveResult r =
                hdfe_coef_partial_out_plan(&S, plan, got, d->N, K, method, &declined);
            const int reached = allocations >= n;
            fail_alloc = 0;
            assert(!declined && (r.status == 920 || !r.status));
            if (!r.status && r.converged)
                assert(!memcmp(got, want, bytes));
            memcpy(got, X, bytes);
            const HDFE_SolveResult again =
                hdfe_coef_partial_out_plan(&S, plan, got, d->N, K, method, &declined);
            assert(!again.status && !memcmp(got, want, bytes));
            hdfe_coef_plan_free(plan);
            assert(live == base);
            if (!reached)
            {
                assert(!r.status);
                break;
            }
        }
    }
    state_close(&S);
    free(X);
    free(want);
    free(got);
}

static void small_designs(void)
{
    static const struct
    {
        int workers, firms, most, region;
    } shapes[] = {{400, 60, 3, 6},    {900, 300, 4, 10}, {300, 40, 2, 40},
                  {1500, 1200, 3, 4}, {1200, 64, 10, 8}};
    static const hdfe_coef_method iterated[] = {HDFE_COEF_PCG, HDFE_COEF_PCG_LAP, HDFE_COEF_AUTO};
    for (size_t s = 0; s < sizeof(shapes) / sizeof(shapes[0]); s++)
        for (int shuffled = 0; shuffled < 2; shuffled++)
            for (int weights = 0; weights < 3; weights++)
            {
                const int K = 4;
                design d;
                design_make(&d, shapes[s].workers, shapes[s].firms, shapes[s].most,
                            shapes[s].region, shuffled, weights);
                const size_t bytes = (size_t)d.N * K * sizeof(double);
                double *X = columns_make(&d, K);
                double *want = malloc(bytes), *got = malloc(bytes), *two = malloc(bytes);
                assert(want && got && two);
                HDFE_State S;
                state_open(&S, &d, K, 1e-11);
                assert(entries(&d, &S, 1));
                /* the last shape's levels are asked before S is written out */
                assert((pairs_per_cell > HC2_MERGED_KEEP) ==
                       (s + 1 == sizeof(shapes) / sizeof(shapes[0])));
                /* the dense factor works on the cells */
                memcpy(want, X, bytes);
                assert(!hdfe_coef_partial_out(&S, want, d.N, K, HDFE_COEF_DENSE).status);
                const int base = live;
                for (int m = 0; m < 3; m++)
                {
                    memcpy(got, X, bytes);
                    const HDFE_SolveResult r = hdfe_coef_partial_out(&S, got, d.N, K, iterated[m]);
                    const double off = distance(&d, got, want, X, K);
                    if (r.status || !r.converged || !(off < 1e-8))
                        fprintf(stderr, "shape %d shuffled %d weights %d method %d: status %d "
                                        "distance %g\n",
                                (int)s, shuffled, weights, m, (int)r.status, off);
                    assert(!r.status && r.converged && off < 1e-8 && live == base);
                    /* in two steps: the same bits */
                    hdfe_coef_prepared *prepared = hdfe_coef_prepare(&S, K, iterated[m]);
                    assert(prepared);
                    memcpy(two, X, bytes);
                    const HDFE_SolveResult r2 =
                        hdfe_coef_partial_out_prepared(&S, prepared, two, d.N, K);
                    hdfe_coef_prepared_free(prepared);
                    assert(!r2.status && r2.iterations == r.iterations && !memcmp(two, got, bytes));
                    assert(live == base);
                }
                if (d.w)
                {
                    /* a plan over changing weights, every method in turn */
                    hdfe_coef_plan *plan = hdfe_coef_plan_create();
                    assert(plan);
                    for (int round = 0; round < 6; round++)
                    {
                        if (round)
                            reweigh(&d, weights == 2);
                        plan_agrees(&S, plan, &d, X, round % 2 ? 1 : K, iterated[round % 3]);
                    }
                    hdfe_coef_plan_free(plan);
                    assert(live == base);
                }
                state_close(&S);
                free(X);
                free(want);
                free(got);
                free(two);
                design_free(&d);
            }
}

/* Rows of B that meet many levels are not written out as pairs (route 0),
 * and neither are pairs that do not merge into few entries, as the levels
 * asked first say (route 1) or, when those mislead, as S says once it is
 * listed (route 2): the sweep stays on the cells, and the residuals are the
 * dense factor's */
static void declined(void)
{
    for (int route = 0; route < 3; route++)
    {
        const int K = 2;
        design d;
        if (route == 2)
            design_lopsided(&d, 1);
        else if (route == 1)
            design_make(&d, 1500, 1200, 5, 1200, 0, 1);
        else
            design_make(&d, 300, 200, 12, 200, 0, 0);
        const size_t bytes = (size_t)d.N * K * sizeof(double);
        double *X = columns_make(&d, K);
        double *want = malloc(bytes), *got = malloc(bytes);
        assert(want && got);
        HDFE_State S;
        state_open(&S, &d, K, 1e-11);
        const int base = live;
        assert(!entries(&d, &S, 0));
        assert(route ? pairs_per_cell > HC2_MERGED_KEEP && pairs_per_cell <= HC2_MERGED_PAIRS
                     : pairs_per_cell > HC2_MERGED_PAIRS);
        if (route == 2)
        {
            int asked_few, few;
            lopsided_answers(&d, &asked_few, &few);
            assert(asked_few && !few);
        }
        assert(live == base);
        memcpy(want, X, bytes);
        assert(!hdfe_coef_partial_out(&S, want, d.N, K, HDFE_COEF_DENSE).status);
        memcpy(got, X, bytes);
        const HDFE_SolveResult r = hdfe_coef_partial_out(&S, got, d.N, K, HDFE_COEF_PCG);
        assert(!r.status && r.converged && distance(&d, got, want, X, K) < 1e-8);
        state_close(&S);
        free(X);
        free(want);
        free(got);
        design_free(&d);
    }
}

static void allocation_sweeps(void)
{
    for (int weights = 0; weights < 2; weights++)
    {
        design d;
        design_make(&d, 500, 80, 3, 8, weights, weights);
        allocation_failures(&d, 3, HDFE_COEF_PCG);
        allocation_failures(&d, 3, HDFE_COEF_PCG_LAP);
        design_free(&d);
        /* levels asked first: S kept, given up, and given up once listed */
        design_make(&d, 600, 64, 10, 8, weights, weights);
        allocation_failures(&d, 2, HDFE_COEF_PCG);
        design_free(&d);
        design_make(&d, 700, 600, 5, 600, weights, weights);
        allocation_failures(&d, 2, HDFE_COEF_PCG);
        design_free(&d);
        design_lopsided(&d, weights);
        allocation_failures(&d, 2, HDFE_COEF_PCG);
        design_free(&d);
    }
}

#ifdef _OPENMP
/* Large enough for every parallel loop, and for the sweep that also takes
 * the iteration's products: the same bits on one thread and on four, with a
 * plan and in two steps as well */
static void thread_counts(void)
{
    static const struct
    {
        int workers, firms, most, region, shuffled, weights, K;
        hdfe_coef_method method;
    } cases[] = {
        {150000, 140000, 2, 50, 0, 0, 3, HDFE_COEF_AUTO},
        {150000, 140000, 3, 50, 1, 1, 2, HDFE_COEF_PCG},
        {60000, 3000, 3, 20, 0, 2, 5, HDFE_COEF_AUTO},
        {60000, 3000, 3, 20, 1, 0, 3, HDFE_COEF_PCG_LAP},
    };
    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++)
    {
        design d;
        design_make(&d, cases[c].workers, cases[c].firms, cases[c].most, cases[c].region,
                    cases[c].shuffled, cases[c].weights);
        const int K = cases[c].K;
        const size_t bytes = (size_t)d.N * K * sizeof(double);
        double *X = columns_make(&d, K);
        double *one = malloc(bytes), *four = malloc(bytes);
        assert(one && four);
        threads = 4;
        HDFE_State S;
        state_open(&S, &d, K, 1e-9);
        assert(entries(&d, &S, 1));
        omp_set_num_threads(1);
        memcpy(one, X, bytes);
        const HDFE_SolveResult r1 = hdfe_coef_partial_out(&S, one, d.N, K, cases[c].method);
        omp_set_num_threads(4);
        memcpy(four, X, bytes);
        const HDFE_SolveResult r4 = hdfe_coef_partial_out(&S, four, d.N, K, cases[c].method);
        assert(!r1.status && !r4.status && r1.iterations == r4.iterations);
        if (memcmp(one, four, bytes))
            fprintf(stderr, "case %d: residuals depend on the thread count\n", (int)c);
        assert(!memcmp(one, four, bytes));
        hdfe_coef_prepared *prepared = hdfe_coef_prepare(&S, K, cases[c].method);
        assert(prepared);
        memcpy(one, X, bytes);
        assert(!hdfe_coef_partial_out_prepared(&S, prepared, one, d.N, K).status);
        hdfe_coef_prepared_free(prepared);
        assert(!memcmp(one, four, bytes));
        /* the cells are the reference: the same projection */
        memcpy(one, X, bytes);
        assert(!partial_out_columns_options(&S, one, d.N, K, 0, 1).status);
        for (int k = 0; k < K; k++)
        {
            if (k % 3 == 2)
                continue;
            const size_t at = (size_t)k * d.N;
            assert(distance(&d, four + at, one + at, X + at, 1) < 1e-6);
        }
        if (d.w)
        {
            hdfe_coef_plan *plan = hdfe_coef_plan_create();
            assert(plan);
            for (int round = 0; round < 3; round++)
            {
                omp_set_num_threads(round == 1 ? 1 : 4);
                plan_agrees(&S, plan, &d, X, round == 2 ? 1 : K, cases[c].method);
                reweigh(&d, round == 1);
            }
            omp_set_num_threads(4);
            hdfe_coef_plan_free(plan);
        }
        state_close(&S);
        free(X);
        free(one);
        free(four);
        design_free(&d);
    }
    /* allocations inside the parallel loops fail cleanly too */
    design d;
    design_make(&d, 150000, 140000, 2, 50, 0, 1);
    allocation_failures(&d, 2, HDFE_COEF_PCG);
    design_free(&d);
}
#endif

int main(void)
{
#ifdef _OPENMP
    omp_set_dynamic(0);
#endif
    for (threads = 1; threads <= 4; threads *= 4)
    {
#ifdef _OPENMP
        omp_set_num_threads(threads);
#endif
        small_designs();
        declined();
        allocation_sweeps();
    }
#ifdef _OPENMP
    thread_counts();
#endif
    assert(!live);
    puts("PASS HDFE two effects with S written out: entries, residuals, plans, two steps, "
         "threads and allocation failures");
    return 0;
}
