/* Two effects under weights of any range (hdfe_coef.c, "Weights of any
 * range"): the residuals against exact ones, down to rows that tie a firm to
 * the others with 1e-40 of its weight; S written out by the kept system, by
 * that path, or not at all; the bits of the other entries for the weights
 * they take and for three effects; a plan over changing weights; every
 * allocation failure; Break at every poll; and the same bits on one thread
 * and on four. */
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
    int N, cap, G, nlev[3];
    int *lv[3]; /* 0-based: workers, firms, and with G == 3 a third effect */
    double *w;  /* NULL: unweighted */
    double *e;  /* 1 and -1 on the rows of the cycles, 0 elsewhere */
} design;

static uint64_t rng;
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
    for (int g = 0; g < 3; g++)
        free(d->lv[g]);
    free(d->w);
    free(d->e);
    memset(d, 0, sizeof(*d));
}

static void row(design *d, int wk, int firm, double w, double e)
{
    assert(d->N < d->cap);
    d->lv[0][d->N] = wk;
    d->lv[1][d->N] = firm;
    d->w[d->N] = w;
    d->e[d->N] = e;
    d->N++;
}

/* The weights of the ordinary rows. 0: none (1 here, dropped at the end);
 * 1: within a factor of 13; 2: a tenth of the rows 1e-13 of that; 3: spread
 * evenly in logarithm over 1e-14..1; 4: as 3, a third of the rows nothing. */
static double weight(int weights)
{
    if (weights == 0)
        return 1.0;
    if (weights == 4 && below(3) == 0)
        return 0.0;
    if (weights >= 3)
        return pow(10.0, -14.0 * uniform());
    return (weights == 2 && below(10) == 0 ? 1e-13 : 1.0) * (0.25 + 3 * uniform());
}

/* Rows per tied firm's worker at that firm, workers per tied firm, and
 * workers all of whose rows are light */
#define OWN_ROWS 3
#define OWN_WORKERS 6
#define LONERS 5
#define CYCLES 24

/*
 * Workers with one to `most` spells of one to three rows, each spell in a
 * firm of the worker's region of `region` firms (a firm may come back: the
 * cell then repeats), or with probability 0.05 in any firm.
 *
 * CYCLES times four rows of one weight on two workers and two firms, with e
 * = 1, -1, -1, 1: e is orthogonal to every level under any such weights,
 * exactly, so the residual of a column made of level effects plus a multiple
 * of e is that multiple of e. Every other cycle is light where the design
 * has light rows.
 *
 * tied > 0: `tied` more firms, each with OWN_WORKERS workers of its own who
 * have OWN_ROWS rows there and one row, `tie` times as heavy, in an ordinary
 * firm: the firm's coefficient against the others is decided by those rows
 * alone. LONERS more workers have two rows of that light weight in ordinary
 * firms and nothing else. The first `firms` workers then also have a row in
 * two neighbouring firms, so that the ordinary rows tie all the ordinary
 * firms and no light row decides anything else.
 *
 * G == 3: a third effect of five levels, at random. The rows end up in a
 * random order. The draws start from the arguments, so a design is the same
 * wherever it is made.
 */
static void design_make(design *d, int workers, int firms, int most, int region, int weights,
                        int tied, double tie, int G)
{
    memset(d, 0, sizeof(*d));
    assert(workers > firms + tied && (!tied || weights == 1));
    rng = UINT64_C(0x9E3779B97F4A7C15) +
          (uint64_t)(workers + 3 * firms + 7 * most + 11 * region + 131 * weights + 1009 * tied);
    for (int warm = 0; warm < 8; warm++)
        uniform();
    d->cap = workers * most * 3 + CYCLES * 4 + tied * OWN_WORKERS * (OWN_ROWS + 1) + LONERS * 2 +
             2 * firms;
    d->G = G;
    for (int g = 0; g < G; g++)
    {
        d->lv[g] = malloc((size_t)d->cap * sizeof(int));
        assert(d->lv[g]);
    }
    d->w = malloc((size_t)d->cap * sizeof(double));
    d->e = malloc((size_t)d->cap * sizeof(double));
    assert(d->w && d->e);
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
            for (int r = 0; r < rows; r++)
                row(d, wk, firm, weight(weights), 0.0);
        }
        if (tied && wk < firms)
        {
            row(d, wk, wk, weight(weights), 0.0);
            row(d, wk, (wk + 1) % firms, weight(weights), 0.0);
        }
    }
    const double light = tied ? tie : weights >= 2 ? 1e-13 : 1.0;
    for (int c = 0; c < CYCLES; c++)
    {
        const int b1 = below(workers), b2 = (b1 + 1 + below(workers - 1)) % workers;
        const int s1 = below(firms), s2 = (s1 + 1 + below(firms - 1)) % firms;
        const double wc = weights ? (c % 2 ? light : 1.0) * (0.5 + uniform()) : 1.0;
        row(d, b1, s1, wc, 1.0);
        row(d, b1, s2, wc, -1.0);
        row(d, b2, s1, wc, -1.0);
        row(d, b2, s2, wc, 1.0);
    }
    int wk = workers;
    for (int t = 0; t < tied; t++)
    {
        for (int k = 0; k < OWN_WORKERS; k++, wk++)
        {
            for (int r = 0; r < OWN_ROWS; r++)
                row(d, wk, firms + t, 0.5 + uniform(), 0.0);
            row(d, wk, below(firms), tie * (0.5 + uniform()), 0.0);
        }
    }
    for (int l = 0; tied && l < LONERS; l++, wk++)
    {
        const int s1 = below(firms), s2 = (s1 + 1 + below(firms - 1)) % firms;
        row(d, wk, s1, tie * (0.5 + uniform()), 0.0);
        row(d, wk, s2, tie * (0.5 + uniform()), 0.0);
    }
    d->nlev[0] = wk;
    d->nlev[1] = firms + tied;
    d->nlev[2] = 5;
    for (int i = 0; G == 3 && i < d->N; i++)
        d->lv[2][i] = below(5);
    for (int i = d->N - 1; i > 0; i--)
    {
        const int j = below(i + 1);
        for (int g = 0; g < G; g++)
        {
            const int t = d->lv[g][i];
            d->lv[g][i] = d->lv[g][j];
            d->lv[g][j] = t;
        }
        const double tw = d->w[i], te = d->e[i];
        d->w[i] = d->w[j];
        d->w[j] = tw;
        d->e[i] = d->e[j];
        d->e[j] = te;
    }
    if (!weights)
    {
        free(d->w);
        d->w = NULL;
    }
}

/* New weights for every row but those of the cycles, whose four stay equal */
static void reweigh(design *d, int weights)
{
    for (int i = 0; i < d->N; i++)
    {
        if (d->e[i] == 0.0)
            d->w[i] = weight(weights);
    }
}

/* K columns: effects of every level, and k + 1 times e */
static double *columns_make(const design *d, int K)
{
    double *X = malloc((size_t)d->N * K * sizeof(double));
    assert(X);
    for (int k = 0; k < K; k++)
    {
        for (int i = 0; i < d->N; i++)
        {
            double v = 0;
            for (int g = 0; g < d->G; g++)
                v += sin(0.7 * (k + 1) * (d->lv[g][i] + 1) + g);
            X[(size_t)k * d->N + i] = v + (k + 1) * d->e[i];
        }
    }
    return X;
}

static void state_open(HDFE_State *S, const design *d, int K, double tolerance)
{
    memset(S, 0, sizeof(*S));
    S->G = d->G;
    S->N = d->N;
    S->K = K;
    S->maxiter = 100000;
    S->tolerance = tolerance;
    S->num_threads = threads < K ? threads : K;
    S->has_weights = d->w != NULL;
    S->weight_type = d->w ? 1 : 0;
    S->weights = d->w;
    S->factors = calloc((size_t)d->G, sizeof(FE_Factor));
    S->factors_initialized = 1;
    assert(S->factors);
    for (int g = 0; g < d->G; g++)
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

/* got against the exact residuals (k + 1) e: the largest over the columns of
 * the weighted distance relative to the column's weighted norm, and the
 * largest difference of a row that weighs something */
static void distance(const design *d, const double *got, const double *X, int K, double *weighted,
                     double *row_worst)
{
    *weighted = *row_worst = 0;
    for (int k = 0; k < K; k++)
    {
        double num = 0, den = 0;
        for (int i = 0; i < d->N; i++)
        {
            const double wi = d->w ? d->w[i] : 1.0;
            const double off = got[(size_t)k * d->N + i] - (k + 1) * d->e[i];
            num += wi * off * off;
            den += wi * X[(size_t)k * d->N + i] * X[(size_t)k * d->N + i];
            if (wi > 0 && fabs(off) > *row_worst)
                *row_worst = fabs(off);
        }
        assert(den > 0);
        if (sqrt(num / den) > *weighted)
            *weighted = sqrt(num / den);
    }
}

/* What the path for weights of any range made of the plan's system */
static const hc2_wide *wide_of(const hdfe_coef_plan *plan)
{
    assert(plan->kept);
    return &((const hc2_kept *)plan->kept)->wide;
}

/* The weighted distance from the exact residuals that a solve may leave
 * where light rows alone decide how two groups of firms stand to each other:
 * the iteration stops on the weighted norm, in which that shift counts with
 * the light rows' share of the weight, and the rows that cross keep it (2e-9
 * and rows off by 0.6 in the designs below, at a tolerance of 1e-11) */
#define SHIFT_LEFT 1e-6
/* And without the factor that the iteration turns to on such a design, when
 * it could not be allocated (6e-7 at a tolerance of 1e-9) */
#define ROUTE_LEFT 1e-5

/*
 * A design whose weights the other entries decline. state and own: how the
 * sweep runs (hc2_wide). every_row: the bound on the largest difference of a
 * row from its exact residual, for a design where every firm is placed by
 * heavy rows or, alone, by its light ones; the weighted distance is then at
 * the tolerance. 0: light rows may tie groups of firms, and the weighted
 * distance is bounded by SHIFT_LEFT.
 */
static void solved(const design *d, int K, int state, int own, double every_row)
{
    const size_t bytes = (size_t)d->N * K * sizeof(double);
    double *X = columns_make(d, K);
    double *got = malloc(bytes), *two = malloc(bytes);
    assert(got && two);
    HDFE_State S;
    state_open(&S, d, K, 1e-11);
    const int base = live;
    assert(!hdfe_coef_applies(&S) && hdfe_coef_applies_wide(&S));
    hdfe_coef_plan *plan = hdfe_coef_plan_create();
    assert(plan);
    int declined = 0;
    memcpy(got, X, bytes);
    HDFE_SolveResult r =
        hdfe_coef_partial_out_plan(&S, plan, got, d->N, K, HDFE_COEF_AUTO, &declined);
    assert(declined && !r.status && !memcmp(got, X, bytes) && !plan->kept);
    r = hdfe_coef_partial_out_wide(&S, plan, got, d->N, K, &declined);
    assert(!declined && !r.status && r.converged);
    if (wide_of(plan)->state != state || wide_of(plan)->own != own)
        fprintf(stderr, "state %d own %d, expected %d and %d\n", wide_of(plan)->state,
                wide_of(plan)->own, state, own);
    assert(wide_of(plan)->state == state && wide_of(plan)->own == own);
    double weighted, row_worst;
    distance(d, got, X, K, &weighted, &row_worst);
    const double within = every_row > 0 ? 1e-10 : SHIFT_LEFT;
    if (!(weighted < within) || (every_row > 0 && !(row_worst < every_row)))
        fprintf(stderr, "weighted distance %g, largest of a row %g (bound %g)\n", weighted,
                row_worst, every_row);
    assert(weighted < within && (every_row <= 0 || row_worst < every_row));
    /* the plan once more, no plan, and both through the solver's entry: the
     * same bits */
    for (int way = 0; way < 4; way++)
    {
        memcpy(two, X, bytes);
        HDFE_SolveResult again;
        if (way < 2)
            again = hdfe_coef_partial_out_wide(&S, way ? NULL : plan, two, d->N, K, &declined);
        else
            again = partial_out_columns_wide(&S, two, d->N, K, threads, way == 2 ? plan : NULL,
                                             NULL, NULL);
        assert(!declined && !again.status && again.converged &&
               again.iterations == r.iterations && !memcmp(two, got, bytes));
    }
    /* weights with a number are derived once, and give the same bits */
    hdfe_coef_plan_weights_id(plan, 5);
    for (int twice = 0; twice < 2; twice++)
    {
        memcpy(two, X, bytes);
        assert(!hdfe_coef_partial_out_wide(&S, plan, two, d->N, K, &declined).status);
        assert(!declined && !memcmp(two, got, bytes) && wide_of(plan)->values_id == 5);
    }
    hdfe_coef_plan_free(plan);
    assert(live == base);
    state_close(&S);
    free(X);
    free(got);
    free(two);
}

static void wide_designs(void)
{
    design d;
    /* firms tied to the others by rows 1e-13, 1e-25 and 1e-40 as heavy as
     * their own: every row to the tolerance (4e-12 measured). S is written
     * out by the path (few firms) or by the kept system (more than
     * HC2_MERGED_MIN_LEVELS). */
    static const double ties[] = {1e-13, 1e-25, 1e-40};
    for (size_t t = 0; t < sizeof(ties) / sizeof(ties[0]); t++)
    {
        design_make(&d, 400, 60, 3, 60, 1, 3, ties[t], 2);
        solved(&d, 3, 1, 1, 1e-9);
        design_free(&d);
        design_make(&d, 3600, 1200, 3, 1200, 1, 2, ties[t], 2);
        solved(&d, 2, 1, 0, 1e-9);
        design_free(&d);
    }
    /* light rows anywhere. Firms that the heavier rows tie: every row (3e-10
     * to 1e-8 measured), with S written out by the path and, a worker having
     * many cells, with the sweep through the cells, for few firms and for
     * many. Firms in groups of four that few rows tie, light ones among
     * them: the weighted fit, more columns than a batch. */
    for (int weights = 2; weights <= 4; weights++)
    {
        design_make(&d, 400, 60, 3, 6, weights, 0, 0, 2);
        solved(&d, 3, 1, 1, 1e-7);
        design_free(&d);
        design_make(&d, 300, 200, 12, 200, weights, 0, 0, 2);
        solved(&d, 3, 2, 1, 1e-7);
        design_free(&d);
        design_make(&d, 1500, 1200, 5, 1200, weights, 0, 0, 2);
        solved(&d, 2, 2, 1, 1e-6);
        design_free(&d);
        design_make(&d, 1500, 1200, 3, 4, weights, 0, 0, 2);
        solved(&d, 17, 1, 0, 0);
        design_free(&d);
    }
}

/* Weights the other entries take, and none: their bits, and nothing asked of
 * the path for weights of any range */
static void ordinary(void)
{
    for (int weights = 0; weights < 2; weights++)
        for (int shape = 0; shape < 2; shape++)
        {
            const int K = 4;
            design d;
            if (shape)
                design_make(&d, 1500, 1200, 3, 4, weights, 0, 0, 2);
            else
                design_make(&d, 400, 60, 3, 6, weights, 0, 0, 2);
            const size_t bytes = (size_t)d.N * K * sizeof(double);
            double *X = columns_make(&d, K);
            double *want = malloc(bytes), *got = malloc(bytes);
            assert(want && got);
            HDFE_State S;
            state_open(&S, &d, K, 1e-11);
            const int base = live;
            assert(hdfe_coef_applies(&S) && hdfe_coef_applies_wide(&S));
            memcpy(want, X, bytes);
            const HDFE_SolveResult r = partial_out_columns(&S, want, d.N, K, threads);
            assert(!r.status && r.converged);
            hdfe_coef_plan *plan = hdfe_coef_plan_create();
            assert(plan);
            for (int way = 0; way < 4; way++)
            {
                int declined = 0;
                memcpy(got, X, bytes);
                HDFE_SolveResult w;
                if (way < 2)
                    w = partial_out_columns_wide(&S, got, d.N, K, threads, way ? plan : NULL, NULL,
                                                 NULL);
                else
                    w = hdfe_coef_partial_out_wide(&S, way == 2 ? plan : NULL, got, d.N, K,
                                                   &declined);
                assert(!declined && !w.status && w.converged && w.iterations == r.iterations);
                assert(!memcmp(got, want, bytes));
            }
            assert(!plan->kept || !wide_of(plan)->state);
            double weighted, row_worst;
            distance(&d, want, X, K, &weighted, &row_worst);
            assert(weighted < 1e-9 && row_worst < 1e-7);
            hdfe_coef_plan_free(plan);
            assert(live == base);
            state_close(&S);
            free(X);
            free(want);
            free(got);
            design_free(&d);
        }
}

/* Three effects under such weights, each of more levels than the path for
 * them takes beside the two largest (hdfe_coef_composed.c), are declined:
 * the iteration on the rows, to the bit */
static void three_effects(void)
{
    const int K = 2;
    design d;
    design_make(&d, 1200, 300, 3, 8, 2, 0, 0, 3);
    d.nlev[2] = 300;
    for (int i = 0; i < d.N; i++)
        d.lv[2][i] = below(300);
    const size_t bytes = (size_t)d.N * K * sizeof(double);
    double *X = columns_make(&d, K);
    double *want = malloc(bytes), *got = malloc(bytes);
    assert(want && got);
    HDFE_State S;
    state_open(&S, &d, K, 1e-6);
    assert(!hdfe_coef_applies(&S) && !hdfe_coef_applies_wide(&S));
    int declined = 0;
    memcpy(got, X, bytes);
    hdfe_coef_plan *plan = hdfe_coef_plan_create();
    assert(plan);
    HDFE_SolveResult r = hdfe_coef_partial_out_wide(&S, plan, got, d.N, K, &declined);
    assert(declined && !r.status && !memcmp(got, X, bytes) && !plan->kept);
    memcpy(want, X, bytes);
    r = partial_out_columns(&S, want, d.N, K, threads);
    for (int way = 0; way < 2; way++)
    {
        memcpy(got, X, bytes);
        const HDFE_SolveResult w =
            partial_out_columns_wide(&S, got, d.N, K, threads, way ? plan : NULL, NULL, NULL);
        assert(w.status == r.status && w.converged == r.converged &&
               w.iterations == r.iterations && !memcmp(got, want, bytes));
    }
    hdfe_coef_plan_free(plan);
    state_close(&S);
    free(X);
    free(want);
    free(got);
    design_free(&d);
}

/* One plan while the weights change, between ranges the other entries take
 * and ranges they decline, numbered or not: at every call the bits of a call
 * without a plan */
static void plan_rounds(void)
{
    static const int ranges[] = {3, 1, 2, 2, 4, 1, 3};
    for (int shape = 0; shape < 3; shape++)
    {
        const int K = 3;
        design d;
        if (shape == 2)
            design_make(&d, 300, 200, 12, 200, 1, 0, 0, 2);
        else if (shape)
            design_make(&d, 1500, 1200, 3, 4, 1, 0, 0, 2);
        else
            design_make(&d, 400, 60, 3, 6, 1, 0, 0, 2);
        const size_t bytes = (size_t)d.N * K * sizeof(double);
        double *X = columns_make(&d, K);
        double *want = malloc(bytes), *got = malloc(bytes);
        assert(want && got);
        HDFE_State S;
        state_open(&S, &d, K, 1e-11);
        const int base = live;
        hdfe_coef_plan *plan = hdfe_coef_plan_create();
        assert(plan);
        for (size_t round = 0; round < 2 * sizeof(ranges) / sizeof(ranges[0]); round++)
        {
            const int numbered = round >= sizeof(ranges) / sizeof(ranges[0]);
            reweigh(&d, ranges[round % (sizeof(ranges) / sizeof(ranges[0]))]);
            hdfe_coef_plan_weights_id(plan, numbered ? round + 1 : 0);
            int declined = 0;
            memcpy(want, X, bytes);
            const HDFE_SolveResult r =
                hdfe_coef_partial_out_wide(&S, NULL, want, d.N, round % 2 ? 1 : K, &declined);
            assert(!declined && !r.status && r.converged);
            /* twice: the second call of a numbered round derives nothing */
            for (int twice = 0; twice < 2; twice++)
            {
                memcpy(got, X, bytes);
                const HDFE_SolveResult p =
                    hdfe_coef_partial_out_wide(&S, plan, got, d.N, round % 2 ? 1 : K, &declined);
                assert(!declined && !p.status && p.iterations == r.iterations);
                assert(!memcmp(got, want, bytes));
            }
        }
        hdfe_coef_plan_free(plan);
        assert(live == base);
        state_close(&S);
        free(X);
        free(want);
        free(got);
        design_free(&d);
    }
}

/* got is want to the bit, or, after another number of iterations (the
 * factor that the iteration would have turned to could not be allocated, and
 * it went on without), the same projection */
static void same_or_solved(const design *d, const double *got, const double *want, const double *X,
                           int K, ST_int iterations, ST_int expected)
{
    if (!memcmp(got, want, (size_t)d->N * K * sizeof(double)))
        return;
    double weighted, row_worst;
    distance(d, got, X, K, &weighted, &row_worst);
    if (iterations == expected || !(weighted < ROUTE_LEFT))
        fprintf(stderr, "other residuals after %d iterations (%d expected): weighted %g\n",
                (int)iterations, (int)expected, weighted);
    assert(iterations != expected && weighted < ROUTE_LEFT);
}

/* Every allocation fails in turn: r(920) or the residuals, never a leak, and
 * a plan that solves the next call */
static void allocation_failures(const design *d, int K)
{
    const size_t bytes = (size_t)d->N * K * sizeof(double);
    double *X = columns_make(d, K);
    double *want = malloc(bytes), *got = malloc(bytes);
    assert(want && got);
    HDFE_State S;
    state_open(&S, d, K, 1e-9);
    int declined = 0;
    memcpy(want, X, bytes);
    const HDFE_SolveResult whole = hdfe_coef_partial_out_wide(&S, NULL, want, d->N, K, &declined);
    assert(!whole.status && whole.converged && !declined);
    const int base = live;
    for (int n = 1;; n++)
    {
        memcpy(got, X, bytes);
        allocations = 0;
        fail_alloc = n;
        const HDFE_SolveResult r = hdfe_coef_partial_out_wide(&S, NULL, got, d->N, K, &declined);
        const int reached = allocations >= n;
        fail_alloc = 0;
        assert(live == base && !declined);
        if (!reached)
        {
            assert(!r.status && n > 8);
            break;
        }
        assert(r.status == 920 || !r.status);
        if (!r.status)
            same_or_solved(d, got, want, X, K, r.iterations, whole.iterations);
        else
            assert(!r.converged);
    }
    /* with a plan, new (its structure is being built) or used (only the
     * weights' part and the scratch remain) */
    for (int used = 0; used < 2; used++)
    {
        for (int n = 1;; n++)
        {
            hdfe_coef_plan *plan = hdfe_coef_plan_create();
            assert(plan);
            if (used)
            {
                memcpy(got, X, bytes);
                assert(!hdfe_coef_partial_out_wide(&S, plan, got, d->N, 1, &declined).status);
            }
            memcpy(got, X, bytes);
            allocations = 0;
            fail_alloc = n;
            const HDFE_SolveResult r =
                hdfe_coef_partial_out_wide(&S, plan, got, d->N, K, &declined);
            const int reached = allocations >= n;
            fail_alloc = 0;
            assert(!declined && (r.status == 920 || !r.status));
            if (!r.status)
                same_or_solved(d, got, want, X, K, r.iterations, whole.iterations);
            memcpy(got, X, bytes);
            const HDFE_SolveResult again =
                hdfe_coef_partial_out_wide(&S, plan, got, d->N, K, &declined);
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

static int polls, cancel_after;
static int poll_host(void)
{
    return ++polls >= cancel_after;
}

/* Break at every point where the solve asks, without a plan and with one,
 * new or used: status 1, nothing asked afterwards, nothing left allocated,
 * and a plan that solves the next call */
static void cancellation(const design *d, int K)
{
    const size_t bytes = (size_t)d->N * K * sizeof(double);
    double *X = columns_make(d, K);
    double *want = malloc(bytes), *got = malloc(bytes);
    assert(want && got);
    HDFE_State S;
    state_open(&S, d, K, 1e-11);
    int declined = 0;
    memcpy(want, X, bytes);
    assert(!hdfe_coef_partial_out_wide(&S, NULL, want, d->N, K, &declined).status && !declined);
    const int base = live;
    for (int with = 0; with < 3; with++)
    {
        int finished = 0;
        for (int after = 1; !finished; after++)
        {
            hdfe_coef_plan *plan = with ? hdfe_coef_plan_create() : NULL;
            assert(!with || plan);
            if (with == 2)
            {
                memcpy(got, X, bytes);
                assert(!hdfe_coef_partial_out_wide(&S, plan, got, d->N, 1, &declined).status);
            }
            memcpy(got, X, bytes);
            polls = 0;
            cancel_after = after;
            ctools_cancel_begin(poll_host);
            const HDFE_SolveResult r =
                hdfe_coef_partial_out_wide(&S, plan, got, d->N, K, &declined);
            ctools_cancel_end();
            if (polls < after)
            {
                /* the solve ended before the Break */
                assert(!r.status && r.converged && after > 3 && !memcmp(got, want, bytes));
                finished = 1;
            }
            else
                assert(r.status == 1 && !r.converged && polls == after);
            if (plan)
            {
                memcpy(got, X, bytes);
                assert(!hdfe_coef_partial_out_wide(&S, plan, got, d->N, K, &declined).status);
                assert(!memcmp(got, want, bytes));
                hdfe_coef_plan_free(plan);
            }
            assert(live == base && !declined);
        }
    }
    state_close(&S);
    free(X);
    free(want);
    free(got);
}

static void failures(void)
{
    design d;
    /* S written out by the path, by the kept system, and not at all */
    design_make(&d, 400, 60, 3, 60, 1, 3, 1e-13, 2);
    allocation_failures(&d, 3);
    cancellation(&d, 3);
    design_free(&d);
    for (int weights = 2; weights <= 3; weights++)
    {
        design_make(&d, 1500, 1200, 3, 4, weights, 0, 0, 2);
        /* under the spread weights the iteration turns to the factor, and
         * goes on for thousands of iterations when that cannot be allocated:
         * once is enough */
        if (weights == 2 || threads == 1)
            allocation_failures(&d, 2);
        cancellation(&d, 2);
        design_free(&d);
        design_make(&d, 300, 200, 12, 200, weights, 0, 0, 2);
        allocation_failures(&d, 2);
        cancellation(&d, 2);
        design_free(&d);
    }
}

#ifdef _OPENMP
/* Large enough for every parallel loop: the same bits on one thread and on
 * four, with a plan as without, for the three ways of the sweep */
static void thread_counts(void)
{
    static const struct
    {
        int workers, firms, most, region, weights, tied, K, state, own;
    } cases[] = {
        {150000, 140000, 2, 50, 3, 0, 3, 1, 0},
        {150000, 3000, 3, 3000, 1, 4, 2, 1, 0},
        {150000, 800, 3, 20, 2, 0, 2, 1, 1},
        {30000, 2000, 12, 2000, 3, 0, 3, 2, 1},
    };
    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++)
    {
        design d;
        design_make(&d, cases[c].workers, cases[c].firms, cases[c].most, cases[c].region,
                    cases[c].weights, cases[c].tied, 1e-13, 2);
        const int K = cases[c].K;
        const size_t bytes = (size_t)d.N * K * sizeof(double);
        double *X = columns_make(&d, K);
        double *one = malloc(bytes), *four = malloc(bytes);
        assert(one && four);
        threads = 4;
        HDFE_State S;
        state_open(&S, &d, K, 1e-9);
        int declined = 0;
        omp_set_num_threads(1);
        memcpy(one, X, bytes);
        const HDFE_SolveResult r1 = hdfe_coef_partial_out_wide(&S, NULL, one, d.N, K, &declined);
        omp_set_num_threads(4);
        memcpy(four, X, bytes);
        const HDFE_SolveResult r4 = hdfe_coef_partial_out_wide(&S, NULL, four, d.N, K, &declined);
        assert(!declined && !r1.status && !r4.status && r1.iterations == r4.iterations);
        if (memcmp(one, four, bytes))
            fprintf(stderr, "case %d: residuals depend on the thread count\n", (int)c);
        assert(!memcmp(one, four, bytes));
        double weighted, row_worst;
        distance(&d, four, X, K, &weighted, &row_worst);
        if (!(weighted < (cases[c].tied ? 1e-7 : SHIFT_LEFT)) ||
            (cases[c].tied && !(row_worst < 1e-5)))
            fprintf(stderr, "case %d: weighted distance %g, largest of a row %g\n", (int)c,
                    weighted, row_worst);
        assert(weighted < (cases[c].tied ? 1e-7 : SHIFT_LEFT) &&
               (!cases[c].tied || row_worst < 1e-5));
        hdfe_coef_plan *plan = hdfe_coef_plan_create();
        assert(plan);
        for (int round = 0; round < 3; round++)
        {
            omp_set_num_threads(round == 1 ? 1 : 4);
            memcpy(one, X, bytes);
            assert(!hdfe_coef_partial_out_wide(&S, plan, one, d.N, K, &declined).status);
            assert(!memcmp(one, four, bytes));
            if (wide_of(plan)->state != cases[c].state || wide_of(plan)->own != cases[c].own)
                fprintf(stderr, "case %d: state %d own %d\n", (int)c, wide_of(plan)->state,
                        wide_of(plan)->own);
            assert(wide_of(plan)->state == cases[c].state && wide_of(plan)->own == cases[c].own);
        }
        omp_set_num_threads(4);
        hdfe_coef_plan_free(plan);
        state_close(&S);
        free(X);
        free(one);
        free(four);
        design_free(&d);
    }
    /* allocations inside the parallel loops fail cleanly too */
    design d;
    design_make(&d, 150000, 800, 3, 20, 2, 0, 0, 2);
    allocation_failures(&d, 2);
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
        ordinary();
        wide_designs();
        three_effects();
        plan_rounds();
        failures();
    }
#ifdef _OPENMP
    thread_counts();
#endif
    assert(!live);
    puts("PASS HDFE two effects under weights of any range: exact residuals, the three sweeps, "
         "the other entries' bits, plans, threads, Break and allocation failures");
    return 0;
}
