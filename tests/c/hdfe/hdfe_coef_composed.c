/* Three or more effects under weights of any range (hdfe_coef.c, "Three or
 * more effects under weights of any range"): the residuals against exact
 * ones, with levels of the other effects that the two solved together
 * explain, wholly, in part or but for light rows, and levels without weight;
 * the states that are
 * left to the rows, at once or after the first indicators, and what a plan
 * remembers of that; the bits of a call without a plan, of the solver's
 * entry and of a plan over changing weights; every allocation failure; Break
 * at every poll; and the same bits on one thread and on four. */
#include "../support/newcommands_mock.h"
void ctools_msg(const char *m, const char *f, ...)
{
    (void)m;
    (void)f;
}
#include "ctools_hdfe_utils.c"
#include "hdfe/hdfe_solver.c"

#define EFFECTS 4

typedef struct
{
    int N, cap, G, nlev[EFFECTS];
    int *lv[EFFECTS]; /* 0-based: workers, firms, years and, with G == 4, a fourth effect */
    double *w;
    double *e; /* 1 and -1 on the rows of the cycles, 0 elsewhere */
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
    for (int g = 0; g < EFFECTS; g++)
        free(d->lv[g]);
    free(d->w);
    free(d->e);
    memset(d, 0, sizeof(*d));
}

/* The weights of the ordinary rows. 1: within a factor of 13; 2: a tenth of
 * the rows 1e-13 of that; 3: spread evenly in logarithm over 1e-14..1; 4: as
 * 3, a third of the rows nothing. */
static double weight(int weights)
{
    if (weights == 4 && below(3) == 0)
        return 0.0;
    if (weights >= 3)
        return pow(10.0, -14.0 * uniform());
    return (weights == 2 && below(10) == 0 ? 1e-13 : 1.0) * (0.25 + 3 * uniform());
}

#define CYCLES 24
/* Levels of the fourth effect */
#define FOURTH 3

/*
 * Workers with one to `most` spells of one to three rows, each spell in a
 * firm of the worker's region of `region` firms, or with probability 0.05
 * in any firm; and CYCLES times four rows of one weight on two workers and
 * two firms, with e = 1, -1, -1, 1, every other cycle light where the design
 * has light rows.
 *
 * The third effect has `years` levels drawn at random, and `nested` more
 * that the first firms / 8 firms hold among themselves, each firm one: B
 * and F explain the indicators of those to the last digit. years == 0:
 * every firm holds one of the `nested` levels, and the effect explains
 * nothing that the firms do not. With `empty`, the rows of the first year
 * weigh nothing. G == 4: a fourth effect of FOURTH levels, at random.
 *
 * On the rows of a cycle the year is the firm's and the fourth level the
 * worker's, so that the two rows of a cycle in a level cancel in e: e is
 * orthogonal to every level of every effect under any such weights,
 * exactly, and the residual of a column made of level effects plus a
 * multiple of e is that multiple of e.
 *
 * The rows end up in a random order. The draws start from the arguments, so
 * a design is the same wherever it is made.
 */
static void design_make(design *d, int workers, int firms, int most, int region, int weights, int G,
                        int years, int nested, int empty)
{
    memset(d, 0, sizeof(*d));
    assert(workers > firms && firms >= 16 && (G == 3 || G == 4) && years + nested >= 2);
    rng = UINT64_C(0x9E3779B97F4A7C15) +
          (uint64_t)(workers + 3 * firms + 7 * most + 11 * region + 131 * weights + 1009 * G +
                     4001 * years + 9001 * nested + 17 * empty);
    for (int warm = 0; warm < 8; warm++)
        uniform();
    d->cap = workers * most * 3 + CYCLES * 4;
    d->G = G;
    for (int g = 0; g < G; g++)
    {
        d->lv[g] = malloc((size_t)d->cap * sizeof(int));
        assert(d->lv[g]);
    }
    d->w = malloc((size_t)d->cap * sizeof(double));
    d->e = malloc((size_t)d->cap * sizeof(double));
    assert(d->w && d->e);
    const int held = years ? firms / 8 : firms; /* the firms of the nested levels */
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
            {
                assert(d->N < d->cap);
                d->lv[0][d->N] = wk;
                d->lv[1][d->N] = firm;
                d->lv[2][d->N] = nested && firm < held ? years + firm % nested : below(years);
                if (G == 4)
                    d->lv[3][d->N] = below(FOURTH);
                d->w[d->N] = weight(weights);
                d->e[d->N] = 0.0;
                d->N++;
            }
        }
    }
    const double light = weights >= 2 ? 1e-13 : 1.0;
    for (int c = 0; c < CYCLES; c++)
    {
        const int b[2] = {below(workers), 0}, s[2] = {below(firms), 0};
        const int b2 = (b[0] + 1 + below(workers - 1)) % workers;
        const int s2 = (s[0] + 1 + below(firms - 1)) % firms;
        const double wc = (c % 2 ? light : 1.0) * (0.5 + uniform());
        for (int corner = 0; corner < 4; corner++)
        {
            const int wk = corner < 2 ? b[0] : b2, firm = corner % 2 ? s2 : s[0];
            assert(d->N < d->cap);
            d->lv[0][d->N] = wk;
            d->lv[1][d->N] = firm;
            d->lv[2][d->N] = nested && firm < held ? years + firm % nested : firm % years;
            if (G == 4)
                d->lv[3][d->N] = wk % FOURTH;
            d->w[d->N] = wc;
            d->e[d->N] = corner == 0 || corner == 3 ? 1.0 : -1.0;
            d->N++;
        }
    }
    d->nlev[0] = workers;
    d->nlev[1] = firms;
    d->nlev[2] = years + nested;
    d->nlev[3] = FOURTH;
    for (int i = 0; empty && i < d->N; i++)
    {
        if (d->lv[2][i] == 0 && d->e[i] == 0.0)
            d->w[i] = 0.0;
    }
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
    S->has_weights = 1;
    S->weight_type = 1;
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
        f->weighted_counts = calloc((size_t)d->nlev[g], sizeof(ST_double));
        assert(f->levels && f->counts && f->weighted_counts);
        for (int i = 0; i < d->N; i++)
        {
            f->levels[i] = d->lv[g][i] + 1;
            f->counts[d->lv[g][i]] += 1;
            f->weighted_counts[d->lv[g][i]] += d->w[i];
        }
    }
    assert(!ctools_hdfe_alloc_buffers(S, 0, K));
}
/* The weighted level counts, which the iteration on the rows reads, after
 * the design's weights changed */
static void state_counts(HDFE_State *S, const design *d)
{
    for (int g = 0; g < d->G; g++)
    {
        FE_Factor *f = &S->factors[g];
        memset(f->weighted_counts, 0, (size_t)d->nlev[g] * sizeof(ST_double));
        for (int i = 0; i < d->N; i++)
            f->weighted_counts[d->lv[g][i]] += d->w[i];
    }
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
            const double off = got[(size_t)k * d->N + i] - (k + 1) * d->e[i];
            num += d->w[i] * off * off;
            den += d->w[i] * X[(size_t)k * d->N + i] * X[(size_t)k * d->N + i];
            if (d->w[i] > 0 && fabs(off) > *row_worst)
                *row_worst = fabs(off);
        }
        assert(den > 0);
        if (sqrt(num / den) > *weighted)
            *weighted = sqrt(num / den);
    }
}

/* What the composition keeps in the plan, and whether its first indicators
 * left the state to the rows under the weights numbered as now */
static const hc3_kept *composed_of(const hdfe_coef_plan *plan)
{
    assert(plan->wide);
    return (const hc3_kept *)plan->wide;
}

/*
 * A design the composition solves. every_row: the bound on the largest
 * difference of a row from its exact residual, for a design whose heavier
 * rows tie every firm and place every year; 0: light rows may tie groups of
 * firms, and only the weighted distance is bounded, by `within`.
 */
static void solved(const design *d, int K, double tolerance, double within, double every_row)
{
    const size_t bytes = (size_t)d->N * K * sizeof(double);
    double *X = columns_make(d, K);
    double *got = malloc(bytes), *two = malloc(bytes);
    assert(got && two);
    HDFE_State S;
    state_open(&S, d, K, tolerance);
    const int base = live;
    assert(!hdfe_coef_applies(&S) && hdfe_coef_applies_wide(&S));
    assert(hdfe_coef_wide_route_of(&S, NULL) == HDFE_COEF_WIDE_COMPOSED);
    hdfe_coef_plan *plan = hdfe_coef_plan_create();
    assert(plan);
    int declined = 0;
    memcpy(got, X, bytes);
    HDFE_SolveResult r =
        hdfe_coef_partial_out_plan(&S, plan, got, d->N, K, HDFE_COEF_AUTO, &declined);
    assert(declined && !r.status && !memcmp(got, X, bytes) && !plan->kept && !plan->wide);
    r = hdfe_coef_partial_out_wide(&S, plan, got, d->N, K, &declined);
    if (declined || r.status)
        fprintf(stderr, "declined %d, status %d\n", declined, (int)r.status);
    assert(!declined && !r.status && r.converged && !plan->kept && !composed_of(plan)->left_id);
    double weighted, row_worst;
    distance(d, got, X, K, &weighted, &row_worst);
    if (!(weighted < within) || (every_row > 0 && !(row_worst < every_row)))
        fprintf(stderr, "weighted distance %g (bound %g), largest of a row %g (bound %g)\n",
                weighted, within, row_worst, every_row);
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
    /* weights with a number give the same bits, and one column those of its
     * own call */
    hdfe_coef_plan_weights_id(plan, 5);
    for (int twice = 0; twice < 2; twice++)
    {
        memcpy(two, X, bytes);
        assert(!hdfe_coef_partial_out_wide(&S, plan, two, d->N, K, &declined).status);
        assert(!declined && !memcmp(two, got, bytes));
        assert(hdfe_coef_wide_route_of(&S, plan) == HDFE_COEF_WIDE_COMPOSED);
    }
    hdfe_coef_plan_free(plan);
    assert(live == base);
    state_close(&S);
    free(X);
    free(got);
    free(two);
}

static void composed_designs(void)
{
    design d;
    for (int weights = 2; weights <= 4; weights++)
    {
        /* firms in regions of six that the heavier rows tie, five years and
         * with them a fourth effect: every row (the weighted distance is 6e-14
         * to 7e-13 and the rows are within 4e-12 to 2e-9 in the designs of
         * this function that ask for them) */
        design_make(&d, 400, 60, 3, 6, weights, 3, 5, 0, 0);
        solved(&d, 3, 1e-11, 1e-10, 1e-7);
        design_free(&d);
        design_make(&d, 400, 60, 3, 6, weights, 4, 5, 0, 0);
        solved(&d, 2, 1e-11, 1e-10, 1e-7);
        design_free(&d);
        /* firms in groups of four that few rows tie, light ones among them:
         * the weighted fit (2e-10 to 4e-10 at a tolerance of 1e-9, with rows
         * off by 0.01 to 0.08, as two effects leave them), more years than
         * the first indicators */
        design_make(&d, 1500, 1200, 3, 4, weights, 3, 12, 0, 0);
        solved(&d, 3, 1e-9, 1e-8, 0);
        design_free(&d);
        /* two years that eight firms hold among themselves, and beside them
         * a year whose rows weigh nothing: those levels are held, and the
         * residuals are the same */
        design_make(&d, 400, 64, 3, 8, weights, 3, 5, 2, 1);
        solved(&d, 3, 1e-11, 1e-10, 1e-7);
        design_free(&d);
        /* every year is some firms': nothing is left of the composition but
         * the two effects */
        design_make(&d, 400, 64, 3, 8, weights, 3, 0, 5, 0);
        solved(&d, 2, 1e-11, 1e-10, 1e-7);
        design_free(&d);
    }
}

/*
 * Levels in doubt. Of the two years that eight firms hold among themselves,
 * the first is given rows at other firms that weigh `share` of it in all:
 * the firms explain its indicator but for those rows, and with a share
 * below a hundred times the tolerance of the indicators' solves the factor
 * of the levels does not take it. The second is halved at random into two
 * levels, whose indicators add up to those firms': each is placed within
 * the firms, and the two together are explained to the last digit.
 */
#define DOUBT_YEARS 5
static void doubtful_make(design *d, int weights, double share)
{
    const int firms = 64, years = DOUBT_YEARS, nested = 2;
    design_make(d, 400, firms, 3, 8, weights, 3, years, nested, 0);
    const int held = firms / 8, half = years + nested;
    double level_weight = 0;
    int ties = 0;
    for (int i = 0; i < d->N; i++)
    {
        if (d->lv[2][i] == years)
            level_weight += d->w[i];
        else if (d->e[i] == 0.0 && d->lv[1][i] >= held && i % 8 == 0)
            ties++;
        if (d->e[i] == 0.0 && d->lv[2][i] == years + 1 && below(2) == 0)
            d->lv[2][i] = half;
    }
    assert(level_weight > 0 && ties > 20);
    for (int i = 0; i < d->N; i++)
    {
        if (d->e[i] == 0.0 && d->lv[1][i] >= held && i % 8 == 0)
        {
            d->lv[2][i] = years;
            d->w[i] = share * level_weight / ties * (0.5 + uniform());
        }
    }
    d->nlev[2] = half + 1;
}

/* The first year is solved for, through the vector of its own that the
 * projection of its indicator leaves, and one of the halves is held: the
 * weighted distance is 2e-10 to 8e-10 and every row within 4e-7 at this
 * tolerance of 1e-8. A call that held the first year, as a pivot of 5e-7
 * taken for the error of the sums would have it, leaves 5e-5 to 2e-4, the
 * tie rows off by 0.7 to 1.2, and may not report that as converged. */
static void doubtful_levels(void)
{
    for (int weights = 2; weights <= 4; weights++)
    {
        design d;
        const int K = 3;
        doubtful_make(&d, weights, 5e-7);
        solved(&d, K, 1e-8, 1e-7, 1e-5);

        double *X = columns_make(&d, K);
        HDFE_State S;
        state_open(&S, &d, K, 1e-8);
        hdfe_coef_plan *plan = hdfe_coef_plan_create();
        assert(plan);
        int declined = 0;
        const HDFE_SolveResult r = hdfe_coef_partial_out_wide(&S, plan, X, d.N, K, &declined);
        assert(!r.status && !declined && r.converged);
        const hc3_kept *T = composed_of(plan);
        if (T->own != 1 || T->held != 1 || T->taken != DOUBT_YEARS)
            fprintf(stderr, "weights %d: taken %d, own %d, held %d\n", weights, (int)T->taken,
                    (int)T->own, (int)T->held);
        assert(T->taken == DOUBT_YEARS && T->own == 1 && T->held == 1);
        hdfe_coef_plan_free(plan);
        state_close(&S);
        free(X);
        design_free(&d);
    }
}

/* States the composition does not take: the iteration on the rows, to the
 * bit */
static void left_to_rows(void)
{
    const int K = 2;
    for (int kind = 0; kind < 3; kind++)
    {
        design d;
        /* 0: more levels than HC3_MAX_LEVELS beside the reference, declined
         * at once; 1: a slope, the same; 2: workers who move between any two
         * firms, left by the first indicators */
        if (kind == 0)
            design_make(&d, 3000, 300, 3, 6, 2, 3, HC3_MAX_LEVELS + 2, 0, 0);
        else if (kind == 1)
            design_make(&d, 400, 60, 3, 6, 2, 3, 5, 0, 0);
        else
            design_make(&d, 600, 40, 6, 40, 2, 3, 5, 0, 0);
        const size_t bytes = (size_t)d.N * K * sizeof(double);
        double *X = columns_make(&d, K);
        double *want = malloc(bytes), *got = malloc(bytes);
        assert(want && got);
        HDFE_State S;
        state_open(&S, &d, K, 1e-6);
        const int base = live;
        if (kind == 1)
            S.factors[2].slope = d.e;
        assert(!hdfe_coef_applies(&S) && hdfe_coef_applies_wide(&S) == (kind == 2));
        assert(hdfe_coef_wide_route_of(&S, NULL) ==
               (kind == 2 ? HDFE_COEF_WIDE_COMPOSED : HDFE_COEF_WIDE_ROWS));
        hdfe_coef_plan *plan = hdfe_coef_plan_create();
        assert(plan);
        int declined = 0;
        memcpy(got, X, bytes);
        HDFE_SolveResult r = hdfe_coef_partial_out_wide(&S, plan, got, d.N, K, &declined);
        assert(declined && !r.status && !memcmp(got, X, bytes) && !plan->kept);
        HDFE_SolveResult rows = {0, 0, 0};
        if (kind == 1)
            S.factors[2].slope = NULL;
        else
        {
            memcpy(want, X, bytes);
            rows = partial_out_columns(&S, want, d.N, K, threads);
            assert(!rows.status && rows.converged);
            for (int way = 0; way < 2; way++)
            {
                memcpy(got, X, bytes);
                const HDFE_SolveResult w = partial_out_columns_wide(&S, got, d.N, K, threads,
                                                                    way ? plan : NULL, NULL, NULL);
                assert(w.status == rows.status && w.converged == rows.converged &&
                       w.iterations == rows.iterations && !memcmp(got, want, bytes));
            }
        }
        if (kind == 2)
        {
            /* weights with a number: the plan knows after one call that the
             * state is left, until the weights or the indicators' tolerance
             * are others */
            assert(!composed_of(plan)->left_id);
            hdfe_coef_plan_weights_id(plan, 7);
            assert(hdfe_coef_wide_route_of(&S, plan) == HDFE_COEF_WIDE_COMPOSED);
            for (int twice = 0; twice < 2; twice++)
            {
                memcpy(got, X, bytes);
                r = hdfe_coef_partial_out_wide(&S, plan, got, d.N, K, &declined);
                assert(declined && !r.status && !memcmp(got, X, bytes));
                assert(composed_of(plan)->left_id == 7);
                assert(hdfe_coef_wide_route_of(&S, plan) == HDFE_COEF_WIDE_ROWS);
                assert(hdfe_coef_wide_route_of(&S, NULL) == HDFE_COEF_WIDE_COMPOSED);
            }
            memcpy(got, X, bytes);
            const HDFE_SolveResult w =
                partial_out_columns_wide(&S, got, d.N, K, threads, plan, NULL, NULL);
            assert(!w.status && w.iterations == rows.iterations && !memcmp(got, want, bytes));
            S.tolerance = 1e-12;
            assert(hdfe_coef_wide_route_of(&S, plan) == HDFE_COEF_WIDE_COMPOSED);
            S.tolerance = 1e-6;
            hdfe_coef_plan_weights_id(plan, 8);
            assert(hdfe_coef_wide_route_of(&S, plan) == HDFE_COEF_WIDE_COMPOSED);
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

/* The caller's own limit on the levels (hdfe_coef_partial_out_wide_levels):
 * none sends a state the composition takes to the rows at once, with the
 * columns as they came; more than HC3_MAX_LEVELS lets it take a state it
 * otherwise declines, with the same outcome and the same bits with a plan
 * and without, and the limit of the call before leaves nothing behind */
static void caller_levels(void)
{
    const int K = 2;
    design d;
    design_make(&d, 400, 60, 3, 6, 2, 3, 5, 0, 0);
    size_t bytes = (size_t)d.N * K * sizeof(double);
    double *X = columns_make(&d, K);
    double *got = malloc(bytes), *two = malloc(bytes);
    assert(got && two);
    HDFE_State S;
    state_open(&S, &d, K, 1e-11);
    int base = live, declined = 0;
    hdfe_coef_plan *plan = hdfe_coef_plan_create();
    assert(plan);
    assert(hdfe_coef_wide_route_levels(&S, NULL, HC3_MAX_LEVELS) == HDFE_COEF_WIDE_COMPOSED);
    assert(hdfe_coef_wide_route_levels(&S, NULL, 4) == HDFE_COEF_WIDE_COMPOSED);
    assert(hdfe_coef_wide_route_levels(&S, NULL, 3) == HDFE_COEF_WIDE_ROWS);
    assert(hdfe_coef_wide_route_levels(&S, plan, 0) == HDFE_COEF_WIDE_ROWS);
    for (int way = 0; way < 2; way++)
    {
        memcpy(got, X, bytes);
        const HDFE_SolveResult r =
            hdfe_coef_partial_out_wide_levels(&S, way ? plan : NULL, got, d.N, K, way ? 0 : 3,
                                              &declined);
        assert(declined && !r.status && !memcmp(got, X, bytes) && !plan->kept && !plan->wide);
    }
    /* the rows then, through the solver's entry, which says so */
    memcpy(two, X, bytes);
    const HDFE_SolveResult rows = partial_out_columns(&S, two, d.N, K, threads);
    assert(!rows.status && rows.converged);
    int on_rows = 0;
    memcpy(got, X, bytes);
    HDFE_SolveResult r =
        partial_out_columns_wide_levels(&S, got, d.N, K, threads, plan, NULL, NULL, 0, &on_rows);
    assert(on_rows == 1 && !r.status && r.iterations == rows.iterations &&
           !memcmp(got, two, bytes));
    /* and the composition from the same plan, as if nothing had been asked */
    memcpy(got, X, bytes);
    r = partial_out_columns_wide_levels(&S, got, d.N, K, threads, plan, NULL, NULL,
                                        HDFE_COEF_COMPOSE_LEVELS, &on_rows);
    assert(on_rows == 0 && !r.status && r.converged);
    memcpy(two, X, bytes);
    assert(!partial_out_columns_wide(&S, two, d.N, K, threads, NULL, NULL, NULL).status);
    assert(!memcmp(got, two, bytes));
    hdfe_coef_plan_free(plan);
    assert(live == base);
    state_close(&S);
    free(X);
    free(got);
    free(two);
    design_free(&d);

    /* more years than HC3_MAX_LEVELS on firms in groups of four that few
     * rows tie */
    design_make(&d, 1500, 1200, 3, 4, 2, 3, HC3_MAX_LEVELS + 40, 0, 0);
    bytes = (size_t)d.N * K * sizeof(double);
    X = columns_make(&d, K);
    got = malloc(bytes);
    two = malloc(bytes);
    assert(got && two);
    state_open(&S, &d, K, 1e-9);
    base = live;
    plan = hdfe_coef_plan_create();
    assert(plan);
    assert(hdfe_coef_wide_route_of(&S, NULL) == HDFE_COEF_WIDE_ROWS);
    assert(hdfe_coef_wide_route_levels(&S, NULL, HC3_MAX_LEVELS + 39) == HDFE_COEF_WIDE_COMPOSED);
    assert(hdfe_coef_wide_route_levels(&S, NULL, HC3_MAX_LEVELS + 38) == HDFE_COEF_WIDE_ROWS);
    /* asked for more than the most: the most */
    assert(HC3_MAX_LEVELS + 39 <= HDFE_COEF_COMPOSE_LEVELS_MOST);
    assert(hdfe_coef_wide_route_levels(&S, NULL, 1 << 30) == HDFE_COEF_WIDE_COMPOSED);
    memcpy(got, X, bytes);
    r = hdfe_coef_partial_out_wide(&S, plan, got, d.N, K, &declined);
    assert(declined && !r.status && !memcmp(got, X, bytes) && !plan->wide);
    r = hdfe_coef_partial_out_wide_levels(&S, plan, got, d.N, K, HDFE_COEF_COMPOSE_LEVELS_MOST,
                                          &declined);
    /* taken and right: the caller's limit is what let it through */
    {
        double weighted, row_worst;
        distance(&d, got, X, K, &weighted, &row_worst);
        if (declined || !(weighted < 1e-8))
            fprintf(stderr, "caller_levels: declined %d, weighted distance %g\n", declined,
                    weighted);
        assert(!declined && !r.status && r.converged && weighted < 1e-8);
    }
    memcpy(two, X, bytes);
    const HDFE_SolveResult bare = hdfe_coef_partial_out_wide_levels(
        &S, NULL, two, d.N, K, HDFE_COEF_COMPOSE_LEVELS_MOST, &declined);
    assert(!declined && !bare.status && bare.iterations == r.iterations &&
           !memcmp(two, got, bytes));
    /* the plan that composed is asked for the module's own limit again */
    memcpy(two, X, bytes);
    r = hdfe_coef_partial_out_wide(&S, plan, two, d.N, K, &declined);
    assert(declined && !r.status && !memcmp(two, X, bytes));
    hdfe_coef_plan_free(plan);
    assert(live == base);
    state_close(&S);
    free(X);
    free(got);
    free(two);
    design_free(&d);
}

/* One plan while the weights change, between ranges the other entries take
 * and ranges they decline, numbered or not: at every call what a call
 * without a plan does, to the bit */
static void plan_rounds(void)
{
    static const int ranges[] = {3, 1, 2, 2, 4, 1, 3};
    for (int shape = 0; shape < 2; shape++)
    {
        const int K = 3;
        design d;
        if (shape)
            design_make(&d, 1500, 1200, 3, 4, 1, 3, 12, 0, 0);
        else
            design_make(&d, 400, 60, 3, 6, 1, 4, 5, 0, 0);
        const size_t bytes = (size_t)d.N * K * sizeof(double);
        double *X = columns_make(&d, K);
        double *want = malloc(bytes), *got = malloc(bytes);
        assert(want && got);
        HDFE_State S;
        state_open(&S, &d, K, 1e-10);
        const int base = live;
        hdfe_coef_plan *plan = hdfe_coef_plan_create();
        assert(plan);
        int composed = 0;
        for (size_t round = 0; round < 2 * sizeof(ranges) / sizeof(ranges[0]); round++)
        {
            const int numbered = round >= sizeof(ranges) / sizeof(ranges[0]);
            reweigh(&d, ranges[round % (sizeof(ranges) / sizeof(ranges[0]))]);
            hdfe_coef_plan_weights_id(plan, numbered ? round + 1 : 0);
            int declined = 0, alone = 0;
            memcpy(want, X, bytes);
            const HDFE_SolveResult r =
                hdfe_coef_partial_out_wide(&S, NULL, want, d.N, round % 2 ? 1 : K, &alone);
            assert(!alone && !r.status && r.converged);
            composed += hdfe_coef_wide_route_of(&S, NULL) == HDFE_COEF_WIDE_COMPOSED;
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
        assert(composed == 10 && plan->kept && plan->wide);
        hdfe_coef_plan_free(plan);
        assert(live == base);
        state_close(&S);
        free(X);
        free(want);
        free(got);
        design_free(&d);
    }
}

/* got is the projection of X: the exact residuals within what a solve that
 * went another way may leave (the factor that the iteration of the two
 * effects would have turned to could not be allocated, and it went on
 * without) */
#define ROUTE_LEFT 1e-5
static void projected(const design *d, const double *got, const double *X, int K)
{
    double weighted, row_worst;
    distance(d, got, X, K, &weighted, &row_worst);
    if (!(weighted < ROUTE_LEFT))
        fprintf(stderr, "other residuals: weighted %g\n", weighted);
    assert(weighted < ROUTE_LEFT);
}

/* What a call that an allocation failed in may return: r(920); the
 * residuals; or the columns left to the rows, less a combination of the
 * effects at most, so that the iteration on the rows projects them */
static void after_failure(HDFE_State *S, const design *d, HDFE_SolveResult r, int declined,
                          double *got, const double *want, const double *X, int K)
{
    const size_t bytes = (size_t)d->N * K * sizeof(double);
    assert(r.status == 920 || !r.status);
    if (r.status)
    {
        assert(!r.converged && !declined);
        return;
    }
    if (declined)
    {
        /* an iteration limit below HDFE_COEF_MIN_MAXITER: the rows at once */
        const ST_int limit = S->maxiter;
        S->maxiter = HDFE_COEF_MIN_MAXITER - 1;
        const HDFE_SolveResult rows = partial_out_columns(S, got, d->N, K, threads);
        S->maxiter = limit;
        assert(!rows.status && rows.converged);
    }
    if (declined || memcmp(got, want, bytes))
        projected(d, got, X, K);
}

/* Every allocation fails in turn: r(920), the residuals, or columns that the
 * rows project; never a leak, and a plan that solves the next call */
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
        assert(live == base);
        if (!reached)
        {
            assert(!r.status && !declined && n > 12 && !memcmp(got, want, bytes));
            break;
        }
        after_failure(&S, d, r, declined, got, want, X, K);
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
                assert(!declined);
            }
            memcpy(got, X, bytes);
            allocations = 0;
            fail_alloc = n;
            const HDFE_SolveResult r =
                hdfe_coef_partial_out_wide(&S, plan, got, d->N, K, &declined);
            const int reached = allocations >= n;
            fail_alloc = 0;
            after_failure(&S, d, r, declined, got, want, X, K);
            memcpy(got, X, bytes);
            const HDFE_SolveResult again =
                hdfe_coef_partial_out_wide(&S, plan, got, d->N, K, &declined);
            assert(!again.status && !declined && !memcmp(got, want, bytes));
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
                assert(!r.status && r.converged && after > 6 && !memcmp(got, want, bytes));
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
    /* years that are solved for and years that are held, three effects and
     * four */
    design_make(&d, 400, 64, 3, 8, 2, 3, 5, 2, 1);
    allocation_failures(&d, 3);
    cancellation(&d, 3);
    design_free(&d);
    design_make(&d, 400, 60, 3, 6, 3, 4, 5, 0, 0);
    allocation_failures(&d, 2);
    cancellation(&d, 2);
    design_free(&d);
    /* a year in doubt at both tolerances that is kept through its own
     * vector, and one that is held after its indicator was projected again */
    doubtful_make(&d, 2, 2e-10);
    allocation_failures(&d, 3);
    cancellation(&d, 3);
    design_free(&d);
}

#ifdef _OPENMP
/* Large enough for every parallel loop: the same bits on one thread and on
 * four, with a plan as without */
static void thread_counts(void)
{
    static const struct
    {
        int workers, firms, most, region, weights, G, years, nested, K;
    } cases[] = {
        {60000, 20000, 3, 20, 3, 3, 12, 0, 3},
        {60000, 2000, 3, 20, 2, 4, 6, 2, 2},
    };
    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++)
    {
        design d;
        design_make(&d, cases[c].workers, cases[c].firms, cases[c].most, cases[c].region,
                    cases[c].weights, cases[c].G, cases[c].years, cases[c].nested, 0);
        assert(d.N > HDFE_COEF_PARALLEL_MIN);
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
        assert(!declined);
        omp_set_num_threads(4);
        memcpy(four, X, bytes);
        const HDFE_SolveResult r4 = hdfe_coef_partial_out_wide(&S, NULL, four, d.N, K, &declined);
        assert(!declined && !r1.status && !r4.status && r1.iterations == r4.iterations);
        if (memcmp(one, four, bytes))
            fprintf(stderr, "case %d: residuals depend on the thread count\n", (int)c);
        assert(!memcmp(one, four, bytes));
        double weighted, row_worst;
        distance(&d, four, X, K, &weighted, &row_worst);
        /* 1e-11 and 7e-11 at this tolerance of 1e-9 */
        if (!(weighted < 1e-8))
            fprintf(stderr, "case %d: weighted distance %g, largest of a row %g\n", (int)c,
                    weighted, row_worst);
        assert(weighted < 1e-8);
        hdfe_coef_plan *plan = hdfe_coef_plan_create();
        assert(plan);
        for (int round = 0; round < 3; round++)
        {
            omp_set_num_threads(round == 1 ? 1 : 4);
            memcpy(one, X, bytes);
            assert(!hdfe_coef_partial_out_wide(&S, plan, one, d.N, K, &declined).status);
            assert(!declined && !memcmp(one, four, bytes));
        }
        omp_set_num_threads(4);
        hdfe_coef_plan_free(plan);
        state_close(&S);
        free(X);
        free(one);
        free(four);
        design_free(&d);
    }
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
        composed_designs();
        doubtful_levels();
        left_to_rows();
        caller_levels();
        plan_rounds();
        failures();
    }
#ifdef _OPENMP
    thread_counts();
#endif
    assert(!live);
    puts("PASS HDFE three and four effects under weights of any range: exact residuals, held "
         "levels, states left to the rows, plans, threads, Break and allocation failures");
    return 0;
}
