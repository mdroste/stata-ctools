/* Coefficient-space projection: every method against an orthogonalization of
 * the dummies on small designs, the dispatch of partial_out_columns(), the
 * iteration limit, Break, thread-count invariance on large designs, and every
 * allocation failure without a leak. */
/* Three or more effects: every effect of more than four levels gets an
 * approximate Cholesky factor in the block preconditioner (2048 in the
 * plugin), so that the small designs below exercise it */
#define HCM_BLOCK_MIN_LEVELS 4
#include <float.h>
#include "../support/newcommands_mock.h"
void ctools_msg(const char *m, const char *f, ...)
{
    (void)m;
    (void)f;
}
#include "ctools_hdfe_utils.c"
#include "hdfe/hdfe_solver.c"

enum
{
    MAXG = 4
};
typedef struct
{
    int N, G, nlev[MAXG];
    int *lv[MAXG]; /* 0-based */
    double *w;     /* NULL: unweighted */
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
static double normal(void)
{
    double u = uniform(), v = uniform();
    return sqrt(-2 * log(u + 1e-300)) * cos(6.283185307179586 * v);
}

static void design_free(design *d)
{
    for (int g = 0; g < MAXG; g++)
        free(d->lv[g]);
    free(d->w);
    memset(d, 0, sizeof(*d));
}

/* layout 0: every effect drawn at random (repeated cells, rows in no order);
 * 1: effects 0 and 1 in two blocks that share no level (two components);
 * 2: rows grouped by effect 0, the levels of effect 1 increasing within it
 *    (no repeated cell), one to four rows per level;
 * 3: as 0 with the last effect nested in the one before it;
 * 5, 6: workers of ten rows and their firms (below).
 * weights 0: none, 1: positive, 2: a third of the rows weigh nothing. */
static void design_make(design *d, int N, int G, const int *nlev, int layout, int weights)
{
    memset(d, 0, sizeof(*d));
    d->G = G;
    for (int g = 0; g < G; g++)
        d->nlev[g] = nlev[g];
    if (layout == 2)
    {
        N = 0;
        int *cells = malloc((size_t)nlev[0] * 4 * sizeof(int));
        int *counts = malloc((size_t)nlev[0] * sizeof(int));
        assert(cells && counts);
        for (int f = 0; f < nlev[0]; f++)
        {
            int want = 1 + below(4), have = 0;
            for (int j = 0; j < nlev[1] && have < want; j++)
            {
                if (below(nlev[1] - j) < want - have)
                    cells[f * 4 + have++] = j;
            }
            counts[f] = have;
            N += have;
        }
        for (int g = 0; g < G; g++)
        {
            d->lv[g] = malloc((size_t)N * sizeof(int));
            assert(d->lv[g]);
        }
        for (int f = 0, i = 0; f < nlev[0]; f++)
        {
            for (int c = 0; c < counts[f]; c++, i++)
            {
                d->lv[0][i] = f;
                d->lv[1][i] = cells[f * 4 + c];
                for (int g = 2; g < G; g++)
                    d->lv[g][i] = below(nlev[g]);
            }
        }
        free(cells);
        free(counts);
    }
    else if (layout == 5)
    {
        /* workers of ten rows (effect 0) who move to the next firm of a
         * chain (effect 1) with probability 0.15: a graph the diagonal
         * preconditioner needs thousands of steps for */
        d->nlev[0] = (N + 9) / 10;
        for (int g = 0; g < G; g++)
        {
            d->lv[g] = malloc((size_t)N * sizeof(int));
            assert(d->lv[g]);
        }
        const int W = d->nlev[0];
        int firm = 0;
        for (int i = 0; i < N; i++)
        {
            const int wk = i / 10;
            if (i % 10 == 0)
                firm = (int)((long long)wk * nlev[1] / W);
            else if (uniform() < 0.15 && firm + 1 < nlev[1])
                firm++;
            d->lv[0][i] = wk;
            d->lv[1][i] = firm;
            for (int g = 2; g < G; g++)
                d->lv[g][i] = below(nlev[g]);
        }
    }
    else if (layout == 6)
    {
        /* workers of ten rows (effect 0) who move to a firm drawn at random
         * (effect 1) with probability 0.15: rows grouped by worker, few of
         * them a move, and firms the diagonal preconditioner settles in tens
         * of steps */
        d->nlev[0] = (N + 9) / 10;
        for (int g = 0; g < G; g++)
        {
            d->lv[g] = malloc((size_t)N * sizeof(int));
            assert(d->lv[g]);
        }
        int firm = 0;
        for (int i = 0; i < N; i++)
        {
            if (i % 10 == 0 || uniform() < 0.15)
                firm = below(nlev[1]);
            d->lv[0][i] = i / 10;
            d->lv[1][i] = firm;
            for (int g = 2; g < G; g++)
                d->lv[g][i] = below(nlev[g]);
        }
    }
    else
    {
        for (int g = 0; g < G; g++)
        {
            d->lv[g] = malloc((size_t)N * sizeof(int));
            assert(d->lv[g]);
        }
        for (int i = 0; i < N; i++)
        {
            const int block = layout == 1 ? below(2) : 0;
            for (int g = 0; g < G; g++)
            {
                int l = below(nlev[g]);
                if (layout == 1 && g < 2)
                    l = block * (nlev[g] / 2) + below(nlev[g] / 2);
                if (layout == 3 && g == G - 1)
                    l = d->lv[g - 1][i] * nlev[g] / nlev[g - 1];
                d->lv[g][i] = l;
            }
        }
    }
    d->N = N;
    if (weights)
    {
        d->w = malloc((size_t)N * sizeof(double));
        assert(d->w);
        for (int i = 0; i < N; i++)
            d->w[i] = weights == 2 && below(3) == 0 ? 0.0 : 0.25 + 3 * uniform();
    }
}

/* K columns: noise, effects of every level, and in every third column level
 * means a million times the noise */
static double *columns_make(const design *d, int K)
{
    double *X = malloc((size_t)d->N * K * sizeof(double));
    assert(X);
    for (int k = 0; k < K; k++)
    {
        for (int i = 0; i < d->N; i++)
        {
            double v = normal();
            for (int g = 0; g < d->G; g++)
                v += sin(0.7 * (k + 1) * (d->lv[g][i] + 1) + g);
            if (k % 3 == 2)
                v += 1e6 * (1 + d->lv[0][i] % 5) + 3e5 * (d->lv[1][i] % 3);
            X[(size_t)k * d->N + i] = v;
        }
    }
    return X;
}

static void state_open(HDFE_State *S, const design *d, int K, double tolerance, int maxiter)
{
    memset(S, 0, sizeof(*S));
    S->G = d->G;
    S->N = d->N;
    S->K = K;
    S->maxiter = maxiter;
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

static double wdot(const design *d, const double *a, const double *b)
{
    double s = 0;
    for (int i = 0; i < d->N; i++)
        s += (d->w ? d->w[i] : 1.0) * a[i] * b[i];
    return s;
}

/* out = the K columns less their weighted least-squares fit on the dummies
 * of every effect: Gram-Schmidt on the dummies, each orthogonalized twice and
 * dropped when nothing of it is left */
static void reference(const design *d, const double *X, int K, double *out)
{
    const int N = d->N;
    int total = 0, nq = 0;
    for (int g = 0; g < d->G; g++)
        total += d->nlev[g];
    double *Q = malloc((size_t)total * N * sizeof(double));
    double *c = malloc((size_t)N * sizeof(double));
    assert(Q && c);
    for (int g = 0; g < d->G; g++)
    {
        for (int l = 0; l < d->nlev[g]; l++)
        {
            for (int i = 0; i < N; i++)
                c[i] = d->lv[g][i] == l;
            const double before = wdot(d, c, c);
            if (!(before > 0))
                continue;
            for (int pass = 0; pass < 2; pass++)
            {
                for (int q = 0; q < nq; q++)
                {
                    const double *col = Q + (size_t)q * N;
                    const double p = wdot(d, col, c);
                    for (int i = 0; i < N; i++)
                        c[i] -= p * col[i];
                }
            }
            const double after = wdot(d, c, c);
            if (!(after > 1e-12 * before))
                continue;
            const double scale = 1 / sqrt(after);
            for (int i = 0; i < N; i++)
                Q[(size_t)nq * N + i] = c[i] * scale;
            nq++;
        }
    }
    memcpy(out, X, (size_t)N * K * sizeof(double));
    for (int k = 0; k < K; k++)
    {
        double *x = out + (size_t)k * N;
        for (int pass = 0; pass < 2; pass++)
        {
            for (int q = 0; q < nq; q++)
            {
                const double *col = Q + (size_t)q * N;
                const double p = wdot(d, col, x);
                for (int i = 0; i < N; i++)
                    x[i] -= p * col[i];
            }
        }
    }
    free(Q);
    free(c);
}

/* Largest over the columns of the weighted distance from the reference
 * relative to the reference's weighted norm (rows that weigh nothing have no
 * unique residual). A design that fits a column exactly leaves a residual of
 * rounding only, so the norm is not taken below 1e-6 of the column's. */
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

static const hdfe_coef_method methods[] = {HDFE_COEF_AUTO, HDFE_COEF_DENSE, HDFE_COEF_PCG,
                                           HDFE_COEF_PCG_LAP};

static void small_designs(void)
{
    static const int shapes[][1 + MAXG] = {
        {2, 30, 6, 0, 0}, {2, 6, 30, 0, 0},  {2, 40, 24, 0, 0},
        {3, 25, 6, 4, 0}, {3, 6, 25, 12, 0}, {4, 20, 6, 4, 2},
    };
    for (size_t s = 0; s < sizeof(shapes) / sizeof(shapes[0]); s++)
        for (int layout = 0; layout < 4; layout++)
            for (int weights = 0; weights < 3; weights++)
                for (int K = 3; K <= 19; K += 16)
                {
                    const int G = shapes[s][0];
                    design d;
                    design_make(&d, 260, G, shapes[s] + 1, layout, weights);
                    double *X = columns_make(&d, K);
                    double *want = malloc((size_t)d.N * K * sizeof(double));
                    double *got = malloc((size_t)d.N * K * sizeof(double));
                    assert(want && got);
                    reference(&d, X, K, want);
                    HDFE_State S;
                    state_open(&S, &d, K, 1e-11, 10000);
                    assert(hdfe_coef_applies(&S));
                    for (int m = 0; m < 4; m++)
                    {
                        memcpy(got, X, (size_t)d.N * K * sizeof(double));
                        const HDFE_SolveResult r =
                            hdfe_coef_partial_out(&S, got, d.N, K, methods[m]);
                        const double off = distance(&d, got, want, X, K);
                        if (r.status || !r.converged || r.iterations < 1 || !(off < 1e-8))
                            fprintf(stderr,
                                    "shape %d layout %d weights %d K %d method %d: status %d "
                                    "iterations %d distance %g\n",
                                    (int)s, layout, weights, K, m, (int)r.status, (int)r.iterations,
                                    off);
                        assert(!r.status && r.converged && r.iterations >= 1 && off < 1e-8);
                    }
                    /* The dispatch: the coefficients by default, the rows when the limit
                     * is one on their iteration; both to the same projection */
                    memcpy(got, X, (size_t)d.N * K * sizeof(double));
                    HDFE_SolveResult r = hdfe_coef_partial_out(&S, got, d.N, K, HDFE_COEF_AUTO);
                    double *again = malloc((size_t)d.N * K * sizeof(double));
                    assert(again && !r.status);
                    memcpy(again, X, (size_t)d.N * K * sizeof(double));
                    r = partial_out_columns(&S, again, d.N, K, threads);
                    assert(!r.status && !memcmp(got, again, (size_t)d.N * K * sizeof(double)));
                    S.maxiter = HDFE_COEF_MIN_MAXITER - 1;
                    S.tolerance = 1e-9;
                    memcpy(got, X, (size_t)d.N * K * sizeof(double));
                    r = partial_out_columns_options(&S, got, d.N, K, 0, 1);
                    memcpy(again, X, (size_t)d.N * K * sizeof(double));
                    const HDFE_SolveResult rows = partial_out_columns(&S, again, d.N, K, threads);
                    assert(r.status == rows.status && r.iterations == rows.iterations);
                    assert(!memcmp(got, again, (size_t)d.N * K * sizeof(double)));
                    free(again);
                    state_close(&S);
                    free(X);
                    free(want);
                    free(got);
                    design_free(&d);
                }
}

/* What is not a set of categorical effects stays with the rows; states that
 * cannot be solved are refused before anything is read. */
static void refusals(void)
{
    const int nlev[] = {20, 5};
    design d;
    design_make(&d, 200, 2, nlev, 0, 0);
    double *X = columns_make(&d, 2);
    HDFE_State S;
    state_open(&S, &d, 2, 1e-8, 10000);
    const int base = live;
    assert(hdfe_coef_partial_out(&S, X, d.N + 1, 2, HDFE_COEF_AUTO).status == 198);
    assert(hdfe_coef_partial_out(&S, X, d.N, 0, HDFE_COEF_AUTO).status == 198);
    assert(hdfe_coef_partial_out(&S, NULL, d.N, 2, HDFE_COEF_AUTO).status == 198);
    S.tolerance = 0;
    assert(hdfe_coef_partial_out(&S, X, d.N, 2, HDFE_COEF_AUTO).status == 198);
    S.tolerance = 1e-8;
    S.maxiter = 0;
    assert(hdfe_coef_partial_out(&S, X, d.N, 2, HDFE_COEF_AUTO).status == 198);
    S.maxiter = 10000;
    for (int g = 0; g < 2; g++)
    {
        /* a level beyond the factor's count, in the eliminated and in the kept effect */
        const ST_int kept = S.factors[g].levels[17];
        S.factors[g].levels[17] = nlev[g] + 1;
        for (int m = 0; m < 4; m++)
            assert(hdfe_coef_partial_out(&S, X, d.N, 2, methods[m]).status == 198 && live == base);
        S.factors[g].levels[17] = 0;
        assert(hdfe_coef_partial_out(&S, X, d.N, 2, HDFE_COEF_AUTO).status == 198 && live == base);
        S.factors[g].levels[17] = kept;
    }
    S.G = 1;
    assert(!hdfe_coef_applies(&S));
    S.G = 2;
    S.factors[1].slope = calloc((size_t)d.N, sizeof(ST_double));
    assert(S.factors[1].slope && !hdfe_coef_applies(&S));
    assert(hdfe_coef_partial_out(&S, X, d.N, 2, HDFE_COEF_AUTO).status == 198);
    state_close(&S);
    free(X);
    design_free(&d);
}

/* The limit is honoured with r(430), finite output and no leak; a chain of
 * levels linked one to the next, which the plain iteration cannot finish in
 * its trial, is passed to the Laplacian preconditioner. */
static void iteration_limit(void)
{
    design d;
    {
        /* three cells to a level of the larger effect: neither iteration
         * is done in three steps */
        const int nlev[] = {2000, 1500};
        design_make(&d, 6000, 2, nlev, 0, 1);
        double *X = columns_make(&d, 2);
        double *got = malloc((size_t)d.N * 2 * sizeof(double));
        assert(got);
        HDFE_State S;
        state_open(&S, &d, 2, 1e-10, 3);
        const int base = live;
        for (int m = 2; m < 4; m++)
        {
            memcpy(got, X, (size_t)d.N * 2 * sizeof(double));
            const HDFE_SolveResult r = hdfe_coef_partial_out(&S, got, d.N, 2, methods[m]);
            assert(r.status == 430 && !r.converged && r.iterations == 3 && live == base);
            for (int i = 0; i < 2 * d.N; i++)
                assert(isfinite(got[i]));
        }
        state_close(&S);
        free(X);
        free(got);
        design_free(&d);
    }
    memset(&d, 0, sizeof(d));
    d.G = 2;
    d.N = 4000;
    d.nlev[0] = 2000;
    d.nlev[1] = 2001;
    for (int g = 0; g < 2; g++)
    {
        d.lv[g] = malloc((size_t)d.N * sizeof(int));
        assert(d.lv[g]);
    }
    for (int i = 0; i < d.N; i++)
    {
        d.lv[0][i] = i / 2;
        d.lv[1][i] = i / 2 + i % 2; /* level f of effect 0 meets levels f and f + 1 */
    }
    double *X = columns_make(&d, 2);
    double *got = malloc((size_t)d.N * 2 * sizeof(double));
    assert(got);
    HDFE_State S;
    state_open(&S, &d, 2, 1e-10, 100000);
    const int base = live;
    memcpy(got, X, (size_t)d.N * 2 * sizeof(double));
    const HDFE_SolveResult r = hdfe_coef_partial_out(&S, got, d.N, 2, HDFE_COEF_AUTO);
    assert(!r.status && r.converged && r.iterations > HDFE_COEF_PROBE_EARLY && live == base);
    double *want = malloc((size_t)d.N * 2 * sizeof(double));
    assert(want);
    S.tolerance = 1e-13;
    memcpy(want, X, (size_t)d.N * 2 * sizeof(double));
    assert(!hdfe_coef_partial_out(&S, want, d.N, 2, HDFE_COEF_PCG_LAP).status);
    assert(distance(&d, got, want, X, 2) < 1e-7);
    state_close(&S);
    free(X);
    free(got);
    free(want);
    design_free(&d);
}

static int polls, cancel_after;
static int poll_host(void)
{
    return ++polls >= cancel_after;
}

/* Break at every point where a solve asks: status 1, nothing asked
 * afterwards, nothing left allocated. */
static void cancellation(void)
{
    static const int shapes[][1 + MAXG] = {
        {2, 60, 9, 0, 0}, {2, 1500, 1200, 0, 0}, {3, 50, 9, 5, 0}, {3, 1500, 900, 400, 0}};
    for (size_t s = 0; s < sizeof(shapes) / sizeof(shapes[0]); s++)
    {
        const int G = shapes[s][0];
        design d;
        design_make(&d, 6000, G, shapes[s] + 1, 0, 1);
        double *X = columns_make(&d, 3);
        double *got = malloc((size_t)d.N * 3 * sizeof(double));
        assert(got);
        HDFE_State S;
        state_open(&S, &d, 3, 1e-12, 100000);
        const int base = live;
        for (int m = 0; m < 4; m++)
        {
            int finished = 0;
            for (int after = 1; !finished; after++)
            {
                memcpy(got, X, (size_t)d.N * 3 * sizeof(double));
                polls = 0;
                cancel_after = after;
                ctools_cancel_begin(poll_host);
                const HDFE_SolveResult r = hdfe_coef_partial_out(&S, got, d.N, 3, methods[m]);
                ctools_cancel_end();
                assert(live == base);
                if (polls < after)
                {
                    /* the solve ended before the Break */
                    assert(!r.status && r.converged && after > 3);
                    finished = 1;
                }
                else
                    assert(r.status == 1 && !r.converged && polls == after);
            }
        }
        state_close(&S);
        free(X);
        free(got);
        design_free(&d);
    }
}

/* Every allocation fails in turn: r(920) or, where the code has a fallback,
 * the same residuals; never a leak. */
static void allocation_failures(const design *d, int K, hdfe_coef_method method)
{
    double *X = columns_make(d, K);
    double *want = malloc((size_t)d->N * K * sizeof(double));
    double *got = malloc((size_t)d->N * K * sizeof(double));
    assert(want && got);
    HDFE_State S;
    state_open(&S, d, K, 1e-9, 10000);
    memcpy(want, X, (size_t)d->N * K * sizeof(double));
    assert(!hdfe_coef_partial_out(&S, want, d->N, K, method).status);
    const int base = live;
    for (int n = 1;; n++)
    {
        memcpy(got, X, (size_t)d->N * K * sizeof(double));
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
            assert(!memcmp(got, want, (size_t)d->N * K * sizeof(double)));
        else
            assert(!r.converged);
    }
    state_close(&S);
    free(X);
    free(want);
    free(got);
}

/* The Laplacian factor that the automatic method escalates to on a chain of
 * firms is an accelerator: when memory runs out for it, the plain iteration
 * finishes the solve instead of stopping with r(920). Every allocation fails
 * in turn; each run gives r(920) (a mandatory buffer) or the residuals within
 * the tolerance, and some runs must be such declines. */
static void escalation_allocation_failures(int G, const int *nlev)
{
    const int K = 2;
    design d;
    design_make(&d, 20000, G, nlev, 5, 1);
    double *X = columns_make(&d, K);
    const size_t bytes = (size_t)d.N * K * sizeof(double);
    double *want = malloc(bytes), *got = malloc(bytes), *ref = malloc(bytes);
    assert(want && got && ref);
    HDFE_State S;
    state_open(&S, &d, K, 1e-10, 100000);
    /* the reference: the plain iteration (too many levels for the dummies) */
    memcpy(ref, X, bytes);
    assert(!hdfe_coef_partial_out(&S, ref, d.N, K, HDFE_COEF_PCG).status);
    memcpy(want, X, bytes);
    assert(!hdfe_coef_partial_out(&S, want, d.N, K, HDFE_COEF_AUTO).status);
    assert(distance(&d, want, ref, X, K) < 1e-6);
    const int base = live;
    int declines = 0;
    for (int n = 1;; n++)
    {
        memcpy(got, X, bytes);
        allocations = 0;
        fail_alloc = n;
        const HDFE_SolveResult r = hdfe_coef_partial_out(&S, got, d.N, K, HDFE_COEF_AUTO);
        const int reached = allocations >= n;
        fail_alloc = 0;
        assert(live == base);
        if (!reached)
        {
            assert(!r.status);
            break;
        }
        assert(r.status == 920 || !r.status);
        if (!r.status)
        {
            assert(r.converged && distance(&d, got, ref, X, K) < 1e-6);
            declines += memcmp(got, want, bytes) != 0;
        }
    }
    assert(declines > 0);
    state_close(&S);
    free(X);
    free(want);
    free(got);
    free(ref);
    design_free(&d);
}

static void allocation_sweeps(void)
{
    static const int shapes[][1 + MAXG] = {{2, 30, 6, 0, 0}, {3, 25, 6, 4, 0}, {4, 20, 6, 4, 2}};
    for (size_t s = 0; s < sizeof(shapes) / sizeof(shapes[0]); s++)
        for (int layout = 0; layout <= 2; layout += 2)
            for (int weights = 0; weights < 2; weights++)
            {
                const int G = shapes[s][0];
                design d;
                design_make(&d, 260, G, shapes[s] + 1, layout, weights);
                for (int m = 0; m < 4; m++)
                    allocation_failures(&d, 18, methods[m]);
                design_free(&d);
            }
}

/* The rows in a random order: a design of layout 2 then has one row per cell
 * and no grouping, the case in which a plan keeps the weights in grouped
 * order and nothing else per cell */
static void design_shuffle(design *d)
{
    for (int i = d->N - 1; i > 0; i--)
    {
        const int j = below(i + 1);
        for (int g = 0; g < d->G; g++)
        {
            const int t = d->lv[g][i];
            d->lv[g][i] = d->lv[g][j];
            d->lv[g][j] = t;
        }
        if (d->w)
        {
            const double t = d->w[i];
            d->w[i] = d->w[j];
            d->w[j] = t;
        }
    }
}

/* New weights in place (the state keeps pointing at them): positive, a third
 * of them zero when zeros is set */
static void reweigh(design *d, int zeros)
{
    for (int i = 0; i < d->N; i++)
        d->w[i] = zeros && below(3) == 0 ? 0.0 : 0.25 + 3 * uniform();
}

/* One projection with the plan and one without, from the same columns: the
 * same result and the same bits */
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
    if (memcmp(got, want, bytes))
        fprintf(stderr, "plan: G %d N %d K %d method %d differs from the call without it\n", d->G,
                d->N, K, (int)method);
    assert(!memcmp(got, want, bytes));
    free(want);
    free(got);
}

/* The level counts the iteration on the rows reads, for the design's weights */
static void recount(HDFE_State *S, const design *d)
{
    for (int g = 0; g < d->G; g++)
    {
        FE_Factor *f = &S->factors[g];
        memset(f->weighted_counts, 0, (size_t)d->nlev[g] * sizeof(ST_double));
        for (int i = 0; i < d->N; i++)
            f->weighted_counts[d->lv[g][i]] += d->w[i];
        for (int l = 0; l < d->nlev[g]; l++)
            f->inv_weighted_counts[l] =
                f->weighted_counts[l] > 0 ? 1.0 / f->weighted_counts[l] : 0.0;
    }
}

static int rows_calls;
static void rows_called(void *ctx)
{
    assert(ctx == &rows_calls);
    rows_calls++;
}

/* A plan kept over calls whose weights, batch and method change gives every
 * time what a call without it gives; it follows the state it is handed; what
 * the solver refuses it declines untouched; and partial_out_columns_plan()
 * announces exactly the projections that work on the rows. */
static void kept_plans(void)
{
    static const int shapes[][1 + MAXG] = {
        {2, 30, 6, 0, 0}, {2, 6, 30, 0, 0},  {2, 40, 24, 0, 0},
        {3, 25, 6, 4, 0}, {3, 6, 25, 12, 0}, {4, 20, 6, 4, 2},
    };
    static const int batches[] = {3, 1, 19, 2};
    for (size_t s = 0; s < sizeof(shapes) / sizeof(shapes[0]); s++)
        for (int layout = 0; layout < 5; layout++)
            for (int weights = 1; weights < 3; weights++)
            {
                const int G = shapes[s][0];
                design d;
                /* layout 4: layout 2 with its rows shuffled */
                design_make(&d, 260, G, shapes[s] + 1, layout == 4 ? 2 : layout, weights);
                if (layout == 4)
                    design_shuffle(&d);
                double *X = columns_make(&d, 19);
                HDFE_State S;
                state_open(&S, &d, 19, 1e-11, 10000);
                const int base = live;
                hdfe_coef_plan *plan = hdfe_coef_plan_create();
                assert(plan);
                /* every method on one plan, in turn and back again */
                for (int round = 0; round < 8; round++)
                {
                    if (round)
                        reweigh(&d, weights == 2);
                    plan_agrees(&S, plan, &d, X, batches[round % 4],
                                methods[round % (G == 2 ? 4 : 3)]);
                }
                hdfe_coef_plan_free(plan);
                assert(live == base);
                state_close(&S);
                free(X);
                design_free(&d);
            }

    /* One plan, two states in turn; without weights nothing is kept */
    {
        const int first[] = {40, 24}, second[] = {25, 6, 4};
        design d1, d2, d3;
        design_make(&d1, 260, 2, first, 0, 1);
        design_make(&d2, 300, 3, second, 0, 2);
        design_make(&d3, 260, 2, first, 0, 0);
        double *X1 = columns_make(&d1, 3), *X2 = columns_make(&d2, 3), *X3 = columns_make(&d3, 3);
        HDFE_State S1, S2, S3;
        state_open(&S1, &d1, 3, 1e-11, 10000);
        state_open(&S2, &d2, 3, 1e-11, 10000);
        state_open(&S3, &d3, 3, 1e-11, 10000);
        const int base = live;
        hdfe_coef_plan *plan = hdfe_coef_plan_create();
        assert(plan);
        for (int round = 0; round < 3; round++)
        {
            plan_agrees(&S1, plan, &d1, X1, 3, HDFE_COEF_AUTO);
            plan_agrees(&S2, plan, &d2, X2, 3, HDFE_COEF_AUTO);
            reweigh(&d1, 0);
        }
        hdfe_coef_plan_free(plan);
        plan = hdfe_coef_plan_create();
        assert(plan && live == base + 1);
        plan_agrees(&S3, plan, &d3, X3, 3, HDFE_COEF_AUTO);
        assert(live == base + 1);
        hdfe_coef_plan_free(plan);
        assert(live == base);

        /* Refused states are declined before anything is read or kept */
        plan = hdfe_coef_plan_create();
        assert(plan);
        double *got = malloc((size_t)d1.N * 3 * sizeof(double));
        assert(got);
        const size_t bytes = (size_t)d1.N * 3 * sizeof(double);
        memcpy(got, X1, bytes);
        const double heavy = d1.w[5];
        d1.w[5] = 1e9 * d1.w[6];
        int declined = 0;
        HDFE_SolveResult r =
            hdfe_coef_partial_out_plan(&S1, plan, got, d1.N, 3, HDFE_COEF_AUTO, &declined);
        assert(declined == 1 && !r.status && !memcmp(got, X1, bytes) && live == base + 2);
        /* the rows take it, and are announced */
        recount(&S1, &d1);
        S1.tolerance = 1e-8;
        double *rows = malloc(bytes);
        assert(rows);
        memcpy(rows, X1, bytes);
        const HDFE_SolveResult direct = partial_out_columns(&S1, rows, d1.N, 3, threads);
        rows_calls = 0;
        r = partial_out_columns_plan(&S1, got, d1.N, 3, threads, plan, rows_called, &rows_calls);
        assert(rows_calls == 1 && r.status == direct.status && r.iterations == direct.iterations &&
               !memcmp(got, rows, bytes));
        d1.w[5] = heavy;
        recount(&S1, &d1);
        /* solved for the coefficients: not announced, and as without a plan */
        memcpy(rows, X1, bytes);
        assert(!partial_out_columns(&S1, rows, d1.N, 3, threads).status);
        for (int round = 0; round < 2; round++)
        {
            memcpy(got, X1, bytes);
            rows_calls = 0;
            r = partial_out_columns_plan(&S1, got, d1.N, 3, threads, round ? plan : NULL,
                                         rows_called, &rows_calls);
            assert(!r.status && !rows_calls && !memcmp(got, rows, bytes));
        }
        /* a limit on the iteration of the rows, and a single effect: announced */
        S1.maxiter = HDFE_COEF_MIN_MAXITER - 1;
        memcpy(rows, X1, bytes);
        const HDFE_SolveResult limited = partial_out_columns(&S1, rows, d1.N, 3, threads);
        memcpy(got, X1, bytes);
        rows_calls = 0;
        r = partial_out_columns_plan(&S1, got, d1.N, 3, threads, plan, rows_called, &rows_calls);
        assert(rows_calls == 1 && r.status == limited.status && !memcmp(got, rows, bytes));
        S1.maxiter = 10000;
        {
            const int alone[] = {40};
            design d4;
            design_make(&d4, d1.N, 1, alone, 0, 1);
            HDFE_State S4;
            state_open(&S4, &d4, 3, 1e-11, 10000);
            memcpy(got, X1, bytes);
            declined = 0;
            r = hdfe_coef_partial_out_plan(&S4, plan, got, d4.N, 3, HDFE_COEF_AUTO, &declined);
            assert(declined == 1 && !memcmp(got, X1, bytes));
            memcpy(rows, X1, bytes);
            assert(!partial_out_columns(&S4, rows, d4.N, 3, threads).status);
            rows_calls = 0;
            r = partial_out_columns_plan(&S4, got, d4.N, 3, threads, plan, rows_called,
                                         &rows_calls);
            assert(rows_calls == 1 && !r.status && !memcmp(got, rows, bytes));
            state_close(&S4);
            design_free(&d4);
        }
        free(got);
        free(rows);
        hdfe_coef_plan_free(plan);
        hdfe_coef_plan_free(NULL);
        assert(live == base);
        state_close(&S1);
        state_close(&S2);
        state_close(&S3);
        free(X1);
        free(X2);
        free(X3);
        design_free(&d1);
        design_free(&d2);
        design_free(&d3);
    }
}

/* Every allocation of a call with a plan fails in turn, on a new plan (its
 * structure is being built) and on a used one (only the weights' part and
 * the scratch remain): r(920) or the residuals of a call without a plan,
 * a plan that still works afterwards, and nothing left once it is freed. */
static void plan_allocation_failures(const design *d, int K, hdfe_coef_method method)
{
    const size_t bytes = (size_t)d->N * K * sizeof(double);
    double *X = columns_make(d, K);
    double *want = malloc(bytes), *got = malloc(bytes);
    assert(want && got);
    HDFE_State S;
    state_open(&S, d, K, 1e-9, 10000);
    memcpy(want, X, bytes);
    assert(!hdfe_coef_partial_out(&S, want, d->N, K, method).status);
    const int base = live;
    for (int used = 0; used < 2; used++)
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
            /* the plan survives a failed call */
            memcpy(got, X, bytes);
            const HDFE_SolveResult again =
                hdfe_coef_partial_out_plan(&S, plan, got, d->N, K, method, &declined);
            assert(!again.status && !memcmp(got, want, bytes));
            hdfe_coef_plan_free(plan);
            assert(live == base);
            if (!reached)
            {
                assert(!r.status && n > (used ? 1 : 8));
                break;
            }
        }
    }
    state_close(&S);
    free(X);
    free(want);
    free(got);
}

static void plan_allocation_sweeps(void)
{
    static const int shapes[][1 + MAXG] = {{2, 30, 6, 0, 0}, {3, 25, 6, 4, 0}, {4, 20, 6, 4, 2}};
    for (size_t s = 0; s < sizeof(shapes) / sizeof(shapes[0]); s++)
        for (int layout = 0; layout <= 4; layout += 2)
        {
            const int G = shapes[s][0];
            design d;
            design_make(&d, 260, G, shapes[s] + 1, layout == 4 ? 2 : layout, 1);
            if (layout == 4)
                design_shuffle(&d);
            for (int m = 0; m < 4; m++)
                plan_allocation_failures(&d, 18, methods[m]);
            design_free(&d);
        }
}

/* Break during a call with a plan: status 1, and the plan gives the right
 * residuals on the next call */
static void plan_cancellation(void)
{
    static const int shapes[][1 + MAXG] = {{2, 60, 9, 0, 0}, {2, 1500, 1200, 0, 0},
                                           {3, 50, 9, 5, 0}, {3, 1500, 900, 400, 0}};
    for (size_t s = 0; s < sizeof(shapes) / sizeof(shapes[0]); s++)
    {
        const int G = shapes[s][0];
        design d;
        design_make(&d, 6000, G, shapes[s] + 1, 0, 1);
        double *X = columns_make(&d, 3);
        double *got = malloc((size_t)d.N * 3 * sizeof(double));
        assert(got);
        HDFE_State S;
        state_open(&S, &d, 3, 1e-12, 100000);
        const int base = live;
        hdfe_coef_plan *plan = hdfe_coef_plan_create();
        assert(plan);
        int finished = 0;
        for (int after = 1; !finished; after++)
        {
            int declined = 0;
            memcpy(got, X, (size_t)d.N * 3 * sizeof(double));
            polls = 0;
            cancel_after = after;
            ctools_cancel_begin(poll_host);
            const HDFE_SolveResult r =
                hdfe_coef_partial_out_plan(&S, plan, got, d.N, 3, HDFE_COEF_AUTO, &declined);
            ctools_cancel_end();
            if (polls < after)
            {
                assert(!r.status && r.converged);
                finished = 1;
            }
            else
                assert(r.status == 1 && !r.converged && polls == after);
            plan_agrees(&S, plan, &d, X, 3, HDFE_COEF_AUTO);
        }
        hdfe_coef_plan_free(plan);
        assert(live == base);
        state_close(&S);
        free(X);
        free(got);
        design_free(&d);
    }
}

/* The reduced system of three or more effects (hdfe_coef_reduced.inc): the
 * automatic method takes it when one kept effect is large, the others are
 * small and few rows are cells of the first two effects. Whether the setup
 * of S takes it. */
static int reduced_taken(const HDFE_State *S, int K)
{
    hcm_context C;
    const ST_retcode rc = hcm_setup(&C, S, NULL, K, HDFE_COEF_AUTO);
    const int taken = C.reduced;
    hcm_context_free(&C);
    assert(!rc);
    return taken;
}

/* Break at every poll of a call of the automatic method, without a plan and
 * with one: status 1, nothing asked afterwards, nothing left allocated, and
 * a plan that gives the right residuals on the next call */
static void reduced_cancellation(const design *d, const double *X, int K)
{
    const size_t bytes = (size_t)d->N * K * sizeof(double);
    double *got = malloc(bytes);
    assert(got);
    HDFE_State S;
    state_open(&S, d, K, 1e-10, 100000);
    const int base = live;
    for (int planned = 0; planned < 2; planned++)
    {
        hdfe_coef_plan *plan = planned ? hdfe_coef_plan_create() : NULL;
        assert(!planned || plan);
        int finished = 0;
        for (int after = 1; !finished; after++)
        {
            int declined = 0;
            memcpy(got, X, bytes);
            polls = 0;
            cancel_after = after;
            ctools_cancel_begin(poll_host);
            const HDFE_SolveResult r =
                planned
                    ? hdfe_coef_partial_out_plan(&S, plan, got, d->N, K, HDFE_COEF_AUTO, &declined)
                    : hdfe_coef_partial_out(&S, got, d->N, K, HDFE_COEF_AUTO);
            ctools_cancel_end();
            if (polls < after)
            {
                assert(!r.status && r.converged && after > 3);
                finished = 1;
            }
            else
                assert(r.status == 1 && !r.converged && polls == after);
            if (planned)
                plan_agrees(&S, plan, d, X, K, HDFE_COEF_AUTO);
            else
                assert(live == base);
        }
        hdfe_coef_plan_free(plan);
        assert(live == base);
    }
    state_close(&S);
    free(got);
}

static void reduced_systems(void)
{
    static const struct
    {
        int N, G, nlev[MAXG], layout, weights, shuffled, K, taken;
    } cases[] = {
        /* workers who move between firms at random, and years; then with
         * weights and more columns than a batch, with rows that weigh
         * nothing and in no order, and with two small effects */
        {60000, 3, {6000, 1200, 10, 0}, 6, 0, 0, 3, 1},
        {60000, 3, {6000, 1200, 10, 0}, 6, 1, 0, 19, 1},
        {60000, 3, {6000, 1200, 10, 0}, 6, 2, 1, 3, 1},
        {60000, 4, {6000, 1100, 8, 3}, 6, 1, 0, 4, 1},
        /* rows in no order and too many levels of the first effect for the
         * passes over the rows as they come: the right-hand side is formed
         * by the sweep's chunks of the grouped rows */
        {300000, 3, {30000, 3000, 20, 0}, 6, 1, 1, 18, 1},
        /* a chain of firms, which sends the iteration to the factor of the
         * firms' graph */
        {60000, 3, {6000, 1200, 10, 0}, 5, 1, 0, 3, 1},
        /* every row a cell of its own: the sweep of the rows stays */
        {60000, 3, {6000, 1200, 10, 0}, 0, 1, 0, 3, 0},
    };
    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++)
    {
        design d;
        design_make(&d, cases[c].N, cases[c].G, cases[c].nlev, cases[c].layout, cases[c].weights);
        if (cases[c].shuffled)
            design_shuffle(&d);
        const int K = cases[c].K;
        const size_t bytes = (size_t)d.N * K * sizeof(double);
        double *X = columns_make(&d, K);
        double *want = malloc(bytes), *got = malloc(bytes), *again = malloc(bytes);
        assert(want && got && again);
        HDFE_State S;
        state_open(&S, &d, K, 1e-11, 100000);
        assert(hdfe_coef_applies(&S) && reduced_taken(&S, K) == cases[c].taken);
        if (cases[c].N > 60000)
        {
            hcm_context C;
            assert(!hcm_setup(&C, &S, NULL, K, HDFE_COEF_AUTO) && C.reduced && C.grouped_rhs);
            hcm_context_free(&C);
        }
        if (!cases[c].taken)
        {
            state_close(&S);
            free(X);
            free(want);
            free(got);
            free(again);
            design_free(&d);
            continue;
        }
        /* the yardstick: the factor of all kept levels */
        memcpy(want, X, bytes);
        assert(!hdfe_coef_partial_out(&S, want, d.N, K, HDFE_COEF_DENSE).status);
        memcpy(got, X, bytes);
        const HDFE_SolveResult r = hdfe_coef_partial_out(&S, got, d.N, K, HDFE_COEF_AUTO);
        const double off = distance(&d, got, want, X, K);
        if (r.status || !r.converged || !(off < 1e-8))
            fprintf(stderr, "reduced case %d: status %d iterations %d distance %g\n", (int)c,
                    (int)r.status, (int)r.iterations, off);
        assert(!r.status && r.converged && r.iterations >= 1 && off < 1e-8);
        /* the two steps, and a plan over new weights and a smaller batch */
        hdfe_coef_prepared *prepared = hdfe_coef_prepare(&S, K, HDFE_COEF_AUTO);
        assert(prepared);
        memcpy(again, X, bytes);
        const HDFE_SolveResult r2 = hdfe_coef_partial_out_prepared(&S, prepared, again, d.N, K);
        hdfe_coef_prepared_free(prepared);
        assert(!r2.status && r2.iterations == r.iterations && !memcmp(got, again, bytes));
        if (d.w)
        {
            hdfe_coef_plan *plan = hdfe_coef_plan_create();
            double *first = malloc((size_t)d.N * sizeof(double));
            assert(plan && first);
            memcpy(first, d.w, (size_t)d.N * sizeof(double));
            for (int round = 0; round < 3; round++)
            {
                plan_agrees(&S, plan, &d, X, round == 2 ? 1 : K, HDFE_COEF_AUTO);
                reweigh(&d, round == 1);
            }
            hdfe_coef_plan_free(plan);
            memcpy(d.w, first, (size_t)d.N * sizeof(double));
            free(first);
        }
        state_close(&S);
        if (cases[c].layout == 6 && K <= 4)
        {
            /* every allocation fails in turn, every poll is a Break */
            allocation_failures(&d, 2, HDFE_COEF_AUTO);
            plan_allocation_failures(&d, 2, HDFE_COEF_AUTO);
        }
        if (K <= 3)
            reduced_cancellation(&d, X, 2);
        free(X);
        free(want);
        free(got);
        free(again);
        design_free(&d);
    }
    {
        /* without memory for the factor of the firms' graph the diagonal
         * goes on */
        const int chain[] = {2000, 1100, 4};
        design d;
        design_make(&d, 20000, 3, chain, 5, 1);
        HDFE_State S;
        state_open(&S, &d, 2, 1e-10, 100000);
        assert(reduced_taken(&S, 2));
        state_close(&S);
        design_free(&d);
        escalation_allocation_failures(3, chain);
    }
}

#ifdef _OPENMP
/* Large enough for every parallel loop: the residuals of each method are the
 * same bits on one thread and on four, and agree with the iteration on the
 * rows. */
static void thread_counts(void)
{
    static const struct
    {
        int N, G, nlev[MAXG], layout, weights, K;
        hdfe_coef_method method;
    } cases[] = {
        {300000, 2, {30000, 2000, 0, 0}, 0, 1, 5, HDFE_COEF_AUTO},
        {300000, 2, {30000, 2000, 0, 0}, 0, 0, 3, HDFE_COEF_PCG_LAP},
        {300000, 2, {3000, 40, 0, 0}, 0, 1, 18, HDFE_COEF_AUTO},
        {300000, 2, {150000, 100000, 0, 0}, 0, 0, 3, HDFE_COEF_PCG},
        {300000, 2, {150000, 600, 0, 0}, 2, 1, 4, HDFE_COEF_AUTO},
        {300000, 3, {20000, 1500, 30, 0}, 0, 1, 5, HDFE_COEF_AUTO},
        {300000, 3, {3000, 300, 30, 0}, 3, 0, 4, HDFE_COEF_AUTO},
        {300000, 4, {20000, 900, 30, 7}, 0, 0, 3, HDFE_COEF_PCG},
        /* levels of the eliminated effect of some 3,000 rows, more than a
         * chunk of the sweep keeps between its two loops, so they are read
         * twice; the kept effects share cell tables */
        {300000, 3, {100, 60, 30, 0}, 0, 0, 3, HDFE_COEF_PCG},
        {300000, 4, {100, 60, 30, 7}, 0, 1, 4, HDFE_COEF_PCG},
        /* a kept effect of more than HCM_BIN_LEVELS levels: its sums go
         * through the bins; in the second, weighted, it has rows on 30 of
         * its levels (nested in the effect before it), which converges in a
         * few steps and leaves most blocks empty */
        {300000, 3, {150000, 140000, 30, 0}, 0, 0, 2, HDFE_COEF_PCG},
        {300000, 3, {150000, 30, 140000, 0}, 3, 1, 3, HDFE_COEF_AUTO},
        /* the block preconditioner: asked for, on binned levels, and
         * escalated to by the automatic method on a chain of firms; asked
         * for where no kept effect has enough levels for a factor, which
         * leaves the diagonal */
        {300000, 3, {150000, 140000, 30, 0}, 0, 0, 2, HDFE_COEF_PCG_LAP},
        {300000, 3, {30000, 3000, 20, 0}, 5, 1, 3, HDFE_COEF_AUTO},
        {300000, 3, {30000, 4, 3, 0}, 0, 1, 3, HDFE_COEF_PCG_LAP},
        /* the reduced system of one large kept effect (firms that workers
         * move between at random) and small ones, through its parallel
         * loops: on the diagonal, and with more columns than a batch */
        {300000, 3, {30000, 3000, 20, 0}, 6, 1, 3, HDFE_COEF_AUTO},
        {300000, 4, {30000, 2500, 20, 6}, 6, 0, 18, HDFE_COEF_AUTO},
    };
    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++)
    {
        design d;
        design_make(&d, cases[c].N, cases[c].G, cases[c].nlev, cases[c].layout, cases[c].weights);
        const int K = cases[c].K;
        const size_t bytes = (size_t)d.N * K * sizeof(double);
        double *X = columns_make(&d, K);
        double *one = malloc(bytes), *four = malloc(bytes);
        assert(one && four);
        threads = 4;
        HDFE_State S;
        state_open(&S, &d, K, 1e-9, 10000);
        HDFE_SolveResult r1, r4;
        omp_set_num_threads(1);
        memcpy(one, X, bytes);
        r1 = hdfe_coef_partial_out(&S, one, d.N, K, cases[c].method);
        omp_set_num_threads(4);
        memcpy(four, X, bytes);
        r4 = hdfe_coef_partial_out(&S, four, d.N, K, cases[c].method);
        assert(!r1.status && !r4.status && r1.iterations == r4.iterations);
        if (memcmp(one, four, bytes))
            fprintf(stderr, "case %d: residuals depend on the thread count\n", (int)c);
        assert(!memcmp(one, four, bytes));
        if (d.w)
        {
            /* a plan, through the parallel loops of its own: the bits of a
             * call without it at either thread count, for the first weights
             * and for new ones, batch after batch */
            hdfe_coef_plan *plan = hdfe_coef_plan_create();
            double *first = malloc((size_t)d.N * sizeof(double));
            assert(plan && first);
            memcpy(first, d.w, (size_t)d.N * sizeof(double));
            for (int round = 0; round < 3; round++)
            {
                omp_set_num_threads(round == 1 ? 1 : 4);
                plan_agrees(&S, plan, &d, X, round == 2 ? 1 : K, cases[c].method);
                reweigh(&d, round == 1);
            }
            omp_set_num_threads(4);
            hdfe_coef_plan_free(plan);
            /* the weights the state's level counts were made for */
            memcpy(d.w, first, (size_t)d.N * sizeof(double));
            free(first);
        }
        /* The iteration on the rows is the yardstick for the columns it
         * solves well. It measures its progress against the raw column, so
         * it stops short on those whose level means are a million times the
         * noise (1e-4 off here at this tolerance); the small designs above
         * hold such columns to the orthogonalized reference instead. On the
         * chain of firms it would take minutes. */
        if (cases[c].layout == 5)
        {
            state_close(&S);
            free(X);
            free(one);
            free(four);
            design_free(&d);
            continue;
        }
        memcpy(one, X, bytes);
        assert(!partial_out_columns_options(&S, one, d.N, K, 0, 1).status);
        for (int k = 0; k < K; k++)
        {
            if (k % 3 == 2)
                continue;
            const size_t at = (size_t)k * d.N;
            const double off = distance(&d, four + at, one + at, X + at, 1);
            if (!(off < 1e-6))
                fprintf(stderr, "case %d column %d: distance from the row iteration %g\n", (int)c,
                        k, off);
            assert(off < 1e-6);
        }
        state_close(&S);
        free(X);
        free(one);
        free(four);
        design_free(&d);
    }
    /* allocations inside the parallel loops fail cleanly too */
    design d;
    const int nlev[] = {30000, 2000};
    design_make(&d, 300000, 2, nlev, 0, 1);
    allocation_failures(&d, 2, HDFE_COEF_PCG_LAP);
    design_free(&d);
    const int wide[] = {150000, 100000};
    design_make(&d, 300000, 2, wide, 0, 0);
    allocation_failures(&d, 2, HDFE_COEF_PCG);
    design_free(&d);
    const int three[] = {20000, 1500, 30};
    design_make(&d, 300000, 3, three, 0, 1);
    allocation_failures(&d, 2, HDFE_COEF_PCG);
    design_free(&d);
    const int binned[] = {150000, 30, 140000};
    design_make(&d, 300000, 3, binned, 3, 1);
    allocation_failures(&d, 2, HDFE_COEF_PCG);
    design_free(&d);
    const int movers[] = {30000, 3000, 20};
    design_make(&d, 300000, 3, movers, 6, 1);
    allocation_failures(&d, 2, HDFE_COEF_AUTO);
    design_free(&d);
}
#endif

/* Compare a two-column solve to one with zero directions before, between
 * and after its active columns. Exercise both shared and separate tables. */
static void zero_directions(int weights)
{
    const int levels[][4] = {{600, 100, 20, 300}, {600, 100, 110, 120}};
    for (int i = 0; i < 2; i++)
    {
        design d;
        design_make(&d, 40000, 4, levels[i], 0, weights);
        HDFE_State S;
        state_open(&S, &d, 5, 1e-9, 16000);
        const size_t n = (size_t)d.N;
        double *x = columns_make(&d, 2);
        double *y = calloc(n * 5, sizeof(double));
        assert(y);
        memcpy(y + n, x, n * sizeof(double));
        memcpy(y + 3 * n, x + n, n * sizeof(double));
        HDFE_SolveResult a = hdfe_coef_partial_out(&S, x, d.N, 2, HDFE_COEF_PCG);
        HDFE_SolveResult b = hdfe_coef_partial_out(&S, y, d.N, 5, HDFE_COEF_PCG);
        assert(!a.status && !b.status && a.iterations == b.iterations);
        assert(!memcmp(x, y + n, n * sizeof(double)));
        assert(!memcmp(x + n, y + 3 * n, n * sizeof(double)));
        for (size_t j = 0; j < n; j++)
            assert(y[j] == 0 && y[2 * n + j] == 0 && y[4 * n + j] == 0);
        free(x);
        free(y);
        state_close(&S);
        design_free(&d);
    }
}

/* Four columns recover the eliminated levels one at a time. Padding with
 * zeros gives a reference for the interleaved sums with and without weights, including
 * the last partial batch, with both two and three cell tables. */
static void panel_recovery(int weights)
{
    const int levels[][4] = {{601, 100, 20, 300}, {603, 100, 110, 120}};
    for (int i = 0; i < 2; i++)
    {
        design d;
        design_make(&d, 100 * levels[i][0], 4, levels[i], 0, weights);
        for (int r = 0; r < d.N; r++)
            d.lv[0][r] = r % levels[i][0];
        HDFE_State S;
        state_open(&S, &d, 4, 1e-9, 16000);
        for (int K = 1; K <= 3; K++)
        {
            const size_t bytes = (size_t)d.N * K * sizeof(double);
            double *x = columns_make(&d, K);
            double *y = calloc((size_t)d.N * 4, sizeof(double));
            assert(y);
            memcpy(y, x, bytes);
            HDFE_SolveResult a = hdfe_coef_partial_out(&S, x, d.N, K, HDFE_COEF_PCG);
            HDFE_SolveResult b = hdfe_coef_partial_out(&S, y, d.N, 4, HDFE_COEF_PCG);
            assert(!a.status && !b.status && a.iterations == b.iterations);
            assert(!memcmp(x, y, bytes));
            free(x);
            free(y);
        }
        state_close(&S);
        design_free(&d);
    }
}

/* Rotate the levels every period to defeat the balanced-panel transpose.
 * Check every grouped row at the packing limit and with one oversized ID. */
static void shuffled_fields(void)
{
    enum { groups = 6000, periods = 25, N = groups * periods };
    int *levels = malloc(N * sizeof(int)), *ids[4];
    hdfe_coef_fields F = {0};
    assert(levels);
    F.want_order = 1;
    for (int i = 0; i < N; i++)
        levels[i] = 1 + (i + i / groups) % groups;
    for (int j = 0; j < 4; j++)
    {
        F.isrc[j] = ids[j] = malloc(N * sizeof(int));
        assert(ids[j]);
        for (int i = 0; i < N; i++)
            ids[j][i] = 1 + (i + 517 * j) % 2047;
    }
    for (F.nint = 2; F.nint <= 4; F.nint++)
        for (int wide = 0; wide <= 1; wide++)
        {
            int *ptr = NULL, sorted = 0;
            ids[F.nint - 1][N - 1] = 2047 + wide;
            assert(!hdfe_coef_group_move(N, levels, groups, NULL, 0, &F, &ptr, &sorted, NULL));
            assert(!sorted && ptr[groups] == N);
            for (int g = 0; g < groups; g++)
            {
                assert(ptr[g] == g * periods);
                for (int t = 0; t < periods; t++)
                {
                    const int row = t * groups + (groups + g - t) % groups;
                    const int at = ptr[g] + t;
                    assert(F.order[at] == row);
                    for (int j = 0; j < F.nint; j++)
                        assert(F.idst[j][at] == ids[j][row]);
                }
            }
            ids[F.nint - 1][N - 1] = 2047;
            hcc_move_free(&F);
            free(ptr);
        }
    for (int j = 0; j < 4; j++)
        free(ids[j]);
    free(levels);
}

/* Alternate full and sparse updates, including both sides of each 64-bit
 * boundary, a shorter group meeting most levels, and a half-width group.
 * An empty 257th level forces the general list implementation. */
static void dense_level_masks(void)
{
    const int levels[] = {160, 128, 128};
    const int edge[] = {0, 63, 64, 127};
    enum { block = 256 + 23 + 100 + 128 };
    for (int weights = 0; weights <= 2; weights++)
    {
        design d;
        design_make(&d, 40 * block, 3, levels, 0, weights);
        for (int i = 0; i < d.N; i++)
        {
            int j = i % block;
            d.lv[0][i] = 4 * (i / block) + (j >= 256) + (j >= 279) + (j >= 379);
            if (j >= 256 && j < 260)
                d.lv[1][i] = d.lv[2][i] = edge[j - 256];
            if (j >= 279 && j < 379)
                d.lv[1][i] = d.lv[2][i] = j - 279;
        }
        double *B[2];
        for (int pass = 0; pass < 2; pass++)
        {
            HDFE_State S;
            hcm_system M;
            hdfe_coef_buf work[HCM_BUF_MARKS + 1] = {0};
            d.nlev[2] = 128 + pass;
            state_open(&S, &d, 1, 1e-9, 10000);
            assert(!hcm_system_build(&M, &S) && M.m == 256 + pass);
            B[pass] = malloc((size_t)M.m * M.m * sizeof(double));
            assert(B[pass] && !hcm_dense(&M, B[pass], work));
            for (int i = HCM_BUF_SUMS; i <= HCM_BUF_MARKS; i++)
                hdfe_coef_buf_free(&work[i]);
            hcm_system_free(&M);
            state_close(&S);
        }
        for (int j = 0; j < 256; j++)
            assert(!memcmp(B[0] + 256 * j, B[1] + 257 * j, (j + 1) * sizeof(double)));
        free(B[0]);
        free(B[1]);
        design_free(&d);
    }
}

/* Range packing allocates different widths to the kept effects. Check
 * each field at its limit and one past it, with known upper bounds. */
static void packed_limits(void)
{
    enum { N = 65536, groups = 4096, nc = 4, parts = 32, shift = 7 };
    int *levels = malloc(N * sizeof(int)), *ids[4], limits[4];
    int ptr[groups + 1], cnt[nc * parts], starts[parts + 1];
    hdfe_coef_fields F = {0};
    F.want_order = 1;
    F.validated_nlev = limits;
    F.order = malloc(N * sizeof(int));
    assert(levels && F.order);
    for (int i = 0; i < N; i++)
        levels[i] = 1 + i % groups;
    for (int j = 0; j < 4; j++)
    {
        F.isrc[j] = ids[j] = malloc(N * sizeof(int));
        F.idst[j] = malloc(N * sizeof(int));
        assert(ids[j] && F.idst[j]);
    }
    for (int nf = 2; nf <= 4; nf++)
    {
        F.nint = nf;
        for (int wide = -1; wide < nf; ++wide)
        {
            memset(ptr, 0, sizeof(ptr));
            memset(cnt, 0, sizeof(cnt));
            for (int j = 0; j < nf; j++)
            {
                const int cap = j == 0 ? 131072 : (nf == 2 || j == 3 ? 4096 : 1024);
                limits[j] = cap - 1 + (wide == j);
                for (int i = 0; i < N; i++)
                    ids[j][i] = i == N - 1 ? limits[j] : 1 + i % (cap - 1);
            }
            const int packed = hcc_pack_ranges(N, levels, groups, &F, ptr, nc, shift, parts,
                                               parts, cnt, starts);
            assert(packed == (wide < 0));
            if (packed)
                for (int i = 0; i < N; i++)
                {
                    const int at = (i % groups) * (N / groups) + i / groups;
                    assert(F.order[at] == i);
                    for (int j = 0; j < nf; j++)
                        assert(F.idst[j][at] == ids[j][i]);
                }
        }
    }
    for (int j = 0; j < 4; j++)
    {
        free(ids[j]);
        free(F.idst[j]);
    }
    free(F.order);
    free(levels);
}

/* Missing levels at both ends and between sorted runs, including a
 * transition on the boundary between two parallel loop blocks. */
static void sorted_gaps(void)
{
    enum { N = 131077 };
    int *levels = malloc(N * sizeof(*levels)), *ptr, *dest, sorted;
    assert(levels);
    for (int i = 0; i < N; i++)
        levels[i] = i < 16384 ? 3 : (i < N - 1 ? 7 : 8);
    const int expected[] = {0, 0, 0, 16384, 16384, 16384, 16384, N - 1, N, N, N};
    assert(!hdfe_coef_group_rows(N, levels, 10, NULL, 0, &ptr, &dest, &sorted, NULL));
    assert(sorted && !dest && !memcmp(ptr, expected, sizeof(expected)));
    free(ptr);
    free(levels);
}

/* Exercise the parallel active-list scan on offsets alone, then put a
 * gap and a singleton in the middle and check the compacted list. */
static void active_scans(void)
{
    enum { groups = 1 << 18, mid = groups / 2 };
    hcm_system M = {0};
    M.D.nB = groups;
    M.D.N = 3 * groups;
    M.nk = 2;
    M.m = 7;
    M.rowptr = malloc((groups + 1) * sizeof(*M.rowptr));
    M.act = malloc(groups * sizeof(*M.act));
    assert(M.rowptr && M.act);
    for (int f = 0; f <= groups; ++f)
        M.rowptr[f] = 3 * f;
    for (int gap = 0; gap <= 1; gap++)
    {
        if (gap)
        {
            M.rowptr[mid + 1] = M.rowptr[mid];
            M.rowptr[mid + 2] = M.rowptr[mid] + 1;
        }
        assert(!hcm_system_sweeps(&M));
        assert(M.nact == groups - 2 * gap && M.nnz_act == M.D.N - gap);
        assert(M.maxrows == (gap ? 8 : 3) && M.rows2 == 9 * groups + gap * (64 - 27));
        for (int a = 0; a < M.nact; a++)
            assert(M.act[a] == a + (a >= mid ? 2 * gap : 0));
        free(M.ch_act);
    }
    free(M.act);
    free(M.rowptr);
}

/* Force two groups of chunks on a small design. Compare both the initial
 * gather and a sweep against all chunks at once, including singletons, a
 * partial six-row tile and partial runs at the ends of bins. */
static void binned_waves(int whole, int sorted)
{
    enum { K = 6, N = 199997 };
    const int levels[] = {whole ? 98000 : 120000, whole ? 90000 : 100000, whole ? 4096 : 97};
    design d;
    HDFE_State S;
    hcm_context C;
    design_make(&d, N, 3, levels, 0, 0);
    if (sorted)
        for (int i = 0; i < N; i++)
            d.lv[0][i] = (int)((long long)i * levels[0] / N);
    else if (whole)
        for (int i = 0; i < N; i++)
            d.lv[0][i] = i % levels[0];
    state_open(&S, &d, K, 1e-9, 10000);
    assert(!hcm_setup(&C, &S, NULL, K, HDFE_COEF_PCG));
    hcm_system *M = &C.M;
    assert(C.KB == K && !C.W.step && M->ench > 1 && M->nbig == 1 && M->big[0] == 0);
    assert(M->nblk[0] <= HCM_STREAM_BINS && M->maxrows <= 64);
    assert(M->D.sorted == sorted && hcm_rhs_scattered(M) == !sorted);
    const size_t nx = (size_t)N * K * sizeof(double);
    const size_t na = (size_t)M->D.nB * K * sizeof(double);
    const size_t ng = (size_t)M->m * K * sizeof(double);
    double *x = columns_make(&d, K), *copy = malloc(nx);
    double *a = malloc(na), *g = malloc(ng), *q = malloc(ng);
    double f[K], scale[K], f2[K], scale2[K];
    assert(copy && a && g && q);
    memcpy(copy, x, nx);
    assert(!hcm_rhs(&C.W, x, K, a, g, f, scale, C.part));
    /* Build the split layout with exactly enough bin space for the
     * larger wave. Its level indices also serve the diagonal. */
    hcm_system split;
    hcm_sweep W;
    hdfe_coef_buf bufs[HCM_BUFS - HCM_BUF_SWEEP] = {0};
    assert(!hcm_system_build(&split, &S) && !hcm_bins_build(&split, 1));
    assert(split.bin_shift == (HCM_STREAM_STORES ? HCM_STREAM_SHIFT : HCM_BIN_SHIFT));
    assert(split.ench == M->ench && split.nblk[0] <= HCM_STREAM_BINS);
    const int mid = (split.ench + 1) / 2;
    size_t left = 0;
    for (int b = 0; b < split.nblk[0]; b++)
    {
        const ST_int *seg = split.seg[0] + b * split.ench;
        left += seg[mid] - seg[0];
    }
    const size_t right = split.nnz_act - left;
    assert(!hcm_sweep_open(&W, &split, K, bufs, left > right ? left : right));
    assert(!hcm_diag(&split, &W, C.beta));
    assert(!memcmp(split.minv, M->minv, (size_t)M->m * sizeof(double)));
    assert(hcm_rhs(&W, x, K, C.a0, C.g, f2, scale2, C.part) == (whole && !sorted));
    if (whole && !sorted)
    {
        /* Restore the shuffled columns a block at a time during residual
         * computation, including the incomplete six-row tile. */
        hcm_transpose_tiles(&split.D, x, C.a0, C.g);
        hdfe_coef_rows_residual(&M->D, copy, K, a, g);
        assert(!memcmp(x, copy, nx));

        /* A break after the gather must also undo the transpose. */
        hcm_context trial = C;
        trial.W = W;
        trial.grouped_rhs = 1;
        polls = 0;
        cancel_after = 1;
        ctools_cancel_begin(poll_host);
        const HDFE_SolveResult stopped = hcm_solve(&trial, &S, x, N, K);
        ctools_cancel_end();
        assert(stopped.status == 1 && !memcmp(x, copy, nx));
        assert(hcm_rhs(&W, x, K, C.a0, C.g, f2, scale2, C.part));
        hcm_transpose_tiles(&split.D, x, NULL, NULL);
        assert(!hcm_rhs(&C.W, copy, K, a, g, f, scale, C.part));
    }
    assert(!memcmp(x, copy, nx) && !memcmp(a, C.a0, na) && !memcmp(g, C.g, ng));
    assert(!memcmp(f, f2, sizeof(f)) && !memcmp(scale, scale2, sizeof(scale)));
    if (sorted)
    {
        hcm_eliminated(&C.W, K, a, g, NULL);
        hdfe_coef_rows_residual(&M->D, copy, K, a, g);
        hcm_eliminated(&W, K, C.a0, C.g, x);
        assert(!memcmp(a, C.a0, na) && !memcmp(x, copy, nx));
    }
    /* Nonadjacent live directions, including a column with only its
     * last entry nonzero. Four columns still need both waves. */
    const int drop[K] = {1, 3, 0, 4, 2, 5};
    for (int n = 0; n <= K; n++)
    {
        if (n)
            for (int j = 0; j < M->m; j++)
                g[K * j + drop[n - 1]] = 0.0;
        if (n == K - 1)
        {
            for (int j = 0; j < M->m; j++)
                g[K * j + drop[n]] = 0.0;
            g[K * M->m - 1] = 1.0;
        }
        hcm_apply(&C.W, g, q);
        hcm_apply(&W, g, C.beta);
        assert(!memcmp(q, C.beta, ng));
        if (n == 0 || n == K - 1)
        {
            /* All columns finishing, one continuing in the middle, and
             * a sole active column with only its last level nonzero. */
            const int single = n ? drop[n] : -1;
            for (int mixed = 0; mixed <= (n == 0); ++mixed)
            {
                const int retain = mixed ? 3 : -1;
                double energy[K];
                hcm_finish(&W, g, C.beta, energy, single, retain);
                for (int k = 0; k < K; ++k)
                {
                    double dot = 0, magnitude = 0;
                    for (int j = 0; j < M->m; ++j)
                    {
                        const int i = j * K + k;
                        assert(C.beta[i] == (k == retain ? q[i] : 0.0));
                        dot += g[i] * q[i];
                        magnitude += fabs(g[i] * q[i]);
                    }
                    /* The two sums have different orders and at most
                     * nnz_act row terms and m level terms. */
                    assert(fabs(energy[k] - dot) <=
                           (M->nnz_act + M->m) * DBL_EPSILON * magnitude);
                }
            }
        }
    }
    for (int i = 0; i < HCM_BUFS - HCM_BUF_SWEEP; i++)
        hdfe_coef_buf_free(&bufs[i]);
    hcm_system_free(&split);
    free(x);
    free(copy);
    free(a);
    free(g);
    free(q);
    hcm_context_free(&C);
    state_close(&S);
    design_free(&d);
}

/* Compare weighted bins to the general row sweep, including the case
 * where a projected column has already converged during IRLS. */
static void weighted_bins(void)
{
    enum { N = 199997, K = 6 };
    const int levels[] = {98000, 90000, 97, 20};
    design d;
    HDFE_State S;
    hcm_context C;
    design_make(&d, N, 4, levels, 0, 1);
    state_open(&S, &d, K, 1e-9, 10000);
    assert(!hcm_setup(&C, &S, NULL, K, HDFE_COEF_PCG));
    hcm_system *M = &C.M;
    hcm_sweep *W = &C.W;
    assert(hcm_bin_shape(M) && M->gw && !W->step);
    double *p = C.g, *q = C.beta;
    double *ref = malloc((size_t)M->m * K * sizeof(double));
    assert(ref);
    for (int width = 1; width <= K; width++)
    {
        hcm_sweep_columns(W, width);
        for (int j = 0; j < M->m; j++)
            for (int k = 0; k < width; k++)
                p[j * width + k] = width > 2 && k == 1 ? 0.0 : normal();
        for (int c = 0; c < M->ench; c++)
            hcm_apply_chunk(W, c, p, 0, M->nk, 1, width);
        hcm_sweep_sums(W, ref, width, 0, 1, 0);
        hcm_apply(W, p, q);
        assert(!memcmp(q, ref, (size_t)M->m * width * sizeof(double)));
        for (int mixed = 0; mixed <= (width > 1); ++mixed)
        {
            const int retain = mixed ? 0 : -1;
            double energy[K];
            hcm_finish(W, p, q, energy, width == 1 ? 0 : -1, retain);
            for (int k = 0; k < width; k++)
            {
                double dot = 0, magnitude = 0;
                for (int j = 0; j < M->m; j++)
                {
                    const int i = j * width + k;
                    assert(q[i] == (k == retain ? ref[i] : 0.0));
                    dot += p[i] * ref[i];
                    magnitude += fabs(p[i] * ref[i]);
                }
                assert(fabs(energy[k] - dot) <= (M->nnz_act + M->m) * DBL_EPSILON * magnitude);
            }
        }
    }
    free(ref);
    hcm_context_free(&C);
    state_close(&S);
    design_free(&d);
}

/* A scalar system for each of two columns. Both trials predict that
 * only column zero finishes. At curvature 1/8 its actual decrease is
 * eight times the prediction and the ordinary sweep must run. */
typedef struct
{
    double curvature;
    int trials, sweeps;
} finish_test;

static void finish_apply(void *ctx, const double *p, double *q)
{
    finish_test *t = ctx;
    t->sweeps++;
    for (int k = 0; k < 2; ++k)
        q[k] = t->curvature * p[k];
}

static void finish_trial(void *ctx, const double *p, double *q, double *energy, int single,
                         int retain)
{
    finish_test *t = ctx;
    t->trials++;
    assert(single == -1 && retain == 1);
    for (int k = 0; k < 2; ++k)
    {
        q[k] = k == retain ? t->curvature * p[k] : 0;
        energy[k] = t->curvature * p[k] * p[k];
    }
}

static void finish_retry(void)
{
    for (int retry = 0; retry <= 1; ++retry)
    {
        finish_test t = {retry ? 0.125 : 1.0, 0, 0};
        double g[2] = {1, 4}, f0[2] = {256, 256}, minv = 1;
        double work[HDFE_COEF_PCG_WORK(1, 2)], x[2];
        unsigned char state[2] = {0};
        ST_int steps;
        hdfe_coef_pcg_problem P = {0};
        P.n = 1;
        P.K = 2;
        P.apply = finish_apply;
        P.apply_ctx = &t;
        P.minv = &minv;
        P.tolerance = 0.125;
        P.maxiter = 1;
        P.finish = finish_trial;
        assert(!hdfe_coef_pcg(&P, g, x, f0, f0, work, state, &steps));
        assert(t.trials == 1 && t.sweeps == retry && steps == 1);
        for (int k = 0; k < 2; ++k)
            assert(state[k] == HDFE_COEF_COLUMN_CONVERGED && x[k] == g[k] / t.curvature);
    }
}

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
        refusals();
        iteration_limit();
        cancellation();
        allocation_sweeps();
        {
            const int two[] = {2000, 200};
            escalation_allocation_failures(2, two);
        }
        kept_plans();
        plan_cancellation();
        plan_allocation_sweeps();
        reduced_systems();
    }
#ifdef _OPENMP
    thread_counts();
#endif
    zero_directions(1);
    zero_directions(0);
    panel_recovery(1);
    panel_recovery(0);
    shuffled_fields();
    dense_level_masks();
    packed_limits();
    sorted_gaps();
    active_scans();
    binned_waves(0, 0);
    binned_waves(1, 0);
    binned_waves(1, 1);
    finish_retry();
    weighted_bins();
    assert(!live);
    puts("PASS HDFE coefficient-space methods, dispatch, limits, Break, threads, allocation "
         "failures and kept plans");
    return 0;
}
