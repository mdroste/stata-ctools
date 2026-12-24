/* The binary-outcome engine of clogistic and cprobit (src/binary/binary_model.c),
 * without Stata: the per-row terms against their definitions in both tails,
 * the gradient and Hessian against differences of the log likelihood (dense
 * and structured designs, which must agree), the Newton iteration against
 * an independent plain Newton to the maximum, its settings (iterate(0), the
 * stopping rule), the perfect-prediction rules of _rmcoll's logit option,
 * the collinearity rule with its gray zone, and the Cholesky inverse.
 * Then the parts that save work, each against the plain way: the vector
 * kernels (also their bits, pinned, at every vector width), the evaluation
 * at the start from the collinearity check's sums, ml's step search with
 * the evaluation the engine leaves out, the screen's early end, the blocked
 * factorization, and the same bits at every number of threads. */
#include "../support/newcommands_mock.h"
#include <float.h>
#include "ctools_ols.c"
#include "cregress/cregress_cross.c"
#include "cregress/cregress_factor.c"
#include "binary/binary_model.c"
/* the vector width of the kernels, which the tests set */
static int lanes = 2;
int ctools_fm_lanes(void) { return lanes; }
#include "binary/binary_kernels.c"

static uint64_t rng = UINT64_C(0x9E3779B97F4A7C15);
static double uniform(void)
{
    rng ^= rng << 13;
    rng ^= rng >> 7;
    rng ^= rng << 17;
    return (double)(rng >> 11) / 9007199254740992.0;
}
static double gauss(void)
{
    const double u = uniform() + 1e-300, v = uniform();
    return sqrt(-2.0 * log(u)) * cos(6.283185307179586 * v);
}

static int close_rel(double a, double b, double tol)
{
    return fabs(a - b) <= tol * (fabs(a) + fabs(b) + 1e-300);
}

/* ---- per-row terms ---------------------------------------------------- */
static void test_rows(void)
{
    for (int link = 0; link < 2; link++)
        for (double xb = -30.0; xb <= 30.0; xb += 0.37)
            for (int y = 0; y < 2; y++)
            {
                double l, u, h, l1, u1, h1, l2, u2, h2;
                bin_row(link, xb, y, &l, &u, &h);
                const double bound = link ? BIN_DETERMINED_PROBIT : BIN_DETERMINED_LOGIT;
                if (y ? xb > bound : xb < -bound)
                {
                    /* completely determined: as ml's evaluators, zeros */
                    assert(l == 0.0 && u == 0.0 && h == 0.0);
                    continue;
                }
                /* the score and minus the Hessian weight are the derivatives
                 * of the log likelihood (central differences) */
                const double e = 1e-5;
                bin_row(link, xb + e, y, &l1, &u1, &h1);
                bin_row(link, xb - e, y, &l2, &u2, &h2);
                if (!(y ? xb + e > bound : xb + e < -bound) && !(y ? xb - e > bound : xb - e < -bound))
                {
                    assert(fabs((l1 - l2) / (2 * e) - u) <= 1e-6 * (1 + fabs(u)));
                    assert(fabs(-(u1 - u2) / (2 * e) - h) <= 1e-5 * (1 + fabs(h)));
                }
                if (link == BIN_LOGIT)
                {
                    /* p and 1 - p each from its own exponential */
                    const double p = 1.0 / (1.0 + exp(-xb)), q = 1.0 / (1.0 + exp(xb));
                    assert(close_rel(l, y ? -log1p(exp(-xb)) : -log1p(exp(xb)), 1e-12));
                    assert(close_rel(h, p * q, 1e-12));
                    assert(close_rel(u, y ? q : -p, 1e-12));
                }
                else
                {
                    /* ln normal(z) from the tail that keeps its digits */
                    const double z = y ? xb : -xb;
                    const double ref = z >= 0 ? log1p(-0.5 * erfc(z / sqrt(2.0)))
                                              : log(0.5 * erfc(-z / sqrt(2.0)));
                    assert(close_rel(l, ref, 1e-12));
                    const double lam = exp(-0.5 * z * z) / sqrt(6.283185307179586) /
                                       (z >= 0 ? 1 - 0.5 * erfc(z / sqrt(2.0)) : 0.5 * erfc(-z / sqrt(2.0)));
                    assert(close_rel(u, y ? lam : -lam, 1e-12));
                }
            }
    /* probit's tails: the series below -37 continues the erfc() branch */
    const double a = bin_lnnormal(-36.999999), b = bin_lnnormal(-37.000001);
    assert(fabs(a - b) < 1e-3 && a > b);
    assert(close_rel(bin_mills(-37.0 + 1e-9), bin_mills(-37.0 - 1e-9), 1e-9));
    {
        /* Mills ratio at -50: 50 / (1 - t + 3t^2 - 15t^3 + 105t^4), t = 1/2500 */
        const double t = 1.0 / 2500;
        assert(close_rel(bin_mills(-50.0), 50.0 / (1 - t + 3 * t * t - 15 * t * t * t + 105 * t * t * t * t), 1e-13));
    }
    assert(bin_lnnormal(-1000.0) < -499999.0 && isfinite(bin_lnnormal(-1000.0)));
    printf("PASS rows\n");
}

/* ---- a design --------------------------------------------------------- */
typedef struct
{
    int N, K;
    double *x[6];  /* dense columns: x0, x1, and the factor f (values 0..4) */
    double *ind[4]; /* f's indicators of levels 1..4, formed */
    double *y, *w, *off;
} design;

static void make_design(design *d, int N, int link, int weighted)
{
    d->N = N;
    d->K = 2;
    for (int k = 0; k < 3; k++)
        d->x[k] = malloc(sizeof(double) * N);
    for (int k = 0; k < 4; k++)
        d->ind[k] = malloc(sizeof(double) * N);
    d->y = malloc(sizeof(double) * N);
    d->w = weighted ? malloc(sizeof(double) * N) : NULL;
    d->off = malloc(sizeof(double) * N);
    for (int i = 0; i < N; i++)
    {
        d->x[0][i] = gauss();
        d->x[1][i] = 3.0 + 2.0 * uniform();
        d->x[2][i] = (double)(int)(5.0 * uniform());
        for (int k = 0; k < 4; k++)
            d->ind[k][i] = d->x[2][i] == k + 1 ? 1.0 : 0.0;
        d->off[i] = 0.1 * gauss();
        const double xb = -0.4 + 0.8 * d->x[0][i] - 0.2 * d->x[1][i] + 0.3 * d->x[2][i];
        const double p = link ? 0.5 * erfc(-xb / sqrt(2.0)) : 1.0 / (1.0 + exp(-xb));
        d->y[i] = uniform() < p ? 1.0 : 0.0;
        if (d->w)
            d->w[i] = 0.5 + uniform();
    }
}

static void free_design(design *d)
{
    for (int k = 0; k < 3; k++)
        free(d->x[k]);
    for (int k = 0; k < 4; k++)
        free(d->ind[k]);
    free(d->y);
    free(d->w);
    free(d->off);
}

/* The model x0 x1 i.f (levels 1..4) _cons: dense (indicators formed) or
 * structured (indicators by level) */
static void model_of(const design *d, int link, int structured, creg_layout *lay,
                     const double **D, bin_model *m)
{
    const double *cols[6] = {d->x[0], d->x[1], d->x[2], d->x[2], d->x[2], d->x[2]};
    double lev[6] = {-1, -1, 1, 2, 3, 4};
    if (structured)
    {
        assert(creg_layout_init(lay, cols, lev, 6, d->N, 3) == 1);
        for (int c = 0; c < 6; c++)
            if (lay->dpos[c] >= 0)
                D[lay->dpos[c]] = cols[c];
    }
    else
    {
        assert(creg_layout_dense(lay, 6) == 0);
        D[0] = d->x[0];
        D[1] = d->x[1];
        for (int k = 0; k < 4; k++)
            D[2 + k] = d->ind[k];
    }
    m->N = d->N;
    m->K = 6;
    m->cons = 1;
    m->link = link;
    m->lay = lay;
    m->D = D;
    m->y = d->y;
    m->off = d->off;
    m->w = d->w;
}

static void test_derivatives(void)
{
    for (int link = 0; link < 2; link++)
        for (int weighted = 0; weighted < 2; weighted++)
        {
            design d;
            make_design(&d, 5000, link, weighted);
            creg_layout l1, l2;
            const double *D1[6], *D2[6];
            bin_model m1, m2;
            model_of(&d, link, 0, &l1, D1, &m1);
            model_of(&d, link, 1, &l2, D2, &m2);
            const int p = 7;
            double beta[7] = {0.5, -0.1, 0.2, 0.3, -0.2, 0.4, -0.3};
            double ll1, ll2, g1[7], g2[7], A1[49], A2[49];
            assert(bin_eval(&m1, beta, &ll1, g1, A1) == 0);
            assert(bin_eval(&m2, beta, &ll2, g2, A2) == 0);
            /* the two layouts are the same model */
            assert(close_rel(ll1, ll2, 1e-13));
            for (int j = 0; j < p; j++)
            {
                assert(fabs(g1[j] - g2[j]) <= 1e-10 * (1 + fabs(g1[j])));
                for (int k = 0; k < p; k++)
                    assert(close_rel(A1[j * p + k], A2[j * p + k], 1e-12));
            }
            /* the log likelihood alone is the same sum */
            double ll0;
            assert(bin_eval(&m1, beta, &ll0, NULL, NULL) == 0);
            assert(ll0 == ll1);
            /* gradient and Hessian against central differences */
            for (int j = 0; j < p; j++)
            {
                double bp[7], bm[7], fp, fm, gp[7], gm[7];
                memcpy(bp, beta, sizeof(bp));
                memcpy(bm, beta, sizeof(bm));
                bp[j] += 1e-5;
                bm[j] -= 1e-5;
                assert(bin_eval(&m1, bp, &fp, gp, NULL) == 0);
                assert(bin_eval(&m1, bm, &fm, gm, NULL) == 0);
                assert(fabs((fp - fm) / 2e-5 - g1[j]) <= 1e-5 * (1 + fabs(g1[j])));
                for (int k = 0; k < p; k++)
                    assert(fabs(-(gp[k] - gm[k]) / 2e-5 - A1[j * p + k]) <=
                           1e-4 * (1 + fabs(A1[j * p + k])));
            }
            /* the linear predictor of the structured design */
            double *xb = malloc(sizeof(double) * d.N);
            assert(bin_xb(&m2, beta, xb) == 0);
            for (int i = 0; i < d.N; i++)
            {
                double r = d.off[i] + beta[6] + beta[0] * d.x[0][i] + beta[1] * d.x[1][i];
                for (int k = 0; k < 4; k++)
                    r += beta[2 + k] * d.ind[k][i];
                assert(fabs(xb[i] - r) <= 1e-12 * (1 + fabs(r)));
            }
            free(xb);
            creg_layout_free(&l1);
            creg_layout_free(&l2);
            free_design(&d);
        }
    printf("PASS derivatives\n");
}

/* ---- the iteration ---------------------------------------------------- */
static void test_newton(void)
{
    for (int link = 0; link < 2; link++)
    {
        design d;
        make_design(&d, 20000, link, 1);
        creg_layout lay;
        const double *D[6];
        bin_model m;
        model_of(&d, link, 1, &lay, D, &m);
        const int p = 7;
        bin_nr_opts o = {300, 1e-6, 1e-7, 1e-5, 1};
        double beta[7] = {0, 0, 0, 0, 0, 0, -0.5}, g[7], A[49];
        bin_nr_result r;
        memset(&r, 0, sizeof(r));
        assert(bin_newton(&m, beta, &o, g, A, &r) == 0);
        assert(r.status == BIN_NR_OK && r.converged && r.ic >= 2 && r.ic < 12);
        assert(r.ilog[0] < r.ilog[1] && r.ll == r.ilog[r.ic]);
        /* an independent plain Newton from the result reaches the maximum,
         * within ml's convergence distance of it */
        double b2[7], g2[7], A2[49], inv[49], ratio, f2;
        memcpy(b2, beta, sizeof(b2));
        for (int it = 0; it < 4; it++)
        {
            assert(bin_eval(&m, b2, &f2, g2, A2) == 0);
            assert(bin_spd_inverse(A2, p, inv, &ratio) == 0 && ratio > 1e-6);
            for (int a = 0; a < p; a++)
            {
                double s = 0;
                for (int c = 0; c < p; c++)
                    s += inv[c * p + a] * g2[c];
                b2[a] += s;
            }
        }
        for (int a = 0; a < p; a++)
            assert(fabs(b2[a] - beta[a]) <= 1e-4 * sqrt(inv[a * p + a]));
        /* iterate(0): the start, not converged */
        bin_nr_opts o0 = o;
        o0.maxiter = 0;
        double b0[7] = {0, 0, 0, 0, 0, 0, -0.5};
        assert(bin_newton(&m, b0, &o0, g, A, &r) == 0);
        assert(r.ic == 0 && !r.converged && b0[0] == 0 && b0[6] == -0.5);
        /* a tight stopping rule takes at least as many iterations */
        bin_nr_opts ot = o;
        ot.tol = 0;
        ot.ltol = 1e-12;
        double b3[7] = {0, 0, 0, 0, 0, 0, -0.5};
        bin_nr_result r3;
        memset(&r3, 0, sizeof(r3));
        assert(bin_newton(&m, b3, &ot, g, A, &r3) == 0);
        assert(r3.converged && r3.ic >= r.ic);
        /* scores and the completely determined counts */
        double *u = malloc(sizeof(double) * d.N), cdf, cds;
        assert(bin_scores(&m, beta, u, &cdf, &cds, 0) == 0);
        assert(cdf == 0 && cds == 0);
        free(u);
        creg_layout_free(&lay);
        free_design(&d);
    }
    printf("PASS newton\n");
}

/* ---- the perfect-prediction screen -------------------------------------- */
static void test_screen(void)
{
    enum { N = 12 };
    double y[N] = {0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1};
    /* a: 1 only among successes (a != 0 predicts success); b: separates;
     * c: constant; d: failures at most 2, successes at least 2 (subsample) */
    double a[N] = {0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0};
    double b[N] = {1, 2, 3, 1, 2, 3, 5, 6, 7, 5, 6, 7};
    double c[N] = {4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4};
    double dd[N] = {1, 1, 2, 2, 1, 1, 2, 3, 3, 2, 3, 3};
    double lev[4] = {-1, -1, -1, -1};
    unsigned char active[N], omitted[4];
    bin_rule rules[4];
    ST_int nr;
    int abort;
    {
        const double *x[3] = {c, a, dd};
        bin_terms t = {3, x, lev};
        memset(active, 1, N);
        memset(omitted, 0, 4);
        assert(bin_screen(&t, NULL, y, N, active, omitted, rules, &nr, &abort) == 0);
        /* c skipped (constant); a first: != 0 predicts success, 2 dropped;
         * then d: failures {1, 2}, successes {2, 3}: keep d == 2 */
        assert(!abort && nr == 2);
        assert(rules[0].term == 1 && rules[0].op == 1 && rules[0].value == 0 && rules[0].code == 1 &&
               rules[0].count == 2);
        assert(rules[1].term == 2 && rules[1].op == 2 && rules[1].value == 2 && rules[1].code == -1);
        assert(!omitted[0] && omitted[1] && omitted[2]);
        int kept = 0;
        for (int i = 0; i < N; i++)
            kept += active[i];
        assert(kept == N - 2 - rules[1].count);
        for (int i = 0; i < N; i++)
            if (active[i])
                assert(a[i] == 0 && dd[i] == 2);
    }
    {
        const double *x[2] = {c, b};
        bin_terms t = {2, x, lev};
        memset(active, 1, N);
        memset(omitted, 0, 4);
        assert(bin_screen(&t, NULL, y, N, active, omitted, rules, &nr, &abort) == 0);
        assert(abort && nr == 1 && rules[0].term == 1 && rules[0].op == 2 && rules[0].value == 3 &&
               rules[0].code == -2);
    }
    {
        /* an indicator from a factor's counts by level, and the same column
         * read row by row, give the same rules */
        double f[N] = {0, 1, 2, 0, 1, 2, 3, 3, 0, 1, 2, 0};
        double lv[3] = {1, 2, 3};
        const double *x[3] = {f, f, f};
        bin_terms t = {3, x, lv};
        memset(active, 1, N);
        memset(omitted, 0, 4);
        assert(bin_screen(&t, NULL, y, N, active, omitted, rules, &nr, &abort) == 0);
        /* 3.f appears only among successes: != 0 predicts success */
        assert(!abort && nr == 1 && rules[0].term == 2 && rules[0].code == 1 && rules[0].count == 2);
    }
    printf("PASS screen\n");
}

/* ---- collinearity ------------------------------------------------------- */
static void test_collinear(void)
{
    enum { N = 500 };
    double *x1 = malloc(sizeof(double) * N), *x2 = malloc(sizeof(double) * N);
    double *x3 = malloc(sizeof(double) * N), *ten = malloc(sizeof(double) * N);
    double *near = malloc(sizeof(double) * N), *e = malloc(sizeof(double) * N);
    for (int i = 0; i < N; i++)
    {
        x1[i] = gauss();
        x2[i] = 2 * x1[i];
        x3[i] = gauss();
        ten[i] = 10;
        e[i] = gauss();
    }
    double lev[4] = {-1, -1, -1, -1};
    unsigned char om[4];
    int gray;
    {
        /* the later of two collinear terms goes, and a constant term */
        const double *x[4] = {x1, x3, x2, ten};
        bin_terms t = {4, x, lev};
        memset(om, 0, 4);
        assert(bin_collinear(&t, NULL, NULL, N, 1, om, &gray) == 0);
        assert(!om[0] && !om[1] && om[2] && om[3] && !gray);
        /* without a constant, ten stays */
        memset(om, 0, 4);
        assert(bin_collinear(&t, NULL, NULL, N, 0, om, &gray) == 0);
        assert(!om[0] && !om[1] && om[2] && !om[3]);
    }
    {
        /* a term whose remaining variance is near 1e-9 of its sum of squares
         * is too close to the bound to decide: gray */
        double s1 = 0, s2 = 0;
        for (int i = 0; i < N; i++)
        {
            s1 += x1[i] * e[i];
            s2 += x1[i] * x1[i];
        }
        for (int i = 0; i < N; i++)
            e[i] -= s1 / s2 * x1[i];
        double ss = 0, sx = 0;
        for (int i = 0; i < N; i++)
        {
            ss += e[i] * e[i];
            sx += x1[i] * x1[i];
        }
        const double scale = sqrt(1.5e-9 * sx / ss);
        for (int i = 0; i < N; i++)
            near[i] = x1[i] + scale * e[i];
        const double *x[2] = {x1, near};
        bin_terms t = {2, x, lev};
        memset(om, 0, 4);
        assert(bin_collinear(&t, NULL, NULL, N, 0, om, &gray) == 0);
        assert(gray);
    }
    free(x1);
    free(x2);
    free(x3);
    free(ten);
    free(near);
    free(e);
    printf("PASS collinear\n");
}

/* ---- the inverse -------------------------------------------------------- */
static void test_inverse(void)
{
    double A[9] = {4, 1, 0.5, 1, 3, 0.2, 0.5, 0.2, 2}, inv[9], r;
    assert(bin_spd_inverse(A, 3, inv, &r) == 0 && r > 0.5);
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
        {
            double s = 0;
            for (int k = 0; k < 3; k++)
                s += A[k * 3 + i] * inv[j * 3 + k];
            assert(fabs(s - (i == j)) < 1e-14);
        }
    double S[4] = {1, 1, 1, 1};
    assert(bin_spd_inverse(S, 2, inv, &r) == 0 && r == 0.0);
    double Nd[4] = {1, 2, 2, 1};
    assert(bin_spd_inverse(Nd, 2, inv, &r) == 0 && r == 0.0);
    printf("PASS inverse\n");
}

/* ---- the kernels --------------------------------------------------------- */
static uint64_t hash_bits(uint64_t h, const double *x, int n)
{
    for (int i = 0; i < n; i++)
    {
        uint64_t b;
        memcpy(&b, &x[i], 8);
        h = (h ^ b) * UINT64_C(0x100000001b3);
    }
    return h;
}

/* Every kernel on inputs made without the C library: the hash of all results */
static uint64_t kernel_hash(void)
{
    enum { M = 75, P = 7 };
    static double x[P + BIN_COL_PAD][M], y[M], w[M], s[M], h[M], hx[2 * M];
    const double *c[P + BIN_COL_PAD];
    uint64_t hash = UINT64_C(0xcbf29ce484222325);
    rng = UINT64_C(0x9E3779B97F4A7C15);
    for (int i = 0; i < M; i++)
    {
        y[i] = uniform() < 0.5;
        w[i] = 0.25 + uniform();
        for (int k = 0; k < P + BIN_COL_PAD; k++)
            x[k][i] = 2.0 * uniform() - 1.0;
    }
    for (int k = 0; k < P + BIN_COL_PAD; k++)
        c[k] = x[k];
    for (int link = 0; link < 2; link++)
        for (int n = 0; n <= M; n += n < 9 ? 1 : 11)
            for (double scale = 0.5; scale < 100; scale *= 3)
                for (int weighted = 0; weighted < 2; weighted++)
                {
                    static double xb[M];
                    double ll[2] = {0, 0};
                    bin_zrange z = {DBL_MAX, -DBL_MAX};
                    for (int i = 0; i < n; i++)
                        xb[i] = scale * x[0][i];
                    bin_k_rows(link, n, xb, y, weighted ? w : NULL, s, h, ll, &z);
                    hash = hash_bits(hash_bits(hash_bits(hash, s, n), h, n), ll, 2);
                    hash = hash_bits(hash_bits(hash, &z.lo, 1), &z.hi, 1);
                }
    for (int p = 1; p <= P; p++)
        for (int n = 0; n <= M; n += n < 9 ? 1 : 11)
        {
            double a[P * (P + 1) / 2] = {0}, g[P] = {0};
            bin_k_syrk(c, p, n, w, hx, a);
            bin_k_gemv(c, p, n, w, g);
            hash = hash_bits(hash_bits(hash, a, p * (p + 1) / 2), g, p);
        }
    return hash;
}

static void test_kernels(void)
{
    /* z, ln normal(z), normalden(z) / normal(z) (mpmath, 60 digits) */
    static const double ref[][3] = {
        {-0x1.f400000000000p+9, -0x1.e849f4e8915b8p+18, 0x1.f40020c4975a6p+9},
        {-0x1.9000000000000p+7, -0x1.3898de7ee23f1p+14, 0x1.90028f53c5beap+7},
        {-0x1.e000000000000p+5, -0x1.c340de2d9de31p+10, 0x1.e0221d49195efp+5},
        {-0x1.2c00000000000p+5, -0x1.61d5a17124089p+9, 0x1.2c36893316096p+5},
        {-0x1.4000000000000p+4, -0x1.97d59563886d5p+7, 0x1.40cbc9dfa33e8p+4},
        {-0x1.8000000000000p+3, -0x1.2da487769c5a4p+6, 0x1.82a17f9f3f833p+3},
        {-0x1.0000000000000p+3, -0x1.181b84f11312bp+5, 0x1.03e23f611a9a8p+3},
        {-0x1.4000000000000p+2, -0x1.e21477830f2bdp+3, 0x1.4befae55d84ddp+2},
        {-0x1.8000000000000p+1, -0x1.a6e4fc8593c02p+2, 0x1.a43c93a43be15p+1},
        {-0x1.0000000000000p+1, -0x1.e43f625df3b25p+1, 0x1.2fc586cdeaaa2p+1},
        {-0x1.8000000000000p+0, -0x1.5a5c62d92a9d3p+1, 0x1.f04d25942550ep+0},
        {-0x1.0000000000000p+0, -0x1.d74d31cc8afc1p+0, 0x1.866f43f5165c1p+0},
        {-0x1.6666666666666p-1, -0x1.6b4178a1db338p+0, 0x1.4a5e2a2a7b806p+0},
        {-0x1.0000000000000p-1, -0x1.2d088d9f06be4p+0, 0x1.241dac39ec664p+0},
        {-0x1.0000000000000p-2, -0x1.d37cd4e62f097p-1, 0x1.ed56f27b0c586p-1},
        {-0x1.999999999999ap-4, -0x1.8d642280d55ccp-1, 0x1.b9a8ff4a5dfe7p-1},
        {-0x1.0624dd2f1a9fcp-10, -0x1.634ccf2e66ce9p-1, 0x1.98d7c84faa36fp-1},
        {-0x1.12e0be826d695p-30, -0x1.62e42ff67e300p-1, 0x1.98845342bb562p-1},
        {0x0.0p+0, -0x1.62e42fefa39efp-1, 0x1.9884533d43651p-1},
        {0x1.12e0be826d695p-30, -0x1.62e42fe8c90dep-1, 0x1.98845337cb73fp-1},
        {0x1.0624dd2f1a9fcp-10, -0x1.627ba60d66193p-1, 0x1.9830e57b9594dp-1},
        {0x1.999999999999ap-4, -0x1.3ba68b7087439p-1, 0x1.787d672715ed2p-1},
        {0x1.0000000000000p-2, -0x1.06a5d946812dbp-1, 0x1.4aab7541f90ecp-1},
        {0x1.0000000000000p-1, -0x1.79cd16ce909a5p-2, 0x1.04b0ad277e950p-1},
        {0x1.6666666666666p-1, -0x1.1bac2a1128369p-2, 0x1.a5cf9a0ddaf28p-2},
        {0x1.0000000000000p+0, -0x1.61ccbbb9543afp-3, 0x1.26809b560eaa5p-2},
        {0x1.8000000000000p+0, -0x1.1b362b09643d6p-4, 0x1.1c3dccf9ed163p-3},
        {0x1.0000000000000p+1, -0x1.790b233d099bfp-6, 0x1.c4972a6c2a470p-5},
        {0x1.4000000000000p+1, -0x1.9839b4bf6a86ep-8, 0x1.20fa66e8e3203p-6},
        {0x1.8000000000000p+1, -0x1.621b527ca0146p-10, 0x1.22d6958d03f61p-8},
        {0x1.c000000000000p+1, -0x1.e7ea5096f411ap-13, 0x1.c9a4be1ee83dep-11},
        {0x1.0000000000000p+2, -0x1.09ae8d0ec846fp-15, 0x1.18abd4bc2c028p-13},
        {0x1.2000000000000p+2, -0x1.c8075ba2daa99p-19, 0x1.0c29e0ea13ceep-16},
        {0x1.4000000000000p+2, -0x1.33ca320550a5cp-22, 0x1.8f169dcbdd162p-20},
        {0x1.6000000000000p+2, -0x1.463cfad077ba2p-26, 0x1.ce8ec425ae965p-24},
        {0x1.8000000000000p+2, -0x1.0f30ef02d165dp-30, 0x1.a1880fc3f1bb2p-28}};
    for (size_t i = 0; i < sizeof(ref) / sizeof(ref[0]); i++)
    {
        assert(close_rel(bin_lnnormal(ref[i][0]), ref[i][1], 2e-15));
        assert(close_rel(bin_mills(ref[i][0]), ref[i][2], 2e-15));
    }
    enum { M = 70 };
    double xb[M], y[M], w[M], s[M + 1], h[M + 1];
    for (int link = 0; link < 2; link++)
        for (int weighted = 0; weighted < 2; weighted++)
            for (int n = 0; n <= M; n++)
            {
                double sum = 0, lo = DBL_MAX, hi = -DBL_MAX;
                for (int i = 0; i < n; i++)
                {
                    xb[i] = 4 * gauss();
                    y[i] = uniform() < 0.5;
                    w[i] = uniform();
                }
                double ll[2] = {0, 0}, l2[2] = {0, 0};
                bin_zrange z = {DBL_MAX, -DBL_MAX}, z2 = z;
                s[n] = h[n] = -77;
                bin_k_rows(link, n, xb, y, weighted ? w : NULL, s, h, ll, &z);
                assert(s[n] == -77 && h[n] == -77);
                for (int i = 0; i < n; i++)
                {
                    double l, u, hh;
                    const double wi = weighted ? w[i] : 1, zi = y[i] ? xb[i] : -xb[i];
                    bin_row(link, xb[i], y[i], &l, &u, &hh);
                    assert(s[i] == wi * u && h[i] == wi * hh);
                    sum += wi * l;
                    lo = zi < lo ? zi : lo;
                    hi = zi > hi ? zi : hi;
                }
                assert(z.lo == lo && z.hi == hi);
                assert(fabs(ll[0] + ll[1] - sum) <= 1e-14 * (1e-3 + fabs(sum)));
                /* the likelihood alone is the same to the bit */
                bin_k_rows(link, n, xb, y, weighted ? w : NULL, NULL, NULL, l2, &z2);
                assert(ll[0] == l2[0] && ll[1] == l2[1] && z.lo == z2.lo && z.hi == z2.hi);
            }
    /* rows predicted almost surely keep their digits; one uncertain row
     * among them, and a predictor that is not finite */
    for (double at = 3; at < 18; at += 1.7)
        for (int odd = 0; odd < 2; odd++)
        {
            double sum = 0, ll[2] = {0, 0};
            bin_zrange z = {DBL_MAX, -DBL_MAX};
            for (int i = 0; i < M; i++)
            {
                y[i] = i % 2;
                xb[i] = (y[i] ? 1 : -1) * (odd && i == 40 ? 0.1 : at + 0.001 * i);
                sum += -log1p(exp(-fabs(xb[i])));
            }
            bin_k_rows(BIN_LOGIT, M, xb, y, NULL, NULL, NULL, ll, &z);
            assert(close_rel(ll[0] + ll[1], sum, 2e-14));
            xb[3] = odd ? NAN : INFINITY;
            bin_k_rows(BIN_LOGIT, M, xb, y, NULL, NULL, NULL, ll, &z);
            assert(!isfinite(ll[0] + ll[1]));
        }
    /* the same bits on every platform and at every width; change the
     * constant only with a deliberate change to the kernels */
    lanes = 2;
    const uint64_t h2 = kernel_hash();
#if defined(__x86_64__) || defined(_M_X64)
    const char *isa = getenv("CTOOLS_FASTMATH_ISA");
    if (__builtin_cpu_supports("avx2") || (isa && !strcmp(isa, "avx2")))
    {
        lanes = 4;
        assert(kernel_hash() == h2);
        lanes = 2;
        printf("(4 lanes checked)\n");
    }
#endif
    if (h2 != UINT64_C(0x5a3c2c7050d1a9d6))
    {
        fprintf(stderr, "kernel bits changed: %016llx\n", (unsigned long long)h2);
        assert(0);
    }
    printf("PASS kernels\n");
}

/* ---- the evaluation at the start ------------------------------------------ */
static void test_start(void)
{
    int direct = 0;
    for (int link = 0; link < 2; link++)
        for (int weighted = 0; weighted < 2; weighted++)
            for (int structured = 0; structured < 2; structured++)
                for (int cons = 0; cons < 2; cons++)
                {
                    design d;
                    make_design(&d, 7001, link, weighted);
                    creg_layout lay;
                    const double *D[6];
                    bin_model m;
                    model_of(&d, link, structured, &lay, D, &m);
                    m.cons = cons;
                    const double *cols[6] = {d.x[0], d.x[1], d.x[2], d.x[2], d.x[2], d.x[2]};
                    double lev[6] = {-1, -1, 1, 2, 3, 4};
                    if (!structured)
                        for (int k = 0; k < 4; k++)
                        {
                            cols[2 + k] = d.ind[k];
                            lev[2 + k] = -1;
                        }
                    bin_terms t = {6, cols, lev};
                    unsigned char om[6] = {0}, skip[6] = {0};
                    int gray, have;
                    double means[6];
                    bin_moments q;
                    assert(bin_collinear_moments(&t, skip, d.y, d.w, d.N, cons, om, &gray, means, &q) == 0);
                    assert(!gray && !om[0] && !om[5]);
                    double W = 0, s1 = 0;
                    for (int i = 0; i < d.N; i++)
                    {
                        W += d.w ? d.w[i] : 1;
                        s1 += (d.w ? d.w[i] : 1) * d.x[1][i];
                    }
                    assert(close_rel(means[1], s1 / W, 1e-13));
                    /* also of a subset of the terms */
                    const int p = 6 + cons;
                    ST_int keep[6] = {0, 1, 2, 3, 4, 5};
                    double beta[7] = {0}, g[7], A[49], g2[7], A2[49], f2;
                    if (cons)
                        beta[6] = -0.7;
                    bin_point start;
                    m.off = NULL;
                    assert(bin_start(&m, &q, keep, beta, g, A, &start, &have) == 0);
                    assert(have == !(structured && link == BIN_PROBIT && cons));
                    if (have)
                    {
                        direct++;
                        assert(bin_eval(&m, beta, &f2, g2, A2) == 0);
                        assert(close_rel(start.ll, f2, 1e-13));
                        assert(start.z.lo == -fabs(beta[6]) && start.z.hi == fabs(beta[6]));
                        for (int j = 0; j < p; j++)
                        {
                            assert(fabs(g[j] - g2[j]) <= 1e-13 * W * 4);
                            for (int k = 0; k < p; k++)
                            {
                                assert(A[j * p + k] == A[k * p + j]);
                                /* (exclusive indicators' products are 0 but for rounding) */
                                assert(fabs(A[j * p + k] - A2[j * p + k]) <=
                                       1e-13 * sqrt(A2[j * p + j] * A2[k * p + k]));
                            }
                        }
                        /* the iteration ends at the same place */
                        bin_nr_opts o = {300, 1e-6, 1e-7, 1e-5, 1, NULL}, ow = o;
                        ow.start = &start;
                        double b1[7], b2[7];
                        bin_nr_result r1, r2;
                        memset(&r1, 0, sizeof(r1));
                        memset(&r2, 0, sizeof(r2));
                        memcpy(b1, beta, sizeof(b1));
                        memcpy(b2, beta, sizeof(b2));
                        assert(bin_newton(&m, b2, &ow, g, A, &r2) == 0);
                        assert(bin_newton(&m, b1, &o, g, A, &r1) == 0);
                        assert(r1.ic == r2.ic && r1.converged && r2.converged);
                        for (int j = 0; j < p; j++)
                            assert(fabs(b1[j] - b2[j]) <= 1e-11 * (1 + fabs(b1[j])));
                    }
                    /* an offset: the start is left to the iteration */
                    m.off = d.off;
                    assert(bin_start(&m, &q, keep, beta, g, A, &start, &have) == 0 && !have);
                    bin_moments_free(&q);
                    creg_layout_free(&lay);
                    free_design(&d);
                }
    assert(direct == 14);
    printf("PASS start\n");
}

/* ---- ml's search with every evaluation -------------------------------------- */
/* The iteration as ml runs it, each trial point evaluated: iterates and
 * likelihoods for bin_newton(), and at each full step the check that where
 * bin_no_rise() leaves the step on out, it does not raise the likelihood */
static int plain_newton(const bin_model *m, double *beta, const bin_nr_opts *o, double *ilog,
                        int *skipped, int *tried)
{
    const int p = bin_nparam(m);
    double *b = malloc(sizeof(double) * p), *d = malloc(sizeof(double) * p), *t = malloc(sizeof(double) * p);
    double *g = malloc(sizeof(double) * p), *A = malloc(sizeof(double) * p * p);
    double *inv = malloc(sizeof(double) * p * p), f, fp = 0, ratio;
    int k = 0;
    bin_work work;
    bin_zrange z0, z1;
    assert(bin_work_init(&work, m, 1) == 0);
    assert(bin_pass(m, &work, beta, &f, g, A, &z0) == 0);
    ilog[0] = f;
    for (;;)
    {
        assert(bin_spd_inverse(A, p, inv, &ratio) == 0);
        if (!(ratio >= BIN_CONCAVE_TOL))
        {
            k = -1;
            break;
        }
        double q = 0;
        for (int i = 0; i < p; i++)
        {
            d[i] = 0;
            for (int j = 0; j < p; j++)
                d[i] += inv[j * p + i] * g[j];
            q += d[i] * g[i];
        }
        if (k >= 1 && (bin_mreldif(beta, b, p) <= o->tol || fabs(f - fp) / (fabs(fp) + 1) <= o->ltol) &&
            q < o->nrtol)
            break;
        if (k >= o->maxiter)
            break;
        memcpy(b, beta, sizeof(double) * p);
        fp = f;
        for (int i = 0; i < p; i++)
            beta[i] += d[i];
        double f1, fa, gs, *g1 = malloc(sizeof(double) * p), *A1 = malloc(sizeof(double) * p * p);
        assert(bin_pass(m, &work, beta, &f1, g1, A1, &z1) == 0);
        if (!isfinite(f1) || f1 < fp - BIN_RISE * fabs(fp))
        {
            int halved = 0;
            while (halved++ < 60 && (!isfinite(f1) || f1 < fp - BIN_RISE * fabs(fp)))
            {
                for (int i = 0; i < p; i++)
                    beta[i] = (beta[i] + b[i]) / 2;
                assert(bin_eval(m, beta, &f1, NULL, NULL) == 0);
            }
        }
        else
        {
            const int skip = bin_no_rise(m, f1, g1, A1, d, &z0, &z1);
            double step = 0.125;
            int first = 1;
            do
            {
                fa = f1;
                memcpy(t, beta, sizeof(double) * p);
                for (int i = 0; i < p; i++)
                    beta[i] = t[i] + step * d[i];
                assert(bin_eval(m, beta, &gs, NULL, NULL) == 0);
                f1 = gs;
                step *= 2;
                if (first)
                {
                    *tried += 1;
                    *skipped += skip;
                    assert(!(skip && f1 > fa + BIN_RISE * fabs(fa)));
                }
                first = 0;
            } while (isfinite(f1) && f1 > fa + BIN_RISE * fabs(fa));
            memcpy(beta, t, sizeof(double) * p);
        }
        free(g1);
        free(A1);
        assert(bin_pass(m, &work, beta, &f, g, A, &z0) == 0);
        ilog[++k] = f;
    }
    bin_work_free(&work);
    free(b), free(d), free(t), free(g), free(A), free(inv);
    return k;
}

static void test_search(void)
{
    enum { MOST = BIN_PILOT_MIN + 777, K = 3 };
    int skipped = 0, tried = 0, fits = 0, longest = 0;
    double *x[K], *y = malloc(sizeof(double) * MOST), *w = malloc(sizeof(double) * MOST), *off = malloc(sizeof(double) * MOST);
    for (int k = 0; k < K; k++)
        x[k] = malloc(sizeof(double) * MOST);
    for (int rep = 0; rep < 606; rep++)
    {
        /* (the last designs are large enough for bin_step_on_likely()) */
        const int N = rep < 600 ? 400 : MOST;
        /* from weak to almost separated designs, common to rare outcomes,
         * light and heavy tails, with weights and offsets */
        const int link = rep % 2, weighted = rep % 3 == 1, offset = rep % 5 == 2;
        const double slope = exp(-2 + 4.5 * uniform()), at = -3.0 * uniform();
        for (int i = 0; i < N; i++)
        {
            double xb = at;
            for (int k = 0; k < K; k++)
            {
                x[k][i] = rep % 7 == 3 ? pow(gauss(), 3) : gauss();
                xb += (k == 0 ? slope : 0.3) * x[k][i];
            }
            off[i] = gauss();
            w[i] = 0.1 + 3 * uniform();
            const double pr = link ? 0.5 * erfc(-xb / sqrt(2.0)) : 1 / (1 + exp(-xb));
            y[i] = uniform() < pr;
        }
        creg_layout lay;
        assert(creg_layout_dense(&lay, K) == 0);
        bin_model m = {N, K, 1, link, &lay, (const double *const *)x, y, offset ? off : NULL, weighted ? w : NULL};
        bin_nr_opts o = {60, 1e-6, 1e-7, 1e-5, 1, NULL};
        double b1[K + 1] = {0, 0, 0, -0.5}, b2[K + 1] = {0, 0, 0, -0.5}, ilog[64], lls[64], g[K + 1], A[(K + 1) * (K + 1)];
        double inv[(K + 1) * (K + 1)], ratio;
        bin_nr_result r;
        memset(&r, 0, sizeof(r));
        r.lls = lls;
        r.lls_cap = 64;
        const int k = plain_newton(&m, b1, &o, ilog, &skipped, &tried);
        assert(bin_newton(&m, b2, &o, g, A, &r) == 0);
        if (k < 0)
        {
            assert(r.status == BIN_NR_NOTCONCAVE);
            creg_layout_free(&lay);
            continue;
        }
        assert(r.status == BIN_NR_OK && r.ic == k);
        for (int j = 0; j <= k; j++)
            assert(close_rel(ilog[j], lls[j], 1e-11));
        assert(bin_spd_inverse(A, K + 1, inv, &ratio) == 0);
        for (int j = 0; j <= K && ratio > BIN_FINAL_TOL; j++)
            assert(fabs(b1[j] - b2[j]) <= 1e-8 * sqrt(inv[j * (K + 1) + j]));
        fits++;
        longest = k > longest ? k : longest;
        creg_layout_free(&lay);
    }
    /* the rule must be worth having, and must not always apply */
    assert(fits > 400 && longest >= 8);
    assert(skipped > tried / 6 && skipped < tried / 2);
    for (int k = 0; k < K; k++)
        free(x[k]);
    free(y);
    free(w);
    free(off);
    printf("PASS search (%d fits, %d of %d steps on left out)\n", fits, skipped, tried);
}

/* ---- the screen against its definition ---------------------------------------- */
static int plain_screen(const bin_terms *t, const double *y, int N, unsigned char *active,
                        unsigned char *omitted, bin_rule *rules, int *abort)
{
    int nr = 0;
    *abort = 0;
    for (int k = 0; k < t->K; k++)
    {
        if (omitted[k])
            continue;
        double lo[2] = {DBL_MAX, DBL_MAX}, hi[2] = {-DBL_MAX, -DBL_MAX};
        for (int i = 0; i < N; i++)
            if (active[i])
            {
                const double v = t->level[k] >= 0 ? t->x[k][i] == t->level[k] : t->x[k][i];
                const int c = y[i] != 0;
                lo[c] = fmin(lo[c], v);
                hi[c] = fmax(hi[c], v);
            }
        if (lo[0] == hi[0] && hi[0] == lo[1] && lo[1] == hi[1])
            continue;
        bin_rule r = {0, 0, 0, 0, k};
        if (lo[0] == hi[0] && (lo[0] == lo[1] || lo[0] == hi[1]))
            r.op = 1, r.value = lo[0], r.code = 1;
        else if (lo[1] == hi[1] && (lo[1] == lo[0] || lo[1] == hi[0]))
            r.op = 1, r.value = lo[1], r.code = 0;
        else if (hi[0] == lo[1])
            r.op = 2, r.value = hi[0], r.code = -1;
        else if (hi[1] == lo[0])
            r.op = 3, r.value = hi[1], r.code = -1;
        else if (hi[0] < lo[1])
            r.op = 2, r.value = hi[0], r.code = -2;
        else if (hi[1] < lo[0])
            r.op = 3, r.value = hi[1], r.code = -2;
        else
            continue;
        omitted[k] = 1;
        if (r.code != -2)
            for (int i = 0; i < N; i++)
            {
                const double v = t->level[k] >= 0 ? t->x[k][i] == t->level[k] : t->x[k][i];
                if (active[i] && v != r.value)
                    active[i] = 0, r.count++;
            }
        rules[nr++] = r;
        if (r.code == -2)
        {
            *abort = 1;
            break;
        }
        k = -1; /* start over */
    }
    return nr;
}

static void test_screen_rules(void)
{
    int with_rules = 0;
    for (int rep = 0; rep < 1500; rep++)
    {
        const int big = rep >= 1488, N = big ? 120000 : 8 + (int)(40 * uniform());
        double *x = malloc(sizeof(double) * N), *f = malloc(sizeof(double) * N), *y = malloc(sizeof(double) * N);
        double *z = malloc(sizeof(double) * N);
        unsigned char *a1 = malloc(N), *a2 = malloc(N), o1[6] = {0}, o2[6] = {0};
        const int levels = 2 + (int)(4 * uniform());
        const double cut = 3 * uniform();
        const int own = uniform() < 0.3; /* a level found only among successes */
        for (int i = 0; i < N; i++)
        {
            y[i] = uniform() < 0.4;
            /* overlapping, touching or separate ranges */
            x[i] = floor(4 * uniform()) + (y[i] ? floor(cut) : 0);
            f[i] = own && y[i] && uniform() < 0.5 ? levels : floor((levels + !own) * uniform());
            /* touching ranges, or in half of the designs overlapping ones; in the
             * large designs the last rows alone decide */
            z[i] = big && i < N - 40 ? 1 : floor(3 * uniform()) + (rep % 2 ? 2 : 1) * y[i];
            a1[i] = a2[i] = 1;
        }
        const double *cols[6] = {x, f, f, f, z, z};
        double lev[6] = {-1, 1, levels, 7, -1, 1};
        bin_terms t = {6, cols, lev};
        bin_rule r1[6], r2[6];
        ST_int n1;
        int b1, b2;
        assert(bin_screen(&t, NULL, y, N, a1, o1, r1, &n1, &b1) == 0);
        const int n2 = plain_screen(&t, y, N, a2, o2, r2, &b2);
        assert(n1 == n2 && b1 == b2 && !memcmp(o1, o2, 6) && !memcmp(a1, a2, N));
        for (int k = 0; k < n1; k++)
            assert(r1[k].op == r2[k].op && r1[k].value == r2[k].value && r1[k].code == r2[k].code &&
                   r1[k].count == r2[k].count && r1[k].term == r2[k].term);
        with_rules += n1 > 0;
        free(x), free(f), free(y), free(z), free(a1), free(a2);
    }
    assert(with_rules > 300 && with_rules < 1300);
    printf("PASS screen rules (%d of 1500 designs meet one)\n", with_rules);
}

/* ---- the factorization across its blocks ---------------------------------------- */
static void test_factorization(void)
{
    const int sizes[] = {1, 2, 3, 5, 47, 48, 49, 97, 150};
    for (int c = 0; c < 9; c++)
    {
        const int p = sizes[c], n = 2 * p + 5;
        double *X = malloc(sizeof(double) * n * p), *A = malloc(sizeof(double) * p * p);
        double *inv = malloc(sizeof(double) * p * p), *L = malloc(sizeof(double) * p * p);
        double *pivot = malloc(sizeof(double) * p), *bound = malloc(sizeof(double) * p), *V = malloc(sizeof(double) * p * p);
        double g[150], d[150], r;
        unsigned char out[150] = {0};
        for (int i = 0; i < n * p; i++)
            X[i] = gauss();
        assert(bin_cross(X, n, p, A) == 0);
        for (int j = 0; j < p; j++)
            for (int k = 0; k < p; k++)
            {
                double s = 0;
                for (int i = 0; i < n; i++)
                    s += X[j * n + i] * X[k * n + i];
                assert(fabs(A[j * p + k] - s) <= 1e-12 * n);
            }
        assert(bin_spd_inverse(A, p, inv, &r) == 0 && r > 0);
        double worst = 0, q = 0, q2;
        for (int j = 0; j < p; j++)
        {
            g[j] = gauss();
            for (int k = 0; k < p; k++)
            {
                double s = 0;
                for (int i = 0; i < p; i++)
                    s += A[i * p + j] * inv[k * p + i];
                worst = fmax(worst, fabs(s - (j == k)));
                assert(inv[j * p + k] == inv[k * p + j]);
            }
        }
        assert(worst < 1e-10);
        assert(bin_factor(A, p, L, pivot) == r);
        q2 = bin_solve(L, p, g, d);
        for (int j = 0; j < p; j++)
        {
            double s = 0;
            for (int k = 0; k < p; k++)
                s += inv[k * p + j] * g[k];
            assert(fabs(s - d[j]) <= 1e-10 * (1 + fabs(s)));
            q += s * g[j];
        }
        assert(close_rel(q, q2, 1e-10));
        /* scale A inv A = scale A */
        assert(bin_sandwich(A, inv, p, 3.0, V) == 0);
        for (int j = 0; j < p * p; j++)
            assert(fabs(V[j] - 3 * A[j]) <= 1e-9 * n);
        if (p >= 5)
        {
            /* columns that repeat earlier ones, on both sides of a block's
             * edge, are left out, the later of each pair; the others'
             * pivots are those of the matrix without them */
            const int dup[2] = {3, p - 1};
            memcpy(X + (size_t)dup[0] * n, X + (size_t)1 * n, sizeof(double) * n);
            memcpy(X + (size_t)dup[1] * n, X, sizeof(double) * n);
            assert(bin_cross(X, n, p, A) == 0);
            for (int j = 0; j < p; j++)
                bound[j] = 1e-9 * A[j * p + j];
            assert(bin_cholesky(A, p, L, pivot, bound, out) == 1);
            for (int j = 0; j < p; j++)
                assert(out[j] == (j == dup[0] || j == dup[1]));
            int m = 0;
            double *B = malloc(sizeof(double) * p * p), *pb = malloc(sizeof(double) * p);
            int idx[150];
            for (int j = 0; j < p; j++)
                if (!out[j])
                    idx[m++] = j;
            for (int j = 0; j < m; j++)
                for (int k = 0; k < m; k++)
                    B[j * m + k] = A[idx[j] * p + idx[k]];
            assert(bin_cholesky(B, m, L, pb, NULL, NULL) == 1);
            for (int j = 0; j < m; j++)
                assert(close_rel(pb[j], pivot[idx[j]], 1e-10));
            assert(bin_spd_inverse(A, p, inv, &r) == 0 && r < 1e-9);
            free(B);
            free(pb);
        }
        free(X), free(A), free(inv), free(L), free(pivot), free(bound), free(V);
    }
    printf("PASS factorization\n");
}

/* ---- levels of a factor ---------------------------------------------------------- */
static void test_levels(void)
{
    double a[6] = {1, 2, 3, 2, 1, 5}, b[6] = {0, 0, 7, 0, 0, 1};
    const double *x[4] = {a, a, b, a};
    double all[4] = {1, 5, 7, -1}, lost[4] = {1, 4, 7, -1}, bad[4] = {1, 2.5, 7, -1};
    assert(creg_levels_present(x, all, 4, 6) == 1);
    assert(creg_levels_present(x, all, 4, 5) == 0); /* 5 only in the last row */
    assert(creg_levels_present(x, lost, 4, 6) == 0);
    assert(creg_levels_present(x, bad, 4, 6) == -1);
    assert(creg_levels_present(x, all, 0, 6) == 1);
    printf("PASS levels\n");
}

/* ---- the same bits at every number of threads --------------------------------------- */
static void test_threads(void)
{
#ifdef _OPENMP
    for (int link = 0; link < 2; link++)
        for (int structured = 0; structured < 2; structured++)
        {
            design d;
            make_design(&d, 150000, link, structured);
            creg_layout lay;
            const double *D[6];
            bin_model m;
            model_of(&d, link, structured, &lay, D, &m);
            uint64_t first = 0;
            for (int threads = 1; threads <= 8; threads += threads == 1 ? 2 : 5)
            {
                omp_set_num_threads(threads);
                bin_nr_opts o = {300, 1e-6, 1e-7, 1e-5, 1, NULL};
                double beta[7] = {0, 0, 0, 0, 0, 0, -0.5}, g[7], A[49], inv[49], ratio, cdf, cds;
                double *u = malloc(sizeof(double) * d.N);
                bin_nr_result r;
                memset(&r, 0, sizeof(r));
                assert(bin_newton(&m, beta, &o, g, A, &r) == 0 && r.converged);
                assert(bin_spd_inverse(A, 7, inv, &ratio) == 0);
                assert(bin_scores(&m, beta, u, &cdf, &cds, 0) == 0);
                uint64_t h = hash_bits(hash_bits(hash_bits(1, beta, 7), inv, 49), u, d.N);
                h = hash_bits(h, &r.ll, 1);
                if (threads == 1)
                    first = h;
                assert(h == first);
                free(u);
            }
            creg_layout_free(&lay);
            free_design(&d);
        }
    /* a matrix large enough for the parallel factorization */
    enum { P = 260 };
    double *X = malloc(sizeof(double) * P * 300), *A = malloc(sizeof(double) * P * P), *inv = malloc(sizeof(double) * P * P), r;
    uint64_t first = 0;
    for (int i = 0; i < P * 300; i++)
        X[i] = gauss();
    for (int threads = 1; threads <= 8; threads += 7)
    {
        omp_set_num_threads(threads);
        assert(bin_cross(X, 300, P, A) == 0 && bin_spd_inverse(A, P, inv, &r) == 0);
        const uint64_t h = hash_bits(hash_bits(1, A, P * P), inv, P * P);
        if (threads == 1)
            first = h;
        assert(h == first);
    }
    free(X), free(A), free(inv);
#endif
    printf("PASS threads\n");
}

int main(void)
{
    test_rows();
    test_derivatives();
    test_newton();
    test_screen();
    test_collinear();
    test_inverse();
    test_kernels();
    test_start();
    test_search();
    test_screen_rules();
    test_factorization();
    test_levels();
    test_threads();
    return 0;
}
