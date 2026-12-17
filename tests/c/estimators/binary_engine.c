/* The binary-outcome engine of clogistic and cprobit (src/binary/binary_model.c),
 * without Stata: the per-row terms against their definitions in both tails,
 * the gradient and Hessian against differences of the log likelihood (dense
 * and structured designs, which must agree), the Newton iteration against
 * an independent plain Newton to the maximum, its settings (iterate(0), the
 * stopping rule), the perfect-prediction rules of _rmcoll's logit option,
 * the collinearity rule with its gray zone, and the Cholesky inverse. */
#include "../support/newcommands_mock.h"
#include <float.h>
#include "ctools_ols.c"
#include "cregress/cregress_cross.c"
#include "cregress/cregress_factor.c"
#include "binary/binary_model.c"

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

int main(void)
{
    test_rows();
    test_derivatives();
    test_newton();
    test_screen();
    test_collinear();
    test_inverse();
    return 0;
}
