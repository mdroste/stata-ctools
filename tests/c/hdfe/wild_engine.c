/* Wild-bootstrap engine tests (src/hdfe/hdfe_wild.c): the five-number form
 * against a direct dense computation of every replicate (the restricted
 * regression, the perturbed data partialled or not, OLS, cluster-robust
 * V), enumeration, p-values, determinism, and test inversion. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#undef NDEBUG
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "hdfe/hdfe_wild.h"

#define CHECK(cond)                                                                            \
    do                                                                                         \
    {                                                                                          \
        if (!(cond))                                                                           \
        {                                                                                      \
            fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                    \
            exit(1);                                                                           \
        }                                                                                      \
    } while (0)

#define NROW 60
#define KX 3
#define NREP 40
#define NLEV_MAX 12

static uint64_t rng_state = 88172645463325252ull;

static double unif(void)
{
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 7;
    rng_state ^= rng_state << 17;
    return ((double)(rng_state >> 11) + 0.5) / 9007199254740992.0;
}

static double gauss(void)
{
    double u1 = unif(), u2 = unif();
    return sqrt(-2 * log(u1)) * cos(6.283185307179586 * u2);
}

/* Inverse of a small symmetric positive definite matrix (Gauss-Jordan) */
static void invert(int n, const double *M, double *inv)
{
    double a[KX * 2 * KX];
    for (int r = 0; r < n; r++)
        for (int c = 0; c < 2 * n; c++)
            a[r * 2 * n + c] = c < n ? M[r * n + c] : (double)(c - n == r);
    for (int p = 0; p < n; p++)
    {
        double piv = a[p * 2 * n + p];
        CHECK(fabs(piv) > 1e-12);
        for (int c = 0; c < 2 * n; c++)
            a[p * 2 * n + c] /= piv;
        for (int r = 0; r < n; r++)
        {
            if (r == p)
                continue;
            double f = a[r * 2 * n + p];
            for (int c = 0; c < 2 * n; c++)
                a[r * 2 * n + c] -= f * a[p * 2 * n + c];
        }
    }
    for (int r = 0; r < n; r++)
        for (int c = 0; c < n; c++)
            inv[r * n + c] = a[r * 2 * n + n + c];
}

typedef struct
{
    double X[KX * NROW]; /* partialled, column-major */
    double y[NROW];
    double w[NROW];
    int fe[NROW];
    int vce[NROW], boot[NROW];
    int G, C;
    double A[KX * KX], beta[KX], u[NROW];
} toy;

/* Weighted demeaning within the fixed effect, in place */
static void partial(const toy *t, double *col)
{
    double sw[NLEV_MAX] = {0}, sx[NLEV_MAX] = {0};
    for (int i = 0; i < NROW; i++)
    {
        sw[t->fe[i]] += t->w[i];
        sx[t->fe[i]] += t->w[i] * col[i];
    }
    for (int i = 0; i < NROW; i++)
        col[i] -= sx[t->fe[i]] / sw[t->fe[i]];
}

static ST_retcode project_cb(void *ctx, ST_double *cols, ST_int ncols)
{
    for (ST_int c = 0; c < ncols; c++)
        partial((const toy *)ctx, cols + (size_t)c * NROW);
    return 0;
}

/* Weighted OLS of y on the columns of X listed in use (n of them) */
static void ols(const toy *t, const double *y, const int *use, int n, double *coef)
{
    double M[KX * KX], inv[KX * KX], r[KX];
    for (int a = 0; a < n; a++)
    {
        r[a] = 0;
        for (int i = 0; i < NROW; i++)
            r[a] += t->w[i] * t->X[use[a] * NROW + i] * y[i];
        for (int b = 0; b < n; b++)
        {
            M[a * n + b] = 0;
            for (int i = 0; i < NROW; i++)
                M[a * n + b] += t->w[i] * t->X[use[a] * NROW + i] * t->X[use[b] * NROW + i];
        }
    }
    invert(n, M, inv);
    for (int a = 0; a < n; a++)
    {
        coef[a] = 0;
        for (int b = 0; b < n; b++)
            coef[a] += inv[a * n + b] * r[b];
    }
}

/* Cluster-robust variance of coefficient k from residuals e (no factors);
 * vce NULL: each row its own cluster */
static double vkk(const toy *t, const int *vce, int G, const double *e, int k)
{
    static double s[NROW][KX];
    memset(s, 0, sizeof(s));
    for (int i = 0; i < NROW; i++)
        for (int l = 0; l < KX; l++)
            s[vce ? vce[i] : i][l] += t->w[i] * t->X[l * NROW + i] * e[i];
    double v = 0;
    for (int g = 0; g < (vce ? G : NROW); g++)
    {
        double ak = 0;
        for (int l = 0; l < KX; l++)
            ak += t->A[l * KX + k] * s[g][l];
        v += ak * ak;
    }
    return v;
}

/* The toy model: an effect nested in the six clusters, or crossing them */
static void make_toy(toy *t, int crossed, int coarse_boot)
{
    memset(t, 0, sizeof(*t));
    t->G = 6;
    for (int i = 0; i < NROW; i++)
    {
        t->fe[i] = crossed ? i % 5 : i % 12;
        t->vce[i] = crossed ? i / 10 : t->fe[i] / 2;
        t->boot[i] = coarse_boot ? t->vce[i] / 2 : t->vce[i];
        t->w[i] = 0.5 + unif();
    }
    t->C = coarse_boot ? 3 : 6;
    double raw[KX][NROW];
    for (int i = 0; i < NROW; i++)
    {
        raw[0][i] = gauss() + 0.3 * t->fe[i];
        raw[1][i] = gauss() + 0.2 * t->vce[i];
        raw[2][i] = 0.5 * raw[0][i] + gauss();
        t->y[i] = 0.4 * raw[0][i] - 0.2 * raw[1][i] + 0.1 * t->fe[i] +
                  gauss() * (1 + t->vce[i] % 3);
    }
    for (int l = 0; l < KX; l++)
    {
        memcpy(t->X + l * NROW, raw[l], sizeof(raw[l]));
        partial(t, t->X + l * NROW);
    }
    partial(t, t->y);
    double M[KX * KX];
    for (int a = 0; a < KX; a++)
        for (int b = 0; b < KX; b++)
        {
            M[a * KX + b] = 0;
            for (int i = 0; i < NROW; i++)
                M[a * KX + b] += t->w[i] * t->X[a * NROW + i] * t->X[b * NROW + i];
        }
    invert(KX, M, t->A);
    const int all[KX] = {0, 1, 2};
    ols(t, t->y, all, KX, t->beta);
    for (int i = 0; i < NROW; i++)
    {
        t->u[i] = t->y[i];
        for (int l = 0; l < KX; l++)
            t->u[i] -= t->X[l * NROW + i] * t->beta[l];
    }
}

/* The replicate statistic computed directly */
static double direct_tstar(const toy *t, const int *vce, int G, const int *boot, int k,
                           double b0, const double *v, int projected, int wcr)
{
    double bt[KX], ut[NROW], e[NROW], ys[NROW], bs[KX], us[NROW];
    const int all[KX] = {0, 1, 2};
    if (wcr)
    {
        int other[KX - 1], n = 0;
        double yr[NROW], g[KX];
        for (int l = 0; l < KX; l++)
            if (l != k)
                other[n++] = l;
        for (int i = 0; i < NROW; i++)
            yr[i] = t->y[i] - t->X[k * NROW + i] * b0;
        ols(t, yr, other, n, g);
        for (int l = 0, a = 0; l < KX; l++)
            bt[l] = l == k ? b0 : g[a++];
        for (int i = 0; i < NROW; i++)
        {
            ut[i] = t->y[i];
            for (int l = 0; l < KX; l++)
                ut[i] -= t->X[l * NROW + i] * bt[l];
        }
    }
    else
    {
        memcpy(bt, t->beta, sizeof(bt));
        memcpy(ut, t->u, sizeof(ut));
    }
    for (int i = 0; i < NROW; i++)
        e[i] = ut[i] * v[boot ? boot[i] : i];
    if (projected)
        partial(t, e);
    for (int i = 0; i < NROW; i++)
    {
        ys[i] = e[i];
        for (int l = 0; l < KX; l++)
            ys[i] += t->X[l * NROW + i] * bt[l];
    }
    ols(t, ys, all, KX, bs);
    for (int i = 0; i < NROW; i++)
    {
        us[i] = ys[i];
        for (int l = 0; l < KX; l++)
            us[i] -= t->X[l * NROW + i] * bs[l];
    }
    double V = vkk(t, vce, G, us, k);
    if (!(V > 0))
        return NAN;
    return (bs[k] - (wcr ? b0 : t->beta[k])) / sqrt(V);
}

/* Weights of four kinds: Rademacher, normal, Webb, Mammen */
static void draw_weights(double *v, int B, int C)
{
    static const double webb[6] = {-1.224744871391589, -1, -0.7071067811865476,
                                   0.7071067811865476, 1, 1.224744871391589};
    for (int b = 0; b < B; b++)
        for (int c = 0; c < C; c++)
        {
            double u = unif(), x;
            switch (b % 4)
            {
            case 0:
                x = u < 0.5 ? -1 : 1;
                break;
            case 1:
                x = gauss();
                break;
            case 2:
                x = webb[(int)(u * 6)];
                break;
            default:
                x = u < 0.7236067977499790 ? -0.6180339887498949 : 1.618033988749895;
            }
            v[(size_t)b * C + c] = x;
        }
}

static int close_to(double a, double b)
{
    if (isnan(a) || isnan(b))
        return isnan(a) && isnan(b);
    return fabs(a - b) <= 1e-9 * (1 + fabs(b));
}

static void setup_model(const toy *t, int robust, int projected, int wcr, const int *test,
                        int n_test, int B, hdfe_wild_model *m)
{
    hdfe_wild_input in;
    memset(&in, 0, sizeof(in));
    in.N = NROW;
    in.K = KX;
    in.X = t->X;
    in.w = t->w;
    in.resid = t->u;
    in.A = t->A;
    in.beta = t->beta;
    in.vce_id = robust ? NULL : t->vce;
    in.G = t->G;
    in.boot_id = robust ? NULL : t->boot;
    in.C = t->C;
    in.n_test = n_test;
    in.test = test;
    in.null_imposed = wcr;
    in.projected = projected;
    CHECK(hdfe_wild_setup(&in, B, m) == 0);
}

/* Every replicate, test and b0 against the direct computation */
static void check_design(int crossed, int coarse_boot, int robust)
{
    toy t;
    make_toy(&t, crossed, coarse_boot);
    const int C = robust ? NROW : t.C;
    double *v = malloc(sizeof(double) * NREP * C);
    CHECK(v);
    draw_weights(v, NREP, C);
    const int test[2] = {0, 2};
    for (int wcr = 0; wcr <= 1; wcr++)
        for (int projected = 0; projected <= 1; projected++)
        {
            hdfe_wild_model m;
            setup_model(&t, robust, projected, wcr, test, 2, NREP, &m);
            CHECK(hdfe_wild_run(&m, v, 0, NREP, 2, project_cb, &t, (size_t)1 << 20) == 0);
            for (int j = 0; j < 2; j++)
            {
                const int k = test[j];
                const double b0s[4] = {0.0, t.beta[k], t.beta[k] + 0.3, -0.7};
                const double V = vkk(&t, robust ? NULL : t.vce, t.G, t.u, k);
                for (int q = 0; q < 4; q++)
                {
                    CHECK(close_to(hdfe_wild_t(&m, j, b0s[q]), (t.beta[k] - b0s[q]) / sqrt(V)));
                    for (int b = 0; b < NREP; b++)
                    {
                        double d = direct_tstar(&t, robust ? NULL : t.vce, t.G,
                                                robust ? NULL : t.boot, k, b0s[q],
                                                v + (size_t)b * C, projected, wcr);
                        CHECK(close_to(hdfe_wild_tstar(&m, j, b, b0s[q]), d));
                    }
                }
                /* p-values: boottest's counts (the statistics equal the direct
                 * ones to rounding, checked above) */
                const double t0 = hdfe_wild_t(&m, j, 0.0);
                int lt = 0, gt = 0, absgt = 0;
                for (int b = 0; b < NREP; b++)
                {
                    const double d = hdfe_wild_tstar(&m, j, b, 0.0);
                    lt += d < t0;
                    gt += d > t0;
                    absgt += fabs(d) > fabs(t0);
                }
                ST_int F = -1;
                CHECK(hdfe_wild_pvalue(&m, j, 0.0, HDFE_WILD_SYMMETRIC, &F) ==
                      (double)absgt / NREP);
                CHECK(F == NREP);
                CHECK(hdfe_wild_pvalue(&m, j, 0.0, HDFE_WILD_EQUALTAIL, NULL) ==
                      2.0 * (lt < gt ? lt : gt) / NREP);
                CHECK(hdfe_wild_pvalue(&m, j, 0.0, HDFE_WILD_LOWER, NULL) == (double)lt / NREP);
                CHECK(hdfe_wild_pvalue(&m, j, 0.0, HDFE_WILD_UPPER, NULL) == (double)gt / NREP);
            }
            hdfe_wild_free(&m);
        }
    free(v);
}

/* Nested effects: the aggregate path is exact, so both paths agree */
static void check_nested_paths(void)
{
    toy t;
    make_toy(&t, 0, 0);
    double v[NREP * 6];
    draw_weights(v, NREP, 6);
    const int test[1] = {1};
    hdfe_wild_model a, p;
    setup_model(&t, 0, 0, 1, test, 1, NREP, &a);
    setup_model(&t, 0, 1, 1, test, 1, NREP, &p);
    CHECK(hdfe_wild_run(&a, v, 0, NREP, 1, NULL, NULL, 0) == 0);
    CHECK(hdfe_wild_run(&p, v, 0, NREP, 1, project_cb, &t, (size_t)1 << 20) == 0);
    for (int b = 0; b < NREP; b++)
        for (double b0 = -1; b0 <= 1; b0 += 0.25)
        {
            const double x = hdfe_wild_tstar(&a, 0, b, b0), y = hdfe_wild_tstar(&p, 0, b, b0);
            CHECK(fabs(x - y) < 1e-10 * (1 + fabs(x)));
        }
    /* exact ties on the projected path too, once a run has set the observed
     * statistic */
    hdfe_wild_model e;
    setup_model(&t, 0, 1, 1, test, 1, 64, &e);
    CHECK(isnan(hdfe_wild_t(&e, 0, 0.0)));
    CHECK(hdfe_wild_run(&e, NULL, 0, 64, 2, project_cb, &t, (size_t)1 << 20) == 0);
    CHECK(hdfe_wild_tstar(&e, 0, 63, 0.1) == hdfe_wild_t(&e, 0, 0.1));
    CHECK(hdfe_wild_tstar(&e, 0, 0, 0.1) == -hdfe_wild_t(&e, 0, 0.1));
    hdfe_wild_free(&e);
    hdfe_wild_free(&a);
    hdfe_wild_free(&p);
}

/* Chunks, threads and projection batches leave the results unchanged */
static void check_determinism(void)
{
    toy t;
    make_toy(&t, 1, 0);
    double v[NREP * 6];
    draw_weights(v, NREP, 6);
    const int test[2] = {0, 1};
    const size_t small = 2 * 3 * NROW * sizeof(double); /* two replicates' columns */
    for (int projected = 0; projected <= 1; projected++)
    {
        hdfe_wild_model a, b;
        setup_model(&t, 0, projected, 1, test, 2, NREP, &a);
        setup_model(&t, 0, projected, 1, test, 2, NREP, &b);
        CHECK(hdfe_wild_run(&a, v, 0, NREP, 1, project_cb, &t, (size_t)1 << 24) == 0);
        CHECK(hdfe_wild_run(&b, v, 0, 17, 4, project_cb, &t, small) == 0);
        CHECK(hdfe_wild_run(&b, v + 17 * 6, 17, 1, 3, project_cb, &t, small) == 0);
        CHECK(hdfe_wild_run(&b, v + 18 * 6, 18, NREP - 18, 8, project_cb, &t, small) == 0);
        CHECK(memcmp(a.five, b.five, sizeof(double) * 5 * 2 * NREP) == 0);
        CHECK(hdfe_wild_run(&b, v, 0, 1, 1, project_cb, &t, small) == 198); /* out of order */
        hdfe_wild_free(&a);
        hdfe_wild_free(&b);
    }
    hdfe_wild_model m;
    setup_model(&t, 0, 1, 1, test, 2, NREP, &m);
    CHECK(hdfe_wild_run(&m, v, 0, 1, 1, project_cb, &t, 3 * NROW * sizeof(double) - 1) == 909);
    CHECK(hdfe_wild_run(&m, v, 0, 1, 1, NULL, NULL, (size_t)1 << 20) == 198);
    CHECK(hdfe_wild_run(&m, v, 0, NREP + 1, 1, project_cb, &t, (size_t)1 << 20) == 198);
    CHECK(isnan(hdfe_wild_pvalue(&m, 0, 0.0, HDFE_WILD_SYMMETRIC, NULL))); /* incomplete */
    hdfe_wild_free(&m);
    hdfe_wild_free(&m); /* idempotent */

    hdfe_wild_input in;
    memset(&in, 0, sizeof(in));
    int bad_vce[NROW];
    memcpy(bad_vce, t.vce, sizeof(bad_vce));
    bad_vce[7] = 6;
    in.N = NROW;
    in.K = KX;
    in.X = t.X;
    in.resid = t.u;
    in.A = t.A;
    in.beta = t.beta;
    in.vce_id = bad_vce;
    in.G = 6;
    in.n_test = 1;
    in.test = test;
    CHECK(hdfe_wild_setup(&in, 10, &m) == 198);
    in.vce_id = t.vce;
    const int bad_test[1] = {KX};
    in.test = bad_test;
    CHECK(hdfe_wild_setup(&in, 10, &m) == 198);
}

/* boottest's count_binary(N, -1, 1), row-major N x 2^N */
static void count_binary(int N, double *out)
{
    const int cols = 1 << N;
    if (N == 1)
    {
        out[0] = -1;
        out[1] = 1;
        return;
    }
    double *tmp = malloc(sizeof(double) * (size_t)(N - 1) * (size_t)(cols / 2));
    CHECK(tmp);
    count_binary(N - 1, tmp);
    for (int c = 0; c < cols; c++)
        out[c] = c < cols / 2 ? -1 : 1;
    for (int r = 1; r < N; r++)
        for (int c = 0; c < cols; c++)
            out[r * cols + c] = tmp[(r - 1) * (cols / 2) + c % (cols / 2)];
    free(tmp);
}

static void check_enumeration(void)
{
    CHECK(hdfe_wild_enumerable(4, 16) == 16);
    CHECK(hdfe_wild_enumerable(4, 15) == 0);
    CHECK(hdfe_wild_enumerable(5, 999) == 32);
    CHECK(hdfe_wild_enumerable(9, 999) == 512);
    CHECK(hdfe_wild_enumerable(10, 999) == 0);
    double ref[6 * 64], vec[6];
    count_binary(6, ref);
    for (int j = 0; j < 64; j++)
    {
        hdfe_wild_enum_weights(6, (uint64_t)j, vec);
        for (int c = 0; c < 6; c++)
            CHECK(vec[c] == ref[c * 64 + j]);
    }

    /* The engine's enumeration equals the same vectors passed in; the
     * all-ones vector (the last) reproduces the observed statistic */
    toy t;
    make_toy(&t, 0, 0);
    const int test[1] = {0};
    double v[64 * 6];
    for (int j = 0; j < 64; j++)
        hdfe_wild_enum_weights(6, (uint64_t)j, v + j * 6);
    hdfe_wild_model a, b;
    setup_model(&t, 0, 0, 1, test, 1, 64, &a);
    setup_model(&t, 0, 0, 1, test, 1, 64, &b);
    CHECK(hdfe_wild_run(&a, NULL, 0, 30, 2, NULL, NULL, 0) == 0);
    CHECK(hdfe_wild_run(&a, NULL, 30, 34, 3, NULL, NULL, 0) == 0);
    CHECK(hdfe_wild_run(&b, v, 0, 64, 1, NULL, NULL, 0) == 0);
    CHECK(memcmp(a.five, b.five, sizeof(double) * 5 * 64) == 0);
    /* v = 1 and v = -1 tie with the observed statistic exactly, so the
     * symmetric p-value never counts them (boottest's strict inequality) */
    int ties = 0;
    for (double b0 = -0.5; b0 <= 0.5; b0 += 0.125)
    {
        const double t0 = hdfe_wild_t(&a, 0, b0);
        CHECK(hdfe_wild_tstar(&a, 0, 63, b0) == t0);
        CHECK(hdfe_wild_tstar(&a, 0, 0, b0) == -t0);
        int absgt = 0;
        for (int j = 0; j < 64; j++)
        {
            absgt += fabs(hdfe_wild_tstar(&a, 0, j, b0)) > fabs(t0);
            ties += fabs(hdfe_wild_tstar(&a, 0, j, b0)) == fabs(t0);
        }
        CHECK(hdfe_wild_pvalue(&a, 0, b0, HDFE_WILD_SYMMETRIC, NULL) == absgt / 64.0);
    }
    CHECK(ties >= 2 * 9);
    /* Under WCU, v and -v (columns j and 63 - j) give opposite statistics */
    hdfe_wild_model u;
    setup_model(&t, 0, 0, 0, test, 1, 64, &u);
    CHECK(hdfe_wild_run(&u, NULL, 0, 64, 1, NULL, NULL, 0) == 0);
    for (int j = 0; j < 64; j++)
        CHECK(fabs(hdfe_wild_tstar(&u, 0, j, 0) + hdfe_wild_tstar(&u, 0, 63 - j, 0)) < 1e-12);
    /* Enumeration needs B = 2^C */
    hdfe_wild_model c;
    setup_model(&t, 0, 0, 1, test, 1, 63, &c);
    CHECK(hdfe_wild_run(&c, NULL, 0, 63, 1, NULL, NULL, 0) == 198);
    hdfe_wild_free(&a);
    hdfe_wild_free(&b);
    hdfe_wild_free(&u);
    hdfe_wild_free(&c);
}

/* Test inversion on p-functions with known confidence sets */
static double p_tent(void *ctx, double x)
{
    (void)ctx;
    double p = 1 - fabs(x - 2) / 5;
    return p > 0 ? p : 0;
}

static double p_halfline(void *ctx, double x)
{
    (void)ctx;
    return x < 0.25 ? 0.01 : 0.5;
}

static double p_two(void *ctx, double x)
{
    (void)ctx;
    return fabs(x) > 0.5 && fabs(x) < 2 ? 0.5 : 0.01;
}

static double p_none(void *ctx, double x)
{
    (void)ctx;
    (void)x;
    return 0.0;
}

static double p_engine(void *ctx, double b0)
{
    return hdfe_wild_pvalue((const hdfe_wild_model *)ctx, 0, b0, HDFE_WILD_SYMMETRIC, NULL);
}

/* Accepts everything, counting its calls (the outward search must stop at
 * 1000 scale even where center + limit - center rounds below limit) */
static double p_all(void *ctx, double x)
{
    (void)x;
    if (ctx)
        ++*(long *)ctx;
    return 0.5;
}

static void p_all_batch(void *ctx, const double *b0, const int *from, const int *to, int n,
                        double *pv)
{
    (void)from;
    (void)to;
    for (int k = 0; k < n; k++)
        pv[k] = p_all(ctx, b0[k]);
}

/* p_tent, but its evaluation fails (NaN) above 3 */
static double p_tent_fails(void *ctx, double x)
{
    return x > 3 ? NAN : p_tent(ctx, x);
}

static void p_tent_fails_batch(void *ctx, const double *b0, const int *from, const int *to, int n,
                               double *pv)
{
    (void)from;
    (void)to;
    for (int k = 0; k < n; k++)
        pv[k] = p_tent_fails(ctx, b0[k]);
}

static void check_inversion(void)
{
    hdfe_wild_ci ci;
    hdfe_wild_invert(p_tent, NULL, 2, 1, 0.05, &ci);
    CHECK(!ci.empty && !ci.disjoint && !ci.open_lo && !ci.open_hi);
    CHECK(fabs(ci.lo - (2 - 4.75)) < 2e-6 && fabs(ci.hi - (2 + 4.75)) < 2e-6);
    hdfe_wild_invert(p_halfline, NULL, 1, 1, 0.05, &ci);
    CHECK(!ci.empty && ci.open_hi && !ci.open_lo && isnan(ci.hi));
    CHECK(fabs(ci.lo - 0.25) < 2e-6);
    hdfe_wild_invert(p_two, NULL, 0, 1, 0.05, &ci);
    CHECK(ci.disjoint && !ci.open_lo && !ci.open_hi);
    CHECK(fabs(ci.lo + 2) < 2e-6 && fabs(ci.hi - 2) < 2e-6);
    hdfe_wild_invert(p_none, NULL, 0, 1, 0.05, &ci);
    CHECK(ci.empty && isnan(ci.lo) && isnan(ci.hi));
    hdfe_wild_invert(p_tent, NULL, 2, 0, 0.05, &ci);
    CHECK(ci.empty);
    CHECK(!ci.failed);

    /* An unbounded set stops at 1000 scale, also where the capped point
     * center + limit lies a rounding error short of limit from center
     * (0.3808 + 64 - 0.3808 < 64; 0.598104 + 127.8 - 0.598104 < 127.8),
     * which used to loop forever */
    const double centers[2] = {0.3808, 0.598104}, scales[2] = {0.064, 0.1278};
    for (int c = 0; c < 2; c++)
    {
        CHECK(centers[c] + 1000.0 * scales[c] - centers[c] < 1000.0 * scales[c]);
        long calls = 0;
        hdfe_wild_invert(p_all, &calls, centers[c], scales[c], 0.05, &ci);
        CHECK(ci.open_lo && ci.open_hi && isnan(ci.lo) && isnan(ci.hi) && !ci.empty);
        CHECK(calls > 0 && calls < 200);
        calls = 0;
        hdfe_wild_invert_batch(p_all_batch, &calls, centers[c], scales[c], 0.05, 16, 1e-6, &ci);
        CHECK(ci.open_lo && ci.open_hi && isnan(ci.lo) && isnan(ci.hi) && !ci.empty);
        CHECK(calls > 0 && calls < 200);
    }

    /* A failed evaluation (NaN p) is not a rejection: the set above 3 is
     * left open instead of closing at 3, and the failure is flagged */
    hdfe_wild_invert(p_tent_fails, NULL, 2, 1, 0.05, &ci);
    CHECK(ci.failed > 0 && ci.open_hi && isnan(ci.hi) && !ci.open_lo);
    CHECK(fabs(ci.lo - (2 - 4.75)) < 2e-6);
    hdfe_wild_invert_batch(p_tent_fails_batch, NULL, 2, 1, 0.05, 16, 1e-6, &ci);
    CHECK(ci.failed > 0 && ci.open_hi && isnan(ci.hi) && !ci.open_lo);
    CHECK(fabs(ci.lo - (2 - 4.75)) < 2e-6);

    /* With the engine's p: just inside each bound p > alpha, just outside not */
    toy t;
    make_toy(&t, 1, 0);
    double v[NREP * 6];
    draw_weights(v, NREP, 6);
    const int test[1] = {0};
    hdfe_wild_model m;
    setup_model(&t, 0, 1, 1, test, 1, NREP, &m);
    CHECK(hdfe_wild_run(&m, v, 0, NREP, 1, project_cb, &t, (size_t)1 << 20) == 0);
    const double se = sqrt(t.A[0]);
    hdfe_wild_invert(p_engine, &m, t.beta[0], se, 0.1, &ci);
    CHECK(!ci.empty && !ci.open_lo && !ci.open_hi);
    CHECK(ci.lo < t.beta[0] && t.beta[0] < ci.hi);
    CHECK(p_engine(&m, ci.lo + 1e-5 * se) > 0.1 && p_engine(&m, ci.lo - 1e-5 * se) <= 0.1);
    CHECK(p_engine(&m, ci.hi - 1e-5 * se) > 0.1 && p_engine(&m, ci.hi + 1e-5 * se) <= 0.1);
    hdfe_wild_free(&m);
}


/* The score bootstrap's statistic against its definition */
static double direct_score(const double *e, const int *vce, int G, const int *boot,
                           const double *sw, const double *vc, int N)
{
    double num = 0, total = 0, sg[NROW] = {0}, shg[NROW] = {0};
    for (int i = 0; i < N; i++)
    {
        const double x = vc[boot ? boot[i] : i] * e[i];
        num += x;
        sg[vce ? vce[i] : i] += x;
        shg[vce ? vce[i] : i] += sw ? sw[i] : 1;
        total += sw ? sw[i] : 1;
    }
    double den = 0;
    for (int g = 0; g < (vce ? G : N); g++)
    {
        const double d = sg[g] - shg[g] / total * num;
        den += d * d;
    }
    return num / sqrt(den);
}

static void check_score(void)
{
    double e[NROW], sw[NROW];
    int vce[NROW], boot[NROW];
    for (int i = 0; i < NROW; i++)
    {
        e[i] = gauss() + 0.3;
        sw[i] = 0.5 + unif();
        vce[i] = i / 6;      /* 10 clusters */
        boot[i] = vce[i] / 2; /* 5 coarser bootstrap clusters */
    }
    for (int design = 0; design < 3; design++)
    {
        const int *vp = design == 2 ? NULL : vce, *bp = design == 2 ? NULL : (design ? boot : vce);
        const int G = 10, C = design == 2 ? NROW : (design ? 5 : 10);
        double *v = malloc(sizeof(double) * NREP * C), t[NREP + 1];
        CHECK(v);
        draw_weights(v, NREP, C);
        hdfe_wild_score_model m;
        CHECK(hdfe_wild_score_setup(NROW, vp, G, bp, C, design == 1 ? sw : NULL, NREP, 0, &m) == 0);
        CHECK(hdfe_wild_score_weights(&m, v, 0, 15) == 0);
        CHECK(hdfe_wild_score_weights(&m, v + 15 * C, 15, NREP - 15) == 0);
        CHECK(hdfe_wild_score_t(&m, e, 3, t) == 0);
        double ones[NROW];
        for (int c = 0; c < C; c++)
            ones[c] = 1;
        CHECK(close_to(t[0], direct_score(e, vp, G, bp, design == 1 ? sw : NULL, ones, NROW)));
        int lt = 0, gt = 0, absgt = 0;
        for (int b = 0; b < NREP; b++)
        {
            CHECK(close_to(t[1 + b], direct_score(e, vp, G, bp, design == 1 ? sw : NULL,
                                                 v + (size_t)b * C, NROW)));
            lt += t[1 + b] < t[0];
            gt += t[1 + b] > t[0];
            absgt += fabs(t[1 + b]) > fabs(t[0]);
        }
        ST_int F = -1;
        CHECK(hdfe_wild_pvalue_t(t, NREP, HDFE_WILD_SYMMETRIC, &F) == (double)absgt / NREP && F == NREP);
        CHECK(hdfe_wild_pvalue_t(t, NREP, HDFE_WILD_EQUALTAIL, NULL) == 2.0 * (lt < gt ? lt : gt) / NREP);
        CHECK(hdfe_wild_pvalue_t(t, NREP, HDFE_WILD_LOWER, NULL) == (double)lt / NREP);
        CHECK(hdfe_wild_pvalue_t(t, NREP, HDFE_WILD_UPPER, NULL) == (double)gt / NREP);
        hdfe_wild_score_free(&m);
        hdfe_wild_score_free(&m);
        free(v);
    }
    /* Enumeration: the same vectors as passed in, and exact ties at v = 1 and
     * v = -1 (the last and the first) */
    double v[32 * 5], t1[33], t2[33];
    for (int j = 0; j < 32; j++)
        hdfe_wild_enum_weights(5, (uint64_t)j, v + j * 5);
    hdfe_wild_score_model a, b;
    CHECK(hdfe_wild_score_setup(NROW, vce, 10, boot, 5, NULL, 32, 1, &a) == 0);
    CHECK(hdfe_wild_score_setup(NROW, vce, 10, boot, 5, NULL, 32, 0, &b) == 0);
    CHECK(hdfe_wild_score_weights(&b, v, 0, 32) == 0);
    CHECK(hdfe_wild_score_t(&a, e, 2, t1) == 0);
    CHECK(hdfe_wild_score_t(&b, e, 1, t2) == 0);
    CHECK(memcmp(t1, t2, sizeof(t1)) == 0);
    CHECK(t1[32] == t1[0] && t1[1] == -t1[0]);
    hdfe_wild_score_free(&a);
    hdfe_wild_score_free(&b);
    /* Errors: enumeration needs B = 2^C; ids in range */
    CHECK(hdfe_wild_score_setup(NROW, vce, 10, boot, 5, NULL, 31, 1, &a) == 198);
    CHECK(hdfe_wild_score_setup(NROW, vce, 9, boot, 5, NULL, 32, 0, &a) == 198);
    /* The weights arrive in order, all of them before the statistic */
    {
        double vv[NREP * 5], tt[NREP + 1];
        draw_weights(vv, NREP, 5);
        hdfe_wild_score_model c;
        CHECK(hdfe_wild_score_setup(NROW, vce, 10, boot, 5, NULL, NREP, 0, &c) == 0);
        CHECK(hdfe_wild_score_weights(&c, vv + 5 * 5, 5, 3) == 198);
        CHECK(hdfe_wild_score_weights(&c, vv, 0, 5) == 0);
        CHECK(hdfe_wild_score_t(&c, e, 1, tt) == 198);
        CHECK(hdfe_wild_score_weights(&c, vv + 5 * 5, 5, NREP - 5) == 0);
        CHECK(hdfe_wild_score_t(&c, e, 1, tt) == 0);
        hdfe_wild_score_free(&c);
    }
}

int main(void)
{
    check_design(0, 0, 0); /* nested effect, bootstrap = vce() clusters */
    check_design(1, 0, 0); /* crossed effect */
    check_design(1, 1, 0); /* coarser bootstrap clusters */
    check_design(1, 0, 1); /* robust: every row its own cluster */
    check_nested_paths();
    check_determinism();
    check_enumeration();
    check_inversion();
    check_score();
    printf("wild_engine: all checks passed\n");
    return 0;
}
