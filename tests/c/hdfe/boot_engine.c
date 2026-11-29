/* Bootstrap engine tests (src/hdfe/hdfe_boot.c, the binomial sampler in
 * src/ctools_rng.h). */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#undef NDEBUG
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ctools_rng.h"
#include "hdfe/hdfe_boot.h"

#define CHECK(cond)                                                                            \
    do                                                                                         \
    {                                                                                          \
        if (!(cond))                                                                           \
        {                                                                                      \
            fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                    \
            exit(1);                                                                           \
        }                                                                                      \
    } while (0)

/* Generated with StataNow 19: set seed; the 2U uniforms bsample takes (draws,
 * then tie-breaks) from Mata's runiform(); then, after the same seed,
 * bsample, weight() and each unit's weight in bsample's unit order. Designs:
 * 13 observations; 13 observations in strata of 7 and 6; 6 clusters;
 * 7 clusters in strata of 4 and 3 (seeds 101, 202, 303, 404). */
static const double obs_u[] = {.061053244277654239,.032920169748520522,.63396126686271803,.52764955969457394,.018586553417547891,.022901864477512413,.84096607935979784,.32294726756864212,.037794883659786671,.016016725797258213,.17792536653141589,.17379473030012116,.051987988885491165,.099095640166035781,.35795708085949352,.18151687900760949,.93275291209140032,.05825301767940172,.57034812327556994,.95133266780128156,.58093136765799069,.72909883608844039,.81399382351418892,.98744512558341879,.70432907848358528,.24459987474433154};
static const int obs_m[] = {0,0,1,1,0,0,1,1,0,7,2,0,0};
static const double strobs_u[] = {.85359254995840528,.62178324566980236,.73564495324344559,.97932994129175388,.78594145940650118,.8819989837873955,.65581769473577134,.25045660453630358,.80187077600096701,.66076623440643523,.061447069276230004,.37344214738153225,.18190492558333193,.76539872241096318,.47731374212440902,.22795852144324213,.65353415858105912,.43276056793602191,.78256467463261614,.40542058211817855,.80896933617745936,.29294603383915863,.40710992671213952,.66060940408087354,.91084610663446031,.096653298098169027};
static const int strobs_m[] = {3,2,0,0,0,2,0,2,1,1,1,1,0};
static const double clust_u[] = {.1710413512579626,.41931434979881088,.52574401336470367,.9610704594344962,.79451348600617455,.74974710184200644,.23280161144629175,.27494222987288308,.20467883116433228,.016575012247240228,.91911667819092047,.43423829994557128};
static const int clust_m[] = {1,1,1,1,2,0};
static const double strclust_u[] = {.48334573796315949,.30360157243852626,.58371127395577516,.64408935271340073,.61918193833083157,.03129329392997493,.16602012270601108,.64215038710828576,.25290021009782337,.9750615025814372,.93406378909587173,.94077862279841706,.66075916290133552,.29079357603664724};
static const int strclust_m[] = {2,0,2,0,1,2,0};

static void check_bsample(const double *u, const int *expected, ST_int U, ST_int S,
                          const ST_int *starts, int cluster_mode)
{
    hdfe_boot_design d = {U, S, starts, NULL, 0};
    ST_int m[16];
    CHECK(hdfe_boot_design_check(&d) == 0);
    CHECK(hdfe_boot_map_bsample(&d, u, u + U, cluster_mode, m) == 0);
    for (ST_int i = 0; i < U; i++)
        CHECK(m[i] == expected[i]);
}

static void test_bsample_mapping(void)
{
    static const ST_int strobs_starts[] = {0, 7, 13};
    static const ST_int strclust_starts[] = {0, 4, 7};
    check_bsample(obs_u, obs_m, 13, 1, NULL, 0);
    check_bsample(strobs_u, strobs_m, 13, 2, strobs_starts, 0);
    check_bsample(clust_u, clust_m, 6, 1, NULL, 1);
    check_bsample(strclust_u, strclust_m, 7, 2, strclust_starts, 1);
    /* uniforms must lie in [0, 1) */
    hdfe_boot_design d = {2, 1, NULL, NULL, 0};
    double bad[4] = {0.5, 1.0, 0.1, 0.2};
    ST_int m[2];
    CHECK(hdfe_boot_map_bsample(&d, bad, bad + 2, 0, m) == 198);
}

static void test_design_check(void)
{
    static const ST_int empty[] = {0, 3, 3};
    static const ST_int wrong_end[] = {0, 2, 4};
    hdfe_boot_design d = {3, 2, empty, NULL, 0};
    CHECK(hdfe_boot_design_check(&d) == 2001);
    d.stratum_start = wrong_end;
    CHECK(hdfe_boot_design_check(&d) == 198);
    double freq[3] = {1, 2.5, 0};
    hdfe_boot_design f = {3, 1, NULL, freq, 0};
    CHECK(hdfe_boot_design_check(&f) == 198); /* not an integer */
    freq[1] = 2;
    CHECK(hdfe_boot_design_check(&f) == 0);
    /* Frequency totals above INT_MAX are valid (draws(fast) draws them);
     * draws(stata) cannot (draw_units -1), and a unit stands for at most
     * INT_MAX / 2 observations */
    double big[3] = {1e9, 1e9, 1e9};
    hdfe_boot_design b = {3, 1, NULL, big, 77};
    CHECK(hdfe_boot_design_check(&b) == 0);
    CHECK(hdfe_boot_draw_units(&b) == -1 && hdfe_boot_draw_total(&b) == 3e9);
    ST_int mb[3];
    hdfe_boot_draw_fast(&b, 0, mb);
    CHECK(mb[0] > 0 && mb[1] > 0 && mb[2] > 0 &&
          (int64_t)mb[0] + (int64_t)mb[1] + (int64_t)mb[2] == (int64_t)3000000000LL);
    big[0] = 1073741824.0;
    CHECK(hdfe_boot_design_check(&b) == 198);
}

static void test_fast_draws(void)
{
    enum { U = 50, R = 4000 };
    static const ST_int starts[] = {0, 20, 35, 50};
    hdfe_boot_design d = {U, 3, starts, NULL, 0x1234567ull};
    CHECK(hdfe_boot_design_check(&d) == 0);
    ST_int a[U], b[U], c[U];
    hdfe_boot_draw_fast(&d, 5, a);
    hdfe_boot_draw_fast(&d, 9, c);
    hdfe_boot_draw_fast(&d, 5, b);
    CHECK(memcmp(a, b, sizeof(a)) == 0); /* pure function of (seed, r) */
    CHECK(memcmp(a, c, sizeof(a)) != 0);
    double mean[U] = {0};
    for (ST_int r = 0; r < R; r++)
    {
        hdfe_boot_draw_fast(&d, r, a);
        for (ST_int s = 0; s < 3; s++)
        {
            ST_int total = 0;
            for (ST_int u = starts[s]; u < starts[s + 1]; u++)
                total += a[u];
            CHECK(total == starts[s + 1] - starts[s]);
        }
        for (ST_int u = 0; u < U; u++)
            mean[u] += a[u] / (double)R;
    }
    /* each multiplicity has mean 1 and variance (n - 1)/n */
    for (ST_int u = 0; u < U; u++)
        CHECK(fabs(mean[u] - 1.0) < 5.0 / sqrt((double)R));

    /* Frequency weights: Multinomial(F, freq / F) within strata */
    double freq[U];
    for (ST_int u = 0; u < U; u++)
        freq[u] = (double)((u * 7) % 6); /* includes zeros */
    hdfe_boot_design f = {U, 3, starts, freq, 99};
    CHECK(hdfe_boot_design_check(&f) == 0);
    double fmean[U] = {0}, F[3] = {0};
    for (ST_int s = 0; s < 3; s++)
        for (ST_int u = starts[s]; u < starts[s + 1]; u++)
            F[s] += freq[u];
    for (ST_int r = 0; r < R; r++)
    {
        hdfe_boot_draw_fast(&f, r, a);
        for (ST_int s = 0; s < 3; s++)
        {
            ST_int total = 0;
            for (ST_int u = starts[s]; u < starts[s + 1]; u++)
            {
                if (freq[u] == 0)
                    CHECK(a[u] == 0);
                total += a[u];
            }
            CHECK(total == (ST_int)F[s]);
        }
        for (ST_int u = 0; u < U; u++)
            fmean[u] += a[u] / (double)R;
    }
    for (ST_int s = 0; s < 3; s++)
    {
        for (ST_int u = starts[s]; u < starts[s + 1]; u++)
        {
            double p = freq[u] / F[s], sd = sqrt(F[s] * p * (1 - p) / R);
            CHECK(fabs(fmean[u] - freq[u]) <= 5.0 * sd + 1e-12);
        }
    }
}

static void test_binomial(void)
{
    static const struct
    {
        int64_t n;
        double p;
    } cases[] = {{5, 0.3}, {40, 0.2}, {60, 0.9}, {1000, 0.5}, {100000, 0.01},
                 {10000000, 0.3}, {200, 0.04}, {3, 0.999}};
    ctools_rng rng;
    ctools_rng_seed(&rng, 2024);
    CHECK(ctools_rng_binomial(&rng, 0, 0.5) == 0);
    CHECK(ctools_rng_binomial(&rng, 10, 0.0) == 0);
    CHECK(ctools_rng_binomial(&rng, 10, 1.0) == 10);
    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++)
    {
        const int M = 40000;
        double n = (double)cases[c].n, p = cases[c].p, s = 0, s2 = 0;
        for (int i = 0; i < M; i++)
        {
            int64_t k = ctools_rng_binomial(&rng, cases[c].n, p);
            CHECK(k >= 0 && k <= cases[c].n);
            s += (double)k;
            s2 += (double)k * (double)k;
        }
        double mean = s / M, var = (s2 - s * mean) / (M - 1), v = n * p * (1 - p);
        CHECK(fabs(mean - n * p) < 5.0 * sqrt(v / M));
        /* Exact fourth central moment of Bin(n,p) and sampling variance of
         * the unbiased sample variance. Use the same five-SE bound as the
         * mean, rather than a fixed percentage unrelated to M or p. */
        double mu4 = 3 * v * v + v * (1 - 6 * p * (1 - p));
        double var_se = sqrt((mu4 - ((double)(M - 3) / (M - 1)) * v * v) / M);
        CHECK(fabs(var - v) < 5.0 * var_se);
    }
}

/* Toy model: one row per unit; b = (weighted mean, weighted mean of
 * squares); three FE levels (level of unit u is u % 3), each the weighted
 * mean of its drawn rows; d per unit the deviation from the replicate mean
 * when the unit's level was drawn. Replicates in which unit 0 is drawn
 * zero times report a collinear status when fail_unit0 is set. */
typedef struct
{
    ST_int U;
    const double *y;
    int fail_unit0;
} toy_model;

static size_t toy_bytes(const void *m)
{
    (void)m;
    return 64;
}
static void *toy_new(const void *m)
{
    (void)m;
    return malloc(64);
}
static void toy_free(void *ws)
{
    free(ws);
}
static ST_retcode toy_fit(const void *mv, void *ws, const ST_int *mult, hdfe_boot_rep *out)
{
    const toy_model *m = mv;
    (void)ws;
    double w = 0, s = 0, s2 = 0, lw[3] = {0}, ls[3] = {0};
    for (ST_int u = 0; u < m->U; u++)
    {
        w += mult[u];
        s += mult[u] * m->y[u];
        s2 += mult[u] * m->y[u] * m->y[u];
        lw[u % 3] += mult[u];
        ls[u % 3] += mult[u] * m->y[u];
    }
    out->b[0] = s / w;
    out->b[1] = s2 / w;
    /* fe and d are NULL when the run has no fixed-effect target */
    for (int l = 0; out->fe && l < 3; l++)
        out->fe[l] = lw[l] > 0 ? ls[l] / lw[l] : NAN;
    for (ST_int u = 0; out->d && u < m->U; u++)
        out->d[u] = lw[u % 3] > 0 ? m->y[u] - out->b[0] : NAN;
    out->iterations = 1;
    if (m->fail_unit0 && mult[0] == 0)
        out->status = HDFE_BOOT_COLLINEAR;
    return 0;
}
static const hdfe_boot_model_ops toy_ops = {toy_bytes, toy_new, toy_free, toy_fit};

static int cmp_dbl(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void run_toy(const hdfe_boot_design *d, const toy_model *m, ST_int R, const ST_int *chunks,
                    ST_int threads, hdfe_boot_acc *acc)
{
    CHECK(hdfe_boot_acc_init(acc, 2, 3, m->U, R) == 0);
    ST_int first = 0;
    for (ST_int i = 0; first < R; i++)
    {
        ST_int n = chunks[i] < R - first ? chunks[i] : R - first;
        CHECK(hdfe_boot_run(d, NULL, &toy_ops, m, first, n, threads, (size_t)1 << 30, acc) == 0);
        first += n;
    }
}

static void test_engine(void)
{
    enum { U = 24, R = 300 };
    double y[U];
    for (ST_int u = 0; u < U; u++)
        y[u] = sin(1.7 * u) + 0.1 * u;
    toy_model m = {U, y, 0};
    hdfe_boot_design d = {U, 1, NULL, NULL, 77};

    /* Chunking and threads do not change anything */
    static const ST_int all[] = {R}, ones[] = {1, 1, 1, 7, 7, 1000}, sevens[] = {7, 7, 7, 7, 1000};
    hdfe_boot_acc a, b, c;
    run_toy(&d, &m, R, all, 1, &a);
    run_toy(&d, &m, R, ones, 4, &b);
    run_toy(&d, &m, R, sevens, 3, &c);
    CHECK(memcmp(a.b, b.b, sizeof(double) * 2 * R) == 0);
    CHECK(memcmp(a.b, c.b, sizeof(double) * 2 * R) == 0);
    CHECK(memcmp(a.fe_m2, c.fe_m2, sizeof(double) * 3) == 0);
    CHECK(memcmp(a.d_m2, b.d_m2, sizeof(double) * U) == 0);
    CHECK(a.iterations == R && a.status_count[HDFE_BOOT_OK] == R);

    /* Independent recomputation of every replicate and of the summary */
    double *rep = malloc(sizeof(double) * 2 * R), *x = malloc(sizeof(double) * R);
    ST_int mult[U];
    for (ST_int r = 0; r < R; r++)
    {
        hdfe_boot_draw_fast(&d, r, mult);
        double w = 0, s = 0, s2 = 0;
        for (ST_int u = 0; u < U; u++)
        {
            w += mult[u];
            s += mult[u] * y[u];
            s2 += mult[u] * y[u] * y[u];
        }
        rep[2 * r] = s / w;
        rep[2 * r + 1] = s2 / w;
        CHECK(rep[2 * r] == a.b[2 * r] && rep[2 * r + 1] == a.b[2 * r + 1]);
    }
    double bhat[2] = {0, 0};
    for (ST_int u = 0; u < U; u++)
    {
        bhat[0] += y[u] / U;
        bhat[1] += y[u] * y[u] / U;
    }
    hdfe_boot_summary s, smse;
    CHECK(hdfe_boot_summarize(&a, bhat, 0, 95, &s) == 0);
    CHECK(hdfe_boot_summarize(&a, bhat, 1, 95, &smse) == 0);
    CHECK(s.N_reps == R && s.N_misreps == 0);
    for (int j = 0; j < 2; j++)
    {
        double mean = 0;
        for (ST_int r = 0; r < R; r++)
            mean += rep[2 * r + j] / R;
        CHECK(fabs(s.b_bs[j] - mean) < 1e-14 * (1 + fabs(mean)));
        for (int k = 0; k < 2; k++)
        {
            double mk = 0, v = 0, vm = 0;
            for (ST_int r = 0; r < R; r++)
                mk += rep[2 * r + k] / R;
            for (ST_int r = 0; r < R; r++)
            {
                v += (rep[2 * r + j] - mean) * (rep[2 * r + k] - mk);
                vm += (rep[2 * r + j] - bhat[j]) * (rep[2 * r + k] - bhat[k]);
            }
            CHECK(fabs(s.V[j * 2 + k] - v / (R - 1)) < 1e-12 * fabs(v / (R - 1)));
            CHECK(fabs(smse.V[j * 2 + k] - vm / R) < 1e-12 * fabs(vm / R));
        }
        /* se is the standard deviation about the mean, also under mse */
        CHECK(fabs(s.se[j] - sqrt(s.V[j * 3])) < 1e-12 * s.se[j]);
        CHECK(smse.se[j] == s.se[j]);
        double z = hdfe_boot_invnormal(0.975);
        CHECK(fabs(s.ci_normal[j] - (bhat[j] - z * s.se[j])) < 1e-12);
        for (ST_int r = 0; r < R; r++)
            x[r] = rep[2 * r + j];
        qsort(x, R, sizeof(double), cmp_dbl);
        /* R = 300: P = 7.5 and 292.5, so x(8) and x(293) */
        CHECK(s.ci_percentile[j] == x[7] && s.ci_percentile[2 + j] == x[292]);
        ST_int below = 0;
        for (ST_int r = 0; r < R; r++)
            below += x[r] <= bhat[j];
        CHECK(fabs(s.z0[j] - hdfe_boot_invnormal((double)below / R)) < 1e-15);
    }

    /* Fixed effects: the SE over estimable replicates, from the replicates */
    double fe_se[3], d_se[U];
    hdfe_boot_fe_se(&a, fe_se, d_se);
    for (int l = 0; l < 3; l++)
    {
        double vals[R], mean = 0, ss = 0;
        int n = 0;
        for (ST_int r = 0; r < R; r++)
        {
            hdfe_boot_draw_fast(&d, r, mult);
            double lw = 0, ls = 0;
            for (ST_int u = l; u < U; u += 3)
            {
                lw += mult[u];
                ls += mult[u] * y[u];
            }
            if (lw > 0)
                vals[n++] = ls / lw;
        }
        for (int i = 0; i < n; i++)
            mean += vals[i] / n;
        for (int i = 0; i < n; i++)
            ss += (vals[i] - mean) * (vals[i] - mean);
        CHECK(a.fe_n[l] == n);
        CHECK(fabs(fe_se[l] - sqrt(ss / (n - 1))) < 1e-12 * fe_se[l]);
    }

    /* Supplied multiplicities give the same replicates */
    ST_int *supplied = malloc(sizeof(ST_int) * U * 10);
    for (ST_int r = 0; r < 10; r++)
        hdfe_boot_draw_fast(&d, r, supplied + r * U);
    hdfe_boot_acc e;
    CHECK(hdfe_boot_acc_init(&e, 2, 3, U, 10) == 0);
    CHECK(hdfe_boot_run(&d, supplied, &toy_ops, &m, 0, 10, 2, (size_t)1 << 30, &e) == 0);
    CHECK(memcmp(e.b, a.b, sizeof(double) * 20) == 0);

    /* Contract errors: out-of-order chunk, memory budget */
    CHECK(hdfe_boot_run(&d, NULL, &toy_ops, &m, 5, 1, 1, (size_t)1 << 30, &e) == 198);
    hdfe_boot_acc g;
    CHECK(hdfe_boot_acc_init(&g, 2, 3, U, 5) == 0);
    CHECK(hdfe_boot_run(&d, NULL, &toy_ops, &m, 0, 5, 1, 10, &g) == 909);
    CHECK(g.R == 0);

    /* Failed replicates are dropped whole (casewise) */
    toy_model fm = {U, y, 1};
    hdfe_boot_acc f;
    CHECK(hdfe_boot_acc_init(&f, 2, 3, U, R) == 0);
    CHECK(hdfe_boot_run(&d, NULL, &toy_ops, &fm, 0, R, 2, (size_t)1 << 30, &f) == 0);
    ST_int failed = f.status_count[HDFE_BOOT_COLLINEAR];
    CHECK(failed > 0 && failed < R);
    hdfe_boot_summary sf;
    CHECK(hdfe_boot_summarize(&f, bhat, 0, 95, &sf) == 0);
    CHECK(sf.N_misreps == failed && sf.N_reps == R - failed);
    double mean0 = 0;
    for (ST_int r = 0; r < R; r++)
    {
        hdfe_boot_draw_fast(&d, r, mult);
        if (mult[0] > 0)
            mean0 += rep[2 * r] / (R - failed);
    }
    CHECK(fabs(sf.b_bs[0] - mean0) < 1e-13);

    /* Fewer than two complete replicates */
    hdfe_boot_acc h;
    hdfe_boot_summary sh;
    CHECK(hdfe_boot_acc_init(&h, 2, 0, 0, 1) == 0);
    CHECK(hdfe_boot_run(&d, NULL, &toy_ops, &m, 0, 1, 1, (size_t)1 << 30, &h) == 0);
    CHECK(hdfe_boot_summarize(&h, bhat, 0, 95, &sh) == 2000);

    hdfe_boot_summary_free(&s);
    hdfe_boot_summary_free(&smse);
    hdfe_boot_summary_free(&sf);
    hdfe_boot_acc_free(&a);
    hdfe_boot_acc_free(&b);
    hdfe_boot_acc_free(&c);
    hdfe_boot_acc_free(&e);
    hdfe_boot_acc_free(&f);
    hdfe_boot_acc_free(&g);
    hdfe_boot_acc_free(&h);
    hdfe_boot_acc_free(&h); /* idempotent */
    free(rep);
    free(x);
    free(supplied);
}

static void test_percentiles_and_normal(void)
{
    double x[10];
    for (int i = 0; i < 10; i++)
        x[i] = i + 1;
    CHECK(hdfe_boot_pctile(x, 10, 25) == 3);    /* P = 2.5: x(3) */
    CHECK(hdfe_boot_pctile(x, 10, 50) == 5.5);  /* P = 5: (x(5) + x(6)) / 2 */
    CHECK(hdfe_boot_pctile(x, 10, 2.5) == 1);   /* P = 0.25: x(1) */
    CHECK(hdfe_boot_pctile(x, 10, 0) == 1);     /* (x(0) + x(1)) / 2, x(0) = x(1) */
    CHECK(hdfe_boot_pctile(x, 10, 100) == 10);  /* (x(10) + x(11)) / 2, x(11) = x(10) */
    CHECK(fabs(hdfe_boot_invnormal(0.975) - 1.959963984540054) < 1e-14);
    CHECK(fabs(hdfe_boot_invnormal(0.5)) < 1e-15);
    /* Above z = 3, Phi(z) is too close to 1 for the round trip to be posed */
    for (double z = -8; z <= 3; z += 0.37)
        CHECK(fabs(hdfe_boot_invnormal(hdfe_boot_normal(z)) - z) < 1e-9 * (1 + fabs(z)));
}

int main(void)
{
    test_bsample_mapping();
    test_design_check();
    test_fast_draws();
    test_binomial();
    test_engine();
    test_percentiles_and_normal();
    printf("boot_engine: all checks passed\n");
    return 0;
}
