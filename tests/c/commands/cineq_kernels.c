/* cineq's plugin-free kernels: the statistic parser, the sort, the
 * statistics of a segment against brute-force definitions (Gini, S-Gini,
 * GE, Atkinson, percentiles, Lorenz ordinates, sumdist's quantile groups),
 * the decomposition by source (its identities and its independence of the
 * order of tied incomes), the bootstrap (S-Gini(2) replicates equal the
 * Gini's), and results that do not depend on the number of threads. */
#undef NDEBUG
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "cineq/cineq_parse.c"
#include "cineq/cineq_sort.c"
#include "cineq/cineq_stats.c"
#include "cineq/cineq_decomp.c"
#include "cineq/cineq_sources.c"
#include "cineq/cineq_boot.c"

#define MV 8.98846567431158e307

static uint64_t rng = 0x9e3779b97f4a7c15ull;
static double unif(void)
{
    rng ^= rng << 13;
    rng ^= rng >> 7;
    rng ^= rng << 17;
    return (double)(rng >> 11) * 0x1.0p-53;
}

static int near(double a, double b, double tol)
{
    if (a == b)
        return 1;
    return fabs(a - b) <= tol * fmax(fabs(b), 1e-300);
}

static int cmp_double(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* ---------------------------------------------------------------------------
   Parser
   --------------------------------------------------------------------------- */
static void test_parse(void)
{
    ci_column *cols = NULL;
    size_t K = 0, nshown = 0;
    char bad[64];
    const char *why = NULL;
    int rc = ci_parse_columns("gini sgini2 sgini1.5 sgini(3) qsh(3/10) q(1/4) qrel(2/5) qcush(5/5) qgl(1/2)",
                              "sgini3 gini", &cols, &K, &nshown, bad, sizeof(bad), &why);
    assert(rc == 0 && nshown == 9 && K == 9); /* the hidden ones are aliases */
    static const char *names[] = {"gini", "sgini2", "sgini1_5", "sgini3", "sh3", "q1", "qrel2", "cush5", "gl1"};
    static const ci_kind kinds[] = {CI_GINI, CI_SGINI, CI_SGINI, CI_SGINI, CI_QSH, CI_QCUT, CI_QREL, CI_QCUSH, CI_QGL};
    for (size_t j = 0; j < K; j++)
    {
        assert(!strcmp(cols[j].name, names[j]));
        assert(cols[j].stat.kind == kinds[j]);
    }
    assert(cols[4].stat.a == 3 && cols[4].stat.b == 10);
    free(cols);
    static const char *badtok[] = {"sgini0", "sgini(-1)", "sgini101", "q(4/4)", "qsh(0/5)", "qsh(6/5)",
                                   "qsh(1/1)", "qsh(1.5/4)", "qsh(1/101)", "qrel(3)", "sginix"};
    for (size_t k = 0; k < sizeof(badtok) / sizeof(badtok[0]); k++)
    {
        rc = ci_parse_columns(badtok[k], "", &cols, &K, &nshown, bad, sizeof(bad), &why);
        if (rc != 198)
            fprintf(stderr, "token %s accepted\n", badtok[k]);
        assert(rc == 198);
    }
}

/* ---------------------------------------------------------------------------
   Statistics of a segment
   --------------------------------------------------------------------------- */
static double brute_gini(const double *x, const double *w, size_t n)
{
    /* sum_i sum_j w_i w_j |x_i - x_j| / (2 W^2 m) */
    double W = 0, T = 0, s = 0;
    for (size_t i = 0; i < n; i++)
    {
        W += w[i];
        T += w[i] * x[i];
    }
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            s += w[i] * w[j] * fabs(x[i] - x[j]);
    return s / (2.0 * W * W * (T / W));
}

static double brute_sgini(const double *x, const double *w, size_t n, double nu)
{
    double W = 0, T = 0, C = 0, s = 0;
    for (size_t i = 0; i < n; i++)
    {
        W += w[i];
        T += w[i] * x[i];
    }
    for (size_t i = 0; i < n; i++)
    {
        double before = 1.0 - C / W;
        C += w[i];
        double after = fmax(1.0 - C / W, 0.0);
        s += (pow(before, nu) - pow(after, nu)) * x[i];
    }
    return 1.0 - s / (T / W);
}

static void make_segment(double *x, double *w, size_t n, int ties, int weighted)
{
    for (size_t i = 0; i < n; i++)
    {
        x[i] = ties ? floor(unif() * 7) + 1 : exp(2.0 * unif() - 1.0) * 10;
        w[i] = weighted ? floor(unif() * 5) + 1 : 1.0;
    }
    /* sort x with its weight */
    for (size_t i = 1; i < n; i++)
    {
        double a = x[i], b = w[i];
        size_t j = i;
        while (j > 0 && x[j - 1] > a)
        {
            x[j] = x[j - 1];
            w[j] = w[j - 1];
            j--;
        }
        x[j] = a;
        w[j] = b;
    }
}

static void test_segment(void)
{
    static const char *shown =
        "gini sgini2 sgini1.5 sgini3 sgini4.5 ge0 ge1 ge2 a1 mean p10 p50 p90 lorenz25 lorenz50";
    ci_column *cols = NULL;
    size_t K = 0, nshown = 0;
    char bad[64];
    const char *why = NULL;
    for (int q = 0; q < 2; q++)
    {
        char list[1024];
        snprintf(list, sizeof(list), "%s%s", shown,
                 q ? " qsh(1/4) qsh(2/4) qsh(3/4) qsh(4/4) qcush(2/4) qgl(4/4) q(1/4) q(3/4) qrel(2/4)" : "");
        assert(!ci_parse_columns(list, "", &cols, &K, &nshown, bad, sizeof(bad), &why));
        ci_stat *stats = malloc(K * sizeof(*stats));
        for (size_t j = 0; j < K; j++)
            stats[j] = cols[j].stat;
        ci_plan plan;
        assert(!ci_plan_build(&plan, stats, K, 0, MV));
        static const size_t sizes[] = {1, 2, 3, 17, 400, 40000};
        for (size_t k = 0; k < sizeof(sizes) / sizeof(sizes[0]); k++)
            for (int ties = 0; ties < 2; ties++)
                for (int weighted = 0; weighted < 2; weighted++)
                {
                    size_t n = sizes[k];
                    double *x = malloc(n * sizeof(double)), *w = malloc(n * sizeof(double));
                    make_segment(x, w, n, ties, weighted);
                    double *o1 = malloc(K * sizeof(double)), *o4 = malloc(K * sizeof(double));
                    ci_moments mom;
                    assert(ci_segment_stats(&plan, x, weighted ? w : NULL, n, o1, &mom, 1) == STATA_OK);
                    assert(ci_segment_stats(&plan, x, weighted ? w : NULL, n, o4, &mom, 4) == STATA_OK);
                    assert(!memcmp(o1, o4, K * sizeof(double)));
                    if (n <= 400)
                    {
                        double g = brute_gini(x, w, n);
                        assert(near(o1[0], g, 1e-12));
                        assert(near(o1[1], o1[0], 1e-12)); /* S-Gini(2) is the Gini */
                        static const double nus[] = {1.5, 3, 4.5};
                        for (int j = 0; j < 3; j++)
                        {
                            double want = brute_sgini(x, w, n, nus[j]);
                            if (!near(o1[2 + j], want, 1e-11))
                                fprintf(stderr, "S-Gini(%g) n=%zu ties=%d weighted=%d: %.17g vs %.17g\n",
                                        nus[j], n, ties, weighted, o1[2 + j], want);
                            assert(near(o1[2 + j], want, 1e-11));
                        }
                    }
                    if (q)
                    {
                        /* the groups: xtile's rule over the percentiles */
                        size_t base = 15;
                        double W = 0, T = 0;
                        for (size_t i = 0; i < n; i++)
                        {
                            W += w[i];
                            T += w[i] * x[i];
                        }
                        double cut[3];
                        for (int l = 1; l < 4; l++)
                        {
                            int at = ci_pct_find(&plan, 25.0 * l);
                            assert(at >= 0);
                            ci_stat one = {CI_PCT, 25.0 * l, 0, 0, 0};
                            ci_plan p1;
                            double v;
                            assert(!ci_plan_build(&p1, &one, 1, 0, MV));
                            assert(ci_segment_stats(&p1, x, weighted ? w : NULL, n, &v, &mom, 1) == STATA_OK);
                            cut[l - 1] = v;
                        }
                        double share[4] = {0, 0, 0, 0}, top[4] = {-1, -1, -1, -1};
                        int count[4] = {0, 0, 0, 0};
                        for (size_t i = 0; i < n; i++)
                        {
                            int g = 3;
                            for (int l = 0; l < 3; l++)
                                if (x[i] <= cut[l])
                                {
                                    g = l;
                                    break;
                                }
                            share[g] += w[i] * x[i];
                            count[g]++;
                            top[g] = x[i];
                        }
                        for (int g = 0; g < 4; g++)
                        {
                            double want = count[g] ? share[g] / T : MV;
                            assert(count[g] ? near(o1[base + g], want, 1e-12) : o1[base + g] == MV);
                        }
                        int empty12 = !count[0] || !count[1];
                        assert(empty12 ? o1[base + 4] == MV : near(o1[base + 4], (share[0] + share[1]) / T, 1e-12));
                        int anyempty = !count[0] || !count[1] || !count[2] || !count[3];
                        assert(anyempty ? o1[base + 5] == MV : near(o1[base + 5], T / W, 1e-12));
                        assert(count[0] ? o1[base + 6] == top[0] : o1[base + 6] == MV);
                        assert(count[2] ? o1[base + 7] == top[2] : o1[base + 7] == MV);
                    }
                    free(x);
                    free(w);
                    free(o1);
                    free(o4);
                }
        free(stats);
        free(cols);
    }
}

/* ---------------------------------------------------------------------------
   Sort
   --------------------------------------------------------------------------- */
static void test_sort(void)
{
    size_t N = 300000;
    size_t starts[4] = {0, 5, 100005, N};
    uint64_t *k = malloc(N * 8), *sk = malloc(N * 8);
    uint32_t *ix = malloc(N * 4), *six = malloc(N * 4);
    double *v = malloc(N * 8);
    for (size_t i = 0; i < N; i++)
    {
        v[i] = unif() < 0.1 ? -floor(unif() * 100) : floor(unif() * 1000) / 8;
        k[i] = ci_key(v[i]);
        ix[i] = (uint32_t)i;
    }
    assert(ci_sort_segments(k, ix, starts, 3, sk, six, 4) == STATA_OK);
    for (int s = 0; s < 3; s++)
    {
        double *ref = malloc((starts[s + 1] - starts[s]) * 8);
        memcpy(ref, v + starts[s], (starts[s + 1] - starts[s]) * 8);
        qsort(ref, starts[s + 1] - starts[s], 8, cmp_double);
        for (size_t i = starts[s]; i < starts[s + 1]; i++)
        {
            assert(ci_unkey(k[i]) == ref[i - starts[s]]);
            assert(v[ix[i]] == ci_unkey(k[i]));
            /* stable */
            if (i > starts[s] && k[i] == k[i - 1])
                assert(ix[i] > ix[i - 1]);
        }
        free(ref);
    }
    free(k);
    free(sk);
    free(ix);
    free(six);
    free(v);
}

/* ---------------------------------------------------------------------------
   Sources
   --------------------------------------------------------------------------- */
static void run_sources(size_t n, int ties, uint32_t *perm, double *out)
{
    /* rows 0..n-1 in the order perm gives; two groups */
    double *a = malloc(n * 8), *b = malloc(n * 8), *c = malloc(n * 8), *x = malloc(n * 8);
    double *w = malloc(n * 8);
    uint64_t save = rng;
    rng = 12345;
    for (size_t i = 0; i < n; i++)
    {
        size_t r = perm[i];
        (void)r;
    }
    double *A = malloc(n * 8), *B = malloc(n * 8), *Cc = malloc(n * 8), *Wt = malloc(n * 8);
    for (size_t i = 0; i < n; i++)
    {
        A[i] = exp(unif()) * 5;
        B[i] = unif() * 3;
        Cc[i] = unif() - 0.5;
        Wt[i] = floor(unif() * 4) + 1;
        if (ties)
        {
            double t = floor(A[i] + B[i] + Cc[i]);
            Cc[i] = t - A[i] - B[i];
        }
    }
    rng = save;
    for (size_t i = 0; i < n; i++)
    {
        size_t r = perm[i];
        a[i] = A[r];
        b[i] = B[r];
        c[i] = Cc[r];
        x[i] = A[r] + B[r] + Cc[r];
        w[i] = Wt[r];
    }
    /* the groups: rows with even and odd original index, each sorted by x */
    size_t starts[3] = {0, 0, n};
    uint32_t *idx = malloc(n * 4);
    size_t q = 0;
    for (int g = 0; g < 2; g++)
    {
        for (size_t i = 0; i < n; i++)
            if ((int)(perm[i] % 2) == g)
                idx[q++] = (uint32_t)i;
        if (g == 0)
            starts[1] = q;
    }
    uint64_t *k = malloc(n * 8), *sk = malloc(n * 8);
    uint32_t *six = malloc(n * 4);
    for (size_t p = 0; p < n; p++)
        k[p] = ci_key(x[idx[p]]);
    assert(ci_sort_segments(k, idx, starts, 2, sk, six, 2) == STATA_OK);
    double *xs = malloc(n * 8), *ws = malloc(n * 8);
    for (size_t p = 0; p < n; p++)
    {
        xs[p] = ci_unkey(k[p]);
        ws[p] = w[idx[p]];
    }
    const double *src[3] = {a, b, c};
    double nu[2] = {2.0, 3.0};
    ci_src_input in = {2, starts, xs, ws, idx, 3, src, 2, nu, MV, 3};
    assert(ci_sources_compute(&in, out) == STATA_OK);
    size_t bad = 0;
    assert(ci_sources_check(x, src, 3, n, &bad));
    free(a), free(b), free(c), free(x), free(w), free(A), free(B), free(Cc), free(Wt);
    free(idx), free(k), free(sk), free(six), free(xs), free(ws);
}

static void test_sources(void)
{
    const size_t n = 5000, ncol = CI_SRC_FIXED + 2 * CI_SRC_PERNU, rows = 2 * 4;
    uint32_t *perm = malloc(n * 4), *rev = malloc(n * 4);
    for (size_t i = 0; i < n; i++)
    {
        perm[i] = (uint32_t)i;
        rev[i] = (uint32_t)(n - 1 - i);
    }
    for (int ties = 0; ties < 2; ties++)
    {
        double *o1 = malloc(rows * ncol * 8), *o2 = malloc(rows * ncol * 8);
        run_sources(n, ties, perm, o1);
        run_sources(n, ties, rev, o2);
        /* the order of the rows (and of tied incomes) does not matter: the
           groups hold the same observations */
        for (size_t i = 0; i < rows * ncol; i++)
            assert(near(o1[i], o2[i], 1e-11));
        for (int g = 0; g < 2; g++)
        {
            const double *tot = o1 + (g * 4 + 3) * ncol;
            for (int q = 0; q < 2; q++)
            {
                size_t c0 = CI_SRC_FIXED + CI_SRC_PERNU * (size_t)q;
                double sc = 0, sr = 0, se = 0;
                for (int k = 0; k < 3; k++)
                {
                    const double *row = o1 + (g * 4 + k) * ncol;
                    sc += row[c0 + 3];
                    sr += row[c0 + 4];
                    se += row[c0 + 5];
                    /* the correlation and the concentration agree */
                    assert(near(row[c0 + 2], row[c0 + 1] / row[c0], 1e-12));
                    assert(near(row[c0 + 3], row[1] * row[c0 + 1], 1e-11));
                }
                assert(near(sc, tot[c0], 1e-12));
                assert(near(sr, 1.0, 1e-12));
                assert(fabs(se) < 1e-12);
            }
            double ssh = 0, sh = 0;
            for (int k = 0; k < 3; k++)
            {
                ssh += o1[(g * 4 + k) * ncol + 2];
                sh += o1[(g * 4 + k) * ncol + 1];
            }
            assert(near(ssh, 1.0, 1e-12) && near(sh, 1.0, 1e-12));
        }
        free(o1);
        free(o2);
    }
    free(perm);
    free(rev);
}

/* ---------------------------------------------------------------------------
   Bootstrap
   --------------------------------------------------------------------------- */
static void test_boot(void)
{
    ci_column *cols = NULL;
    size_t K = 0, nshown = 0;
    char bad[64];
    const char *why = NULL;
    assert(!ci_parse_columns("gini sgini2 sgini3 qsh(1/4) qcush(3/4) q(2/4)", "", &cols, &K, &nshown, bad,
                             sizeof(bad), &why));
    ci_stat *stats = malloc(K * sizeof(*stats));
    for (size_t j = 0; j < K; j++)
        stats[j] = cols[j].stat;
    ci_plan plan;
    assert(!ci_plan_build(&plan, stats, K, 0, MV));
    size_t n = 50000, starts[2] = {0, n};
    double *x = malloc(n * 8), *w = malloc(n * 8);
    make_segment(x, w, n, 0, 1);
    double est[16], mean0;
    ci_moments mom;
    assert(ci_segment_stats(&plan, x, w, n, est, &mom, 1) == STATA_OK);
    mean0 = mom.T / mom.W;
    double se[2][16], lb[16], ub[16], nr[16];
    for (int t = 0; t < 2; t++)
    {
        ci_boot_job job;
        memset(&job, 0, sizeof(job));
        job.plan = &plan;
        job.G = 1;
        job.starts = starts;
        job.x = x;
        job.w = w;
        job.mean0 = &mean0;
        job.estimates = est;
        job.reps = 40;
        job.seed = 99;
        job.level = 95;
        job.z = 1.959963984540054;
        job.threads = t ? 4 : 1;
        job.se = se[t];
        job.lb = lb;
        job.ub = ub;
        job.nrep = nr;
        assert(ci_boot_run(&job) == STATA_OK);
    }
    assert(!memcmp(se[0], se[1], K * sizeof(double)));
    assert(near(se[0][1], se[0][0], 1e-10)); /* S-Gini(2) replicates are the Gini's */
    for (size_t j = 0; j < K; j++)
        assert(se[0][j] > 0 && se[0][j] < MV && nr[j] == 40);
    free(x);
    free(w);
    free(stats);
    free(cols);
}


/* Evaluate exact draw counts, independently materializing their observations
   for the ordinary statistic/decomposition path. Empty categories are omitted
   from the reference, and undrawn zeros/negatives are absent from its input. */
static void check_boot_support(const double *x, size_t n, const uint32_t *cnt, int grouped)
{
    ci_column *cols = NULL;
    size_t K = 0, shown = 0;
    char bad[64];
    const char *why = NULL;
    assert(!ci_parse_columns("gini ge0 gem1 ge1 ge2 a1 a2 vlog", "", &cols, &K, &shown,
                             bad, sizeof(bad), &why));
    ci_stat stats[8];
    assert(K == 8);
    for (size_t j = 0; j < K; j++) stats[j] = cols[j].stat;
    ci_plan plan;
    assert(!ci_plan_build(&plan, stats, K, 1, MV));
    uint32_t subid[3] = {0, n == 2 ? 1 : 0, 1}, fpos[3] = {0, 1, 2};
    size_t fstart[3] = {0, n - 1, n};
    double lr[3], m0 = 0.0;
    for (size_t i = 0; i < n; i++) m0 += x[i] / (double)n;
    assert(m0 > 0.0);
    for (size_t i = 0; i < n; i++) lr[i] = log(x[i] / m0);
    ci_bgroup grp = {0};
    grp.n = n; grp.x = x; grp.m0 = m0; grp.lr = lr;
    grp.sub = grouped ? subid : NULL;
    grp.K = grouped ? 2 : 0;
    grp.fpos = fpos; grp.fstart = fstart;
    size_t nd = grouped ? ci_decomp_columns(&plan) : 0;
    ci_bsums block[1];
    double subsums[2 * (4 + CI_MAX_ALPHA)], subgini[2], actual[32], expected[32];
    assert(ci_brep_values(&plan, nd, &grp, cnt, block, 1, grouped ? subsums : NULL,
                         4 + plan.nalpha, subgini, actual, 1) == STATA_OK);
    double draw[16]; size_t count = 0;
    for (size_t i = 0; i < n; i++)
        for (uint32_t k = 0; k < cnt[i]; k++) draw[count++] = x[i];
    ci_moments total;
    assert(ci_segment_stats(&plan, draw, NULL, count, expected, &total, 1) == STATA_OK);
    if (grouped)
    {
        ci_moments moments[2]; double sub[16]; size_t active = 0;
        for (uint32_t g = 0; g < 2; g++)
        {
            count = 0;
            for (size_t i = 0; i < n; i++)
                if (subid[i] == g)
                    for (uint32_t k = 0; k < cnt[i]; k++) draw[count++] = x[i];
            if (!count) continue;
            assert(ci_segment_stats(&plan, draw, NULL, count, sub + active * K,
                                    moments + active, 1) == STATA_OK);
            active++;
        }
        ci_decomp_input in = {0};
        in.K = active; in.mom = moments; in.sub = sub; in.whole = expected; in.total = total;
        assert(ci_decomp_compute(&plan, &in, expected + K) == STATA_OK);
    }
    for (size_t j = 0; j < K + nd; j++)
    {
        if (expected[j] == MV) assert(actual[j] == MV);
        else assert(fabs(actual[j] - expected[j]) <= 1e-11 * fmax(1.0, fabs(expected[j])));
    }
    free(cols);
}

static void test_boot_support(void)
{
    const uint32_t counts[][3] = {{2, 0, 0}, {1, 1, 0}, {0, 2, 0}};
    const double zero[2] = {0, 2}, negative[2] = {-1, 3}, positive[2] = {1, 3};
    for (size_t i = 0; i < 3; i++)
    {
        check_boot_support(zero, 2, counts[i], 0);
        check_boot_support(negative, 2, counts[i], 0);
        check_boot_support(positive, 2, counts[i], 1);
    }
    const double subgroup[3] = {0, 2, 4};
    const uint32_t without_zero[3] = {0, 1, 2}, with_zero[3] = {1, 1, 1};
    check_boot_support(subgroup, 3, without_zero, 1);
    check_boot_support(subgroup, 3, with_zero, 1);
}

/* Closed forms for a two-point distribution, including tiny nonzero indices.
   These relative assertions cannot accept a rounded zero, negative GE, or an
   order-of-magnitude error hidden by an absolute tolerance. */
static void test_numerical_replications(void)
{
    ci_stat stats[]={{CI_GINI,0,0,0,0},{CI_GE,2,0,0,0},{CI_GE,0,0,0,0},
                     {CI_GE,1,0,0,0},{CI_ATK,1,0,0,0},{CI_ATK,2,0,0,0}};
    ci_plan plan;
    assert(!ci_plan_build(&plan,stats,6,0,MV));
    const double spreads[]={1e-4,1e-6,1e-9}, units[]={1e-100,1,1e100};
    const uint32_t counts[][2]={{2,0},{1,1},{0,2},{3,1},{1,3}};
    for(size_t s=0;s<3;s++)for(size_t u=0;u<3;u++) {
        double x[]={(1-spreads[s])*units[u],(1+spreads[s])*units[u]};
        double point[6], lr[2]; ci_moments mom;
        assert(!ci_segment_stats(&plan,x,NULL,2,point,&mom,1));
        const double d=(x[1]-x[0])/(x[1]+x[0]), d2=d*d;
        const double expected[]={d/2,d2/2,-.5*log1p(-d2),
            d2*(.5+d2*(1./12+d2/30)), -expm1(.5*log1p(-d2)),d2};
        for(size_t j=0;j<6;j++)assert(near(point[j],expected[j],1e-10));
        ci_bgroup grp={0}; grp.n=2;grp.x=x;grp.m0=ci_mom_mean(&mom);grp.lr=lr;
        double w[]={1,3};
        for(int weighted=0;weighted<2;weighted++) {
          grp.w=weighted?w:NULL;
          grp.m0=weighted?x[0]/4+3*(x[1]/4):ci_mom_mean(&mom);
          for(size_t i=0;i<2;i++)lr[i]=log(x[i]/grp.m0);
          for(size_t k=0;k<5;k++) {
            ci_bsums block[1]; double got[6];
            assert(!ci_brep_values(&plan,0,&grp,counts[k],block,1,NULL,0,NULL,got,1));
            const long double ca=counts[k][0], cb=counts[k][1]*(weighted?3:1);
            const long double p=ca/(ca+cb);
            const long double q=1-p, mean=p*x[0]+q*x[1];
            const long double gap=((long double)x[1]-x[0])/mean;
            assert(near(got[0],(double)(p*q*gap),1e-10));
            if(!near(got[1],(double)(.5L*p*q*gap*gap),1e-10))
                fprintf(stderr,"spread=%g unit=%g weighted=%d draw=%zu GE2=%.17g want=%.17g\n",
                    spreads[s],units[u],weighted,k,got[1],(double)(.5L*p*q*gap*gap));
            assert(near(got[1],(double)(.5L*p*q*gap*gap),1e-10));
            for(size_t j=0;j<6;j++)assert(got[j]>=0 && got[j]<MV);
            if(k==1&&!weighted)for(size_t j=0;j<6;j++)assert(near(got[j],expected[j],1e-10));
          }
        }
    }
}

static void test_finite_extreme_gini(void)
{
    ci_stat stats[]={{CI_GINI,0,0,0,0},{CI_GE,2,0,0,0},{CI_MEAN,0,0,0,0}};
    ci_plan plan; assert(!ci_plan_build(&plan,stats,3,1,MV));
    const double weights[]={1e-300,1e-160,1,1e160,1e300};
    const double units[]={1e-200,1,1e200,4e307};
    for(size_t u=0;u<4;u++)for(size_t k=0;k<5;k++) {
        double x[]={units[u],2*units[u]},w[]={weights[k],weights[k]},out[3];
        ci_moments mom;
        assert(!ci_segment_stats(&plan,x,w,2,out,&mom,1));
        if(!near(out[0],1./6,1e-12)||!near(out[1],1./18,1e-12))
            fprintf(stderr,"scale %.17g weight %.17g: G=%.17g GE2=%.17g\n",units[u],weights[k],out[0],out[1]);
        assert(near(out[0],1./6,1e-12)&&near(out[1],1./18,1e-12));
        assert(near(out[2]/units[u],1.5,1e-12));
        assert(near(ci_mom_mean(&mom)/units[u],1.5,1e-12));
        const double *src[]={x}, nu[]={2}; const size_t start[]={0,2};
        const uint32_t index[]={0,1}; double sources[18];
        ci_src_input in={.G=1,.starts=start,.xs=x,.w=w,.idx=index,.nsrc=1,
            .src=src,.nnu=1,.nu=nu,.missval=MV,.threads=1};
        assert(!ci_sources_compute(&in,sources));
        assert(near(sources[0]/units[u],1.5,1e-12));
        assert(near(sources[3],out[0],1e-12)&&near(sources[12],out[0],1e-12));
        assert(near(sources[2],1,1e-12)); /* Shorrocks share */
    }
    double negative[]={-20,-10},zero[]={0,0},out[3];
    ci_moments mom;
    assert(!ci_segment_stats(&plan,negative,NULL,2,out,&mom,1));
    assert(near(out[0],-1./6,1e-12)&&near(out[1],1./18,1e-12));
    assert(!ci_segment_stats(&plan,zero,NULL,2,out,&mom,1));
    assert(out[0]==0 && out[1]==0);
}

static void test_income_scales(void)
{
    ci_stat stats[] = {{CI_GE, 0, 0, 0, 0}, {CI_GE, -1, 0, 0, 0},
                       {CI_VLOG, 0, 0, 0, 0}};
    ci_plan plan;
    assert(!ci_plan_build(&plan, stats, 3, 0, MV));
    const double scales[] = {1e-100, 1.0, 1e100};
    for (size_t i = 0; i < 3; i++)
    {
        double x[] = {scales[i], scales[i] * 1e20}, out[3];
        ci_moments mom;
        assert(ci_segment_stats(&plan, x, NULL, 2, out, &mom, 1) == STATA_OK);
        assert(near(out[0], log(5e19) - log(1e20) / 2.0, 1e-12));
        assert(near(out[1], 1.25e19, 1e-12));
        assert(near(out[2], pow(log(1e20) / 2.0, 2), 1e-12));
    }
    const double units[] = {1e-300, 1e-8, 1.0, 1e300};
    for (size_t i = 0; i < 4; i++)
    {
        double x[] = {units[i], 2 * units[i]}, source[] = {2 * units[i], 4 * units[i]};
        const double *sources[] = {source}; size_t bad;
        assert(!ci_sources_check(x, sources, 1, 2, &bad) && bad == 0);
        sources[0] = x;
        assert(ci_sources_check(x, sources, 1, 2, &bad));
    }
    /* Cancellation among large sources must not overflow their validation. */
    double x[] = {1e300}, a[] = {8e307}, b[] = {-8e307}, c[] = {1e300};
    const double *sources[] = {a, b, c}; size_t bad;
    assert(ci_sources_check(x, sources, 3, 1, &bad));
}

/* Requesting log dispersion forces the original logarithm calculation.
   Every entropy result must be bit-identical, including both sides of the
   series boundaries and parameters whose alpha*d leaves the series range. */
static void test_series_log_elision(void)
{
    ci_stat stats[]={{CI_GE,0,0,0,0},{CI_GE,1,0,0,0},{CI_GE,2,0,0,0},
        {CI_GE,-1,0,0,0},{CI_GE,.5,0,0,0},{CI_GE,3.75,0,0,0},
        {CI_GE,100,0,0,0},{CI_GE,10000,0,0,0}};
    ci_plan fast; assert(!ci_plan_build(&fast,stats,8,0,MV));
    ci_plan logged=fast; logged.need_log=1;
    const double spreads[]={1e-9,1e-6,nextafter(1e-4,0),1e-4,nextafter(1e-4,1),.01};
    const double scales[]={1e-100,1,1e100};
    const size_t n=32769;
    double *x=malloc(n*sizeof(*x)),*w=malloc(n*sizeof(*w)); assert(x&&w);
    for(size_t s=0;s<6;s++)for(size_t u=0;u<3;u++) {
        for(size_t i=0;i<n;i++) {
            x[i]=scales[u]*(1+spreads[s]*(2*(double)i/(n-1)-1));
            w[i]=1+i%5;
        }
        for(int weighted=0;weighted<2;weighted++) {
            double a[8],b[8];
            assert(!ci_segment_stats(&fast,x,weighted?w:NULL,n,a,NULL,4));
            assert(!ci_segment_stats(&logged,x,weighted?w:NULL,n,b,NULL,4));
            assert(!memcmp(a,b,sizeof(a)));
        }
    }
    free(x);free(w);
}

#define STEP(f)                                                                                    \
    do                                                                                             \
    {                                                                                              \
        fprintf(stderr, "cineq_kernels: %s\n", #f);                                                \
        f();                                                                                       \
    } while (0)

int main(void)
{
    STEP(test_parse);
    STEP(test_sort);
    STEP(test_segment);
    STEP(test_sources);
    STEP(test_boot);
    STEP(test_boot_support);
    STEP(test_numerical_replications);
    STEP(test_finite_extreme_gini);
    STEP(test_income_scales);
    STEP(test_series_log_elision);
    puts("cineq_kernels: ok");
    return 0;
}
