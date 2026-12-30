/* Intersection, numeric and string cluster ids (ctools_hdfe_utils.c) and the moment
 * covariances of civ_omega_build against plain references: rows sorted by the
 * first or the second cluster variable or in no order, few and many clusters,
 * weights, several residual columns, centring, one thread and four, and every
 * allocation of a two-way fit refused in turn. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "stplugin.h"
static ST_plugin mock;
ST_plugin *_stata_ = &mock;
static int calls, fail_at, live;
/* the kernels allocate on several threads */
static int refuse(void)
{
    int now;
#pragma omp atomic capture
    now = ++calls;
    return now == fail_at;
}
static void *track(void *p)
{
    if (p)
    {
#pragma omp atomic
        live++;
    }
    return p;
}
static void *alloc(size_t n) { return refuse() ? NULL : track(malloc(n)); }
static void *zero(size_t n, size_t k) { return refuse() ? NULL : track(calloc(n, k)); }
static void release(void *p)
{
    if (p)
    {
#pragma omp atomic
        live--;
    }
    free(p);
}
#define malloc alloc
#define calloc zero
#define free release
#include "ctools_config.h"
#include "ctools_threads.c"
#include "ctools_hdfe_utils.c"
#include "ctools_matrix.c"
#include "ctools_ols.c"
#include "civreghdfe/civreghdfe_matrix.c"
#include "civreghdfe/civreghdfe_omega.c"
#undef malloc
#undef calloc
#undef free

static unsigned long long seed = 88172645463325252ull;
static double uniform(void)
{
    seed ^= seed << 13;
    seed ^= seed >> 7;
    seed ^= seed << 17;
    return (double)(seed >> 11) / 9007199254740992.0;
}
static void threads(int n)
{
#ifdef _OPENMP
    omp_set_num_threads(n);
#endif
    ctools_set_thread_max_threads(n);
}

typedef struct
{
    int a, b, i;
} ref_pair;
static int by_pair(const void *x, const void *y)
{
    const ref_pair *p = x, *q = y;
    if (p->a != q->a) return p->a < q->a ? -1 : 1;
    if (p->b != q->b) return p->b < q->b ? -1 : 1;
    return (p->i > q->i) - (p->i < q->i);
}
static void check_ids(const int *a, const int *b, int N)
{
    ref_pair *r = malloc((size_t)N * sizeof(*r));
    int *want = malloc((size_t)N * sizeof(int)), *seen = malloc((size_t)N * sizeof(int));
    int *first = malloc((size_t)N * sizeof(int)), *got = malloc((size_t)N * sizeof(int));
    int groups = 0, next = 0, n = 0;
    for (int i = 0; i < N; i++) r[i] = (ref_pair){a[i], b[i], i};
    qsort(r, (size_t)N, sizeof(*r), by_pair);
    for (int i = 0; i < N; i++)
    {
        groups += i == 0 || r[i].a != r[i - 1].a || r[i].b != r[i - 1].b;
        want[r[i].i] = groups - 1;
        seen[i] = -1;
    }
    for (int i = 0; i < N; i++)
    {
        if (seen[want[i]] < 0) seen[want[i]] = next++;
        first[i] = seen[want[i]];
    }
    for (int t = 1; t <= 4; t += 3)
    {
        threads(t);
        assert(ctools_intersect_cluster_ids_sorted(a, b, N, got, &n) == 0 && n == groups);
        assert(!memcmp(got, want, (size_t)N * sizeof(int)));
        assert(ctools_intersect_cluster_ids(a, b, N, got, &n) == 0 && n == groups);
        assert(!memcmp(got, first, (size_t)N * sizeof(int)));
    }
    free(r); free(want); free(seen); free(first); free(got);
}

static ST_boolean missing(ST_double v) { return v >= mock.missval; }
static int by_value(const void *x, const void *y)
{
    const double a = *(const double *)x, b = *(const double *)y;
    return (a > b) - (a < b);
}

/* ctools_numeric_to_cluster_ids: the rank of each value among the distinct
 * valid ones (the two zeros are one value), missing -1, by every route; a
 * refused allocation gives the same ids or -1 */
static void check_numeric(int design, int N, int ordered)
{
    double *v = malloc((size_t)N * sizeof(double)), *u = malloc((size_t)N * sizeof(double));
    int *want = malloc((size_t)N * sizeof(int)), *got = malloc((size_t)N * sizeof(int));
    int m = 0, groups = 0, n = 0;
    for (int i = 0; i < N; i++)
    {
        const double d = floor(uniform() * N / 4);
        v[i] = design == 0 ? d :                                            /* compact codes */
               design == 1 ? fmod(d * 2654435761.0, 1000000007.0) - 3e8 :   /* nine digits */
               design == 2 ? fmod(d * 1099511627.0, 4e15) :                 /* sixteen digits */
               design == 3 ? d * 1000003.0 + .5 :                           /* fractions */
               design == 4 ? (d - N / 8) / 7 * (fmod(d, 3) - 1) :           /* both signs and zeros */
               design == 5 ? ldexp(d + 1, (int)fmod(d, 1900) - 950) : 12.5; /* any size; one value */
        if (design == 6 && i % 13 == 0) v[i] = mock.missval;
    }
    if (ordered) qsort(v, (size_t)N, sizeof(double), by_value);
    for (int i = 0; i < N; i++)
        if (v[i] < mock.missval) u[m++] = v[i];
    qsort(u, (size_t)m, sizeof(double), by_value);
    for (int i = 0; i < m; i++)
        if (i == 0 || u[i] != u[i - 1]) u[groups++] = u[i];
    for (int i = 0; i < N; i++)
    {
        const double *at = v[i] < mock.missval ? bsearch(&v[i], u, (size_t)groups, sizeof(double), by_value) : NULL;
        want[i] = at ? (int)(at - u) : -1;
    }
    for (int t = 1; t <= 4; t += 3)
    {
        threads(t);
        for (int f = 0; f <= 12; f++)
        {
            calls = 0;
            fail_at = f;
            const int rc = ctools_numeric_to_cluster_ids(v, N, got, &n);
            fail_at = 0;
            assert(live == 0 && (rc == 0 || (rc == -1 && f)));
            if (!rc) assert(n == groups && !memcmp(got, want, (size_t)N * sizeof(int)));
        }
    }
    free(v); free(u); free(want); free(got);
}

/* ctools_strings_to_cluster_ids: the distinct strings numbered in strcmp()
 * order, "" -1; few and many distinct strings, in runs and in no order */
static void check_strings(int N, int distinct, int runs)
{
    char (*text)[16] = malloc((size_t)distinct * sizeof(*text)), **s = malloc((size_t)N * sizeof(*s));
    int *of = malloc((size_t)N * sizeof(int)), *ids = malloc((size_t)N * sizeof(int)), n = 0;
    int *used = calloc((size_t)distinct, sizeof(int)), next = 0;
    /* zero-padded: the numbers' order is the strings' */
    for (int d = 0; d < distinct; d++) snprintf(text[d], sizeof(text[d]), "k%08d", 3 * d);
    for (int i = 0; i < N; i++)
    {
        of[i] = runs ? (int)((long long)i * distinct / N) : (int)(uniform() * distinct);
        if (i % 101 == 0) of[i] = -1;
        s[i] = of[i] < 0 ? "" : text[of[i]];
        if (of[i] >= 0) used[of[i]] = 1;
    }
    for (int d = 0; d < distinct; d++) used[d] = used[d] ? next++ : -1;
    for (int t = 1; t <= 4; t += 3)
    {
        threads(t);
        assert(ctools_strings_to_cluster_ids(s, N, ids, &n) == 0 && n == next);
        for (int i = 0; i < N; i++) assert(ids[i] == (of[i] < 0 ? -1 : used[of[i]]));
    }
    free(text); free(s); free(of); free(ids); free(used);
}

/* sum over the groups of h h', h the group's sum of w (e (x) z) - m */
static void add_groups(const double *U, const int *id, int G, int N, int D, double sign, double *S)
{
    double *h = calloc((size_t)G * D, sizeof(double));
    for (int d = 0; d < D; d++)
        for (int i = 0; i < N; i++) h[(size_t)(id ? id[i] - 1 : i) * D + d] += U[(size_t)d * N + i];
    for (int c = 0; c < D; c++)
        for (int r = 0; r < D; r++)
        {
            double s = 0;
            for (int g = 0; g < G; g++) s += h[(size_t)g * D + r] * h[(size_t)g * D + c];
            S[c * D + r] += sign * s;
        }
    free(h);
}

static void check_moments(int N, int layout, int G1, int G2, int kind, int K, int L, int weighted, int center)
{
    const int D = K * L;
    double *E = malloc((size_t)N * K * sizeof(double)), *Z = malloc((size_t)N * L * sizeof(double));
    double *w = malloc((size_t)N * sizeof(double)), *U = malloc((size_t)N * D * sizeof(double));
    int *c1 = malloc((size_t)N * sizeof(int)), *c2 = malloc((size_t)N * sizeof(int));
    int *c12 = malloc((size_t)N * sizeof(int)), g12 = 0;
    double *want = calloc((size_t)D * D, sizeof(double)), *one = malloc((size_t)D * D * sizeof(double));
    double *got = malloc((size_t)D * D * sizeof(double));
    for (int k = 0; k < K; k++)
        for (int i = 0; i < N; i++) E[(size_t)k * N + i] = uniform() - .5;
    for (int l = 0; l < L; l++)
        for (int i = 0; i < N; i++) Z[(size_t)l * N + i] = uniform() - .4;
    for (int i = 0; i < N; i++)
    {
        const int run = (int)((long long)i * (layout == 2 ? G2 : G1) / N) + 1;
        w[i] = .5 + uniform();
        c1[i] = layout == 1 ? run : i < G1 ? i + 1 : 1 + (int)(uniform() * G1);
        c2[i] = layout == 2 ? run : i < G2 ? i + 1 : 1 + (int)(uniform() * G2);
    }
    for (int d = 0; d < D; d++)
    {
        const double *e = E + (size_t)(d / L) * N, *z = Z + (size_t)(d % L) * N;
        double m = 0;
        if (center)
        {
            for (int i = 0; i < N; i++) m += (weighted ? w[i] * w[i] : 1.0) * (e[i] * z[i]);
            m /= N;
        }
        for (int i = 0; i < N; i++)
            U[(size_t)d * N + i] = kind == CIV_OMEGA_ROBUST ? (weighted ? w[i] : 1.0) * (e[i] * z[i] - m)
                                                           : (weighted ? w[i] : 1.0) * (e[i] * z[i]) - m;
    }
    assert(ctools_intersect_cluster_ids(c1, c2, N, c12, &g12) == 0);
    for (int i = 0; i < N; i++) c12[i]++;
    if (kind == CIV_OMEGA_ROBUST) add_groups(U, NULL, N, N, D, 1, want);
    else add_groups(U, c1, G1, N, D, 1, want);
    if (kind == CIV_OMEGA_TWOWAY)
    {
        add_groups(U, c2, G2, N, D, 1, want);
        add_groups(U, c12, g12, N, D, -1, want);
    }
    double most = 0;
    for (int d = 0; d < D; d++) most = fmax(most, fabs(want[d * D + d]));
    for (int t = 1; t <= 4; t += 3)
    {
        civ_omega om;
        threads(t);
        assert(civ_omega_init(&om, kind, 0, 0, N, N, weighted ? w : NULL, weighted, c1, G1,
                              kind == CIV_OMEGA_TWOWAY ? c2 : NULL, kind == CIV_OMEGA_TWOWAY ? G2 : 0,
                              NULL) == 0);
        om.center = center;
        assert(civ_omega_build(&om, E, K, Z, L, got) == 0);
        civ_omega_free(&om);
        for (int j = 0; j < D * D; j++) assert(fabs(got[j] - want[j]) <= 1e-11 * most);
        for (int c = 0; c < D; c++)
            for (int r = 0; r < D; r++) assert(got[c * D + r] == got[r * D + c]);
        if (t == 1) memcpy(one, got, (size_t)D * D * sizeof(double));
        else assert(!memcmp(one, got, (size_t)D * D * sizeof(double)));
    }
    assert(live == 0);
    /* every allocation refused in turn: 920 or the same bits, nothing kept */
    for (int f = 1; kind != CIV_OMEGA_ROBUST && f <= 40; f++)
    {
        civ_omega om;
        calls = 0;
        fail_at = f;
        int rc = civ_omega_init(&om, kind, 0, 0, N, N, weighted ? w : NULL, weighted, c1, G1,
                                kind == CIV_OMEGA_TWOWAY ? c2 : NULL, kind == CIV_OMEGA_TWOWAY ? G2 : 0, NULL);
        if (!rc)
        {
            om.center = center;
            rc = civ_omega_build(&om, E, K, Z, L, got);
        }
        fail_at = 0;
        assert(rc == 0 || rc == 920);
        if (!rc) assert(!memcmp(one, got, (size_t)D * D * sizeof(double)));
        civ_omega_free(&om);
        assert(live == 0);
    }
    free(E); free(Z); free(w); free(U); free(c1); free(c2); free(c12); free(want); free(one); free(got);
}

int main(void)
{
    const int N = 230000;
    mock.missval = 8.98846567431158e307;
    mock.ismissing = missing;
    for (int design = 0; design < 7; design++)
        for (int ordered = 0; ordered < 2; ordered++)
        {
            check_numeric(design, 230000, ordered);
            check_numeric(design, 50, ordered);
        }
    int *a = malloc((size_t)N * sizeof(int)), *b = malloc((size_t)N * sizeof(int));
    for (int design = 0; design < 7; design++)
    {
        for (int i = 0; i < N; i++)
        {
            a[i] = design == 0 ? i / 10 : design == 1 ? (int)(uniform() * N / 10) :
                   design == 2 ? (uniform() < .6 ? 7 : (int)(uniform() * N)) : design == 3 ? 5 :
                   design == 4 ? (int)(uniform() * 2147483646.0) : design == 5 ? (int)(uniform() * 300) : N - 1 - i;
            b[i] = design == 3 ? (int)(uniform() * N) : design == 4 ? (int)(uniform() * 2147483646.0) :
                   design == 5 ? (int)(uniform() * 40) : design == 6 ? 0 : (int)(uniform() * 1200);
        }
        check_ids(a, b, N);
        check_ids(a, b, 999);
    }
    free(a);
    free(b);
    for (int runs = 0; runs < 2; runs++)
    {
        check_strings(230000, 40, runs);
        check_strings(230000, 9000, runs);
        check_strings(230000, 200000, runs);
        check_strings(900, 30, runs);
    }
    for (int layout = 0; layout < 3; layout++)
        for (int kind = CIV_OMEGA_ROBUST; kind <= CIV_OMEGA_TWOWAY; kind++)
        {
            check_moments(60000, layout, 6000, 900, kind, 1, 14, 0, 0);
            check_moments(60000, layout, 700, 40, kind, 2, 3, 1, 0);
            check_moments(60000, layout, 5, 20000, kind, 1, 1, 0, 1);
            check_moments(901, layout, 200, 150, kind, 3, 2, 1, 1);
        }
    puts("PASS: intersection ids; robust, clustered and two-way moment covariances");
    return 0;
}
