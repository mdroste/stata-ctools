/* The clustered middle matrix of cregress (src/cregress/cregress_cluster.c),
 * without Stata, against its definition: every combination of the cluster
 * variables grouped by sorting, its score sums and their cross products in
 * long double. The designs are dense, with indicators by level, and with
 * omitted columns; the clusters are few, nested, identical, constant, alone
 * in their cells, nearly alone, or many, so that every arrangement of the
 * sums runs. Also the shared symmetric eigenproblem (ctools_sym_eigen())
 * and the positive semidefinite part of a covariance. Every result must be
 * the same, bit for bit, at one, three and eight threads, and an allocation
 * that fails gives r(920) and leaves nothing behind. */
#include "../support/newcommands_mock.h"
#include "ctools_ols.c"
#include "ctools_matrix.c"
#include "ctools_hdfe_utils.c"
#include "hdfe/hdfe_remap.c"
#include "cregress/cregress_cross.c"
#include "cregress/cregress_factor.c"
#include "cregress/cregress_cluster.c"
#ifdef _OPENMP
#include <omp.h>
#endif

static uint64_t rng = UINT64_C(0x9E3779B97F4A7C15);
static double uniform(void)
{
    rng ^= rng << 13;
    rng ^= rng >> 7;
    rng ^= rng << 17;
    return (double)(rng >> 11) / 9007199254740992.0;
}
static int below(int n) { return (int)(uniform() * n); }

static void use_threads(int n)
{
#ifdef _OPENMP
    omp_set_num_threads(n);
#else
    (void)n;
#endif
}

/* ---- the definition ---------------------------------------------------- */
static const ST_int *const *sort_ids;
static int sort_mask;
static int by_cell(const void *a, const void *b)
{
    const ST_int i = *(const ST_int *)a, j = *(const ST_int *)b;
    for (int d = 0; (1 << d) <= sort_mask; d++)
        if ((sort_mask >> d) & 1)
            if (sort_ids[d][i] != sort_ids[d][j])
                return sort_ids[d][i] < sort_ids[d][j] ? -1 : 1;
    return (i > j) - (i < j);
}
static int same_cell(ST_int i, ST_int j)
{
    for (int d = 0; (1 << d) <= sort_mask; d++)
        if (((sort_mask >> d) & 1) && sort_ids[d][i] != sort_ids[d][j])
            return 0;
    return 1;
}

/* z (N x m, row-major): the kept columns formed one by one; ref the middle
 * matrix, size the same with every term's absolute value */
static void reference(const double *z, const double *s, ST_int N, ST_int m, int Q,
                      const ST_int *const *ids, ST_int *counts, double *ref, double *size)
{
    ST_int *ord = malloc((size_t)N * sizeof(*ord));
    long double *u = malloc((size_t)m * sizeof(*u)), *M = calloc((size_t)m * m, sizeof(*M));
    long double *A = calloc((size_t)m * m, sizeof(*A)), *part = malloc((size_t)m * m * sizeof(*part));
    assert(ord && u && M && A && part);
    counts[0] = 0;
    for (int mask = 1; mask < (1 << Q); mask++)
    {
        sort_ids = ids;
        sort_mask = mask;
        for (ST_int i = 0; i < N; i++)
            ord[i] = i;
        qsort(ord, (size_t)N, sizeof(*ord), by_cell);
        memset(part, 0, (size_t)m * m * sizeof(*part));
        ST_int groups = 0;
        for (ST_int lo = 0; lo < N; groups++)
        {
            ST_int hi = lo;
            for (ST_int j = 0; j < m; j++)
                u[j] = 0;
            for (; hi < N && same_cell(ord[lo], ord[hi]); hi++)
                for (ST_int j = 0; j < m; j++)
                    u[j] += (long double)s[ord[hi]] * z[(size_t)ord[hi] * m + j];
            for (ST_int j = 0; j < m; j++)
                for (ST_int k = 0; k < m; k++)
                    part[(size_t)j * m + k] += u[j] * u[k];
            lo = hi;
        }
        counts[mask] = groups;
        int odd = 0;
        for (int d = 0; d < Q; d++)
            odd ^= (mask >> d) & 1;
        const long double f = groups > 1 ? (long double)groups / (groups - 1) : 0;
        for (size_t e = 0; e < (size_t)m * m; e++)
        {
            M[e] += (odd ? f : -f) * part[e];
            A[e] += f * fabsl(part[e]);
        }
    }
    for (ST_int j = 0; j < m; j++)
        for (ST_int k = 0; k < m; k++)
        {
            ref[(size_t)j * m + k] = (double)M[(size_t)j * m + k];
            size[(size_t)j * m + k] = (double)sqrtl(A[(size_t)j * m + j] * A[(size_t)k * m + k]);
        }
    free(ord);
    free(u);
    free(M);
    free(A);
    free(part);
}

/* ---- designs ----------------------------------------------------------- */
/* pattern of the cluster variables */
enum
{
    FEW,       /* few groups each */
    NESTED,    /* the first nested in the second, and so on */
    SAME,      /* the same groups under other numbers */
    ONE,       /* the last variable constant */
    PANEL,     /* unit by period, every row alone in its cell */
    NEARLY,    /* the same with some cells of several rows */
    MANY,      /* two rows per group on average */
    HUGE_CELLS /* too many possible cells for a bit each */
};
static const char *const pattern_name[] = {"few",    "nested", "same", "one",
                                           "panel",  "nearly", "many", "huge"};

static int only_constant; /* no regressors */
static void check(ST_int N, int pattern, int Q, int structured, int with_const, int centered)
{
    enum { K = 12, L1 = 7, L2 = 40 };
    /* model columns: y, three dense ones, then (structured) indicators of
     * levels of two factors; columns 2 and 6 are omitted */
    double *data[K], *dense[K], level[K], mean[K];
    const double *cols[K];
    for (int k = 0; k < K; k++)
    {
        data[k] = malloc((size_t)N * sizeof(double));
        assert(data[k]);
        level[k] = -1;
        cols[k] = data[k];
        mean[k] = 0;
    }
    for (ST_int i = 0; i < N; i++)
    {
        for (int k = 0; k < K; k++)
            data[k][i] = 2 * uniform() - 1;
        if (structured)
        {
            data[4][i] = below(L1);
            data[5][i] = below(L2);
        }
    }
    if (structured)
        for (int k = 4; k < K; k++)
        {
            cols[k] = data[k % 2 ? 5 : 4];
            level[k] = k % 2 ? 3 * (k - 4) : (k - 4) / 2 + 1;
            if (centered)
            {
                for (ST_int i = 0; i < N; i++)
                    mean[k] += cols[k][i] == level[k];
                mean[k] /= N;
            }
        }
    creg_layout lay;
    int nd = 0;
    if (structured)
        assert(creg_layout_init(&lay, cols, level, K, N, 3) == 1);
    else
        assert(creg_layout_dense(&lay, K) == 0);
    for (int k = 0; k < K; k++)
        if (level[k] < 0)
            dense[nd++] = data[k];
    ST_int keep[K], Kk = 0;
    for (ST_int k = 1; k < K && !only_constant; k++)
        if (k != 2 && k != 6)
            keep[Kk++] = k;
    const ST_int m = Kk + with_const;
    double *s = malloc((size_t)N * sizeof(double)), *z = malloc((size_t)N * m * sizeof(double));
    assert(s && z);
    for (ST_int i = 0; i < N; i++)
    {
        s[i] = 2 * uniform() - 1;
        for (ST_int j = 0; j < Kk; j++)
        {
            const ST_int k = keep[j];
            z[(size_t)i * m + j] = level[k] < 0 ? data[k][i] : (cols[k][i] == level[k]) - mean[k];
        }
        if (with_const)
            z[(size_t)i * m + Kk] = 1;
    }
    /* the clusters */
    ST_int *ids[4], G[4];
    double *raw = malloc((size_t)N * sizeof(double));
    assert(raw);
    for (int d = 0; d < Q; d++)
    {
        ids[d] = malloc((size_t)N * sizeof(ST_int));
        assert(ids[d]);
        const int units = N / 50 + 2;
        for (ST_int i = 0; i < N; i++)
        {
            int v = 0;
            const int first = d ? (int)ids[0][i] : 0;
            switch (pattern)
            {
            case FEW:
                v = below(5 + 3 * d);
                break;
            case NESTED:
                v = d ? first % (40 / d) : below(N / 9 + 5);
                break;
            case SAME:
                v = d ? 1000 - first : below(30);
                break;
            case ONE:
                v = d == Q - 1 ? 7 : below(N / 6 + 4);
                break;
            case PANEL:
                v = d == 0 ? i % units : (d == 1 ? i / units : below(3));
                break;
            case NEARLY:
                v = d == 0 ? i % units : (d == 1 ? i / units / (i % 7 == 0 ? 2 : 1) : below(3));
                break;
            case MANY:
                v = below(N / 2 + 1);
                break;
            default:
                v = below(N / 3 + 2) * 5;
            }
            raw[i] = v;
        }
        assert(creg_level_ids(raw, N, ids[d], &G[d]) == 0);
    }
    free(raw);
    const creg_scores scores = {&lay, (const double *const *)dense, N, keep, Kk,
                                structured && centered ? mean : NULL, s, with_const};
    double *M = malloc((size_t)m * m * sizeof(double)), *M1 = malloc((size_t)m * m * sizeof(double));
    double *ref = malloc((size_t)m * m * sizeof(double)), *size = malloc((size_t)m * m * sizeof(double));
    ST_int counts[16], want[16];
    assert(M && M1 && ref && size);
    reference(z, s, N, m, Q, (const ST_int *const *)ids, want, ref, size);
    static const int team[] = {1, 3, 8};
    for (int t = 0; t < 3; t++)
    {
        use_threads(team[t]);
        assert(creg_cluster_meat(&scores, Q, (const ST_int *const *)ids, G, counts, M) == 0);
        for (int c = 0; c < 1 << Q; c++)
            if (counts[c] != want[c])
            {
                fprintf(stderr, "%s N=%d Q=%d: combination %d has %d groups, not %d\n",
                        pattern_name[pattern], (int)N, Q, c, (int)counts[c], (int)want[c]);
                abort();
            }
        for (ST_int e = 0; e < m * m; e++)
            if (!(fabs(M[e] - ref[e]) <= 1e-12 * size[e]))
            {
                fprintf(stderr, "%s N=%d Q=%d structured=%d const=%d centered=%d: M[%d,%d] %.17g, not %.17g\n",
                        pattern_name[pattern], (int)N, Q, structured, with_const, centered,
                        (int)(e / m), (int)(e % m), M[e], ref[e]);
                abort();
            }
        if (t == 0)
            memcpy(M1, M, (size_t)m * m * sizeof(double));
        else
            assert(memcmp(M1, M, (size_t)m * m * sizeof(double)) == 0);
    }
    use_threads(1);
    /* every allocation failing in turn: r(920) and nothing left behind (the
     * larger samples once per pattern, dense and with indicators) */
    for (int refuse = 1; (N < 1000 && Q < 4) || (N == 9001 && Q == 2 && with_const && centered); refuse++)
    {
        const int before = live;
        use_threads(1 + 2 * (refuse % 2));
        allocations = 0;
        fail_alloc = refuse;
        const ST_retcode rc = creg_cluster_meat(&scores, Q, (const ST_int *const *)ids, G, counts, M);
        const int reached = allocations >= refuse;
        fail_alloc = 0;
        assert(live == before);
        if (!reached)
        {
            assert(rc == 0 && memcmp(M1, M, (size_t)m * m * sizeof(double)) == 0);
            break;
        }
        assert(rc == 920);
    }
    use_threads(1);
    for (int k = 0; k < K; k++)
        free(data[k]);
    for (int d = 0; d < Q; d++)
        free(ids[d]);
    creg_layout_free(&lay);
    free(s);
    free(z);
    free(M);
    free(M1);
    free(ref);
    free(size);
}

/* ---- eigenvalues and the positive semidefinite part -------------------- */
static void eigen_case(int n, int kind)
{
    double *A = calloc((size_t)n * n, sizeof(double)), *U = malloc((size_t)n * n * sizeof(double));
    double *U1 = malloc((size_t)n * n * sizeof(double)), *l = malloc((size_t)n * sizeof(double));
    double *l1 = malloc((size_t)n * sizeof(double)), *P = malloc((size_t)n * n * sizeof(double));
    double *P1 = malloc((size_t)n * n * sizeof(double));
    assert(A && U && U1 && l && l1 && P && P1);
    double norm = 0;
    for (int i = 0; i < n; i++)
        for (int j = i; j < n; j++)
        {
            double v = 0;
            if (kind == 0) /* indefinite */
                v = 2 * uniform() - 1;
            else if (kind == 1) /* rank one */
                v = (i + 1.0) * (j + 1.0) / n;
            else if (kind == 2) /* diagonal, with repeated values */
                v = i == j ? i % 3 - 1 : 0;
            else if (kind == 3) /* badly scaled and positive definite */
                v = (i == j ? 2.0 : 1.0 / (1 + i + j)) * pow(10, -(i % 5)) * pow(10, -(j % 5));
            A[i * n + j] = A[j * n + i] = v;
            norm += v * v * (i == j ? 1 : 2);
        }
    norm = sqrt(norm);
    const double tol = 1e-14 * (n + 10) * norm + 1e-300;
    ST_int rank1 = 0;
    for (int t = 0; t < 3; t++)
    {
        use_threads(t == 0 ? 1 : 1 + 3 * t);
        assert(ctools_sym_eigen(A, n, l, U) == 0);
        memcpy(P, A, (size_t)n * n * sizeof(double));
        ST_int rank, positive;
        int clipped;
        assert(creg_cluster_psd(P, n, &rank, &positive, &clipped) == 0);
        if (t == 0)
        {
            memcpy(U1, U, (size_t)n * n * sizeof(double));
            memcpy(l1, l, (size_t)n * sizeof(double));
            memcpy(P1, P, (size_t)n * n * sizeof(double));
            rank1 = rank;
            int above = 0, below_zero = 0;
            for (int e = 0; e < n; e++)
            {
                above += l[e] > 1e-12;
                below_zero |= l[e] < -1e-12;
            }
            /* a singular matrix has its own rank, whatever the rounding of
             * its zero eigenvalues */
            if (kind == 1)
                above = 1, below_zero = 0;
            assert(rank == above && clipped == below_zero);
            /* the units decide the bound of 1e-12, not what is singular */
            if (kind != 2 && kind != 4)
            {
                ST_int small_rank, small_positive;
                for (int i = 0; i < n * n; i++)
                    P[i] = ldexp(A[i], -60);
                assert(creg_cluster_psd(P, n, &small_rank, &small_positive, &clipped) == 0);
                assert(small_rank == 0 && small_positive == positive && !clipped && positive == above);
            }
        }
        else
        {
            assert(memcmp(U1, U, (size_t)n * n * sizeof(double)) == 0);
            assert(memcmp(l1, l, (size_t)n * sizeof(double)) == 0);
            assert(memcmp(P1, P, (size_t)n * n * sizeof(double)) == 0 && rank == rank1);
        }
    }
    use_threads(1);
    for (int refuse = 1; n < 40; refuse++)
    {
        const int before = live;
        ST_int rank, positive;
        int clipped;
        memcpy(P, A, (size_t)n * n * sizeof(double));
        allocations = 0;
        fail_alloc = refuse;
        const ST_retcode rc = creg_cluster_psd(P, n, &rank, &positive, &clipped);
        const int reached = allocations >= refuse;
        fail_alloc = 0;
        assert(live == before && rc == (reached ? 920 : 0));
        if (!reached)
            break;
    }
    memcpy(P, P1, (size_t)n * n * sizeof(double));
    for (int e = 0; e < n; e++)
        for (int f = 0; f < n; f++)
        {
            double au = 0, uu = 0;
            for (int j = 0; j < n; j++)
            {
                au += A[f * n + j] * U[e * n + j];
                uu += U[e * n + j] * U[f * n + j];
            }
            assert(fabs(au - l[e] * U[e * n + f]) <= tol);
            assert(fabs(uu - (e == f)) <= 1e-14 * (n + 10));
        }
    /* the positive part: sum of max(l, 0) u u' */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
        {
            double v = 0;
            for (int e = 0; e < n; e++)
                v += (l[e] > 0 ? l[e] : 0) * U[e * n + i] * U[e * n + j];
            assert(fabs(P[i * n + j] - v) <= 3 * tol && P[i * n + j] == P[j * n + i]);
        }
    free(A);
    free(U);
    free(U1);
    free(l);
    free(l1);
    free(P);
    free(P1);
}

int main(void)
{
    /* small samples, then ones past the thresholds of the parallel passes */
    for (int pattern = FEW; pattern <= HUGE_CELLS; pattern++)
        for (int Q = 1; Q <= 4; Q++)
            for (int d = 0; d < 6; d++)
            {
                const int structured = d >= 2, with_const = d != 1 && d != 4, centered = d != 5;
                check(37 + 100 * d, pattern, Q, structured, with_const, centered);
                if (Q <= 3)
                    check(9001, pattern, Q, structured, with_const, centered);
            }
    only_constant = 1;
    for (int pattern = FEW; pattern <= HUGE_CELLS; pattern++)
        for (int Q = 1; Q <= 3; Q++)
            check(9001, pattern, Q, Q == 3, 1, 1);
    only_constant = 0;
    for (int pattern = FEW; pattern <= HUGE_CELLS; pattern++)
        for (int structured = 0; structured < 2; structured++)
            check(210000, pattern, 2, structured, 1, 1);
    static const int order[] = {1, 2, 3, 4, 9, 33, 130, 300};
    for (size_t o = 0; o < sizeof(order) / sizeof(*order); o++)
        for (int kind = 0; kind < 5; kind++)
            eigen_case(order[o], kind);
    double bad[4] = {1, NAN, NAN, 1}, l[2], U[4];
    assert(ctools_sym_eigen(bad, 2, l, U) != 0);
    puts("cregress cluster: ok");
    return 0;
}
