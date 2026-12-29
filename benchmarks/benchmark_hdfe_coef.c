/*
 * Fixed-effect projection: the iteration on the rows against the
 * coefficient-space solver (src/hdfe/hdfe_coef.h) on synthetic designs.
 * No Stata: the solver sources are compiled into this one program.
 *
 *   cc -O3 -fopenmp -fno-fast-math -ffp-contract=off -DSYSTEM=STUNIX \
 *      -DSD_FASTMODE -Isrc benchmarks/benchmark_hdfe_coef.c -lm
 *   (-DSYSTEM=STWIN32 and -static on Windows; APPLEMAC on macOS)
 *
 *   benchmark_hdfe_coef <design> <N> <K> <threads> <tolerance> <repeats>
 *                       <weights> <methods> [maxiter]
 *
 * design   one effect: one onefirm onefew (rows grouped by it) onecyc onernd;
 *          two: readme fy panel wy rr sparse sparse5 akmchain akmrand akmreg
 *          akmhard akmsmall school school6 tied tiedc (sparse5, school6: five
 *          and six cells to a level of the larger effect, whose pairs are
 *          counted before S is written out; tied: akmreg and a firm whose
 *          own workers each have one row at another firm that weighs
 *          BENCH_TIE, default 1e-13, of their other rows; tiedc: three such
 *          firms that share their workers); three: wfy wfyh wfyc wfym wfyx rry fgy pyg trade
 *          u3 readme3 binrows occ occr wsy wfyt wfyu wfyl wfyhl rrl
 *          (wfyx: worker, firm and year with
 *          the share of moves from BENCH_MOVE and the years from BENCH_YEARS;
 *          wfyt: wfy and a year held by workers of that year alone, with
 *          one row that weighs BENCH_TIE, default 1e-13, of the others for
 *          every fiftieth other worker; wfyu: wfy and two years that the
 *          rows of five firms share between them, BENCH_TIE, default 0,
 *          giving the first of the two rows of that weight elsewhere; wfyl,
 *          wfyhl and rrl: the workers and firms of wfy, wfyh and rry with
 *          BENCH_LEVELS, default 50, random levels in place of the years;
 *          readme3: the README design with 20
 *          years in blocks; binrows: units of 64 rows and a random effect
 *          large enough for the bins; few kept levels: firms that meet three
 *          of 500 occupations, workers in sectors they rarely leave); four:
 *          panel20 panel20t u4 wfyg wfyhg wfyr wfyq wfyn readme4 rd<rows>
 *          (panel20 and panel20t have N/20 units, 20 periods and random
 *          groups of 100 and 1000 levels, in unit and period order
 *          respectively. Use a multiple of 20 for N. wfyq: wfy and
 *          twelve random levels; wfyn: wfy and the years in fours, whose
 *          indicators the years' add up to; readme4: readme3 with 500
 *          random industries, rd<rows>: the same with firms of that many
 *          rows); five: u5 u5r u5b wfygg wfyoc readme5; six: wfyocs
 *          (readme5: readme4 with 50 random states; wfyoc: wfyh with 40
 *          occupations that a worker seldom changes and 60 counties, the
 *          firm's for nine workers in ten; wfyocs: the same and 15 random
 *          levels; u: units of ten
 *          periods, N/250 random groups, 1000 and 100 random groups; u5r
 *          with the rows in random order, u5b with N/25 groups; wfyh:
 *          workers who rarely change firm, wfyc: firms linked in a chain,
 *          wfym: half of the workers move each year, mostly within regions
 *          (the dearest firm factor for the fewest iterations saved), wfyr:
 *          firms in regions with N/10 random groups, whose factor would fill
 *          in); any number up to eight, one effect per letter after the
 *          underscore: p_<letters> and q_<letters> (worker and firm, moves as
 *          in wfy and wfyh, and attributes that stay with the worker for
 *          years: y year, o occupation, c county, z zip code, i industry by
 *          year, a age, s state, e education, g random groups; p_yoc is
 *          worker, firm, year, occupation and county), s_<letters> (students
 *          of eight yearly rows: t teacher, h school, g grade, y year, d
 *          district by year, n neighbourhood, c teacher by year) and
 *          t_<letters> (trade flows drawn at random: x exporter-year, m
 *          importer-year, p pair, k product-year, a exporter-product, b
 *          importer-product, q pair-product, e exporter, i importer)
 *
 * BENCH_NOREF set in the environment skips the tight-tolerance reference
 * solve (err is then the distance from the input)
 * BENCH_SCRAMBLE set in the environment numbers the levels of every effect
 * by a fixed random permutation (the same projection: columns and weights
 * are drawn before it); BENCH_SCRAMBLE=2 leaves the first effect's numbers,
 * as in a panel sorted by its unit
 * BENCH_SHUFFLE permutes whole observations after drawing columns and
 * weights, so the same panel can be timed in random row order
 * BENCH_GROUP_FIRST groups those observations by the first effect, keeping
 * their order within each level (after BENCH_SHUFFLE if both are set)
 * BENCH_FIRMS sets the rows to a firm (default 200) of the designs with firms
 * BENCH_ZERO_FIRST zeros the first column of a multicolumn solve, as when
 * the working variable converges before the regressors in Poisson IRLS.
 * BENCH_ZERO_COLUMN also zeros the specified column (1-based), to time
 * inactive directions anywhere in a batch of regressors.
 * weights  0 none, 1 uniform(0.5, 1.5), 2 lognormal, 3 one or 2^26, 4 a
 *          third of the rows weigh nothing, 5 a tenth of the rows weigh
 *          BENCH_LIGHT (default 1e-13) of the others, 6 log-uniform over
 *          1e-14..1
 * methods  comma-separated: map (the rows), default (partial_out_columns),
 *          prepared (partial_out_prepare, then partial_out_columns_prepared:
 *          the same residuals as default; a second line gives the fastest
 *          time of each step), auto dense pcg lap (hdfe_coef_method; two or
 *          more effects), plan (auto with the level structure retained and
 *          the weights marked new on every repeat, as in IRLS, using the
 *          same values for comparison with auto), wide (partial_out_columns_wide: weights of any
 *          range for two effects, and for more where the effects beside
 *          the two largest have few levels), wideplan (the same with a plan
 *          kept over the repeats), map2 and wide2 (map and wide, and then
 *          once more from their residuals, as a caller that starts warm
 *          projects)
 *
 * Two or more effects with weights 5 or 6, or a tied design: the reference
 * is a solve in double-double arithmetic (unless BENCH_NOREF; with three or
 * more effects, the two largest solved together and up to REFERENCE_LEVELS
 * levels of the others through their indicators, whose system is factored
 * in double-double as well: held counts the levels it found explained by
 * the rest), the iteration on the rows takes its rounding floor as
 * converged (floor_any_weight_span, as cppmlhdfe sets it), and a second
 * line per method gives the largest and the root mean square error of the
 * residuals of the light rows (those below 1e-6 of the heaviest) and the
 * largest error of the others.
 *
 * Every third column has level means a thousand times its noise. Each line
 * reports the status, the fastest and the median time, the iterations, the
 * largest correlation left with any level (orth), the distance from a
 * tight-tolerance solve relative to its norm (err) and a hash of the output
 * bits, which must not change with the thread count.
 *
 * -DGUARD puts every block the coefficient-space module allocates between
 * fences that free() checks.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#else
#include <time.h>
#endif

#include "stplugin.h"
static ST_plugin mock_plugin;
ST_plugin *_stata_ = &mock_plugin;
#include "ctools_cancel.c"
#include "ctools_hdfe_utils.c"
#include "hdfe/hdfe_solver.c"
#ifdef GUARD
#define FENCE 256
static void guard_fail(const char *what, void *p)
{
    fprintf(stderr, "GUARD: %s fence of block %p damaged\n", what, p);
    abort();
}
static void *guard_malloc(size_t n)
{
    unsigned char *raw = (unsigned char *)(malloc)(n + 2 * FENCE + 16);
    if (!raw)
        return NULL;
    memcpy(raw, &n, sizeof(n));
    memset(raw + 16, 0xA5, FENCE);
    memset(raw + 16 + FENCE + n, 0x5A, FENCE);
    memset(raw + 16 + FENCE, 0xCD, n);
    return raw + 16 + FENCE;
}
static void *guard_calloc(size_t a, size_t b)
{
    void *p = guard_malloc(a * b);
    if (p)
        memset(p, 0, a * b);
    return p;
}
static void guard_free(void *p)
{
    if (!p)
        return;
    unsigned char *raw = (unsigned char *)p - FENCE - 16;
    size_t n;
    memcpy(&n, raw, sizeof(n));
    for (int i = 0; i < FENCE; i++)
    {
        if (raw[16 + i] != 0xA5)
            guard_fail("front", p);
        if (raw[16 + FENCE + n + i] != 0x5A)
            guard_fail("back", p);
    }
    (free)(raw);
}
#define malloc guard_malloc
#define calloc guard_calloc
#define free guard_free
#endif
#include "hdfe/hdfe_coef_core.c"
#include "hdfe/hdfe_coef.c"
#include "hdfe/hdfe_coef_multi.c"
#include "hdfe/hdfe_coef_lap.c"
#ifdef GUARD
#undef malloc
#undef calloc
#undef free
#endif

static double now(void)
{
#ifdef _WIN32
    LARGE_INTEGER f, t;
    QueryPerformanceFrequency(&f);
    QueryPerformanceCounter(&t);
    return (double)t.QuadPart / (double)f.QuadPart;
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
#endif
}

/* ------------------------------------------------------------------------
 * Designs
 * ---------------------------------------------------------------------- */

static uint64_t rng = 88172645463325252ULL;
static uint64_t draw(void)
{
    rng ^= rng << 13;
    rng ^= rng >> 7;
    rng ^= rng << 17;
    return rng;
}
static double uniform(void)
{
    return (double)(draw() >> 11) * (1.0 / 9007199254740992.0);
}
static int below(int n)
{
    return (int)(uniform() * n);
}
static double normal(void)
{
    return (uniform() + uniform() + uniform() + uniform() - 2.0) * 1.7320508075688772;
}
static int clamp(int x, int lo, int hi)
{
    return x < lo ? lo : x > hi ? hi : x;
}

typedef struct
{
    int N, G;
    int *id[8]; /* 0-based levels */
    int nlev[8];
    double *w; /* weights the design sets itself; NULL: none */
} design;

/* Levels renumbered 0..n-1 in ascending order of their codes */
static void densify(int *id, int N, int *nlev)
{
    int mx = 0;
    for (int i = 0; i < N; i++)
    {
        if (id[i] > mx)
            mx = id[i];
    }
    int *map = (int *)calloc((size_t)mx + 1, sizeof(int));
    for (int i = 0; i < N; i++)
        map[id[i]] = 1;
    int n = 0;
    for (int c = 0; c <= mx; c++)
    {
        if (map[c])
            map[c] = ++n;
    }
    for (int i = 0; i < N; i++)
        id[i] = map[id[i]] - 1;
    free(map);
    *nlev = n;
}

/* Workers with obs_per rows each in firms grouped in regions of `region`
 * firms. A worker moves with probability pmove, within the region or, with
 * probability pfar, anywhere. chain: moves go to the neighbouring firm, so
 * the firms form one long path. */
static void workers_firms(design *P, int obs_per, int nfirm, double pmove, int region, double pfar,
                          int chain)
{
    const int N = P->N, W = (N + obs_per - 1) / obs_per;
    int firm = 0, dir = 1;
    for (int i = 0; i < N; i++)
    {
        const int wk = i / obs_per;
        if (i % obs_per == 0)
        {
            firm = chain ? (int)((long long)wk * nfirm / W) : below(nfirm);
            dir = (wk & 1) ? 1 : -1;
        }
        else if (uniform() < pmove)
        {
            if (chain)
                firm = clamp(firm + dir, 0, nfirm - 1);
            else if (uniform() < pfar)
                firm = below(nfirm);
            else
                firm = clamp(firm / region * region + below(region), 0, nfirm - 1);
        }
        P->id[0][i] = wk;
        P->id[1][i] = firm;
    }
}

static int design_make(design *P, const char *name, int N)
{
    memset(P, 0, sizeof(*P));
    P->N = N;
    P->G = 2;
    for (int g = 0; g < 8; g++)
        P->id[g] = (int *)malloc((size_t)N * sizeof(int));
    int *a = P->id[0], *b = P->id[1], *c = P->id[2];
    const int per = getenv("BENCH_FIRMS") && atoi(getenv("BENCH_FIRMS")) > 0 ? atoi(getenv("BENCH_FIRMS")) : 200;
    const int firms = N / per > 1 ? N / per : 2;
    if (!strcmp(name, "readme"))
    {
        /* the README benchmark: N / 200 firms in turn, 100 random groups */
        for (int i = 0; i < N; i++)
        {
            a[i] = i % firms;
            b[i] = below(100);
        }
    }
    else if (!strcmp(name, "fy"))
    {
        for (int i = 0; i < N; i++)
        {
            a[i] = i / 200;
            b[i] = below(20);
        }
    }
    else if (!strcmp(name, "panel"))
    {
        /* firms over 20 years, 15% of the firm-years missing */
        int i = 0;
        for (int f = 0; i < N; f++)
        {
            for (int t = 0; t < 20 && i < N; t++)
            {
                if (uniform() < 0.85)
                {
                    a[i] = f;
                    b[i] = t;
                    i++;
                }
            }
        }
    }
    else if (!strcmp(name, "wy"))
    {
        /* workers over ten consecutive years */
        int s = 0;
        for (int i = 0; i < N; i++)
        {
            if (i % 10 == 0)
                s = below(11);
            a[i] = i / 10;
            b[i] = s + i % 10;
        }
    }
    else if (!strcmp(name, "rr"))
    {
        for (int i = 0; i < N; i++)
        {
            a[i] = below(firms);
            b[i] = below(firms);
        }
    }
    else if (!strcmp(name, "sparse"))
    {
        /* two rows to a level of one effect, three to a level of the other */
        for (int i = 0; i < N; i++)
        {
            a[i] = below(N / 2);
            b[i] = below(N / 3);
        }
    }
    else if (!strcmp(name, "sparse5"))
    {
        /* three rows to a level of one effect, five to a level of the other */
        for (int i = 0; i < N; i++)
        {
            a[i] = below(N / 5);
            b[i] = below(N / 3);
        }
    }
    else if (!strcmp(name, "akmchain"))
        workers_firms(P, 10, firms, 0.15, 1, 0.0, 1);
    else if (!strcmp(name, "akmrand"))
        workers_firms(P, 10, firms, 0.10, 1, 1.0, 0);
    else if (!strcmp(name, "akmreg"))
        workers_firms(P, 10, firms, 0.10, 20, 0.05, 0);
    else if (!strcmp(name, "akmhard"))
        workers_firms(P, 10, firms, 0.05, 20, 0.01, 0);
    else if (!strcmp(name, "akmsmall"))
        workers_firms(P, 10, N / 20 > 1 ? N / 20 : 2, 0.10, 50, 0.02, 0);
    else if (!strcmp(name, "tied") || !strcmp(name, "tiedc"))
    {
        /* akmreg, and in its last rows twenty workers of a firm of their own
         * (tiedc: of three firms they move among): nine rows there, and one
         * row at another firm that weighs BENCH_TIE of the others. The firm
         * is tied to the rest through those rows alone. */
        const char *pt = getenv("BENCH_TIE");
        const double tie = pt ? atof(pt) : 1e-13;
        const int cluster = name[4] == 'c';
        workers_firms(P, 10, firms, 0.10, 20, 0.05, 0);
        P->w = (double *)malloc((size_t)N * sizeof(double));
        for (int i = 0; i < N; i++)
            P->w[i] = 1.0;
        const int W = N / 10, own = W / 2 < 20 ? W / 2 : 20;
        for (int x = 0; x < own; x++)
        {
            const int i0 = (W - own + x) * 10;
            for (int r = 0; r < 10; r++)
            {
                if (r == 4)
                {
                    b[i0 + r] = below(firms);
                    P->w[i0 + r] = tie;
                }
                else
                    b[i0 + r] = firms + (cluster ? (x + (r > 4)) % 3 : 0);
            }
        }
    }
    else if (!strcmp(name, "school") || !strcmp(name, "school6"))
    {
        /* students with three rows (school6: six), teachers in schools of 30 */
        const int rows = name[6] ? 6 : 3;
        const int nt = N / 60 > 30 ? N / 60 : 30;
        int school = 0;
        for (int i = 0; i < N; i++)
        {
            if (i % rows == 0)
                school = below(nt / 30);
            const int s = uniform() < 0.02 ? below(nt / 30) : school;
            a[i] = i / rows;
            b[i] = clamp(s * 30 + below(30), 0, nt - 1);
        }
    }
    else if (!strcmp(name, "panel20") || !strcmp(name, "panel20t"))
    {
        if (N % 20)
            return -1;
        const int by_period = !strcmp(name, "panel20t");
        P->G = 4;
        for (int i = 0; i < N; i++)
        {
            const int j = by_period ? (i % 20) * (N / 20) + i / 20 : i;
            a[j] = i / 20;
            b[j] = i % 20;
            c[j] = below(100);
            P->id[3][j] = below(1000);
        }
    }
    else if (!strcmp(name, "u3") || !strcmp(name, "u4") || !strcmp(name, "u5") ||
             !strcmp(name, "u5r") || !strcmp(name, "u5b"))
    {
        /* a panel of units over ten periods (rows sorted), N/250 random
         * groups (N/25 for u5b), 1000 and 100 random groups; u5r: rows in
         * random order */
        const int G = name[1] - '0';
        const int n1 = name[2] == 'b' ? N / 25 : N / 250 > 2 ? N / 250 : 2;
        for (int i = 0; i < N; i++)
        {
            a[i] = i / 10;
            b[i] = i % 10;
            c[i] = below(n1);
            if (G > 3)
                P->id[3][i] = below(1000);
            if (G > 4)
                P->id[4][i] = below(100);
        }
        if (name[2] == 'r')
        {
            for (int i = N - 1; i > 0; i--)
            {
                const int j = (int)(uniform() * (i + 1));
                for (int g = 0; g < G; g++)
                {
                    const int t = P->id[g][i];
                    P->id[g][i] = P->id[g][j];
                    P->id[g][j] = t;
                }
            }
        }
        P->G = G;
    }
    else if (!strcmp(name, "wfyh") || !strcmp(name, "wfyhg") || !strcmp(name, "wfyc"))
    {
        /* worker-firm-year with few moves (wfyh: 5%, mostly within regions
         * of 20 firms; wfyhg adds 1000 random groups) or moves along a
         * chain of firms (wfyc): poorly connected firms */
        if (name[3] == 'c')
            workers_firms(P, 10, firms, 0.15, 1, 0.0, 1);
        else
            workers_firms(P, 10, firms, 0.05, 20, 0.01, 0);
        int s = 0;
        for (int i = 0; i < N; i++)
        {
            if (i % 10 == 0)
                s = below(11);
            c[i] = s + i % 10;
            if (name[4] == 'g')
                P->id[3][i] = below(1000);
        }
        P->G = name[4] == 'g' ? 4 : 3;
    }
    else if (!strcmp(name, "wfyg") || !strcmp(name, "wfygg"))
    {
        /* worker-firm-year (regional moves) plus one or two random groups */
        workers_firms(P, 10, firms, 0.10, 20, 0.05, 0);
        int s = 0;
        for (int i = 0; i < N; i++)
        {
            if (i % 10 == 0)
                s = below(11);
            c[i] = s + i % 10;
            P->id[3][i] = below(1000);
            if (name[4] == 'g')
                P->id[4][i] = below(100);
        }
        P->G = name[4] == 'g' ? 5 : 4;
    }
    else if (!strcmp(name, "wfym") || !strcmp(name, "wfyr"))
    {
        if (name[3] == 'm')
            workers_firms(P, 10, firms, 0.50, 20, 0.01, 0);
        else
            workers_firms(P, 10, firms, 0.30, 20, 0.01, 0);
        int s = 0;
        for (int i = 0; i < N; i++)
        {
            if (i % 10 == 0)
                s = below(11);
            c[i] = s + i % 10;
            if (name[3] == 'r')
                P->id[3][i] = below(N / 10 > 1 ? N / 10 : 2);
        }
        P->G = name[3] == 'r' ? 4 : 3;
    }
    else if (!strcmp(name, "wfyx"))
    {
        /* worker-firm-year with the share of moves and the number of years
         * taken from the environment (BENCH_MOVE, default 0.75; BENCH_YEARS,
         * default 20, at least 10): where the reduced system of
         * hdfe_coef_reduced.inc stops paying */
        const char *pm = getenv("BENCH_MOVE"), *py = getenv("BENCH_YEARS");
        const double pmove = pm ? atof(pm) : 0.75;
        const int years = py && atoi(py) >= 10 ? atoi(py) : 20;
        workers_firms(P, 10, firms, pmove, 20, 0.01, 0);
        int s = 0;
        for (int i = 0; i < N; i++)
        {
            if (i % 10 == 0)
                s = below(years - 9);
            c[i] = s + i % 10;
        }
        P->G = 3;
    }
    else if (!strcmp(name, "wfyq") || !strcmp(name, "wfyn") || !strcmp(name, "wfyl") ||
             !strcmp(name, "wfyhl"))
    {
        /* worker-firm-year (wfy's moves; wfyhl: wfyh's) and one more small
         * effect: twelve random levels (wfyq), the years in fours (wfyn: its
         * indicators are sums of the years'), or, in place of the years,
         * BENCH_LEVELS random levels (wfyl, wfyhl; default 50) */
        const char *pl = getenv("BENCH_LEVELS");
        const int levels = pl && atoi(pl) >= 2 ? atoi(pl) : 50;
        if (name[3] == 'h')
            workers_firms(P, 10, firms, 0.05, 20, 0.01, 0);
        else
            workers_firms(P, 10, firms, 0.10, 20, 0.05, 0);
        int s = 0;
        for (int i = 0; i < N; i++)
        {
            if (i % 10 == 0)
                s = below(11);
            c[i] = s + i % 10;
            if (name[3] == 'q')
                P->id[3][i] = below(12);
            else if (name[3] == 'n')
                P->id[3][i] = c[i] / 4;
            else
                c[i] = below(levels);
        }
        P->G = name[3] == 'q' || name[3] == 'n' ? 4 : 3;
    }
    else if (!strcmp(name, "wfyoc") || !strcmp(name, "wfyocs"))
    {
        /* five and six effects of a panel whose workers rarely change firm
         * (wfyh's moves): the years, 40 occupations (a worker's own, changed
         * in one row of twenty), 60 counties (the firm's, another for a tenth
         * of the workers) and, in wfyocs, 15 random levels */
        workers_firms(P, 10, firms, 0.05, 20, 0.01, 0);
        int s = 0, occupation = 0, away = -1;
        for (int i = 0; i < N; i++)
        {
            if (i % 10 == 0)
            {
                s = below(11);
                occupation = below(40);
                away = below(10) == 0 ? below(60) : -1;
            }
            else if (below(20) == 0)
                occupation = below(40);
            c[i] = s + i % 10;
            P->id[3][i] = occupation;
            P->id[4][i] = away >= 0 ? away : b[i] % 60;
            if (name[5])
                P->id[5][i] = below(15);
        }
        P->G = name[5] ? 6 : 5;
    }
    else if (!strcmp(name, "wfyt"))
    {
        /* wfy with a year of its own for the last fiftieth of the workers,
         * who have no row in another year, and one row in that year, which
         * weighs BENCH_TIE (default 1e-13) of the others, for every fiftieth
         * of the other workers: the year is told from the others through
         * those light rows alone */
        const char *pt = getenv("BENCH_TIE");
        const double tie = pt ? atof(pt) : 1e-13;
        workers_firms(P, 10, firms, 0.10, 20, 0.05, 0);
        P->w = (double *)malloc((size_t)N * sizeof(double));
        const int W = N / 10, own = W / 50 > 2 ? W / 50 : 2;
        int s = 0;
        for (int i = 0; i < N; i++)
        {
            if (i % 10 == 0)
                s = below(11);
            const int wk = i / 10;
            c[i] = s + i % 10;
            P->w[i] = 1.0;
            if (wk >= W - own)
                c[i] = 20;
            else if (wk % 50 == 7 && i % 10 == 4)
            {
                c[i] = 20;
                P->w[i] = tie;
            }
        }
        P->G = 3;
    }
    else if (!strcmp(name, "wfyu"))
    {
        /* wfy with two years of their own in which every twenty-fifth worker
         * has a row each at one of five firms that have no other rows: the
         * two years' indicators add up to those firms', so that one of them
         * is told from the other but not both from the firms. With BENCH_TIE
         * (default 0: none) every fiftieth of the other workers has a row of
         * that weight in the first of the two years at its own firm. */
        const char *pt = getenv("BENCH_TIE");
        const double tie = pt ? atof(pt) : 0.0;
        workers_firms(P, 10, firms, 0.10, 20, 0.05, 0);
        P->w = (double *)malloc((size_t)N * sizeof(double));
        int s = 0;
        for (int i = 0; i < N; i++)
        {
            if (i % 10 == 0)
                s = below(11);
            const int wk = i / 10, r = i % 10;
            c[i] = s + r;
            P->w[i] = 1.0;
            if (wk % 25 == 3 && (r == 4 || r == 5))
            {
                b[i] = firms + wk % 5;
                c[i] = 20 + (r == 5);
            }
            else if (tie > 0.0 && wk % 50 == 7 && r == 4)
            {
                c[i] = 20;
                P->w[i] = tie;
            }
        }
        P->G = 3;
    }
    else if (!strcmp(name, "wfy"))
    {
        workers_firms(P, 10, firms, 0.10, 20, 0.05, 0);
        int s = 0;
        for (int i = 0; i < N; i++)
        {
            if (i % 10 == 0)
                s = below(11);
            c[i] = s + i % 10;
        }
        P->G = 3;
    }
    else if (!strcmp(name, "rry"))
    {
        for (int i = 0; i < N; i++)
        {
            a[i] = below(firms);
            b[i] = below(firms);
            c[i] = below(20);
        }
        P->G = 3;
    }
    else if (!strcmp(name, "rrl"))
    {
        /* rry with BENCH_LEVELS random levels (default 50) for the years */
        const char *pl = getenv("BENCH_LEVELS");
        const int levels = pl && atoi(pl) >= 2 ? atoi(pl) : 50;
        for (int i = 0; i < N; i++)
        {
            a[i] = below(firms);
            b[i] = below(firms);
            c[i] = below(levels);
        }
        P->G = 3;
    }
    else if (!strncmp(name, "readme", 6) && name[6] >= '3' && name[6] <= '5' && !name[7])
    {
        /* the README benchmark with three to five effects: firms in turn,
         * 100 random groups, 20 years in blocks of N / 200 rows, 500 random
         * industries, 50 random states */
        const int G = name[6] - '0';
        for (int i = 0; i < N; i++)
        {
            a[i] = i % firms;
            b[i] = below(100);
            c[i] = (i / firms) % 20;
            if (G > 3)
                P->id[3][i] = below(500);
            if (G > 4)
                P->id[4][i] = below(50);
        }
        P->G = G;
    }
    else if (!strncmp(name, "rd", 2) && atoi(name + 2) >= 2)
    {
        /* readme4 with firms of rd<rows> rows each (rd5, rd20, ...): where
         * assembling S stops paying against a few iterations */
        const int rows = atoi(name + 2);
        const int nf = N / rows > 2 ? N / rows : 2;
        for (int i = 0; i < N; i++)
        {
            a[i] = i % nf;
            b[i] = below(100);
            c[i] = (i / nf) % 20;
            P->id[3][i] = below(500);
        }
        P->G = 4;
    }
    else if (!strcmp(name, "occ") || !strcmp(name, "occr"))
    {
        /* firms in turn whose rows are spread over three of 500
         * occupations, neighbours along a chain of occupations (occ) or
         * three apart (occr), and 20 years in blocks: a firm of many rows
         * meets few kept levels, and the diagonal iterates slowly */
        for (int i = 0; i < N; i++)
        {
            const int f = i % firms;
            a[i] = f;
            if (name[3] == 'r')
                b[i] = (int)(((unsigned)f * 2654435761u + (unsigned)below(3) * 40503u) % 500u);
            else
                b[i] = clamp((int)((long long)f * 498 / firms) + below(3), 0, 499);
            c[i] = (i / firms) % 20;
        }
        P->G = 3;
    }
    else if (!strcmp(name, "wsy"))
    {
        /* workers of ten rows, 300 sectors in groups of 20 that workers
         * rarely leave, and years: few kept levels, poorly connected */
        workers_firms(P, 10, 300, 0.05, 20, 0.01, 0);
        int s = 0;
        for (int i = 0; i < N; i++)
        {
            if (i % 10 == 0)
                s = below(11);
            c[i] = s + i % 10;
        }
        P->G = 3;
    }
    else if ((name[0] == 'p' || name[0] == 'q') && name[1] == '_' && name[2])
    {
        /* worker and firm (p_: a move in ten rows, 5% of them out of the
         * region; q_: a move in twenty, 1%) and one more effect per letter
         * after the underscore, up to six more. Attributes that stay with
         * the worker for years, as in matched employer-employee data, so the
         * eliminated effect absorbs most of each: y year (spells of ten of
         * twenty years), o occupation (300; 3% of the rows change it, to one
         * within five), c county (3,000; changes with 30% of the firm
         * moves), z zip code (N/200; 5% of the rows change it), i the firm's
         * industry (50) by year, a age, s state (50; changes with 10% of the
         * firm moves, to one within two), e education (5 levels; 1% of the
         * rows move up one), g 1,000 groups drawn for every row */
        const int hard = name[0] == 'q';
        const int nz = N / 200 > 2 ? N / 200 : 2;
        workers_firms(P, 10, firms, hard ? 0.05 : 0.10, 20, hard ? 0.01 : 0.05, 0);
        int *year = (int *)malloc((size_t)N * sizeof(int));
        if (!year)
            return -1;
        for (int i = 0, s0 = 0; i < N; i++)
        {
            if (i % 10 == 0)
                s0 = below(11);
            year[i] = s0 + i % 10;
        }
        int G = 2;
        for (const char *s = name + 2; *s; s++, G++)
        {
            if (G >= 8 || !strchr("yoczaigse", *s))
            {
                free(year);
                return -1;
            }
            int *v = P->id[G];
            int cur = 0;
            for (int i = 0; i < N; i++)
            {
                const int first = i % 10 == 0;
                switch (*s)
                {
                case 'y':
                    v[i] = year[i];
                    break;
                case 'o':
                    if (first)
                        cur = below(300);
                    else if (uniform() < 0.03)
                        cur = clamp(cur + below(11) - 5, 0, 299);
                    v[i] = cur;
                    break;
                case 'c':
                    if (first)
                        cur = below(3000);
                    else if (b[i] != b[i - 1] && uniform() < 0.3)
                        cur = below(3000);
                    v[i] = cur;
                    break;
                case 'z':
                    if (first || uniform() < 0.05)
                        cur = below(nz);
                    v[i] = cur;
                    break;
                case 'i':
                    v[i] = (int)((long long)b[i] * 7 % 50) * 100 + year[i];
                    break;
                case 's':
                    if (first)
                        cur = below(50);
                    else if (b[i] != b[i - 1] && uniform() < 0.1)
                        cur = clamp(cur + below(5) - 2, 0, 49);
                    v[i] = cur;
                    break;
                case 'e':
                    if (first)
                        cur = below(5);
                    else if (uniform() < 0.01 && cur < 4)
                        cur++;
                    v[i] = cur;
                    break;
                case 'a':
                    if (first)
                        cur = 20 + below(35);
                    v[i] = cur + i % 10;
                    break;
                default:
                    v[i] = below(1000);
                }
            }
        }
        free(year);
        P->G = G;
    }
    else if (name[0] == 's' && name[1] == '_' && name[2])
    {
        /* students of eight yearly rows and one more effect per letter, up
         * to seven: t teacher (20 to a school; a row in ten has one from
         * elsewhere in the district of ten schools), h school (500 students
         * each; 5% of the rows move the student within the district), g
         * grade, y year, d district by year, n neighbourhood (50 students
         * each; 3% of the rows change it), c teacher by year */
        const int students = N / 8 > 1 ? N / 8 : 1;
        const int schools = students / 500 > 10 ? students / 500 : 10;
        const int hoods = students / 50 > 2 ? students / 50 : 2;
        int *school = (int *)malloc((size_t)N * sizeof(int));
        int *teacher = (int *)malloc((size_t)N * sizeof(int));
        int *year = (int *)malloc((size_t)N * sizeof(int));
        int *grade = (int *)malloc((size_t)N * sizeof(int));
        if (!school || !teacher || !year || !grade)
            return -1;
        for (int i = 0, sc = 0, y0 = 0, g0 = 0; i < N; i++)
        {
            if (i % 8 == 0)
            {
                sc = below(schools);
                y0 = below(6);
                g0 = below(5);
            }
            else if (uniform() < 0.05)
                sc = clamp(sc / 10 * 10 + below(10), 0, schools - 1);
            a[i] = i / 8;
            school[i] = sc;
            teacher[i] = uniform() < 0.1 ? clamp(sc / 10 * 10 + below(10), 0, schools - 1) * 20 + below(20)
                                         : sc * 20 + below(20);
            year[i] = y0 + i % 8;
            grade[i] = g0 + i % 8;
        }
        int G = 1;
        for (const char *s = name + 2; *s; s++, G++)
        {
            if (G >= 8 || !strchr("thgydnc", *s))
                return -1;
            int *v = P->id[G];
            int cur = 0;
            for (int i = 0; i < N; i++)
            {
                switch (*s)
                {
                case 't':
                    v[i] = teacher[i];
                    break;
                case 'h':
                    v[i] = school[i];
                    break;
                case 'g':
                    v[i] = grade[i];
                    break;
                case 'y':
                    v[i] = year[i];
                    break;
                case 'd':
                    v[i] = school[i] / 10 * 13 + year[i];
                    break;
                case 'n':
                    if (i % 8 == 0 || uniform() < 0.03)
                        cur = below(hoods);
                    v[i] = cur;
                    break;
                default:
                    v[i] = teacher[i] * 13 + year[i];
                }
            }
        }
        free(school);
        free(teacher);
        free(year);
        free(grade);
        P->G = G;
    }
    else if (name[0] == 't' && name[1] == '_' && name[2])
    {
        /* trade flows by exporter, importer, product and year, drawn at
         * random, and one effect per letter, up to eight: x exporter-year,
         * m importer-year, p pair, k product-year, a exporter-product, b
         * importer-product, q pair-product, e exporter, i importer */
        const int T = 20, Pn = 50;
        int C = (int)(60.0 * sqrt((double)N / 2e6) + 0.5);
        if (C < 8)
            C = 8;
        int *ex = (int *)malloc((size_t)N * sizeof(int));
        int *im = (int *)malloc((size_t)N * sizeof(int));
        int *pr = (int *)malloc((size_t)N * sizeof(int));
        int *yr = (int *)malloc((size_t)N * sizeof(int));
        if (!ex || !im || !pr || !yr)
            return -1;
        for (int i = 0; i < N; i++)
        {
            ex[i] = below(C);
            im[i] = (ex[i] + 1 + below(C - 1)) % C;
            pr[i] = below(Pn);
            yr[i] = below(T);
        }
        int G = 0;
        for (const char *s = name + 2; *s; s++, G++)
        {
            if (G >= 8 || !strchr("xmpkabqei", *s))
                return -1;
            int *v = P->id[G];
            for (int i = 0; i < N; i++)
            {
                switch (*s)
                {
                case 'x':
                    v[i] = ex[i] * T + yr[i];
                    break;
                case 'm':
                    v[i] = im[i] * T + yr[i];
                    break;
                case 'p':
                    v[i] = ex[i] * C + im[i];
                    break;
                case 'k':
                    v[i] = pr[i] * T + yr[i];
                    break;
                case 'a':
                    v[i] = ex[i] * Pn + pr[i];
                    break;
                case 'b':
                    v[i] = im[i] * Pn + pr[i];
                    break;
                case 'q':
                    v[i] = (ex[i] * C + im[i]) * Pn + pr[i];
                    break;
                case 'e':
                    v[i] = ex[i];
                    break;
                default:
                    v[i] = im[i];
                }
            }
        }
        free(ex);
        free(im);
        free(pr);
        free(yr);
        if (G < 2)
            return -1;
        P->G = G;
    }
    else if (!strcmp(name, "binrows"))
    {
        /* units of 64 rows in turn, a random effect large enough for the
         * bins (at 16M rows) and 100 random groups */
        const int units = N / 64 > 2 ? N / 64 : 2;
        for (int i = 0; i < N; i++)
        {
            a[i] = i % units;
            b[i] = below(units * 4 / 5 > 2 ? units * 4 / 5 : 2);
            c[i] = below(100);
        }
        P->G = 3;
    }
    else if (!strcmp(name, "fgy"))
    {
        for (int i = 0; i < N; i++)
        {
            a[i] = i % firms;
            b[i] = below(100);
            c[i] = below(20);
        }
        P->G = 3;
    }
    else if (!strcmp(name, "pyg"))
    {
        /* a panel of ten years per unit, and a group drawn for every row:
         * a level of the eliminated effect meets a few levels of the others */
        for (int i = 0; i < N; i++)
        {
            a[i] = i / 10;
            b[i] = i % 10;
            c[i] = below(100);
        }
        P->G = 3;
    }
    else if (!strncmp(name, "one", 3))
    {
        /* one effect: units of ten rows (one) or 200 (onefirm) in sorted
         * order, twenty sorted levels (onefew), firms in turn (onecyc) or
         * at random (onernd) */
        const int few = N / 20 + 1;
        for (int i = 0; i < N; i++)
        {
            a[i] = !strcmp(name, "one")       ? i / 10
                   : !strcmp(name, "onefirm") ? i / 200
                   : !strcmp(name, "onefew")  ? i / few
                   : !strcmp(name, "onecyc")  ? i % firms
                                              : below(firms);
            b[i] = 0;
        }
        if (strcmp(name, "one") && strcmp(name, "onefirm") && strcmp(name, "onefew") &&
            strcmp(name, "onecyc") && strcmp(name, "onernd"))
            return -1;
        P->G = 1;
    }
    else if (!strcmp(name, "trade"))
    {
        /* exporter-year, importer-year and pair effects of 160 countries */
        const int C = 160;
        int T = N / (C * (C - 1) * 7 / 10);
        if (T < 2)
            T = 2;
        unsigned char *alive = (unsigned char *)malloc((size_t)C * C);
        for (int x = 0; x < C * C; x++)
            alive[x] = uniform() < 0.7;
        int i = 0;
        for (int t = 0; t < T && i < N; t++)
        {
            for (int e = 0; e < C && i < N; e++)
            {
                for (int m = 0; m < C && i < N; m++)
                {
                    if (e == m || !alive[e * C + m])
                        continue;
                    a[i] = e * T + t;
                    b[i] = m * T + t;
                    c[i] = e * C + m;
                    i++;
                }
            }
        }
        P->N = i;
        free(alive);
        P->G = 3;
    }
    else
        return -1;
    for (int g = 0; g < P->G; g++)
        densify(P->id[g], P->N, &P->nlev[g]);
    return 0;
}

/* ------------------------------------------------------------------------
 * Harness
 * ---------------------------------------------------------------------- */

static void state_open(HDFE_State *S, const design *P, double *w, int K, double tolerance,
                       int maxiter, int threads)
{
    memset(S, 0, sizeof(*S));
    S->G = P->G;
    S->N = P->N;
    S->K = K;
    S->maxiter = maxiter;
    S->tolerance = tolerance;
    S->num_threads = threads < K ? threads : K;
    if (S->num_threads < 1)
        S->num_threads = 1;
    S->has_weights = w != NULL;
    S->weight_type = w ? 1 : 0;
    S->weights = w;
    S->factors = (FE_Factor *)calloc((size_t)P->G, sizeof(FE_Factor));
    S->factors_initialized = 1;
    for (int g = 0; g < P->G; g++)
    {
        FE_Factor *f = &S->factors[g];
        f->num_levels = f->max_level = P->nlev[g];
        f->has_intercept = 1;
        f->levels = (ST_int *)malloc((size_t)P->N * sizeof(ST_int));
        f->counts = (ST_double *)calloc((size_t)P->nlev[g], sizeof(ST_double));
        if (w)
            f->weighted_counts = (ST_double *)calloc((size_t)P->nlev[g], sizeof(ST_double));
        for (int i = 0; i < P->N; i++)
        {
            f->levels[i] = P->id[g][i] + 1;
            f->counts[P->id[g][i]] += 1.0;
            if (w)
                f->weighted_counts[P->id[g][i]] += w[i];
        }
    }
    if (ctools_hdfe_alloc_buffers(S, 0, K))
    {
        fprintf(stderr, "out of memory\n");
        exit(1);
    }
}
static void state_close(HDFE_State *S)
{
    S->weights = NULL;
    ctools_hdfe_state_cleanup(S);
}

/* Largest, over columns and effects, of the share of a column's (weighted)
 * norm that its level sums still account for: 0 for a projection residual */
static double orthogonality(const design *P, const double *X, int K, const double *w)
{
    const int N = P->N;
    double worst = 0.0;
    for (int k = 0; k < K; k++)
    {
        const double *x = X + (size_t)k * N;
        double ss = 0.0;
        for (int i = 0; i < N; i++)
            ss += (w ? w[i] : 1.0) * x[i] * x[i];
        for (int g = 0; g < P->G; g++)
        {
            double *s = (double *)calloc((size_t)P->nlev[g], sizeof(double));
            double *n = (double *)calloc((size_t)P->nlev[g], sizeof(double));
            for (int i = 0; i < N; i++)
            {
                const double wi = w ? w[i] : 1.0;
                s[P->id[g][i]] += wi * x[i];
                n[P->id[g][i]] += wi;
            }
            double q = 0.0;
            for (int l = 0; l < P->nlev[g]; l++)
            {
                if (n[l] > 0)
                    q += s[l] * s[l] / n[l];
            }
            free(s);
            free(n);
            const double rel = ss > 0 ? sqrt(q / ss) : 0.0;
            if (rel > worst)
                worst = rel;
        }
    }
    return worst;
}

static double distance(const double *X, const double *R, size_t len, const double *w, int N)
{
    double num = 0.0, den = 0.0;
    for (size_t i = 0; i < len; i++)
    {
        const double wi = w ? w[i % (size_t)N] : 1.0;
        const double d = X[i] - R[i];
        num += wi * d * d;
        den += wi * R[i] * R[i];
    }
    return den > 0 ? sqrt(num / den) : 0.0;
}

static int no_break(void)
{
    return 0;
}

static int by_value(const void *a, const void *b)
{
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* ------------------------------------------------------------------------
 * Reference for two effects in double-double arithmetic
 *
 * The cells' weights and weighted sums, the level means of the eliminated
 * effect, the system of the kept one and its right-hand side are formed in
 * double-double (about 32 digits, so that a level tied through rows 1e-14 as
 * heavy as its own still has 18), the system is solved by conjugate gradients
 * in double-double, preconditioned with the approximate Cholesky factor of
 * its graph, and the residuals are rounded once at the end.
 * ---------------------------------------------------------------------- */

typedef struct
{
    double hi, lo;
} dd;
static inline dd dd_two_sum(double a, double b)
{
    const double s = a + b, bb = s - a;
    return (dd){s, (a - (s - bb)) + (b - bb)};
}
static inline dd dd_quick(double a, double b)
{
    const double s = a + b;
    return (dd){s, b - (s - a)};
}
static inline dd dd_from(double a)
{
    return (dd){a, 0.0};
}
static inline dd dd_add(dd a, dd b)
{
    dd s = dd_two_sum(a.hi, b.hi);
    const dd t = dd_two_sum(a.lo, b.lo);
    s.lo += t.hi;
    s = dd_quick(s.hi, s.lo);
    s.lo += t.lo;
    return dd_quick(s.hi, s.lo);
}
static inline dd dd_sub(dd a, dd b)
{
    return dd_add(a, (dd){-b.hi, -b.lo});
}
static inline dd dd_mul(dd a, dd b)
{
    const double p = a.hi * b.hi;
    const double e = fma(a.hi, b.hi, -p) + (a.hi * b.lo + a.lo * b.hi);
    return dd_quick(p, e);
}
static inline dd dd_div(dd a, dd b)
{
    const double q1 = a.hi / b.hi;
    dd r = dd_sub(a, dd_mul(b, dd_from(q1)));
    const double q2 = r.hi / b.hi;
    r = dd_sub(r, dd_mul(b, dd_from(q2)));
    const double q3 = r.hi / b.hi;
    return dd_add(dd_quick(q1, q2), dd_from(q3));
}

typedef struct
{
    int col;
    dd v;
} ref_entry;
static int ref_by_col(const void *a, const void *b)
{
    const int x = ((const ref_entry *)a)->col, y = ((const ref_entry *)b)->col;
    return (x > y) - (x < y);
}
static const int *ref_key;
static int ref_by_key(const void *a, const void *b)
{
    const int x = *(const int *)a, y = *(const int *)b;
    if (ref_key[x] != ref_key[y])
        return ref_key[x] < ref_key[y] ? -1 : 1;
    return (x > y) - (x < y);
}

/* q = S p: diag p less the entries' products */
static void ref_apply(int nS, const int *sptr, const ref_entry *ent, const dd *diag, const dd *p,
                      dd *q)
{
#pragma omp parallel for schedule(dynamic, 256)
    for (int s = 0; s < nS; s++)
    {
        dd acc = dd_mul(diag[s], p[s]);
        for (int e = sptr[s]; e < sptr[s + 1]; e++)
            acc = dd_sub(acc, dd_mul(ent[e].v, p[ent[e].col]));
        q[s] = acc;
    }
}
static dd ref_dot(int n, const dd *a, const dd *b)
{
    dd acc = {0.0, 0.0};
    for (int s = 0; s < n; s++)
        acc = dd_add(acc, dd_mul(a[s], b[s]));
    return acc;
}
/* z = M^-1 r: the factor's solve of r rounded to double, or r over the diagonal */
static void ref_precond(int nS, const hdfe_lap *L, const dd *diag, const dd *r, dd *z, double *zd)
{
    if (L)
    {
        for (int s = 0; s < nS; s++)
            zd[s] = r[s].hi + r[s].lo;
        hdfe_lap_solve(L, zd, 1);
        for (int s = 0; s < nS; s++)
            z[s] = dd_from(zd[s]);
        return;
    }
    for (int s = 0; s < nS; s++)
        z[s] = diag[s].hi > 0 ? dd_div(r[s], diag[s]) : dd_from(0.0);
}

/* R = the residuals of X0 (N x K) for the effects e0 and e1 of P with weights
 * w (NULL: ones); with Rlo, R holds their leading parts and Rlo the rest.
 * *iters: the most iterations a column took; *defect: the largest, over the
 * levels and columns, of what is left of a level's equation over its
 * diagonal, relative to the largest coefficient. Returns 0, or 1 when memory
 * runs out. */
static int reference_dd(const design *P, int e0, int e1, const double *w, const double *X0, int K,
                        double *R, double *Rlo, int *iters, double *defect)
{
    const int N = P->N;
    const int eb = P->nlev[e1] > P->nlev[e0] ? e1 : e0, es = eb == e0 ? e1 : e0;
    const int *lb = P->id[eb], *ls = P->id[es];
    const int nB = P->nlev[eb], nS = P->nlev[es];
    *iters = 0;
    *defect = 0.0;

    /* rows by level of B, then by level of S; the cells */
    int *start = (int *)calloc((size_t)nB + 2, sizeof(int));
    int *rows = (int *)malloc((size_t)N * sizeof(int));
    int *cptr = (int *)malloc(((size_t)nB + 1) * sizeof(int));
    if (!start || !rows || !cptr)
        return 1;
    for (int i = 0; i < N; i++)
        start[lb[i] + 2]++;
    for (int f = 0; f < nB; f++)
        start[f + 2] += start[f + 1];
    for (int i = 0; i < N; i++)
        rows[start[lb[i] + 1]++] = i;
    ref_key = ls;
    int ncell = 0;
    for (int f = 0; f < nB; f++)
    {
        qsort(rows + start[f], (size_t)(start[f + 1] - start[f]), sizeof(int), ref_by_key);
        cptr[f] = ncell;
        for (int x = start[f]; x < start[f + 1]; x++)
            ncell += x == start[f] || ls[rows[x]] != ls[rows[x - 1]];
    }
    cptr[nB] = ncell;
    int *ccol = (int *)malloc((size_t)(ncell + 1) * sizeof(int));
    dd *cw = (dd *)calloc((size_t)ncell + 1, sizeof(dd));
    dd *cx = (dd *)calloc(((size_t)ncell + 1) * K, sizeof(dd));
    dd *nb = (dd *)calloc((size_t)nB, sizeof(dd));
    dd *mean = (dd *)calloc((size_t)nB * K, sizeof(dd));
    dd *g = (dd *)calloc((size_t)nS * K, sizeof(dd));
    dd *diag = (dd *)calloc((size_t)nS, sizeof(dd));
    int *sptr = (int *)calloc((size_t)nS + 2, sizeof(int));
    if (!ccol || !cw || !cx || !nb || !mean || !g || !diag || !sptr)
        return 1;
    for (int f = 0; f < nB; f++)
    {
        int e = cptr[f] - 1;
        for (int x = start[f]; x < start[f + 1]; x++)
        {
            const int i = rows[x];
            if (x == start[f] || ls[i] != ls[rows[x - 1]])
                ccol[++e] = ls[i];
            const double wi = w ? w[i] : 1.0;
            cw[e] = dd_add(cw[e], dd_from(wi));
            for (int k = 0; k < K; k++)
                cx[(size_t)e * K + k] =
                    dd_add(cx[(size_t)e * K + k], dd_mul(dd_from(wi), dd_from(X0[(size_t)k * N + i])));
        }
        for (e = cptr[f]; e < cptr[f + 1]; e++)
        {
            nb[f] = dd_add(nb[f], cw[e]);
            for (int k = 0; k < K; k++)
                mean[(size_t)f * K + k] = dd_add(mean[(size_t)f * K + k], cx[(size_t)e * K + k]);
        }
        for (int k = 0; k < K; k++)
            mean[(size_t)f * K + k] =
                nb[f].hi > 0 ? dd_div(mean[(size_t)f * K + k], nb[f]) : dd_from(0.0);
        for (e = cptr[f]; e < cptr[f + 1]; e++)
        {
            for (int k = 0; k < K; k++)
                g[(size_t)ccol[e] * K + k] =
                    dd_add(g[(size_t)ccol[e] * K + k],
                           dd_sub(cx[(size_t)e * K + k], dd_mul(cw[e], mean[(size_t)f * K + k])));
        }
    }

    /* the entries of S off its diagonal: c c' / n over the rows of B */
    ref_entry *ent = NULL;
    if (nS <= 2048)
    {
        dd *D = (dd *)calloc((size_t)nS * nS, sizeof(dd));
        if (!D)
            return 1;
        for (int f = 0; f < nB; f++)
        {
            if (!(nb[f].hi > 0))
                continue;
            for (int x = cptr[f]; x < cptr[f + 1]; x++)
            {
                const dd share = dd_div(cw[x], nb[f]);
                for (int y = cptr[f]; y < cptr[f + 1]; y++)
                {
                    if (y != x)
                        D[(size_t)ccol[x] * nS + ccol[y]] =
                            dd_add(D[(size_t)ccol[x] * nS + ccol[y]], dd_mul(share, cw[y]));
                }
            }
        }
        int total = 0;
        for (size_t x = 0; x < (size_t)nS * nS; x++)
            total += D[x].hi > 0;
        ent = (ref_entry *)malloc(((size_t)total + 1) * sizeof(ref_entry));
        if (!ent)
            return 1;
        total = 0;
        for (int s = 0; s < nS; s++)
        {
            sptr[s] = total;
            for (int t = 0; t < nS; t++)
            {
                if (D[(size_t)s * nS + t].hi > 0)
                {
                    ent[total].col = t;
                    ent[total++].v = D[(size_t)s * nS + t];
                }
            }
        }
        sptr[nS] = total;
        free(D);
    }
    else
    {
        long long pairs = 0;
        for (int f = 0; f < nB; f++)
        {
            const int c = cptr[f + 1] - cptr[f];
            for (int x = cptr[f]; x < cptr[f + 1]; x++)
                sptr[ccol[x] + 2] += c - 1;
            pairs += (long long)c * (c - 1);
        }
        if (pairs > 2000000000LL)
            return 1;
        for (int s = 0; s < nS; s++)
            sptr[s + 2] += sptr[s + 1];
        ent = (ref_entry *)malloc(((size_t)pairs + 1) * sizeof(ref_entry));
        if (!ent)
            return 1;
        for (int f = 0; f < nB; f++)
        {
            if (!(nb[f].hi > 0))
                continue;
            for (int x = cptr[f]; x < cptr[f + 1]; x++)
            {
                const dd share = dd_div(cw[x], nb[f]);
                for (int y = cptr[f]; y < cptr[f + 1]; y++)
                {
                    if (y == x)
                        continue;
                    ref_entry *at = &ent[sptr[ccol[x] + 1]++];
                    at->col = ccol[y];
                    at->v = dd_mul(share, cw[y]);
                }
            }
        }
        /* sptr[s + 1] is now the end of level s's pairs: merge them */
        int total = 0, from = 0;
        for (int s = 0; s < nS; s++)
        {
            const int end = sptr[s + 1];
            qsort(ent + from, (size_t)(end - from), sizeof(ref_entry), ref_by_col);
            const int first = total;
            for (int x = from; x < end; x++)
            {
                if (total > first && ent[total - 1].col == ent[x].col)
                    ent[total - 1].v = dd_add(ent[total - 1].v, ent[x].v);
                else
                    ent[total++] = ent[x];
            }
            from = end;
            sptr[s] = first;
        }
        sptr[nS] = total;
    }
    long long nedge = 0;
    for (int s = 0; s < nS; s++)
    {
        for (int e = sptr[s]; e < sptr[s + 1]; e++)
        {
            diag[s] = dd_add(diag[s], ent[e].v);
            nedge += ent[e].col > s && ent[e].v.hi > 0;
        }
    }

    /* the preconditioner: the factor of the graph with the entries rounded */
    hdfe_lap *L = NULL;
    if (nedge > 0 && nedge < 1000000000LL)
    {
        int *eu = (int *)malloc((size_t)nedge * sizeof(int));
        int *ev = (int *)malloc((size_t)nedge * sizeof(int));
        double *ew = (double *)malloc((size_t)nedge * sizeof(double));
        if (!eu || !ev || !ew)
            return 1;
        int m = 0;
        for (int s = 0; s < nS; s++)
        {
            for (int e = sptr[s]; e < sptr[s + 1]; e++)
            {
                if (ent[e].col > s && ent[e].v.hi > 0)
                {
                    eu[m] = s;
                    ev[m] = ent[e].col;
                    ew[m++] = ent[e].v.hi;
                }
            }
        }
        int over = 0;
        L = hdfe_lap_factor_limited(nS, m, eu, ev, ew, 0, &over);
        free(eu);
        free(ev);
        free(ew);
    }

    dd *beta = (dd *)calloc((size_t)nS * K, sizeof(dd));
    dd *r = (dd *)malloc((size_t)nS * sizeof(dd)), *p = (dd *)malloc((size_t)nS * sizeof(dd));
    dd *q = (dd *)malloc((size_t)nS * sizeof(dd)), *z = (dd *)malloc((size_t)nS * sizeof(dd));
    dd *x = (dd *)malloc((size_t)nS * sizeof(dd));
    double *zd = (double *)malloc((size_t)nS * sizeof(double));
    if (!beta || !r || !p || !q || !z || !x || !zd)
        return 1;
    for (int k = 0; k < K; k++)
    {
        for (int s = 0; s < nS; s++)
        {
            x[s] = dd_from(0.0);
            r[s] = g[(size_t)s * K + k];
        }
        ref_precond(nS, L, diag, r, z, zd);
        memcpy(p, z, (size_t)nS * sizeof(dd));
        dd rz = ref_dot(nS, r, z);
        const double rz0 = rz.hi;
        double best = rz0;
        int it = 0, since = 0;
        while (rz.hi > 1e-58 * rz0 && it < 20000 && since < 200)
        {
            it++;
            ref_apply(nS, sptr, ent, diag, p, q);
            const dd pq = ref_dot(nS, p, q);
            if (!(pq.hi > 0))
                break;
            const dd alpha = dd_div(rz, pq);
            for (int s = 0; s < nS; s++)
            {
                x[s] = dd_add(x[s], dd_mul(alpha, p[s]));
                r[s] = dd_sub(r[s], dd_mul(alpha, q[s]));
            }
            ref_precond(nS, L, diag, r, z, zd);
            const dd next = ref_dot(nS, r, z);
            if (!(next.hi > 0))
                break;
            const dd ratio = dd_div(next, rz);
            for (int s = 0; s < nS; s++)
                p[s] = dd_add(z[s], dd_mul(ratio, p[s]));
            rz = next;
            if (rz.hi < 0.25 * best)
            {
                best = rz.hi;
                since = 0;
            }
            else
                since++;
        }
        if (it > *iters)
            *iters = it;
        /* what is left of every level's equation */
        ref_apply(nS, sptr, ent, diag, x, q);
        double worst = 0.0, largest = 0.0;
        for (int s = 0; s < nS; s++)
        {
            if (fabs(x[s].hi) > largest)
                largest = fabs(x[s].hi);
            if (diag[s].hi > 0)
            {
                const double left = fabs(dd_sub(g[(size_t)s * K + k], q[s]).hi) / diag[s].hi;
                if (left > worst)
                    worst = left;
            }
            beta[(size_t)s * K + k] = x[s];
        }
        if (largest > 0 && worst / largest > *defect)
            *defect = worst / largest;
    }

    /* a = mean of B less the weighted mean of beta over the level's cells;
     * the residual of a row is x - a - beta */
    for (int f = 0; f < nB; f++)
    {
        for (int k = 0; k < K; k++)
        {
            dd fitted = {0.0, 0.0};
            for (int e = cptr[f]; e < cptr[f + 1]; e++)
                fitted = dd_add(fitted, dd_mul(cw[e], beta[(size_t)ccol[e] * K + k]));
            const dd a = nb[f].hi > 0 ? dd_sub(mean[(size_t)f * K + k], dd_div(fitted, nb[f]))
                                      : dd_from(0.0);
            for (int xr = start[f]; xr < start[f + 1]; xr++)
            {
                const int i = rows[xr];
                const dd left = dd_sub(dd_sub(dd_from(X0[(size_t)k * N + i]), a),
                                       beta[(size_t)ls[i] * K + k]);
                if (Rlo)
                {
                    R[(size_t)k * N + i] = left.hi;
                    Rlo[(size_t)k * N + i] = left.lo;
                }
                else
                    R[(size_t)k * N + i] = left.hi + left.lo;
            }
        }
    }
    hdfe_lap_free(L);
    free(start);
    free(rows);
    free(cptr);
    free(ccol);
    free(cw);
    free(cx);
    free(nb);
    free(mean);
    free(g);
    free(diag);
    free(sptr);
    free(ent);
    free(beta);
    free(r);
    free(p);
    free(q);
    free(z);
    free(x);
    free(zd);
    return 0;
}

/* The levels of the effects other than the two with the most levels may
 * number this many for the reference of three or more effects */
#define REFERENCE_LEVELS 300

/*
 * R = the residuals of X0 (N x K) for all the effects of P, three or more,
 * with weights w (NULL: ones), in double-double: the indicators of the
 * levels of every effect but the two with the most levels (one level of each
 * left out) and the columns are projected off those two by reference_dd(),
 * and the coefficients g of the indicators solve (D' W M D) g = D' W M x,
 * factored with its largest pivot first; a pivot below 1e-20 of its level's
 * weight is held at zero (*held counts them). Returns 0, 1 when memory runs
 * out, or 2 when the other effects have more than REFERENCE_LEVELS levels.
 */
static int reference_dd_more(const design *P, const double *w, const double *X0, int K, double *R,
                             int *iters, double *defect, int *held)
{
    const int N = P->N;
    int b = 0;
    for (int g = 1; g < P->G; g++)
    {
        if (P->nlev[g] > P->nlev[b])
            b = g;
    }
    int f = b ? 0 : 1;
    for (int g = 0; g < P->G; g++)
    {
        if (g != b && P->nlev[g] > P->nlev[f])
            f = g;
    }
    int eff[8], off[9], nr = 0;
    off[0] = 0;
    for (int g = 0; g < P->G; g++)
    {
        if (g != b && g != f)
        {
            eff[nr] = g;
            off[nr + 1] = off[nr] + P->nlev[g];
            nr++;
        }
    }
    const int nl = off[nr];
    *held = 0;
    if (nl - nr > REFERENCE_LEVELS)
        return 2;
    dd *Wt = (dd *)calloc((size_t)nl + 1, sizeof(dd));
    int *column = (int *)malloc(((size_t)nl + 1) * sizeof(int));
    if (!Wt || !column)
        return 1;
    for (int r = 0; r < nr; r++)
    {
        for (int i = 0; i < N; i++)
            Wt[off[r] + P->id[eff[r]][i]] =
                dd_add(Wt[off[r] + P->id[eff[r]][i]], dd_from(w ? w[i] : 1.0));
    }
    int L = 0;
    for (int r = 0; r < nr; r++)
    {
        int ref = off[r];
        for (int t = off[r] + 1; t < off[r + 1]; t++)
        {
            if (Wt[t].hi > Wt[ref].hi)
                ref = t;
        }
        for (int t = off[r]; t < off[r + 1]; t++)
            column[t] = t != ref && Wt[t].hi > 0 ? L++ : -1;
    }
    const int C = L + K;
    const size_t all = (size_t)N * C;
    double *Z = (double *)calloc(all, sizeof(double));
    double *Zh = (double *)malloc(all * sizeof(double)), *Zl = (double *)malloc(all * sizeof(double));
    dd *Gm = (dd *)calloc((size_t)L * L + 1, sizeof(dd)), *c = (dd *)calloc((size_t)L * K + 1, sizeof(dd));
    dd *l = (dd *)calloc((size_t)L * L + 1, sizeof(dd)), *d = (dd *)calloc((size_t)L + 1, sizeof(dd));
    dd *g = (dd *)calloc((size_t)L * K + 1, sizeof(dd)), *z = (dd *)calloc((size_t)L + 1, sizeof(dd));
    double *scale = (double *)malloc(((size_t)L + 1) * sizeof(double));
    int *order = (int *)malloc(((size_t)L + 1) * sizeof(int));
    if (!Z || !Zh || !Zl || !Gm || !c || !l || !d || !g || !z || !scale || !order)
        return 1;
    for (int r = 0; r < nr; r++)
    {
        for (int i = 0; i < N; i++)
        {
            const int u = column[off[r] + P->id[eff[r]][i]];
            if (u >= 0)
                Z[(size_t)u * N + i] = 1.0;
        }
    }
    memcpy(Z + (size_t)L * N, X0, (size_t)N * K * sizeof(double));
    if (reference_dd(P, b, f, w, Z, C, Zh, Zl, iters, defect))
        return 1;
    free(Z);

    /* G[u][v] = the weighted sum of the projected indicator v over the rows
     * of level u, and the same of the projected columns */
    for (int r = 0; r < nr; r++)
    {
#pragma omp parallel for schedule(static)
        for (int v = 0; v < C; v++)
        {
            for (int i = 0; i < N; i++)
            {
                const int u = column[off[r] + P->id[eff[r]][i]];
                if (u < 0)
                    continue;
                const dd term = dd_mul(dd_from(w ? w[i] : 1.0),
                                       (dd){Zh[(size_t)v * N + i], Zl[(size_t)v * N + i]});
                dd *at = v < L ? &Gm[(size_t)u * L + v] : &c[(size_t)u * K + (v - L)];
                *at = dd_add(*at, term);
            }
        }
    }
    for (int t = 0; t < nl; t++)
    {
        if (column[t] >= 0)
            scale[column[t]] = 1.0 / sqrt(Wt[t].hi);
    }
    for (int u = 0; u < L; u++)
    {
        for (int v = 0; v <= u; v++)
        {
            dd sym = dd_add(Gm[(size_t)u * L + v], Gm[(size_t)v * L + u]);
            sym = dd_mul(sym, dd_from(0.5 * scale[u]));
            sym = dd_mul(sym, dd_from(scale[v]));
            Gm[(size_t)u * L + v] = Gm[(size_t)v * L + u] = sym;
        }
        order[u] = u;
    }
    int rank = 0;
    for (int j = 0; j < L; j++)
    {
        int best = j;
        for (int p = j + 1; p < L; p++)
        {
            if (Gm[(size_t)order[p] * L + order[p]].hi > Gm[(size_t)order[best] * L + order[best]].hi)
                best = p;
        }
        const int q = order[best];
        if (!(Gm[(size_t)q * L + q].hi > 1e-20))
            break;
        order[best] = order[j];
        order[j] = q;
        d[j] = Gm[(size_t)q * L + q];
        for (int p = j + 1; p < L; p++)
            l[(size_t)order[p] * L + j] = dd_div(Gm[(size_t)order[p] * L + q], d[j]);
        for (int p = j + 1; p < L; p++)
        {
            const int i = order[p];
            for (int s = j + 1; s < L; s++)
            {
                const int m = order[s];
                Gm[(size_t)i * L + m] =
                    dd_sub(Gm[(size_t)i * L + m], dd_mul(l[(size_t)i * L + j], Gm[(size_t)m * L + q]));
            }
        }
        rank = j + 1;
    }
    *held = L - rank;
    for (int k = 0; k < K; k++)
    {
        for (int j = 0; j < rank; j++)
        {
            const int q = order[j];
            dd acc = dd_mul(c[(size_t)q * K + k], dd_from(scale[q]));
            for (int t = 0; t < j; t++)
                acc = dd_sub(acc, dd_mul(l[(size_t)q * L + t], z[t]));
            z[j] = acc;
        }
        for (int j = rank; j-- > 0;)
        {
            const int q = order[j];
            dd acc = dd_div(z[j], d[j]);
            for (int t = j + 1; t < rank; t++)
                acc = dd_sub(acc, dd_mul(l[(size_t)order[t] * L + j], g[(size_t)order[t] * K + k]));
            g[(size_t)q * K + k] = acc;
        }
        for (int j = 0; j < rank; j++)
            g[(size_t)order[j] * K + k] = dd_mul(g[(size_t)order[j] * K + k], dd_from(scale[order[j]]));
    }

    /* r = M x - (M D) g */
#pragma omp parallel for schedule(static)
    for (int i = 0; i < N; i++)
    {
        for (int k = 0; k < K; k++)
        {
            dd acc = {Zh[(size_t)(L + k) * N + i], Zl[(size_t)(L + k) * N + i]};
            for (int j = 0; j < rank; j++)
            {
                const int u = order[j];
                acc = dd_sub(acc, dd_mul((dd){Zh[(size_t)u * N + i], Zl[(size_t)u * N + i]},
                                         g[(size_t)u * K + k]));
            }
            R[(size_t)k * N + i] = acc.hi + acc.lo;
        }
    }
    free(Wt);
    free(column);
    free(Zh);
    free(Zl);
    free(Gm);
    free(c);
    free(l);
    free(d);
    free(g);
    free(z);
    free(scale);
    free(order);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc < 9)
    {
        fprintf(stderr,
                "usage: benchmark_hdfe_coef design N K threads tolerance repeats weights methods "
                "[maxiter]\n");
        return 2;
    }
    const char *name = argv[1];
    int N = atoi(argv[2]);
    const int K = atoi(argv[3]);
    const int threads = atoi(argv[4]);
    const double tolerance = atof(argv[5]);
    const int repeats = atoi(argv[6]) < 64 ? atoi(argv[6]) : 64;
    const int weights = atoi(argv[7]);
    char methods[256];
    snprintf(methods, sizeof(methods), "%s", argv[8]);
    const int maxiter = argc > 9 ? atoi(argv[9]) : 16000;
    if (N < 1 || K < 1 || threads < 1 || repeats < 1)
        return 2;
#ifdef _OPENMP
    omp_set_dynamic(0);
    omp_set_num_threads(threads);
#endif
    /* as in the plugin: this thread polls the host for Break while a team
     * of the row-space paths works */
    ctools_cancel_begin(no_break);
    design P;
    if (design_make(&P, name, N))
    {
        fprintf(stderr, "unknown design %s\n", name);
        return 2;
    }
    N = P.N;
    double *w = NULL;
    /* weights of any range: the double-double reference and the light rows' errors */
    const int wide = P.G >= 2 && (weights >= 5 || P.w != NULL);
    int reference = 1; /* R holds one */
    if (weights || P.w)
    {
        const char *pl = getenv("BENCH_LIGHT");
        const double light = pl ? atof(pl) : 1e-13;
        w = (double *)malloc((size_t)N * sizeof(double));
        for (int i = 0; i < N; i++)
        {
            if (weights == 5)
            {
                const double share = uniform() < 0.1 ? light : 1.0;
                w[i] = share * (0.5 + uniform());
            }
            else if (weights == 6)
                w[i] = exp(-32.23619130191664 * uniform());
            else
                w[i] = !weights       ? 1.0
                       : weights == 1 ? 0.5 + uniform()
                       : weights == 2 ? exp(1.5 * normal())
                       : weights == 3 ? (uniform() < 0.6 ? 67108864.0 : 1.0)
                                      : (uniform() < 0.3 ? 0.0 : 1.0 + below(3));
            if (P.w)
                w[i] *= P.w[i];
        }
    }
    const size_t len = (size_t)N * K;
    double *X0 = (double *)malloc(len * sizeof(double));
    double *X = (double *)malloc(len * sizeof(double));
    double *R = (double *)malloc(len * sizeof(double));
    if (!X0 || !X || !R)
    {
        fprintf(stderr, "out of memory\n");
        return 1;
    }
    for (int k = 0; k < K; k++)
    {
        const double c0 = 0.37 * (k + 1), c1 = 0.91 * (k + 1), c2 = 0.53 * (k + 1);
        const double shift = (k % 3 == 2) ? 1000.0 : 0.0;
        for (int i = 0; i < N; i++)
        {
            double v = normal() + 0.7 * sin(c0 * P.id[0][i]) + 0.7 * cos(c1 * P.id[1][i]);
            if (P.G > 2)
                v += 0.5 * sin(c2 * P.id[2][i]);
            for (int g = 3; g < P.G; g++)
                v += 0.4 * cos(c2 * (g + 1) * P.id[g][i]);
            X0[(size_t)k * N + i] = v + shift * (1 + P.id[0][i] % 7);
        }
    }
    if (K > 1 && getenv("BENCH_ZERO_FIRST"))
        memset(X0, 0, (size_t)N * sizeof(*X0));
    if (getenv("BENCH_ZERO_COLUMN"))
    {
        const int column = atoi(getenv("BENCH_ZERO_COLUMN"));
        if (column < 1 || column > K)
            return 2;
        memset(X0 + (size_t)(column - 1) * N, 0, (size_t)N * sizeof(*X0));
    }
    if (getenv("BENCH_SCRAMBLE"))
    {
        /* the same design with the levels of every effect numbered by a fixed
         * random permutation: identifiers whose order says nothing about who
         * is connected to whom */
        uint64_t s = UINT64_C(0x2545F4914F6CDD1D);
        const int keep = atoi(getenv("BENCH_SCRAMBLE")) == 2;
        for (int g = 0; g < P.G; g++)
        {
            int *perm = (int *)malloc((size_t)P.nlev[g] * sizeof(int));
            if (!perm)
            {
                fprintf(stderr, "out of memory\n");
                return 1;
            }
            for (int l = 0; l < P.nlev[g]; l++)
                perm[l] = l;
            for (int l = P.nlev[g] - 1; l > 0; l--)
            {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                const int j = (int)(s % (uint64_t)(l + 1)), t = perm[l];
                perm[l] = perm[j];
                perm[j] = t;
            }
            for (int i = 0; i < N && !(keep && g == 0); i++)
                P.id[g][i] = perm[P.id[g][i]];
            free(perm);
        }
    }
    if (getenv("BENCH_SHUFFLE"))
    {
        for (int i = N - 1; i > 0; --i)
        {
            const int j = below(i + 1);
            for (int g = 0; g < P.G; ++g)
            {
                const int t = P.id[g][i];
                P.id[g][i] = P.id[g][j];
                P.id[g][j] = t;
            }
            for (int k = 0; k < K; ++k)
            {
                double *x = X0 + (size_t)k * N;
                const double t = x[i];
                x[i] = x[j];
                x[j] = t;
            }
            if (w)
            {
                const double t = w[i];
                w[i] = w[j];
                w[j] = t;
            }
        }
    }
    if (getenv("BENCH_GROUP_FIRST"))
    {
        /* Build the permutation independently of the solver. X is still
         * scratch here, before the reference or any timed projection. */
        int *next = calloc((size_t)P.nlev[0] + 1, sizeof(int));
        int *at = malloc((size_t)N * sizeof(int));
        int *ids = malloc((size_t)N * sizeof(int));
        if (!next || !at || !ids)
        {
            fprintf(stderr, "out of memory\n");
            return 1;
        }
        for (int i = 0; i < N; i++)
            next[P.id[0][i] + 1]++;
        for (int l = 1; l < P.nlev[0]; l++)
            next[l] += next[l - 1];
        for (int i = 0; i < N; i++)
            at[i] = next[P.id[0][i]]++;
        for (int g = 0; g < P.G; g++)
        {
            for (int i = 0; i < N; i++)
                ids[at[i]] = P.id[g][i];
            memcpy(P.id[g], ids, (size_t)N * sizeof(int));
        }
        for (int k = 0; k < K + (w != NULL); k++)
        {
            double *col = k < K ? X0 + (size_t)k * N : w;
            for (int i = 0; i < N; i++)
                X[at[i]] = col[i];
            memcpy(col, X, (size_t)N * sizeof(double));
        }
        free(ids);
        free(at);
        free(next);
    }
    printf("# %s N=%d K=%d G=%d levels=", name, N, K, P.G);
    for (int g = 0; g < P.G; g++)
        printf("%s%d", g ? "," : "", P.nlev[g]);
    printf(" threads=%d tol=%g weights=%d%s%s\n", threads, tolerance, weights,
           getenv("BENCH_SHUFFLE") ? " shuffled" : "",
           getenv("BENCH_GROUP_FIRST") ? " grouped-first" : "");

    HDFE_State S;
    if (P.G == 1)
    {
        /* reference: the level means in extended precision */
        long double *sum = (long double *)malloc((size_t)P.nlev[0] * sizeof(long double));
        long double *den = (long double *)malloc((size_t)P.nlev[0] * sizeof(long double));
        for (int k = 0; k < K; k++)
        {
            for (int l = 0; l < P.nlev[0]; l++)
                sum[l] = den[l] = 0.0L;
            for (int i = 0; i < N; i++)
            {
                const long double wi = w ? (long double)w[i] : 1.0L;
                sum[P.id[0][i]] += wi * (long double)X0[(size_t)k * N + i];
                den[P.id[0][i]] += wi;
            }
            for (int i = 0; i < N; i++)
            {
                const int l = P.id[0][i];
                R[(size_t)k * N + i] = (double)((long double)X0[(size_t)k * N + i] -
                                                (den[l] > 0 ? sum[l] / den[l] : 0.0L));
            }
        }
        free(sum);
        free(den);
        printf("# reference: level means, orth=%.2e\n", orthogonality(&P, R, K, w));
    }
    else if (getenv("BENCH_NOREF"))
    {
        memcpy(R, X0, len * sizeof(double));
        reference = 0;
    }
    else if (wide)
    {
        int iters = 0, held = 0;
        double defect = 0.0;
        const int failed = P.G == 2 ? reference_dd(&P, 0, 1, w, X0, K, R, NULL, &iters, &defect)
                                    : reference_dd_more(&P, w, X0, K, R, &iters, &defect, &held);
        if (failed == 1)
        {
            fprintf(stderr, "out of memory (reference)\n");
            return 1;
        }
        if (failed)
        {
            /* too many levels for the composition in double-double */
            memcpy(R, X0, len * sizeof(double));
            reference = 0;
            printf("# reference: none\n");
        }
        else
            printf("# reference: double-double, iters=%d defect=%.1e held=%d orth=%.2e\n", iters,
                   defect, held, orthogonality(&P, R, K, w));
    }
    else
    {
        /* reference: the strongest coefficient-space method at a tight tolerance */
        state_open(&S, &P, w, K, 1e-13, 200000, threads);
        memcpy(R, X0, len * sizeof(double));
        int kept = 0, most = 0;
        for (int g = 0; g < P.G; g++)
        {
            kept += P.nlev[g];
            if (P.nlev[g] > most)
                most = P.nlev[g];
        }
        kept -= most;
        const hdfe_coef_method m = kept <= 1000 ? HDFE_COEF_DENSE : HDFE_COEF_PCG_LAP;
        const HDFE_SolveResult r = hdfe_coef_partial_out(&S, R, N, K, m);
        printf("# reference: status=%d method=%d iters=%d orth=%.2e\n", (int)r.status, (int)m,
               (int)r.iterations, orthogonality(&P, R, K, w));
        state_close(&S);
    }
    state_open(&S, &P, w, K, tolerance, maxiter, threads);
    S.floor_any_weight_span = wide;

    for (char *m = strtok(methods, ","); m; m = strtok(NULL, ","))
    {
        double times[64];
        double ahead = 1e30, columns = 1e30;
        HDFE_SolveResult r = {0, 0, 0};
        const int retained = !strcmp(m, "plan");
        hdfe_coef_plan *plan = retained || !strcmp(m, "wideplan") ? hdfe_coef_plan_create() : NULL;
        if (retained && (!plan || !w || P.G < 2))
        {
            fprintf(stderr, "plan requires weights, two or more effects and a projection plan\n");
            return 2;
        }
        for (int rep = 0; rep < repeats; rep++)
        {
            memcpy(X, X0, len * sizeof(double));
            const double t0 = now();
            if (!strcmp(m, "map"))
                r = partial_out_columns_options(&S, X, N, K, 0, 1);
            else if (!strcmp(m, "map2"))
            {
                r = partial_out_columns_options(&S, X, N, K, 0, 1);
                if (!r.status)
                    r = partial_out_columns_options(&S, X, N, K, 0, 1);
            }
            else if (!strcmp(m, "wide2"))
            {
                r = partial_out_columns_wide(&S, X, N, K, threads, NULL, NULL, NULL);
                if (!r.status)
                    r = partial_out_columns_wide(&S, X, N, K, threads, NULL, NULL, NULL);
            }
            else if (!strcmp(m, "default"))
                r = partial_out_columns(&S, X, N, K, threads);
            else if (!strcmp(m, "prepared"))
            {
                struct hdfe_coef_prepared *prepared = partial_out_prepare(&S, K);
                const double t1 = now();
                r = partial_out_columns_prepared(&S, X, N, K, threads, prepared);
                const double t2 = now();
                partial_out_prepared_free(prepared);
                if (t1 - t0 < ahead)
                    ahead = t1 - t0;
                if (t2 - t1 < columns)
                    columns = t2 - t1;
            }
            else if (!strcmp(m, "wide") || !strcmp(m, "wideplan"))
                r = partial_out_columns_wide(&S, X, N, K, threads, plan, NULL, NULL);
            else if (retained)
            {
                int declined;
                hdfe_coef_plan_weights_id(plan, rep + 1);
                r = hdfe_coef_partial_out_plan(&S, plan, X, N, K, HDFE_COEF_AUTO, &declined);
                if (declined)
                {
                    fprintf(stderr, "plan declined these weights or effects\n");
                    return 2;
                }
            }
            else if (!strcmp(m, "auto"))
                r = hdfe_coef_partial_out(&S, X, N, K, HDFE_COEF_AUTO);
            else if (!strcmp(m, "dense"))
                r = hdfe_coef_partial_out(&S, X, N, K, HDFE_COEF_DENSE);
            else if (!strcmp(m, "pcg"))
                r = hdfe_coef_partial_out(&S, X, N, K, HDFE_COEF_PCG);
            else if (!strcmp(m, "lap"))
                r = hdfe_coef_partial_out(&S, X, N, K, HDFE_COEF_PCG_LAP);
            else
            {
                fprintf(stderr, "unknown method %s\n", m);
                return 2;
            }
            times[rep] = now() - t0;
        }
        uint64_t hash = 1469598103934665603ULL;
        for (size_t x = 0; x < len; x++)
        {
            uint64_t bits;
            memcpy(&bits, &X[x], 8);
            hash = (hash ^ bits) * 1099511628211ULL;
        }
        const double orth = orthogonality(&P, X, K, w);
        const double err = distance(X, R, len, w, N);
        double fastest = times[0];
        for (int rep = 1; rep < repeats; rep++)
        {
            if (times[rep] < fastest)
                fastest = times[rep];
        }
        qsort(times, (size_t)repeats, sizeof(double), by_value);
        printf("%-7s rc=%-3d min=%8.4f med=%8.4f iters=%-6d orth=%.1e err=%.1e hash=%016llx\n", m,
               (int)r.status, fastest, times[repeats / 2], (int)r.iterations, orth, err,
               (unsigned long long)hash);
        if (ahead < 1e30)
            printf("        ahead=%8.4f columns=%8.4f\n", ahead, columns);
        if (wide && reference)
        {
            /* the rows below 1e-6 of the heaviest, and the others */
            double heaviest = 0.0, worst = 0.0, sq = 0.0, size = 0.0, others = 0.0;
            long long light = 0;
            for (int i = 0; i < N; i++)
            {
                if (w[i] > heaviest)
                    heaviest = w[i];
            }
            for (size_t x = 0; x < len; x++)
            {
                const double wi = w[x % (size_t)N], e = fabs(X[x] - R[x]);
                if (!(wi > 0))
                    continue;
                if (wi < 1e-6 * heaviest)
                {
                    light++;
                    sq += e * e;
                    size += R[x] * R[x];
                    if (e > worst)
                        worst = e;
                }
                else if (e > others)
                    others = e;
            }
            printf("        light rows=%lld max|err|=%.1e rms|err|=%.1e (rms residual %.1e); "
                   "other rows max|err|=%.1e\n",
                   light / K, worst, light ? sqrt(sq / (double)light) : 0.0,
                   light ? sqrt(size / (double)light) : 0.0, others);
        }
        hdfe_coef_plan_free(plan);
        fflush(stdout);
    }
    state_close(&S);
    free(w);
    free(P.w);
    free(X0);
    free(X);
    free(R);
    for (int g = 0; g < 8; g++)
        free(P.id[g]);
    return 0;
}
