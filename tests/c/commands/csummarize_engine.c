/* ctools-test: own-includes
 * csummarize's engine (src/csummarize) on mock data, without Stata.
 *
 * Every result is compared bit for bit with a reference that follows
 * summarize's arithmetic one value at a time: double-double sums of rounded
 * terms, third and fourth powers added in the order of the data, percentiles
 * from a full sort. The mock data have missing values, ties, signed zeros and
 * wide ranges; sizes lie on both sides of the tile, chunk, worker and
 * bucketing thresholds. CS_KEEP_BYTES is small here, so the larger datasets
 * take their columns in turns. The bits of all results are folded into one
 * hash, which every platform, vector width (CTOOLS_FASTMATH_ISA) and number
 * of threads must reproduce.
 *
 * With CSE_FAULTS every allocation of one run fails in turn: the command
 * returns 920 and frees what it had. */
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if (defined(__x86_64__) || defined(__i386__)) && !defined(_WIN32)
#include <mm_malloc.h>
#endif

#ifdef CSE_FAULTS
static int calls, fail_at, alive;
static void *cse_malloc(size_t n)
{
    void *p = ++calls == fail_at ? NULL : malloc(n);
    alive += p != NULL;
    return p;
}
static void *cse_calloc(size_t n, size_t size)
{
    void *p = ++calls == fail_at ? NULL : calloc(n, size);
    alive += p != NULL;
    return p;
}
static void *cse_realloc(void *old, size_t n)
{
    void *p = ++calls == fail_at ? NULL : realloc(old, n);
    alive += p != NULL && !old;
    return p;
}
static void cse_free(void *p)
{
    alive -= p != NULL;
    free(p);
}
static void *cse_aligned(size_t n)
{
    return cse_malloc(n);
}
#include "ctools_alloc.h"
#define malloc cse_malloc
#define calloc cse_calloc
#define realloc cse_realloc
#define free cse_free
#undef ctools_cacheline_alloc
#define ctools_cacheline_alloc(n) cse_aligned(n)
#define ctools_aligned_free cse_free
#endif

#define CS_KEEP_BYTES ((size_t)1 << 20)
#include "csummarize/csummarize_impl.c"
#include "csummarize/csummarize_kernels.c"
#include "csummarize/csummarize_order.c"
#include "ctools_bygroups.c"
#include "ctools_expr.c"
#include "ctools_stata_rng.c"
#include "ctools_stata_math.c"
#include "ctools_fastmath.c"
#include "ctools_parse.c"
#undef malloc
#undef calloc
#undef realloc
#undef free

#define MISS 0x1p+1023
/* The bits of every result of main(); a change of the arithmetic changes it */
#define CSE_DIGEST 0x95ddd8f93d24a41cULL

/* What the plugin's other modules provide */
static int threads = 1;
int ctools_get_max_threads(void) { return threads; }
double ctools_timer_seconds(void) { return 0; }
void ctools_error_alloc(const char *module) { (void)module; }
int *ctools_io_ctools_read_strw_from_stata(size_t nvars)
{
    (void)nvars;
    return NULL;
}

/* ---- mock Stata: variables 1..COLS, then the weight, marker and key ------- */
enum
{
    COLS = 6,
    WEIGHT = COLS + 1,
    MARKER,
    KEY,
    TEXT,
    VARS = TEXT
};
static ST_plugin api;
ST_plugin *_stata_ = &api;
static double *data[VARS + 1];
static int nobs;
static char condition[64], columns[64], results_text[64];
static double *matrix;
static int matrix_rows, matrix_cols;

static ST_int m_nobs(void) { return nobs; }
static ST_int m_nvars(void) { return VARS; }
static ST_boolean m_isstr(ST_int v) { return v == TEXT; }
static ST_boolean m_isstrl(ST_int v)
{
    (void)v;
    return 0;
}
static ST_retcode m_vdata(ST_int v, ST_int row, ST_double *out)
{
    assert(v >= 1 && v < TEXT && row >= 1 && row <= nobs);
    *out = data[v][row - 1];
    return 0;
}
static ST_retcode m_use(char *name, char *out, ST_int size)
{
    const char *text = !strcmp(name, "___cs_if")        ? condition
                       : !strcmp(name, "___cs_vars")    ? "a b c d e f"
                       : !strcmp(name, "___cs_columns") ? columns
                       : !strcmp(name, "___cs_matrix")  ? "M"
                                                        : "";
    snprintf(out, (size_t)size, "%s", text);
    return 0;
}
static ST_retcode m_save(char *name, char *text)
{
    if (!strcmp(name, "___cs_results"))
        snprintf(results_text, sizeof(results_text), "%s", text);
    return 0;
}
static ST_int m_rows(char *name) { return strcmp(name, "M") ? 0 : matrix_rows; }
static ST_int m_cols(char *name) { return strcmp(name, "M") ? 0 : matrix_cols; }
static ST_retcode m_store(char *name, ST_int row, ST_int col, ST_double v)
{
    assert(!strcmp(name, "M") && row >= 1 && row <= matrix_rows && col >= 1 && col <= matrix_cols);
    matrix[(size_t)(row - 1) * matrix_cols + col - 1] = v;
    return 0;
}
static ST_retcode m_message(char *s)
{
    (void)s;
    return 0;
}

/* ---- data ----------------------------------------------------------------- */
static uint64_t state;
static uint64_t next(void)
{
    uint64_t z = state += UINT64_C(0x9e3779b97f4a7c15);
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}
static double uniform(void) { return (double)(next() >> 11) * 0x1p-53; }

static void make_data(int n)
{
    nobs = n;
    state = (uint64_t)n;
    for (int v = 1; v < TEXT; v++)
        data[v] = realloc(data[v], (size_t)n * sizeof(double));
    for (int i = 0; i < n; i++)
    {
        double u = uniform();
        /* Sequence the draws explicitly so GCC and Clang use the same data. */
        const double a = uniform();
        const double b = uniform();
        const double c = uniform();
        data[1][i] = (a + b + c - 1.5) * 3;
        const double fraction = uniform() - .5;
        data[2][i] = ldexp(fraction, (int)(uniform() * 200) - 100);
        data[3][i] = floor(uniform() * 7) - 3;
        data[4][i] = u < .3 ? MISS : u < .5 ? MISS + 0x1p+1011 : uniform() * 1e6;
        data[5][i] = u < .5 ? 0.0 : -0.0;
        data[6][i] = u < .98 ? MISS : 1e9 + uniform();
        u = uniform();
        data[WEIGHT][i] = u < .1 ? 0 : u < .15 ? MISS : ceil(uniform() * 5) / 4;
        data[MARKER][i] = uniform() < .7;
        data[KEY][i] = i < n / 2 ? 0 : (double)(i / 9);
    }
}

/* ---- the reference --------------------------------------------------------- */
typedef struct
{
    double x, w;
} pair;
static int by_value(const void *a, const void *b)
{
    double x = ((const pair *)a)->x, y = ((const pair *)b)->x;
    return (x > y) - (x < y);
}

/* results of the pairs in data order, in the columns of the result matrix */
static void reference(const pair *in, int n, int wtype, int detail, int meanonly, double *r)
{
    static const int pct[] = {1, 5, 10, 25, 50, 75, 90, 95, 99};
    for (int k = 0; k < CS_R_DETAIL; k++)
        r[k] = MISS;
    r[CS_R_N] = r[CS_R_SUMW] = r[CS_R_SUM] = 0;
    if (!n)
        return;
    dd_real sum = {0, 0}, weight = {0, 0}, square = {0, 0};
    double m3 = 0, m4 = 0;
    pair *a = malloc((size_t)n * sizeof(*a));
    for (int i = 0; i < n; i++)
    {
        a[i] = in[i];
        sum = dd_add_d(sum, in[i].w * in[i].x);
        weight = dd_add_d(weight, in[i].w);
    }
    qsort(a, (size_t)n, sizeof(*a), by_value);
    double W = weight.hi, N = wtype == CS_FWEIGHT ? W : n, mean = sum.hi / W;
    r[CS_R_N] = N;
    r[CS_R_SUMW] = W;
    r[CS_R_SUM] = sum.hi;
    r[CS_R_MEAN] = mean;
    r[CS_R_MIN] = a[0].x;
    r[CS_R_MAX] = a[n - 1].x;
    for (int i = 0; i < n; i++)
    {
        double d = in[i].x - mean, t = detail ? in[i].w * d * d : in[i].w * (d * d);
        square = dd_add_d(square, t);
        m3 += in[i].w * d * d * d;
        m4 += in[i].w * d * d * d * d;
    }
    double m2 = square.hi / W, var = MISS;
    if (detail || wtype == CS_AWEIGHT)
        var = N > 1 ? m2 * (N / (N - 1)) : MISS;
    else if (W != 1 && (n > 1 || wtype != CS_IWEIGHT))
        var = square.hi / (W - 1);
    if (!meanonly)
    {
        r[CS_R_VAR] = var;
        r[CS_R_SD] = var >= 0 && var < MISS ? sqrt(var) : MISS;
    }
    if (detail)
    {
        if (m2 > 0)
        {
            r[CS_R_SKEWNESS] = m3 / W / sqrt(m2 * m2 * m2);
            r[CS_R_KURTOSIS] = m4 / W / (m2 * m2);
        }
        for (int p = 0; p < 9; p++)
        {
            double P = W * pct[p] / 100.0, tol = wtype ? 1e-7 * W : 0, cum = 0;
            int i = 0;
            for (;; i++)
            {
                cum += a[i].w;
                if (cum >= P - tol || i == n - 1)
                    break;
            }
            r[CS_R_P1 + p] = fabs(cum - P) <= tol && i < n - 1 ? (a[i].x + a[i + 1].x) / 2 : a[i].x;
        }
        for (int j = 0; j < 4 && j < n; j++)
        {
            r[CS_R_LOW + j] = a[j].x;
            r[CS_R_HIGH + 3 - j] = a[n - 1 - j].x;
        }
    }
    free(a);
}

/* ---- comparison ------------------------------------------------------------ */
static uint64_t digest = UINT64_C(1469598103934665603);
static double cell(int row, int field) { return matrix[(size_t)row * matrix_cols + field]; }

static void compare(int row, const double *want, int fields, const char *what)
{
    for (int f = 0; f < fields; f++)
    {
        double got = cell(row, f);
        /* the sign of a zero extreme depends on which zero comes first */
        if (memcmp(&got, &want[f], sizeof(got)) && !(got == 0 && want[f] == 0))
        {
            fprintf(stderr, "%s, n %d, row %d, field %d: %a, reference %a\n", what, nobs, row, f,
                    got, want[f]);
            abort();
        }
        got += 0.0;
        uint64_t bits;
        memcpy(&bits, &got, sizeof(bits));
        digest = (digest ^ bits) * UINT64_C(1099511628211);
        digest ^= digest >> 29;
    }
}

static int command(const char *options, int rows, int fields)
{
    char text[256];
    matrix_rows = rows;
    matrix_cols = fields;
    matrix = realloc(matrix, (size_t)rows * fields * sizeof(double));
    snprintf(text, sizeof(text), "run %s rows=%d", options, rows);
    return csummarize_main(text);
}

/* The six columns, all observations selected by keep, rows lo..hi */
static int collect(int col, int lo, int hi, int wtype, int marked, int positive, pair *out)
{
    int n = 0;
    for (int i = lo; i <= hi; i++)
    {
        double x = data[col][i], w = wtype ? data[WEIGHT][i] * (wtype == CS_FWEIGHT ? 4 : 1) : 1;
        if (x >= MISS || w >= MISS || w == 0 || (marked && !data[MARKER][i]) ||
            (positive && !(data[1][i] > 0)))
            continue;
        out[n++] = (pair){x, w};
    }
    return n;
}

static void check_all(int n)
{
    static const char *const names[] = {"none", "aweight", "fweight", "iweight"};
    pair *p = malloc(((size_t)n + 1) * sizeof(*p));
    double want[CS_R_DETAIL];
    char options[128];
    make_data(n);
    for (int mode = 0; mode < 3; mode++) /* plain, detail, meanonly */
        for (int wtype = 0; wtype < 4; wtype++)
            for (int sample = 0; sample < 3; sample++) /* all, a marker, a condition */
            {
                if (mode == 1 && wtype == CS_IWEIGHT)
                    continue;
                const int fields = mode == 1 ? CS_R_DETAIL : CS_R_PLAIN;
                for (int i = 0; wtype == CS_FWEIGHT && i < n; i++)
                    if (data[WEIGHT][i] < MISS)
                        data[WEIGHT][i] *= 4;
                snprintf(options, sizeof(options), "%s cols=%d wtype=%s %s %s",
                         mode == 1 ? "detail" : mode == 2 ? "meanonly" : "", COLS, names[wtype],
                         wtype ? "weight=7" : "", sample == 1 ? "marker=8" : "");
                strcpy(condition, sample == 2 ? "a > 0" : "");
                assert(!command(options, COLS, fields));
                for (int i = 0; wtype == CS_FWEIGHT && i < n; i++)
                    if (data[WEIGHT][i] < MISS)
                        data[WEIGHT][i] /= 4;
                for (int c = 1; c <= COLS; c++)
                {
                    int m = collect(c, 0, n - 1, wtype, sample == 1, sample == 2, p);
                    reference(p, m, wtype, mode == 1, mode == 2, want);
                    compare(c - 1, want, fields, options);
                }
            }
    condition[0] = 0;
    /* products of variables and indicators: a, 1[c==2], a*b, 1[c==1]*a*d */
    strcpy(columns, "1 3=2 1*2 3=1*1*4");
    assert(!command("detail cols=4 wtype=none columns=17", 4, CS_R_DETAIL));
    columns[0] = 0;
    for (int c = 0; c < 4; c++)
    {
        int m = 0;
        for (int i = 0; i < n; i++)
        {
            double a = data[1][i], b = data[2][i], k = data[3][i], d = data[4][i];
            double x = c == 0 ? a : c == 1 ? k == 2 : c == 2 ? a * b : d >= MISS ? MISS : (k == 1) * a * d;
            if (x < MISS)
                p[m++] = (pair){x, 1};
        }
        reference(p, m, 0, 1, 0, want);
        compare(c, want, CS_R_DETAIL, "products");
    }
    /* by-groups: one of half the rows, then groups of nine; more results than
     * the matrix holds, the rest fetched */
    assert(!command("detail cols=2 first=3 wtype=aweight weight=7 by=1 bypos=9", 5, CS_R_DETAIL));
    const int total = atoi(results_text);
    int row = 0;
    for (int lo = 0; lo < n;)
    {
        int hi = lo;
        while (hi + 1 < n && data[KEY][hi + 1] == data[KEY][lo])
            hi++;
        for (int c = 3; c <= 4; c++, row++)
        {
            if (row >= 5)
            {
                char fetch[64];
                snprintf(fetch, sizeof(fetch), "fetch from=%d rows=1", row + 1);
                assert(!csummarize_main(fetch));
            }
            int m = collect(c, lo, hi, CS_AWEIGHT, 0, 0, p);
            reference(p, m, CS_AWEIGHT, 1, 0, want);
            compare(row < 5 ? row : 0, want, CS_R_DETAIL, "by-groups");
        }
        lo = hi + 1;
    }
    assert(row == total);
    csummarize_cleanup_state();
    free(p);
}

static void check_refusals(void)
{
    make_data(1000);
    /* the first weight that is not allowed decides */
    data[WEIGHT][500] = -1;
    assert(command("cols=6 wtype=aweight weight=7", 6, CS_R_PLAIN) == 402);
    assert(command("cols=6 wtype=iweight weight=7", 6, CS_R_PLAIN) == 0);
    for (int i = 0; i < 1000; i++)
        data[WEIGHT][i] = i == 700 ? .5 : i == 800 ? -1 : 1;
    assert(command("cols=6 wtype=fweight weight=7", 6, CS_R_PLAIN) == 401);
    data[WEIGHT][300] = -2;
    assert(command("cols=6 wtype=fweight weight=7", 6, CS_R_PLAIN) == 402);
    /* malformed calls */
    assert(command("cols=0 wtype=none", 1, CS_R_PLAIN) == 198);
    assert(command("cols=11 wtype=none", 1, CS_R_PLAIN) == 198);
    assert(command("cols=1 wtype=aweight", 1, CS_R_PLAIN) == 198);
    assert(command("cols=1 wtype=none marker=10", 1, CS_R_PLAIN) == 198);
    assert(command("cols=1 wtype=none by=2 bypos=9", 1, CS_R_PLAIN) == 198);
    assert(csummarize_main("fetch from=1 rows=1") == 198);
    assert(csummarize_main("nothing") == 198);
    /* a list of columns that is not the length announced */
    strcpy(columns, "1 3=2 1*2");
    assert(command("cols=3 wtype=none columns=12", 3, CS_R_PLAIN) == 198);
    assert(command("cols=3 wtype=none columns=5", 3, CS_R_PLAIN) == 198);
    assert(command("cols=4 wtype=none columns=9", 4, CS_R_PLAIN) == 198);
    columns[0] = 0;
    /* a string variable has no observations */
    assert(!command("cols=2 first=9 wtype=none", 2, CS_R_PLAIN));
    assert(cell(0, CS_R_N) == 1000 && cell(1, CS_R_N) == 0 && cell(1, CS_R_MEAN) == MISS);
    /* Break */
    ctools_cancel_request();
    assert(command("cols=6 wtype=none", 6, CS_R_PLAIN) == 1);
    assert(command("detail cols=6 wtype=none", 6, CS_R_DETAIL) == 1);
    assert(command("cols=6 wtype=none by=1 bypos=9", 6, CS_R_PLAIN) == 1);
    ctools_cancel_end();
}

int main(void)
{
    api.nobs = m_nobs;
    api.nvars = api.nvar = m_nvars;
    api.isstr = m_isstr;
    api.isstrl = m_isstrl;
    api.vdata = api.safevdata = m_vdata;
    api.macuse = m_use;
    api.macresave = m_save;
    api.rowsof = m_rows;
    api.colsof = m_cols;
    api.matstore = api.safematstore = m_store;
    api.spouterr = api.spoutsml = m_message;
    api.missval = MISS;
#ifdef CSE_FAULTS
    make_data(9000);
    static const char *const runs[] = {
        "cols=6 wtype=aweight weight=7", "detail cols=6 wtype=aweight weight=7",
        "detail cols=6 wtype=none", "detail cols=2 first=3 wtype=aweight weight=7 by=1 bypos=9"};
    int failures = 0;
    for (int k = 0; k < 4; k++)
        for (int with_if = 0; with_if < 2; with_if++)
        {
            strcpy(condition, with_if ? "a > 0" : "");
            fail_at = calls = 0;
            assert(!command(runs[k], 4, k ? CS_R_DETAIL : CS_R_PLAIN));
            csummarize_cleanup_state();
            assert(!alive);
            for (int count = calls, at = 1; at <= count; at++, failures++)
            {
                fail_at = at;
                calls = 0;
                int rc = command(runs[k], 4, k ? CS_R_DETAIL : CS_R_PLAIN);
                csummarize_cleanup_state();
                if (rc != 920 || alive)
                {
                    fprintf(stderr, "%s: allocation %d: rc %d, %d blocks left\n", runs[k], at, rc,
                            alive);
                    return 1;
                }
            }
        }
    printf("csummarize: %d allocation failures return 920\n", failures);
#else
    static const int sizes[] = {1, 2, 3, 4, 5, 7, 8, 9, 63, 255, 256, 257, 1000, 8191, 8193, 30000, 140000};
#ifdef _OPENMP
    static const int teams[] = {1, 3, 8};
#else
    static const int teams[] = {1};
#endif
    for (size_t t = 0; t < sizeof(teams) / sizeof(*teams); t++)
    {
        threads = teams[t];
        digest = UINT64_C(1469598103934665603);
        for (size_t k = 0; k < sizeof(sizes) / sizeof(*sizes); k++)
            check_all(sizes[k]);
        check_refusals();
        printf("csummarize: %d threads, %d lanes, digest %016llx\n", threads, ctools_fm_lanes(),
               (unsigned long long)digest);
        if (digest != CSE_DIGEST)
            return 1;
    }
#endif
    for (int v = 1; v < TEXT; v++)
        free(data[v]);
    free(matrix);
    return 0;
}
