/*
 * cregress_impl.c
 *
 * Linear regression by least squares, as Stata's regress, and with one
 * absorbed categorical variable, as areg. The ado file (cregress.ado) marks
 * the sample, expands factor variables and posts what this file returns.
 *
 * The fit, in order:
 *   1. Load each source variable once (the dependent variable, the
 *      regressors, the variables of i.f indicators), then the absorbed
 *      variable, the cluster variable and the weight, selected by the sample
 *      marker. With plain numeric inputs the ado leaves the missing values
 *      to this load (__cregress_screen): their rows are dropped and marked 0
 *      (hdfe_screen_missing), and without if, in or by the load also writes
 *      the marker's 1s and applies mark's weight rules, so no Stata pass
 *      reads the data first.
 *   2. Weighted means of every column, each a compensated sum over fixed
 *      blocks of rows added in order, so the result does not depend on the
 *      thread count (creg_column_sums(), cregress_cross.c).
 *   3. The design D (K columns of N rows, y first; an array of column
 *      pointers): every column less its mean when the model has a constant,
 *      less its group mean with an absorbed variable, the values themselves
 *      otherwise. A variable's own column whose variable no other column
 *      reads is formed in place of its loaded values; indicators of i.f
 *      terms and variables read twice get columns of their own. Unless the
 *      design is structured (cregress_factor.h: without absorb(), at least
 *      CREG_STRUCT_MIN indicators): then D holds the other columns and every
 *      step takes the indicators by level of f.
 *   4. Compensated cross products of D (creg_cross_cols(), cregress_cross.c):
 *      the fast arrangement first, again error-free when the sweep omits a
 *      regressor or a variance inflation passes CREG_FAST_VIF. With a
 *      constant and nothing absorbed their diagonal gives the centered sums
 *      of squares.
 *   5. Collinearity as regress judges it: the sweep generalized inverse of
 *      the regressors' cross products, pivoting on the largest remaining
 *      diagonal (ctools_invsym), or in order when the model has factor
 *      variables (ctools_invsym_ordered, as _rmcoll); a regressor whose
 *      diagonal of the inverse is zero is omitted. The kept block of that
 *      inverse is (X'WX)^-1.
 *   6. Coefficients, residuals and the sums of squares; then the covariance:
 *      OLS, or HC1, HC2, HC3 and one-way clusters as a sandwich of the
 *      centered regressors and the constant (the structured code, with
 *      creg_layout_dense() for a design without indicators by level), its
 *      meat from the fast cross products; its rank and the model test.
 *
 * Weights: aweights and pweights (and iweights with a robust or clustered
 * covariance, as regress) are scaled to sum to the number of observations;
 * fweights and iweights otherwise enter as they are. Index conventions:
 * rows and columns are zero-based C indices; absorbed groups and cluster
 * ids from creg_level_ids() are one-based, numbered in order of first
 * appearance.
 *
 * Part of the ctools Stata plugin suite.
 */

#include "cregress_impl.h"
#include "cregress_cross.h"
#include "cregress_factor.h"
#include "../ctools_config.h"
#include "../ctools_matrix.h"
#include "../ctools_ols.h"
#include "../ctools_parse.h"
#include "../ctools_release.h"
#include "../ctools_runtime.h"
#include "../ctools_spi.h"
#include "../ctools_threads.h"
#include "../ctools_types.h"
#include "../hdfe/hdfe_missing.h"
#include "../hdfe/hdfe_remap.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/* Rows per block of the compensated column sums: the blocks are fixed by N
 * alone and added in order, so a sum is the same at every thread count */
#define CREG_BLOCK 65536
/* Rows per block of the residual pass (its buffer stays in the cache) */
#define CREG_RBLOCK 8192
/* Below this many row-columns the passes run on one thread */
#define CREG_PARALLEL 200000.0
/* Iterative refinement of the coefficients above this variance inflation
 * (diag(S) diag(S^-1)): about four of sixteen digits lost in the sweep */
#define CREG_REFINE_VIF 1e4
/* The fast cross products serve below this variance inflation (and when no
 * regressor is omitted): their error is some 1e-15 of the columns' scale at
 * worst (about 1e-19 on random data), so the coefficients and covariances
 * keep about nine digits there, and refinement (CREG_REFINE_VIF) restores
 * the coefficients */
#define CREG_FAST_VIF 1e6
/* regress sets a residual sum of squares at most this share of the total
 * sum of squares to zero (between 9e-15 and 1.6e-14 in regress 19.5) */
#define CREG_RSS_FLOOR 1e-14
/* Indicator columns (i.f) at least, for their cross products by level
 * (cregress_factor.h) in place of the dense ones */
#define CREG_STRUCT_MIN 3
/* With clusters, a structured design keeps each factor's scores by cluster
 * and level: at most this many such cells per factor */
#define CREG_STRUCT_CLUSTER_CELLS ((size_t)1 << 24)
/* Rows per tile of the leverages */
#define CREG_LTILE 512
/* fitstart overlaps the computation with Stata's e(sample) pass only from
 * this many loaded row-columns (N K): below it the thread, the second call
 * and the repost (about 0.1 ms) cost more than the computation they hide.
 * Measured on an M4 Pro: 20000 rows of 6 columns 2-3% slower overlapped,
 * 50000 rows 2-4% faster, 10000 rows of 151 columns 12-17% faster. */
#define CREG_OVERLAP_MIN 250000.0
/* The job's loaded data and weights go to the release helper from this
 * many bytes; smaller ones are freed at once, which costs less than
 * starting the helper's thread */
#define CREG_RELEASE_MIN ((size_t)8 << 20)
/* log(2 pi), for the log likelihoods */
#define CREG_LN2PI 1.8378770664093454836

enum
{
    CREG_W_NONE = 0,
    CREG_W_AW = 1,
    CREG_W_FW = 2,
    CREG_W_PW = 3,
    CREG_W_IW = 4
};

enum
{
    CREG_VCE_OLS = 0,
    CREG_VCE_ROBUST = 1,
    CREG_VCE_HC2 = 2,
    CREG_VCE_HC3 = 3,
    CREG_VCE_CLUSTER = 4
};

typedef struct
{
    ST_int K;         /* columns: the dependent variable, then the regressors */
    ST_int nsrc;      /* source variables, first in the plugin varlist */
    ST_int *src;      /* K: source variable of each column (0-based) */
    ST_double *level; /* K: the level a column indicates, or -1 for the variable itself */
    int cons;         /* the model has a constant (the plugin adds it) */
    int hascons;      /* the regressors span a constant (regress's hascons) */
    int tsscons;      /* total sum of squares about the mean without a constant */
    int wtype;        /* CREG_W_* */
    int vce;          /* CREG_VCE_* */
    int absorb;       /* one absorbed variable after the sources */
    int cluster;      /* the cluster variable after it */
    int mse1;         /* the variance of the errors set to one */
    int absorbtest;   /* areg's F test of the absorbed indicators */
    int ordered;      /* collinearity by an ordered sweep (factor variables present) */
    int projection;   /* areg's alternating-projections route (clusters other than absvar) */
    int screen;       /* CREG_SCREEN_*: rows with a missing value left to the load */
    int levelcheck;   /* the i.f levels were found before that screen: check they remain */
    int verbose;
} creg_input;

/* __cregress_screen: what the marker (the last plugin variable) holds */
enum
{
    CREG_SCREEN_NONE = 0, /* the sample: the ado marked out the missing values */
    CREG_SCREEN_DROP = 1, /* if, in, weights and by only: rows with a missing input drop out */
    CREG_SCREEN_FILL = 2  /* not filled yet: the load writes 1, the weight rules, then as DROP */
};

static void creg_input_free(creg_input *in)
{
    free(in->src);
    free(in->level);
    in->src = NULL;
    in->level = NULL;
}

static ST_retcode creg_scalar(const char *name, ST_double *value)
{
    if (SF_scal_use((char *)name, value) != 0 || !(*value < SV_missval))
    {
        ctools_error("cregress", "missing setting %s", name);
        return 198;
    }
    return 0;
}

static ST_retcode creg_read_input(creg_input *in)
{
    ST_double v;
    ST_retcode rc;
    memset(in, 0, sizeof(*in));
#define CREG_READ(field, name)                                                                     \
    do                                                                                             \
    {                                                                                              \
        if ((rc = creg_scalar(name, &v)))                                                          \
            return rc;                                                                             \
        in->field = (int)v;                                                                        \
    } while (0)
    CREG_READ(K, "__cregress_K");
    CREG_READ(nsrc, "__cregress_nsrc");
    CREG_READ(cons, "__cregress_cons");
    CREG_READ(hascons, "__cregress_hascons");
    CREG_READ(tsscons, "__cregress_tsscons");
    CREG_READ(wtype, "__cregress_wtype");
    CREG_READ(vce, "__cregress_vce");
    CREG_READ(absorb, "__cregress_absorb");
    CREG_READ(cluster, "__cregress_cluster");
    CREG_READ(mse1, "__cregress_mse1");
    CREG_READ(absorbtest, "__cregress_absorbtest");
    CREG_READ(verbose, "__cregress_verbose");
    CREG_READ(ordered, "__cregress_ordered");
    CREG_READ(projection, "__cregress_projection");
    CREG_READ(screen, "__cregress_screen");
#undef CREG_READ
    if (SF_scal_use("__cregress_levelcheck", &v) == 0 && v == 1)
        in->levelcheck = 1;
    if (in->K < 1 || in->K > 46340 || in->nsrc < 1 || in->nsrc > in->K || in->wtype < 0 ||
        in->wtype > 4 || in->vce < 0 || in->vce > 4 || (in->vce == CREG_VCE_CLUSTER) != in->cluster ||
        in->screen < CREG_SCREEN_NONE || in->screen > CREG_SCREEN_FILL)
    {
        ctools_error("cregress", "invalid settings");
        return 198;
    }
    in->src = (ST_int *)malloc((size_t)in->K * sizeof(ST_int));
    in->level = (ST_double *)malloc((size_t)in->K * sizeof(ST_double));
    if (!in->src || !in->level)
        return 920;
    /* __cregress_cols: row 1 the source variable of each column (1-based),
     * row 2 the level it indicates or -1 */
    for (ST_int k = 0; k < in->K; k++)
    {
        ST_double s, l;
        if (SF_mat_el("__cregress_cols", 1, k + 1, &s) != 0 ||
            SF_mat_el("__cregress_cols", 2, k + 1, &l) != 0 || !(s >= 1 && s <= in->nsrc) ||
            s != floor(s) || !(l >= -1 && l < 1e15) || l != floor(l) || (k == 0 && l >= 0))
        {
            ctools_error("cregress", "invalid column specification");
            return 198;
        }
        in->src[k] = (ST_int)s - 1;
        in->level[k] = l;
    }
    return 0;
}

/* Neumaier's compensated addition of v to (s, c) */
static inline void creg_add(ST_double *s, ST_double *c, ST_double v)
{
    const ST_double t = *s + v;
    if (fabs(*s) >= fabs(v))
        *c += (*s - t) + v;
    else
        *c += (v - t) + *s;
    *s = t;
}

static inline ST_double creg_value(const ST_double *x, ST_double level, ST_int i)
{
    return level >= 0 ? (x[i] == level ? 1.0 : 0.0) : x[i];
}

static inline ST_int creg_nblocks(ST_int N, ST_int block)
{
    return N / block + (N % block != 0);
}

/* The blocks' (s, c) pairs of nc columns added in order: out[k] */
static void creg_blocks_total(const ST_double *part, ST_int nc, ST_int nb, ST_double *out)
{
    for (ST_int k = 0; k < nc; k++)
    {
        dd_real tot = {0.0, 0.0};
        for (ST_int b = 0; b < nb; b++)
        {
            const ST_double *p = part + 2 * ((size_t)k * nb + b);
            tot = dd_add_d(dd_add_d(tot, p[0]), p[1]);
        }
        out[k] = tot.hi + tot.lo;
    }
}

/* Chunks of rows of the group sums: at most CREG_GCHUNKS, each at least
 * CREG_BLOCK rows, and their tables within CREG_GBUDGET bytes. They depend
 * on N, G and the number of columns alone. */
#define CREG_GCHUNKS 32
#define CREG_GBUDGET ((size_t)1 << 28)

/*
 * Group sums for an absorbed variable: gsum[k * G + g - 1] =
 * sum over rows of level g of w_i * v_ik for every column k, and with
 * counts (G) the sums of the weights. Each column's rows go in a fixed
 * number of chunks of consecutive rows, every chunk with its own table of
 * compensated sums (two-sum: the addition's exact error); the columns and
 * chunks run in parallel and the chunks' tables are added in order in
 * double-double. Returns 0 or 920.
 */
static ST_retcode creg_group_sums(const ST_double *const *cols, const ST_double *level,
                                  ST_int nc, const ST_double *w, ST_int N, const ST_int *lv,
                                  ST_int G, ST_double *gsum, ST_double *counts)
{
    const ST_int tasks = nc + (counts != NULL);
    const size_t table = 2 * (size_t)G * sizeof(ST_double);
    ST_int nch = N / CREG_BLOCK;
    if (nch > CREG_GCHUNKS)
        nch = CREG_GCHUNKS;
    while (nch > 1 && (size_t)nch * tasks * table > CREG_GBUDGET)
        nch /= 2;
    if (nch < 1)
        nch = 1;
    /* part[(k * nch + ch) * 2G ...]: (s, c) per group */
    ST_double *part = (ST_double *)calloc((size_t)tasks * nch * 2 * (size_t)G, sizeof(ST_double));
    if (!part)
        return 920;
    const long long units = (long long)tasks * nch;
    long long u;
#pragma omp parallel for schedule(dynamic, 1) if (units > 1 && (double)N * tasks > CREG_PARALLEL)
    for (u = 0; u < units; u++)
    {
        const ST_int k = (ST_int)(u / nch), ch = (ST_int)(u % nch);
        const ST_int lo = (ST_int)(((long long)ch * N) / nch);
        const ST_int hi = (ST_int)(((long long)(ch + 1) * N) / nch);
        ST_double *sc = part + (size_t)u * 2 * G;
        const ST_double *x = k < nc ? cols[k] : NULL;
        const ST_double lev = k < nc ? level[k] : -1.0;
        for (ST_int i = lo; i < hi; i++)
        {
            ST_double v = x ? creg_value(x, lev, i) : 1.0;
            if (w)
                v = x ? v * w[i] : w[i];
            ST_double *p = sc + 2 * (size_t)(lv[i] - 1);
            const ST_double t = p[0] + v;
            const ST_double z = t - p[0];
            p[1] += (p[0] - (t - z)) + (v - z);
            p[0] = t;
        }
    }
    ST_int k;
#pragma omp parallel for schedule(static) if (tasks > 1 && (double)G * tasks * nch > CREG_PARALLEL)
    for (k = 0; k < tasks; k++)
    {
        ST_double *out = k < nc ? gsum + (size_t)k * G : counts;
        for (ST_int g = 0; g < G; g++)
        {
            dd_real a = {0.0, 0.0};
            for (ST_int ch = 0; ch < nch; ch++)
            {
                const ST_double *p = part + ((size_t)k * nch + ch) * 2 * G + 2 * (size_t)g;
                a = dd_add_d(dd_add_d(a, p[0]), p[1]);
            }
            out[g] = a.hi + a.lo;
        }
    }
    free(part);
    return 0;
}

/* Column k of D: the column's values less shift[k] (shift NULL: zero), or
 * less the mean of the row's group (gmean, G per column, with lv). Rows in
 * parallel. D[k] may be cols[k] itself (the column centered in place). */
static void creg_build(const ST_double *const *cols, const ST_double *level, ST_int K, ST_int N,
                       const ST_double *shift, const ST_double *gmean, const ST_int *lv, ST_int G,
                       ST_double *const *D)
{
    if (gmean)
    {
        /* within: row blocks with every column, so the rows' groups are
         * read once (from the cache) for all the columns */
        const ST_int nbw = creg_nblocks(N, CREG_RBLOCK);
        ST_int bw;
#pragma omp parallel for schedule(static) if (nbw > 1 && (double)N * K > CREG_PARALLEL)
        for (bw = 0; bw < nbw; bw++)
        {
            const ST_int lo = bw * CREG_RBLOCK;
            const ST_int hi = (N - lo < CREG_RBLOCK) ? N : lo + CREG_RBLOCK;
            for (ST_int k = 0; k < K; k++)
            {
                const ST_double *x = cols[k];
                const ST_double lev = level[k];
                const ST_double *gm = gmean + (size_t)k * G;
                ST_double *d = D[k];
                for (ST_int i = lo; i < hi; i++)
                    d[i] = creg_value(x, lev, i) - gm[lv[i] - 1];
            }
        }
        return;
    }
    const ST_int nb = creg_nblocks(N, CREG_BLOCK);
    const long long tasks = (long long)K * nb;
    long long t;
#pragma omp parallel for schedule(static) if (tasks > 1 && (double)N * K > CREG_PARALLEL)
    for (t = 0; t < tasks; t++)
    {
        const ST_int k = (ST_int)(t / nb), b = (ST_int)(t % nb);
        const ST_int lo = b * CREG_BLOCK;
        const ST_int hi = (N - lo < CREG_BLOCK) ? N : lo + CREG_BLOCK;
        const ST_double *x = cols[k];
        const ST_double lev = level[k];
        ST_double *d = D[k];
        if (gmean)
        {
            const ST_double *gm = gmean + (size_t)k * G;
            for (ST_int i = lo; i < hi; i++)
                d[i] = creg_value(x, lev, i) - gm[lv[i] - 1];
        }
        else
        {
            const ST_double m = shift ? shift[k] : 0.0;
            if (lev >= 0)
            {
                for (ST_int i = lo; i < hi; i++)
                    d[i] = (x[i] == lev ? 1.0 : 0.0) - m;
            }
            else
            {
                for (ST_int i = lo; i < hi; i++)
                    d[i] = x[i] - m;
            }
        }
    }
}

/*
 * The residuals e = D_y - sum_j D_{keep[j]} b[j] (into e when not NULL) and
 * rss = sum_i w_i e_i^2, compensated over fixed blocks of rows. Returns 0
 * or 920.
 */
static ST_retcode creg_residuals(const ST_double *const *D, ST_int N, const ST_int *keep, ST_int Kk,
                                 const ST_double *b, const ST_double *w, ST_double *e,
                                 ST_double *rss)
{
    const ST_int nb = N > 0 ? creg_nblocks(N, CREG_RBLOCK) : 1;
    ST_double *part = (ST_double *)calloc((size_t)nb * 2, sizeof(ST_double));
    if (!part)
        return 920;
    ST_int b0;
#pragma omp parallel for schedule(static) if ((double)N * (Kk + 1) > CREG_PARALLEL)
    for (b0 = 0; b0 < nb; b0++)
    {
        ST_double buf[CREG_RBLOCK];
        const ST_int lo = b0 * CREG_RBLOCK;
        const ST_int n = (N - lo < CREG_RBLOCK) ? N - lo : CREG_RBLOCK;
        ST_double *r = e ? e + lo : buf;
        memcpy(r, D[0] + lo, (size_t)n * sizeof(ST_double));
        for (ST_int j = 0; j < Kk; j++)
        {
            const ST_double *x = D[keep[j]] + lo;
            const ST_double bj = b[j];
            for (ST_int i = 0; i < n; i++)
                r[i] -= x[i] * bj;
        }
        ST_double s = 0.0, c = 0.0;
        for (ST_int i = 0; i < n; i++)
        {
            ST_double v = r[i] * r[i];
            if (w)
                v *= w[lo + i];
            creg_add(&s, &c, v);
        }
        part[2 * b0] = s;
        part[2 * b0 + 1] = c;
    }
    creg_blocks_total(part, 1, nb, rss);
    free(part);
    return 0;
}

/*
 * g[j] = sum_i w_i x_ij e_i for the Kk kept columns of D (keep), each a
 * compensated sum over fixed blocks of rows added in order. Returns 0 or
 * 920.
 */
static ST_retcode creg_xte(const ST_double *const *D, ST_int N, const ST_int *keep, ST_int Kk,
                           const ST_double *e, const ST_double *w, ST_double *g)
{
    const ST_int nb = N > 0 ? creg_nblocks(N, CREG_BLOCK) : 1;
    ST_double *part = (ST_double *)calloc((size_t)Kk * nb * 2, sizeof(ST_double));
    if (!part)
        return 920;
    const long long tasks = (long long)Kk * nb;
    long long t;
#pragma omp parallel for schedule(dynamic, 1) if (tasks > 1 && (double)N * Kk > CREG_PARALLEL)
    for (t = 0; t < tasks; t++)
    {
        const ST_int j = (ST_int)(t / nb), b = (ST_int)(t % nb);
        const ST_int lo = b * CREG_BLOCK;
        const ST_int hi = (N - lo < CREG_BLOCK) ? N : lo + CREG_BLOCK;
        const ST_double *x = D[keep[j]];
        ST_double s = 0.0, c = 0.0;
        for (ST_int i = lo; i < hi; i++)
        {
            const ST_double we = w ? w[i] * e[i] : e[i];
            const dd_real p = two_prod(we, x[i]);
            creg_add(&s, &c, p.hi);
            c += p.lo;
        }
        part[2 * t] = s;
        part[2 * t + 1] = c;
    }
    creg_blocks_total(part, Kk, nb, g);
    free(part);
    return 0;
}

/* Clusters (or absorbed groups) numbered 1..G in order of first
 * appearance, at every thread count: the covariances and areg's statistics
 * add the groups' terms in that order, and hdfe_remap_levels() numbers them
 * otherwise on several threads than on one. Returns 0, or -1 on failure. */
static int creg_level_ids(const ST_double *v, ST_int N, ST_int *cl, ST_int *G)
{
    HDFE_RemapOrder ord;
    memset(&ord, 0, sizeof(ord));
    const int rc = hdfe_remap_levels_ordered(v, N, cl, G, &ord);
    free(ord.first_row);
    free(ord.single_rows);
    if (rc == 0)
        return 0;
    if (rc < 0)
        return -1;
    /* too many clusters for the parallel route: serially */
    return remap_and_count(v, N, cl, G, NULL, NULL, NULL) == 0 ? 0 : -1;
}

/*
 * creg_leverage() for a structured design: h_i = w_i (z_i' A z_i + c0) over
 * the kept columns keep[0..Kk-1], where z_i holds the dense columns of D
 * and the indicators, each indicator less mean[k] (mean NULL: none). With
 * u the dense part, o the indicators of the row's levels and mu the
 * indicators' means, z = u + o - mu, so
 *   z'Az = u'Au + 2 o'Au - 2 u'(A mu) - 2 o'(A mu) + o'Ao + mu'A mu:
 * per row the dense block's quadratic form, one row of A per factor, and
 * the entries of A between the row's levels. w NULL: one. Returns 0 or 920.
 */
static ST_retcode creg_struct_leverage(const creg_layout *lay, const ST_double *const *D, ST_int N,
                                       const ST_int *keep, ST_int Kk, const ST_double *A,
                                       const ST_double *mean, const ST_double *w, ST_double c0,
                                       ST_double *h)
{
    const ST_int nf = lay->nf;
    ST_int *dk = (ST_int *)malloc((size_t)(Kk > 0 ? Kk : 1) * sizeof(ST_int));
    ST_int *dcol = (ST_int *)malloc((size_t)(Kk > 0 ? Kk : 1) * sizeof(ST_int));
    ST_double *nu = (ST_double *)calloc((size_t)(Kk > 0 ? Kk : 1), sizeof(ST_double));
    ST_int **jof = (ST_int **)calloc((size_t)(nf > 0 ? nf : 1), sizeof(ST_int *));
    ST_retcode rc = 0;
    if (!dk || !dcol || !nu || !jof)
    {
        rc = 920;
        goto done;
    }
    /* the kept dense columns, and each factor's kept column by level */
    ST_int nk = 0;
    for (ST_int f = 0; f < nf; f++)
    {
        jof[f] = (ST_int *)malloc((size_t)lay->L[f] * sizeof(ST_int));
        if (!jof[f])
        {
            rc = 920;
            goto done;
        }
        for (ST_int l = 0; l < lay->L[f]; l++)
            jof[f][l] = -1;
    }
    for (ST_int j = 0; j < Kk; j++)
    {
        const ST_int k = keep[j];
        if (lay->dpos[k] >= 0)
        {
            dk[nk] = j;
            dcol[nk++] = lay->dpos[k];
        }
        else
            jof[lay->fidx[k]][lay->lev[k]] = j;
    }
    /* nu = A mu, kappa = mu'A mu */
    ST_double kappa = 0.0;
    if (mean)
    {
        for (ST_int r = 0; r < Kk; r++)
        {
            ST_double t = 0.0;
            for (ST_int j = 0; j < Kk; j++)
            {
                const ST_int k = keep[j];
                if (lay->dpos[k] < 0)
                    t += A[(size_t)r * Kk + j] * mean[k];
            }
            nu[r] = t;
        }
        for (ST_int j = 0; j < Kk; j++)
        {
            const ST_int k = keep[j];
            if (lay->dpos[k] < 0)
                kappa += mean[k] * nu[j];
        }
    }
    /* the dense block's quadratic form by pairs, 2 A_ab off the diagonal,
     * and its linear term -2 (A mu)_a */
    ST_double *qa = (ST_double *)malloc(((size_t)nk * nk + 1) * sizeof(ST_double));
    if (!qa)
    {
        rc = 920;
        goto done;
    }
    for (ST_int a = 0; a < nk; a++)
        for (ST_int c = 0; c < nk; c++)
            qa[(size_t)a * nk + c] = (a == c ? 1.0 : 2.0) * A[(size_t)dk[a] * Kk + dk[c]];
    const ST_int ntile = N / CREG_LTILE + (N % CREG_LTILE != 0);
    ST_int tile;
    /* tiles of rows: each pair of columns a loop over the tile's rows,
     * which the processor runs in vector registers; the indicators' terms
     * row by row */
#pragma omp parallel for schedule(static) if ((double)N * (nk * nk + nf * (nk + nf)) > CREG_PARALLEL)
    for (tile = 0; tile < ntile; tile++)
    {
        ST_double q[CREG_LTILE];
        const ST_int lo = tile * CREG_LTILE;
        const ST_int n = (N - lo < CREG_LTILE) ? N - lo : CREG_LTILE;
        for (ST_int i = 0; i < n; i++)
            q[i] = kappa;
        for (ST_int a = 0; a < nk; a++)
        {
            const ST_double *xa = D[dcol[a]] + lo;
            const ST_double la = -2.0 * nu[dk[a]];
            for (ST_int i = 0; i < n; i++)
                q[i] += la * xa[i];
            for (ST_int c = a; c < nk; c++)
            {
                const ST_double *xc = D[dcol[c]] + lo;
                const ST_double ac = qa[(size_t)a * nk + c];
                for (ST_int i = 0; i < n; i++)
                    q[i] += ac * (xa[i] * xc[i]);
            }
        }
        for (ST_int i = 0; nf > 0 && i < n; i++)
        {
            const ST_int r = lo + i;
            ST_double t = 0.0;
            for (ST_int f = 0; f < nf; f++)
            {
                const ST_int j = jof[f][(ST_int)lay->fv[f][r]];
                if (j < 0)
                    continue;
                const ST_double *Aj = A + (size_t)j * Kk;
                t += Aj[j] - 2.0 * nu[j];
                for (ST_int g = f + 1; g < nf; g++)
                {
                    const ST_int jg = jof[g][(ST_int)lay->fv[g][r]];
                    if (jg >= 0)
                        t += 2.0 * Aj[jg];
                }
                for (ST_int a = 0; a < nk; a++)
                    t += 2.0 * Aj[dk[a]] * D[dcol[a]][r];
            }
            q[i] += t;
        }
        for (ST_int i = 0; i < n; i++)
            h[lo + i] = (w ? w[lo + i] : 1.0) * (q[i] + c0);
    }
    free(qa);
done:
    if (jof)
        for (ST_int f = 0; f < nf; f++)
            free(jof[f]);
    free(jof);
    free(nu);
    free(dcol);
    free(dk);
    return rc;
}

/*
 * Clustered scores of a structured design: U (G x m, row-major, m = Kk +
 * with_const) with U[c][j] = sum over the rows of cluster c of s_i z_ij for
 * the kept columns (z as in creg_struct_leverage()) and, with with_const,
 * U[c][Kk] = sum s_i. cl holds each row's cluster, 1..G. The sums are
 * creg_group_sums(): the dense columns' by cluster, and each factor's by
 * cluster and level. Returns 0 or 920.
 */
static ST_retcode creg_struct_cluster_scores(const creg_layout *lay, const ST_double *const *D, ST_int N,
                                             const ST_int *keep, ST_int Kk,
                                             const ST_double *mean, const ST_double *s,
                                             const ST_int *cl, ST_int G, int with_const,
                                             ST_double *U)
{
    const ST_int m = Kk + (with_const ? 1 : 0), nf = lay->nf;
    ST_retcode rc = 0;
    ST_int nk = 0;
    const ST_double **dc = (const ST_double **)malloc((size_t)(Kk > 0 ? Kk : 1) * sizeof(*dc));
    ST_int *dj = (ST_int *)malloc((size_t)(Kk > 0 ? Kk : 1) * sizeof(ST_int));
    ST_double *dlev = (ST_double *)malloc((size_t)(Kk > 0 ? Kk : 1) * sizeof(ST_double));
    ST_double *T = (ST_double *)malloc((size_t)G * sizeof(ST_double));
    ST_double *gs = NULL, *F = NULL;
    ST_int *gidx = NULL;
    if (!dc || !dj || !dlev || !T)
    {
        rc = 920;
        goto done;
    }
    for (ST_int j = 0; j < Kk; j++)
    {
        const ST_int k = keep[j];
        if (lay->dpos[k] >= 0)
        {
            dc[nk] = D[lay->dpos[k]];
            dlev[nk] = -1.0;
            dj[nk++] = j;
        }
    }
    gs = (ST_double *)malloc(((size_t)nk * G + 1) * sizeof(ST_double));
    if (!gs)
    {
        rc = 920;
        goto done;
    }
    if ((rc = creg_group_sums(dc, dlev, nk, s, N, cl, G, gs, T)))
        goto done;
    for (ST_int c = 0; c < G; c++)
    {
        ST_double *u = U + (size_t)c * m;
        for (ST_int j = 0; j < m; j++)
            u[j] = 0.0;
        for (ST_int a = 0; a < nk; a++)
            u[dj[a]] = gs[(size_t)a * G + c];
        if (with_const)
            u[Kk] = T[c];
    }
    /* each factor: the sums by cluster and level, then each kept
     * indicator less its mean times the cluster's sum */
    for (ST_int f = 0; f < nf; f++)
    {
        const ST_int L = lay->L[f];
        int any = 0;
        for (ST_int j = 0; j < Kk && !any; j++)
            any = lay->fidx[keep[j]] == f;
        if (!any)
            continue;
        free(F);
        F = (ST_double *)malloc((size_t)G * L * sizeof(ST_double));
        if (!gidx)
            gidx = (ST_int *)malloc((size_t)N * sizeof(ST_int));
        if (!F || !gidx)
        {
            rc = 920;
            goto done;
        }
        const ST_double *fv = lay->fv[f];
        ST_int i;
#pragma omp parallel for schedule(static) if (N > 200000)
        for (i = 0; i < N; i++)
            gidx[i] = (cl[i] - 1) * L + (ST_int)fv[i] + 1;
        if ((rc = creg_group_sums(NULL, NULL, 0, s, N, gidx, G * L, NULL, F)))
            goto done;
        for (ST_int j = 0; j < Kk; j++)
        {
            const ST_int k = keep[j];
            if (lay->fidx[k] != f)
                continue;
            const ST_double mk = mean ? mean[k] : 0.0;
            for (ST_int c = 0; c < G; c++)
                U[(size_t)c * m + j] = F[(size_t)c * L + lay->lev[k]] - mk * T[c];
        }
    }
done:
    free(gidx);
    free(F);
    free(gs);
    free(T);
    free(dlev);
    free(dj);
    free(dc);
    return rc;
}

/* Rank of a symmetric matrix as Stata's rowsof(V) - diag0cnt(invsym(V)), and
 * optionally the quadratic form b' invsym(V) b. Returns -1 on failure. */
static ST_int creg_rank(const ST_double *V, ST_int n, const ST_double *b, ST_double *quad)
{
    if (n <= 0)
    {
        if (quad)
            *quad = 0.0;
        return 0;
    }
    ST_double *inv = (ST_double *)malloc((size_t)n * n * sizeof(ST_double));
    if (!inv)
        return -1;
    ST_int rank = 0;
    if (ctools_invsym(V, n, inv, &rank) != 0)
    {
        free(inv);
        return -1;
    }
    ST_int zeros = 0;
    for (ST_int j = 0; j < n; j++)
        if (inv[(size_t)j * n + j] == 0.0)
            zeros++;
    if (quad && b)
    {
        long double s = 0.0L;
        for (ST_int j = 0; j < n; j++)
            for (ST_int k = 0; k < n; k++)
                s += (long double)b[j] * inv[(size_t)j * n + k] * b[k];
        *quad = (ST_double)s;
    }
    free(inv);
    return n - zeros;
}

/* Rank of a symmetric n x n matrix as areg's projection route takes it: a
 * Householder QR with column pivoting, the diagonal elements of R above
 * tol times the first (largest) counted. Returns -1 on allocation failure. */
static ST_int creg_rank_qr(const ST_double *V, ST_int n, ST_double tol)
{
    if (n <= 0)
        return 0;
    ST_double *A = (ST_double *)malloc((size_t)n * n * sizeof(ST_double));
    ST_double *norms = (ST_double *)malloc((size_t)n * sizeof(ST_double));
    if (!A || !norms)
    {
        free(A);
        free(norms);
        return -1;
    }
    /* column-major copy (V is symmetric) */
    memcpy(A, V, (size_t)n * n * sizeof(ST_double));
    ST_int rank = 0;
    ST_double r11 = 0.0;
    for (ST_int k = 0; k < n; k++)
    {
        /* pivot: the remaining column of largest norm (rows k..n-1) */
        ST_int piv = k;
        ST_double best = -1.0;
        for (ST_int j = k; j < n; j++)
        {
            long double ssq = 0.0L;
            for (ST_int i = k; i < n; i++)
                ssq += (long double)A[(size_t)j * n + i] * A[(size_t)j * n + i];
            norms[j] = (ST_double)ssq;
            if (norms[j] > best)
            {
                best = norms[j];
                piv = j;
            }
        }
        if (piv != k)
            for (ST_int i = 0; i < n; i++)
            {
                const ST_double t = A[(size_t)k * n + i];
                A[(size_t)k * n + i] = A[(size_t)piv * n + i];
                A[(size_t)piv * n + i] = t;
            }
        const ST_double alpha = sqrt(best > 0 ? best : 0.0);
        if (k == 0)
            r11 = alpha;
        if (!(alpha > tol * r11) || alpha == 0.0)
            break;
        rank++;
        /* Householder reflection of column k onto e_k */
        const ST_double x0 = A[(size_t)k * n + k];
        const ST_double beta = x0 >= 0 ? -alpha : alpha;
        A[(size_t)k * n + k] = x0 - beta;
        long double vnorm = 0.0L;
        for (ST_int i = k; i < n; i++)
            vnorm += (long double)A[(size_t)k * n + i] * A[(size_t)k * n + i];
        if (vnorm > 0)
        {
            for (ST_int j = k + 1; j < n; j++)
            {
                long double d = 0.0L;
                for (ST_int i = k; i < n; i++)
                    d += (long double)A[(size_t)k * n + i] * A[(size_t)j * n + i];
                const long double f = 2.0L * d / vnorm;
                for (ST_int i = k; i < n; i++)
                    A[(size_t)j * n + i] -= (ST_double)(f * A[(size_t)k * n + i]);
            }
        }
        A[(size_t)k * n + k] = beta;
    }
    free(A);
    free(norms);
    return rank;
}

/* x (n) into row 1 of an existing 1 x n Stata matrix */
static ST_retcode creg_save_results(const char *name, const ST_double *x, ST_int n)
{
    ST_retcode rc;
    for (ST_int j = 0; j < n; j++)
        if ((rc = SF_mat_store((char *)name, 1, j + 1, x[j])))
            return rc;
    return 0;
}

static ST_retcode creg_store_matrix(const char *name, const ST_double *M, ST_int n)
{
    ST_retcode rc;
    for (ST_int i = 0; i < n; i++)
        for (ST_int j = 0; j < n; j++)
            if ((rc = SF_mat_store((char *)name, i + 1, j + 1, M[(size_t)i * n + j])))
                return rc;
    return 0;
}

#define CREG_HROWS_SPACED 2000
#define CREG_HROWS_MAXLEV 65535

/* With __cregress_levelcheck the ado found the levels of its i.f terms on
 * the marker before this plugin dropped the rows with a missing value. 1
 * when every level a column indicates, and every base level in
 * __cregress_cover, still has a row; otherwise regress (which marks out the
 * missing values first) would name other levels, and the ado builds the
 * terms again on the marker as it now is. One table per factor variable,
 * level -> found; the scan stops when every level has been seen. */
static int creg_levels_remain(const ctools_filtered_data *fd, const creg_input *in, ST_int N)
{
    ST_double v;
    ST_int ncover = 0;
    if (SF_scal_use("__cregress_ncover", &v) == 0 && v >= 1 && v <= 1e7)
        ncover = (ST_int)v;
    const ST_int nsrc = in->nsrc;
    ST_int *maxlev = (ST_int *)calloc((size_t)nsrc, sizeof(ST_int));
    unsigned char **seen = (unsigned char **)calloc((size_t)nsrc, sizeof(unsigned char *));
    int ok = 1;
    ST_int pending = 0;
    if (!maxlev || !seen)
    {
        ok = -1;
        goto done;
    }
    /* pass 1: the largest level per variable; pass 2: mark the wanted ones */
    for (int pass = 0; pass < 2 && ok == 1; pass++)
    {
        for (ST_int k = 1; k < in->K + ncover && ok == 1; k++)
        {
            ST_int src;
            ST_double lv;
            if (k < in->K)
            {
                if (in->level[k] < 0)
                    continue;
                src = in->src[k];
                lv = in->level[k];
            }
            else
            {
                ST_double sv;
                if (SF_mat_el("__cregress_cover", 1, k - in->K + 1, &sv) != 0 ||
                    SF_mat_el("__cregress_cover", 2, k - in->K + 1, &lv) != 0 ||
                    !(sv >= 1 && sv <= nsrc) || sv != floor(sv))
                {
                    ok = -1;
                    break;
                }
                src = (ST_int)sv - 1;
            }
            if (!(lv >= 0 && lv <= CREG_HROWS_MAXLEV) || lv != floor(lv))
            {
                ok = -1;
                break;
            }
            if (pass == 0)
            {
                if ((ST_int)lv + 1 > maxlev[src])
                    maxlev[src] = (ST_int)lv + 1;
            }
            else if (seen[src][(ST_int)lv] == 0)
            {
                seen[src][(ST_int)lv] = 1; /* wanted, not found yet */
                pending++;
            }
        }
        if (pass == 0)
        {
            for (ST_int j = 0; j < nsrc && ok == 1; j++)
            {
                if (!maxlev[j])
                    continue;
                seen[j] = (unsigned char *)calloc((size_t)maxlev[j], 1);
                if (!seen[j])
                    ok = -1;
            }
        }
    }
    for (ST_int r = 0; r < N && pending > 0 && ok == 1; r++)
    {
        for (ST_int j = 0; j < nsrc; j++)
        {
            if (!seen[j])
                continue;
            const ST_double x = fd->data.vars[j].data.dbl[r];
            if (x >= 0 && x < maxlev[j] && x == floor(x) && seen[j][(ST_int)x] == 1)
            {
                seen[j][(ST_int)x] = 2;
                pending--;
            }
        }
    }
    if (ok == 1 && pending > 0)
        ok = 0;
done:
    if (seen)
        for (ST_int j = 0; j < nsrc; j++)
            free(seen[j]);
    free(seen);
    free(maxlev);
    return ok;
}

static int creg_cmp_int(const void *a, const void *b)
{
    const ST_int x = *(const ST_int *)a, y = *(const ST_int *)b;
    return (x > y) - (x < y);
}

/* Rows for the estimability information. Stata's margins checks
 * estimability against the H matrix that ereturn post's buildfvinfo computes
 * from the data, a pass that costs seconds at 10M rows. cregress.ado posts
 * e(b) with buildfvinfo on a few rows in a small frame instead, then reposts
 * the whole e(sample), and checks that H drops exactly the columns this fit
 * dropped (rows that keep every linear dependency of the regressors and add
 * none give the same H). The rows: evenly spaced ones, and for each level a
 * regressor column indicates and each base level in __cregress_cover (2 x
 * __cregress_ncover: source, level), its first two rows, so that rare levels
 * are there and the factor-variable information marks no level empty that is
 * not. Stata observation numbers, ascending, go to __cregress_hrows (row
 * by row; __cregress_hcap entries) and their count to __cregress_nhrows; 0
 * rows when the ado asked for none or the levels are not small integers. */
static ST_retcode creg_hrows(const ctools_filtered_data *fd, const creg_input *in, ST_int N)
{
    ST_double v;
    ST_retcode rc = 0;
    if (SF_scal_use("__cregress_hcap", &v) != 0 || !(v >= 1 && v <= 1e7))
        return 0;
    const ST_int cap = (ST_int)v;
    ST_int ncover = 0;
    if (SF_scal_use("__cregress_ncover", &v) == 0 && v >= 1 && v <= 1e7)
        ncover = (ST_int)v;
    const ST_int nsrc = in->nsrc;
    /* the levels to find: (source, level) of indicator columns, then cover */
    const ST_int nlev_max = in->K + ncover;
    ST_int *lsrc = (ST_int *)malloc((size_t)nlev_max * sizeof(ST_int));
    ST_int *llev = (ST_int *)malloc((size_t)nlev_max * sizeof(ST_int));
    ST_int *rows = (ST_int *)malloc(((size_t)CREG_HROWS_SPACED + 2 * (size_t)nlev_max) * sizeof(ST_int));
    ST_int *maxlev = (ST_int *)calloc((size_t)nsrc, sizeof(ST_int));
    ST_int **table = (ST_int **)calloc((size_t)nsrc, sizeof(ST_int *));
    unsigned char *hits = NULL;
    ST_int nlev = 0, m = 0, usable = 1;
    if (!lsrc || !llev || !rows || !maxlev || !table)
    {
        rc = 920;
        goto done;
    }
    for (ST_int k = 1; k < in->K; k++)
    {
        if (in->level[k] < 0)
            continue;
        if (in->level[k] > CREG_HROWS_MAXLEV)
        {
            usable = 0;
            break;
        }
        lsrc[nlev] = in->src[k];
        llev[nlev++] = (ST_int)in->level[k];
    }
    for (ST_int c = 0; c < ncover && usable; c++)
    {
        ST_double sv, lv;
        if (SF_mat_el("__cregress_cover", 1, c + 1, &sv) != 0 ||
            SF_mat_el("__cregress_cover", 2, c + 1, &lv) != 0 || !(sv >= 1 && sv <= nsrc) ||
            sv != floor(sv) || !(lv >= 0 && lv <= CREG_HROWS_MAXLEV) || lv != floor(lv))
        {
            usable = 0;
            break;
        }
        lsrc[nlev] = (ST_int)sv - 1;
        llev[nlev++] = (ST_int)lv;
    }
    if (!usable || (ST_int)CREG_HROWS_SPACED + 2 * nlev > cap)
        goto done;

    /* evenly spaced rows (all of them in a small sample) */
    const ST_int spaced = N < CREG_HROWS_SPACED ? N : CREG_HROWS_SPACED;
    for (ST_int t = 0; t < spaced; t++)
        rows[m++] = (ST_int)(((long long)t * N) / spaced);

    /* each level's first two rows: one table per source, level -> item */
    if (nlev)
    {
        for (ST_int i = 0; i < nlev; i++)
            if (llev[i] + 1 > maxlev[lsrc[i]])
                maxlev[lsrc[i]] = llev[i] + 1;
        for (ST_int j = 0; j < nsrc; j++)
        {
            if (!maxlev[j])
                continue;
            table[j] = (ST_int *)malloc((size_t)maxlev[j] * sizeof(ST_int));
            if (!table[j])
            {
                rc = 920;
                goto done;
            }
            for (ST_int l = 0; l < maxlev[j]; l++)
                table[j][l] = -1;
        }
        ST_int pending = 0;
        for (ST_int i = 0; i < nlev; i++)
        {
            if (table[lsrc[i]][llev[i]] < 0)
            {
                table[lsrc[i]][llev[i]] = i;
                pending++;
            }
        }
        hits = (unsigned char *)calloc((size_t)nlev, 1);
        if (!hits)
        {
            rc = 920;
            goto done;
        }
        for (ST_int r = 0; r < N && pending; r++)
        {
            for (ST_int j = 0; j < nsrc; j++)
            {
                if (!table[j])
                    continue;
                const ST_double x = fd->data.vars[j].data.dbl[r];
                if (!(x >= 0 && x < maxlev[j]) || x != floor(x))
                    continue;
                const ST_int it = table[j][(ST_int)x];
                if (it < 0 || hits[it] >= 2)
                    continue;
                rows[m++] = r;
                if (++hits[it] == 2)
                    pending--;
            }
        }
    }

    /* ascending, each row once, as Stata observation numbers */
    qsort(rows, (size_t)m, sizeof(ST_int), creg_cmp_int);
    {
        ST_int u = 0;
        for (ST_int i = 0; i < m; i++)
            if (!u || rows[i] != rows[u - 1])
                rows[u++] = rows[i];
        m = u;
    }
    {
        const ST_int hcols = SF_col("__cregress_hrows");
        if (hcols < 1 || (ST_int)((long long)hcols * SF_row("__cregress_hrows")) < m)
        {
            usable = 0;
            goto done;
        }
        for (ST_int i = 0; i < m && !rc; i++)
            rc = SF_mat_store("__cregress_hrows", i / hcols + 1, i % hcols + 1,
                              (ST_double)fd->obs_map[rows[i]]);
    }

done:
    if (!rc)
        rc = ctools_scal_save("__cregress_nhrows", usable ? (ST_double)m : 0.0);
    if (table)
        for (ST_int j = 0; j < nsrc; j++)
            free(table[j]);
    free(table);
    free(maxlev);
    free(hits);
    free(rows);
    free(llev);
    free(lsrc);
    return rc;
}

/* A fit in three steps: creg_load (on Stata's thread: every read and write
 * of the data, and the errors regress raises before it estimates),
 * creg_compute (only memory the load filled: it may run on a thread of its
 * own while Stata goes on) and creg_save (on Stata's thread: the results to
 * the __cregress_* scalars and matrices). The job carries what one step
 * hands to the next; cregress_fit runs the three in a row, and fitstart /
 * fitfinish with the computation on a thread of its own. */
typedef struct
{
    /* the load */
    creg_input in;
    ctools_filtered_data fd;
    int *var_idx;
    const ST_double **cols; /* K: each column's loaded variable */
    ST_double *omega;       /* the weights the fit uses (aw and pw scaled), or NULL */
    ST_int N;
    ST_double sum_w_raw, N_eff, W;
    int normalize;
    int lost; /* screen 3: a level lost its rows (__cregress_levels_lost); no fit */
    double t0, t_load, t_mark;
    /* the computation */
    ST_retcode rc;
    int threads; /* OpenMP threads of a computation on a thread of its own */
    ST_int Kk, m, N_clust, G, vrank_post;
    int cons, cons_added;
    ST_double b_cons, rss, mss, tss, df_m_post, df_r, df_r_ols, r2, r2_a, F, rmse, ll, ll_0,
        tss_w, r2_c;
    ST_int *is_coll;
    ST_double *b, *sd, *V, *Vmb;
    double t_prep, t_cross, t_solve, t_vce, t_end;
} creg_job;

static void creg_job_init(creg_job *j)
{
    memset(j, 0, sizeof(*j));
    ctools_filtered_data_init(&j->fd);
}

/* Loaded data of at least CREG_RELEASE_MIN bytes, and the weights with
 * them, go to the release helper inside a plugin call (ctools_release.h:
 * freed while Stata posts and displays); otherwise, and outside a call, they
 * are freed at once */
static void creg_job_free(creg_job *j)
{
    const size_t bytes = j->fd.data.nobs * j->fd.data.nvars * sizeof(ST_double);
    if (bytes >= CREG_RELEASE_MIN)
    {
        ctools_filtered_data_release(&j->fd);
        ctools_release_later(j->omega);
    }
    else
    {
        ctools_filtered_data_free(&j->fd);
        free(j->omega);
    }
    creg_input_free(&j->in);
    free(j->var_idx);
    free(j->cols);
    free(j->is_coll);
    free(j->b);
    free(j->sd);
    free(j->V);
    free(j->Vmb);
    j->var_idx = NULL;
    j->cols = NULL;
    j->omega = NULL;
    j->is_coll = NULL;
    j->b = j->sd = j->V = j->Vmb = NULL;
}

/* Steps 1 and 2 of the fit: the settings, the data and the weights */
static ST_retcode creg_load(creg_job *j)
{
    ST_retcode rc = 0;
    j->t0 = ctools_timer_seconds();
    if ((rc = creg_read_input(&j->in)))
        return rc;
    const creg_input in = j->in;
    ctools_filtered_data *const fd = &j->fd;
    const ST_int K = in.K;
    const ST_int n_extra = in.absorb + in.cluster + (in.wtype != CREG_W_NONE);
    if (SF_nvars() != in.nsrc + n_extra + 1)
    {
        ctools_error("cregress", "plugin received %d variables, expected %d", (int)SF_nvars(),
                     (int)(in.nsrc + n_extra + 1));
        return 198;
    }

    /* ---------------------------------------------------------------
     * 1. Load the sources, [absorbed], [cluster], [weight]
     * --------------------------------------------------------------- */
    const ST_int nload = in.nsrc + n_extra;
    j->var_idx = (int *)malloc((size_t)nload * sizeof(int));
    if (!j->var_idx)
        return 920;
    for (ST_int c = 0; c < nload; c++)
        j->var_idx[c] = c + 1;
    {
        const int flags = CTOOLS_LOAD_NO_SORT_ORDER |
                          (in.screen == CREG_SCREEN_FILL ? CTOOLS_LOAD_SKIP_IF | CTOOLS_LOAD_FILL_MARKER
                                                         : CTOOLS_LOAD_MARKER);
        stata_retcode lrc = ctools_data_load(fd, j->var_idx, (size_t)nload, 0, 0, flags);
        if (lrc != STATA_OK)
            return ctools_stata_rc(lrc);
    }
    for (ST_int c = 0; c < nload; c++)
    {
        if (fd->data.vars[c].type != STATA_TYPE_DOUBLE)
        {
            ctools_error("cregress", "numeric variables required");
            return 109;
        }
    }
    /* A weight the ado did not mark (CREG_SCREEN_FILL): mark's rules. A
     * positive noninteger fweight anywhere is an error; a row whose weight
     * is missing, zero or (but for iweights) negative drops out, here by
     * making its weight missing for the screen below. */
    if (in.screen == CREG_SCREEN_FILL && in.wtype != CREG_W_NONE)
    {
        stata_variable *wv = &fd->data.vars[nload - 1];
        ST_double *w = wv->data.dbl;
        const ST_int nw = (ST_int)fd->data.nobs;
        const int fw = (in.wtype == CREG_W_FW), iw = (in.wtype == CREG_W_IW);
        int frac = 0, drop = 0;
#pragma omp parallel for schedule(static) if (nw > 200000) reduction(| : frac, drop)
        for (ST_int i = 0; i < nw; i++)
        {
            const ST_double x = w[i];
            if (fw && x > 0 && x < SV_missval && x != floor(x))
                frac = 1;
            if (x == 0 || (x < 0 && !iw))
            {
                w[i] = SV_missval;
                drop = 1;
            }
        }
        if (frac)
        {
            SF_error("may not use noninteger frequency weights\n");
            return 401;
        }
        if (drop)
            wv->missing_state = CTOOLS_MISSING_SOME;
    }
    /* rows with a missing value in any loaded column (as marksample and
     * markout would have marked them): dropped, and 0 in the marker */
    if (in.screen != CREG_SCREEN_NONE && (rc = hdfe_screen_missing(fd, SF_nvars())))
        return rc;
    const ST_int N = (ST_int)fd->data.nobs;
    j->N = N;
    j->t_load = ctools_timer_seconds() - j->t0;
    j->t_mark = ctools_timer_seconds();
    if (N <= 0)
    {
        SF_error("no observations\n");
        return 2000;
    }
    if (N == 1)
    {
        SF_error("insufficient observations\n");
        return 2001;
    }
    if (in.levelcheck && in.screen != CREG_SCREEN_NONE)
    {
        const int remain = creg_levels_remain(fd, &in, N);
        if (remain < 0)
            return 920;
        if ((rc = ctools_scal_save("__cregress_levels_lost", remain ? 0.0 : 1.0)))
            return rc;
        if (!remain)
        {
            j->lost = 1;
            return 0;
        }
    }
    const ST_double *wraw =
        in.wtype ? fd->data.vars[in.nsrc + in.absorb + in.cluster].data.dbl : NULL;

    j->cols = (const ST_double **)malloc((size_t)K * sizeof(ST_double *));
    if (!j->cols)
        return 920;
    for (ST_int k = 0; k < K; k++)
        j->cols[k] = fd->data.vars[in.src[k]].data.dbl;

    /* ---------------------------------------------------------------
     * 2. Weights. aw and pw (and iw with a robust or clustered VCE, which
     * regress treats as pw) are scaled to sum to N; fw and iw count as
     * they are.
     * --------------------------------------------------------------- */
    ST_double sum_w_raw = (ST_double)N;
    const int robustish = in.vce != CREG_VCE_OLS;
    const int normalize =
        in.wtype == CREG_W_AW || in.wtype == CREG_W_PW || (in.wtype == CREG_W_IW && robustish);
    ST_double N_eff = (ST_double)N; /* e(N) */
    if (in.wtype)
    {
        const ST_double *wc[1] = {wraw};
        if ((rc = creg_column_sums(wc, NULL, 1, NULL, N, NULL, 1, &sum_w_raw)))
            return rc;
        if (!(sum_w_raw > 0) || !isfinite(sum_w_raw))
        {
            ctools_error("cregress", "the weights must sum to a positive number");
            return 402;
        }
        ST_double *omega = (ST_double *)malloc((size_t)N * sizeof(ST_double));
        if (!omega)
            return 920;
        j->omega = omega;
        const ST_double scale = normalize ? (ST_double)N / sum_w_raw : 1.0;
        ST_int i;
#pragma omp parallel for schedule(static) if (N > 200000)
        for (i = 0; i < N; i++)
            omega[i] = normalize ? wraw[i] * scale : wraw[i];
        if (in.wtype == CREG_W_FW)
            N_eff = sum_w_raw;
        else if (in.wtype == CREG_W_IW && !normalize)
            N_eff = trunc(sum_w_raw); /* regress: the iweights' sum, truncated */
    }
    j->sum_w_raw = sum_w_raw;
    j->N_eff = N_eff;
    j->normalize = normalize;
    /* The sum of the weights the regression uses (1'W1) */
    j->W = (in.wtype == CREG_W_NONE || normalize) ? (ST_double)N : sum_w_raw;
    return 0;
}

/* Steps 3 to 7 of the fit: memory the load filled, nothing of Stata's (it
 * may run on a thread of its own while Stata posts e(sample)); the results
 * stay in the job for creg_save */
static ST_retcode creg_compute(creg_job *job)
{
    const creg_input in = job->in;
    const ST_int K = in.K, Kx = K - 1;
    const ST_int N = job->N;
    const ST_double **cols = job->cols;
    ST_double *omega = job->omega;
    const ST_double sum_w_raw = job->sum_w_raw, N_eff = job->N_eff, W = job->W;
    const int normalize = job->normalize;
    const ST_double *absvals = in.absorb ? job->fd.data.vars[in.nsrc].data.dbl : NULL;
    const ST_double *clvals = in.cluster ? job->fd.data.vars[in.nsrc + in.absorb].data.dbl : NULL;
    ST_retcode rc = 0;
    double t_prep = 0, t_cross = 0, t_solve = 0, t_vce = 0, t_mark = job->t_mark;

    ST_double *means = NULL, *Dblock = NULL, *S = NULL, *ginv = NULL, *Ac = NULL;
    ST_double **Dc = NULL;
    ST_double *b = NULL, *e = NULL, *Afull = NULL, *V = NULL, *Vmb = NULL, *sd = NULL;
    ST_double *gsum = NULL, *gcount = NULL, *shiftk = NULL, *h = NULL, *ss = NULL;
    ST_double *Spool = NULL, *gpool = NULL, *scaled_e = NULL;
    /* the dense columns of a structured design (cregress_factor.h) */
    creg_layout lay, dlay;
    memset(&lay, 0, sizeof(lay));
    memset(&dlay, 0, sizeof(dlay));
    int structured = 0;
    const ST_double **dcols = NULL;
    ST_double *dlev = NULL, *dmeans = NULL;
    ST_int *lv = NULL, *cl = NULL, *keep = NULL, *is_coll = NULL;

    /* ---------------------------------------------------------------
     * 3. Means and the design matrix
     * --------------------------------------------------------------- */
    /* The clusters, numbered 1..N_clust */
    ST_int N_clust = 0;
    if (in.vce == CREG_VCE_CLUSTER)
    {
        cl = (ST_int *)malloc((size_t)N * sizeof(ST_int));
        if (!cl)
        {
            rc = 920;
            goto cleanup;
        }
        if (creg_level_ids(clvals, N, cl, &N_clust) != 0)
        {
            rc = 920;
            goto cleanup;
        }
    }
    /* i.f indicators: their cross products, residuals, leverages and
     * scores by level of their factor, without forming them (with
     * clusters while each factor's cluster-by-level cells stay within
     * CREG_STRUCT_CLUSTER_CELLS) */
    if (!in.absorb)
    {
        const int lr = creg_layout_init(&lay, cols, in.level, K, N, CREG_STRUCT_MIN);
        if (lr < 0)
        {
            rc = 920;
            goto cleanup;
        }
        structured = lr == 1;
        for (ST_int f = 0; structured && in.vce == CREG_VCE_CLUSTER && f < lay.nf; f++)
        {
            if ((size_t)N_clust * (size_t)lay.L[f] > CREG_STRUCT_CLUSTER_CELLS)
            {
                creg_layout_free(&lay);
                structured = 0;
            }
        }
    }
    const ST_int nd = structured ? lay.nd : K;
    means = (ST_double *)malloc((size_t)K * sizeof(ST_double));
    S = (ST_double *)malloc((size_t)K * K * sizeof(ST_double));
    ss = (ST_double *)malloc((size_t)K * sizeof(ST_double));
    sd = (ST_double *)malloc((size_t)K * sizeof(ST_double));
    is_coll = (ST_int *)calloc((size_t)(Kx > 0 ? Kx : 1), sizeof(ST_int));
    keep = (ST_int *)malloc((size_t)(Kx > 0 ? Kx : 1) * sizeof(ST_int));
    Dc = (ST_double **)malloc((size_t)(nd > 0 ? nd : 1) * sizeof(ST_double *));
    dcols = (const ST_double **)malloc((size_t)nd * sizeof(ST_double *));
    dlev = (ST_double *)malloc((size_t)nd * sizeof(ST_double));
    dmeans = (ST_double *)malloc((size_t)nd * sizeof(ST_double));
    ST_int *nref = (ST_int *)calloc((size_t)in.nsrc, sizeof(ST_int));
    if (!means || !S || !ss || !sd || !is_coll || !keep || !Dc || !dcols || !dlev || !dmeans ||
        !nref)
    {
        free(nref);
        rc = 920;
        goto cleanup;
    }
    /* The columns in D: every column, or the dense ones of a structured
     * design. A variable's own column (no level) whose variable no other
     * column reads is centered where it was loaded; the others (indicators,
     * a variable read twice) get columns of their own. D then takes memory
     * only for those: no copy of the data, and no pages to map. */
    for (ST_int k = 0; k < K; k++)
        nref[in.src[k]]++;
    ST_int n_own = 0;
    for (ST_int k = 0, j = 0; k < K; k++)
    {
        if (structured && lay.dpos[k] < 0)
            continue;
        dcols[j] = cols[k];
        dlev[j] = in.level[k];
        const int in_place = in.level[k] < 0 && nref[in.src[k]] == 1;
        Dc[j] = in_place ? (ST_double *)job->fd.data.vars[in.src[k]].data.dbl : NULL;
        n_own += !in_place;
        j++;
    }
    free(nref);
    if (n_own > 0)
    {
        Dblock = (ST_double *)ctools_safe_cacheline_alloc2((size_t)N * (size_t)n_own,
                                                           sizeof(ST_double));
        if (!Dblock)
        {
            rc = 920;
            goto cleanup;
        }
        for (ST_int j = 0, o = 0; j < nd; j++)
            if (!Dc[j])
                Dc[j] = Dblock + (size_t)(o++) * N;
    }
    const ST_double *const *D = (const ST_double *const *)Dc;
    /* The means: with an absorbed variable from its groups' sums, which take
     * every row already (one pass over the data less) */
    ST_int G = 0;
    if (in.absorb)
    {
        lv = (ST_int *)malloc((size_t)N * sizeof(ST_int));
        if (!lv)
        {
            rc = 920;
            goto cleanup;
        }
        if (creg_level_ids(absvals, N, lv, &G) != 0 || G < 1)
        {
            rc = 920;
            goto cleanup;
        }
        gsum = (ST_double *)malloc((size_t)K * G * sizeof(ST_double));
        gcount = (ST_double *)malloc((size_t)G * sizeof(ST_double));
        if (!gsum || !gcount)
        {
            rc = 920;
            goto cleanup;
        }
        if ((rc = creg_group_sums(cols, in.level, K, omega, N, lv, G, gsum, gcount)))
            goto cleanup;
        /* (D's columns are the model's columns here: no structured design) */
        for (ST_int k = 0; k < K; k++)
        {
            dd_real t = {0.0, 0.0};
            for (ST_int g = 0; g < G; g++)
                t = dd_add_d(t, gsum[(size_t)k * G + g]);
            dmeans[k] = t.hi + t.lo;
        }
    }
    else if ((rc = creg_column_sums(dcols, dlev, nd, omega, N, NULL, 1, dmeans)))
        goto cleanup;
    for (ST_int j = 0; j < nd; j++)
        dmeans[j] /= W;
    /* Centered sums of squares of every column (the standardized
     * coefficients and, without a constant, tsscons and the hascons
     * check use them). With a constant and nothing absorbed, D's columns
     * are the centered ones and the cross products' diagonal holds these
     * sums (step 4): no pass of their own. With an absorbed variable only
     * the dependent variable's is read (the total sum of squares; areg
     * posts no standardized coefficients). */
    const int ss_from_cross = in.cons && !in.absorb;
    {
        ST_double *dss = NULL;
        const ST_int nss = in.absorb ? 1 : nd;
        if (!ss_from_cross)
        {
            dss = (ST_double *)malloc((size_t)nd * sizeof(ST_double));
            if (!dss)
            {
                rc = 920;
                goto cleanup;
            }
            rc = creg_column_sums(dcols, dlev, nss, omega, N, dmeans, 2, dss);
        }
        for (ST_int k = 0, j = 0; k < K && !rc; k++)
        {
            if (structured && lay.dpos[k] < 0)
                continue;
            means[k] = dmeans[j];
            ss[k] = dss && j < nss ? dss[j] : 0.0;
            j++;
        }
        free(dss);
        if (rc)
            goto cleanup;
    }
    /* an indicator's mean and sum of squares from its level's (weighted)
     * count c: c / W and c - c^2 / W */
    for (ST_int f = 0; structured && f < lay.nf; f++)
    {
        ST_double *cnt = (ST_double *)malloc((size_t)lay.L[f] * sizeof(ST_double));
        if (!cnt)
        {
            rc = 920;
            goto cleanup;
        }
        rc = creg_factor_sums(lay.fv[f], lay.L[f], NULL, 0, omega, N, cnt, NULL);
        for (ST_int k = 0; k < K && !rc; k++)
        {
            if (lay.fidx[k] != f)
                continue;
            const ST_double c = cnt[lay.lev[k]];
            means[k] = c / W;
            ss[k] = c - c * c / W;
        }
        free(cnt);
        if (rc)
            goto cleanup;
    }

    /* the absorbed groups' means (their sums were taken above) */
    for (ST_int k = 0; in.absorb && k < K; k++)
        for (ST_int g = 0; g < G; g++)
            gsum[(size_t)k * G + g] /= gcount[g];

    int cons = in.cons, hascons = in.hascons;
    int cons_added = 0;
    ST_int Kk = 0;
    ST_double *Akk = NULL;
    /* The cross products take the fast arrangement first (plain sums over
     * short runs, the runs added error-free: cregress_cross.c); when the
     * sweep then omits a regressor or a variance inflation passes
     * CREG_FAST_VIF they are formed again error-free, so that which
     * regressors are omitted, and ill-conditioned fits, rest on the precise
     * sums. */
    int precise_xx = 0;

refit:
    creg_build(dcols, dlev, nd, N, cons ? dmeans : NULL, in.absorb ? gsum : NULL, lv, G, Dc);
    t_prep = ctools_timer_seconds() - t_mark;
    t_mark = ctools_timer_seconds();

    /* ---------------------------------------------------------------
     * 4. Cross products
     * --------------------------------------------------------------- */
cross:
    if (structured)
        rc = creg_struct_cross(&lay, D, N, omega, cons ? means : NULL, 0, precise_xx, S);
    else
        rc = creg_cross_cols(D, omega, N, K, precise_xx, S);
    if (rc)
        goto cleanup;
    if (ss_from_cross && !cons_added)
    {
        for (ST_int k = 0; k < K; k++)
        {
            if (!structured || lay.dpos[k] >= 0)
                ss[k] = S[(size_t)k * K + k];
        }
    }
    t_cross += ctools_timer_seconds() - t_mark;
    t_mark = ctools_timer_seconds();

    /* ---------------------------------------------------------------
     * 5. Collinearity and the inverse
     * --------------------------------------------------------------- */
    Kk = 0;
    free(Ac);
    Ac = NULL;
    if (Kx > 0)
    {
        ST_double *Sxx = (ST_double *)malloc((size_t)Kx * Kx * sizeof(ST_double));
        free(ginv);
        ginv = (ST_double *)malloc((size_t)Kx * Kx * sizeof(ST_double));
        if (!Sxx || !ginv)
        {
            free(Sxx);
            rc = 920;
            goto cleanup;
        }
        for (ST_int j = 0; j < Kx; j++)
            for (ST_int k = 0; k < Kx; k++)
                Sxx[(size_t)j * Kx + k] = S[(size_t)(j + 1) * K + k + 1];
        /* regress: with factor variables the regressors are swept in
         * order and a later collinear one is omitted (as _rmcoll); without,
         * the sweep pivots on the largest remaining diagonal */
        ST_int rank = 0;
        const int irc = in.ordered ? ctools_invsym_ordered(Sxx, Kx, ginv, &rank)
                                   : ctools_invsym(Sxx, Kx, ginv, &rank);
        free(Sxx);
        if (irc)
        {
            rc = 920;
            goto cleanup;
        }
        for (ST_int j = 0; j < Kx; j++)
        {
            is_coll[j] = ginv[(size_t)j * Kx + j] == 0.0;
            if (!is_coll[j])
                keep[Kk++] = j + 1; /* the column of D */
        }
    }
    Ac = (ST_double *)malloc(((size_t)Kk * Kk + 1) * sizeof(ST_double));
    free(b);
    b = (ST_double *)malloc(((size_t)Kk + 2) * sizeof(ST_double));
    if (!Ac || !b)
    {
        rc = 920;
        goto cleanup;
    }
    for (ST_int j = 0; j < Kk; j++)
        for (ST_int k = 0; k < Kk; k++)
            Ac[(size_t)j * Kk + k] = ginv[(size_t)(keep[j] - 1) * Kx + keep[k] - 1];
    /* the variance inflation of the unscaled problem, diag(S) diag(S^-1) */
    ST_double vif_max = 0.0;
    for (ST_int j = 0; j < Kk; j++)
    {
        const ST_double v = S[(size_t)keep[j] * K + keep[j]] * Ac[(size_t)j * Kk + j];
        if (v > vif_max)
            vif_max = v;
    }
    if (!precise_xx && (Kk < Kx || !(vif_max <= CREG_FAST_VIF)))
    {
        precise_xx = 1;
        t_solve += ctools_timer_seconds() - t_mark;
        t_mark = ctools_timer_seconds();
        goto cross;
    }
    for (ST_int j = 0; j < Kk; j++)
    {
        long double s = 0.0L;
        for (ST_int k = 0; k < Kk; k++)
            s += (long double)Ac[(size_t)j * Kk + k] * S[keep[k]];
        b[j] = (ST_double)s;
    }

    /* hascons: the constant must lie in the span of the regressors. The
     * regression of a constant on them leaves the residual sum of squares
     * W - (W m)' (X'WX)^-1 (W m); a share of W above 1e-8 means it does
     * not, and regress then notes "option hascons false" and fits a
     * constant. */
    if (hascons)
    {
        long double q = 0.0L;
        for (ST_int j = 0; j < Kk; j++)
            for (ST_int k = 0; k < Kk; k++)
                q += (long double)means[keep[j]] * Ac[(size_t)j * Kk + k] * means[keep[k]];
        const ST_double r1 = 1.0 - (ST_double)(q * W);
        if (!(fabs(r1) <= 1e-8))
        {
            hascons = 0;
            cons = 1;
            cons_added = 1;
            goto refit;
        }
    }
    Akk = Ac;

    /* ---------------------------------------------------------------
     * 6. Residuals and sums of squares
     * --------------------------------------------------------------- */
    /* Ill-conditioned regressors (the largest diag(S) diag(S^-1), a
     * variance inflation factor of the unscaled problem, above
     * CREG_REFINE_VIF) lose digits in the sweep: one step of iterative
     * refinement, b += (X'WX)^-1 X'W e with compensated sums, restores them,
     * so that an exactly fitted subgroup leaves residuals at rounding
     * level, as regress's do. */
    const int refine = Kk > 0 && vif_max > CREG_REFINE_VIF;
    const int need_e = in.vce != CREG_VCE_OLS || refine;
    if (need_e)
    {
        e = (ST_double *)malloc((size_t)N * sizeof(ST_double));
        if (!e)
        {
            rc = 920;
            goto cleanup;
        }
    }
    ST_double rss = 0.0;
    if (structured)
        rc = creg_struct_residuals(&lay, D, N, keep, Kk, b, cons ? means : NULL, omega, e, &rss);
    else
        rc = creg_residuals(D, N, keep, Kk, b, omega, e, &rss);
    if (rc)
        goto cleanup;
    if (refine)
    {
        ST_double *g = (ST_double *)malloc((size_t)Kk * sizeof(ST_double));
        if (!g)
        {
            rc = 920;
            goto cleanup;
        }
        rc = structured ? creg_struct_xte(&lay, D, N, keep, Kk, cons ? means : NULL, e, omega, g)
                        : creg_xte(D, N, keep, Kk, e, omega, g);
        if (rc)
        {
            free(g);
            goto cleanup;
        }
        for (ST_int j = 0; j < Kk; j++)
        {
            long double d = 0.0L;
            for (ST_int k = 0; k < Kk; k++)
                d += (long double)Ac[(size_t)j * Kk + k] * g[k];
            b[j] += (ST_double)d;
        }
        free(g);
        if (structured)
            rc = creg_struct_residuals(&lay, D, N, keep, Kk, b, cons ? means : NULL, omega, e,
                                       &rss);
        else
            rc = creg_residuals(D, N, keep, Kk, b, omega, e, &rss);
        if (rc)
            goto cleanup;
    }
    if (rss < 0)
        rss = 0;

    /* The constant: the mean of y less the means of the regressors times
     * their coefficients (with an absorbed variable, the overall means) */
    ST_double b_cons = 0.0;
    if (cons)
    {
        long double s = means[0];
        for (ST_int j = 0; j < Kk; j++)
            s -= (long double)means[keep[j]] * b[j];
        b_cons = (ST_double)s;
    }

    /* Total sum of squares: about the mean with a constant (or hascons,
     * tsscons, an absorbed variable), about zero otherwise */
    const int centered_tss = cons || hascons || in.tsscons || in.absorb;
    const ST_double tss = centered_tss ? ss[0] : S[0];
    /* regress: a residual sum of squares at most 1e-14 of the total is a
     * perfect fit (rss 0, rmse 0, F and ll missing). areg applies the same
     * floor to rss but its robust and cluster meat still uses the actual
     * residuals, so they are kept with an absorbed variable. */
    if (rss <= CREG_RSS_FLOOR * tss)
    {
        rss = 0.0;
        if (e && !in.absorb)
            memset(e, 0, (size_t)N * sizeof(ST_double));
    }
    ST_double mss = tss - rss;
    /* tsscons without a constant in the span: a fit worse than the mean
     * gives regress's mss 0, F 0 and a missing R-squared */
    const int tss_worse = in.tsscons && !cons && mss < 0;
    if (tss_worse)
        mss = 0.0;
    /* the coefficients estimated, with the constant */
    const ST_int rank_b = Kk + (cons ? 1 : 0);
    /* the parameters the residual degrees of freedom count: areg counts
     * every absorbed level */
    const ST_double k_dof = in.absorb ? (ST_double)Kk + G : (ST_double)rank_b;
    /* iweights: regress posts the sum of the weights truncated as e(N) and
     * e(df_r), but its variance and the statistics divide by the sum
     * itself (N_dof) */
    const ST_double N_dof = (in.wtype == CREG_W_IW && !normalize) ? sum_w_raw : N_eff;
    ST_double df_r_ols = N_dof - k_dof;
    /* hascons and tsscons count one regressor as the constant */
    ST_double df_m = (ST_double)Kk - ((hascons || in.tsscons) && !cons ? 1 : 0);
    if (df_m < 0)
        df_m = 0;
    ST_double rmse = df_r_ols > 0 ? sqrt(rss / df_r_ols) : SV_missval;
    ST_double s2 = df_r_ols > 0 ? rss / df_r_ols : 0.0;
    if (in.mse1)
    {
        s2 = 1.0;
        rmse = 1.0;
    }
    const ST_double r2 = (tss > 0 && !tss_worse) ? mss / tss : SV_missval;
    /* (with iweights the truncated sum over the exact degrees of freedom) */
    const ST_double r2_a = (df_r_ols > 0 && tss > 0 && !tss_worse)
                               ? 1.0 - (1.0 - r2) * (N_eff - (centered_tss ? 1.0 : 0.0)) / df_r_ols
                               : SV_missval;
    /* Log likelihoods. With aweights regress adds half the sum of the log
     * weights (scaled to sum to N), the Jacobian of its weighted errors. */
    ST_double lnw = 0.0;
    if (in.wtype == CREG_W_AW)
    {
        const ST_double *wc[1] = {omega};
        ST_double *lw = (ST_double *)malloc((size_t)N * sizeof(ST_double));
        if (!lw)
        {
            rc = 920;
            goto cleanup;
        }
        ST_int i;
#pragma omp parallel for schedule(static) if (N > 200000)
        for (i = 0; i < N; i++)
            lw[i] = log(omega[i]);
        wc[0] = lw;
        rc = creg_column_sums(wc, NULL, 1, NULL, N, NULL, 1, &lnw);
        free(lw);
        if (rc)
            goto cleanup;
    }
    ST_double ll = SV_missval, ll_0 = SV_missval;
    if (rss > 0)
        ll = -0.5 * N_eff * (CREG_LN2PI + log(rss / N_eff) + 1.0) + 0.5 * lnw;
    /* the null model: the constant; with an absorbed variable, areg's
     * model of the absorbed indicators alone (y's within sum of squares) */
    const ST_double tss_0 = in.absorb ? S[0] : tss;
    if ((cons || hascons) && tss_0 > 0)
        ll_0 = -0.5 * N_eff * (CREG_LN2PI + log(tss_0 / N_eff) + 1.0) + 0.5 * lnw;

    /* standardized-coefficient factors: sd of every column over that of y */
    for (ST_int k = 0; k < K; k++)
        sd[k] = (ss[0] > 0 && (ss[k] > 0 || k == 0)) ? sqrt(ss[k] / ss[0]) : SV_missval;

    /* The inverse cross products with the constant (last): with OLS times
     * s^2 the covariance; regress posts them unscaled as e(V_modelbased) */
    const ST_int m = rank_b;
    Afull = (ST_double *)malloc(((size_t)m * m + 1) * sizeof(ST_double));
    V = (ST_double *)calloc((size_t)m * m + 1, sizeof(ST_double));
    Vmb = (ST_double *)calloc((size_t)m * m + 1, sizeof(ST_double));
    shiftk = (ST_double *)malloc(((size_t)Kk + 1) * sizeof(ST_double));
    if (!Afull || !V || !Vmb || !shiftk)
    {
        rc = 920;
        goto cleanup;
    }
    for (ST_int j = 0; j < Kk; j++)
        shiftk[j] = means[keep[j]];
    if (cons)
        ctools_inverse_add_constant(Akk, Kk, shiftk, W, Afull);
    else
        memcpy(Afull, Akk, (size_t)Kk * Kk * sizeof(ST_double));
    {
        /* in the weights' own units (regress scales aweights and pweights
         * only for the fit) */
        const ST_double unit = normalize ? (ST_double)N / sum_w_raw : 1.0;
        for (ST_int j = 0; j < m * m; j++)
            Vmb[j] = unit * Afull[j];
    }
    t_solve += ctools_timer_seconds() - t_mark;
    t_mark = ctools_timer_seconds();

    /* ---------------------------------------------------------------
     * 7. Covariance
     * --------------------------------------------------------------- */
    ST_double df_r = df_r_ols;
    if (in.vce == CREG_VCE_OLS)
    {
        for (ST_int j = 0; j < m * m; j++)
            V[j] = s2 * Afull[j];
    }
    else if (m > 0)
    {
        /* a design without indicators by level goes through the same code
         * with the dense layout */
        if (!structured && creg_layout_dense(&dlay, K) != 0)
        {
            rc = 920;
            goto cleanup;
        }
        const creg_layout *vl = structured ? &lay : &dlay;
        /* The sandwich from the indicators by level: the meat of the
         * centered regressors and the constant, the bread diag((X'WX)^-1,
         * 1/W), then the constant moved back to the regressors' units:
         * cons = c - m'b. HC1, HC2 and HC3: the meat sum a_i z_i z_i' with
         * a = (w e)^2 (fweights: w e^2), e scaled by the leverage for HC2
         * and HC3; clusters: sum over clusters u_c u_c', u_c the sum of the
         * cluster's w e z. */
        const ST_int KS = K + (cons ? 1 : 0);
        ST_double adj = 1.0;
        long double *Mcl = NULL;
        ST_double *Sm = NULL;
        if (in.vce == CREG_VCE_CLUSTER)
        {
            df_r = (ST_double)N_clust - 1.0;
            const ST_double denom = N_dof - k_dof;
            adj = (N_clust >= 2 && denom > 0)
                      ? ((N_dof - 1.0) / denom) * ((ST_double)N_clust / (N_clust - 1))
                      : 0.0;
            ST_double *sw = (ST_double *)malloc((size_t)N * sizeof(ST_double));
            ST_double *U = (ST_double *)malloc((size_t)N_clust * m * sizeof(ST_double) + 1);
            Mcl = (long double *)calloc((size_t)m * m, sizeof(long double));
            if (!sw || !U || !Mcl)
            {
                free(sw);
                free(U);
                free(Mcl);
                rc = 920;
                goto cleanup;
            }
            ST_int i;
#pragma omp parallel for schedule(static) if (N > 200000)
            for (i = 0; i < N; i++)
                sw[i] = omega ? e[i] * omega[i] : e[i];
            rc = adj > 0 ? creg_struct_cluster_scores(vl, D, N, keep, Kk, cons ? means : NULL, sw,
                                                      cl, N_clust, cons, U)
                         : 0;
            free(sw);
            if (rc)
            {
                free(U);
                free(Mcl);
                goto cleanup;
            }
            /* sum over clusters of u_c u_c', in cluster order */
            ST_int r;
#pragma omp parallel for schedule(dynamic, 1) if (adj > 0 && (double)N_clust * m * m > CREG_PARALLEL)
            for (r = 0; r < m; r++)
            {
                for (ST_int c = 0; adj > 0 && c < N_clust; c++)
                {
                    const ST_double *u = U + (size_t)c * m;
                    const long double ur = u[r];
                    for (ST_int q = r; q < m; q++)
                        Mcl[(size_t)r * m + q] += ur * u[q];
                }
                for (ST_int q = r + 1; q < m; q++)
                    Mcl[(size_t)q * m + r] = Mcl[(size_t)r * m + q];
            }
            free(U);
        }
        else
        {
            const ST_double *res = e;
            if (in.vce == CREG_VCE_HC2 || in.vce == CREG_VCE_HC3)
            {
                h = (ST_double *)malloc((size_t)N * sizeof(ST_double));
                scaled_e = (ST_double *)malloc((size_t)N * sizeof(ST_double));
                if (!h || !scaled_e)
                {
                    rc = 920;
                    goto cleanup;
                }
                /* the leverage of a row; with fweights that of each of its
                 * copies, without the weight */
                if ((rc = creg_struct_leverage(vl, D, N, keep, Kk, Akk, cons ? means : NULL,
                                               in.wtype == CREG_W_FW ? NULL : omega,
                                               cons ? 1.0 / W : 0.0, h)))
                    goto cleanup;
                const int hc2 = in.vce == CREG_VCE_HC2;
                ST_int i;
#pragma omp parallel for schedule(static) if (N > 200000)
                for (i = 0; i < N; i++)
                {
                    const ST_double one_h = 1.0 - h[i];
                    /* a row with leverage one (a singleton factor level) is
                     * fitted exactly: regress gives it no contribution */
                    if (e[i] == 0.0 || !(one_h > 1e-8))
                        scaled_e[i] = 0.0;
                    else
                        scaled_e[i] = hc2 ? e[i] / sqrt(one_h) : e[i] / one_h;
                }
                res = scaled_e;
            }
            else
                adj = df_r_ols > 0 ? N_dof / df_r_ols : 0.0;
            ST_double *a = (ST_double *)malloc((size_t)N * sizeof(ST_double));
            Sm = (ST_double *)malloc((size_t)KS * KS * sizeof(ST_double));
            if (!a || !Sm)
            {
                free(a);
                free(Sm);
                rc = 920;
                goto cleanup;
            }
            ST_int i;
#pragma omp parallel for schedule(static) if (N > 200000)
            for (i = 0; i < N; i++)
            {
                const ST_double ei = res[i];
                if (!omega)
                    a[i] = ei * ei;
                else if (in.wtype == CREG_W_FW)
                    a[i] = omega[i] * ei * ei;
                else
                {
                    const ST_double we = omega[i] * ei;
                    a[i] = we * we;
                }
            }
            rc = creg_struct_cross(vl, D, N, a, cons ? means : NULL, cons, 0, Sm);
            free(a);
            if (rc)
            {
                free(Sm);
                goto cleanup;
            }
        }
        /* the kept columns and the constant */
        long double *Mc = Mcl ? Mcl : (long double *)malloc((size_t)m * m * sizeof(long double));
        long double *Bc = (long double *)calloc((size_t)m * m, sizeof(long double));
        long double *tmp = (long double *)malloc((size_t)m * m * sizeof(long double));
        if (!Mc || !Bc || !tmp)
        {
            free(Sm);
            free(Mc);
            free(Bc);
            free(tmp);
            rc = 920;
            goto cleanup;
        }
        for (ST_int r = 0; r < m; r++)
        {
            const ST_int cr = r < Kk ? keep[r] : K;
            for (ST_int c = 0; c < m; c++)
            {
                const ST_int cc = c < Kk ? keep[c] : K;
                if (Sm)
                    Mc[(size_t)r * m + c] = Sm[(size_t)cr * KS + cc];
                if (r < Kk && c < Kk)
                    Bc[(size_t)r * m + c] = Akk[(size_t)r * Kk + c];
            }
        }
        if (cons)
            Bc[(size_t)Kk * m + Kk] = 1.0L / W;
        free(Sm);
        /* Vc = Bc Mc Bc */
        for (ST_int r = 0; r < m; r++)
            for (ST_int c = 0; c < m; c++)
            {
                long double s = 0.0L;
                for (ST_int q = 0; q < m; q++)
                    s += Bc[(size_t)r * m + q] * Mc[(size_t)q * m + c];
                tmp[(size_t)r * m + c] = s;
            }
        for (ST_int r = 0; r < m; r++)
            for (ST_int c = 0; c < m; c++)
            {
                long double s = 0.0L;
                for (ST_int q = 0; q < m; q++)
                    s += tmp[(size_t)r * m + q] * Bc[(size_t)q * m + c];
                Mc[(size_t)r * m + c] = s;
            }
        if (cons)
        {
            /* T Vc T' with T = [I 0; -m' 1] */
            long double *vb = (long double *)calloc((size_t)Kk + 1, sizeof(long double));
            if (!vb)
            {
                free(Mc);
                free(Bc);
                free(tmp);
                rc = 920;
                goto cleanup;
            }
            for (ST_int r = 0; r < Kk; r++)
                for (ST_int q = 0; q < Kk; q++)
                    vb[r] += Mc[(size_t)r * m + q] * means[keep[q]];
            long double mvm = 0.0L, mvc = 0.0L;
            for (ST_int r = 0; r < Kk; r++)
            {
                mvm += (long double)means[keep[r]] * vb[r];
                mvc += (long double)means[keep[r]] * Mc[(size_t)r * m + Kk];
            }
            const long double vcc = Mc[(size_t)Kk * m + Kk] - 2.0L * mvc + mvm;
            for (ST_int r = 0; r < Kk; r++)
            {
                const long double vrc = Mc[(size_t)r * m + Kk] - vb[r];
                Mc[(size_t)r * m + Kk] = vrc;
                Mc[(size_t)Kk * m + r] = vrc;
            }
            Mc[(size_t)Kk * m + Kk] = vcc;
            free(vb);
        }
        for (ST_int j = 0; j < m * m; j++)
            V[j] = adj > 0 ? (ST_double)(Mc[j] * adj) : 0.0;
        free(Mc);
        free(Bc);
        free(tmp);
        /* symmetric to the last bit */
        for (ST_int r = 0; r < m; r++)
            for (ST_int c = r + 1; c < m; c++)
                V[(size_t)c * m + r] = V[(size_t)r * m + c];
    }

    /* Rank of V and the model test, F = b_s' V_s^-1 b_s / q over the tested
     * coefficients s: the regressors without the constant (with tsscons, all
     * but the last regressor, which stands for it; with hascons, all of
     * them). regress: when V has lower rank than the coefficients, df_m is
     * that rank less the constant and F is missing. areg: df_m is the rank
     * of the regressors' block, and F is missing below their number. */
    const ST_int vrank = creg_rank(V, m, NULL, NULL);
    if (vrank < 0)
    {
        rc = 920;
        goto cleanup;
    }
    ST_double F = SV_missval;
    ST_double df_m_post = df_m;
    ST_int vrank_post = vrank;
    if (in.vce == CREG_VCE_OLS && !in.absorb)
    {
        if (tss_worse)
            F = 0.0;
        else if (df_m > 0 && in.mse1)
            F = mss / df_m; /* the error variance is one */
        else if (df_m > 0 && df_r_ols > 0 && rss > 0)
            F = (mss / df_m) / (rss / df_r_ols);
        else if (df_m == 0)
            F = 0.0;
    }
    else
    {
        const int last_is_cons = in.tsscons && !cons;
        const ST_int q_n = Kk - (last_is_cons ? 1 : 0);
        const int c_adj = cons || last_is_cons;
        if (!in.absorb && vrank < rank_b && rss > 0)
        {
            df_m_post = (ST_double)(vrank - c_adj > 0 ? vrank - c_adj : 0);
        }
        else if (q_n > 0)
        {
            ST_double *Vs = (ST_double *)malloc((size_t)q_n * q_n * sizeof(ST_double));
            if (!Vs)
            {
                rc = 920;
                goto cleanup;
            }
            for (ST_int i = 0; i < q_n; i++)
                for (ST_int j = 0; j < q_n; j++)
                    Vs[(size_t)i * q_n + j] = V[(size_t)i * m + j];
            ST_double wald = 0.0;
            const ST_int q = creg_rank(Vs, q_n, b, &wald);
            free(Vs);
            if (q < 0)
            {
                rc = 920;
                goto cleanup;
            }
            df_m_post = (ST_double)q;
            if (q == q_n && q > 0 && df_r > 0)
                F = wald / q;
            /* areg's projection route (clusters other than the absorbed
             * variable): e(rank) from a pivoted QR of V, tolerance 1e-9 */
            if (in.absorb && in.projection)
            {
                const ST_int rq = creg_rank_qr(V, m, 1e-9);
                if (rq < 0)
                {
                    rc = 920;
                    goto cleanup;
                }
                vrank_post = rq < m ? rq : m;
            }
        }
        else
        {
            df_m_post = 0;
            F = 0.0;
        }
    }
    t_vce = ctools_timer_seconds() - t_mark;
    /* iweights: e(df_r) from the truncated sum, as regress posts it */
    if (in.wtype == CREG_W_IW && !normalize && in.vce != CREG_VCE_CLUSTER)
        df_r = N_eff - k_dof;

    /* areg's test of the absorbed indicators: the R-squared of the
     * regression without them (pooled cross products: within plus between) */
    ST_double r2_c = SV_missval;
    if (in.absorb && in.absorbtest && tss > 0)
    {
        Spool = (ST_double *)malloc((size_t)K * K * sizeof(ST_double));
        gpool = (ST_double *)malloc(((size_t)Kk + 1) * ((size_t)Kk + 1) * sizeof(ST_double));
        if (!Spool || !gpool)
        {
            rc = 920;
            goto cleanup;
        }
        memcpy(Spool, S, (size_t)K * K * sizeof(ST_double));
        for (ST_int j = 0; j < K; j++)
            for (ST_int k = j; k < K; k++)
            {
                long double s = 0.0L;
                for (ST_int g = 0; g < G; g++)
                    s += (long double)gcount[g] * (gsum[(size_t)j * G + g] - means[j]) *
                         (gsum[(size_t)k * G + g] - means[k]);
                Spool[(size_t)j * K + k] += (ST_double)s;
                if (k != j)
                    Spool[(size_t)k * K + j] = Spool[(size_t)j * K + k];
            }
        ST_double rss_c = Spool[0];
        if (Kk > 0)
        {
            ST_double *Px = (ST_double *)malloc((size_t)Kk * Kk * sizeof(ST_double));
            ST_double *Pi = (ST_double *)malloc((size_t)Kk * Kk * sizeof(ST_double));
            if (!Px || !Pi)
            {
                free(Px);
                free(Pi);
                rc = 920;
                goto cleanup;
            }
            for (ST_int j = 0; j < Kk; j++)
                for (ST_int k = 0; k < Kk; k++)
                    Px[(size_t)j * Kk + k] = Spool[(size_t)keep[j] * K + keep[k]];
            ST_int rk = 0;
            if (ctools_invsym(Px, Kk, Pi, &rk) == 0)
            {
                long double q = 0.0L;
                for (ST_int j = 0; j < Kk; j++)
                    for (ST_int k = 0; k < Kk; k++)
                        q += (long double)Spool[keep[j]] * Pi[(size_t)j * Kk + k] *
                             Spool[keep[k]];
                rss_c = Spool[0] - (ST_double)q;
            }
            free(Px);
            free(Pi);
        }
        r2_c = 1.0 - rss_c / tss;
    }

    /* the results, for creg_save */
    job->Kk = Kk;
    job->m = m;
    job->cons = cons;
    job->cons_added = cons_added;
    job->b_cons = b_cons;
    job->rss = rss;
    job->mss = mss;
    job->tss = tss;
    job->df_m_post = df_m_post;
    job->df_r = df_r;
    job->df_r_ols = df_r_ols;
    job->r2 = r2;
    job->r2_a = r2_a;
    job->F = F;
    job->rmse = rmse;
    job->ll = ll;
    job->ll_0 = ll_0;
    job->vrank_post = vrank_post;
    job->tss_w = S[0];
    job->N_clust = N_clust;
    job->G = G;
    job->r2_c = r2_c;
    job->is_coll = is_coll;
    job->b = b;
    job->sd = sd;
    job->V = V;
    job->Vmb = Vmb;
    is_coll = NULL;
    b = sd = V = Vmb = NULL;
    job->t_prep = t_prep;
    job->t_cross = t_cross;
    job->t_solve = t_solve;
    job->t_vce = t_vce;

cleanup:
    job->t_end = ctools_timer_seconds();
    creg_layout_free(&lay);
    creg_layout_free(&dlay);
    free(dcols);
    free(dlev);
    free(dmeans);
    free(means);
    ctools_aligned_free(Dblock);
    free(Dc);
    free(S);
    free(ginv);
    free(Ac);
    free(b);
    free(e);
    free(Afull);
    free(V);
    free(Vmb);
    free(sd);
    free(ss);
    free(gsum);
    free(gcount);
    free(shiftk);
    free(h);
    free(scaled_e);
    free(Spool);
    free(gpool);
    free(lv);
    free(cl);
    free(keep);
    free(is_coll);
    return rc;
}

/* Step 8 of the fit: the results to the __cregress_* scalars and matrices
 * (cregress.ado documents them), on Stata's thread */
static ST_retcode creg_save(creg_job *j)
{
    ST_retcode rc = 0;
    char name[64];
    const double t_save = ctools_timer_seconds();
    const creg_input *in = &j->in;
    const ST_int K = in->K, Kx = K - 1;
#define CREG_SAVE(nm, val)                                                                         \
    do                                                                                             \
    {                                                                                              \
        if ((rc = ctools_scal_save("__cregress_" nm, (val))))                                      \
            return rc;                                                                             \
    } while (0)
    CREG_SAVE("N", j->N_eff);
    CREG_SAVE("nobs", (ST_double)j->N);
    CREG_SAVE("sum_w", in->wtype ? j->sum_w_raw : (ST_double)j->N);
    CREG_SAVE("K_keep", (ST_double)j->Kk);
    CREG_SAVE("has_cons", (ST_double)j->cons);
    CREG_SAVE("cons_added", (ST_double)j->cons_added);
    CREG_SAVE("cons", j->b_cons);
    CREG_SAVE("rss", j->rss);
    CREG_SAVE("mss", j->mss);
    CREG_SAVE("tss", j->tss);
    CREG_SAVE("df_m", j->df_m_post);
    CREG_SAVE("df_r", j->df_r);
    CREG_SAVE("df_r_ols", j->df_r_ols);
    CREG_SAVE("r2", j->r2);
    CREG_SAVE("r2_a", j->r2_a);
    CREG_SAVE("F", j->F);
    CREG_SAVE("rmse", j->rmse);
    CREG_SAVE("ll", j->ll);
    CREG_SAVE("ll_0", j->ll_0);
    CREG_SAVE("rank", (ST_double)j->vrank_post);
    CREG_SAVE("tss_w", j->tss_w);
    CREG_SAVE("N_clust", (ST_double)j->N_clust);
    CREG_SAVE("k_absorb", (ST_double)j->G);
    CREG_SAVE("r2_c", j->r2_c);
    for (ST_int c = 0; c < Kx; c++)
    {
        snprintf(name, sizeof(name), "__cregress_collinear_%d", (int)(c + 1));
        if ((rc = ctools_scal_save(name, (ST_double)j->is_coll[c])))
            return rc;
    }
    for (ST_int c = 0; c < j->Kk; c++)
    {
        snprintf(name, sizeof(name), "__cregress_beta_%d", (int)(c + 1));
        if ((rc = ctools_scal_save(name, j->b[c])))
            return rc;
    }
    if ((rc = creg_save_results("__cregress_sd", j->sd, K)))
        return rc;
    if ((rc = creg_store_matrix("__cregress_V", j->V, j->m)))
        return rc;
    if (in->vce != CREG_VCE_OLS && (rc = creg_store_matrix("__cregress_Vmb", j->Vmb, j->m)))
        return rc;
    if ((rc = creg_hrows(&j->fd, in, j->N)))
        return rc;
    CREG_SAVE("time_load", j->t_load);
    CREG_SAVE("time_prep", j->t_prep);
    CREG_SAVE("time_cross", j->t_cross);
    CREG_SAVE("time_solve", j->t_solve);
    CREG_SAVE("time_vce", j->t_vce);
    CREG_SAVE("time_total", (j->t_end - j->t0) + (ctools_timer_seconds() - t_save));
    /* when the computation ended, on the clock of _ctools_clock */
    CREG_SAVE("time_end", j->t_end);
#undef CREG_SAVE
    CTOOLS_SAVE_THREAD_INFO("__cregress");
    return rc;
}

/* "fit": the whole fit in this call */
static ST_retcode cregress_fit(void)
{
    creg_job j;
    creg_job_init(&j);
    ST_retcode rc = creg_load(&j);
    if (!rc && !j.lost)
        rc = creg_compute(&j);
    if (!rc && !j.lost)
        rc = creg_save(&j);
    creg_job_free(&j);
    return rc;
}

/* "fitstart" and "fitfinish": the fit of "fit" with its computation on a
 * thread of its own, which cregress.ado overlaps with Stata's e(sample) pass
 * (ereturn post reads every observation). fitstart loads the data (every
 * read and write of the data happens before it returns, the marker
 * included), saves e(N) and the observations (__cregress_N,
 * __cregress_nobs) and starts the computation (__cregress_started 1);
 * fitfinish waits for it and saves the results. A fit below
 * CREG_OVERLAP_MIN is finished in fitstart, results saved as by "fit"
 * (__cregress_started 0), and fitfinish is not called. A started computation reads only the job's memory and
 * calls nothing of Stata's. Any plugin call other than fitfinish (and the
 * clock and version queries) first joins and drops it: the dispatcher's
 * lifecycle cleanup, cregress_cleanup_state. */
static struct
{
    creg_job *job;
    pthread_t id;
    int thread;
} creg_started;

static void *creg_compute_thread(void *arg)
{
    creg_job *j = (creg_job *)arg;
#ifdef _OPENMP
    /* a new thread starts with the runtime's default team size */
    if (j->threads > 0)
        omp_set_num_threads(j->threads);
#endif
    j->rc = creg_compute(j);
    return NULL;
}

void cregress_cleanup_state(void)
{
    if (!creg_started.job)
        return;
    if (creg_started.thread)
        pthread_join(creg_started.id, NULL);
    creg_job_free(creg_started.job);
    free(creg_started.job);
    memset(&creg_started, 0, sizeof(creg_started));
}

static ST_retcode cregress_fitstart(void)
{
    cregress_cleanup_state();
    creg_job *j = (creg_job *)malloc(sizeof(creg_job));
    if (!j)
        return 920;
    creg_job_init(j);
    ST_retcode rc = creg_load(j);
    if (!rc && !j->lost)
        rc = ctools_scal_save("__cregress_N", j->N_eff);
    if (!rc && !j->lost)
        rc = ctools_scal_save("__cregress_nobs", (ST_double)j->N);
    if (rc || j->lost)
    {
        creg_job_free(j);
        free(j);
        return rc;
    }
    /* a small fit is finished here, as "fit" finishes it */
    if ((double)j->N * j->in.K < CREG_OVERLAP_MIN)
    {
        rc = creg_compute(j);
        if (!rc)
            rc = creg_save(j);
        creg_job_free(j);
        free(j);
        if (!rc)
            rc = ctools_scal_save("__cregress_started", 0.0);
        return rc;
    }
    if ((rc = ctools_scal_save("__cregress_started", 1.0)))
    {
        creg_job_free(j);
        free(j);
        return rc;
    }
    j->threads = ctools_get_max_threads();
    creg_started.job = j;
    pthread_attr_t attr;
    if (ctools_worker_attr_init(&attr) == 0)
    {
        if (pthread_create(&creg_started.id, &attr, creg_compute_thread, j) == 0)
            creg_started.thread = 1;
        pthread_attr_destroy(&attr);
    }
    /* without a thread of its own the computation runs here */
    if (!creg_started.thread)
        j->rc = creg_compute(j);
    return 0;
}

static ST_retcode cregress_fitfinish(void)
{
    creg_job *j = creg_started.job;
    if (!j)
    {
        ctools_error("cregress", "no fit started");
        return 198;
    }
    if (creg_started.thread)
        pthread_join(creg_started.id, NULL);
    memset(&creg_started, 0, sizeof(creg_started));
    ST_retcode rc = j->rc;
    if (!rc)
        rc = creg_save(j);
    creg_job_free(j);
    free(j);
    return rc;
}


/* "check [fw]": whether the data can raise none of the errors regress
 * raises before it estimates, so that cregress.ado may release the previous
 * results first (regress keeps them after such an error). With fw the first
 * variable is a frequency weight: a positive noninteger value is r(401);
 * every other variable is a factor variable: a negative or noninteger value
 * is r(452). Every observation of the in-range is read, a superset of any
 * sample; __cregress_check is 1 when no value would raise an error. */
static ST_retcode cregress_check(const char *args)
{
    const int fw = strstr(args, " fw") != NULL;
    const ST_int k = SF_nvars();
    ST_retcode rc;
    if (k < 1)
        return ctools_scal_save("__cregress_check", 1.0);
    int *idx = (int *)malloc((size_t)k * sizeof(int));
    if (!idx)
        return 920;
    for (ST_int j = 0; j < k; j++)
        idx[j] = j + 1;
    ctools_filtered_data fd;
    ctools_filtered_data_init(&fd);
    stata_retcode lrc = ctools_data_load(&fd, idx, (size_t)k, 0, 0,
                                         CTOOLS_LOAD_SKIP_IF | CTOOLS_LOAD_NO_SORT_ORDER);
    free(idx);
    if (lrc != STATA_OK)
    {
        ctools_filtered_data_free(&fd);
        return ctools_stata_rc(lrc);
    }
    const ST_int N = (ST_int)fd.data.nobs;
    int bad = 0;
    for (ST_int j = 0; j < k && !bad; j++)
    {
        if (fd.data.vars[j].type != STATA_TYPE_DOUBLE)
        {
            bad = 1;
            break;
        }
        const ST_double *x = fd.data.vars[j].data.dbl;
        const int weight = fw && j == 0;
#pragma omp parallel for schedule(static) if (N > 200000) reduction(| : bad)
        for (ST_int i = 0; i < N; i++)
        {
            const ST_double v = x[i];
            if (!(v < SV_missval))
                continue;
            if (weight ? (v > 0 && v != floor(v)) : (v < 0 || v != floor(v)))
                bad = 1;
        }
    }
    ctools_filtered_data_free(&fd);
    rc = ctools_scal_save("__cregress_check", bad ? 0.0 : 1.0);
    return rc;
}

ST_retcode cregress_main(const char *args)
{
    char sub[32];
    size_t n = 0;
    if (args == NULL)
        args = "";
    while (*args == ' ')
        args++;
    while (args[n] && args[n] != ' ' && n + 1 < sizeof(sub))
    {
        sub[n] = args[n];
        n++;
    }
    sub[n] = '\0';
    if (strcmp(sub, "fit") == 0)
        return cregress_fit();
    if (strcmp(sub, "fitstart") == 0)
        return cregress_fitstart();
    if (strcmp(sub, "fitfinish") == 0)
        return cregress_fitfinish();
    /* drops a started fit (the dispatcher's cleanup ran before this) */
    if (strcmp(sub, "fitdrop") == 0)
        return 0;
    if (strcmp(sub, "check") == 0)
        return cregress_check(args + n);
    ctools_error("cregress", "unknown subcommand '%s'", sub);
    return 198;
}
