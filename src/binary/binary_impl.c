/*
 * binary_impl.c
 *
 * The plugin side of clogistic and cprobit (binary_impl.h). The ado file
 * marks the sample and expands factor variables; this file loads the data,
 * runs the checks logit and probit run before they estimate, fits the
 * model on the engine of binary_model.h and returns what logit and probit
 * post.
 *
 * The fit, in order:
 *   1. Load each source variable once (the outcome, the regressors, the
 *      variables of i.f indicators), then the offset, the cluster variable
 *      and the weight, selected by the sample marker. With plain inputs the
 *      ado leaves the missing values to this load (__cbinary_screen): their
 *      rows are dropped and marked 0 (hdfe_screen_missing).
 *   2. The outcome must vary (r(2000) otherwise, as _rmcoll).
 *   3. Unless asis, the perfect-prediction screen of _rmcoll's logit option
 *      (bin_screen): the rows a rule predicts are dropped and marked 0, the
 *      term omitted; a term that separates the outcomes ends the fit with
 *      r(2000).
 *   4. Collinearity as _rmcoll judges it (bin_collinear), on the remaining
 *      terms and rows.
 *   5. ml's Newton-Raphson from the constant-only start (bin_newton).
 *   6. The covariance: the inverse of the negative Hessian (oim), of the
 *      scores' outer products (opg), or the sandwich of the scores (robust,
 *      one-way clusters).
 *
 * Everything that reads or writes Stata's data happens in step 1-3
 * (bin_load); steps 4-6 (bin_compute) use only memory the load filled and
 * may run on a thread of their own while Stata posts e(sample)
 * ("fitstart"/"fitfinish", as cregress).
 *
 * Part of the ctools Stata plugin suite.
 */

#include "binary_impl.h"
#include "binary_model.h"
#include "../cregress/cregress_cross.h"
#include "../cregress/cregress_factor.h"
#include "../ctools_config.h"
#include "../ctools_fvinfo.h"
#include "../ctools_ols.h"
#include "../ctools_release.h"
#include "../ctools_runtime.h"
#include "../ctools_spi.h"
#include "../ctools_threads.h"
#include "../ctools_types.h"
#include "../hdfe/hdfe_boot.h"
#include "../hdfe/hdfe_missing.h"
#include "../hdfe/hdfe_remap.h"

#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/* Indicator terms (i.f) at least, for the structured design */
#define BIN_STRUCT_MIN 3
/* fitstart overlaps the computation with Stata's e(sample) pass only from
 * this many loaded row-terms (N K): below it the thread, the second call
 * and the repost cost more than the computation they hide */
#define BIN_OVERLAP_MIN 250000.0
/* Iterations whose log likelihood the iteration log shows at most (the
 * ado's __cbinary_lls has one column more) */
#define BIN_LOG_MAX 799
/* The job's loaded data go to the release helper from this many bytes */
#define BIN_RELEASE_MIN ((size_t)8 << 20)

enum
{
    BIN_W_NONE = 0,
    BIN_W_FW = 2,
    BIN_W_PW = 3,
    BIN_W_IW = 4
};

enum
{
    BIN_VCE_OIM = 0,
    BIN_VCE_OPG = 1,
    BIN_VCE_ROBUST = 2,
    BIN_VCE_CLUSTER = 3
};

/* __cbinary_status: what the ado does with the call's results */
enum
{
    BIN_ST_OK = 0,
    BIN_ST_NOOBS = 1,     /* r(2000) no observations */
    BIN_ST_NOVARY = 2,    /* r(2000) outcome does not vary */
    BIN_ST_SEPARATE = 3,  /* r(2000) a term separates the outcomes (last rule) */
    BIN_ST_FALLBACK = 4,  /* the fit is left to Stata (__cbinary_why) */
    BIN_ST_ONEOBS = 5     /* r(2001) a single observation */
};

/* __cbinary_why for BIN_ST_FALLBACK */
enum
{
    BIN_WHY_GRAY = 1,       /* collinearity too close to _rmcoll's bound */
    BIN_WHY_NOTCONCAVE = 2, /* a (nearly) singular negative Hessian */
    BIN_WHY_ILLCOND = 3,    /* a final Hessian too ill-conditioned for seven digits */
    BIN_WHY_MISSING = 4,    /* a likelihood that is not finite */
    BIN_WHY_VCE = 5         /* a covariance that could not be formed */
};

typedef struct
{
    ST_int K;         /* terms (base placeholders included) */
    ST_int nsrc;      /* source variables, first in the plugin varlist */
    ST_int *src;      /* K: source variable of each term (0-based) */
    ST_double *level; /* K: the level a term indicates, or -1 */
    unsigned char *base; /* K: base placeholder (screened, never estimated) */
    int link;
    int cons;
    int wtype;
    int vce;
    int offset;
    int cluster;
    int asis;
    int screen;
    int verbose;
    bin_nr_opts nr;
} bin_input;

typedef struct
{
    bin_input in;
    ctools_filtered_data fd;
    int *var_idx;
    ST_int N;      /* rows of the final sample */
    ST_double *y;  /* N: 1 success, 0 failure */
    ST_double **x; /* K: each term's column on the final sample (loaded, or compacted copies) */
    ST_double *off, *w, *cl;
    int owns_cols; /* x, off, w, cl are copies (rows dropped by rules) */
    unsigned char *omit_pp; /* K: omitted by a rule */
    bin_rule *rules;
    ST_int nrules;
    int status;
    ST_double n0, n1, N_eff;
    double t0, t_load, t_screen, t_mark;
    /* the computation */
    ST_retcode rc;
    int threads;
    int why;
    unsigned char *omit_coll;
    ST_double *mns;
    ST_double b0;
    ST_int p, rank, N_clust;
    ST_double *b, *V, *Vmb, *grad; /* in e(b)'s layout: T + cons */
    bin_nr_result nr;
    ST_double *lls; /* the iteration log: iterations 0..nlls-1 */
    unsigned char *backed;
    ST_int nlls;
    ST_double N_cdf, N_cds;
    double t_coll, t_iter, t_vce, t_end;
} bin_job;

static void bin_input_free(bin_input *in)
{
    free(in->src);
    free(in->level);
    free(in->base);
    in->src = NULL;
    in->level = NULL;
    in->base = NULL;
}

static ST_retcode bin_scalar(const char *name, ST_double *value)
{
    if (SF_scal_use((char *)name, value) != 0 || !(*value < SV_missval))
    {
        ctools_error("cbinary", "missing setting %s", name);
        return 198;
    }
    return 0;
}

static ST_retcode bin_read_input(bin_input *in, int link)
{
    ST_double v;
    ST_retcode rc;
    memset(in, 0, sizeof(*in));
    in->link = link;
#define BIN_READ(field, name)                                                                      \
    do                                                                                             \
    {                                                                                              \
        if ((rc = bin_scalar(name, &v)))                                                           \
            return rc;                                                                             \
        in->field = (int)v;                                                                        \
    } while (0)
    BIN_READ(K, "__cbinary_K");
    BIN_READ(nsrc, "__cbinary_nsrc");
    BIN_READ(cons, "__cbinary_cons");
    BIN_READ(wtype, "__cbinary_wtype");
    BIN_READ(vce, "__cbinary_vce");
    BIN_READ(offset, "__cbinary_offset");
    BIN_READ(cluster, "__cbinary_cluster");
    BIN_READ(asis, "__cbinary_asis");
    BIN_READ(screen, "__cbinary_screen");
    BIN_READ(verbose, "__cbinary_verbose");
    BIN_READ(nr.maxiter, "__cbinary_iterate");
    BIN_READ(nr.use_nrtol, "__cbinary_use_nrtol");
#undef BIN_READ
    if ((rc = bin_scalar("__cbinary_tol", &in->nr.tol)) ||
        (rc = bin_scalar("__cbinary_ltol", &in->nr.ltol)) ||
        (rc = bin_scalar("__cbinary_nrtol", &in->nr.nrtol)))
        return rc;
    if (in->K < 0 || in->K > 46340 || in->nsrc < 1 || in->nsrc > in->K + 1 ||
        !(in->wtype == BIN_W_NONE || in->wtype == BIN_W_FW || in->wtype == BIN_W_PW ||
          in->wtype == BIN_W_IW) ||
        in->vce < 0 || in->vce > 3 || (in->vce == BIN_VCE_CLUSTER) != in->cluster ||
        in->nr.maxiter < 0 || in->screen < 0 || in->screen > 1)
    {
        ctools_error("cbinary", "invalid settings");
        return 198;
    }
    const ST_int K = in->K;
    in->src = (ST_int *)malloc((size_t)(K > 0 ? K : 1) * sizeof(ST_int));
    in->level = (ST_double *)malloc((size_t)(K > 0 ? K : 1) * sizeof(ST_double));
    in->base = (unsigned char *)calloc((size_t)(K > 0 ? K : 1), 1);
    if (!in->src || !in->level || !in->base)
        return 920;
    /* __cbinary_cols: row 1 the source variable of each term (1-based; the
     * outcome is source 1), row 2 the level it indicates or -1, row 3 1 for
     * a base placeholder */
    for (ST_int k = 0; k < K; k++)
    {
        ST_double s, l, b;
        if (SF_mat_el("__cbinary_cols", 1, k + 1, &s) != 0 ||
            SF_mat_el("__cbinary_cols", 2, k + 1, &l) != 0 ||
            SF_mat_el("__cbinary_cols", 3, k + 1, &b) != 0 || !(s >= 2 && s <= in->nsrc) ||
            s != floor(s) || !(l >= -1 && l < 1e15) || l != floor(l))
        {
            ctools_error("cbinary", "invalid column specification");
            return 198;
        }
        in->src[k] = (ST_int)s - 1;
        in->level[k] = l;
        in->base[k] = b != 0;
    }
    return 0;
}

static void bin_job_init(bin_job *j)
{
    memset(j, 0, sizeof(*j));
    ctools_filtered_data_init(&j->fd);
}

static void bin_job_free(bin_job *j)
{
    const size_t bytes = j->fd.data.nobs * j->fd.data.nvars * sizeof(ST_double);
    if (j->owns_cols)
    {
        for (ST_int k = 0; k < j->in.K; k++)
        {
            /* a term's copy is shared by the terms of the same source */
            ST_int first = k;
            for (ST_int i = 0; i < k; i++)
                if (j->in.src[i] == j->in.src[k])
                {
                    first = i;
                    break;
                }
            if (first == k)
                free(j->x[k]);
        }
        free(j->off);
        free(j->w);
        free(j->cl);
    }
    if (bytes >= BIN_RELEASE_MIN)
        ctools_filtered_data_release(&j->fd);
    else
        ctools_filtered_data_free(&j->fd);
    free(j->y);
    free(j->x);
    free(j->var_idx);
    free(j->omit_pp);
    free(j->rules);
    free(j->omit_coll);
    free(j->mns);
    free(j->b);
    free(j->V);
    free(j->Vmb);
    free(j->grad);
    free(j->lls);
    free(j->backed);
    bin_input_free(&j->in);
    memset(j, 0, sizeof(*j));
}

/* Steps 1-3: settings, data, the outcome check and the perfect-prediction
 * screen; every read and write of Stata's data */
static ST_retcode bin_load(bin_job *j, int link)
{
    ST_retcode rc = 0;
    j->t0 = ctools_timer_seconds();
    if ((rc = bin_read_input(&j->in, link)))
        return rc;
    const bin_input *in = &j->in;
    const ST_int K = in->K;
    const int nw = in->wtype != BIN_W_NONE;
    const ST_int n_extra = in->offset + in->cluster + nw;
    /* (the factor variables _ctools_fvpost_setup appends may follow, before
     * the marker; they are read only by ctools_fv_hrows) */
    if (SF_nvars() < in->nsrc + n_extra + 1)
    {
        ctools_error("cbinary", "plugin received %d variables, expected at least %d",
                     (int)SF_nvars(), (int)(in->nsrc + n_extra + 1));
        return 198;
    }
    const ST_int nload = in->nsrc + n_extra;
    j->var_idx = (int *)malloc((size_t)nload * sizeof(int));
    if (!j->var_idx)
        return 920;
    for (ST_int c = 0; c < nload; c++)
        j->var_idx[c] = c + 1;
    stata_retcode lrc = ctools_data_load(&j->fd, j->var_idx, (size_t)nload, 0, 0,
                                         CTOOLS_LOAD_NO_SORT_ORDER | CTOOLS_LOAD_MARKER);
    if (lrc != STATA_OK)
        return ctools_stata_rc(lrc);
    for (ST_int c = 0; c < nload; c++)
        if (j->fd.data.vars[c].type != STATA_TYPE_DOUBLE)
        {
            ctools_error("cbinary", "numeric variables required");
            return 109;
        }
    if (in->screen && (rc = hdfe_screen_missing(&j->fd, SF_nvars())))
        return rc;
    ST_int N = (ST_int)j->fd.data.nobs;
    j->t_load = ctools_timer_seconds() - j->t0;
    double t_mark = ctools_timer_seconds();
    if (N <= 0)
    {
        j->status = BIN_ST_NOOBS;
        return 0;
    }
    if (N == 1)
    {
        j->status = BIN_ST_ONEOBS;
        return 0;
    }
    const ST_double *yraw = j->fd.data.vars[0].data.dbl;
    ST_double *off = in->offset ? j->fd.data.vars[in->nsrc].data.dbl : NULL;
    ST_double *cl = in->cluster ? j->fd.data.vars[in->nsrc + in->offset].data.dbl : NULL;
    ST_double *w = nw ? j->fd.data.vars[in->nsrc + in->offset + in->cluster].data.dbl : NULL;

    /* 2. The outcome: nonzero is a success */
    j->y = (ST_double *)malloc((size_t)N * sizeof(ST_double));
    j->x = (ST_double **)calloc((size_t)(K > 0 ? K : 1), sizeof(ST_double *));
    j->omit_pp = (unsigned char *)calloc((size_t)(K > 0 ? K : 1), 1);
    j->rules = (bin_rule *)calloc((size_t)(K > 0 ? K : 1), sizeof(bin_rule));
    if (!j->y || !j->x || !j->omit_pp || !j->rules)
        return 920;
    ST_int c1 = 0;
    {
        ST_int i;
#pragma omp parallel for schedule(static) if (N > 200000) reduction(+ : c1)
        for (i = 0; i < N; i++)
        {
            const int s = yraw[i] != 0.0;
            j->y[i] = s ? 1.0 : 0.0;
            c1 += s;
        }
    }
    if (c1 == 0 || c1 == N)
    {
        j->status = BIN_ST_NOVARY;
        return 0;
    }
    for (ST_int k = 0; k < K; k++)
        j->x[k] = j->fd.data.vars[in->src[k]].data.dbl;

    /* 3. The perfect-prediction screen */
    if (!in->asis && K > 0)
    {
        unsigned char *active = (unsigned char *)malloc((size_t)N);
        if (!active)
            return 920;
        memset(active, 1, (size_t)N);
        bin_terms t = {K, (const ST_double *const *)j->x, in->level};
        int abort = 0;
        rc = bin_screen(&t, NULL, j->y, N, active, j->omit_pp, j->rules, &j->nrules, &abort);
        if (rc)
        {
            free(active);
            return rc;
        }
        if (abort)
        {
            free(active);
            j->status = BIN_ST_SEPARATE;
            return 0;
        }
        ST_int kept = 0;
        for (ST_int i = 0; i < N; i++)
            kept += active[i];
        if (kept < N)
        {
            /* the dropped rows: 0 in the marker, and the columns compacted
             * to the kept rows (one copy per source variable) */
            const ST_int marker = SF_nvars();
            for (ST_int i = 0; i < N && !rc; i++)
                if (!active[i] && SF_vstore(marker, (ST_int)j->fd.obs_map[i], 0.0))
                    rc = 198;
            if (rc)
            {
                free(active);
                return rc;
            }
            ST_int *rows = (ST_int *)malloc((size_t)(kept > 0 ? kept : 1) * sizeof(ST_int));
            if (!rows)
            {
                free(active);
                return 920;
            }
            ST_int n = 0;
            for (ST_int i = 0; i < N; i++)
                if (active[i])
                    rows[n++] = i;
            j->owns_cols = 1;
#define BIN_COMPACT(dst, srcp)                                                                     \
    do                                                                                             \
    {                                                                                              \
        dst = (ST_double *)malloc((size_t)(kept > 0 ? kept : 1) * sizeof(ST_double));               \
        if (!dst)                                                                                  \
            rc = 920;                                                                              \
        else                                                                                       \
            for (ST_int r = 0; r < kept; r++)                                                      \
                dst[r] = (srcp)[rows[r]];                                                          \
    } while (0)
            ST_double **xc = (ST_double **)calloc((size_t)K, sizeof(ST_double *));
            if (!xc)
                rc = 920;
            for (ST_int k = 0; k < K && !rc; k++)
            {
                ST_int first = k;
                for (ST_int i = 0; i < k; i++)
                    if (in->src[i] == in->src[k])
                    {
                        first = i;
                        break;
                    }
                if (first < k)
                    xc[k] = xc[first];
                else
                    BIN_COMPACT(xc[k], j->x[k]);
            }
            ST_double *yc = NULL, *offc = NULL, *clc = NULL, *wc = NULL;
            if (!rc)
                BIN_COMPACT(yc, j->y);
            if (!rc && off)
                BIN_COMPACT(offc, off);
            if (!rc && cl)
                BIN_COMPACT(clc, cl);
            if (!rc && w)
                BIN_COMPACT(wc, w);
#undef BIN_COMPACT
            /* the observation map follows, for the record */
            for (ST_int r = 0; r < kept && !rc; r++)
                j->fd.obs_map[r] = j->fd.obs_map[rows[r]];
            free(rows);
            free(active);
            free(j->x);
            j->x = xc;
            free(j->y);
            j->y = yc;
            off = offc;
            cl = clc;
            w = wc;
            if (rc)
                return rc;
            N = kept;
        }
        else
            free(active);
    }
    /* the loaded columns (borrowed), or the compacted copies (owned) */
    j->off = off;
    j->cl = cl;
    j->w = w;
    j->N = N;
    /* weighted counts of failures and successes, e(N): compensated sums
     * over fixed blocks */
    {
        const ST_double *yc[1] = {j->y};
        ST_double sw = (ST_double)N, s1 = 0.0;
        if (j->w)
        {
            const ST_double *wc[1] = {j->w};
            if ((rc = creg_column_sums(wc, NULL, 1, NULL, N, NULL, 1, &sw)))
                return rc;
        }
        if ((rc = creg_column_sums(yc, NULL, 1, j->w, N, NULL, 1, &s1)))
            return rc;
        j->n1 = s1;
        j->n0 = sw - s1;
    }
    j->N_eff = in->wtype == BIN_W_FW ? j->n0 + j->n1 : (ST_double)N;
    /* the rows e(b) is posted on with buildfvinfo (_ctools_fvpost), from
     * the final sample */
    if ((rc = ctools_fv_hrows("__cbinary", N, j->fd.obs_map)))
        return rc;
    j->t_screen = ctools_timer_seconds() - t_mark;
    j->t_mark = ctools_timer_seconds();
    return 0;
}

/* Clusters numbered 0..G-1 in order of first appearance */
static ST_retcode bin_cluster_ids(const ST_double *v, ST_int N, ST_int *ids, ST_int *G)
{
    HDFE_RemapOrder ord;
    memset(&ord, 0, sizeof(ord));
    int rc = hdfe_remap_levels_ordered(v, N, ids, G, &ord);
    free(ord.first_row);
    free(ord.single_rows);
    if (rc == 1)
        rc = remap_and_count(v, N, ids, G, NULL, NULL, NULL);
    if (rc != 0)
        return 920;
    for (ST_int i = 0; i < N; i++)
        ids[i]--;
    return 0;
}

/* V = A M A * scale (p x p, long double accumulation) */
static void bin_sandwich(const ST_double *A, const ST_double *M, ST_int p, ST_double scale,
                         ST_double *V)
{
    long double *T = (long double *)malloc((size_t)p * p * sizeof(long double));
    if (!T)
    {
        /* the same products without the temporary's precision */
        for (ST_int i = 0; i < p; i++)
            for (ST_int jj = 0; jj < p; jj++)
            {
                long double s = 0.0L;
                for (ST_int k = 0; k < p; k++)
                    for (ST_int l = 0; l < p; l++)
                        s += (long double)A[(size_t)k * p + i] * M[(size_t)l * p + k] *
                             A[(size_t)jj * p + l];
                V[(size_t)jj * p + i] = (ST_double)(s * scale);
            }
        return;
    }
    for (ST_int jj = 0; jj < p; jj++)
        for (ST_int i = 0; i < p; i++)
        {
            long double s = 0.0L;
            for (ST_int k = 0; k < p; k++)
                s += (long double)A[(size_t)k * p + i] * M[(size_t)jj * p + k];
            T[(size_t)jj * p + i] = s;
        }
    for (ST_int jj = 0; jj < p; jj++)
        for (ST_int i = jj; i < p; i++)
        {
            long double s = 0.0L;
            for (ST_int k = 0; k < p; k++)
                s += T[(size_t)k * p + i] * (long double)A[(size_t)jj * p + k];
            const ST_double v = (ST_double)(s * scale);
            V[(size_t)jj * p + i] = v;
            V[(size_t)i * p + jj] = v;
        }
    free(T);
}

/* The rank of a symmetric p x p V as invsym() counts it */
static ST_int bin_rank(const ST_double *V, ST_int p)
{
    if (p <= 0)
        return 0;
    ST_double *inv = (ST_double *)malloc((size_t)p * p * sizeof(ST_double));
    if (!inv)
        return p;
    ST_int rank = p;
    if (ctools_invsym_ordered(V, p, inv, &rank) != 0)
        rank = p;
    free(inv);
    return rank;
}

/* Steps 4-6: collinearity, the iteration and the covariance; memory the
 * load filled only */
static ST_retcode bin_compute(bin_job *j)
{
    ST_retcode rc = 0;
    const bin_input *in = &j->in;
    const ST_int K = in->K, N = j->N;
    const ST_int T = K + (in->cons ? 1 : 0);
    double tm = ctools_timer_seconds();
    j->omit_coll = (unsigned char *)calloc((size_t)(K > 0 ? K : 1), 1);
    j->mns = (ST_double *)calloc((size_t)(K > 0 ? K : 1), sizeof(ST_double));
    j->b = (ST_double *)calloc((size_t)(T > 0 ? T : 1), sizeof(ST_double));
    j->V = (ST_double *)calloc((size_t)(T > 0 ? T * T : 1), sizeof(ST_double));
    j->Vmb = (ST_double *)calloc((size_t)(T > 0 ? T * T : 1), sizeof(ST_double));
    j->grad = (ST_double *)calloc((size_t)(T > 0 ? T : 1), sizeof(ST_double));
    unsigned char *skip = (unsigned char *)calloc((size_t)(K > 0 ? K : 1), 1);
    ST_int *keep = (ST_int *)malloc((size_t)(T > 0 ? T : 1) * sizeof(ST_int));
    ST_double *beta = NULL, *g = NULL, *A = NULL, *Ainv = NULL, *u = NULL, *M = NULL, *Vk = NULL;
    const ST_double **cols = NULL, **D = NULL;
    ST_double *lev = NULL, **built = NULL;
    ST_int *cid = NULL;
    ST_int Kk = 0, p = 0;
    int gray = 0, st = 0, fail = 0;
    ST_double ratio = 0.0;
    creg_layout lay;
    memset(&lay, 0, sizeof(lay));
    bin_terms t = {K, (const ST_double *const *)j->x, in->level};
    bin_model m;
    memset(&m, 0, sizeof(m));
    if (!j->omit_coll || !j->mns || !j->b || !j->V || !j->Vmb || !j->grad || !skip || !keep)
    {
        rc = 920;
        goto done;
    }

    /* 4. Collinearity of the terms that are neither base nor omitted */
    for (ST_int k = 0; k < K; k++)
        skip[k] = in->base[k] || j->omit_pp[k];
    if ((rc = bin_collinear(&t, skip, j->w, N, in->cons, j->omit_coll, &gray)))
        goto done;
    if ((rc = bin_means(&t, j->w, N, j->mns)))
        goto done;
    /* e(mns) leaves the base placeholders and the terms a rule omitted at 0 */
    for (ST_int k = 0; k < K; k++)
        if (in->base[k] || j->omit_pp[k])
            j->mns[k] = 0.0;
    j->t_coll = ctools_timer_seconds() - tm;
    tm = ctools_timer_seconds();
    if (gray)
    {
        j->status = BIN_ST_FALLBACK;
        j->why = BIN_WHY_GRAY;
        goto done;
    }

    /* the kept terms */
    for (ST_int k = 0; k < K; k++)
        if (!skip[k] && !j->omit_coll[k])
            keep[Kk++] = k;
    p = Kk + (in->cons ? 1 : 0);
    j->p = p;
    if (p == 0)
    {
        /* nothing to estimate: left to Stata */
        j->status = BIN_ST_FALLBACK;
        j->why = BIN_WHY_VCE;
        goto done;
    }

    /* the design of the kept terms: indicators by level when there are
     * enough of them, the other columns (and indicators otherwise) dense */
    cols = (const ST_double **)malloc((size_t)(Kk > 0 ? Kk : 1) * sizeof(ST_double *));
    D = (const ST_double **)malloc((size_t)(Kk > 0 ? Kk : 1) * sizeof(ST_double *));
    lev = (ST_double *)malloc((size_t)(Kk > 0 ? Kk : 1) * sizeof(ST_double));
    built = (ST_double **)calloc((size_t)(Kk > 0 ? Kk : 1), sizeof(ST_double *));
    if (!cols || !D || !lev || !built)
    {
        rc = 920;
        goto done;
    }
    for (ST_int c = 0; c < Kk; c++)
    {
        cols[c] = j->x[keep[c]];
        lev[c] = in->level[keep[c]];
    }
    st = Kk > 0 ? creg_layout_init(&lay, cols, lev, Kk, N, BIN_STRUCT_MIN) : 0;
    if (st < 0)
    {
        rc = 920;
        goto done;
    }
    if (st == 0)
    {
        if (creg_layout_dense(&lay, Kk) != 0)
        {
            rc = 920;
            goto done;
        }
        for (ST_int c = 0; c < Kk; c++)
        {
            if (lev[c] < 0)
            {
                D[c] = cols[c];
                continue;
            }
            ST_double *bc = (ST_double *)malloc((size_t)(N > 0 ? N : 1) * sizeof(ST_double));
            if (!bc)
            {
                rc = 920;
                goto done;
            }
            const ST_double *x = cols[c];
            const ST_double l = lev[c];
            ST_int i;
#pragma omp parallel for schedule(static) if (N > 200000)
            for (i = 0; i < N; i++)
                bc[i] = x[i] == l ? 1.0 : 0.0;
            built[c] = bc;
            D[c] = bc;
        }
    }
    else
    {
        for (ST_int c = 0; c < Kk; c++)
            if (lay.dpos[c] >= 0)
                D[lay.dpos[c]] = cols[c];
    }
    m.N = N;
    m.K = Kk;
    m.cons = in->cons;
    m.link = in->link;
    m.lay = &lay;
    m.D = D;
    m.y = j->y;
    m.off = j->off;
    m.w = j->w;

    /* 5. The iteration, from the constant-only start */
    beta = (ST_double *)calloc((size_t)p, sizeof(ST_double));
    g = (ST_double *)calloc((size_t)p, sizeof(ST_double));
    A = (ST_double *)calloc((size_t)p * p, sizeof(ST_double));
    Ainv = (ST_double *)calloc((size_t)p * p, sizeof(ST_double));
    if (!beta || !g || !A || !Ainv)
    {
        rc = 920;
        goto done;
    }
    {
        /* the constant-only start, less the offset's weighted mean (as
         * _rmcoll's r(b0)) */
        const ST_double pbar = j->n1 / (j->n0 + j->n1);
        j->b0 = in->link == BIN_PROBIT ? hdfe_boot_invnormal(pbar) : log(pbar / (1.0 - pbar));
        if (j->off)
        {
            /* _rmcoll's r(b0): the offset's unweighted sum over the
             * weights' sum rounded to an integer (N without weights) */
            const ST_double *oc[1] = {j->off};
            ST_double so = 0.0;
            if ((rc = creg_column_sums(oc, NULL, 1, NULL, N, NULL, 1, &so)))
                goto done;
            const ST_double den = j->w ? round(j->n0 + j->n1) : (ST_double)N;
            if (!(den > 0.0))
            {
                j->status = BIN_ST_FALLBACK;
                j->why = BIN_WHY_VCE;
                goto done;
            }
            j->b0 -= so / den;
        }
    }
    if (in->cons)
        beta[Kk] = j->b0;
    j->nlls = (in->nr.maxiter < BIN_LOG_MAX ? in->nr.maxiter : BIN_LOG_MAX) + 1;
    j->lls = (ST_double *)malloc((size_t)j->nlls * sizeof(ST_double));
    j->backed = (unsigned char *)calloc((size_t)j->nlls, 1);
    if (!j->lls || !j->backed)
    {
        rc = 920;
        goto done;
    }
    j->nr.lls = j->lls;
    j->nr.backed = j->backed;
    j->nr.lls_cap = j->nlls;
    if ((rc = bin_newton(&m, beta, &in->nr, g, A, &j->nr)))
        goto done;
    j->t_iter = ctools_timer_seconds() - tm;
    tm = ctools_timer_seconds();
    if (j->nr.status != BIN_NR_OK)
    {
        j->status = BIN_ST_FALLBACK;
        j->why = j->nr.status == BIN_NR_NOTCONCAVE ? BIN_WHY_NOTCONCAVE : BIN_WHY_MISSING;
        goto done;
    }
    if ((rc = bin_spd_inverse(A, p, Ainv, &ratio)))
        goto done;
    if (!(ratio >= BIN_FINAL_TOL))
    {
        j->status = BIN_ST_FALLBACK;
        j->why = ratio >= BIN_CONCAVE_TOL ? BIN_WHY_ILLCOND : BIN_WHY_NOTCONCAVE;
        goto done;
    }

    /* 6. Scores, the completely determined counts and the covariance */
    u = (ST_double *)malloc((size_t)(N > 0 ? N : 1) * sizeof(ST_double));
    Vk = (ST_double *)calloc((size_t)p * p, sizeof(ST_double));
    if (!u || !Vk)
    {
        rc = 920;
        goto done;
    }
    if ((rc = bin_scores(&m, beta, u, &j->N_cdf, &j->N_cds, in->wtype == BIN_W_FW)))
        goto done;
    memcpy(Vk, Ainv, (size_t)p * p * sizeof(ST_double));
    if (in->vce != BIN_VCE_OIM)
    {
        M = (ST_double *)calloc((size_t)p * p, sizeof(ST_double));
        if (!M)
        {
            rc = 920;
            goto done;
        }
        /* the scores' weights: c_i u_i, c the frequency or the weight */
        ST_int i;
        if (in->vce == BIN_VCE_CLUSTER)
        {
            /* per-cluster sums of c_i u_i z_i (p columns of G), each in row
             * order; then M = sum_g s_g s_g' */
            cid = (ST_int *)malloc((size_t)(N > 0 ? N : 1) * sizeof(ST_int));
            if (!cid)
            {
                rc = 920;
                goto done;
            }
            ST_int G = 0;
            if ((rc = bin_cluster_ids(j->cl, N, cid, &G)))
                goto done;
            j->N_clust = G;
            ST_double *S = (ST_double *)calloc((size_t)G * p, sizeof(ST_double));
            if (!S)
            {
                rc = 920;
                goto done;
            }
#pragma omp parallel for schedule(static) if (N > 200000)
            for (i = 0; i < N; i++)
                u[i] *= j->w ? j->w[i] : 1.0;
            /* one task per dense column, per factor and for the constant */
            const ST_int ntask = lay.nd + lay.nf + (in->cons ? 1 : 0);
            ST_int *dterm = (ST_int *)malloc((size_t)(lay.nd > 0 ? lay.nd : 1) * sizeof(ST_int));
            if (!dterm)
            {
                free(S);
                rc = 920;
                goto done;
            }
            for (ST_int c = 0; c < Kk; c++)
                if (lay.dpos[c] >= 0)
                    dterm[lay.dpos[c]] = c;
            ST_int tk;
#pragma omp parallel for schedule(dynamic, 1) if ((double)N * ntask > 400000.0) reduction(| : fail)
            for (tk = 0; tk < ntask; tk++)
            {
                if (tk < lay.nd)
                {
                    const ST_double *x = D[tk];
                    ST_double *s = S + (size_t)dterm[tk] * G;
                    for (ST_int r = 0; r < N; r++)
                        s[cid[r]] += u[r] * x[r];
                }
                else if (tk < lay.nd + lay.nf)
                {
                    const ST_int f = tk - lay.nd;
                    /* the column of each level of this factor */
                    ST_int *colof = (ST_int *)malloc((size_t)lay.L[f] * sizeof(ST_int));
                    if (!colof)
                    {
                        fail = 1;
                        continue;
                    }
                    for (ST_int v = 0; v < lay.L[f]; v++)
                        colof[v] = -1;
                    for (ST_int c = 0; c < Kk; c++)
                        if (lay.fidx[c] == f)
                            colof[lay.lev[c]] = c;
                    const ST_double *fv = lay.fv[f];
                    for (ST_int r = 0; r < N; r++)
                    {
                        const ST_int c = colof[(ST_int)fv[r]];
                        if (c >= 0)
                            S[(size_t)c * G + cid[r]] += u[r];
                    }
                    free(colof);
                }
                else
                {
                    ST_double *s = S + (size_t)Kk * G;
                    for (ST_int r = 0; r < N; r++)
                        s[cid[r]] += u[r];
                }
            }
            free(dterm);
            if (fail)
            {
                free(S);
                rc = 920;
                goto done;
            }
            ST_int jj;
#pragma omp parallel for schedule(dynamic, 1) if ((double)G * p * p > 400000.0)
            for (jj = 0; jj < p; jj++)
                for (ST_int k = jj; k < p; k++)
                {
                    long double s = 0.0L;
                    const ST_double *a = S + (size_t)jj * G, *bcol = S + (size_t)k * G;
                    for (ST_int gg = 0; gg < G; gg++)
                        s += (long double)a[gg] * bcol[gg];
                    M[(size_t)jj * p + k] = (ST_double)s;
                    M[(size_t)k * p + jj] = (ST_double)s;
                }
            free(S);
            if (G < 2)
            {
                j->status = BIN_ST_FALLBACK;
                j->why = BIN_WHY_VCE;
                goto done;
            }
            bin_sandwich(Ainv, M, p, (ST_double)G / (G - 1.0), Vk);
        }
        else
        {
            /* a_i: fw counts each copy (f u^2), other weights enter squared
             * ((w u)^2), in the outer products and the sandwich's meat */
#pragma omp parallel for schedule(static) if (N > 200000)
            for (i = 0; i < N; i++)
            {
                const ST_double wi = j->w ? j->w[i] : 1.0;
                const ST_double ui = u[i];
                if (in->wtype == BIN_W_FW)
                    u[i] = wi * ui * ui;
                else
                    u[i] = (wi * ui) * (wi * ui);
            }
            if ((rc = creg_struct_cross(&lay, D, N, u, NULL, in->cons, 1, M)))
                goto done;
            if (in->vce == BIN_VCE_OPG)
            {
                ST_double r2 = 0.0;
                if ((rc = bin_spd_inverse(M, p, Vk, &r2)))
                    goto done;
                if (!(r2 > 0.0))
                {
                    ST_int rk = 0;
                    if (ctools_invsym_ordered(M, p, Vk, &rk) != 0)
                    {
                        rc = 920;
                        goto done;
                    }
                }
            }
            else
            {
                const ST_double n = j->N_eff;
                if (!(n > 1.0))
                {
                    j->status = BIN_ST_FALLBACK;
                    j->why = BIN_WHY_VCE;
                    goto done;
                }
                bin_sandwich(Ainv, M, p, n / (n - 1.0), Vk);
            }
        }
    }
    j->rank = in->vce == BIN_VCE_OIM ? p : bin_rank(Vk, p);

    /* the results in e(b)'s layout: the terms, then the constant */
    {
        ST_int *pos = (ST_int *)malloc((size_t)p * sizeof(ST_int));
        if (!pos)
        {
            rc = 920;
            goto done;
        }
        for (ST_int c = 0; c < Kk; c++)
            pos[c] = keep[c];
        if (in->cons)
            pos[Kk] = K;
        for (ST_int a = 0; a < p; a++)
        {
            j->b[pos[a]] = beta[a];
            j->grad[pos[a]] = g[a];
            for (ST_int c = 0; c < p; c++)
            {
                j->V[(size_t)pos[c] * T + pos[a]] = Vk[(size_t)c * p + a];
                j->Vmb[(size_t)pos[c] * T + pos[a]] = Ainv[(size_t)c * p + a];
            }
        }
        free(pos);
    }
done:
    j->t_vce = ctools_timer_seconds() - tm;
    j->t_end = ctools_timer_seconds();
    if (built)
        for (ST_int c = 0; c < Kk; c++)
            free(built[c]);
    free(built);
    creg_layout_free(&lay);
    free(cols);
    free(D);
    free(lev);
    free(skip);
    free(keep);
    free(beta);
    free(g);
    free(A);
    free(Ainv);
    free(u);
    free(M);
    free(Vk);
    free(cid);
    return rc;
}

static ST_retcode bin_store_matrix(const char *name, const ST_double *x, ST_int rows, ST_int cols)
{
    ST_retcode rc = 0;
    for (ST_int c = 0; c < cols && !rc; c++)
        for (ST_int r = 0; r < rows && !rc; r++)
            rc = ctools_mat_store(name, r + 1, c + 1, x[(size_t)c * rows + r]);
    return rc;
}

static ST_retcode bin_save(bin_job *j)
{
    ST_retcode rc = 0;
    const double t_save = ctools_timer_seconds();
    const bin_input *in = &j->in;
    const ST_int K = in->K;
    const ST_int T = K + (in->cons ? 1 : 0);
#define BIN_SAVE(nm, val)                                                                          \
    do                                                                                             \
    {                                                                                              \
        if ((rc = ctools_scal_save("__cbinary_" nm, (val))))                                       \
            return rc;                                                                             \
    } while (0)
    BIN_SAVE("status", (ST_double)j->status);
    BIN_SAVE("why", (ST_double)j->why);
    BIN_SAVE("nrules", (ST_double)j->nrules);
    for (ST_int r = 0; r < j->nrules && !rc; r++)
    {
        const bin_rule *ru = &j->rules[r];
        rc = ctools_mat_store("__cbinary_rules", r + 1, 1, (ST_double)ru->op);
        if (!rc)
            rc = ctools_mat_store("__cbinary_rules", r + 1, 2, ru->value);
        if (!rc)
            rc = ctools_mat_store("__cbinary_rules", r + 1, 3, (ST_double)ru->code);
        if (!rc)
            rc = ctools_mat_store("__cbinary_rules", r + 1, 4, (ST_double)ru->count);
        if (!rc)
            rc = ctools_mat_store("__cbinary_rules", r + 1, 5, (ST_double)(ru->term + 1));
    }
    if (rc)
        return rc;
    if (j->status != BIN_ST_OK)
        return 0;
    BIN_SAVE("N", j->N_eff);
    BIN_SAVE("nobs", (ST_double)j->N);
    BIN_SAVE("n0", j->n0);
    BIN_SAVE("n1", j->n1);
    BIN_SAVE("b0", j->b0);
    BIN_SAVE("ll", j->nr.ll);
    BIN_SAVE("ic", (ST_double)j->nr.ic);
    BIN_SAVE("converged", (ST_double)j->nr.converged);
    BIN_SAVE("rank", (ST_double)j->rank);
    BIN_SAVE("N_clust", (ST_double)j->N_clust);
    BIN_SAVE("N_cdf", j->N_cdf);
    BIN_SAVE("N_cds", j->N_cds);
    BIN_SAVE("p", (ST_double)j->p);
    /* flags: 0 estimated, 1 base, 2 omitted by collinearity, 3 by a rule */
    for (ST_int k = 0; k < K && !rc; k++)
    {
        const ST_double f = in->base[k] ? 1.0 : j->omit_pp[k] ? 3.0 : j->omit_coll[k] ? 2.0 : 0.0;
        rc = ctools_mat_store("__cbinary_flags", 1, k + 1, f);
        if (!rc)
            rc = ctools_mat_store("__cbinary_mns", 1, k + 1, j->mns[k]);
    }
    if (rc)
        return rc;
    if (T > 0)
    {
        if ((rc = bin_store_matrix("__cbinary_b", j->b, 1, T)))
            return rc;
        if ((rc = bin_store_matrix("__cbinary_g", j->grad, 1, T)))
            return rc;
        if ((rc = bin_store_matrix("__cbinary_V", j->V, T, T)))
            return rc;
        if (in->vce == BIN_VCE_ROBUST || in->vce == BIN_VCE_CLUSTER)
            if ((rc = bin_store_matrix("__cbinary_Vmb", j->Vmb, T, T)))
                return rc;
    }
    for (ST_int c = 0; c < BIN_ILOG && !rc; c++)
        rc = ctools_mat_store("__cbinary_ilog", 1, c + 1, j->nr.ilog[c]);
    {
        const ST_int last = j->nr.ic < j->nlls - 1 ? j->nr.ic : j->nlls - 1;
        for (ST_int c = 0; c <= last && !rc; c++)
        {
            rc = ctools_mat_store("__cbinary_lls", 1, c + 1, j->lls[c]);
            if (!rc)
                rc = ctools_mat_store("__cbinary_lls", 2, c + 1, (ST_double)j->backed[c]);
        }
    }
    if (rc)
        return rc;
    BIN_SAVE("time_load", j->t_load);
    BIN_SAVE("time_screen", j->t_screen);
    BIN_SAVE("time_coll", j->t_coll);
    BIN_SAVE("time_iter", j->t_iter);
    BIN_SAVE("time_vce", j->t_vce);
    BIN_SAVE("time_total", (j->t_end - j->t0) + (ctools_timer_seconds() - t_save));
    BIN_SAVE("time_end", j->t_end);
#undef BIN_SAVE
    CTOOLS_SAVE_THREAD_INFO("__cbinary");
    return rc;
}

/* "fit": the whole fit in this call */
static ST_retcode bin_fit(int link)
{
    bin_job j;
    bin_job_init(&j);
    ST_retcode rc = bin_load(&j, link);
    if (!rc && j.status == BIN_ST_OK)
        rc = bin_compute(&j);
    if (!rc)
        rc = bin_save(&j);
    bin_job_free(&j);
    return rc;
}

/* "fitstart" and "fitfinish": the fit of "fit" with bin_compute on a
 * thread of its own, which the ado overlaps with Stata's e(sample) pass.
 * fitstart loads the data (every read and write of the data happens before
 * it returns, the marker included) and saves the load's results; a fit
 * below BIN_OVERLAP_MIN, or one the load already settled, is finished in
 * fitstart (__cbinary_started 0). Any plugin call other than fitfinish
 * first joins and drops a started computation (cbinary_cleanup_state). */
static struct
{
    bin_job *job;
    pthread_t id;
    int thread;
} bin_started;

static void *bin_compute_thread(void *arg)
{
    bin_job *j = (bin_job *)arg;
#ifdef _OPENMP
    if (j->threads > 0)
        omp_set_num_threads(j->threads);
#endif
    j->rc = bin_compute(j);
    return NULL;
}

void cbinary_cleanup_state(void)
{
    if (!bin_started.job)
        return;
    if (bin_started.thread)
        pthread_join(bin_started.id, NULL);
    bin_job_free(bin_started.job);
    free(bin_started.job);
    memset(&bin_started, 0, sizeof(bin_started));
}

static ST_retcode bin_fitstart(int link)
{
    cbinary_cleanup_state();
    bin_job *j = (bin_job *)malloc(sizeof(bin_job));
    if (!j)
        return 920;
    bin_job_init(j);
    ST_retcode rc = bin_load(j, link);
    if (rc)
    {
        bin_job_free(j);
        free(j);
        return rc;
    }
    if (j->status != BIN_ST_OK || (double)j->N * (j->in.K + 1) < BIN_OVERLAP_MIN)
    {
        if (j->status == BIN_ST_OK)
            rc = bin_compute(j);
        if (!rc)
            rc = bin_save(j);
        bin_job_free(j);
        free(j);
        if (!rc)
            rc = ctools_scal_save("__cbinary_started", 0.0);
        return rc;
    }
    /* what the ado posts e(sample) with: the sample's size */
    if ((rc = ctools_scal_save("__cbinary_N", j->N_eff)) ||
        (rc = ctools_scal_save("__cbinary_nrules", (ST_double)j->nrules)) ||
        (rc = ctools_scal_save("__cbinary_started", 1.0)))
    {
        bin_job_free(j);
        free(j);
        return rc;
    }
    j->threads = ctools_get_max_threads();
    bin_started.job = j;
    pthread_attr_t attr;
    if (ctools_worker_attr_init(&attr) == 0)
    {
        if (pthread_create(&bin_started.id, &attr, bin_compute_thread, j) == 0)
            bin_started.thread = 1;
        pthread_attr_destroy(&attr);
    }
    if (!bin_started.thread)
        j->rc = bin_compute(j);
    return 0;
}

static ST_retcode bin_fitfinish(void)
{
    bin_job *j = bin_started.job;
    if (!j)
    {
        ctools_error("cbinary", "no fit started");
        return 198;
    }
    if (bin_started.thread)
        pthread_join(bin_started.id, NULL);
    memset(&bin_started, 0, sizeof(bin_started));
    ST_retcode rc = j->rc;
    if (!rc)
        rc = bin_save(j);
    bin_job_free(j);
    free(j);
    return rc;
}

ST_retcode cbinary_main(const char *args, int link)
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
        return bin_fit(link);
    if (strcmp(sub, "fitstart") == 0)
        return bin_fitstart(link);
    if (strcmp(sub, "fitfinish") == 0)
        return bin_fitfinish();
    /* drops a started fit (the dispatcher's cleanup ran before this) */
    if (strcmp(sub, "fitdrop") == 0)
        return 0;
    ctools_error(link == BIN_PROBIT ? "cprobit" : "clogistic", "unknown subcommand '%s'", sub);
    return 198;
}
