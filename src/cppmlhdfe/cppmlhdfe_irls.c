/*
 * cppmlhdfe_irls.c
 *
 * IRLS (Iteratively Reweighted Least Squares) loop for PPML estimation
 * with high-dimensional fixed effects.
 *
 * Algorithm:
 *   1. Load data, set up FE, remove singletons
 *   2. Detect separation (FE-level: all y=0 in a group)
 *   3. Initialize beta from OLS of log(max(y,1)) on partialled X
 *   4. IRLS loop:
 *      a. Compute IRLS weights: w_irls = mu * w_user
 *      b. Compute working depvar: z = eta + (y - mu)/mu
 *      c. Partial out [z, X] via CG solver with IRLS weights
 *      d. Solve WLS: beta = (X~'X~)^{-1} X~'z~
 *      e. Update eta, mu; check deviance convergence
 *   5. VCE: sandwich with score residuals (y - mu)
 *   6. Store results
 *
 * Part of the ctools Stata plugin suite
 */

/* Resolve output indices in the plugin varlist, including hidden Stata variables. */
#define SD_SAFEMODE
#include <float.h>
#include <limits.h>
#include <pthread.h>
#include "cppmlhdfe_irls.h"
#include "cppmlhdfe_result.h"
#include "cppmlhdfe_input.h"
#include "cppmlhdfe_internal.h"
#include "cppmlhdfe_separation.h"
#include "cppmlhdfe_fit.h"
#include "cppmlhdfe_boot.h"
#include "hdfe/hdfe_remap.h"
#include "hdfe/hdfe_solver.h"
#include "hdfe/hdfe_sample.h"
#include "hdfe/hdfe_missing.h"
#include "../ctools_matrix.h"
#include "../ctools_hdfe_utils.h"
#include "../ctools_config.h"
#include "../ctools_types.h"
#include "../ctools_spi.h"
#include "../ctools_ols.h"
#include "../ctools_release.h"
#include "../ctools_conley.h"
#include "../ctools_fvinfo.h"

/* Forward declarations for helpers defined at bottom of file */

/* Reference CG stopping controls are essential in the separation problem:
 * a near-singular projection can otherwise change the retained sample. */


/* Rank-revealing weighted QR, with a second orthogonalization pass. */

/* Message for a failed projection, by its status (1, Break: none) */
static void ppml_projection_error(int status)
{
    if (status == 920)
        SF_error("cppmlhdfe: memory allocation failed in the fixed-effect projection\n");
    else if (status == 498)
        SF_error("cppmlhdfe: numerical breakdown in fixed-effect projection\n");
    else if (status != 1)
        SF_error("cppmlhdfe: fixed-effect projection did not converge\n");
}

/* Value of factor g's column at row i: 1, or the slope (centered within the
 * level when an intercept on the same levels is absorbed), as projected. */
static double ppml_fe_column(const FE_Factor *f, int i)
{
    if (!f->slope) return 1;
    return f->slope[i] - (f->slope_center ? f->slope_center[f->levels[i] - 1] : 0);
}

/* Heaviest over lightest positive weight above which the refit of the fixed
 * effects projects its residual a second time, and the recovery of the saved
 * effects fits what its first fit left */
#define PPML_REFIT_SPAN 1e4

/* Recover raw per-level intercept/slope coefficients from the saved sum.
 * All factors participate even when only some outputs were requested.
 * The coefficients are the IRLS-weighted least-squares fit of the saved sum
 * on the absorbed effects, solved by conjugate gradients on the normal
 * equations (CGLS) from zero; plain alternating projections needed very many
 * sweeps on poorly connected two-way designs (workers and firms with little
 * mobility) and stopped with r(430). CGLS converges to the minimum-norm
 * coefficients, one normalization of the effects that are not separately
 * identified. Stops, as reghdfe's store_alphas, when the weighted mean of
 * |update| / (|remaining| + scale) is at most the projection tolerance; scale
 * is the weighted root mean square of the sum, in place of reghdfe's 1, so
 * that the rule does not depend on the units of the effects. (A bound on the
 * remaining sum itself cannot be met: rows whose IRLS weight is tiny are
 * barely fitted, and there the sum is only as accurate as the IRLS
 * projection.) A row far lighter than the others that alone ties two groups
 * of levels (a zero outcome whose mean heads to zero) counts for nothing in
 * that rule, and the fit can leave all of its sum: the shift between the two
 * groups, which no other row fixes. So when the weights span more than
 * PPML_REFIT_SPAN and the rows lighter than the heaviest by that span hold
 * most of what is left, in the weighted norm where they should hold next to
 * nothing, what is left is fitted once more: those rows dominate it, and the
 * rule is relative to it, as in the second pass of
 * ppml_refit_fixed_effects(). Both fits move within the coefficients that
 * the data identify, so their sum is still the minimum-norm one. A step of
 * CGLS never raises the weighted remainder, so the second fit is capped
 * (four times the steps of the first, 200 at least) and its last iterate is
 * taken as it is. Fails with 430 when the first fit takes iterate()
 * iterations. alpha[g] holds num_levels zeros on entry; d is overwritten.
 * Messages only with report. */
int ppml_fe_minnorm(HDFE_State *S,double *d,double **alpha,int report)
{
    int rc=0;
    double *direction[10]={0},*gradient[10]={0},*fitted=NULL;
    fitted=malloc((size_t)S->N*sizeof(double));
    if(!fitted){rc=920;goto done;}
    for(int g=0;g<S->G;g++) {
        size_t n=(size_t)S->factors[g].num_levels;
        direction[g]=calloc(n,sizeof(double));
        gradient[g]=calloc(n,sizeof(double));
        if(!direction[g]||!gradient[g]){rc=920;goto done;}
    }
    double scale=0,sum_w=0,lightest=INFINITY,heaviest=0;
    for(int i=0;i<S->N;i++) {
        const double w=S->weights[i];
        scale+=w*d[i]*d[i];sum_w+=w;
        if(w>0){if(w<lightest)lightest=w;if(w>heaviest)heaviest=w;}
    }
    const int fits=heaviest>0 && !(lightest*PPML_REFIT_SPAN>=heaviest)?2:1;
    int most=S->maxiter;
    for(int fit=0;fit<fits;fit++) {
    if(fit) {
        double light=0;
        scale=0;
        for(int i=0;i<S->N;i++) {
            const double w=S->weights[i],part=w*d[i]*d[i];
            scale+=part;
            if(w*PPML_REFIT_SPAN<heaviest)light+=part;
        }
        if(!(light>0.5*scale))break;
    }
    scale=sum_w>0?sqrt(scale/sum_w):0;
    if(!(scale>0)){if(fit)break;scale=1;}
    /* d is the remaining sum; gradient = D'W d, direction = gradient */
    double gamma=0;
    for(int g=0;g<S->G;g++) {
        FE_Factor *f=&S->factors[g];
        if(fit)memset(gradient[g],0,(size_t)f->num_levels*sizeof(double));
        for(int i=0;i<S->N;i++)gradient[g][f->levels[i]-1]+=ppml_fe_column(f,i)*S->weights[i]*d[i];
        for(int l=0;l<f->num_levels;l++){direction[g][l]=gradient[g][l];gamma+=gradient[g][l]*gradient[g][l];}
    }
    int iteration,converged=!(gamma>0);
    for(iteration=0;iteration<most && !converged;iteration++) {
        double delta=0;
        for(int i=0;i<S->N;i++) {
            double q=0;
            for(int g=0;g<S->G;g++){FE_Factor *f=&S->factors[g];q+=ppml_fe_column(f,i)*direction[g][f->levels[i]-1];}
            fitted[i]=q;
            delta+=S->weights[i]*q*q;
        }
        if(!(delta>0)||!isfinite(delta)){converged=1;break;}
        double t=gamma/delta,change=0;
        for(int i=0;i<S->N;i++) {
            double step=t*fitted[i];
            d[i]-=step;
            change+=S->weights[i]*fabs(step)/(fabs(d[i])+scale);
        }
        for(int g=0;g<S->G;g++)for(int l=0;l<S->factors[g].num_levels;l++)alpha[g][l]+=t*direction[g][l];
        if(change<=S->tolerance*sum_w){converged=1;break;}
        double gamma_new=0;
        for(int g=0;g<S->G;g++) {
            FE_Factor *f=&S->factors[g];
            memset(gradient[g],0,(size_t)f->num_levels*sizeof(double));
            for(int i=0;i<S->N;i++)gradient[g][f->levels[i]-1]+=ppml_fe_column(f,i)*S->weights[i]*d[i];
            for(int l=0;l<f->num_levels;l++)gamma_new+=gradient[g][l]*gradient[g][l];
        }
        double beta=gamma_new/gamma;
        for(int g=0;g<S->G;g++)for(int l=0;l<S->factors[g].num_levels;l++)direction[g][l]=gradient[g][l]+beta*direction[g][l];
        gamma=gamma_new;
        if(!(gamma>0))converged=1;
    }
    if(!converged && !fit) {
        if(report)SF_error("cppmlhdfe: the individual fixed effects did not converge; try a larger iterate()\n");
        rc=430;goto done;
    }
    most=4*iteration<200?200:4*iteration;
    if(most>S->maxiter)most=S->maxiter;
    }
    /* Raw coefficients: a centered slope moves its level's intercept */
    for(int g=0;g<S->G;g++) {
        FE_Factor *f=&S->factors[g];
        if(!f->slope || !f->slope_center)continue;
        for(int h=0;h<S->G;h++) {
            FE_Factor *intercept=&S->factors[h];
            if(!intercept->slope && intercept->num_levels==f->num_levels &&
                !memcmp(intercept->levels,f->levels,(size_t)S->N*sizeof(int))) {
                for(int l=0;l<f->num_levels;l++)alpha[h][l]-=f->slope_center[l]*alpha[g][l];
                break;
            }
        }
    }
done:
    for(int g=0;g<S->G;g++){free(direction[g]);free(gradient[g]);}
    free(fitted);
    return rc;
}

/* Whether any save_fe_# variable was asked for (ppml_save_effects then has
 * something to write) */
static int ppml_save_effects_wanted(const HDFE_State *S)
{
    for(int g=0;g<S->G;g++) {
        char key[32];snprintf(key,sizeof(key),"save_fe_%d",g+1);
        if((int)ppml_option(key,0)>0)return 1;
    }
    return 0;
}

/* The fixed-effect outputs: the minimum-norm coefficients written to the
 * save_fe_# variables */
static int ppml_save_effects(HDFE_State *S,double *d,const perm_idx_t *obs_map)
{
    int targets[10],any=0,rc=0;
    double *alpha[10]={0};
    for(int g=0;g<S->G;g++) {
        char key[32];snprintf(key,sizeof(key),"save_fe_%d",g+1);
        targets[g]=(int)ppml_option(key,0);any|=targets[g]>0;
    }
    if(!any)return 0;
    for(int g=0;g<S->G;g++) {
        alpha[g]=calloc((size_t)S->factors[g].num_levels,sizeof(double));
        if(!alpha[g]){rc=920;goto done;}
    }
    rc=ppml_fe_minnorm(S,d,alpha,1);
    for(int g=0;g<S->G && !rc;g++)if(targets[g]) {
        for(int i=0;i<S->N && !rc;i++)rc=SF_vstore(targets[g],(int)obs_map[i],alpha[g][S->factors[g].levels[i]-1]);
    }
done:
    for(int g=0;g<S->G;g++)free(alpha[g]);
    return rc;
}

/* Two regressors give five independent sums. Interleave them so the
 * processor can work on the other four while a double-double addition
 * finishes. Keep the same rounded left products, row order and output
 * layout as the two calls to dd_dot_weighted_multi. */
static CTOOLS_INLINE void ppml_normal_two_body(const int fused, const double *z,
                                                const double *x, const double *y,
                                                const double *w, ST_int len, dd_real *out)
{
    dd_real sums[5] = {{0}};
    for (ST_int i = 0; i < len; i++) {
        const double wx = w[i] * x[i], wy = w[i] * y[i];
        const dd_real p[5] = {two_prod_as(fused, wx, z[i]), two_prod_as(fused, wx, x[i]),
                              two_prod_as(fused, wy, z[i]), two_prod_as(fused, wy, x[i]),
                              two_prod_as(fused, wy, y[i])};
        for (int j = 0; j < 5; j++)
            sums[j] = dd_add_d(dd_add_d(sums[j], p[j].hi), p[j].lo);
    }
    memcpy(out, sums, sizeof(sums));
}
CTOOLS_FMA_VARIANTS_VOID(static, ppml_normal_two,
                         (const double *z, const double *x, const double *y, const double *w,
                          ST_int len, dd_real *out),
                         z, x, y, w, len, out)

/* X'WX (K x K, symmetric) and X'Wz in double-double precision, matching
 * ppmlhdfe/reghdfe's quadcross(): small differences in each IRLS iteration
 * accumulate in the mu trajectory and are amplified through cond(X'WX) in the
 * final VCE. data is [z, X] column-major with N rows; cols lists the K
 * regressors used (NULL = the first K). Each element is an independent sum
 * over fixed blocks of rows in parallel, the blocks added in order. xty_dd,
 * when not NULL, also receives X'Wz as unrounded double-doubles. Returns 0,
 * or 920 on allocation failure. */
/* Rows per block of ppml_normal_equations (that of
 * dd_dot_weighted_multi_blocked, whose sums these are) */
#define PPML_NORMAL_BLOCK 32768

static ST_retcode ppml_normal_equations(const ST_double *data, ST_int N, const ST_int *cols,
                                        ST_int K, const ST_double *w, ST_double *xtx,
                                        ST_double *xty, dd_real *xty_dd, dd_real *xtx_dd)
{
    if (K < 1) return 0;
    /* Row a of the system: regressor a times z and times regressors 0..a,
     * K (K + 3) / 2 sums in all. Each block of rows takes every sum while its
     * rows are in the cache; each sum runs in row order within a block, and
     * the blocks are added in order, so the sums are those of
     * dd_dot_weighted_multi_blocked() row by row, whatever the thread count. */
    const size_t npairs = (size_t)K * ((size_t)K + 3) / 2;
    const ST_int nblocks = N / PPML_NORMAL_BLOCK + (N % PPML_NORMAL_BLOCK != 0);
    dd_real *part = (dd_real *)malloc((size_t)(nblocks > 0 ? nblocks : 1) * npairs * sizeof(*part));
    if (!part) return 920;
    int failed = 0;
#ifdef _OPENMP
    #pragma omp parallel if (nblocks > 1 && !omp_in_parallel())
#endif
    {
        const ST_double *small[3];
        const ST_double **targets = K <= 2 ? small :
            (const ST_double **)malloc(((size_t)K + 1) * sizeof(*targets));
        if (!targets) {
#ifdef _OPENMP
            #pragma omp atomic write
#endif
            failed = 1;
        }
#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 1)
#endif
        for (ST_int b = 0; b < nblocks; b++) {
            if (!targets) continue;
            const ST_int lo = b * PPML_NORMAL_BLOCK;
            const ST_int len = N - lo < PPML_NORMAL_BLOCK ? N - lo : PPML_NORMAL_BLOCK;
            dd_real *out = part + (size_t)b * npairs;
            if (K == 2) {
                const ST_double *x = data + (size_t)(cols ? cols[0] + 1 : 1) * N;
                const ST_double *y = data + (size_t)(cols ? cols[1] + 1 : 2) * N;
                ppml_normal_two(data + lo, x + lo, y + lo, w + lo, len, out);
                continue;
            }
            targets[0] = data + lo;
            for (ST_int a = 0; a < K; a++) {
                const ST_double *xa = data + (size_t)((cols ? cols[a] : a) + 1) * N + lo;
                targets[a + 1] = xa;
                dd_dot_weighted_multi(xa, targets, a + 2, w + lo, len, out);
                out += a + 2;
            }
        }
        if (targets != small) free(targets);
    }
    if (failed) { free(part); return 920; }
    size_t pair = 0;
    for (ST_int a = 0; a < K; a++) {
        for (ST_int t = 0; t < a + 2; t++, pair++) {
            dd_real s = {0.0, 0.0};
            if (nblocks == 1) s = part[pair];
            else for (ST_int b = 0; b < nblocks; b++) {
                s = dd_add_d(s, part[(size_t)b * npairs + pair].hi);
                s = dd_add_d(s, part[(size_t)b * npairs + pair].lo);
            }
            const ST_double value = s.hi + s.lo;
            if (t == 0) {
                if (xty_dd) xty_dd[a] = s;
                xty[a] = value;
            } else {
                xtx[a * K + t - 1] = value;
                xtx[(t - 1) * K + a] = value;
                if (xtx_dd) xtx_dd[a * K + t - 1] = xtx_dd[(t - 1) * K + a] = s;
            }
        }
    }
    free(part);
    return 0;
}

/* Rows per block of ppml_column_scale */
#define PPML_SCALE_BLOCK 32768

/* The mean of a column (the sum of x[i] / N) and its sample standard
 * deviation, as the standardization needs them: centred before squaring, the
 * deviations scaled by the largest one, sums in double-double. The sums run
 * over fixed blocks of PPML_SCALE_BLOCK rows, each in row order, and the
 * blocks are added in order, so the result is the same at every thread count
 * (and the sequential double-double sum to its accuracy; up to one block it
 * is that sum). A constant column has no variation: the rounded sum of
 * x[i] / N need not reproduce the constant exactly, and a roundoff-level
 * largest deviation would otherwise give an outcome scale of order 1e-16
 * (amplifying every later rounding error), so its mean is the constant and
 * its standard deviation zero. min_positive, when not NULL, receives the
 * smallest positive value (DBL_MAX without one). Returns 0, or 920. */
static ST_retcode ppml_column_scale(const ST_double *x, ST_int N, ST_double *mean_out,
                                    ST_double *sd_out, ST_double *min_positive)
{
    const ST_int nblocks = N / PPML_SCALE_BLOCK + (N % PPML_SCALE_BLOCK != 0);
    dd_real *part = (dd_real *)malloc((size_t)(nblocks > 0 ? nblocks : 1) * sizeof(dd_real));
    if (!part) return 920;
    ST_int b;

    /* the mean's blocks, and in their pass the extremes, which are exact in
     * any order */
    ST_double lowest = DBL_MAX, highest = -DBL_MAX, smallest = DBL_MAX;
    #pragma omp parallel for schedule(dynamic, 1) reduction(min : lowest, smallest)               \
        reduction(max : highest) if (nblocks > 1)
    for (b = 0; b < nblocks; b++) {
        const ST_int lo = b * PPML_SCALE_BLOCK;
        const ST_int hi = (N - lo < PPML_SCALE_BLOCK) ? N : lo + PPML_SCALE_BLOCK;
        dd_real acc = {0.0, 0.0};
        ST_double small = DBL_MAX, low = DBL_MAX, high = -DBL_MAX;
        for (ST_int row = lo; row < hi; row++) {
            const ST_double v = x[row];
            acc = dd_add_d(acc, v / N);
            if (v < low) low = v;
            if (v > high) high = v;
            if (v > 0 && v < small) small = v;
        }
        part[b] = acc;
        if (low < lowest) lowest = low;
        if (high > highest) highest = high;
        if (small < smallest) smallest = small;
    }
    dd_real total = {0.0, 0.0};
    if (nblocks == 1) total = part[0];
    else for (b = 0; b < nblocks; b++) total = dd_add_d(dd_add_d(total, part[b].hi), part[b].lo);
    ST_double mean = total.hi + total.lo;

    /* The largest |x - mean|: rounding x - mean is monotone in x, so it is
     * that of the highest or of the lowest value. A column whose values do
     * not differ from x[0] is a constant. */
    ST_double max_delta = 0.0;
    if (N > 0) {
        max_delta = fabs(highest - mean);
        if (fabs(lowest - mean) > max_delta) max_delta = fabs(lowest - mean);
        if (lowest == x[0] && highest == x[0]) { mean = x[0]; max_delta = 0.0; }
    }
    if (min_positive) *min_positive = smallest;

    dd_real squares = {0.0, 0.0};
    if (max_delta > 0.0) {
        #pragma omp parallel for schedule(dynamic, 1) if (nblocks > 1)
        for (b = 0; b < nblocks; b++) {
            const ST_int lo = b * PPML_SCALE_BLOCK;
            const ST_int hi = (N - lo < PPML_SCALE_BLOCK) ? N : lo + PPML_SCALE_BLOCK;
            dd_real acc = {0.0, 0.0};
            for (ST_int row = lo; row < hi; row++) {
                const ST_double delta = (x[row] - mean) / max_delta;
                acc = dd_add_d(acc, delta * delta);
            }
            part[b] = acc;
        }
        if (nblocks == 1) squares = part[0];
        else for (b = 0; b < nblocks; b++) squares = dd_add_d(dd_add_d(squares, part[b].hi), part[b].lo);
    }
    free(part);
    *mean_out = mean;
    *sd_out = max_delta * sqrt((squares.hi + squares.lo) / (N - 1));
    return 0;
}

/* Whether the positive weights of S span more than ratio (a minimum and a
 * maximum: the same at every thread count). kept, when not NULL, may hold
 * the extremes of S->weights already. */
static int ppml_weights_span_exceeds(const HDFE_State *S, const ppml_projection *kept, ST_int N,
                                     double ratio)
{
    if (!S->weights) return 0;
    ST_double lightest = INFINITY, heaviest = 0.0;
    if (kept && kept->weights_id && kept->range_id == kept->weights_id) {
        lightest = kept->lightest;
        heaviest = kept->heaviest;
    } else {
        ST_int i;
        #pragma omp parallel for schedule(static) reduction(min : lightest) reduction(max : heaviest) if (N > 100000)
        for (i = 0; i < N; i++) {
            const ST_double w = S->weights[i];
            if (w > 0.0) {
                if (w < lightest) lightest = w;
                if (w > heaviest) heaviest = w;
            }
        }
    }
    return heaviest > 0.0 && !(lightest * ratio >= heaviest);
}

/* Replace eta (N, without the offset) by Xb + P f, where f = eta - Xb is
   its fixed-effect part and P the fixed-effect projection with the current
   weights. f is moderate even where the working variable is huge, so this
   recovers eta for rows whose z - M z subtraction lost its digits. fe and
   xb are N-length scratch (xb only for the second pass). Returns 0 or the
   projection status. */
static ST_retcode ppml_refit_fixed_effects(const PPML_Options *options, HDFE_State *S,
                                           ppml_projection *kept, const ST_double *X, ST_int N,
                                           ST_int K, const ST_double *beta, ST_double *eta,
                                           ST_double *fe, ST_double *xb, ST_double *save, int threads,
                                           int report)
{
    /* f = eta - Xb, with Xb accumulated over the regressors in order from
     * zero (as ctools_matvec_add does): one pass over blocks of rows that
     * stay in the cache, the rows in parallel */
    ppml_fixed_effect_part(X, N, K, beta, eta, fe, save);
    HDFE_SolveResult projection = ppml_partial_kept(options, S, kept, fe, N, 1, threads);
    /* fe now holds f - P f to the projection's tolerance, which is relative
     * to f. A row far lighter than the others (a zero outcome whose mean
     * heads to zero) weighs so little in that norm that all of its
     * fixed-effect part can be left in the residual, and subtracting it
     * below would throw its eta back by several units. Projected once more,
     * the tolerance is relative to that remainder, in which such a row
     * dominates (the warm start of the loop, applied here). Only weights of
     * wide range need it. The second pass works on a copy (xb is free by
     * now): a remainder already at rounding level can keep the iteration on
     * the rows from meeting its tolerance, so that pass is capped, and its
     * last iterate, no further from the projection than the first pass in
     * the weighted norm, is taken as it is; any other failure leaves the
     * first pass. */
    if (!projection.status && ppml_weights_span_exceeds(S, kept, N, PPML_REFIT_SPAN)) {
        const ST_int saved_maxiter = S->maxiter;
        const hdfe_coef_wide_route route =
            S->maxiter >= HDFE_COEF_MIN_MAXITER
                ? hdfe_coef_wide_route_levels(S, kept ? kept->plan : NULL,
                                              ppml_compose_levels(S, kept))
                : HDFE_COEF_WIDE_ROWS;
        /* what the second pass takes says nothing of the next projection:
         * its column is a remainder near rounding */
        const ppml_projection before = kept ? *kept : (ppml_projection){0};
        if (route != HDFE_COEF_WIDE_SOLVED) {
            ST_int cap = 4 * projection.iterations;
            if (cap < 200) cap = 200;
            /* composed effects are solved for only with this many iterations
             * to their name, and may be left to the rows after all */
            if (route == HDFE_COEF_WIDE_COMPOSED && cap < HDFE_COEF_MIN_MAXITER)
                cap = HDFE_COEF_MIN_MAXITER;
            if (cap < S->maxiter) S->maxiter = cap;
        }
        memcpy(xb, fe, (size_t)N * sizeof(ST_double));
        const HDFE_SolveResult again = ppml_partial_kept(options, S, kept, xb, N, 1, threads);
        S->maxiter = saved_maxiter;
        if (kept) {
            kept->went = before.went;
            kept->went_iterations = before.went_iterations;
            kept->rows_iterations = before.rows_iterations;
        }
        if (again.status == 0 || again.status == 430) memcpy(fe, xb, (size_t)N * sizeof(ST_double));
        else if (again.status == 1 || again.status == 920) projection = again;
    }
    if (projection.status) {
        if (report) ppml_projection_error(projection.status);
        return projection.status;
    }
    /* fe holds the residual f - P f (one difference per row: rows in
     * parallel) */
    ST_int row;
    #pragma omp parallel for schedule(static) if (N > 100000)
    for (row = 0; row < N; row++) eta[row] -= fe[row];
    return 0;
}

/* A column copied in parallel row blocks: every thread works whatever the
 * number of columns, and pages of a fresh destination are first touched by
 * all of them */
static void ppml_copy_rows(ST_double *dst, const ST_double *src, ST_int N)
{
    const int B = ctools_hdfe_row_blocks(N);
    int b;
    #pragma omp parallel for schedule(static) if (B > 1)
    for (b = 0; b < B; b++) {
        ST_int r0, r1;
        ctools_hdfe_block_range(N, B, b, &r0, &r1);
        memcpy(dst + r0, src + r0, (size_t)(r1 - r0) * sizeof(ST_double));
    }
}

/* Global state pointer for CG solver (same pattern as creghdfe) */
static HDFE_State *g_ppml_state = NULL;

static void cleanup_ppml_state(void)
{
    if (g_ppml_state) {
        free(g_ppml_state->weights);
        g_ppml_state->weights = NULL;
        ctools_hdfe_state_cleanup(g_ppml_state);
        free(g_ppml_state);
        g_ppml_state = NULL;
    }
}

static void release_ppml_state(void *state)
{
    HDFE_State *S = (HDFE_State *)state;
    free(S->weights);
    S->weights = NULL;
    ctools_hdfe_state_cleanup(S);
    free(S);
}

/* The plan of the fit's projections (only memory of its own: it refers to
 * the level arrays without owning them and does not read them here) */
static void release_ppml_plan(void *plan)
{
    hdfe_coef_plan_free((hdfe_coef_plan *)plan);
}

/* As cleanup_ppml_state, at the end of the fit: the state is detached at
 * once and released by the helper thread (ctools_release.h) */
static void cleanup_ppml_state_later(void)
{
    if (!g_ppml_state) return;
    HDFE_State *S = g_ppml_state;
    g_ppml_state = NULL;
    ctools_release_later_call(release_ppml_state, S);
}

/* vce(bootstrap): set by the dispatcher (full_regression retain) */
ST_retcode (*cppmlhdfe_boot_retain_hook)(const cppmlhdfe_boot_source *src) = NULL;
void (*cppmlhdfe_boot_release_hook)(void) = NULL;
int cppmlhdfe_boot_retain_requested = 0;

void cppmlhdfe_cleanup_state(void)
{
    cleanup_ppml_state();
    if (cppmlhdfe_boot_release_hook) cppmlhdfe_boot_release_hook();
}


/* The IRLS loop of the full fit and of every bootstrap replicate
 * (STEP 9). Messages only when io->report. */
ST_retcode ppml_irls_loop(ppml_irls_io *io)
{
    const int report = io->report;
    const PPML_Options *options = io->options;
    HDFE_State *g_ppml_state = io->S;
    ST_double *y = io->y, *X = io->X;
    const ST_double *offset_compact = io->offset, *w_user_compact = io->w_user;
    ST_int N = io->N, K_x = io->K_x, K_aug = io->K_aug, G = io->G;
    ST_int num_threads = io->num_threads;
    ST_double *mu = io->mu, *eta = io->eta, *irls_w = io->irls_w, *z_orig = io->z_orig;
    ST_double *aug_copy = io->aug_copy, *xb_work = io->xb_work, *fe_work = io->fe_work;
    ST_int i, j, k;
    ST_retcode output_rc = 0;
    ST_double user_weight_scale = io->user_weight_scale, tolerance = io->tolerance;
    ST_double irls_tol = io->irls_tol, stdev_y = io->stdev_y;
    ST_int irls_maxiter = io->irls_maxiter;
    ST_int K_irls = io->K_irls;
    ST_int *irls_keep_idx = io->irls_keep_idx;
    ST_double *previous_working = io->previous_working;
    ST_double *xtx = io->xtx, *xty = io->xty, *irls_beta = io->irls_beta, *inv_xx = io->inv_xx;
    ST_double *xtx_k = io->xtx_k, *xty_k = io->xty_k, *beta_k = io->beta_k, *inv_xx_k = io->inv_xx_k;
    ST_int *sep_m = io->sep_m;
    ppml_projection *kept = io->kept;
    ST_double *beta_prev = NULL, *eta_refit = NULL, *eta_refit_prev = NULL;
    (void)j;
    (void)k;

    /* ================================================================
     * STEP 9: IRLS LOOP
     * ================================================================ */
    ST_double deviance = 1e30, deviance_old;
    ST_int irls_iter = 0;
    ST_int irls_converged = 0, ok_iterations=0, halving_count=0;
    int have_refit_prev = 0;
    /* whether separation(mu) has flagged a row, and the lowest deviance yet */
    int any_flagged = 0;
    ST_double lowest_deviance = INFINITY;
    /* whether a positive outcome has its mean at the floor, as the last
     * update found it (floored_known: the means are still that update's) */
    int floored_known = 0, floored_last = 0;
    double hdfe_subiterations = 0;
    double projection_iterations = 0;
    /* ppmlhdfe's iteration log: shown by default, hidden by nolog or
     * verbose(-1). The deviance is reported in the units of y (the loop
     * works on y / stdev_y), as ppmlhdfe reports it. */
    const int iteration_log = io->iteration_log;
    beta_prev = (ST_double *)calloc((size_t)(K_x > 0 ? K_x : 1), sizeof(ST_double));
    if (!beta_prev) { output_rc = 920; goto ppml_cleanup; }
    memset(sep_m,0,(size_t)N*sizeof(int));
    ST_double log_eps_history[3] = {0.0, 0.0, 0.0};
    ST_int eps_history_count = 0;

    /* Adaptive CG tolerance matching ppmlhdfe:
     * Start at 1e-4 (fast early iterations), tighten toward 1e-9
     * (precise final iterations) based on relative deviance change. */
    ST_double target_inner_tol = fmax(1e-12, fmin(1e-9, 0.1 * tolerance));
    /* itolerance(): ppmlhdfe's highest_inner_tol = max(1e-12, min(itol,
     * 0.1 * tolerance)) bounds the target on both sides */
    if (io->inner_tol_override > 0)
        target_inner_tol = fmax(1e-12, fmin(io->inner_tol_override, 0.1 * tolerance));
    ST_double start_inner_tol = options->start_tol;
    g_ppml_state->tolerance = options->heuristic ? fmax(start_inner_tol,target_inner_tol) : target_inner_tol;
    /* The reference may only stop after an iteration solved exactly, and it
     * decides that from its own lagged inner-tolerance schedule. The native
     * schedule tightens faster, so tracking only it stopped one iteration
     * earlier than the reference at default tolerances (with weights from a
     * less converged iterate). Shadow the reference schedule for the stopping
     * decision only; the native solves keep their own tolerance. Unlike the
     * reference, an iteration at the inner-tolerance floor counts as exact:
     * without the heuristic and with tol < 11*floor the reference never
     * leaves its fast solver and cannot stop. */
    ST_double ref_inner_tol = fmax(start_inner_tol, irls_tol);
    ST_double ref_alt_tol = DBL_MAX;

    /* Seconds by step (verbose timing table): each lap is charged to the
     * step that just ended */
    io->time_working = io->time_partial = io->time_solve = io->time_update = 0.0;
    double lap_start = get_time_sec();
#define PPML_LAP(field)                                                                            \
    do {                                                                                           \
        const double lap_now_ = get_time_sec();                                                    \
        io->field += lap_now_ - lap_start;                                                         \
        lap_start = lap_now_;                                                                      \
    } while (0)

    for (irls_iter = 0; irls_iter < irls_maxiter; irls_iter++) {
        if (ctools_cancel_requested()) { output_rc = 1; goto ppml_cleanup; }
        deviance_old = deviance;

        /* (a) Compute working depvar: z = eta + (y - mu)/mu
         * Save in z_orig for FE reconstruction; copy into aug_copy for CG.
         * Exact partialling projects z less the previous iteration's fitted
         * effects, z_orig - aug_copy, which lie in the span of the fixed
         * effects: the residual is the same, but the projection's relative
         * tolerance then applies to that difference instead of to z. Started
         * from z itself, the error left in rows whose fitted mean has become
         * tiny (zero outcomes heading to a large negative eta that separation
         * screening does not remove) is not controlled by the weighted norm;
         * their eta was thrown back by several units near convergence, so the
         * deviance jumped up again every few iterations without end on
         * low-mobility two-way panels. A positive outcome whose mean is at
         * the floor has a working value near y/floor, and the difference
         * would lose those digits (with wide offsets the coefficients then
         * drift); such iterations project z itself. */
        int warm_start = 0;
        if (irls_iter && options->exact_partial) {
            /* the update that set these means reported it, unless step
             * halving has changed them since */
            int floored_positive = floored_last;
            if (!floored_known) {
                floored_positive = 0;
                #pragma omp parallel for schedule(static) reduction(| : floored_positive) if (N > 100000)
                for (i = 0; i < N; i++) floored_positive |= y[i] > 0 && mu[i] <= PPML_MU_FLOOR;
            }
            warm_start = !floored_positive;
        }
        if (options->exact_partial) {
            /* the previous working variable is read by inexact partialling only */
            #pragma omp parallel for schedule(static) if (N > 100000)
            for (i = 0; i < N; i++) {
                ST_double z = eta[i] + (y[i] - mu[i]) / mu[i];
                aug_copy[i] = warm_start ? z - (z_orig[i] - aug_copy[i]) : z;
                z_orig[i] = z;
            }
        } else {
            #pragma omp parallel for schedule(static) if (N > 100000)
            for (i = 0; i < N; i++) {
                ST_double z = eta[i] + (y[i] - mu[i]) / mu[i];
                aug_copy[i] = !irls_iter ? z : aug_copy[i]+z-previous_working[i];
                z_orig[i] = z;
                previous_working[i]=z;
            }
        }

        /* The first iteration has the weights of the collinearity pre-pass,
         * which left the regressors partialled in aug_copy: when that was
         * done to at least this iteration's tolerance only the working
         * variable is projected. */
        const int x_ready = !irls_iter && io->x_partialled_tol > 0 &&
                            io->x_partialled_tol <= g_ppml_state->tolerance;
        /* Reuse the previous residuals when inexact partialling is requested. */
        if (!x_ready && (options->exact_partial || !irls_iter)) {
            /* Copy all columns in one team, preserving the pre-pass shortcut. */
            const int blocks = ctools_hdfe_row_blocks(N);
            #pragma omp parallel for schedule(static) if (blocks > 1)
            for (int b = 0; b < blocks; b++) {
                ST_int lo, hi;
                ctools_hdfe_block_range(N, blocks, b, &lo, &hi);
                for (int j = 0; j < K_x; j++)
                    memcpy(aug_copy + (size_t)(j + 1) * N + lo, X + (size_t)j * N + lo,
                           (size_t)(hi - lo) * sizeof(*X));
            }
        }

        /* (d) Partial out via CG solver using current IRLS weights */
        PPML_LAP(time_working);
        HDFE_SolveResult projection = ppml_partial_kept(options, g_ppml_state, kept, aug_copy, N,
                                                        x_ready ? 1 : K_aug, num_threads);
        if (projection.status == 498 && warm_start) {
            /* The warm-started column is z less the effects fitted before.
             * After an exact solve those are fitted to rounding, so near
             * convergence that column can already be at the arithmetic floor,
             * where the iteration on the rows (which takes over, for three
             * or more effects, once the weights span too wide a range for
             * the solve) can certify
             * nothing. It takes that floor as converged (floor_any_weight_span)
             * unless the user's weights alone span a range that could hide an
             * effect; then it reports a breakdown. Projected from z itself
             * the column has a residual to work on, as it had when every
             * iteration ran on the rows. */
            ppml_copy_rows(aug_copy, z_orig, N);
            if (options->exact_partial) for (k = 0; k < K_x; k++)
                ppml_copy_rows(&aug_copy[(size_t)(k + 1) * N], &X[(size_t)k * N], N);
            projection = ppml_partial_kept(options, g_ppml_state, kept, aug_copy, N, K_aug, num_threads);
        }
        PPML_LAP(time_partial);
        if (projection.status) {
            if (report) ppml_projection_error(projection.status);
            output_rc = projection.status;
            goto ppml_cleanup;
        }
        /* e(ic2): partialling-out subiterations of the IRLS, as ppmlhdfe */
        hdfe_subiterations += projection.iterations;
        projection_iterations = projection.iterations;

        /* (e) Solve WLS: beta = (X~'W X~)^{-1} X~'W z~ using partialled data */
        if (irls_iter) memcpy(beta_prev, irls_beta, K_x * sizeof(ST_double));
        memset(irls_beta, 0, K_x * sizeof(ST_double));
        io->normal_valid = 0;

        if ((options->exact_solver || !options->remove_collinear) && K_irls > 0) {
            if (irls_keep_idx && K_irls < K_x) {
                ST_double *compact = (ST_double *)malloc((size_t)N * K_irls * sizeof(ST_double));
                if (!compact) { output_rc = 920; goto ppml_cleanup; }
                for (ST_int ki = 0; ki < K_irls; ki++)
                    memcpy(compact + (size_t)ki * N, aug_copy + (size_t)(irls_keep_idx[ki] + 1) * N,
                           (size_t)N * sizeof(ST_double));
                output_rc = ppml_qrsolve(compact, aug_copy, irls_w, N, K_irls, beta_k, NULL);
                free(compact);
                if (!output_rc) for (ST_int ki = 0; ki < K_irls; ki++) irls_beta[irls_keep_idx[ki]] = beta_k[ki];
            } else output_rc=ppml_qrsolve(aug_copy+N,aug_copy,irls_w,N,K_x,irls_beta,NULL);
            if(output_rc)goto ppml_cleanup;
        } else if (any_flagged && K_irls > 0) {
            /* A regressor that only flagged rows identified is absorbed by the
             * fixed effects on the others: what is left of it there is the
             * projection's error, which must not be fitted. The regressors
             * have unit variance; the generalized inverse omits the rest. */
            const ST_int *cols = K_irls < K_x ? irls_keep_idx : NULL;
            const ST_int Kf = cols ? K_irls : K_x;
            output_rc = ppml_normal_equations(aug_copy, N, cols, Kf, irls_w, xtx, xty, NULL, NULL);
            if (output_rc) goto ppml_cleanup;
            for (k = 0; k < Kf; k++) {
                if (xtx[k * Kf + k] > 1e-9 * g_ppml_state->sum_weights) continue;
                for (j = 0; j < Kf; j++) xtx[k * Kf + j] = xtx[j * Kf + k] = 0.0;
            }
            output_rc = ctools_stata_rc(ctools_invsym(xtx, Kf, inv_xx, NULL));
            if (output_rc) goto ppml_cleanup;
            for (k = 0; k < Kf; k++) {
                ST_double b = 0.0;
                for (j = 0; j < Kf; j++) b += inv_xx[k * Kf + j] * xty[j];
                irls_beta[cols ? cols[k] : k] = b;
            }
        } else if (irls_keep_idx && K_irls < K_x && xtx_k && xty_k && beta_k && inv_xx_k) {
            /* Compact solve: only non-collinear columns.
             * Use dd_real (double-double) precision for X'WX and X'Wz to match
             * ppmlhdfe/reghdfe's quadcross(). Small precision differences in
             * each IRLS iteration accumulate in the mu trajectory, which then
             * gets amplified through cond(X'WX) in the final VCE. */
            ST_int ki, kj;
            output_rc = ppml_normal_equations(aug_copy, N, irls_keep_idx, K_irls, irls_w, xtx_k, xty_k,
                                              io->normal_xty, io->normal_xtx);
            if (output_rc) goto ppml_cleanup;
            io->normal_valid = io->normal_xtx && io->normal_xty;
            io->normal_cols = irls_keep_idx;
            io->normal_K = K_irls;

            memcpy(inv_xx_k, xtx_k, K_irls * K_irls * sizeof(ST_double));
            if (ctools_cholesky(inv_xx_k, K_irls) != 0) {
                /* See the full solve below */
                ST_double *compact = (ST_double *)malloc((size_t)N * (size_t)K_irls * sizeof(ST_double));
                if (!compact) { output_rc = 920; goto ppml_cleanup; }
                for (ki = 0; ki < K_irls; ki++)
                    memcpy(compact + (size_t)ki * N, aug_copy + (size_t)(irls_keep_idx[ki] + 1) * N,
                           (size_t)N * sizeof(ST_double));
                output_rc = ppml_qrsolve(compact, aug_copy, irls_w, N, K_irls, beta_k, NULL);
                free(compact);
                if (output_rc) goto ppml_cleanup;
            } else {
                output_rc = ctools_stata_rc(ctools_invert_from_cholesky(inv_xx_k, K_irls, inv_xx_k));
                if (output_rc) goto ppml_cleanup;

                for (ki = 0; ki < K_irls; ki++) {
                    beta_k[ki] = 0.0;
                    for (kj = 0; kj < K_irls; kj++)
                        beta_k[ki] += inv_xx_k[ki * K_irls + kj] * xty_k[kj];
                }
            }
            /* Expand to full beta */
            for (ki = 0; ki < K_irls; ki++)
                irls_beta[irls_keep_idx[ki]] = beta_k[ki];
        } else if (K_irls > 0) {
            /* Full solve: all columns (no collinearity detected).
             * Use dd_real for X'WX and X'Wz to match quadcross() precision. */
            output_rc = ppml_normal_equations(aug_copy, N, NULL, K_x, irls_w, xtx, xty,
                                              io->normal_xty, io->normal_xtx);
            if (output_rc) goto ppml_cleanup;
            io->normal_valid = io->normal_xtx && io->normal_xty;
            io->normal_cols = NULL;
            io->normal_K = K_x;

            memcpy(inv_xx, xtx, K_x * K_x * sizeof(ST_double));
            if (ctools_cholesky(inv_xx, K_x) != 0) {
                /* Far from the optimum (wide offsets: means spanning hundreds
                 * of orders of magnitude) X'WX can be numerically singular.
                 * The step then comes from the rank-revealing weighted QR of
                 * the partialled data, as ppmlhdfe's fast solver uses qrsolve;
                 * stopping here ended the fit with "IRLS did not converge". */
                output_rc = ppml_qrsolve(aug_copy + N, aug_copy, irls_w, N, K_x, irls_beta, NULL);
                if (output_rc) goto ppml_cleanup;
            } else {
                output_rc = ctools_stata_rc(ctools_invert_from_cholesky(inv_xx, K_x, inv_xx));
                if (output_rc) goto ppml_cleanup;

                for (i = 0; i < K_x; i++) {
                    irls_beta[i] = 0.0;
                    for (j = 0; j < K_x; j++)
                        irls_beta[i] += inv_xx[i * K_x + j] * xty[j];
                }
            }
        }

        /* (f) Update eta and mu.
         * z_pred[i] = X_tilde * beta + FE_component
         * where FE_component = z_orig - z_partialled (original z minus CG result)
         */
        PPML_LAP(time_solve);
        ST_double max_eta_change = 0.0;
        int eta_not_finite = 0, mu_overflow = 0;
        /* Full step: xb_work := X~ beta + FE component (original z minus
         * partialled z), the new eta without the offset. One pass over the
         * rows (X~ beta accumulated over the regressors in order). */
        ppml_irls_step_eta(aug_copy + N, N, K_x, irls_beta, z_orig, aug_copy, offset_compact,
                           xb_work, &eta_not_finite, &mu_overflow);
        /* A row that separation(mu) flagged in an earlier iteration has no
         * weight, so its predictor is arbitrary: it is held at the marker of
         * its mean, and neither the overflow test nor the deviance sees it. */
        if (any_flagged) {
            eta_not_finite = mu_overflow = 0;
            for (i = 0; i < N; i++) {
                const ST_double off = offset_compact ? offset_compact[i] : 0.0;
                if (sep_m[i]) xb_work[i] = log(PPML_MU_FLOOR) - off;
                if (!isfinite(xb_work[i])) eta_not_finite = 1;
                else if (!isfinite(exp(xb_work[i] + off))) mu_overflow = 1;
            }
        }
        /* Far from the optimum with wide offsets (means spanning hundreds of
         * orders of magnitude) the full step can overflow a mean although
         * the deviance is falling. As glm's IRLS (and R's glm.fit) the step
         * toward the new eta and beta is then halved until every mean is
         * finite; the fit stopped there with r(430) where ppmlhdfe converged. */
        if (mu_overflow && !eta_not_finite) {
            ST_double step = 1.0;
            for (int halving = 0; halving < 60 && mu_overflow; halving++) {
                step *= 0.5;
                mu_overflow = 0;
                for (i = 0; i < N && !mu_overflow; i++)
                    mu_overflow = !isfinite(exp(eta[i] + step * (xb_work[i] - eta[i]) +
                                                (offset_compact ? offset_compact[i] : 0.0)));
            }
            if (!mu_overflow) {
                for (i = 0; i < N; i++) xb_work[i] = eta[i] + step * (xb_work[i] - eta[i]);
                for (k = 0; k < K_x; k++) irls_beta[k] = beta_prev[k] + step * (irls_beta[k] - beta_prev[k]);
            }
        }
        /* eta = X*beta + FE (without offset; z didn't include it), the means,
         * the largest change of eta, whether a positive outcome has its mean
         * at the floor, and the deviance at the new eta: one pass, in which
         * the deviance takes each mean as computed for mu (it was evaluated a
         * second time in a pass of its own) */
        ppml_step_means step;
        ppml_next_weights next = {kept && !options->check_mu ? io->irls_w_next : NULL,
                                  user_weight_scale, 0.0, 0.0, 0.0};
        int halved = 0;
        output_rc = ppml_irls_step_means(y, xb_work, offset_compact, w_user_compact, N, eta, mu, &step,
                                         &next);
        if (output_rc) break;
        max_eta_change = step.max_eta_change;
        eta_not_finite |= step.eta_not_finite;
        mu_overflow |= step.mu_overflow;
        if (eta_not_finite) {
            char msg[200];
            snprintf(msg, sizeof(msg),
                     "cppmlhdfe: the linear predictor is not finite on iteration %d; check the scale of "
                     "offset() or exposure() and of the regressors\n", (int)irls_iter + 1);
            if (report) SF_error(msg);
            output_rc = 430;
        }
        if (mu_overflow && !output_rc) {
            char msg[200];
            snprintf(msg, sizeof(msg),
                     "cppmlhdfe: the fitted mean overflows on iteration %d; check the scale of "
                     "offset() or exposure() and of the regressors\n", (int)irls_iter + 1);
            if (report) SF_error(msg);
            output_rc = 430;
        }

        if (output_rc) break;
        if(options->check_mu) {
            double min_eta=DBL_MAX;
            for(i=0;i<N;i++)if(y[i]>0)min_eta=fmin(min_eta,eta[i]+(offset_compact?offset_compact[i]:0));
            double cutoff=log(options->mu_tol)+fmin(min_eta+5,0);
            for(i=0;i<N;i++) {
                sep_m[i]|=y[i]==0 && eta[i]+(offset_compact?offset_compact[i]:0)<=cutoff;
                if(sep_m[i]){mu[i]=1.4210854715202004e-14;any_flagged=1;}
            }
        }

        /* (g) Compute deviance. A positive outcome whose mean is at the floor
         * has a working value near y/floor, and its eta = z - (z - Pz) keeps
         * only the digits left after that subtraction (about 1e-2 at
         * y/floor = 1e14). Its deviance term y*(log y - eta) then carries
         * that rounding: with wide offsets the deviance cycled by about
         * 2e-7 (relative) between two values and the test never passed. On
         * such iterations the deviance and the eta change are evaluated at
         * the refitted eta (see ppml_refit_fixed_effects), which is free of
         * that rounding; eta itself, and so the iteration, is unchanged. */
        const ST_double *eta_eval = eta;
        {
            /* separation(mu) above changes the means of zero outcomes only */
            const int floored_now = step.floored_positive;
            floored_known = 1;
            floored_last = floored_now;
            if (floored_now) {
                if (!eta_refit) eta_refit = (ST_double *)malloc((size_t)N * sizeof(ST_double));
                if (!eta_refit_prev) eta_refit_prev = (ST_double *)malloc((size_t)N * sizeof(ST_double));
                if (!eta_refit || !eta_refit_prev) { output_rc = 920; break; }
                memcpy(eta_refit, eta, (size_t)N * sizeof(ST_double));
                output_rc = ppml_refit_fixed_effects(options, g_ppml_state, kept, X, N, K_x, irls_beta,
                                                     eta_refit, fe_work, xb_work, NULL, num_threads, report);
                if (output_rc) break;
                if (have_refit_prev) {
                    max_eta_change = 0.0;
                    for (i = 0; i < N; i++)
                        if (y[i] > 0 || mu[i] > 1e-12)
                            max_eta_change = fmax(max_eta_change, fabs(eta_refit[i] - eta_refit_prev[i]));
                }
                memcpy(eta_refit_prev, eta_refit, (size_t)N * sizeof(ST_double));
                have_refit_prev = 1;
                eta_eval = eta_refit;
            } else have_refit_prev = 0;
        }
        deviance = (eta_eval == eta ? step.deviance
                                    : ppml_compute_deviance(y, eta_eval, offset_compact, w_user_compact, N)) /
                   user_weight_scale;

        if (deviance < lowest_deviance) lowest_deviance = deviance;

        /* (h) Check convergence (matching ppmlhdfe's criterion) */
        if (irls_iter > 0) {
            ST_double denom_eps = deviance < deviance_old ? deviance : deviance_old;
            if (denom_eps < 0.1) denom_eps = 0.1;
            ST_double rel_change = fabs(deviance - deviance_old) / denom_eps;
            if (iteration_log) {
                char msg[256];
                snprintf(msg, sizeof(msg),
                    "Iteration %d:   deviance = %-11.4e  eps = %-9.2e  iters = %-4.0f  tol = %.1e\n",
                    irls_iter + 1, deviance * stdev_y, rel_change, projection_iterations,
                    g_ppml_state->tolerance);
                if (report) SF_display(msg);
            }
            /* Match the reference's decision to finish with an exact solve:
             * extrapolate log(eps) with a cubic through iterations 0..3,
             * where the intercept is zero. One-way demeaning is exact; for
             * multiple FE dimensions also require the target inner tolerance. */
            ST_double predicted_eps = DBL_MAX;
            if (eps_history_count == 3) {
                predicted_eps = exp(4.0 * log_eps_history[0] -
                                    6.0 * log_eps_history[1] +
                                    4.0 * log_eps_history[2]);
            }
            int final_solve = options->exact_solver || K_irls == 0 || halving_count > 0 ||
                              ref_inner_tol <= 11.0 * irls_tol ||
                              ref_inner_tol <= 1.1 * target_inner_tol ||
                              (options->heuristic && predicted_eps <= irls_tol);
            /* Deviance is locally quadratic; covariance depends on weights
             * to first order. Also require stable fitted log-means so an
             * early deviance plateau cannot leave inaccurate standard errors
             * in explicitly tight fits. Preserve default ppmlhdfe stopping
             * behavior; it can intentionally return less accurate weights. */
            /* With means below the floor (wide offsets) the deviance is
             * dominated by rows that barely move while the log-means of
             * others still change by 1e-3 (b at 5-6 digits): there the
             * log-means must also have settled to sqrt(tolerance), after
             * which the final solve's Newton step leaves an error of order
             * tolerance. */
            if (rel_change < irls_tol && final_solve &&
                (irls_tol >= 1e-10 || max_eta_change <= 1e-8) &&
                (eta_eval == eta || max_eta_change <= sqrt(irls_tol)) &&
                (G == 1 || (g_ppml_state->tolerance <= target_inner_tol &&
                            ref_inner_tol <= 1.1 * target_inner_tol))) {
                ok_iterations++;
                if(ok_iterations>=options->min_ok) {
                    /* The maximum has the lowest deviance. One far above an
                     * earlier iteration's is that of a row of negligible
                     * weight whose predictor the projection threw off, and
                     * settles there because it dwarfs every change. */
                    if (deviance > 10.0 * fmax(lowest_deviance, 0.1)) {
                        if (report) SF_error("cppmlhdfe: the iterations diverged from the maximum\n");
                        output_rc = 430;
                        break;
                    }
                    irls_converged = 1;
                    irls_iter++;
                    break;
                }
            }

            if(options->step_halving && deviance>deviance_old && halving_count<options->max_halving) {
                for(i=0;i<N;i++) {
                    /* a row separation(mu) flagged has no weight to recover
                     * its previous eta from; its mean stays at the marker */
                    if(options->check_mu && sep_m[i])continue;
                    double wu=w_user_compact?w_user_compact[i]:1;
                    double old=log(irls_w[i]*user_weight_scale/wu)-(offset_compact?offset_compact[i]:0);
                    eta[i]=options->halving_memory*old+(1-options->halving_memory)*eta[i];
                    if(halving_count && eta[i]<-10)eta[i]=-10;
                    mu[i]=exp(eta[i]+(offset_compact?offset_compact[i]:0));
                }
                floored_known = 0;
                halved = 1; /* the means the pass took the weights from */
                halving_count++;ok_iterations=0;deviance=deviance_old;
            } else {
                halving_count=0;
                /* Reference schedule: tighten at least 10x once eps falls
                 * below the inner tolerance, using the previous iteration's
                 * eps for the larger jump; never below the target. */
                if (rel_change < ref_inner_tol) {
                    ref_inner_tol = fmax(fmin(0.1 * ref_inner_tol, ref_alt_tol), target_inner_tol);
                    ref_alt_tol = pow(10.0, -ceil(log10(1.0 / fmax(0.1 * rel_change, DBL_EPSILON))));
                }
                /* The reference partials inexactly by default; native exact
                 * partialling is a default, not a request, so only an explicit
                 * request takes the reference's exact-partial clamp. */
                if (options->ref_exact_partial && ref_inner_tol > irls_tol) ref_inner_tol = 0.1 * irls_tol;
                if (options->heuristic && predicted_eps <= irls_tol && irls_tol <= rel_change &&
                    ref_inner_tol >= 1.1 * target_inner_tol && ref_inner_tol <= 10.1 * target_inner_tol)
                    ref_inner_tol *= 0.1;
            }

            if (rel_change > 0.0 && isfinite(rel_change)) {
                if (eps_history_count < 3) log_eps_history[eps_history_count++] = log(rel_change);
                else {
                    log_eps_history[0] = log_eps_history[1];
                    log_eps_history[1] = log_eps_history[2];
                    log_eps_history[2] = log(rel_change);
                }
            }

            /* Adaptive CG tolerance: tighten as IRLS converges.
             * Matches ppmlhdfe's scheme: new_tol = max(target, eps * 0.01) */
            if (options->heuristic && rel_change < 0.1) {
                ST_double new_tol = fmax(target_inner_tol, rel_change * 0.01);
                if (new_tol < g_ppml_state->tolerance) {
                    g_ppml_state->tolerance = new_tol;
                }
            }
        } else if (iteration_log) {
            char msg[256];
            snprintf(msg, sizeof(msg),
                "Iteration %d:   deviance = %-11.4e  eps = .          iters = %-4.0f  tol = %.1e\n",
                irls_iter + 1, deviance * stdev_y, projection_iterations, g_ppml_state->tolerance);
            if (report) SF_display(msg);
        }

        /* (i) Update IRLS weights for next iteration: the weights and their
         * sum in one pass (a row separation(mu) has flagged gets a weight of
         * exactly zero), then the factors' level counts */
        ST_double lightest = INFINITY, heaviest = 0.0;
        if (next.w && !halved) {
            /* the means' pass formed them: the two arrays change places */
            io->irls_w_next = irls_w;
            irls_w = io->irls_w = next.w;
            g_ppml_state->weights = irls_w;
            g_ppml_state->sum_weights = next.sum;
            lightest = next.lightest;
            heaviest = next.heaviest;
        } else {
            output_rc = ppml_irls_step_weights(mu, w_user_compact, user_weight_scale,
                                               options->check_mu ? sep_m : NULL, N, irls_w,
                                               &g_ppml_state->sum_weights, &lightest, &heaviest);
            if (output_rc) break;
        }
        /* The solve for the coefficients does not read the level counts:
         * with kept they wait until a projection on the rows asks for them
         * (ppml_partial_kept), or the loop ends. */
        if (kept) {
            kept->counts_stale = 1;
            if (kept->weights_id) {
                kept->weights_id++;
                kept->range_id = kept->weights_id;
                kept->lightest = lightest;
                kept->heaviest = heaviest;
                hdfe_coef_plan_weights_range(kept->plan, irls_w, kept->weights_id, lightest,
                                             heaviest);
            }
        } else ppml_update_fe_counts(g_ppml_state, irls_w, N);
        PPML_LAP(time_update);
    }
    /* the iteration that converged (or failed) left through a break */
    PPML_LAP(time_update);
#undef PPML_LAP

    if (!irls_converged && !output_rc) {
        if (report) SF_error("cppmlhdfe: IRLS did not converge\n");
        /* Positive outcomes with fitted means below the floor have working
           variables above 1/PPML_MU_FLOOR whose rounding can keep the
           deviance from settling */
        ST_int n_floored = 0;
        for (i = 0; i < N; i++)
            if (y[i] > 0 && eta[i] + (offset_compact ? offset_compact[i] : 0.0) < log(PPML_MU_FLOOR)) n_floored++;
        if (n_floored > 0) {
            char msg[256];
            snprintf(msg, sizeof(msg),
                     "cppmlhdfe: %d positive outcome(s) have fitted means below %.3g times sd(y); "
                     "check the scale of offset() or exposure()\n", (int)n_floored, PPML_MU_FLOOR);
            if (report) SF_error(msg);
        }
        output_rc = 430;
    }
    io->iterations = irls_iter;
    io->converged = irls_converged;
    io->deviance = deviance;
    io->subiterations = hdfe_subiterations;
    io->target_inner_tol = target_inner_tol;
ppml_cleanup:
    /* What follows the loop projects through ppml_partial_kept(), which
     * brings stale level counts up to date before any iteration on the rows
     * (the solve for the coefficients reads none). Only the slope centres
     * are read elsewhere (the minimum-norm fixed effects), and a fit with
     * slopes projects on the rows: it is synced here all the same. */
    for (j = 0; j < G; j++)
        if (g_ppml_state->factors[j].slope_center) {
            ppml_fe_counts_sync(g_ppml_state, kept);
            break;
        }
    io->beta_prev = beta_prev;
    io->eta_refit = eta_refit;
    io->eta_refit_prev = eta_refit_prev;
    return output_rc;
}

/* Rows lo..hi-1 of the final solve's pass: their part of e(rss), and with
 * resid_out the sandwich's residual, the difference z - X b with every
 * product and sum in double-double (compiled for FMA as well: the product
 * errors in one instruction, the same numbers) */
static CTOOLS_INLINE dd_real ppml_final_rows_body(const int fused, const ST_double *aug_copy,
                                                  const ST_double *w_reg, const ST_double *beta_final,
                                                  const ST_int *keep_idx, ST_int K_keep, ST_int N,
                                                  ST_int lo, ST_int hi, ST_double *resid_out)
{
    dd_real acc = {0.0, 0.0};
    for (ST_int ii = lo; ii < hi; ii++) {
        ST_double r = aug_copy[ii];
        for (ST_int kk = 0; kk < K_keep; kk++) r -= aug_copy[(size_t)(keep_idx[kk] + 1) * N + ii] * beta_final[kk];
        acc = dd_add_d(acc, w_reg[ii] * r * r);
        if (resid_out && K_keep > 0) {
            dd_real residual = {aug_copy[ii], 0};
            for (ST_int kk = 0; kk < K_keep; kk++) {
                dd_real product = two_prod_as(fused, aug_copy[(size_t)(keep_idx[kk] + 1) * N + ii], beta_final[kk]);
                residual = dd_add_d(dd_add_d(residual, -product.hi), -product.lo);
            }
            resid_out[ii] = residual.hi + residual.lo;
        } else if (resid_out) {
            resid_out[ii] = aug_copy[ii];
        }
    }
    return acc;
}
CTOOLS_FMA_VARIANTS(static, dd_real, ppml_final_rows,
                    (const ST_double *aug_copy, const ST_double *w_reg, const ST_double *beta_final,
                     const ST_int *keep_idx, ST_int K_keep, ST_int N, ST_int lo, ST_int hi,
                     ST_double *resid_out),
                    aug_copy, w_reg, beta_final, keep_idx, K_keep, N, lo, hi, resid_out)

/* After IRLS: the final projection at the target tolerance and the
 * collinearity of the partialled regressors (STEP 10, first part). */
ST_retcode ppml_final_collinear(ppml_irls_io *io)
{
    const int report = io->report;
    const PPML_Options *options = io->options;
    HDFE_State *g_ppml_state = io->S;
    ST_double *y = io->y, *X = io->X;
    const ST_double *offset_compact = io->offset, *w_user_compact = io->w_user;
    ST_int N = io->N, K_x = io->K_x, K_aug = io->K_aug, G = io->G;
    ST_int num_threads = io->num_threads, verbose = io->verbose;
    ST_double *mu = io->mu, *eta = io->eta, *irls_w = io->irls_w, *z_orig = io->z_orig;
    ST_double *aug_copy = io->aug_copy, *xb_work = io->xb_work, *fe_work = io->fe_work;
    ST_int i, j, k;
    ST_retcode output_rc = 0;
    ST_double target_inner_tol = io->target_inner_tol;
    ST_int irls_iter = io->iterations;
    ST_int *is_collinear = NULL;
    (void)y; (void)offset_compact; (void)w_user_compact; (void)mu; (void)eta;
    (void)irls_w; (void)xb_work; (void)fe_work; (void)i; (void)j;

    /* Ensure final partialled data uses tightest CG tolerance.
     * If the adaptive scheme hasn't tightened to target yet (e.g. fast
     * convergence in few iterations), do one extra pass at target_inner_tol. */
    if (target_inner_tol < g_ppml_state->tolerance && G == 1 && options->exact_partial &&
        irls_iter > 0) {
        /* one effect: the last iteration's projection was exact already */
        g_ppml_state->tolerance = target_inner_tol;
    } else if (target_inner_tol < g_ppml_state->tolerance) {
        g_ppml_state->tolerance = target_inner_tol;
        io->normal_valid = 0;
        ppml_copy_rows(aug_copy, z_orig, N);
        /* One effect is projected exactly whatever the tolerance: under
         * exact partialling the regressors' columns already hold what this
         * pass would compute (the last iteration projected them from X with
         * these weights), and only the working variable is projected again */
        const int z_only = G == 1 && options->exact_partial && irls_iter > 0;
        if(!z_only && (options->exact_partial || !irls_iter)) {
            for (k = 0; k < K_x; k++)
                ppml_copy_rows(&aug_copy[(size_t)(k + 1) * N], &X[(size_t)k * N], N);
        }
        HDFE_SolveResult projection = ppml_partial_kept(options, g_ppml_state, io->kept, aug_copy, N,
                                                        z_only ? 1 : K_aug, num_threads);
        if (projection.status) {
            if (report) ppml_projection_error(projection.status);
            output_rc = projection.status;
            goto ppml_cleanup;
        }
    }

    /* Collinearity detection */
    is_collinear = (ST_int *)calloc(K_x, sizeof(ST_int));
    if (!is_collinear) { output_rc = 920; goto ppml_cleanup; }
    ST_int num_collinear = 0;
    ST_int K_keep;

    if (is_collinear) {
        ST_double *xtx_final = (ST_double *)malloc(K_x * K_x * sizeof(ST_double));
        if (!xtx_final) { output_rc = 920; goto ppml_cleanup; }
        if (xtx_final) {
            ctools_matmul_ata(aug_copy + N, N, K_x, xtx_final);
            detect_collinearity(xtx_final, K_x, is_collinear, verbose > 0);
            free(xtx_final);
        }
        for (k = 0; k < K_x; k++)
            if (is_collinear[k]) num_collinear++;
    }
    K_keep = K_x - num_collinear;

    io->num_collinear = num_collinear;
    io->K_keep = K_keep;
ppml_cleanup:
    io->is_collinear = is_collinear;
    return output_rc;
}

/* The final solve on the converged weights: b (standardized units), X'WX
 * and its inverse, the regression weights, e(rss), and eta, mu and the
 * deviance at the posted b (STEP 10, second part). */
ST_retcode ppml_final_solve(ppml_irls_io *io)
{
    const int report = io->report;
    const PPML_Options *options = io->options;
    HDFE_State *g_ppml_state = io->S;
    ST_double *y = io->y, *X = io->X;
    const ST_double *offset_compact = io->offset, *w_user_compact = io->w_user;
    ST_int N = io->N, K_x = io->K_x, K_aug = io->K_aug, G = io->G;
    ST_int num_threads = io->num_threads, verbose = io->verbose;
    ST_double *mu = io->mu, *eta = io->eta, *irls_w = io->irls_w, *z_orig = io->z_orig;
    ST_double *aug_copy = io->aug_copy, *xb_work = io->xb_work, *fe_work = io->fe_work;
    ST_int i, j, k;
    ST_retcode output_rc = 0;
    ST_double user_weight_scale = io->user_weight_scale;
    ST_int has_weights = io->has_weights, weight_type = io->weight_type;
    ST_int K_keep = io->K_keep;
    ST_int *is_collinear = io->is_collinear;
    ST_int *keep_idx = NULL;
    ST_double *beta_final = NULL, *w_reg = NULL, *xtx_keep = NULL, *xty_keep = NULL;
    ST_double *inv_xx_final = NULL, *V_keep = NULL, deviance;
    dd_real *xty_dd = NULL;
    ST_int idx;
    (void)K_aug; (void)G; (void)verbose; (void)z_orig;

    /* Build non-collinear index */
    keep_idx = (ST_int *)malloc(K_keep * sizeof(ST_int));
    if (!keep_idx && K_keep > 0) { output_rc = 920; goto ppml_cleanup; }
    if (keep_idx && is_collinear) {
        idx = 0;
        for (k = 0; k < K_x; k++) {
            if (!is_collinear[k])
                keep_idx[idx++] = k;
        }
    }

    /* Final solve: beta and inv(X'WX)
     * Use converged IRLS weights for the final normal equations so stored
     * coefficients match the terminal PPML optimum. */
    beta_final = (ST_double *)calloc(K_keep, sizeof(ST_double));
    if (!beta_final && K_keep > 0) { output_rc = 920; goto ppml_cleanup; }

    ST_double N_ref = (ST_double)N;
    if (has_weights && weight_type == 2 && w_user_compact) {
        N_ref = 0.0;
        for (i = 0; i < N; i++) N_ref += w_user_compact[i];
    }
    /* the weight update's block sum of the current weights */
    const ST_double sum_irls_w = g_ppml_state->sum_weights;
    ST_double w_scale = (sum_irls_w > 0.0) ? (N_ref / sum_irls_w) : 1.0;
    w_reg = (ST_double *)malloc(N * sizeof(ST_double));
    if (!w_reg) { output_rc = 920; goto ppml_cleanup; }
    /* one product per row: rows in parallel (the sum above is a sequential
     * sum, which every later number depends on, and stays one) */
    #pragma omp parallel for schedule(static) if (N > 100000)
    for (i = 0; i < N; i++) w_reg[i] = irls_w[i] * w_scale;

    if (K_keep > 0 && keep_idx && beta_final) {
        xtx_keep = (ST_double *)calloc(K_keep * K_keep, sizeof(ST_double));
        xty_keep = (ST_double *)calloc(K_keep, sizeof(ST_double));
        inv_xx_final = (ST_double *)malloc(K_keep * K_keep * sizeof(ST_double));
        V_keep = (ST_double *)calloc(K_keep * K_keep, sizeof(ST_double));

        if (!xtx_keep || !xty_keep || !inv_xx_final || !V_keep) { output_rc = 920; goto ppml_cleanup; }
        if (xtx_keep && xty_keep && inv_xx_final && V_keep) {

            /* X'WX and X'Wz in double-double precision */
            /* the unrounded X'Wz sums are kept for the refinement below */
            xty_dd = (dd_real *)malloc((size_t)K_keep * sizeof(dd_real));
            if (!xty_dd) { output_rc = 920; goto ppml_cleanup; }
            int same = io->normal_valid && io->normal_K == K_keep;
            for (i = 0; same && i < K_keep; i++)
                same = (io->normal_cols ? io->normal_cols[i] : i) == keep_idx[i];
            if (same) {
                /* the last iteration's sums times the scale of w_reg */
                for (i = 0; i < K_keep; i++) {
                    for (j = 0; j < K_keep; j++) {
                        const dd_real e = io->normal_xtx[i * K_keep + j];
                        dd_real p = two_prod(e.hi, w_scale);
                        p = dd_add_d(p, e.lo * w_scale);
                        xtx_keep[i * K_keep + j] = p.hi + p.lo;
                    }
                    const dd_real e = io->normal_xty[i];
                    dd_real p = two_prod(e.hi, w_scale);
                    xty_dd[i] = dd_add_d(p, e.lo * w_scale);
                    xty_keep[i] = xty_dd[i].hi + xty_dd[i].lo;
                }
            } else {
                output_rc = ppml_normal_equations(aug_copy, N, keep_idx, K_keep, w_reg, xtx_keep,
                                                  xty_keep, xty_dd, NULL);
                if (output_rc) goto ppml_cleanup;
            }

            /* Solve with iterative refinement for maximum beta precision. */
            memcpy(inv_xx_final, xtx_keep, K_keep * K_keep * sizeof(ST_double));
            if (ctools_cholesky(inv_xx_final, K_keep) != 0) {
                /* bootstrap replicates (report 0) run on worker threads,
                   where the SPI must not be called */
                if (report) SF_error("cppmlhdfe: final normal equations are singular; rescale or remove collinear regressors\n");
                output_rc = 498; goto ppml_cleanup; }
            {
                output_rc = ctools_stata_rc(ctools_invert_from_cholesky(inv_xx_final, K_keep, inv_xx_final));
                if (output_rc) goto ppml_cleanup;
                for (i = 0; i < K_keep; i++) {
                    beta_final[i] = 0.0;
                    for (j = 0; j < K_keep; j++)
                        beta_final[i] += inv_xx_final[i * K_keep + j] * xty_keep[j];
                }
                /* Iterative refinement */
                for (ST_int refine = 0; refine < 2; refine++) {
                    ST_double r_keep[64];
                    if (K_keep > 64) break;
                    for (i = 0; i < K_keep; i++) {
                        /* X'Wz row i, as accumulated for the normal equations */
                        dd_real acc = xty_dd[i];
                        for (j = 0; j < K_keep; j++) {
                            dd_real prod = two_prod(xtx_keep[i * K_keep + j], beta_final[j]);
                            acc = dd_add_d(acc, -prod.hi);
                            acc = dd_add_d(acc, -prod.lo);
                        }
                        r_keep[i] = acc.hi + acc.lo;
                    }
                    for (i = 0; i < K_keep; i++) {
                        ST_double delta = 0.0;
                        for (j = 0; j < K_keep; j++)
                            delta += inv_xx_final[i * K_keep + j] * r_keep[j];
                        beta_final[i] += delta;
                    }
                }
            }
        }
    }

    /* e(rss) as ppmlhdfe posts it (reghdfe's solve on the final working
       regression): the sum of squared partialled working residuals with the
       regression weights w_reg, which sum to N (to the fweight total) */
    {
        /* Fixed blocks of rows summed in parallel, then in block order. The
         * same pass leaves the sandwich's residual in resid_out when the
         * caller wants it: the same difference with every product and sum
         * in double-double, each row on its own (with no regressor it is the
         * partialled z itself). */
        const ST_int blk = 32768, nblk = (N + blk - 1) / blk;
        ST_double *resid_out = io->resid_out;
        dd_real *part = (dd_real *)malloc((size_t)(nblk > 0 ? nblk : 1) * sizeof(dd_real));
        if (!part) { output_rc = 920; goto ppml_cleanup; }
        #pragma omp parallel for schedule(static) if (nblk > 8)
        for (ST_int b = 0; b < nblk; b++) {
            const ST_int hi = (b + 1) * blk < N ? (b + 1) * blk : N;
            part[b] = ppml_final_rows(aug_copy, w_reg, beta_final, keep_idx, K_keep, N, b * blk,
                                      hi, resid_out);
        }
        dd_real rss = {0.0, 0.0};
        for (ST_int b = 0; b < nblk; b++) rss = dd_add_d(dd_add_d(rss, part[b].hi), part[b].lo);
        free(part);
        io->rss = rss.hi + rss.lo;
    }

    /* Recompute eta for the posted coefficients from its fixed-effect part
       (see the IRLS update): at convergence the fixed effects of z - eta
       vanish, so the fitted fixed effects of f = eta - Xb are those of the
       final fit. The log likelihood, deviance and constant then refer to the
       posted b, free of the rounding of huge working variables. */
    {
        ST_double *beta_full = (ST_double *)calloc((size_t)(K_x > 0 ? K_x : 1), sizeof(ST_double));
        if (!beta_full) { output_rc = 920; goto ppml_cleanup; }
        for (k = 0; k < K_keep; k++) beta_full[keep_idx[k]] = beta_final[k];
        /* the loop's predictor, in its spare weight array when it has one */
        ST_double *eta_loop = io->irls_w_next;
        if (!eta_loop) {
            if (!io->eta_refit) io->eta_refit = (ST_double *)malloc((size_t)N * sizeof(ST_double));
            eta_loop = io->eta_refit;
        }
        if (!eta_loop) { free(beta_full); output_rc = 920; goto ppml_cleanup; }
        output_rc = ppml_refit_fixed_effects(options, g_ppml_state, io->kept, X, N, K_x, beta_full,
                                             eta, fe_work, xb_work, eta_loop, num_threads, report);
        free(beta_full);
        if (output_rc) goto ppml_cleanup;
        /* mu = exp(eta + offset), floored, and the deviance at eta in one
         * pass: the deviance takes each mean as computed for mu */
        io->deviance_raw = ppml_means_deviance(y, eta, offset_compact, w_user_compact, N, mu);
        deviance = io->deviance_raw / user_weight_scale;
        /* The projection's tolerance is relative in the weighted norm: a row
         * of negligible weight can be left far off, and its mean then ruins
         * the fit. A refit worse than the loop's converged predictor is not
         * used. */
        if (!(deviance - io->deviance <= 1e-6 * fmax(io->deviance, 0.1))) {
            const ST_double raw = ppml_compute_deviance(y, eta_loop, offset_compact, w_user_compact, N);
            if (raw < io->deviance_raw || !isfinite(io->deviance_raw)) {
                ppml_copy_rows(eta, eta_loop, N);
                io->deviance_raw = ppml_means_deviance(y, eta, offset_compact, w_user_compact, N, mu);
                deviance = io->deviance_raw / user_weight_scale;
            }
        }
    }

    io->N_ref = N_ref;
    io->deviance = deviance;
ppml_cleanup:
    io->keep_idx = keep_idx;
    io->beta_final = beta_final;
    io->w_reg = w_reg;
    io->xtx_keep = xtx_keep;
    io->xty_keep = xty_keep;
    io->inv_xx_final = inv_xx_final;
    io->V_keep = V_keep;
    io->xty_dd = xty_dd;
    return output_rc;
}

/* The cluster ids of a dimension that is an absorbed effect: the levels
 * (1..L, all present) ranked by their values as
 * ctools_numeric_to_cluster_ids() ranks the rows' values, which gives the
 * same ids (and their number in *ncl) with the ranking over L values instead
 * of N. values: the dimension's value of every row. Returns 0, or 920. */
static ST_retcode ppml_ids_of_effect(const ST_int *levels, ST_int L, const ST_double *values,
                                     ST_int N, ST_int *ids, ST_int *ncl)
{
    ST_double *value = (ST_double *)malloc((size_t)(L > 0 ? L : 1) * sizeof(ST_double));
    ST_int *rank = (ST_int *)malloc((size_t)(L > 0 ? L : 1) * sizeof(ST_int));
    unsigned char *seen = (unsigned char *)calloc((size_t)(L > 0 ? L : 1), 1);
    ST_retcode rc = 920;
    if (value && rank && seen) {
        ST_int i, filled = 0;
        /* every row of a level has the level's value: the first one of each
         * level serves, and the levels are numbered in about the order they
         * first appear, so the scan ends early (threads writing one array of
         * levels would contend for its lines) */
        for (i = 0; i < N && filled < L; i++) {
            const ST_int l = levels[i] - 1;
            if (!seen[l]) {
                seen[l] = 1;
                value[l] = values[i];
                filled++;
            }
        }
        if (filled == L && !ctools_numeric_to_cluster_ids(value, L, rank, ncl)) {
            #pragma omp parallel for schedule(static) if (N > 100000)
            for (i = 0; i < N; i++) ids[i] = rank[levels[i] - 1];
            rc = 0;
        }
    }
    free(value);
    free(rank);
    free(seen);
    return rc;
}

typedef struct {
    double value;
    int root;
} ppml_mobility_root;

static int ppml_mobility_compare(const void *a, const void *b)
{
    const double x = ((const ppml_mobility_root *)a)->value;
    const double y = ((const ppml_mobility_root *)b)->value;
    return (x > y) - (x < y);
}

/* Optional groupvar(): reuse the fitted factors and the shared parallel
 * union-find. Only this requested output reads raw FE values again, once
 * per level, to number components by their smallest first-effect value. */
static int ppml_save_groupvar(const HDFE_State *S, int ga, int gb, int first_var,
                             int output, const perm_idx_t *obs_map)
{
    const int L = S->factors[ga].num_levels;
    const int *levels = S->factors[ga].levels;
    int *roots = malloc((size_t)L * sizeof(*roots));
    int *numbers = calloc((size_t)L, sizeof(*numbers));
    unsigned char *seen = calloc((size_t)L, 1);
    ppml_mobility_root *order = malloc((size_t)L * sizeof(*order));
    double *minimum = malloc((size_t)L * sizeof(*minimum));
    int rc = 920;
    if (!roots || !numbers || !seen || !order || !minimum) goto done;
    if (ctools_connected_component_roots(levels, S->factors[gb].levels,
            S->N, L, S->factors[gb].num_levels, roots)) goto done;
    for (int l = 0; l < L; l++) minimum[l] = DBL_MAX;
    for (int i = 0, filled = 0; i < S->N && filled < L; i++) {
        const int l = levels[i] - 1;
        if (seen[l]) continue;
        double raw;
        rc = SF_vdata(first_var, (int)obs_map[i], &raw);
        if (rc) goto done;
        minimum[roots[l]] = fmin(minimum[roots[l]], raw);
        seen[l] = 1;
        filled++;
    }
    int count = 0;
    for (int l = 0; l < L; l++) if (roots[l] == l) {
        order[count++] = (ppml_mobility_root){minimum[l], l};
    }
    qsort(order, (size_t)count, sizeof(*order), ppml_mobility_compare);
    for (int j = 0; j < count; j++) numbers[order[j].root] = j + 1;
    for (int i = 0; i < S->N; i++) {
        rc = SF_vstore(output, (int)obs_map[i], numbers[roots[levels[i] - 1]]);
        if (rc) goto done;
    }
    rc = 0;
done:
    free(roots); free(numbers); free(seen); free(order); free(minimum);
    return rc;
}

/* The outcome's column, copied as ppml_copy_rows() copies one, with the
 * check that it is non-negative in the same pass: 1 when a value is negative
 * (in parallel row blocks, in chunks that stay in the cache) */
#define PPML_COPY_CHUNK 4096
static int ppml_copy_outcome(ST_double *dst, const ST_double *src, ST_int N)
{
    const int B = ctools_hdfe_row_blocks(N);
    int negative = 0, b;
    #pragma omp parallel for schedule(static) reduction(| : negative) if (B > 1)
    for (b = 0; b < B; b++) {
        ST_int r0, r1;
        ctools_hdfe_block_range(N, B, b, &r0, &r1);
        for (ST_int c = r0; c < r1; c += PPML_COPY_CHUNK) {
            const ST_int end = r1 - c > PPML_COPY_CHUNK ? c + PPML_COPY_CHUNK : r1;
            memcpy(dst + c, src + c, (size_t)(end - c) * sizeof(ST_double));
            for (ST_int i = c; i < end; i++) negative |= src[i] < 0.0;
        }
    }
    return negative;
}

/* The loaded columns, released by a thread of their own while the fit goes
 * on (on Windows freeing them takes ~15 ms at 10M rows) */
static void *ppml_free_loaded(void *arg)
{
    stata_data_free((stata_data *)arg);
    return NULL;
}

/* ========================================================================
 * Main PPML regression
 * ======================================================================== */

ST_retcode do_ppml_regression(int argc, char *argv[])
{
    ST_int K, G, N_orig, N, in1, in2;
    ST_retcode output_rc = 0;
    ST_int sample_var_idx = 0;
    int sample_prefilled = 0;  /* the sample output is the marker (see STEP 5) */
    ST_int k, g, i, j, idx;
    ST_double val;
    ST_int verbose;
    ST_int num_singletons;
    ST_int *mask = NULL;
    PPMLFactorData *factors = NULL;
    /* What the load and the sample selection learn about the factors, for
     * the steps after them (hdfe_sample.h) */
    HDFE_FactorOrder fe_order[10];
    HDFE_Singletons fe_sing;
    /* The selection's count of the rows every level has left, from which
     * the factors are built when many rows are dropped: this function's
     * until fe_sing takes them */
    ST_int **selection_left = NULL;
    memset(fe_order, 0, sizeof(fe_order));
    memset(&fe_sing, 0, sizeof(fe_sing));
    char scalar_name[64];
    double t_start, t_load, t_remap, t_singleton, t_dof, t_irls, t_vce;
    double t_prep = 0.0, t_final = 0.0; /* IRLS begins; the final solve ends */
    double t_setup = 0.0, t_simplex = 0.0, t_relu = 0.0; /* before, between and after the separation checks */
    ST_int mobility_groups = 1;
    ST_int df_a = 0;
    ST_int num_threads;

    /* Data arrays */
    ST_double *data = NULL;     /* N x K matrix (column-major) */
    ST_int *cluster_ids = NULL;
    ST_int num_clusters = 0;
    perm_idx_t *obs_map = NULL;

    /* Heap state released at ppml_cleanup; every error path leaves through it */
    ctools_filtered_data filtered;
    ctools_filtered_data_init(&filtered);
    /* the loaded columns while release_thread frees them (joined at
     * ppml_cleanup) */
    stata_data released;
    pthread_t release_thread;
    int releasing = 0;
    ST_double *weights = NULL, *offset_arr = NULL, *data_compact = NULL;
    ST_double *w_user_compact = NULL, *offset_compact = NULL;
    double *cluster_raw_values = NULL;
    int *load_column = NULL;  /* see STEP 1 */
    ST_double *mu = NULL, *eta = NULL, *irls_w = NULL, *z_orig = NULL, *aug_copy = NULL;
    ST_double *xtx = NULL, *xty = NULL, *irls_beta = NULL, *inv_xx = NULL;
    ST_int *sep_m = NULL;
    ST_double *xb_work = NULL, *fe_work = NULL;
    dd_real *xty_dd = NULL;
    ST_double *stdev_x = NULL, *origin_x = NULL;
    ST_int *irls_keep_idx = NULL;
    ST_double *xtx_k = NULL;
    ST_double *xty_k = NULL;
    ST_double *beta_k = NULL;
    ST_double *inv_xx_k = NULL;
    ST_int *is_collinear = NULL;
    ST_int *keep_idx = NULL;
    ST_double *beta_final = NULL;
    ST_double *inv_xx_final = NULL;
    ST_double *V_keep = NULL;
    ST_double *xtx_keep = NULL;
    ST_double *xty_keep = NULL;
    ST_double *w_reg = NULL;
    ST_double *means_x = NULL;
    ST_double *inv_xx_ext = NULL;
    ST_double *vce_resid = NULL;
    ST_double *V_ext = NULL;
    ST_double *separation_certificate = NULL;
    ST_double *previous_working = NULL;
    ST_double *irls_w_next = NULL; /* ppml_irls_io.irls_w_next */
    dd_real *normal_xtx = NULL, *normal_xty = NULL; /* ppml_irls_io's */
    /* what the projections share once the sample is final (STEP 8b on) */
    ppml_projection kept = {NULL, 0, 0, 0, 0.0, 0.0};
    ST_double *eta_refit = NULL, *eta_refit_prev = NULL, *beta_prev = NULL;

    (void)argc;
    (void)argv;

    PPML_Options configuration;
    ppml_read_options(&configuration);
    const PPML_Options *options = &configuration;
    output_rc = ctools_scal_save("__cppmlhdfe_api", 3);
    if (output_rc) return output_rc;
    t_start = get_time_sec();

    in1 = SF_in1();
    in2 = SF_in2();

    cppmlhdfe_input input;
    ST_retcode input_rc = cppmlhdfe_read_input(&input);
    if (input_rc) return input_rc;
    K = input.K;
    G = input.G;
    verbose = input.verbose;
    ST_int maxiter = input.maxiter;
    ST_int vcetype = input.vcetype;
    ST_int cluster_terms = input.cluster_terms;
    /* In a clustered fit the logical terms are bitmasks. Only their
     * marginal columns cross the SPI. Conley keeps its coordinate slots. */
    ST_int cluster_cols = cluster_terms;
    ST_int cluster_fe[10] = {0}, cluster_counts[10] = {0};
    if (vcetype == 2) {
        cluster_cols = 0;
        for (ST_int mask = cluster_terms; mask; mask >>= 1) cluster_cols++;
    }
    ST_int has_weights = input.has_weights;
    ST_int weight_type = input.weight_type;
    ST_int has_offset = input.has_offset;
    ST_int irls_maxiter = input.irls_maxiter;
    ST_int dof_adjust_type = input.dof_adjust_type;
    ST_int dof_flags = input.dof_flags;
    ST_int keep_singletons = input.keep_singletons;
    ST_int check_fe = input.check_fe;
    ST_int check_relu = input.check_relu;
    ST_double tolerance = input.tolerance;
    ST_double irls_tol = input.irls_tol;
    ST_int slope_only[10], slope_idx[10];
    memcpy(slope_only, input.slope_only, sizeof(slope_only));
    memcpy(slope_idx, input.slope_idx, sizeof(slope_idx));

    /* Validation */
    if (G < 1 || G > 10) {
        SF_error("cppmlhdfe: invalid number of FE groups (must be 1-10)\n");
        return 198;
    }
    if (K < 2) {
        SF_error("cppmlhdfe: need at least depvar and one indepvar (K < 2)\n");
        return 198;
    }

    /* Determine threads */
#ifdef _OPENMP
    num_threads = ctools_get_max_threads();
    if (num_threads > K) num_threads = K;
    if (num_threads < 1) num_threads = 1;
#else
    num_threads = 1;
#endif

    /* ================================================================
     * STEP 1: Data loading
     * varlist: depvar indepvars... fe1..feG [cluster] [weight] [offset]
     * ================================================================ */
    ST_int total_vars = K + G + cluster_cols + (has_weights ? 1 : 0) + (has_offset ? 1 : 0);

    /* var_indices: the variables to load; load_column[i]: the column of
     * filtered.data that holds the plugin's variable i + 1 */
    int *var_indices = (int *)malloc(total_vars * sizeof(int));
    load_column = (int *)malloc(total_vars * sizeof(int));
    if (!var_indices || !load_column) {
        free(var_indices);
        SF_error("cppmlhdfe: memory allocation failed\n");
        output_rc = 920;
        goto ppml_cleanup;
    }
    /* Keep the logical effect index separate from its physical column.
     * Several indicators may share the same source before the effects. */
    ST_double fv_spec = 0;
    const int use_fv = K > 1 && !SF_scal_use("__cppmlhdfe_fvspec", &fv_spec) && fv_spec == 1;
    int n_load = 0;
    for (i = 0; i < total_vars; i++) {
        ST_double pos = 0;
        const ST_int dim = i - K - G;
        if (use_fv && i > 0 && i < K) {
            if (SF_mat_el("__cppmlhdfe_fvsrc", 1, i, &pos) != 0 ||
                !(pos >= 0 && pos < i && pos == floor(pos))) {
                free(var_indices);
                output_rc = 198;
                goto ppml_cleanup;
            }
            if (pos) {
                load_column[i] = load_column[(int)pos];
                continue;
            }
        } else if (vcetype == 2 && dim >= 0 && dim < cluster_cols) {
            snprintf(scalar_name, sizeof(scalar_name), "__cppmlhdfe_cl_fe_%d", (int)dim + 1);
            if (!SF_scal_use(scalar_name, &pos) && pos >= 1 && pos <= G && pos == floor(pos)) {
                cluster_fe[dim] = (ST_int)pos;
                load_column[i] = load_column[K + (int)pos - 1];
                continue;
            }
        }
        var_indices[n_load] = i + 1;
        load_column[i] = n_load++;
    }

    /* __cppmlhdfe_marker_all: the wrapper's marker is 1 on every observation
     * (no if, in or weight; not a separation refit), so it need not be read;
     * 2, it is not filled yet and the load writes the 1s */
    ST_double marker_all = 0;
    if (!input.touse || SF_scal_use("__cppmlhdfe_marker_all", &marker_all) != 0) marker_all = 0;
    int load_flags = CTOOLS_LOAD_NO_SORT_ORDER |
        (marker_all >= 1 ? CTOOLS_LOAD_SKIP_IF : input.touse ? CTOOLS_LOAD_MARKER : CTOOLS_LOAD_CHECK_IF) |
        (marker_all == 2 ? CTOOLS_LOAD_FILL_MARKER : 0);
    stata_retcode load_rc = ctools_data_load(&filtered, var_indices, n_load, 0, 0, load_flags);
    free(var_indices);

    if (load_rc != STATA_OK) {
        ctools_filtered_data_free(&filtered);
        free(load_column);
        SF_error("cppmlhdfe: parallel data load failed\n");
        return ctools_stata_rc(load_rc);
    }
    if (marker_all == 2 && (output_rc = ctools_scal_save("__cppmlhdfe_marker_filled", 1.0)))
        goto ppml_cleanup;

    ST_double screen_requested = 0;
    if (input.touse && SF_scal_use("__cppmlhdfe_screen", &screen_requested) == 0 && screen_requested == 1) {
        double start = get_time_sec();
        output_rc = hdfe_screen_missing(&filtered, SF_nvars());
        if (!output_rc) output_rc = ctools_scal_save("_cppmlhdfe_time_screen", get_time_sec() - start);
        if (output_rc) goto ppml_cleanup;
    }

    N_orig = (ST_int)filtered.data.nobs;
    obs_map = filtered.obs_map;
    filtered.obs_map = NULL;  /* obs_map is now owned by this command */

    if (N_orig <= 0) {
        SF_error("cppmlhdfe: no observations\n");
        output_rc = 2000;
        goto ppml_cleanup;
    }

    t_load = get_time_sec();

    /* Allocate working arrays */
    factors = (PPMLFactorData *)calloc(G, sizeof(PPMLFactorData));
    data = (ST_double *)malloc((size_t)N_orig * K * sizeof(ST_double));

    if (has_weights) {
        weights = (ST_double *)malloc(N_orig * sizeof(ST_double));
    }

    if (has_offset) {
        offset_arr = (ST_double *)malloc(N_orig * sizeof(ST_double));
    }

    if (!factors || !data || (has_weights && !weights) || (has_offset && !offset_arr)) {
        SF_error("cppmlhdfe: memory allocation failed\n");
        output_rc = 920;
        goto ppml_cleanup;
    }

    int negative_outcome = 0;
    /* Copy numeric data to column-major. With __cppmlhdfe_fvspec, regressor
     * k (column k) holds a factor variable when entry k of __cppmlhdfe_fvlev
     * is a level (>= 0): it becomes 1 where the variable equals it, 0
     * elsewhere, the doubles fvrevar's indicator holds (the ado's
     * _ctools_fvnative builds the i.f terms this way) */
    {
        ST_double *fv_level = NULL;
        if (use_fv) {
            fv_level = (ST_double *)malloc((size_t)K * sizeof(ST_double));
            if (!fv_level) { output_rc = 920; goto ppml_cleanup; }
            fv_level[0] = -1;
            for (k = 1; k < K; k++) {
                if (SF_mat_el("__cppmlhdfe_fvlev", 1, k, &fv_level[k]) != 0 ||
                    !(fv_level[k] >= -1 && fv_level[k] == floor(fv_level[k]))) {
                    free(fv_level);
                    SF_error("cppmlhdfe: invalid factor-variable specification\n");
                    output_rc = 198; goto ppml_cleanup;
                }
            }
            if ((output_rc = ctools_scal_save("__cppmlhdfe_fvdone", 1.0))) {
                free(fv_level);
                goto ppml_cleanup;
            }
        }
        for (k = 0; k < K; k++) {
            double *src = filtered.data.vars[load_column[k]].data.dbl;
            double *dst = &data[(size_t)k * N_orig];
            const double level = fv_level ? fv_level[k] : -1.0;
            if (level >= 0) {
                ST_int r;
                #pragma omp parallel for schedule(static) if (N_orig > 100000)
                for (r = 0; r < N_orig; r++) dst[r] = src[r] == level ? 1.0 : 0.0;
            }
            else if (k == 0) negative_outcome = ppml_copy_outcome(dst, src, N_orig);
            else ppml_copy_rows(dst, src, N_orig);
        }
        free(fv_level);
    }

    /* Copy weights */
    if (has_weights) {
        ST_int weight_pos = load_column[K + G + cluster_cols];
        ppml_copy_rows(weights, filtered.data.vars[weight_pos].data.dbl, N_orig);
    }

    /* Copy offset */
    if (has_offset) {
        ST_int offset_pos = load_column[K + G + cluster_cols + (has_weights ? 1 : 0)];
        ppml_copy_rows(offset_arr, filtered.data.vars[offset_pos].data.dbl, N_orig);
    }

    /* Validate y >= 0 (found by its copy); r(459), as ppmlhdfe's
     * "y must be greater than or equal to zero" */
    if (negative_outcome) {
        SF_error("cppmlhdfe: dependent variable must be greater than or equal to zero\n");
        output_rc = 459;
        goto ppml_cleanup;
    }

    /* FE variables to 1-based levels in order of first appearance, each in
     * parallel row blocks; the load also notes the rows alone in a level */
    ST_retcode remap_rc;
    {
        const ST_double *fe_values[10];
        for (g = 0; g < G; g++) fe_values[g] = filtered.data.vars[load_column[K + g]].data.dbl;
        remap_rc = hdfe_load_factors_ordered(factors, fe_order, G, fe_values, N_orig);
    }

    /* Save cluster raw values (vce(conley): the coordinates, time and panel)
     * before freeing filtered data */
    if (vcetype == 2 || vcetype == 4) {
        cluster_raw_values = malloc((size_t)N_orig * cluster_cols * sizeof(double));
        if (cluster_raw_values) {
            for (ST_int term = 0; term < cluster_cols; term++)
                memcpy(cluster_raw_values + (size_t)term * N_orig,
                       filtered.data.vars[load_column[K + G + term]].data.dbl,
                       N_orig * sizeof(double));
        }
    }

    /* Free filtered data, keep obs_map */
    released = filtered.data;
    releasing = pthread_create(&release_thread, NULL, ppml_free_loaded, &released) == 0;
    if (releasing) stata_data_init(&filtered.data);
    else stata_data_free(&filtered.data);

    if (remap_rc) {
        SF_error("cppmlhdfe: FE remapping failed\n");
        output_rc = remap_rc;
        goto ppml_cleanup;
    }

    t_remap = get_time_sec();

    /* ================================================================
     * STEP 2: Singleton removal
     * ================================================================ */
    ST_int num_separated = 0;
    ST_int *selection_levels[10];
    ST_int selection_nlevels[10];
    for (g = 0; g < G; g++) {
        selection_levels[g] = factors[g].levels;
        selection_nlevels[g] = factors[g].num_levels;
    }
    /* When the load found no row alone in a level and every level has a
     * positive outcome, the selection has nothing to drop: one pass says so
     * and its counts are not built */
    ST_int selection_rc = 0;
    num_singletons = 0;
    N = N_orig;
    {
        ST_int single_rows[10];
        for (g = 0; g < G; g++) single_rows[g] = fe_order[g].rows.num_single;
        if (!ppml_fe_sample_is_whole(data, selection_levels, selection_nlevels, single_rows, G,
                                     N_orig, slope_only, keep_singletons,
                                     check_fe && !keep_singletons)) {
            /* the mask of the rows kept is needed only here and where rows
             * were dropped */
            mask = (ST_int *)malloc((size_t)N_orig * sizeof(ST_int));
            if (!mask) {
                selection_rc = -1;
            } else {
                #pragma omp parallel for schedule(static) if (N_orig > 200000)
                for (i = 0; i < N_orig; i++) mask[i] = 1;
                /* A refit after a separation drop counts singletons in
                 * fweights, as ppmlhdfe's reload of the HDFE does; the
                 * first pass counts rows, as its screen, whether or not
                 * fe is in separation() */
                ST_double refit_scales = 0;
                SF_scal_use("__cppmlhdfe_scale_fixed", &refit_scales);
                const ST_double *single_fw =
                    (has_weights && weight_type == 2 && refit_scales != 0) ? weights : NULL;
                selection_rc = ppml_select_fe_sample_counted_fw(data, selection_levels,
                    selection_nlevels, G, N_orig, mask, &num_singletons, &num_separated,
                    slope_only, keep_singletons, check_fe && !keep_singletons, single_fw,
                    &selection_left);
                N = 0;
                #pragma omp parallel for schedule(static) reduction(+ : N) if (N_orig > 200000)
                for (i = 0; i < N_orig; i++) N += mask[i] != 0;
            }
        }
    }
    /* Separation by two fixed effects between them (ppml_pair_separated):
     * the rows the ReLU check is for, found exactly and before it, so it
     * runs with separation(relu). Every pair of effects with an intercept,
     * each on the rows the others left; the rows found leave the sample, so
     * the screen above runs again on what is left (with fweights it then
     * counts singletons in them, as after any separation drop), until a
     * round of pairs finds nothing. */
    ST_int pair_separated = 0;
    /* every effect has an intercept and no slope, and the pairs were run */
    int pairs_checked = 0;
    if (!selection_rc && check_relu && G >= 2 && N > 0) {
        pairs_checked = 1;
        for (g = 0; g < G; g++)
            if (slope_only[g]) pairs_checked = 0;
        /* tagsep() and zvarname() take these rows too: the certificate is
         * a + b on them (a whole number), and zero on the rows left when the
         * ReLU check finds no more */
        const int tagged = options->tag_idx || options->certificate_idx;
        ST_double *pair_z = tagged ? (ST_double *)calloc((size_t)N_orig, sizeof(ST_double)) : NULL;
        if (tagged && !pair_z) selection_rc = -1;
        while (!selection_rc) {
            ST_int round = ppml_pairs_separated(data, selection_levels, selection_nlevels,
                                                slope_only, G, N_orig, mask, pair_z);
            if (round > 0 && !mask) {
                /* the first rows to leave the sample: it needs its mask */
                mask = (ST_int *)malloc((size_t)N_orig * sizeof(ST_int));
                if (!mask) {
                    selection_rc = -1;
                    break;
                }
                #pragma omp parallel for schedule(static) if (N_orig > 200000)
                for (i = 0; i < N_orig; i++) mask[i] = 1;
                round = ppml_pairs_separated(data, selection_levels, selection_nlevels,
                                             slope_only, G, N_orig, mask, pair_z);
            }
            if (round < 0) selection_rc = -1;
            if (selection_rc || !round) break;
            pair_separated += round;
            if (selection_left) hdfe_singletons_counted(NULL, selection_left, G);  /* frees them */
            selection_left = NULL;
            ST_int more_singletons = 0, more_separated = 0;
            selection_rc = ppml_select_fe_sample_counted_fw(data, selection_levels,
                selection_nlevels, G, N_orig, mask, &more_singletons, &more_separated,
                slope_only, keep_singletons, check_fe && !keep_singletons,
                (has_weights && weight_type == 2) ? weights : NULL, &selection_left);
            num_singletons += more_singletons;
            num_separated += more_separated;
        }
        if (pair_separated && !selection_rc) {
            N = 0;
            #pragma omp parallel for schedule(static) reduction(+ : N) if (N_orig > 200000)
            for (i = 0; i < N_orig; i++) N += mask[i] != 0;
            for (i = 0; i < N_orig && tagged && !output_rc; i++) {
                if (!(pair_z[i] > 0)) continue;
                if (options->tag_idx)
                    output_rc = SF_vstore(options->tag_idx, (ST_int)obs_map[i], 1.0);
                if (!output_rc && options->certificate_idx)
                    output_rc = SF_vstore(options->certificate_idx, (ST_int)obs_map[i], pair_z[i]);
            }
        }
        free(pair_z);
        if (output_rc) goto ppml_cleanup;
    }
    /* ppmlhdfe counts the initial FE screen as singleton removal. Explicit
     * regressor/rectifier separation is reported separately, and with it
     * the rows two effects separate. */
    num_singletons += num_separated;
    num_separated = pair_separated;
    if (selection_rc || N == 0 || ((vcetype == 2 || vcetype == 4) && !cluster_raw_values)) {
        if (selection_rc || N > 0) {
            SF_error("cppmlhdfe: sample selection allocation failed\n");
            output_rc = 920;
        } else {
            SF_error("cppmlhdfe: no observations remain after singleton/separation removal\n");
            output_rc = 2001;
        }
        goto ppml_cleanup;
    }
    /* reghdfe's note, as ppmlhdfe shows it: on the first fit the screen
     * also drops observations separated by a fixed effect (with the HDFE
     * object's verbosity); a refit after separation drops new singletons
     * (with the command's) */
    {
        ST_double first_fit_scales = 0;
        SF_scal_use("__cppmlhdfe_scale_fixed", &first_fit_scales);
        int first_fit = first_fit_scales == 0;
        double note_verbose = first_fit ? ppml_option("hdfe_verbose", verbose) : verbose;
        if (num_singletons > 0 && !keep_singletons && note_verbose > -1) {
            char msg[200];
            if (first_fit && check_fe)
                snprintf(msg, sizeof(msg), "(dropped %d observations that are either singletons or "
                         "separated by a fixed effect)\n", (int)num_singletons);
            else
                snprintf(msg, sizeof(msg), "(dropped %d singleton observations)\n", (int)num_singletons);
            SF_display(msg);
        }
        if (pair_separated > 0 && verbose > -1) {
            char msg[200];
            snprintf(msg, sizeof(msg), "(dropped %d observation%s separated by two fixed effects)\n",
                     (int)pair_separated, pair_separated > 1 ? "s" : "");
            SF_display(msg);
        }
    }

    t_singleton = get_time_sec();

    /* ================================================================
     * STEP 3-4: Build HDFE state on the retained rows, then count the
     * absorbed degrees of freedom from its factors
     * ================================================================ */
    cleanup_ppml_state();
    g_ppml_state = (HDFE_State *)calloc(1, sizeof(HDFE_State));
    if (!g_ppml_state) {
        output_rc = 920;
        goto ppml_cleanup;
    }

    g_ppml_state->K = K;
    g_ppml_state->in1 = in1;
    g_ppml_state->in2 = in2;
    g_ppml_state->maxiter = maxiter;
    g_ppml_state->tolerance = tolerance;
    g_ppml_state->verbose = verbose;
    g_ppml_state->num_threads = num_threads;
    g_ppml_state->factors_initialized = 1;
    g_ppml_state->has_weights = 1;  /* IRLS always uses weights */
    g_ppml_state->weight_type = 1;  /* Treat as aweight for CG solver */
    g_ppml_state->weights = NULL;
    g_ppml_state->sum_weights = 0.0;

    /* Factors on the retained rows: levels renumbered 1..num_levels, with
     * zeroed weighted counts for the IRLS weights set later. The loaded
     * levels are already in order of first appearance: with no row dropped
     * they are the factors' as they are (factors[g].levels is then NULL),
     * with a few dropped they are shifted in place, from the list of those
     * rows made here out of the mask, and with many dropped the new numbers
     * and the rows per level follow from the selection's counts */
    ST_retcode factor_rc = 0;
    /* no step here reads the rows per level, so they stay uncounted
     * (counts_pending): the solves read weighted counts, which follow the
     * IRLS weights */
    ST_int counts_pending = 0;
    if (N < N_orig)
        factor_rc = hdfe_singletons_from_keep(&fe_sing, selection_levels, selection_nlevels, G,
                                              N_orig, mask, N_orig - N);
    /* fe_sing takes the counts, or frees them when it has no use for them */
    hdfe_singletons_counted(factor_rc ? NULL : &fe_sing, selection_left, G);
    selection_left = NULL;
    if (!factor_rc)
        factor_rc = hdfe_build_factors_ordered(g_ppml_state, G, factors, fe_order,
                                               N < N_orig ? &fe_sing : NULL, N_orig, NULL, 1,
                                               &counts_pending);
    fe_sing.keep = NULL;  /* the mask stays this function's */
    if (factor_rc) {
        output_rc = factor_rc;
        goto ppml_cleanup;
    }

    /* Levels left after selection; mobility groups of the first pair */
    for (g = 0; g < G; g++)
        factors[g].num_levels = g_ppml_state->factors[g].num_levels;
    ctools_compute_hdfe_dof(g_ppml_state->factors, G, N, dof_adjust_type, &df_a, &mobility_groups);
    g_ppml_state->df_a = df_a;
    g_ppml_state->mobility_groups = mobility_groups;
    /* the components of the first two effects' levels, which the count of
     * redundant coefficients in STEP 11 asks for again */
    const ST_int first_pair_groups =
        G >= 2 && dof_adjust_type != 1
            ? mobility_groups - (G > 2 && (dof_adjust_type == 0 || dof_adjust_type == 3) ? G - 2 : 0)
            : -1;

    t_dof = get_time_sec();

    /* ================================================================
     * STEP 5: Compact data (remove singleton rows)
     * ================================================================ */
    if (N == N_orig) {
        /* No row was dropped: the loaded arrays are the sample as they are. */
        w_user_compact = weights;
        offset_compact = offset_arr;
    } else {
        data_compact = (ST_double *)malloc((size_t)N * K * sizeof(ST_double));

        if (has_weights) w_user_compact = (ST_double *)malloc(N * sizeof(ST_double));
        if (has_offset) offset_compact = (ST_double *)malloc(N * sizeof(ST_double));

        if (!data_compact || (has_weights && !w_user_compact) || (has_offset && !offset_compact)) {
            output_rc = 920;
            goto ppml_cleanup;
        }

        /* Compact data columns: each column is its own pass over the rows */
        #pragma omp parallel for schedule(dynamic, 1) if (K > 1 && (size_t)N_orig * (size_t)K > 200000)
        for (k = 0; k < K; k++)
            hdfe_compact_columns(data + (size_t)k * N_orig, N_orig, 1, mask,
                                 data_compact + (size_t)k * N, N);

        /* Compact weights */
        if (has_weights) {
            idx = 0;
            for (i = 0; i < N_orig; i++) {
                if (mask[i]) w_user_compact[idx++] = weights[i];
            }
        }

        /* Compact offset */
        if (has_offset) {
            idx = 0;
            for (i = 0; i < N_orig; i++) {
                if (mask[i]) offset_compact[idx++] = offset_arr[i];
            }
        }

        free(data);
        data = data_compact;
        data_compact = NULL;
        if (weights) free(weights);
        if (offset_arr) free(offset_arr);
    }
    weights = NULL;
    offset_arr = NULL;

    /* The IRLS weights of zero outcomes fall without bound: a residual the
     * iteration on the rows brings to the rounding floor is convergence
     * whatever their range, as ppmlhdfe takes it, unless the user's weights
     * alone span a range that could hide an effect (see hdfe_solver.h) */
    g_ppml_state->floor_any_weight_span =
        !(w_user_compact && hdfe_weight_span_too_wide(w_user_compact, N));

    /* A wrapper that passes its sample marker as the sample output (1 on
     * every loaded row) sets __cppmlhdfe_sample_prefilled: the rows dropped
     * here and the separated rows of a refit are then cleared in it, one
     * store per dropped row, where a separate sample variable takes one
     * store per kept row and a fill in Stata. __cppmlhdfe_marked tells the
     * wrapper that the marker was updated. */
    if (SF_scal_use("__cppmlhdfe_sample_idx", &val) == 0) sample_var_idx = (ST_int)val;
    {
        ST_double prefilled = 0;
        sample_prefilled = input.touse && sample_var_idx == SF_nvars() &&
            SF_scal_use("__cppmlhdfe_sample_prefilled", &prefilled) == 0 && prefilled == 1.0;
    }
    if (sample_prefilled) {
        for (i = 0; i < N_orig && !output_rc && N < N_orig; i++)
            if (!mask[i]) output_rc = SF_vstore(sample_var_idx, (ST_int)obs_map[i], 0.0);
        if (!output_rc) output_rc = ctools_scal_save("__cppmlhdfe_marked", 1.0);
        if (output_rc) goto ppml_cleanup;
    }

    /* Compact all row identities with exactly the same original-row mask.
     * After this point every array, including clusters and obs_map, has N rows. */
    idx = 0;
    for (i = 0; i < N_orig && N < N_orig; i++) {
        if (mask[i]) {
            obs_map[idx] = obs_map[i];
            if (cluster_raw_values) {
                for (ST_int term = 0; term < cluster_cols; term++)
                    cluster_raw_values[(size_t)term * N_orig + idx] =
                        cluster_raw_values[(size_t)term * N_orig + i];
            }
            idx++;
        }
    }
    free(mask);
    mask = NULL;

    /* ================================================================
     * STEP 7: Allocate IRLS arrays and HDFE buffers
     * ================================================================ */
    mu = (ST_double *)malloc(N * sizeof(ST_double));
    eta = (ST_double *)malloc(N * sizeof(ST_double));
    irls_w = (ST_double *)malloc(N * sizeof(ST_double));
    g_ppml_state->weights = irls_w;  /* owned by the HDFE state from here on */
    /* z_orig: saves pre-partialled working depvar for FE reconstruction.
     * aug_copy: [z, X1, ..., Xk] for CG partialling (modified in place),
     * and one more column: after the final solve the sandwich reads the
     * partialled regressors where they are, followed by a column of ones
     * (STEP 11), which needs that column when no regressor was dropped. It
     * is not touched before, nor at all without a sandwich. */
    ST_int K_x = K - 1;
    ST_int K_aug = K_x + 1;  /* working depvar + X vars */
    z_orig = (ST_double *)malloc(N * sizeof(ST_double));
    aug_copy = (ST_double *)malloc((size_t)N * ((size_t)K_aug + 1) * sizeof(ST_double));

    /* Pre-allocate IRLS working buffers (reused across iterations) */
    xtx = (ST_double *)malloc(K_x * K_x * sizeof(ST_double));
    xty = (ST_double *)malloc(K_x * sizeof(ST_double));
    irls_beta = (ST_double *)malloc(K_x * sizeof(ST_double));
    inv_xx = (ST_double *)malloc(K_x * K_x * sizeof(ST_double));
    sep_m = (ST_int *)malloc(N * sizeof(ST_int));
    xb_work = (ST_double *)malloc(N * sizeof(ST_double));
    fe_work = (ST_double *)malloc(N * sizeof(ST_double));

    if (!mu || !eta || !irls_w || !z_orig || !aug_copy ||
        !xtx || !xty || !irls_beta || !inv_xx || !sep_m || !xb_work || !fe_work) {
        output_rc = 920;
        goto ppml_cleanup;
    }

    /* Continuous FE loadings follow the same compact sample as y and X. */
    for (g = 0; g < G; g++) {
        if (!slope_only[g]) continue;
        FE_Factor *f = &g_ppml_state->factors[g];
        f->slope = malloc((size_t)N*sizeof(*f->slope));
        if (!f->slope) {
            /* Allocation failure uses the common path once IRLS owns weights. */
            output_rc = 920;
            break;
        }
        f->has_intercept = 0;
        f->num_slopes = 1;
        for (j = 0; j < G; j++) {
            FE_Factor *intercept = &g_ppml_state->factors[j];
            if (!slope_only[j] && f->num_levels == intercept->num_levels &&
                !memcmp(f->levels, intercept->levels, (size_t)N*sizeof(ST_int))) {
                f->slope_center = calloc((size_t)f->num_levels, sizeof(ST_double));
                if (!f->slope_center) output_rc = 920;
                break;
            }
        }
        if (output_rc) break;
        for (i = 0; i < N; i++) {
            ST_retcode read_rc = SF_vdata(slope_idx[g], (ST_int)obs_map[i], &f->slope[i]);
            if (read_rc) { output_rc = read_rc; break; }
        }
        if (output_rc) break;
    }

    /* Allocate HDFE buffers (max_columns=K_aug); the CG vectors only when an
     * iteration on the rows asks for them */
    if (ctools_hdfe_alloc_buffers_lazy(g_ppml_state, K_aug) != 0) {
        output_rc = 920;
        goto ppml_cleanup;
    }

    if (output_rc) goto ppml_cleanup;
    /* ================================================================
     * STEP 8: Initialize IRLS
     * Initialize eta from OLS of log(max(y,1)) on X with unit weights
     * ================================================================ */
    ST_double *y = data;  /* First column of data */
    ST_double *X = data + N;  /* Columns 1..K-1 */

    /* Standardize by sample stdev before IRLS. Retain the reference's 1e-3
     * regressor scale floor, but keep response scaling invariant even for
     * very small outcomes. */
    ST_double stdev_y = 1.0;
    stdev_x = (ST_double *)malloc(K_x * sizeof(ST_double));
    origin_x = calloc((size_t)K_x + 1, sizeof(*origin_x));
    if (!stdev_x || !origin_x) { output_rc = 920; goto ppml_cleanup; }
    {
        /* Center before squaring: E[x^2]-E[x]^2 loses all precision when
         * the mean is large relative to the within-sample variation. */
        /* Every column's mean and standard deviation come from sums over
         * fixed blocks of its rows (ppml_column_scale), with every thread on
         * the rows whatever the number of columns; what is stored or
         * reported for a column follows below, in column order. */
        ST_double *column_mean = (ST_double *)malloc(((size_t)K_x + 1) * sizeof(ST_double));
        ST_double *column_sd = (ST_double *)malloc(((size_t)K_x + 1) * sizeof(ST_double));
        ST_double y_min_positive = DBL_MAX;
        if (!column_mean || !column_sd) {
            free(column_mean); free(column_sd);
            output_rc = 920; goto ppml_cleanup;
        }
        for (ST_int column_index = 0; column_index <= K_x && !output_rc; column_index++) {
            const ST_double *column = column_index == 0 ? y : X + (size_t)(column_index - 1) * N;
            output_rc = ppml_column_scale(column, N, &column_mean[column_index], &column_sd[column_index],
                                          column_index == 0 ? &y_min_positive : NULL);
        }
        if (output_rc) {
            free(column_mean); free(column_sd);
            goto ppml_cleanup;
        }
        for (k = -1; k < K_x; k++) {
            ST_double *column = k < 0 ? y : X + (size_t)k * N;
            const ST_double mean = column_mean[k + 1];
            ST_double sd = column_sd[k + 1];
            /* The response scale must not change the fit or trigger spurious
             * separation for small positive outcomes. */
            if (k < 0) {
                /* ppmlhdfe's warning, on the scale it standardizes y by
                 * (the sample standard deviation, at least 1e-3) */
                ST_double first_fit_scales = 0;
                SF_scal_use("__cppmlhdfe_scale_fixed", &first_fit_scales);
                if (options->standardize && first_fit_scales == 0 && verbose > -1) {
                    ST_double scaled = y_min_positive / fmax(sd, 1e-3);
                    if (y_min_positive < DBL_MAX && scaled <= 1e-6) {
                        char number[48], msg[160];
                        ppml_format_small_g(number, sizeof(number), scaled);
                        snprintf(msg, sizeof(msg),
                                 "warning: dependent variable takes very low values after standardizing (%s)\n",
                                 number);
                        SF_error(msg);
                    }
                }
                stdev_y = sd > 0.0 ? sd : fmax(fabs(mean), 1e-3);
                sd = stdev_y;
            } else {
                sd = fmax(sd, 1e-3);
                stdev_x[k] = sd;
            }
            if(!options->standardize) {
                sd=1;
                if(k<0)stdev_y=1;else stdev_x[k]=1;
            }
            ST_double fixed_scales = 0;
            SF_scal_use("__cppmlhdfe_scale_fixed", &fixed_scales);
            if (fixed_scales) {
                SF_mat_el("__cppmlhdfe_input_scales", 1, k+2, &sd);
                if (k < 0) stdev_y = sd; else stdev_x[k] = sd;
            } else if ((output_rc = ctools_mat_store("__cppmlhdfe_input_scales", 1, k+2, sd))) {
                free(column_mean); free(column_sd);
                goto ppml_cleanup;
            }
            /* A translated regressor in an intercept-only projection
             * loses precision in every weighted demeaning pass. Shift it
             * once before division. Retained bootstrap designs must stay
             * in their original coordinates for the replicate intercepts. */
            ST_double origin = 0;
            if (k >= 0 && G == 1 && !slope_only[0] && !cppmlhdfe_boot_retain_requested &&
                g_ppml_state->factors[0].num_levels == 1 && column_sd[k+1] > 0 &&
                fabs(mean) > 100 * column_sd[k+1]) {
                origin = mean;
                origin_x[k] = origin / sd;
            }
            #pragma omp parallel for schedule(static) if (N > 100000)
            for (i = 0; i < N; i++) column[i] = (column[i] - origin) / sd;
        }
        free(column_mean); free(column_sd);
    }

    /* The ReLU certificate when its variable is asked for (d() and the saved
     * effects later reuse it), and the previous working variable, which only
     * inexact partialling reads */
    if (check_relu && options->certificate_idx) {
        separation_certificate = calloc((size_t)N, sizeof(double));
        if (!separation_certificate) { output_rc = 920; goto ppml_cleanup; }
    }
    if (!options->exact_partial) {
        previous_working = calloc((size_t)N, sizeof(double));
        if (!previous_working) { output_rc = 920; goto ppml_cleanup; }
    }
    /* From here to the end of the fit the factors stay as they are and only
     * the weights change: the separation screens and every projection share
     * one plan (a fit without one, when memory is short, only repeats the
     * plan's work every time). */
    kept.plan = hdfe_coef_plan_create();
    t_setup = get_time_sec();
    int simplex_clear = 0;
    if(options->check_simplex) {
        /* aug_copy is free until the pre-pass: the screen's columns are there */
        int nsep=ppml_simplex_ex2(options, g_ppml_state,y,X,w_user_compact,weight_type,NULL,N,K_x,sep_m,
                                  kept.plan, aug_copy, &simplex_clear);
        if(nsep<0){SF_error("cppmlhdfe: simplex separation detection failed\n");output_rc=-nsep;goto ppml_cleanup;}
        if(nsep) {
            if (verbose > -1) {
                char msg[128];
                snprintf(msg, sizeof(msg), "(simplex method dropped %d separated observation%s)\n",
                         nsep, nsep > 1 ? "s" : "");
                SF_display(msg);
            }
            sample_var_idx=(int)ppml_option("sample_idx",0);
            for(i=0;i<N && !output_rc;i++) {
                if(sample_prefilled){if(sep_m[i])output_rc=SF_vstore(sample_var_idx,(int)obs_map[i],0);}
                else if(!sep_m[i])output_rc=SF_vstore(sample_var_idx,(int)obs_map[i],1);
            }
            if(!output_rc)output_rc=ctools_scal_save("__cppmlhdfe_refit",1);
            if(!output_rc)output_rc=ctools_scal_save("__cppmlhdfe_num_singletons",num_singletons);
            if(!output_rc)output_rc=ctools_scal_save("__cppmlhdfe_num_separated",num_separated+nsep);
            goto ppml_cleanup;
        }
    }
    t_simplex = get_time_sec();
    ST_int relu_iterations = 0;
    /* what the ReLU check may go by: the pairs of the selection were run on
     * this sample, and whether the simplex screen cleared the regressors */
    const ppml_relu_known relu_known = {pairs_checked, simplex_clear, w_user_compact, weight_type};
    ST_int relu_separated = check_relu ? ppml_relu_ex4(options, g_ppml_state, y, X, N, K_x, sep_m, num_threads,separation_certificate, &relu_iterations, kept.plan, aug_copy, &relu_known) : 0;
    t_relu = get_time_sec();
    if (relu_separated < 0) { SF_error("cppmlhdfe: ReLU separation detection failed\n"); output_rc = -relu_separated; goto ppml_cleanup; }
    /* the limit stopped the check (non-strict): ppmlhdfe's message, which it
     * prints whatever verbose() is */
    if (relu_iterations < 0) {
        SF_error("(ReLU separation check: maximum number of iterations reached; aborting)\n");
        relu_iterations = -relu_iterations;
    }
    if (relu_separated > 0 && verbose > -1) {
        char msg[160];
        snprintf(msg, sizeof(msg), "(ReLU method dropped %d separated observation%s in %d iterations)\n",
                 (int)relu_separated, relu_separated > 1 ? "s" : "", (int)relu_iterations);
        SF_display(msg);
    }
    /* ReLU diagnostics refer to its input sample, excluding rows already
     * removed by FE screening, singleton removal, or simplex. */
    if(check_relu && (options->tag_idx || options->certificate_idx)) for(i=0;i<N && !output_rc;i++) {
        if(options->tag_idx)output_rc=SF_vstore(options->tag_idx,(int)obs_map[i],sep_m[i]);
        if(!output_rc && options->certificate_idx)output_rc=SF_vstore(options->certificate_idx,(int)obs_map[i],separation_certificate[i]);
    }
    if(output_rc || ppml_option("diagnostic",0))goto ppml_cleanup;
    if (relu_separated) {
        if (SF_scal_use("__cppmlhdfe_sample_idx", &val) == 0) sample_var_idx = (ST_int)val;
        for (i = 0; i < N && !output_rc; i++) {
            if (sample_prefilled) {
                if (sep_m[i]) output_rc = SF_vstore(sample_var_idx, (ST_int)obs_map[i], 0.0);
            }
            else if (!sep_m[i]) output_rc = SF_vstore(sample_var_idx, (ST_int)obs_map[i], 1.0);
        }
        if (!output_rc) output_rc = ctools_scal_save("__cppmlhdfe_refit", 2);
        if (!output_rc) output_rc = ctools_scal_save("__cppmlhdfe_num_singletons", num_singletons);
        if (!output_rc) output_rc = ctools_scal_save("__cppmlhdfe_num_separated", num_separated + relu_separated);
        goto ppml_cleanup;
    }

    /* The user weights' mean: a common scale cancels from weighted
     * projections and the sandwich */
    ST_double user_weight_scale = 1.0;
    /* Initial means: simple, OLS, or a user-supplied mean variable. */
    double ym = 0;
    /* The mean of y in its own units, for the null model's log likelihood
     * after the fit (a sequential sum: its order is part of the posted
     * ll_0), taken by the same pass */
    ST_double y_actual_sum = 0.0, y_weight_sum = 0.0;
    {
        double ws = 0;
        if (w_user_compact) {
            user_weight_scale = 0.0;
            for (i = 0; i < N; i++) {
                const double w = w_user_compact[i];
                const ST_double y_actual = y[i] * stdev_y;
                ym += w * y[i];
                ws += w;
                user_weight_scale += w / N;
                y_actual_sum += w * y_actual;
            }
        } else {
            for (i = 0; i < N; i++) {
                const ST_double y_actual = y[i] * stdev_y;
                ym += y[i];
                y_actual_sum += y_actual;
            }
            ws = N;
        }
        y_weight_sum = ws;
        ym/=ws;
        if(options->guess==1) {
            for(i=0;i<N;i++)irls_w[i]=w_user_compact?w_user_compact[i]:1;
            for(i=0;i<N;i++)aug_copy[i]=log(y[i]+ym/100);
            memcpy(aug_copy+N,X,(size_t)N*K_x*sizeof(double));
            ppml_update_fe_weights(g_ppml_state,irls_w,N);
            g_ppml_state->tolerance=fmax(options->start_tol,tolerance);
            HDFE_SolveResult pr=ppml_partial(options, g_ppml_state,aug_copy,N,K_aug,num_threads);
            if(pr.status){output_rc=pr.status;goto ppml_cleanup;}
            output_rc=ppml_qrsolve(aug_copy+N,aug_copy,irls_w,N,K_x,NULL,mu);
            if(output_rc)goto ppml_cleanup;
            for(i=0;i<N;i++)mu[i]=exp(log1p(y[i])-mu[i]);
        }
        else if(options->guess==2) {
            double average=0,sd=0;
            for(i=0;i<N;i++) {
                output_rc=SF_vdata(options->guess_idx,(int)obs_map[i],&mu[i]);
                if(output_rc || !isfinite(mu[i]) || mu[i]>=SV_missval){
                    if(!output_rc) SF_error("cppmlhdfe: guess() variable cannot have missing values\n");
                    output_rc=198;goto ppml_cleanup;
                }
                average+=mu[i]/N;
            }
            if(options->standardize) {
                for(i=0;i<N;i++)sd+=(mu[i]-average)*(mu[i]-average);
                sd=fmax(sqrt(sd/fmax(N-1,1)),1e-3);
                for(i=0;i<N;i++)mu[i]/=sd;
            }
        }
    }
    /* The means, their linear predictor and the first weights, in one pass
     * (each row from that row alone: in parallel, same values) */
    {
        const int simple = options->guess != 1 && options->guess != 2;
        #pragma omp parallel for schedule(static) if (N > 100000)
        for (i = 0; i < N; i++) {
            double m = simple ? .5 * (y[i] + ym) : mu[i];
            m = fmax(m, fmax(.05 * y[i], 1e-3));
            mu[i] = m;
            eta[i] = log(m) - (offset_compact ? offset_compact[i] : 0);
            const ST_double w_u = (w_user_compact != NULL) ? w_user_compact[i] : 1.0;
            ST_double w = m * (w_u / user_weight_scale);
            if (w < DBL_MIN) w = DBL_MIN;  /* Floor to prevent zero weights */
            irls_w[i] = w;
        }
    }

    /* The level counts of these weights are formed only when a projection on
     * the rows asks for them */
    kept.counts_stale = 1;

    /* ================================================================
     * STEP 8b: Pre-IRLS collinearity detection
     * Partial out FE from X with initial weights, then detect collinearity
     * in X'X to identify variables collinear with the absorbed FEs.
     * ================================================================ */

    ST_int K_irls = K_x;  /* number of non-collinear X vars for IRLS */
    /* irls_w is final until the loop's first weight update: the pre-pass and
     * the first iteration share what the plan derives from it */
    kept.weights_id = 1;
    /* The tolerance of the regressors the pre-pass leaves partialled in
     * aug_copy at these weights (0: none); the loop's first iteration, which
     * has the same weights, takes them when it asks for no more accuracy */
    ST_double x_partialled_tol = 0.0;
    if(K_x > 0) {
        /* The regressors only: the working variable's column is not needed
         * here and is written by the loop. Every thread on each column's
         * rows. */
        for (k = 0; k < K_x; k++)
            ppml_copy_rows(&aug_copy[(size_t)(k + 1) * N], &X[(size_t)k * N], N);

        HDFE_SolveResult projection = ppml_partial_kept(options, g_ppml_state, &kept, aug_copy + N, N, K_x, num_threads);
        if (!projection.status) x_partialled_tol = g_ppml_state->tolerance;
        if (projection.status) {
            ppml_projection_error(projection.status);
            output_rc = projection.status;
            goto ppml_cleanup;
        }

        /* Build X'X from partialled X columns */
        ST_double *xtx_pre = (ST_double *)calloc(K_x * K_x, sizeof(ST_double));
        if (!xtx_pre) { output_rc = 920; goto ppml_cleanup; }
        if (xtx_pre) {
            ctools_matmul_ata(aug_copy + N, N, K_x, xtx_pre);
            ST_int *pre_collinear = (ST_int *)calloc(K_x, sizeof(ST_int));
            if (!pre_collinear) { free(xtx_pre); output_rc = 920; goto ppml_cleanup; }
            if (pre_collinear) {
                detect_collinearity(xtx_pre, K_x, pre_collinear, verbose > 0);
                ST_int n_coll = 0;
                for (k = 0; k < K_x; k++)
                    if (pre_collinear[k]) n_coll++;
                K_irls = K_x - n_coll;
                if (n_coll > 0 && K_irls > 0) {
                    irls_keep_idx = (ST_int *)malloc(K_irls * sizeof(ST_int));
                    if (!irls_keep_idx) { free(pre_collinear); free(xtx_pre); output_rc = 920; goto ppml_cleanup; }
                    if (irls_keep_idx) {
                        idx = 0;
                        for (k = 0; k < K_x; k++)
                            if (!pre_collinear[k])
                                irls_keep_idx[idx++] = k;
                    }
                }
                free(pre_collinear);
            }
            free(xtx_pre);
        }
    }

    /* Allocate compact IRLS arrays if collinearity detected */

    if (irls_keep_idx && K_irls < K_x) {
        xtx_k = (ST_double *)malloc(K_irls * K_irls * sizeof(ST_double));
        xty_k = (ST_double *)malloc(K_irls * sizeof(ST_double));
        beta_k = (ST_double *)malloc(K_irls * sizeof(ST_double));
        inv_xx_k = (ST_double *)malloc(K_irls * K_irls * sizeof(ST_double));
        if (!xtx_k || !xty_k || !beta_k || !inv_xx_k) { output_rc = 920; goto ppml_cleanup; }
    }

    /* ================================================================
     * STEP 9: IRLS LOOP (ppml_irls_loop)
     * ================================================================ */
    ppml_irls_io io;
    memset(&io, 0, sizeof(io));
    io.report = 1;
    io.options = options;
    io.S = g_ppml_state;
    io.y = y;
    io.X = X;
    io.offset = offset_compact;
    io.w_user = w_user_compact;
    io.user_weight_scale = user_weight_scale;
    io.tolerance = tolerance;
    io.irls_tol = irls_tol;
    io.stdev_y = stdev_y;
    io.N = N;
    io.K_x = K_x;
    io.K_aug = K_aug;
    io.G = G;
    io.irls_maxiter = irls_maxiter;
    io.num_threads = num_threads;
    io.verbose = verbose;
    io.iteration_log = verbose >= 0 && ppml_option("log", 1) != 0;
    if (SF_scal_use("__cppmlhdfe_inner_tol", &val) == 0 && val > 0) io.inner_tol_override = val;
    io.K_irls = K_irls;
    io.irls_keep_idx = irls_keep_idx;
    io.mu = mu;
    io.eta = eta;
    io.irls_w = irls_w;
    io.z_orig = z_orig;
    io.aug_copy = aug_copy;
    io.previous_working = previous_working;
    io.xtx = xtx;
    io.xty = xty;
    io.irls_beta = irls_beta;
    io.inv_xx = inv_xx;
    io.xb_work = xb_work;
    io.fe_work = fe_work;
    io.xtx_k = xtx_k;
    io.xty_k = xty_k;
    io.beta_k = beta_k;
    io.inv_xx_k = inv_xx_k;
    io.sep_m = sep_m;
    io.has_weights = has_weights;
    io.weight_type = weight_type;
    io.x_partialled_tol = x_partialled_tol;
    io.kept = &kept;
    /* without it the weights take a pass of their own */
    if (!options->check_mu)
        io.irls_w_next = (ST_double *)malloc((size_t)N * sizeof(ST_double));
    normal_xtx = (dd_real *)malloc((size_t)(K_x > 0 ? K_x * K_x : 1) * sizeof(dd_real));
    normal_xty = (dd_real *)malloc((size_t)(K_x > 0 ? K_x : 1) * sizeof(dd_real));
    io.normal_xtx = normal_xtx;
    io.normal_xty = normal_xty;
    t_prep = get_time_sec();
    output_rc = ppml_irls_loop(&io);
    irls_w = io.irls_w;
    irls_w_next = io.irls_w_next;
    beta_prev = io.beta_prev;
    eta_refit = io.eta_refit;
    eta_refit_prev = io.eta_refit_prev;
    if (output_rc) goto ppml_cleanup;
    ST_int irls_iter = io.iterations, irls_converged = io.converged;
    ST_double deviance = io.deviance;
    double hdfe_subiterations = io.subiterations;
    if ((output_rc = ctools_scal_save("__cppmlhdfe_ic2", hdfe_subiterations))) goto ppml_cleanup;

    if(options->check_mu) {
        int nsep=0;for(i=0;i<N;i++)nsep+=sep_m[i];
        if(nsep) {
            if (verbose > -1) {
                char msg[128];
                snprintf(msg, sizeof(msg), "(IRLS step detected %d separated observation%s)\n",
                         nsep, nsep > 1 ? "s" : "");
                SF_display(msg);
            }
            sample_var_idx=(int)ppml_option("sample_idx",0);
            for(i=0;i<N && !output_rc;i++) {
                if(sample_prefilled){if(sep_m[i])output_rc=SF_vstore(sample_var_idx,(int)obs_map[i],0);}
                else if(!sep_m[i])output_rc=SF_vstore(sample_var_idx,(int)obs_map[i],1);
            }
            if(!output_rc)output_rc=ctools_scal_save("__cppmlhdfe_refit",3);
            if(!output_rc)output_rc=ctools_scal_save("__cppmlhdfe_num_singletons",num_singletons);
            if(!output_rc)output_rc=ctools_scal_save("__cppmlhdfe_num_separated",num_separated+nsep);
            goto ppml_cleanup;
        }
    }

    t_irls = get_time_sec();

    /* ================================================================
     * STEP 10: Final OLS on converged data for beta, VCE
     * ================================================================ */

    output_rc = ppml_final_collinear(&io);
    is_collinear = io.is_collinear;
    if (output_rc) goto ppml_cleanup;
    ST_int num_collinear = io.num_collinear;
    ST_int K_keep = io.K_keep;

    /* Store collinearity flags */
    if ((output_rc = ctools_scal_save("__cppmlhdfe_num_collinear", (ST_double)num_collinear)))
        goto ppml_cleanup;
    for (k = 0; k < K_x; k++) {
        snprintf(scalar_name, sizeof(scalar_name), "__cppmlhdfe_collinear_%d", k + 1);
        if ((output_rc = ctools_scal_save(scalar_name, (ST_double)(is_collinear ? is_collinear[k] : 0))))
            goto ppml_cleanup;
    }

    /* The residual of the final regression, which the sandwich and the
     * results read: the final solve writes it in its pass for e(rss) */
    vce_resid = (ST_double *)malloc(N * sizeof(ST_double));
    if (!vce_resid) { output_rc = 920; goto ppml_cleanup; }
    io.resid_out = vce_resid;
    output_rc = ppml_final_solve(&io);
    t_final = get_time_sec();
    keep_idx = io.keep_idx;
    beta_final = io.beta_final;
    w_reg = io.w_reg;
    xtx_keep = io.xtx_keep;
    xty_keep = io.xty_keep;
    inv_xx_final = io.inv_xx_final;
    V_keep = io.V_keep;
    xty_dd = io.xty_dd;
    eta_refit = io.eta_refit;
    if (output_rc) goto ppml_cleanup;
    ST_double N_ref = io.N_ref;
    deviance = io.deviance;
    if ((output_rc = ctools_scal_save("__cppmlhdfe_rss", io.rss))) goto ppml_cleanup;

    /* ================================================================
     * STEP 11: VCE computation
     * Compute the sandwich on centered slopes and an explicit constant.
     * Recover the original intercept covariance after summing subsets.
     * This accounts for the intercept in the sandwich VCE.
     * ================================================================ */

    /* Compute IRLS-weighted means of original X columns (before partialling).
     * These means restore the slope and intercept covariance.
     * Uses IRLS weights = mean(x, HDFE.weight) matching ppmlhdfe. */
    ST_int K_with_cons = K_keep + 1;
    /* The weight total, a double-double sum over fixed blocks of rows (the
     * blocks in parallel, then added in order); the constant below divides
     * by the same total */
    const dd_real irls_w_total = ppml_block_sum_dd(irls_w, N);
    const ST_double irls_w_sum = irls_w_total.hi + irls_w_total.lo;
    means_x = (ST_double *)calloc(K_keep, sizeof(ST_double));
    if (!means_x && K_keep > 0) { output_rc = 920; goto ppml_cleanup; }
    if (means_x && K_keep > 0) {
        /* Each column's weighted sum, in double-double with exact products,
         * over the same blocks (dd_dot_weighted_multi_blocked), so every
         * thread works on every column. To double-double accuracy these are
         * the sums taken row after row. */
        dd_real *sums = (dd_real *)calloc((size_t)K_keep, sizeof(dd_real));
        const ST_double **columns = (const ST_double **)malloc((size_t)K_keep * sizeof(*columns));
        if (!sums || !columns) { free(sums); free(columns); output_rc = 920; goto ppml_cleanup; }
        for (k = 0; k < K_keep; k++) columns[k] = &X[(size_t)keep_idx[k] * N];
        const int sums_failed = dd_dot_weighted_multi_blocked(irls_w, columns, K_keep, NULL, N, sums);
        for (k = 0; k < K_keep && !sums_failed; k++)
            means_x[k] = origin_x[keep_idx[k]] + (sums[k].hi + sums[k].lo) / irls_w_sum;
        free(sums);
        free(columns);
        if (sums_failed) { output_rc = 920; goto ppml_cleanup; }
    }

    /* Extend inv_xx_final to (K_keep+1)x(K_keep+1) using block partition formula.
     * The (K+1)th element is the constant/intercept.
     * inv([A b; b' c]) with A=X'WX, b=X'W1, c=1'W1.
     * Using: side = -inv(A) * mean_x, corner = 1/c - mean_x' * side */
    inv_xx_ext = (ST_double *)calloc(K_with_cons * K_with_cons, sizeof(ST_double));
    if (!inv_xx_ext) { output_rc = 920; goto ppml_cleanup; }
    /* N_ref = 1'W1 for the rescaled converged IRLS weights */
    if (K_keep == 0 || (inv_xx_final && means_x))
        ctools_inverse_add_constant(inv_xx_final, K_keep, means_x, N_ref, inv_xx_ext);

    /* Keep every subset of a multiway sandwich in the same centered
     * coordinates. The kept columns can be compacted in aug_copy itself,
     * after the working variable, with room for a final column of ones. */
    const ST_double *X_eff = NULL;
    if (vcetype != 0) {
        ST_double *xe_base = aug_copy + N;
        for (k = 0; k < K_keep; k++) {
            ST_double *xe = xe_base + (size_t)k * N;
            /* keep_idx increases, so column k is filled from one at or
             * after it that no earlier move has overwritten */
            if (keep_idx[k] != k)
                memcpy(xe, &aug_copy[(size_t)(keep_idx[k] + 1) * N], (size_t)N * sizeof(ST_double));
        }
        /* Constant column */
        ST_double *xc = xe_base + (size_t)K_keep * N;
        #pragma omp parallel for schedule(static) if (N > 100000)
        for (i = 0; i < N; i++) xc[i] = 1.0;
        X_eff = xe_base;
    }

    /* Count each marginal cluster and detect FE nesting on the retained sample.
     * Subset indices are bitmasks; powers of two are marginal dimensions. */
    ST_int nested[10] = {0};
    const int groupvar_idx = (int)ppml_option("groupvar_idx", 0);
    if (vcetype == 2) {
        cluster_ids = malloc((size_t)N * cluster_cols * sizeof(*cluster_ids));
        if (!cluster_ids) { output_rc = 920; goto ppml_cleanup; }
        num_clusters = N;
        for (ST_int dim = 0; dim < cluster_cols; dim++) {
            ST_int ncl;
            ST_int *ids = cluster_ids + (size_t)dim * N;
            const double *raw = cluster_raw_values + (size_t)dim * N_orig;
            const ST_int same = cluster_fe[dim] - 1;
            if (same >= 0) {
                output_rc = ppml_ids_of_effect(g_ppml_state->factors[same].levels,
                    g_ppml_state->factors[same].num_levels, raw, N, ids, &ncl);
                if (output_rc) goto ppml_cleanup;
            } else if (ctools_numeric_to_cluster_ids(raw, N, ids, &ncl)) {
                output_rc = 920; goto ppml_cleanup;
            }
            cluster_counts[dim] = ncl;
            if (ncl < num_clusters) num_clusters = ncl;
            snprintf(scalar_name, sizeof(scalar_name), "__cppmlhdfe_N_clust_%d", (int)dim + 1);
            if ((output_rc = ctools_scal_save(scalar_name, ncl))) goto ppml_cleanup;
            for (g = 0; g < G; g++) {
                if (slope_only[g] || !(dof_flags & 4)) continue;
                /* an effect is nested in itself */
                ST_int is_nested = g == same ? 1 : ctools_fe_nested_in_cluster(
                    g_ppml_state->factors[g].levels,
                    g_ppml_state->factors[g].num_levels, ids, N);
                if (is_nested < 0) { output_rc = 920; goto ppml_cleanup; }
                nested[g] |= is_nested;
            }
        }
        free(cluster_raw_values);
        cluster_raw_values = NULL;
        if (num_clusters < 2) {
            SF_error("cppmlhdfe: each cluster dimension requires at least two retained clusters\n");
            output_rc = 459; goto ppml_cleanup;
        }
    }
    for (g = 0; g < G; g++) {
        snprintf(scalar_name, sizeof(scalar_name), "__cppmlhdfe_fe_nested_%d", g + 1);
        if ((output_rc = ctools_scal_save(scalar_name, nested[g]))) goto ppml_cleanup;
    }

    /* Match reghdfe's pairwise mobility and cluster-nesting accounting.
     * These degrees of freedom describe the model; PPML's asymptotic
     * sandwich uses only N/(N-1) or G/(G-1), not residual-DF scaling. */
    ST_int redundant[10] = {0}, exact[10] = {0};
    ST_int df_initial = 0, df_nested = 0, df_redundant = 0, first_intercept = -1, pairs = 0;
    for (g = 0; g < G; g++) if (nested[g]) df_nested += factors[g].num_levels;
    for (g = 0; g < G; g++) {
        FE_Factor *fg = &g_ppml_state->factors[g];
        df_initial += fg->num_levels;
        if (nested[g]) { redundant[g] = fg->num_levels; exact[g] = 1; continue; }
        if (slope_only[g]) {
            if (dof_flags & 8) {
                ST_double *lo = malloc((size_t)fg->num_levels*sizeof(*lo));
                ST_double *hi = malloc((size_t)fg->num_levels*sizeof(*hi));
                if (!lo || !hi) { free(lo); free(hi); output_rc = 920; goto ppml_cleanup; }
                for (i = 0; i < fg->num_levels; i++) { lo[i] = DBL_MAX; hi[i] = -DBL_MAX; }
                for (i = 0; i < N; i++) {
                    ST_int l = fg->levels[i]-1;
                    lo[l] = fmin(lo[l], fg->slope[i]); hi[l] = fmax(hi[l], fg->slope[i]);
                }
                ST_int has_int = 0;
                for (j = 0; j < G; j++) {
                    FE_Factor *fj = &g_ppml_state->factors[j];
                    if (!slope_only[j] && fg->num_levels == fj->num_levels &&
                        !memcmp(fg->levels, fj->levels, (size_t)N*sizeof(ST_int))) has_int = 1;
                }
                for (i = 0; i < fg->num_levels; i++)
                    redundant[g] += has_int ? hi[i]-lo[i] <= 1e-6 : fabs(lo[i])+fabs(hi[i]) <= 1e-6;
                free(lo); free(hi);
            }
            continue;
        }
        redundant[g] = first_intercept >= 0 || df_nested > 0;
        if (first_intercept < 0) { first_intercept = g; exact[g] = 1; }
        if (!(dof_flags & 3)) continue;
        for (j = 0; j < g; j++) {
            if (slope_only[j] || nested[j]) continue;
            if ((dof_flags & 2) && pairs) break;
            ST_int groups = j == 0 && g == 1 && first_pair_groups >= 0 ? first_pair_groups
                : count_connected_components(g_ppml_state->factors[j].levels,
                    fg->levels, N, g_ppml_state->factors[j].num_levels, fg->num_levels);
            if (groups < 0) { output_rc = 920; goto ppml_cleanup; }
            if (!pairs) exact[g] = 1;
            pairs++;
            if (groups > redundant[g]) redundant[g] = groups;
        }
    }
    for (g = 0; g < G; g++) {
        df_redundant += redundant[g];
        snprintf(scalar_name, sizeof(scalar_name), "__cppmlhdfe_fe_redundant_%d", g+1);
        if ((output_rc = ctools_scal_save(scalar_name, redundant[g]))) goto ppml_cleanup;
        snprintf(scalar_name, sizeof(scalar_name), "__cppmlhdfe_fe_exact_%d", g+1);
        if ((output_rc = ctools_scal_save(scalar_name, exact[g]))) goto ppml_cleanup;
    }
    df_a = df_initial - df_redundant;
    if (groupvar_idx > 0) {
        int ga = -1, gb = -1;
        if (dof_flags & 3) for (g = 0; g < G && gb < 0; g++) {
            if (slope_only[g] || nested[g]) continue;
            if (ga < 0) ga = g;
            else gb = g;
        }
        if (gb >= 0) {
            output_rc = ppml_save_groupvar(g_ppml_state, ga, gb, K + ga + 1,
                                          groupvar_idx, obs_map);
            if (output_rc) goto ppml_cleanup;
        }
        if ((output_rc = ctools_scal_save("__cppmlhdfe_groupvar_fe1", ga + 1))) goto ppml_cleanup;
        if ((output_rc = ctools_scal_save("__cppmlhdfe_groupvar_fe2", gb + 1))) goto ppml_cleanup;
    }
    if ((output_rc = ctools_scal_save("__cppmlhdfe_df_initial", df_initial))) goto ppml_cleanup;
    if ((output_rc = ctools_scal_save("__cppmlhdfe_df_nested", df_nested))) goto ppml_cleanup;
    if ((output_rc = ctools_scal_save("__cppmlhdfe_df_redundant", df_redundant))) goto ppml_cleanup;

    /* Compute VCE: PPML sandwich estimator matching creghdfe/reghdfe.
     * Uses extended (K_keep+1)x(K_keep+1) system with constant column,
     * then extracts K_keep×K_keep submatrix for reporting.
     *
     * For fweight: D = extended H^{-1} (raw), resid = (y-mu), weights = fw
     * For others: D extended & normalized, resid = OLS_resid, weights = irls_w as aweight */
  /* (K_with_cons)x(K_with_cons) full VCE */
    if (vce_resid && (X_eff || vcetype == 0) && inv_xx_ext) {
        V_ext = (ST_double *)calloc(K_with_cons * K_with_cons, sizeof(ST_double));
        if (!V_ext) { output_rc = 920; goto ppml_cleanup; }

        if (vcetype == 0) {
            /* Unadjusted VCE: V = H^{-1} (Poisson dispersion = 1) */
            for (i = 0; i < K_keep; i++)
                for (j = 0; j < K_keep; j++)
                    V_keep[i * K_keep + j] = inv_xx_final[i * K_keep + j];

        } else if (V_ext && ((vcetype == 1) || (vcetype == 2 && cluster_ids) ||
                             (vcetype == 4 && cluster_raw_values))) {

            ctools_vce_data d;
            /* The centered slopes are orthogonal to the constant. Combine
             * all subset covariances before restoring its original units. */
            ST_int vce_K = K_with_cons;
            for (i = 0; i < K_keep; i++) {
                inv_xx_ext[i*K_with_cons+K_keep] = 0;
                inv_xx_ext[K_keep*K_with_cons+i] = 0;
            }
            inv_xx_ext[K_keep*K_with_cons+K_keep] = 1.0/N_ref;
            d.X_eff = X_eff;
            d.D = inv_xx_ext;
            ST_double *vce_resid_work = vce_resid;
            if (has_weights && weight_type == 2 && w_user_compact) {
                vce_resid_work = (ST_double *)malloc(N * sizeof(ST_double));
                if (!vce_resid_work) { output_rc = 920; goto ppml_cleanup; }
                memcpy(vce_resid_work, vce_resid, N * sizeof(ST_double));
                for (i = 0; i < N; i++) {
                    ST_double fw = w_user_compact[i];
                    ST_double wr = w_reg ? w_reg[i] : irls_w[i];
                    if (fw > 0.0 && vce_resid_work) {
                        vce_resid_work[i] *= wr / fw;
                    }
                }
                d.weights = w_user_compact;
                d.weight_type = 2;
                d.normalize_weights = 0;
            }
            else {
                d.weights = w_reg ? w_reg : irls_w;
                d.weight_type = 1;
                /* w_reg sums to N already (N_ref is N without fweights);
                 * irls_w, the fallback, does not */
                d.normalize_weights = w_reg && N_ref == (ST_double)N ? 2 : 1;
            }
            d.resid = vce_resid_work ? vce_resid_work : vce_resid;
            d.N = N;
            d.K = vce_K;

            if (vcetype == 1) {
                ST_double dof_adj = N_ref / (N_ref - 1.0);
                output_rc = ctools_vce_robust(&d, dof_adj, V_ext);
            } else if (vcetype == 4) {
                /* vce(conley): the one-way cluster sandwich's data with the
                 * meat sum_ij w_ij s_i s_j' of the kernel; no small-sample
                 * factor (as ols_spatial_HAC and acreg). The coordinates
                 * (and time, panel) are the kept rows of the cluster slots,
                 * N_orig apart. */
                ctools_conley_spec spec;
                ST_int has_time = 0, has_panel = 0;
                output_rc = ctools_conley_read_spec("__cppmlhdfe_", &spec, &has_time, &has_panel);
                if (!output_rc && cluster_terms != 2 + has_time + has_panel) output_rc = 198;
                if (!output_rc) {
                    spec.lat = cluster_raw_values;
                    spec.lon = cluster_raw_values + (size_t)N_orig;
                    spec.time = has_time ? cluster_raw_values + (size_t)2 * N_orig : NULL;
                    spec.panel = has_panel ? cluster_raw_values + (size_t)(2 + has_time) * N_orig : NULL;
                    ctools_conley_info info;
                    output_rc = ctools_vce_conley(&d, &spec, 1.0, V_ext, &info);
                    if (!output_rc) output_rc = ctools_conley_save_info("__cppmlhdfe_", &info);
                }
            } else {
                ST_double dof_adj = (ST_double)num_clusters / (num_clusters - 1);
                ST_double *V_term = calloc((size_t)K_with_cons * K_with_cons, sizeof(ST_double));
                /* Reuse one or two work columns, alternating so that each
                 * lexicographic intersection reads disjoint input arrays.
                 * The covariance sum retains its original subset order. */
                size_t buffers = cluster_cols > 2 ? 2 : cluster_cols > 1 ? 1 : 0;
                ST_int *work = buffers ? malloc(buffers * N * sizeof(*work)) : NULL;
                if (!V_term || (buffers && !work)) output_rc = 920;
                for (ST_int subset = 1; subset <= cluster_terms && !output_rc; subset++) {
                    ST_int ncl = 0, bits = 0;
                    const ST_int *ids = NULL;
                    for (ST_int dim = 0; dim < cluster_cols; dim++) {
                        if (!(subset & (1 << dim))) continue;
                        const ST_int *next = cluster_ids + (size_t)dim * N;
                        if (!bits) {
                            ids = next;
                            ncl = cluster_counts[dim];
                        } else {
                            ST_int *out = ids == work ? work + N : work;
                            if (ctools_intersect_cluster_ids_sorted(ids, next, N, out, &ncl)) {
                                output_rc = 920;
                                break;
                            }
                            ids = out;
                        }
                        bits++;
                    }
                    if (output_rc) break;
                    output_rc = ctools_vce_cluster(&d, ids, ncl, dof_adj, V_term);
                    ST_double sign = bits % 2 ? 1.0 : -1.0;
                    for (i = 0; i < K_with_cons * K_with_cons && !output_rc; i++)
                        V_ext[i] += sign * V_term[i];
                }
                free(work);
                free(V_term);
            }
            if (vce_resid_work && vce_resid_work != vce_resid) free(vce_resid_work);

            if (output_rc) {
                SF_error("cppmlhdfe: covariance calculation failed\n");
                goto ppml_cleanup;
            }

            /* Centered-system sandwich is numerically stable even when a
             * regressor has a huge mean. Transform only the constant row and
             * column back to the reported parameterization. */
            ppml_uncenter_vce(V_ext, means_x, K_keep);
            for (i = 0; i < K_with_cons; i++) {
                if ((output_rc = ctools_mat_store("__cppmlhdfe_scales", 1, i+1,
                                                  i < K_keep ? stdev_x[keep_idx[i]] : 1.0)))
                    goto ppml_cleanup;
                for (j = 0; j < K_with_cons; j++)
                    if ((output_rc = ctools_mat_store("__cppmlhdfe_V_full", i+1, j+1, V_ext[i*K_with_cons+j])))
                        goto ppml_cleanup;
            }

            /* Extract K_keep×K_keep submatrix (dropping constant row/col) */
            for (i = 0; i < K_keep; i++)
                for (j = 0; j < K_keep; j++)
                    V_keep[i * K_keep + j] = V_ext[i * vce_K + j];
        }
    }
    free(V_ext); V_ext = NULL;

    t_vce = get_time_sec();

    /* ================================================================
     * STEP 12: Un-standardize and store results
     * ================================================================ */

    /* Weighted means as sum(w*v)/sum(w) with double-double sums, as the
     * reference's quad-precision mean(v, w). Summing w/sum_w*v instead
     * does not reproduce a constant v, so d was not centered exactly. The
     * constant follows the reference order: mean(log mu) - xbar*b
     * - mean(offset) + log(stdev_y). */
    /* ppml_final_solve already refitted eta for the posted coefficients.
     * Use that same predictor for d = eta - Xb. Subtracting the sandwich
     * residual from the working response instead loses digits when a
     * positive outcome has an IRLS mean at the floor. Only d() and saved
     * effects require the centered fixed-effect sum. */
    ST_int d_var_idx = 0;
    if (SF_scal_use("__cppmlhdfe_d_idx", &val) == 0) d_var_idx = (ST_int)val;
    const int need_d = d_var_idx > 0 || ppml_save_effects_wanted(g_ppml_state);
    ST_double constant, mean_d;
    {
        /* Fixed blocks of rows in parallel, then the blocks in order */
        const ST_int blk = 32768, nblk = (N + blk - 1) / blk;
        dd_real *part = (dd_real *)malloc((size_t)(nblk > 0 ? nblk : 1) * 3 * sizeof(dd_real));
        if (!part) { output_rc = 920; goto ppml_cleanup; }
        /* log(mu) from the linear predictor that gave the mean (floored as
         * the mean is) */
        const ST_double log_floor = log(PPML_MU_FLOOR);
        #pragma omp parallel for schedule(static) if (nblk > 8)
        for (ST_int b = 0; b < nblk; b++) {
            dd_real blog = {0.0, 0.0}, boff = {0.0, 0.0}, bd = {0.0, 0.0};
            ST_int hi = (b + 1) * blk < N ? (b + 1) * blk : N;
            for (ST_int ii = b * blk; ii < hi; ii++) {
                ST_double w = irls_w[ii];
                const ST_double total = eta[ii] + (offset_compact ? offset_compact[ii] : 0.0);
                blog = dd_add_d(blog, w * (total > log_floor ? total : log_floor));
                if (offset_compact) boff = dd_add_d(boff, w * offset_compact[ii]);
                if (need_d) {
                    ST_double d = eta[ii];
                    for (ST_int kk = 0; kk < K_keep; kk++) d -= X[(size_t)keep_idx[kk]*N+ii]*beta_final[kk];
                    bd = dd_add_d(bd, w * d);
                }
            }
            part[3 * (size_t)b] = blog; part[3 * (size_t)b + 1] = boff; part[3 * (size_t)b + 2] = bd;
        }
        dd_real slog = {0.0, 0.0}, soff = {0.0, 0.0}, sd = {0.0, 0.0};
        for (ST_int b = 0; b < nblk; b++) {
            slog = dd_add_d(dd_add_d(slog, part[3 * (size_t)b].hi), part[3 * (size_t)b].lo);
            soff = dd_add_d(dd_add_d(soff, part[3 * (size_t)b + 1].hi), part[3 * (size_t)b + 1].lo);
            sd = dd_add_d(dd_add_d(sd, part[3 * (size_t)b + 2].hi), part[3 * (size_t)b + 2].lo);
        }
        free(part);
        /* the weight total of STEP 11, summed over these same blocks */
        const ST_double wsum = irls_w_sum;
        constant = (slog.hi + slog.lo) / wsum;
        mean_d = (sd.hi + sd.lo) / wsum;
        for (k = 0; k < K_keep; k++) constant -= means_x[k]*beta_final[k];
        if (offset_compact) constant -= (soff.hi + soff.lo) / wsum;
        constant += log(stdev_y);
    }
    if ((output_rc = ctools_scal_save("__cppmlhdfe_cons", constant))) goto ppml_cleanup;
    if (need_d) {
        if (!separation_certificate)
            separation_certificate = malloc((size_t)N * sizeof(double));
        if (!separation_certificate) { output_rc = 920; goto ppml_cleanup; }
        /* d less its mean: each row on its own, so the rows may be split
         * among threads. d() stores these values. */
        #pragma omp parallel for schedule(static) if (N > 65536)
        for (ST_int ii = 0; ii < N; ii++) {
            separation_certificate[ii] = eta[ii] - mean_d;
            for (ST_int kk = 0; kk < K_keep; kk++)
                separation_certificate[ii] -= X[(size_t)keep_idx[kk] * N + ii] * beta_final[kk];
        }
        if (d_var_idx > 0) {
            for (i = 0; i < N && !output_rc; i++)
                output_rc = SF_vstore(d_var_idx, (ST_int)obs_map[i], separation_certificate[i]);
        }
        /* A failed d() store above must not be replaced by this call's status */
        if(!output_rc)output_rc=ppml_save_effects(g_ppml_state,separation_certificate,obs_map);
    }
    if(output_rc)goto ppml_cleanup;

    /* vce(bootstrap): keep the fit, in its standardized units, for the
     * replicates; they run the separation checks the user asked for */
    if (cppmlhdfe_boot_retain_requested && cppmlhdfe_boot_retain_hook) {
        PPML_Options bs_options = *options;
        bs_options.check_simplex = (int)ppml_option("bs_check_simplex", options->check_simplex);
        bs_options.check_mu = (int)ppml_option("bs_check_mu", options->check_mu);
        ST_int *bs_levels[10], bs_nlevels[10], bs_centered[10];
        const ST_double *bs_slope[10];
        for (g = 0; g < G; g++) {
            bs_levels[g] = g_ppml_state->factors[g].levels;
            bs_nlevels[g] = g_ppml_state->factors[g].num_levels;
            bs_slope[g] = g_ppml_state->factors[g].slope;
            bs_centered[g] = g_ppml_state->factors[g].slope_center != NULL;
        }
        ST_double *bs_b = (ST_double *)malloc(((size_t)K_keep + 1) * sizeof(ST_double));
        if (!bs_b) { output_rc = 920; goto ppml_cleanup; }
        for (k = 0; k < K_keep; k++) bs_b[k] = beta_final[k] / stdev_x[keep_idx[k]];
        bs_b[K_keep] = constant;
        const cppmlhdfe_boot_source bs_source = {
            .N = N, .K_x = K_x, .G = G, .y = y, .X = X, .offset = offset_compact,
            .w_user = w_user_compact, .weight_type = weight_type, .levels = bs_levels,
            .num_levels = bs_nlevels, .eta = eta, .stdev_x = stdev_x, .stdev_y = stdev_y,
            .options = &bs_options, .tolerance = tolerance, .irls_tol = irls_tol,
            .inner_tol_override = io.inner_tol_override, .maxiter = maxiter,
            .irls_maxiter = irls_maxiter, .keep_singletons = keep_singletons,
            .check_fe = (ST_int)ppml_option("bs_check_fe", check_fe),
            .check_relu = (ST_int)ppml_option("bs_check_relu", check_relu),
            .is_collinear = is_collinear, .K_keep = K_keep, .b_hat = bs_b, .obs_map = obs_map,
            .slope = bs_slope, .slope_centered = bs_centered,
        };
        output_rc = cppmlhdfe_boot_retain_hook(&bs_source);
        free(bs_b);
        if (output_rc) goto ppml_cleanup;
    }

    /* The log likelihood is in the units of y: y_actual = y_std * stdev_y,
     * which the two passes below form row by row where they read it (y and
     * mu stay in the units of the fit; nothing else needs them in y's). */

    /* Un-standardize beta: beta_actual = beta_std / stdev_x */
    if (stdev_x && keep_idx && beta_final) {
        for (k = 0; k < K_keep; k++)
            beta_final[k] /= stdev_x[keep_idx[k]];
    }

    /* Un-standardize V: V_actual[i,j] = V_std[i,j] / (stdev_x[i] * stdev_x[j]) */
    if (stdev_x && keep_idx && V_keep) {
        for (i = 0; i < K_keep; i++)
            for (j = 0; j < K_keep; j++)
                V_keep[i * K_keep + j] = (V_keep[i * K_keep + j] / stdev_x[keep_idx[i]]) / stdev_x[keep_idx[j]];
    }

    /* The null model (intercept only) has eta = log of the mean of y (summed
     * with the starting values, over the same rows) */
    ST_double y_mean = y_actual_sum / y_weight_sum;
    if (y_mean < DBL_MIN) y_mean = DBL_MIN;
    /* ll and ll_0 in one pass, with the same evaluation, so that
     * 1 - ll/ll_0 cancels consistently */
    ST_double ll, ll_0;
    {
        /* ll = saturated less half the deviance, which the final solve has:
         * the unit deviance scales with y */
        dd_real saturated;
        output_rc = ppml_loglik_saturated(y, stdev_y, w_user_compact, log(y_mean), N, &saturated,
                                          &ll_0);
        if (output_rc) goto ppml_cleanup;
        const dd_real half = two_prod(stdev_y, 0.5 * io.deviance_raw);
        dd_real value = dd_add_d(saturated, -half.hi);
        value = dd_add_d(value, -half.lo);
        ll = value.hi + value.lo;
    }

    if (SF_scal_use("__cppmlhdfe_sample_idx", &val) == 0)
        sample_var_idx = (ST_int)val;
    /* a prefilled marker already holds this sample (STEP 5) */
    if (sample_var_idx > 0 && !sample_prefilled) {
        for (i = 0; i < N && !output_rc; i++)
            output_rc = SF_vstore(sample_var_idx, (ST_int)obs_map[i], 1.0);
    }

    const cppmlhdfe_result result = {
        .N = N,
        .weight_type = weight_type,
        .has_weights = has_weights,
        .num_singletons = num_singletons,
        .num_separated = num_separated,
        .K_keep = K_keep,
        .df_a = df_a,
        .mobility_groups = mobility_groups,
        .irls_iter = irls_iter,
        .irls_converged = irls_converged,
        .G = G,
        .cluster_terms = cluster_terms,
        .vcetype = vcetype,
        .num_clusters = num_clusters,
        .deviance = deviance,
        .stdev_y = stdev_y,
        .user_weight_scale = user_weight_scale,
        .ll = ll,
        .ll_0 = ll_0,
        .w_user_compact = w_user_compact,
        .beta_final = beta_final,
        .V_keep = V_keep,
        .factors = factors,
    };
    if (!output_rc) output_rc = cppmlhdfe_post_results(&result);
    /* the rows for the estimability information (cppmlhdfe.ado's
     * _ctools_fvpost), from the final sample */
    if (!output_rc) output_rc = ctools_fv_hrows("__cppmlhdfe", N, obs_map);
    if (output_rc) goto ppml_cleanup;

    /* Timing */
    if ((output_rc = ctools_scal_save("_cppmlhdfe_time_load", t_load - t_start))) goto ppml_cleanup;
    if ((output_rc = ctools_scal_save("_cppmlhdfe_time_remap", t_remap - t_load))) goto ppml_cleanup;
    if ((output_rc = ctools_scal_save("_cppmlhdfe_time_singleton", t_singleton - t_remap))) goto ppml_cleanup;
    if ((output_rc = ctools_scal_save("_cppmlhdfe_time_dof", t_dof - t_singleton))) goto ppml_cleanup;
    /* Between the degrees of freedom and the loop: compaction and
     * standardization, the two separation checks, then the starting values
     * and the collinearity pre-pass. Then the loop by step (the seconds
     * ppml_irls_loop measured), the final projection and solve, the
     * covariance, and what follows it (results and stored variables). */
    {
        const double t_post = get_time_sec();
        const struct { const char *name; double seconds; } parts[] = {
            {"_cppmlhdfe_time_setup", t_setup - t_dof},
            {"_cppmlhdfe_time_simplex", t_simplex - t_setup},
            {"_cppmlhdfe_time_relu", t_relu - t_simplex},
            {"_cppmlhdfe_time_start", t_prep - t_relu},
            {"_cppmlhdfe_time_irls", t_irls - t_prep},
            {"_cppmlhdfe_time_irls_working", io.time_working},
            {"_cppmlhdfe_time_irls_partial", io.time_partial},
            {"_cppmlhdfe_time_irls_solve", io.time_solve},
            {"_cppmlhdfe_time_irls_update", io.time_update},
            {"_cppmlhdfe_time_final", t_final - t_irls},
            {"_cppmlhdfe_time_vce", t_vce - t_final},
            {"_cppmlhdfe_time_post", t_post - t_vce},
            {"_cppmlhdfe_time_total", t_post - t_start},
            {"_cppmlhdfe_irls_iterations", (double)io.iterations},
            {"_cppmlhdfe_irls_subiterations", io.subiterations},
            {"_cppmlhdfe_irls_relusteps", (double)relu_iterations},
        };
        for (size_t part = 0; part < sizeof(parts) / sizeof(parts[0]); part++)
            if ((output_rc = ctools_scal_save(parts[part].name, parts[part].seconds))) goto ppml_cleanup;
    }
    CTOOLS_SAVE_THREAD_INFO("_cppmlhdfe");

    /* ================================================================
     * Cleanup
     * ================================================================ */
ppml_cleanup:
    /* The memory is returned by a helper thread after the plugin call
     * (ctools_release.h): at 10M rows that is over 1 GB, 70 ms or more on
     * Windows */
    for (g = 0; g < 10; g++) {
        ctools_release_later(fe_order[g].rows.first_row);
        ctools_release_later(fe_order[g].rows.single_rows);
    }
    if (selection_left) hdfe_singletons_counted(NULL, selection_left, G);  /* frees them */
    ctools_release_later(fe_sing.dropped);
    for (g = 0; fe_sing.affected && g < fe_sing.G; g++) {
        ctools_release_later(fe_sing.affected[g].level);
        ctools_release_later(fe_sing.affected[g].left);
    }
    ctools_release_later(fe_sing.affected);
    for (g = 0; fe_sing.rows_left && g < fe_sing.G; g++) ctools_release_later(fe_sing.rows_left[g]);
    ctools_release_later(fe_sing.rows_left);
    ctools_release_later(V_ext);
    ctools_release_later(separation_certificate);
    ctools_release_later(previous_working);
    ctools_release_later(irls_w_next);
    free(normal_xtx);
    free(normal_xty);
    ctools_release_later_call(release_ppml_plan, kept.plan);
    ctools_release_later(eta_refit); ctools_release_later(eta_refit_prev); ctools_release_later(beta_prev);
    ctools_release_later(cluster_raw_values);
    free(load_column);
    ctools_release_later(mu); ctools_release_later(eta);
    ctools_release_later(z_orig); ctools_release_later(aug_copy);
    ctools_release_later(xtx); ctools_release_later(xty); ctools_release_later(irls_beta);
    ctools_release_later(inv_xx); ctools_release_later(sep_m); ctools_release_later(xb_work);
    ctools_release_later(fe_work);
    ctools_release_later(xty_dd);
    ctools_release_later(irls_keep_idx);
    ctools_release_later(xtx_k);
    ctools_release_later(xty_k);
    ctools_release_later(beta_k);
    ctools_release_later(inv_xx_k);
    ctools_release_later(vce_resid);
    ctools_release_later(beta_final);
    ctools_release_later(inv_xx_final);
    ctools_release_later(V_keep);
    ctools_release_later(xtx_keep);
    ctools_release_later(xty_keep);
    ctools_release_later(w_reg);
    ctools_release_later(is_collinear);
    ctools_release_later(keep_idx);
    ctools_release_later(means_x);
    ctools_release_later(inv_xx_ext);
    ctools_release_later(cluster_ids);
    ctools_release_later(stdev_x);
    ctools_release_later(origin_x);
    ctools_release_later(w_user_compact);
    ctools_release_later(offset_compact);

    if (factors) {
        for (g = 0; g < G; g++) {
            ctools_release_later(factors[g].levels);
            ctools_release_later(factors[g].counts);
        }
        ctools_release_later(factors);
    }
    ctools_release_later(mask);
    ctools_release_later(data); ctools_release_later(data_compact);
    ctools_release_later(weights); ctools_release_later(offset_arr);
    ctools_release_later_aligned(obs_map);
    ctools_filtered_data_release(&filtered);
    if (releasing) pthread_join(release_thread, NULL);

    /* State owns irls_w; cleanup releases it together with the FE buffers. */
    cleanup_ppml_state_later();

    return output_rc;
}

/* ========================================================================
 * Helper: Update FE weighted counts from IRLS weights
 * ======================================================================== */


/* ========================================================================
 * Helper: Compute Poisson deviance
 * D = 2 * sum[y*log(y/mu) - (y - mu)]  (y*log(y/mu) = 0 when y = 0)
 * ======================================================================== */


/* ========================================================================
 * Helper: Compute Poisson log-likelihood
 * ll = sum[y*log(mu) - mu - log(y!)]
 * ======================================================================== */
