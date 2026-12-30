/*
 * cstatsby_internal.h
 *
 * Types shared by the cstatsby modules:
 *   cstatsby_impl.c   arguments, the plan, rows and store calls, the groups
 *   cstatsby_stats.c  the results of count, summarize, regress and mean on one
 *                     sample of rows
 *
 * Index spaces: rows are zero-based positions among the loaded (marked)
 * observations, in their order in the dataset; a sample is a list of such
 * rows (NULL: all of them). Items and regressors are zero based.
 */

#ifndef CSTATSBY_INTERNAL_H
#define CSTATSBY_INTERNAL_H

#include <stddef.h>
#include <stdint.h>
#include "stplugin.h"
#include "ctools_data.h"

#define CSB_MODULE "cstatsby"

typedef enum
{
    CSB_KIND_NONE = 0,
    CSB_KIND_COUNT,
    CSB_KIND_SUMMARIZE,
    CSB_KIND_REGRESS,
    CSB_KIND_MEAN
} csb_kind;

typedef enum
{
    CSB_W_NONE = 0,
    CSB_W_AW,
    CSB_W_FW,
    CSB_W_IW
} csb_wtype;

/* What one result variable holds */
typedef enum
{
    CSB_ITEM_MISSING = 0,
    /* regress: e(b), e(V) and the scalars it posts */
    CSB_ITEM_B,
    CSB_ITEM_SE,
    CSB_ITEM_E_N,
    CSB_ITEM_E_DF_M,
    CSB_ITEM_E_DF_R,
    CSB_ITEM_E_F,
    CSB_ITEM_E_R2,
    CSB_ITEM_E_RMSE,
    CSB_ITEM_E_MSS,
    CSB_ITEM_E_RSS,
    CSB_ITEM_E_R2_A,
    CSB_ITEM_E_LL,
    CSB_ITEM_E_LL_0,
    CSB_ITEM_E_RANK,
    /* summarize and count */
    CSB_ITEM_R_N,
    CSB_ITEM_R_SUM_W,
    CSB_ITEM_R_MEAN,
    CSB_ITEM_R_VAR,
    CSB_ITEM_R_SD,
    CSB_ITEM_R_MIN,
    CSB_ITEM_R_MAX,
    CSB_ITEM_R_SUM,
    CSB_ITEM_R_SKEWNESS,
    CSB_ITEM_R_KURTOSIS,
    CSB_ITEM_R_PCT /* param: the percentile */
} csb_item_code;

typedef struct
{
    csb_item_code code;
    int param; /* regressor (B, SE), percentile (R_PCT) */
} csb_item;

/* Row status */
#define CSB_DONE 0
#define CSB_FAIL 1  /* the command fails: results missing */
#define CSB_STATA 2 /* Stata runs it */

/* The summarize percentiles, in the order of the r() results */
#define CSB_NPCT 9
extern const int csb_pct[CSB_NPCT];

/*
    What every sample shares: the loaded columns and the settings.
    y is the dependent variable (regress) or the summarized variable; x the
    regressors (K of them), or mean's variables (K of them; y unused). Rows whose weight is missing or zero are out of
    every sample of summarize and regress; with summarize their value of y
    has been set to missing in the loaded copy.
*/
typedef struct
{
    csb_kind kind;
    csb_wtype wtype;
    int detail, meanonly, cons;
    int complete; /* regress: all input rows known usable */
    const double *y;
    const double *const *x;
    size_t K;
    const double *w; /* NULL when unweighted */
    const csb_item *items;
    size_t nitems;
} csb_job;

/* At most this many regressors in the plugin's regress */
#define CSB_MAX_REG 60

/* Scratch of one worker for csb_eval */
typedef struct
{
    double *small; /* matrices of (K + 2)^2 doubles */
    double *buf;   /* a group's complete rows: (K + 2) columns of cap rows */
    size_t cap;
} csb_scratch;

int csb_scratch_init(csb_scratch *s, const csb_job *job);
void csb_scratch_free(csb_scratch *s);

/*
    The items of one sample, rows[0 .. n) (rows NULL: rows 0 .. n), into
    out[0 .. nitems). Returns the status: CSB_DONE, CSB_FAIL (out missing),
    CSB_STATA when the plugin cannot vouch for reproducing the command (out
    missing), or -1 when memory runs out. The summarize percentiles are not
    filled here (see cstatsby_impl.c). regress sums the sample over fixed
    blocks of rows, in parallel with threads > 1 (call it so only outside a
    parallel region); the result does not depend on threads.
*/
int csb_eval(const csb_job *job, const perm_idx_t *rows, size_t n, csb_scratch *s, double *out,
             int threads);

/* The index of percentile pct in csb_pct, or -1 */
int csb_pct_slot(int pct);

#endif /* CSTATSBY_INTERNAL_H */
