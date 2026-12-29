#ifndef CTSFILL_INTERNAL_H
#define CTSFILL_INTERNAL_H
/*
    ctsfill: shared definitions of the plan (ctsfill_plan.c), the stage
    (ctsfill_stage.c), the stores (ctsfill_write.c) and the plugin calls
    (ctsfill_impl.c).

    Index spaces: rows are zero-based observations of the dataset as the plan
    call saw it; positions are zero-based places in (panel, time) order;
    output rows are zero-based observations of the filled dataset.
*/
#include <stddef.h>
#include <stdint.h>
#include "ctools_data.h"

/* An output row with this bit set in src[] is added: its low 31 bits index
 * fill_time[] and fill_panel[]. Otherwise src[] is the row it copies. Both
 * counts stay below 2^31, the observation limit of the plugin interface. */
#define CTSF_FILL_BIT 0x80000000u
#define CTSF_MAX_OBS ((size_t)2147483647)

/* Storage types, as the ado passes them (the time variable's, and every
 * staged variable's) */
enum
{
    CTSF_TYPE_BYTE = 1,
    CTSF_TYPE_INT = 2,
    CTSF_TYPE_LONG = 3,
    CTSF_TYPE_FLOAT = 4,
    CTSF_TYPE_DOUBLE = 5,
    CTSF_TYPE_STR = 6 /* fixed-width string */
};

/* Plan outcomes */
enum
{
    CTSF_OK = 0,
    CTSF_ERR_FULL_MISSING, /* full with a missing time value: tsfill r(451) */
    CTSF_ERR_REPEATED,     /* a time value repeated within a panel: r(451) */
    CTSF_TOO_MANY,         /* the result would pass CTSF_MAX_OBS */
    CTSF_FALLBACK,         /* times off the delta grid, values the time
                              variable cannot hold, or a delta that is not
                              positive: tsfill's own arithmetic decides */
    CTSF_NO_MEMORY
};

typedef struct
{
    const double *panel;     /* [nobs], NULL without a panel variable */
    const double *time;      /* [nobs] */
    const perm_idx_t *order; /* position -> row; NULL when the rows are in order */
    size_t nobs;
    double delta;
    int full;
    int time_type; /* CTSF_TYPE_* */
} ctsf_input;

typedef struct
{
    int status;      /* CTSF_* */
    int in_order;    /* the rows were already in (panel, time) order */
    size_t ngroups;  /* panels */
    size_t nadd;     /* added observations */
    size_t nout;     /* nobs + nadd */
    uint32_t *src;   /* [nout] output layout, only if requested and nadd > 0 */
    double *fill_time;  /* [nadd] time of each added row, in output order */
    double *fill_panel; /* [nadd] its panel value (NULL without a panel) */
} ctsf_plan;

void ctsf_plan_init(ctsf_plan *plan);
void ctsf_plan_free(ctsf_plan *plan);
void ctsf_plan_release(ctsf_plan *plan);

/* Find the gaps as tsfill does. With want_src, build the output layout
 * src[] if there are gaps. Returns 0 or STATA_ERR_MEMORY. See plan->status
 * for the outcome. Nothing is allocated unless status is CTSF_OK. */
int ctsf_plan_build(const ctsf_input *in, int want_src, ctsf_plan *plan);

/*
    The stage: every observation of every variable, one row-major record per
    observation, each value at its storage width (byte 1, int 2, long and
    float 4, double 8 bytes, str# its width plus a terminator), so that the
    copy is no larger than Stata's own. Missing values keep their code
    (. and .a-.z) in the narrow encodings Stata uses for each type.
*/
typedef struct
{
    char *rows;     /* nobs rows of stride bytes, plus a read guard */
    size_t stride;  /* bytes per row (multiple of 8) */
    size_t nobs;
    size_t nvars;   /* variables 1..nvars of the plugin call's varlist */
    int *type;      /* [nvars] CTSF_TYPE_* */
    int *width;     /* [nvars] string width (0 for numerics) */
    size_t *offset; /* [nvars] byte offset within a row */
} ctsf_stage;

void ctsf_stage_init(ctsf_stage *st);
void ctsf_stage_free(ctsf_stage *st);
/* ctsf_stage_free for a final cleanup: the rows go to the release helper */
void ctsf_stage_release(ctsf_stage *st);

/* Parse the ado's storage types ("byte double str5 ...", one per variable of
 * the varlist) into type[] and width[]. Returns 0, 1 when a variable cannot
 * be staged (strL, str2045, unknown), -1 on a malformed list. */
int ctsf_parse_types(const char *list, size_t nvars, int *type, int *width);

/* Stage observations 1..nobs of variables 1..nvars. Returns
 * STATA_ERR_MEMORY when the rows cannot be allocated (nothing is left
 * allocated), or another error when Stata cannot be read. */
stata_retcode ctsf_stage_load(ctsf_stage *st, const int *type, const int *width, size_t nvars,
                              size_t nobs);

/* Write the filled dataset into observations 1..nout after set obs has
   initialized every cell to missing. Copy the original rows and write the
   keys of added rows. tcol and pcol are the staged columns of the time and panel
   variables (pcol < 0 without a panel); gen_var, when positive, is the plugin
   variable that receives 1 for added and 0 for original observations. With
   plan == NULL the staged rows are written back in their order into
   observations 1..nobs (the restore), allocating nothing. */
stata_retcode ctsf_store_layout(const ctsf_stage *st, const ctsf_plan *plan, int tcol, int pcol,
                                int gen_var);

/* Write panel, time and the marker of the added rows into observations
   obs1 .. obs1+nadd-1 (variables: one-based plugin indices, 0 = none). */
stata_retcode ctsf_store_fills(const ctsf_plan *plan, int panel_var, int time_var, int gen_var,
                               size_t obs1);

#endif /* CTSFILL_INTERNAL_H */
