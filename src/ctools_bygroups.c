/* Where the by-groups of sorted data start (see ctools_bygroups.h). */
#include "ctools_bygroups.h"
#include "ctools_config.h"
#include "stplugin.h"
#include <stdlib.h>
#include <string.h>

/* Rows a worker compares at a time */
#define BG_ROWS 8192

/* The starts one chunk of rows found */
typedef struct
{
    int *at;
    int n, cap;
} bg_starts;

typedef char bg_keytext[CTOOLS_MAX_STRING_LEN + 1];

/* Read row's keys into cur/scur; returns whether they differ from prev/sprev. */
static int bg_read_keys(const int *vars, int nby, int row, const double *prev, bg_keytext *sprev,
                        double *cur, bg_keytext *scur, int *rc)
{
    int differs = 0;
    for (int k = 0; k < nby; k++)
    {
        int v = vars[k];
        if (scur && SF_var_is_string(v))
        {
            if ((*rc = SF_sdata(v, row, scur[k])))
                return 0;
            differs |= sprev && strcmp(scur[k], sprev[k]) != 0;
        }
        else
        {
            if ((*rc = SF_vdata(v, row, &cur[k])))
                return 0;
            differs |= prev && cur[k] != prev[k];
        }
    }
    return differs;
}

/* Stata has checked the sort order. For a single numeric key,
 * equal endpoints certify all intervening rows. After four equal
 * neighbors, bracket the run's end within this chunk, then bisect. */
static int bg_skip_run(int var, double key, int *row, int last)
{
    for (int step = 8; *row < last; step *= 2)
    {
        int hi = last - *row < step ? last : *row + step;
        double v;
        int rc = SF_vdata(var, hi, &v);
        if (rc)
            return rc;
        if (v == key)
        {
            *row = hi;
            continue;
        }
        while (hi - *row > 1)
        {
            const int mid = *row + (hi - *row) / 2;
            if ((rc = SF_vdata(var, mid, &v)))
                return rc;
            if (v == key)
                *row = mid;
            else
                hi = mid;
        }
        break;
    }
    return 0;
}

int ctools_bygroups(const int *vars, int nby, int nobs, int workers, int **first_row, int *ngroups)
{
    int *starts = NULL;
    *first_row = NULL;
    *ngroups = 0;
    (void)workers; /* unused without OpenMP */
    const int nchunks = (nobs + BG_ROWS - 1) / BG_ROWS;
    bg_starts *found = (bg_starts *)calloc((size_t)(nchunks ? nchunks : 1), sizeof(bg_starts));
    if (!found)
        return 920;
    int strings = 0;
    for (int k = 0; k < nby; k++)
        strings |= SF_var_is_string(vars[k]) != 0;
    int error = 0;
#pragma omp parallel num_threads(workers) reduction(max : error)
    {
        /* (a reduction(max) copy starts at INT_MIN, not 0: keep own flags) */
        double keys[2][CTOOLS_BYGROUPS_MAX];
        bg_keytext *text[2] = {NULL, NULL};
        int nomemory = 0;
        if (strings)
        {
            text[0] = (bg_keytext *)malloc((size_t)nby * sizeof(bg_keytext));
            text[1] = (bg_keytext *)malloc((size_t)nby * sizeof(bg_keytext));
            nomemory = !text[0] || !text[1];
        }
#pragma omp for schedule(dynamic, 1)
        for (int c = 0; c < nchunks; c++)
        {
            if (nomemory)
            {
                error = 920;
                continue;
            }
            int first = 1 + c * BG_ROWS;
            int last = first + BG_ROWS - 1 < nobs ? first + BG_ROWS - 1 : nobs;
            bg_starts *s = &found[c];
            int rc = 0, prev = 0, run = 0;
            /* The row above the chunk, or nothing before row 1. */
            int have = first > 1;
            if (have)
                bg_read_keys(vars, nby, first - 1, NULL, NULL, keys[prev], text[prev], &rc);
            for (int row = first; row <= last && !rc; row++)
            {
                int cur = !prev;
                int differs = bg_read_keys(vars, nby, row, have ? keys[prev] : NULL,
                                           have ? text[prev] : NULL, keys[cur], text[cur], &rc);
                if (rc)
                    break;
                if (!have || differs)
                {
                    run = 0;
                    if (s->n == s->cap)
                    {
                        int cap = s->cap ? 2 * s->cap : 64;
                        int *grown = (int *)realloc(s->at, (size_t)cap * sizeof(int));
                        if (!grown)
                        {
                            rc = 920;
                            break;
                        }
                        s->at = grown;
                        s->cap = cap;
                    }
                    s->at[s->n++] = row - 1;
                }
                else if (nby == 1 && !strings && ++run == 4)
                    rc = bg_skip_run(vars[0], keys[cur][0], &row, last);
                have = 1;
                prev = cur;
            }
            if (rc > error)
                error = rc;
        }
        free(text[0]);
        free(text[1]);
    }
    long long total = 0;
    for (int c = 0; c < nchunks; c++)
        total += found[c].n;
    if (!error && !(starts = (int *)malloc((size_t)(total + 1) * sizeof(int))))
        error = 920;
    if (!error)
    {
        int n = 0;
        for (int c = 0; c < nchunks; c++)
        {
            if (found[c].n)
                memcpy(starts + n, found[c].at, (size_t)found[c].n * sizeof(int));
            n += found[c].n;
        }
        starts[n] = nobs;
        *first_row = starts;
        *ngroups = n;
    }
    for (int c = 0; c < nchunks; c++)
        free(found[c].at);
    free(found);
    return error;
}
