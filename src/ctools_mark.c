/*
 * ctools_mark.c - the sample marker of an if condition, filled in parallel
 * (see ctools_mark.h)
 */
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "ctools_condition.h"
#include "ctools_config.h"
#include "ctools_mark.h"
#include "creplace/creplace_impl.h"

/* Rows a thread takes at a time (fewer cost more to share out than they save),
 * and rows it reads before it writes them, while they are in its first cache */
enum { MARK_ROWS = 8192, MARK_TILE = CE_TILE };

static int mark_number(char *name)
{
    char text[32];
    return SF_macro_use(name, text, sizeof(text) - 1) ? 0 : atoi(text);
}

static ST_retcode mark_fill(void)
{
    const int n = SF_nobs(), marker = SF_nvars();
    const int first = mark_number("__ctm_in1"), last = mark_number("__ctm_in2");
    if (marker < 1 || first < 1 || last < first || last > n)
        return 0;
    ctools_condition *cond = ctools_condition_read("_ctm");
    if (!cond)
        return 0;
    const int blocks = (n + MARK_ROWS - 1) / MARK_ROWS;
    int threads = ctools_get_openmp_threads(), worst = 0;
    if (threads > blocks)
        threads = blocks;
    #pragma omp parallel num_threads(threads) reduction(max : worst) if (threads > 1)
    {
        /* (a reduction variable starts at the smallest integer, not at 0) */
        int error = 0;
        ce_scratch scratch;
        uint32_t *obs = malloc(MARK_TILE * sizeof(*obs));
        const int failed = ctools_condition_scratch(cond, &scratch);
        if (!obs || failed)
            error = 920;
        #pragma omp for schedule(dynamic, 1)
        for (int b = 0; b < blocks; b++)
        {
            if (error)
                continue;
            const int end = n - b * MARK_ROWS < MARK_ROWS ? n : (b + 1) * MARK_ROWS;
            for (int lo = b * MARK_ROWS + 1; lo <= end && !error; lo += MARK_TILE)
            {
                const int hi = end - lo < MARK_TILE ? end : lo + MARK_TILE - 1;
                const int from = lo > first ? lo : first, to = hi < last ? hi : last;
                ptrdiff_t kept = 0, k = 0;
                if (from <= to)
                    kept = ctools_condition_select(cond, &scratch, from, (size_t)(to - from) + 1, obs);
                if (kept < 0)
                {
                    error = 498;
                    break;
                }
                for (int row = lo; row <= hi && !error; row++)
                {
                    const int in = k < kept && obs[k] == (uint32_t)row;
                    k += in;
                    error = SF_vstore(marker, row, in);
                }
            }
        }
        if (!failed)
            ce_scratch_free(&scratch);
        free(obs);
        worst = error;
    }
    ctools_condition_free(cond);
    return worst ? worst : SF_macro_save("__ctm_done", "1");
}

ST_retcode ctools_mark_main(const char *args)
{
    if (args && !strncmp(args, "scan", 4))
        return creplace_scan_condition();
    if (args && !strncmp(args, "fill", 4))
        return mark_fill();
    return 198;
}
