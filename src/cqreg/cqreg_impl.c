/*
 * cqreg_impl.c
 *
 * Main dispatcher for C-accelerated quantile regression.
 * Part of the ctools suite.
 */

#include "cqreg_impl.h"
#include "cqreg_regress.h"
#include "cqreg_types.h"
#include "../ctools_runtime.h"
#include "../ctools_spi.h"
#include "../ctools_types.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

/* Skip leading whitespace */
static const char *skip_whitespace(const char *s)
{
    while (*s && isspace((unsigned char)*s)) s++;
    return s;
}

/* Extract next word from string */
static const char *get_word(const char *s, char *buf, size_t bufsize)
{
    size_t i = 0;
    s = skip_whitespace(s);
    while (*s && !isspace((unsigned char)*s) && i < bufsize - 1) {
        buf[i++] = *s++;
    }
    buf[i] = '\0';
    return s;
}

/*
 * "check [w|fw]": whether the data can raise none of the errors qreg raises
 * before it estimates (marksample's and fvrevar's), so that cqreg.ado may
 * release the previous results before it marks its sample (qreg keeps them
 * after such an error). Reads every observation of the plugin call's
 * in-range (a superset of any sample). With weight > 0 the first variable is
 * the weight: a negative value is r(402), and with weight 2 (fweight) a
 * positive noninteger value is r(401). Every other variable is a factor
 * variable: a negative or noninteger value is r(452). Missing values are
 * skipped. Saves __cqreg_check = 1 when no value would raise an error.
 */
static ST_retcode cqreg_check(int weight)
{
    const ST_int k = SF_nvars();
    if (k < 1)
        return ctools_scal_save("__cqreg_check", 1.0);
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
        const int w = (weight > 0 && j == 0) ? weight : 0;
#pragma omp parallel for schedule(static) if (N > 200000) reduction(| : bad)
        for (ST_int i = 0; i < N; i++)
        {
            const ST_double val = x[i];
            if (!(val < SV_missval))
                continue;
            if (w ? (val < 0 || (w == 2 && val != floor(val))) : (val < 0 || val != floor(val)))
                bad = 1;
        }
    }
    ctools_filtered_data_free(&fd);
    return ctools_scal_save("__cqreg_check", bad ? 0.0 : 1.0);
}

/*
 * Main dispatcher for cqreg subcommands.
 */
ST_retcode cqreg_main(const char *args)
{
    char subcmd[64];
    const char *rest;

    if (args == NULL || *args == '\0') {
        ctools_error("cqreg", "No subcommand specified");
        return 198;
    }

    /* Parse subcommand */
    rest = get_word(args, subcmd, sizeof(subcmd));

    if (strcmp(subcmd, "full_regression") == 0) {
        return cqreg_full_regression(rest);
    }
    /* "check [w|fw]": see cqreg_check */
    if (strcmp(subcmd, "check") == 0) {
        char opt[8];
        get_word(rest, opt, sizeof(opt));
        return cqreg_check(strcmp(opt, "fw") == 0 ? 2 : strcmp(opt, "w") == 0 ? 1 : 0);
    }
    else {
        ctools_error("cqreg", "Unknown subcommand: %s", subcmd);
        return 198;
    }
}
