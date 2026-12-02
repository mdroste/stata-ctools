#ifndef CTOOLS_SAMPLE_H
#define CTOOLS_SAMPLE_H
/* A rare state-sensitive qualifier must run before adding even its marker.
 * Keep one byte per observation across sample -> sample_store, owned and
 * invalidated by the command lifecycle. Ordinary qualifiers bypass this. */
#include <stdlib.h>
#include <string.h>
#include "stplugin.h"

typedef struct {
    unsigned char *selected;
    ST_int nobs;
    int ready;
} ctools_sample;

static inline void ctools_sample_clear(ctools_sample *sample)
{
    free(sample->selected);
    memset(sample, 0, sizeof(*sample));
}

static inline ST_retcode ctools_sample_capture(ctools_sample *sample)
{
    ctools_sample_clear(sample);
    ST_int n = SF_nobs(), first = SF_in1(), last = SF_in2();
    if (n < 0 || first < 1 || last < 0 || last > n) return 198;
    unsigned char *selected = calloc(n ? (size_t)n : 1, 1);
    if (!selected) return 920;
    for (size_t i = (size_t)first; i <= (size_t)last; i++) {
        if ((i & 4095) == 0 && _stata_->stopflag && SW_stopflag) {
            free(selected);
            return 1;
        }
        selected[i - 1] = SF_ifobs((ST_int)i) != 0;
    }
    sample->selected = selected;
    sample->nobs = n;
    sample->ready = 1;
    return 0;
}

static inline ST_retcode ctools_sample_store(ctools_sample *sample)
{
    ST_retcode rc = 0;
    if (!sample->ready || sample->nobs != SF_nobs() || SF_nvars() != 1 ||
        SF_var_is_string(1)) rc = 198;
    else {
        for (size_t i = 1; i <= (size_t)sample->nobs; i++) {
            if ((i & 4095) == 0 && _stata_->stopflag && SW_stopflag) { rc = 1; break; }
            /* Explicitly checked stores, independent of the including file's
             * SD_SAFEMODE. The only destination is a new temporary marker. */
            rc = _stata_->safestore(1, (ST_int)i, (double)sample->selected[i - 1]);
            if (rc) break;
        }
    }
    ctools_sample_clear(sample);
    return rc;
}
#endif
