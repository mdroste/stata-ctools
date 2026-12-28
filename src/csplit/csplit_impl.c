/* Fixed-width string tokenization. The scan stages data/widths; write commits
 * only to ado-owned temporary variables. No Stata calls inside parsing loops. */
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "csplit_impl.h"
#include "ctools_types.h"
#include "ctools_config.h"
#include "ctools_parse.h"
#include "ctools_runtime.h"

#define MAXSTR 2045
static struct {
    ctools_filtered_data input;
    char **delims;
    uint32_t *tokens;
    int *lengths, *next, head[256];
    char firstbytes[257];
    int ndelim, loaded_delims, limit, trim, fields, verbose, ready, fillall;
    size_t nobs;
} state;

void csplit_cleanup_cache(void)
{
    ctools_filtered_data_free(&state.input);
    for (int i = 0; i < state.loaded_delims; i++) free(state.delims[i]);
    free(state.delims);
    free(state.tokens);
    free(state.lengths);
    free(state.next);
    memset(&state, 0, sizeof(state));
}

/* Match split's byte-string semantics: trim the initial string unless notrim;
 * default whitespace parsing also trims each remainder. Ties between parse()
 * strings go to the last listed delimiter, as in split. */
static int tokenize(const char *s, const char **starts, int *lengths)
{
    const char *end = s + strlen(s);
    if (state.trim) {
        while (s < end && *s == ' ') s++;
        while (end > s && end[-1] == ' ') end--;
    }
    int k = 0;
    do {
        const char *best = end;
        size_t delimiter_length = 0;
        if (state.ndelim == 1) {
            const char *p = strstr(s, state.delims[0]);
            if (p && p + state.lengths[0] <= end) {
                best = p; delimiter_length = state.lengths[0];
            }
        } else {
            /* Scan the string once. Only test delimiters whose first byte
             * matches, newest first to retain split's last-listed tie rule. */
            const char *p = s;
            while (p < end) {
                p += strcspn(p, state.firstbytes);
                if (p >= end) break;
                for (int d = state.head[(unsigned char)*p]; d >= 0; d = state.next[d]) {
                    size_t len = state.lengths[d];
                    if ((size_t)(end-p) >= len && !memcmp(p, state.delims[d], len)) {
                        best = p; delimiter_length = len; break;
                    }
                }
                if (delimiter_length) break;
                p++;
            }
        }
        starts[k] = s;
        lengths[k++] = (int)(best - s);
        if (!delimiter_length) break;
        s = best + delimiter_length;
        if (state.trim == 2) {
            while (s < end && *s == ' ') s++;
            while (end > s && end[-1] == ' ') end--;
        }
    } while (s < end && k < state.limit);
    return k;
}

ST_retcode csplit_main(const char *args)
{
    int rc = 0;
    if (!strcmp(args, "clear")) { csplit_cleanup_cache(); return 0; }
    if (!strncmp(args, "scan ", 5)) {
        csplit_cleanup_cache();
        args += 5;
        if (ctools_parse_next_int(&args, &state.ndelim) || state.ndelim < 1 ||
            ctools_parse_next_int(&args, &state.limit) || state.limit < 1 ||
            ctools_parse_next_int(&args, &state.trim) || state.trim < 0 || state.trim > 2 ||
            ctools_parse_next_int(&args, &state.verbose)) {
            memset(&state, 0, sizeof(state)); return 198;
        }
        if (state.limit > MAXSTR + 1) state.limit = MAXSTR + 1;
        state.fillall = ctools_parse_bool_option(args, "fillall");
        const int marker = ctools_parse_bool_option(args, "touse");
        const int skipif = ctools_parse_bool_option(args, "skipif");
        if (SF_nvars() != 1 + marker || !SF_var_is_string(1) ||
            (marker && (skipif || state.fillall || SF_var_is_string(2)))) {
            memset(&state, 0, sizeof(state)); return 198;
        }
        int flags = marker ? CTOOLS_LOAD_MARKER : skipif ? CTOOLS_LOAD_SKIP_IF : CTOOLS_LOAD_CHECK_IF;
        double start = ctools_timer_seconds();
        state.delims = calloc((size_t)state.ndelim, sizeof(*state.delims));
        state.lengths = calloc((size_t)state.ndelim, sizeof(*state.lengths));
        state.next = calloc((size_t)state.ndelim, sizeof(*state.next));
        if (!state.delims || !state.lengths || !state.next) { rc = 920; goto fail; }
        for (int b = 0; b < 256; b++) state.head[b] = -1;
        int nfirst = 0;
        for (int d = 0; d < state.ndelim; d++) {
            char name[64];
            snprintf(name, sizeof(name), "_csplit_delim%d", d+1);
            state.delims[d] = malloc(MAXSTR + 2);
            if (!state.delims[d]) { rc = 920; goto fail; }
            state.loaded_delims++;
            rc = SF_macro_use(name, state.delims[d], MAXSTR + 2);
            if (rc || !state.delims[d][0]) { rc = 198; goto fail; }
            state.lengths[d] = (int)strlen(state.delims[d]);
            unsigned char first = (unsigned char)state.delims[d][0];
            if (state.head[first] == -1) state.firstbytes[nfirst++] = (char)first;
            state.next[d] = state.head[first]; state.head[first] = d;
        }
        int var = 1;
        if ((rc = ctools_stata_rc(ctools_data_load(&state.input, &var, 1, 0, 0, flags | CTOOLS_LOAD_NO_SORT_ORDER)))) { goto fail; }
        state.nobs = SF_nobs();
        if (!state.input.data.nobs) { SF_error("csplit: no observations\n"); rc = 2000; goto fail; }
        state.tokens = malloc(state.input.data.nobs * sizeof(*state.tokens));
        if (!state.tokens) { rc = 920; goto fail; }
        double loaded = ctools_timer_seconds();
        int widths[MAXSTR + 1] = {0};
        #pragma omp parallel num_threads(ctools_get_max_threads()) if(state.input.data.nobs > 10000)
        {
            int localwidth[MAXSTR + 1] = {0}, maxfields = 0;
            const char *starts[MAXSTR + 1];
            int lengths[MAXSTR + 1];
            #pragma omp for schedule(static)
            for (size_t i = 0; i < state.input.data.nobs; i++) {
                /* Empty input is excluded by native split's marksample, strok.
                 * Keep its slot so unrestricted writes initialize every row. */
                if (!state.input.data.vars[0].data.str[i][0]) {
                    state.tokens[i] = 0;
                    continue;
                }
                int k = tokenize(state.input.data.vars[0].data.str[i], starts, lengths);
                if (k > maxfields) maxfields = k;
                char *row = state.input.data.vars[0].data.str[i], *out = row;
                size_t offset = state.ndelim == 1 ? (size_t)(starts[0]-row) : 0;
                state.tokens[i] = ((uint32_t)k << 16) | (uint32_t)offset;
                for (int j = 0; j < k; j++) {
                    if (lengths[j] > localwidth[j]) localwidth[j] = lengths[j];
                    if (state.ndelim == 1) {
                        /* Fixed delimiter width lets write walk the tokens in
                         * place. Avoid copying long fields just to remove it. */
                        ((char *)starts[j])[lengths[j]] = '\0';
                    } else {
                        /* Tokens plus terminators fit in the allocation: each
                         * consumed delimiter supplies at least one byte. */
                        memmove(out, starts[j], (size_t)lengths[j]);
                        out[lengths[j]] = '\0'; out += lengths[j] + 1;
                    }
                }
            }
            #pragma omp critical
            {
                if (maxfields > state.fields) state.fields = maxfields;
                for (int j = 0; j < maxfields; j++) if (localwidth[j] > widths[j]) widths[j] = localwidth[j];
            }
        }
        if (!state.fields) { SF_error("csplit: no nonempty strings in the sample\n"); rc = 2000; goto fail; }
        char sizes[(MAXSTR + 1) * 6 + 1];
        size_t used = 0;
        for (int j = 0; j < state.fields; j++)
            used += snprintf(sizes + used, sizeof(sizes) - used, "%d ", widths[j] ? widths[j] : 1);
        sizes[used] = '\0';
        rc = SF_macro_save("_csplit_widths", sizes);
        if (rc) goto fail;
        state.ready = 1;
        /* verbose: the phase times, in seconds, and the rows split, as
         * scalars the wrapper reads and drops after the call */
        if (state.verbose) {
            double end = ctools_timer_seconds();
            if ((rc = SF_scal_save("_csplit_time_load", loaded-start)) ||
                (rc = SF_scal_save("_csplit_time_tokenize", end-loaded)) ||
                (rc = SF_scal_save("_csplit_time_scan", end-start)) ||
                (rc = SF_scal_save("_csplit_rows", (double)state.input.data.nobs)) ||
                (rc = SF_scal_save("_csplit_threads_max", (double)ctools_get_max_threads())) ||
                (rc = SF_scal_save("_csplit_openmp_enabled", (double)CTOOLS_OPENMP_ENABLED)))
                goto fail;
        }
        return 0;
    }
    if (!strcmp(args, "write")) {
        if (!state.ready || SF_nvars() != state.fields || (size_t)SF_nobs() != state.nobs) { rc = 198; goto fail; }
        for (int j = 1; j <= state.fields; j++)
            if (!SF_var_is_string(j) || SF_var_is_strl(j)) { rc = 109; goto fail; }
        double start = ctools_timer_seconds();
        #pragma omp parallel num_threads(ctools_get_max_threads()) if(state.input.data.nobs > 10000)
        {

            int localrc = 0;
            #pragma omp for schedule(static)
            for (size_t i = 0; i < state.input.data.nobs; i++) {
                int count = (int)(state.tokens[i] >> 16);
                char *value = state.input.data.vars[0].data.str[i] + (state.tokens[i] & 65535);
                for (int j = 0; j < count; j++) {
                    int err = SF_sstore(j+1, state.input.obs_map[i], value);
                    if (err) localrc = err;
                    if (j+1 < count) {
                        value += strlen(value) + (state.ndelim == 1 ? state.lengths[0] : 1);
                        if (state.ndelim == 1 && state.trim == 2) while (*value == ' ') value++;
                    }
                }
                if (state.fillall) for (int j = count; j < state.fields; j++) {
                    int err = SF_sstore(j+1, state.input.obs_map[i], "");
                    if (err) localrc = err;
                }
            }
            #pragma omp critical
            { if (localrc) rc = localrc; }
        }
        const int verbose = state.verbose;
        double written = verbose ? ctools_timer_seconds() : 0;
        csplit_cleanup_cache();
        if (!rc && verbose) {
            double end = ctools_timer_seconds();
            if (!(rc = SF_scal_save("_csplit_time_write", written-start)))
                rc = SF_scal_save("_csplit_time_cleanup", end-written);
        }
        return rc;
    }
    rc = 198;
fail:
    csplit_cleanup_cache();
    return rc;
}
