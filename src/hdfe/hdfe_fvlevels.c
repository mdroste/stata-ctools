/*
 * hdfe_fvlevels.c - the levels of factor variables on a sample, for the
 * wrappers that build i.f indicators in the plugin instead of fvrevar
 *
 * plugin call ctools_plugin f1 ... fk touse, "fvlevels"
 *
 * For each fj, the distinct values on the rows where touse is nonzero, in
 * ascending order, as the local macro ctools_fvl_<j> ("1 2 5"), and
 * ctools_fvl_ok_<j>: 1 when every value there is an integer from 0 to
 * CTOOLS_FVL_MAX (missing values are skipped, as fvexpand skips them), 0
 * otherwise; the wrapper then takes Stata's own fvrevar/fvexpand path,
 * which also gives Stata's messages for noninteger or negative values.
 *
 * Two more forms serve interactions (src/ado/_ctools_fvcross.ado):
 *
 * plugin call ctools_plugin f1 ... fk touse, "fvlevels rows"
 *   the rows of the sample that hold every combination of the factor
 *   variables' values (ctools_fv_hrows with stub __ctools_fvx)
 *
 * plugin call ctools_plugin v1 ... vk new1 ... newp touse, "fvlevels make"
 *   the columns of the terms, one per row of matrix __ctools_fvx_spec: pairs
 *   (position of a variable, level), level -1 for a continuous variable and
 *   position 0 for no more parts. A column is the product of its parts, an
 *   indicator for a level; missing where a part is and outside the sample.
 *   Scalar __ctools_fvx_made receives their number: a plugin without this
 *   form returns 0 too, with nothing made
 */
#define SD_SAFEMODE
#include "hdfe_missing.h"
#include "../ctools_config.h"
#include "../ctools_threads.h"
#include "../ctools_fvinfo.h"
#include "../ctools_spi.h"
#include "../ctools_transport_internal.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#define CTOOLS_FVL_MAX 65535
#define CTOOLS_FVL_BLOCK 4096

/* The observations of the sample, in order: NULL when memory runs out or a
 * read fails (then *rc) */
static perm_idx_t *fvl_sample(ST_int marker, ST_int first, size_t n, ST_int *count, ST_retcode *rc)
{
    const size_t blocks = n ? 1 + (n - 1) / CTOOLS_FVL_BLOCK : 0;
    perm_idx_t *map = (perm_idx_t *)malloc((n ? n : 1) * sizeof(*map));
    size_t *start = (size_t *)calloc(blocks + 1, sizeof(*start));
    ST_IIIDp read_value = (_stata_)->vdata;
    const double missing = SV_missval;
    int error = 0;
    *rc = 920;
    if (!map || !start) {
        free(map); free(start);
        return NULL;
    }
    /* each block's rows at its own offset, then closed up */
#pragma omp parallel for schedule(static) reduction(max:error) if(n >= 32768)
    for (size_t b = 0; b < blocks; b++) {
        const size_t offset = b * CTOOLS_FVL_BLOCK;
        const size_t end = n - offset < CTOOLS_FVL_BLOCK ? n : offset + CTOOLS_FVL_BLOCK;
        size_t m = offset;
        for (size_t i = offset; i < end; i++) {
            double v;
            const int r = read_value(marker, first + (ST_int)i, &v);
            if (r > error) error = r;
            if (!r && v != 0 && v < missing) map[m++] = (perm_idx_t)(first + (ST_int)i);
        }
        start[b + 1] = m - offset;
    }
    size_t at = 0;
    for (size_t b = 0; b < blocks; b++) {
        if (at != b * CTOOLS_FVL_BLOCK) memmove(map + at, map + b * CTOOLS_FVL_BLOCK, start[b + 1] * sizeof(*map));
        at += start[b + 1];
    }
    free(start);
    *rc = error;
    if (error) {
        free(map);
        return NULL;
    }
    *count = (ST_int)at;
    return map;
}

/* fvlevels rows */
static ST_retcode fvl_rows(void)
{
    const ST_int marker = SF_nvars(), first = SF_in1(), last = SF_in2();
    if (marker < 2 || first < 1 || last > SF_nobs()) return 198;
    ST_int count = 0;
    ST_retcode rc;
    perm_idx_t *map = fvl_sample(marker, first, last >= first ? (size_t)last - first + 1 : 0, &count, &rc);
    if (!map) return rc;
    rc = ctools_fv_hrows("__ctools_fvx", count, map);
    free(map);
    return rc;
}

#define FVL_MAKE_ROWS 1024
#define FVL_SPEC "__ctools_fvx_spec"

/* fvlevels make */
static ST_retcode fvl_make(void)
{
    const ST_int marker = SF_nvars(), first = SF_in1(), last = SF_in2();
    const ST_int made = SF_row(FVL_SPEC), parts = SF_col(FVL_SPEC) / 2;
    if (made < 1 || parts < 1 || marker < made + 2 || first < 1 || last > SF_nobs()) return 198;
    const ST_int sources = marker - 1 - made;
    const size_t n = last >= first ? (size_t)last - first + 1 : 0;
    const size_t blocks = n ? 1 + (n - 1) / FVL_MAKE_ROWS : 0;
    double *spec = (double *)malloc((size_t)made * (size_t)parts * 2 * sizeof(double));
    if (!spec) return 920;
    for (ST_int r = 0; r < made; r++)
        for (ST_int c = 0; c < 2 * parts; c++) {
            double v;
            if (SF_mat_el(FVL_SPEC, r + 1, c + 1, &v) ||
                (c % 2 == 0 && !(v >= (c ? 0 : 1) && v <= sources && v == floor(v)))) {
                free(spec);
                return 198;
            }
            spec[(size_t)r * 2 * parts + c] = v;
        }
    ST_IIIDp read_value = (_stata_)->vdata;
    const double missing = SV_missval;
    int error = 0;
#pragma omp parallel reduction(max:error) if(n >= 32768)
    {
        double *x = (double *)malloc((size_t)sources * FVL_MAKE_ROWS * sizeof(double));
        double out[FVL_MAKE_ROWS];
        unsigned char keep[FVL_MAKE_ROWS];
        if (!x) error = 920;
        int stop = !x; /* not error: the reduction starts it below 0 */
#pragma omp for schedule(dynamic, 16)
        for (size_t b = 0; b < blocks; b++) {
            if (stop) continue;
            const size_t offset = b * FVL_MAKE_ROWS;
            const ST_int rows = (ST_int)(n - offset < FVL_MAKE_ROWS ? n - offset : FVL_MAKE_ROWS);
            const ST_int row = first + (ST_int)offset;
            int rc = 0;
            for (ST_int i = 0; i < rows && !rc; i++) {
                double v;
                rc = read_value(marker, row + i, &v);
                keep[i] = !rc && v != 0 && v < missing;
            }
            for (ST_int j = 0; j < sources && !rc; j++)
                for (ST_int i = 0; i < rows && !rc; i++)
                    if (keep[i]) rc = read_value(j + 1, row + i, &x[(size_t)j * FVL_MAKE_ROWS + i]);
            for (ST_int r = 0; r < made && !rc; r++) {
                const double *sp = spec + (size_t)r * 2 * parts;
                for (ST_int c = 0; c < parts && sp[2 * c] > 0; c++) {
                    const double *xc = x + ((size_t)sp[2 * c] - 1) * FVL_MAKE_ROWS, level = sp[2 * c + 1];
                    for (ST_int i = 0; i < rows; i++) {
                        if (!keep[i]) continue;
                        /* a missing part makes the product missing, as in
                         * fvrevar's variables */
                        if (!(xc[i] < missing) || (c && !(out[i] < missing))) {
                            out[i] = missing;
                            continue;
                        }
                        const double v = level >= 0 ? (xc[i] == level ? 1.0 : 0.0) : xc[i];
                        out[i] = c ? out[i] * v : v;
                    }
                }
                for (ST_int i = 0; i < rows && !rc; i++)
                    rc = IO_VSTORE_FN(sources + r + 1, row + i, keep[i] ? out[i] : missing);
            }
            if (rc > error) error = rc;
            stop = rc != 0;
        }
        free(x);
    }
    free(spec);
    return error ? error : ctools_scal_save("__ctools_fvx_made", (ST_double)made);
}

ST_retcode hdfe_fvlevels_main(const char *args)
{
    if (args && strstr(args, "rows")) return fvl_rows();
    if (args && strstr(args, "make")) return fvl_make();
    const ST_int marker = SF_nvars();
    if (marker < 2) return 198;
    for (ST_int j = 1; j <= marker; j++)
        if (SF_var_is_string(j)) return 109;
    const ST_int first = SF_in1(), last = SF_in2();
    if (first < 1 || last > SF_nobs()) return 198;
    const size_t n = last >= first ? (size_t)last - first + 1 : 0;
    const size_t blocks = n ? 1 + (n - 1) / CTOOLS_FVL_BLOCK : 0;
    const ST_int k = marker - 1;
    const size_t span = (size_t)CTOOLS_FVL_MAX + 1;
    int threads = ctools_get_max_threads();
    if (threads < 1) threads = 1;
    if (blocks && (size_t)threads > blocks) threads = (int)blocks;
    if (!blocks) threads = 1;
    /* one presence table per thread and variable (64 KB each), OR'ed after */
    unsigned char *seen = (unsigned char *)calloc((size_t)threads * (size_t)k, span);
    int *bad = (int *)calloc((size_t)k, sizeof(int));
    if (!seen || !bad) {
        free(seen); free(bad);
        return 920;
    }
    ST_IIIDp read_value = (_stata_)->vdata;
    const double missing = SV_missval;
    int error = 0;
#pragma omp parallel num_threads(threads) if(threads > 1 && n >= 32768) reduction(max:error)
    {
        int t = 0;
#ifdef _OPENMP
        t = omp_get_thread_num();
#endif
        unsigned char keep[CTOOLS_FVL_BLOCK];
        int my_bad[64] = {0};   /* k is checked below */
        int *badv = k <= 64 ? my_bad : NULL;
#pragma omp for schedule(dynamic, 1)
        for (size_t b = 0; b < blocks; b++) {
            const size_t offset = b * CTOOLS_FVL_BLOCK;
            const size_t count = n - offset < CTOOLS_FVL_BLOCK ? n - offset : CTOOLS_FVL_BLOCK;
            const ST_int row = first + (ST_int)offset;
            int rc = 0, active = 0;
            for (size_t i = 0; i < count && !rc; i++) {
                double v;
                rc = read_value(marker, row + (ST_int)i, &v);
                keep[i] = !rc && v != 0 && v < missing;
                active |= keep[i];
            }
            for (ST_int j = 0; j < k && !rc && active; j++) {
                unsigned char *tab = seen + ((size_t)t * (size_t)k + (size_t)j) * span;
                for (size_t i = 0; i < count; i++) {
                    if (!keep[i]) continue;
                    double v;
                    rc = read_value(j + 1, row + (ST_int)i, &v);
                    if (rc) break;
                    if (!(v < missing)) continue;
                    if (v >= 0 && v <= CTOOLS_FVL_MAX && v == floor(v)) tab[(size_t)v] = 1;
                    else if (badv) badv[j] = 1;
                    else {
#pragma omp atomic write
                        bad[j] = 1;
                    }
                }
            }
            if (rc > error) error = rc;
        }
        if (badv)
            for (ST_int j = 0; j < k; j++)
                if (badv[j]) {
#pragma omp atomic write
                    bad[j] = 1;
                }
    }
    ST_retcode rc = error;
    char name[64];
    for (ST_int j = 0; j < k && !rc; j++) {
        /* OR the thread tables into the first */
        unsigned char *tab0 = seen + (size_t)j * span;
        for (int t = 1; t < threads; t++) {
            const unsigned char *tab = seen + ((size_t)t * (size_t)k + (size_t)j) * span;
            for (size_t v = 0; v < span; v++) tab0[v] |= tab[v];
        }
        size_t nlev = 0;
        for (size_t v = 0; v < span; v++) nlev += tab0[v];
        char *list = (char *)malloc(nlev * 7 + 1);
        if (!list) { rc = 920; break; }
        size_t len = 0;
        list[0] = '\0';
        for (size_t v = 0; v < span; v++)
            if (tab0[v]) len += (size_t)snprintf(list + len, 8, len ? " %u" : "%u", (unsigned)v);
        snprintf(name, sizeof(name), "_ctools_fvl_%d", (int)j + 1);
        rc = SF_macro_save(name, list);
        free(list);
        if (rc) break;
        snprintf(name, sizeof(name), "_ctools_fvl_ok_%d", (int)j + 1);
        rc = SF_macro_save(name, (bad[j] || !nlev) ? "0" : "1");
    }
    free(seen);
    free(bad);
    return rc;
}
