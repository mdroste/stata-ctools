/* Linear or local cubic interpolation after one stable index sort. */
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include "cinterpolate_impl.h"
#include "ctools_types.h"
#include "ctools_order.h"
#include "ctools_config.h"
#include "ctools_parse.h"
#include "ctools_runtime.h"

/* Stata on Windows enters with x87 precision set to 53 bits, while OpenMP
 * workers start with 64 bits. Our long-double sums and cubic products need
 * the same precision on every thread, including an already-created team.
 * Change only the precision bits and restore the caller/worker control word. */
static unsigned short interpolation_precision_begin(void)
{
    unsigned short saved = 0;
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__))
    __asm__ volatile ("fnstcw %0" : "=m" (saved));
    unsigned short extended = saved | 0x0300;
    __asm__ volatile ("fldcw %0" : : "m" (extended) : "memory");
#endif
    return saved;
}

static void interpolation_precision_end(unsigned short saved)
{
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__))
    __asm__ volatile ("fldcw %0" : : "m" (saved) : "memory");
#else
    (void)saved;
#endif
}

static double line(double x, double x0, double y0, double x1, double y1)
{
    double m = (y1 - y0) / (x1 - x0);
    double b = y0 - m * x0;
    double v = m * x + b;
    return isfinite(v) && v < SV_missval && v > -SV_missval ? v : SV_missval;
}

/* Newton divided differences on four distinct anchors. Subtract nearby
 * values before scaling by a narrow interval. In particular the differences
 * of a constant are exactly zero even at adjacent floating-point x values. */
static double cubic_value(double target, const double *x, const double *out, const perm_idx_t *p,
                          const size_t anchors[4])
{
    long double u[4], d[4];
    for (int i = 0; i < 4; i++)
    {
        u[i] = x[p[anchors[i]]];
        d[i] = out[p[anchors[i]]];
    }
    /* Keep the powers of the spacing in range when long double has
     * double's exponent range. Scaling by powers of two is exact. */
    int exponent = ilogbl(fmaxl(fabsl(u[0]), fabsl(u[3])));
    long double t = target;
    if (exponent < -200 || exponent > 200)
    {
        for (int i = 0; i < 4; i++)
            u[i] = scalbnl(u[i], -exponent);
        t = scalbnl(t, -exponent);
    }
    for (int order = 1; order < 4; order++)
        for (int i = 3; i >= order; i--)
            d[i] = (d[i] - d[i - 1]) / (u[i] - u[i - order]);
    long double value = d[3];
    for (int i = 2; i >= 0; i--)
        value = d[i] + (t - u[i]) * value;
    return isfinite(value) && value < SV_missval && value > -SV_missval ? (double)value
                                                                        : SV_missval;
}

/* Phase times of the call, in seconds, for verbose; the wrapper shows them
 * and drops the scalars. t: start, loaded, sorted, interpolated, stored (a
 * stamp not reached, as with no rows, takes the one before it); rows and
 * groups are those interpolated. */
static ST_retcode cinterpolate_save_times(double *t, double end, size_t rows, size_t groups)
{
    for (int i = 1; i < 5; i++)
        if (!t[i])
            t[i] = t[i - 1];
    ST_retcode rc = SF_scal_save("_cinterpolate_time_load", t[1] - t[0]);
    if (!rc)
        rc = SF_scal_save("_cinterpolate_time_sort", t[2] - t[1]);
    if (!rc)
        rc = SF_scal_save("_cinterpolate_time_interpolate", t[3] - t[2]);
    if (!rc)
        rc = SF_scal_save("_cinterpolate_time_store", t[4] - t[3]);
    if (!rc)
        rc = SF_scal_save("_cinterpolate_time_cleanup", end - t[4]);
    if (!rc)
        rc = SF_scal_save("_cinterpolate_time_total", end - t[0]);
    if (!rc)
        rc = SF_scal_save("_cinterpolate_rows", (double)rows);
    if (!rc)
        rc = SF_scal_save("_cinterpolate_groups", (double)groups);
    if (!rc)
        rc = SF_scal_save("_cinterpolate_threads_max", (double)ctools_get_max_threads());
    if (!rc)
        rc = SF_scal_save("_cinterpolate_openmp_enabled", (double)CTOOLS_OPENMP_ENABLED);
    return rc;
}

ST_retcode cinterpolate_main(const char *args)
{
    int nby, epolate, verbose;
    if (ctools_parse_next_int(&args, &nby) || nby < 0 || ctools_parse_next_int(&args, &epolate) ||
        ctools_parse_next_int(&args, &verbose))
        return 198;
    const int marker = ctools_parse_bool_option(args, "touse");
    const int skipif = ctools_parse_bool_option(args, "skipif");
    if (nby != SF_nvars() - 3 - marker || (marker && (skipif || SF_var_is_string(SF_nvars()))))
        return 198;
    int cubic = ctools_parse_bool_option(args, "cubic");
    if (cubic && epolate)
        return 198;
    /* verbose: start, loaded, sorted, interpolated, stored */
    double times[5] = {0};
    size_t nrows = 0, ngroups = 0;
    if (verbose)
        times[0] = ctools_timer_seconds();
    ctools_filtered_data fd;
    ctools_filtered_data_init(&fd);
    int rc = 0;
    int *vars = malloc((nby + 2) * sizeof(*vars));
    int *keys = malloc((nby + 1) * sizeof(*keys));
    size_t *groups = NULL;
    double *out = NULL;
    size_t nmissing = (size_t)SF_nobs();
    if (!vars || !keys)
    {
        rc = 920;
        goto done;
    }
    for (int k = 0; k < nby + 2; k++)
        vars[k] = k + 1;
    for (int k = 0; k < nby; k++)
        keys[k] = k + 2;
    keys[nby] = 1;
    int flags = marker ? CTOOLS_LOAD_MARKER : skipif ? CTOOLS_LOAD_SKIP_IF : CTOOLS_LOAD_CHECK_IF;
    if ((rc = ctools_stata_rc(ctools_data_load(&fd, vars, nby + 2, 0, 0, flags))))
    {
        goto done;
    }
    size_t n = fd.data.nobs;
    if (!n)
        goto done;
    if (fd.data.vars[0].type != STATA_TYPE_DOUBLE || fd.data.vars[1].type != STATA_TYPE_DOUBLE)
    {
        rc = 109;
        goto done;
    }
    if (verbose)
        times[1] = ctools_timer_seconds();
    if ((rc = ctools_stata_rc(ctools_order_stable(&fd.data, keys, nby + 1))))
    {
        goto done;
    }
    if (verbose)
        times[2] = ctools_timer_seconds();
    groups = malloc((nby ? n + 1 : 2) * sizeof(*groups));
    out = malloc(n * sizeof(*out));
    if (!groups || !out)
    {
        rc = 920;
        goto done;
    }
    const double *x = fd.data.vars[1].data.dbl, *y = fd.data.vars[0].data.dbl;
    const perm_idx_t *p = fd.data.sort_order;
/* Group discovery and initialization are bandwidth-sized parallel scans.
 * Compact flags in place afterward; writes never overtake unread flags. */
#pragma omp parallel for schedule(static) num_threads(ctools_get_max_threads()) if (n > 10000)
    for (size_t i = 0; i < n; i++)
    {
        out[i] = SV_missval;
        if (nby)
            groups[i] =
                i && ctools_compare_rows(&fd.data, p[i - 1], keys, &fd.data, p[i], keys, nby);
    }
    size_t ng = 1;
    groups[0] = 0;
    if (nby)
        for (size_t i = 1; i < n; i++)
            if (groups[i])
                groups[ng++] = i;
    groups[ng] = n;
    if (verbose)
    {
        nrows = n;
        ngroups = ng;
    }
#pragma omp parallel num_threads(ctools_get_max_threads()) if (n > 10000 && ng > 1)
    {
        unsigned short precision = interpolation_precision_begin();
#pragma omp for schedule(dynamic, 16)
        for (size_t g = 0; g < ng; g++)
        {
            size_t begin = groups[g], end = groups[g + 1];
            size_t first = end, last = end, second = end;
            size_t anchors[4], nanchors = 0;
            for (size_t a = begin; a < end;)
            {
                size_t b = a + 1, count = 0;
                long double sum = 0;
                while (b < end && x[p[b]] == x[p[a]])
                    b++;
                if (x[p[a]] < SV_missval)
                {
                    for (size_t j = a; j < b; j++)
                        if (y[p[j]] < SV_missval)
                        {
                            sum += y[p[j]];
                            count++;
                        }
                    if (count)
                    {
                        /* On platforms with double-width long double an
                         * otherwise valid tied mean can overflow its sum. */
                        if (!isfinite(sum))
                        {
                            sum = 0;
                            for (size_t j = a; j < b; j++)
                                if (y[p[j]] < SV_missval)
                                    sum += (long double)y[p[j]] / count;
                            count = 1;
                        }
                        double mean = (double)(sum / count);
                        if (!isfinite(mean) || fabs(mean) >= SV_missval)
                        {
                            a = b;
                            continue;
                        }
                        for (size_t j = a; j < b; j++)
                            out[p[j]] = mean;
                        if (cubic)
                        {
                            /* Fill only the middle interval once its second right
                             * anchor is known. Each gap is visited at most once. */
                            if (nanchors == 4)
                            {
                                for (int k = 0; k < 3; k++)
                                    anchors[k] = anchors[k + 1];
                                nanchors = 3;
                            }
                            anchors[nanchors++] = a;
                            if (nanchors == 4)
                                for (size_t j = anchors[1] + 1; j < anchors[2]; j++)
                                    if (out[p[j]] >= SV_missval)
                                        out[p[j]] = cubic_value(x[p[j]], x, out, p, anchors);
                            a = b;
                            continue;
                        }
                        if (first == end)
                            first = a;
                        else
                        {
                            if (second == end)
                                second = a;
                            for (size_t j = last + 1; j < a; j++)
                                if (out[p[j]] >= SV_missval)
                                    out[p[j]] = line(x[p[j]], x[p[last]], out[p[last]], x[p[a]], mean);
                        }
                        last = a;
                    }
                }
                a = b;
            }
            if (epolate && second != end)
            {
                /* Native ipolate obtains endpoint slopes from adjacent rows after
                 * interpolation. Reusing original anchors changes rounding when
                 * the neighboring row was interpolated. Skip duplicate x values. */
                size_t left = end, right = end;
                for (size_t j = first; j + 1 < end; j++)
                {
                    if (x[p[j + 1]] >= SV_missval || x[p[j]] == x[p[j + 1]] ||
                        out[p[j]] >= SV_missval || out[p[j + 1]] >= SV_missval)
                        continue;
                    if (left == end)
                        left = j;
                    right = j;
                }
                if (left != end)
                {
                    for (size_t j = begin; j < first; j++)
                        out[p[j]] =
                            line(x[p[j]], x[p[left]], out[p[left]], x[p[left + 1]], out[p[left + 1]]);
                    for (size_t j = last + 1; j < end; j++)
                        if (x[p[j]] < SV_missval && out[p[j]] >= SV_missval)
                            out[p[j]] = line(x[p[j]], x[p[right]], out[p[right]], x[p[right + 1]],
                                             out[p[right + 1]]);
                }
            }
        }
        interpolation_precision_end(precision);
    }
    if (verbose)
        times[3] = ctools_timer_seconds();
    /* Include excluded observations: their initialized destination stays missing. */
    for (size_t i = 0; i < n; i++)
        if (isfinite(out[i]) && fabs(out[i]) < SV_missval)
            nmissing--;
        else
            out[i] = SV_missval;
    if ((rc = ctools_stata_rc(ctools_store_filtered_rowpar(out, n, nby + 3, fd.obs_map))))
    {
        goto done;
    }
    if (verbose)
        times[4] = ctools_timer_seconds();
done:
    if (!rc)
    {
        char count[32];
        snprintf(count, sizeof(count), "%zu", nmissing);
        rc = SF_macro_save("_cinterpolate_nmissing", count);
    }
    free(vars);
    free(keys);
    free(groups);
    free(out);
    ctools_filtered_data_free(&fd);
    if (!rc && verbose)
        rc = cinterpolate_save_times(times, ctools_timer_seconds(), nrows, ngroups);
    return rc;
}
