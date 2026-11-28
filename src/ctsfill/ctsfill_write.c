/*
    ctsfill_write.c
    The added observations of the medium route

    ctsf_store_fills writes only the panel, time and marker of the added rows,
    for the route that leaves the other variables to Stata (strL data, wide
    data, no memory for a stage). The staged route's store is in
    ctsfill_stage.c.
*/
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "ctools_transport_internal.h"
#include "ctsfill_internal.h"

#define CTSF_CELLS_PER_THREAD 65536

static int ctsf_store_threads(size_t nobs, size_t nvars)
{
#ifdef _OPENMP
    size_t cells;
    int threads = ctools_get_max_threads();
    if (threads < 1)
        threads = 1;
    if (ctools_safe_mul_size(nobs, nvars, &cells) == 0 &&
        cells / CTSF_CELLS_PER_THREAD < (size_t)threads)
        threads = (int)(cells / CTSF_CELLS_PER_THREAD);
    return threads < 1 ? 1 : threads;
#else
    (void)nobs;
    (void)nvars;
    return 1;
#endif
}

stata_retcode ctsf_store_fills(const ctsf_plan *plan, int panel_var, int time_var, int gen_var,
                               size_t obs1)
{
    const size_t n = plan->nadd;
    if (n == 0)
        return STATA_OK;
    if (!plan->fill_time || (panel_var > 0 && !plan->fill_panel) || time_var < 1)
        return STATA_ERR_INVALID_INPUT;
    stata_retcode rc = ctools_io_validate_range(obs1, n);
    if (!rc)
        rc = ctools_io_validate_variable(time_var, 0);
    if (!rc && panel_var > 0)
        rc = ctools_io_validate_variable(panel_var, 0);
    if (!rc && gen_var > 0)
        rc = ctools_io_validate_variable(gen_var, 0);
    if (rc)
        return rc;
    const int threads = ctsf_store_threads(n, 3);
    atomic_int error = 0;
    (void)threads;
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
    for (size_t i = 0; i < n; i++)
    {
        if (atomic_load_explicit(&error, memory_order_relaxed))
            continue;
        ST_IIID store_fn = IO_VSTORE_FN;
        ST_int obs = (ST_int)(obs1 + i);
        int io_rc = store_fn((ST_int)time_var, obs, plan->fill_time[i]);
        if (!io_rc && panel_var > 0)
            io_rc = store_fn((ST_int)panel_var, obs, plan->fill_panel[i]);
        if (!io_rc && gen_var > 0)
            io_rc = store_fn((ST_int)gen_var, obs, 1.0);
        if (io_rc)
            ctools_io_record_io_error(&error, ctools_spi_status(io_rc, STATA_ERR_STATA_WRITE));
    }
    ctools_memory_barrier();
    return ctools_io_store_status((int)atomic_load(&error));
}
