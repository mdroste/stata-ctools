/* Exact tuple counts. Loaded rows and permutations use zero-based indices.
 * All allocations are local to a call. */
#include "cdistinct_impl.h"
#include "ctools_config.h"
#include "ctools_types.h"
#include "ctools_alloc.h"
#include "ctools_key_bitmap.h"
#include "ctools_order.h"
#include "ctools_parse.h"
#include "ctools_runtime.h"
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>

static int missing_key(const stata_data *d, size_t row, int nkeys, double missval)
{
    for (int k = 0; k < nkeys; k++)
    {
        const stata_variable *v = &d->vars[k];
        if (v->type == STATA_TYPE_DOUBLE ? v->data.dbl[row] >= missval
                                         : !v->data.str[row] || !v->data.str[row][0])
            return 1;
    }
    return 0;
}

/* The table borrows rows from the loaded columns. Zero denotes an empty slot;
 * occupied slots hold row + 1 and a hash used only to reject unequal keys.
 * Hash matches always receive an exact comparison, including missing codes. */
typedef struct
{
    size_t row;
    uint64_t hash;
} cdistinct_entry;

static uint64_t cdistinct_mix(uint64_t x)
{
    x ^= x >> 30;
    x *= UINT64_C(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x *= UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
}

static int cdistinct_row_hash(const stata_data *d, size_t row, int nk, int missing, double missval,
                              uint64_t *hash)
{
    uint64_t h = 0;
    for (int k = 0; k < nk; k++)
    {
        const stata_variable *v = &d->vars[k];
        uint64_t bits = 0;
        if (v->type == STATA_TYPE_DOUBLE)
        {
            double x = v->data.dbl[row];
            if (!missing && x >= missval)
                return 0;
            /* Stata treats negative and positive zero as the same value. */
            if (x != 0)
                memcpy(&bits, &x, sizeof(bits));
        }
        else
        {
            const unsigned char *s = (const unsigned char *)v->data.str[row];
            if (!missing && !*s)
                return 0;
            bits = UINT64_C(14695981039346656037);
            for (; *s; s++)
                bits = (bits ^ *s) * UINT64_C(1099511628211);
        }
        h = cdistinct_mix(h ^ bits ^ UINT64_C(0x9e3779b97f4a7c15));
    }
    *hash = h;
    return 1;
}

static ST_retcode cdistinct_grow(cdistinct_entry **table, size_t *capacity)
{
    if (*capacity > SIZE_MAX / 2 / sizeof(**table))
        return 920;
    size_t next = *capacity ? *capacity * 2 : 64;
    cdistinct_entry *entries = calloc(next, sizeof(*entries));
    if (!entries)
        return 920;
    for (size_t j = 0; j < *capacity; j++)
    {
        if (!(*table)[j].row)
            continue;
        size_t slot = (*table)[j].hash & (next - 1);
        while (entries[slot].row)
            slot = (slot + 1) & (next - 1);
        entries[slot] = (*table)[j];
    }
    free(*table);
    *table = entries;
    *capacity = next;
    return 0;
}

typedef struct
{
    cdistinct_entry *entries;
    size_t capacity, count;
} cdistinct_table;

/* Return 1 when the bounded table fills, -1 on allocation failure. */
static inline int cdistinct_insert(cdistinct_table *t, const stata_data *d, const int *keys,
                                   int nk, size_t row, uint64_t hash, size_t limit)
{
    if (!t->capacity && cdistinct_grow(&t->entries, &t->capacity))
        return -1;
    size_t slot = hash & (t->capacity - 1);
    while (t->entries[slot].row)
    {
        if (t->entries[slot].hash == hash &&
            !ctools_compare_rows(d, t->entries[slot].row - 1, keys, d, row, keys, nk))
            return 0;
        slot = (slot + 1) & (t->capacity - 1);
    }
    if (t->count >= t->capacity - t->capacity / 4)
    {
        if (t->capacity == limit)
            return 1;
        if (cdistinct_grow(&t->entries, &t->capacity))
            return -1;
        slot = hash & (t->capacity - 1);
        while (t->entries[slot].row)
            slot = (slot + 1) & (t->capacity - 1);
    }
    t->entries[slot] = (cdistinct_entry){row + 1, hash};
    t->count++;
    return 0;
}

/* Each partition retains just one row per distinct tuple. Merge these into
 * the first partition by exact comparison, without numbering or sorting
 * the groups. Higher cardinality asks for a larger shared table. */
static ST_retcode cdistinct_hash_count(const stata_data *d, const int *keys, int nk, int missing,
                                       size_t *total, size_t *distinct, int *overflow, int team)
{
    const size_t n = d->nobs;
    const double missval = SV_missval;
    /* At most 64 KiB per small trial, 256 KiB per large partition. */
    const size_t limit = n >= 2 * MIN_OBS_PER_THREAD ? 16384 : 4096;
    cdistinct_table *tables = calloc((size_t)team, sizeof(*tables));
    if (!tables)
        return 920;
    size_t count = 0;
    int failed = 0, full = 0;
    #pragma omp parallel for schedule(static) num_threads(team) if (team > 1) \
        reduction(+:count) reduction(|:failed,full)
    for (int part = 0; part < team; part++)
    {
        cdistinct_table t = {0};
        const size_t begin = n * (size_t)part / team, end = n * (size_t)(part + 1) / team;
        for (size_t i = begin; i < end; i++)
        {
            uint64_t hash;
            if (!cdistinct_row_hash(d, i, nk, missing, missval, &hash))
                continue;
            count++;
            int rc = cdistinct_insert(&t, d, keys, nk, i, hash, limit);
            if (rc)
            {
                failed |= rc < 0;
                full |= rc > 0;
                break;
            }
        }
        tables[part] = t;
    }
    for (int part = 1; !failed && !full && part < team; part++)
        for (size_t i = 0; i < tables[part].capacity; i++)
        {
            cdistinct_entry entry = tables[part].entries[i];
            if (!entry.row)
                continue;
            int rc = cdistinct_insert(tables, d, keys, nk, entry.row - 1, entry.hash, limit);
            if (rc)
            {
                failed = rc < 0;
                full = rc > 0;
                break;
            }
        }
    *overflow = full;
    *total = count;
    *distinct = tables[0].count;
    for (int part = 0; part < team; part++)
        free(tables[part].entries);
    free(tables);
    return failed ? 920 : 0;
}

/* High cardinality: publish one representative per tuple. All rows are
 * immutable before the team starts, so a relaxed CAS suffices. The low
 * hash bits select a slot, the high bits reject most collisions without
 * touching a random row. Equal fingerprints still require an exact match. */
static int cdistinct_shared_count(const stata_data *d, const int *keys, int nk, int missing,
                                  size_t *total, size_t *distinct, int team)
{
    const size_t n = d->nobs;
    const size_t limit = CTOOLS_WORKSPACE_BUDGET / sizeof(_Atomic uint64_t);
    if (n > limit)
        return 0;
    size_t capacity = 1;
    while (capacity < n + n / 2)
        capacity *= 2;
    if (capacity > limit)
        return 0;
    _Atomic uint64_t *table = ctools_safe_calloc2(capacity, sizeof(*table));
    if (!table)
        return 0;
    const double missval = SV_missval;
    size_t count = 0, groups = 0;
    #pragma omp parallel for schedule(static) num_threads(team) if (team > 1) reduction(+:count,groups)
    for (size_t i = 0; i < n; i++)
    {
        uint64_t hash;
        if (!cdistinct_row_hash(d, i, nk, missing, missval, &hash))
            continue;
        count++;
        const uint64_t entry = (hash & UINT64_C(0xffffffff00000000)) | (i + 1);
        size_t slot = hash & (capacity - 1);
        for (;;)
        {
            uint64_t old = atomic_load_explicit(&table[slot], memory_order_relaxed);
            if (!old && atomic_compare_exchange_strong_explicit(
                            &table[slot], &old, entry, memory_order_relaxed, memory_order_relaxed))
            {
                groups++;
                break;
            }
            if ((old >> 32) == (hash >> 32) &&
                !ctools_compare_rows(d, (uint32_t)old - 1, keys, d, i, keys, nk))
                break;
            slot = (slot + 1) & (capacity - 1);
        }
    }
    free(table);
    *total = count;
    *distinct = groups;
    return 1;
}

/* A nonmissing tuple cannot equal a tuple containing a missing field.
 * Comparing with the immediate predecessor therefore counts each valid
 * run once, including when a run straddles two partitions. */
static int cdistinct_ordered(const stata_data *d, const int *keys, int nk, int missing,
                             const perm_idx_t *order, size_t *total, size_t *distinct, int team)
{
    const double missval = SV_missval;
    size_t count = 0, runs = 0;
    int disorder = 0;
    #pragma omp parallel for schedule(static) num_threads(team) if (team > 1) \
        reduction(+:count,runs) reduction(|:disorder)
    for (size_t i = 0; i < d->nobs; i++)
    {
        size_t row = order ? order[i] : i;
        int cmp = i ? ctools_compare_rows(d, order ? order[i - 1] : i - 1, keys, d, row, keys, nk) : -1;
        disorder |= cmp > 0;
        if (!missing && missing_key(d, row, nk, missval))
            continue;
        runs += cmp != 0;
        count++;
    }
    *total = count;
    *distinct = runs;
    return !disorder;
}

static ST_retcode cdistinct_fast_count(stata_data *d, const int *keys, int nk, int missing,
                                       size_t *total, size_t *distinct)
{
    const size_t n = d->nobs;
    const size_t useful = n / 8192;
    const int team = useful < 2 ? 1 : ctools_workspace_threads(ctools_get_openmp_threads(), useful, 0);

    /* Reject disorder cheaply before committing to a full ordered scan. */
    size_t probe = n < 64 ? n : 64, i;
    for (i = 1; i < probe; i++)
        if (ctools_compare_rows(d, i - 1, keys, d, i, keys, nk) > 0)
            break;
    if (i >= probe && cdistinct_ordered(d, keys, nk, missing, NULL, total, distinct, team))
        return 0;

    stata_retcode bitmap = ctools_key_bitmap(d, nk, team, CTOOLS_BITMAP_COUNT, NULL, distinct);
    if (bitmap != STATA_ERR_UNSUPPORTED_TYPE)
    {
        *total = n;
        return ctools_stata_rc(bitmap);
    }
    int overflow = 0;
    ST_retcode rc = cdistinct_hash_count(d, keys, nk, missing, total, distinct, &overflow, team);
    if (rc || !overflow)
        return rc;
    if (cdistinct_shared_count(d, keys, nk, missing, total, distinct, team))
        return 0;
    if (n > SIZE_MAX / sizeof(*d->sort_order))
        return 920;
    /* stata_data owns this buffer and releases it with aligned_free. */
    d->sort_order = ctools_cacheline_alloc(n * sizeof(*d->sort_order));
    if (!d->sort_order)
        return 920;
    #pragma omp parallel for schedule(static) num_threads(team) if (team > 1)
    for (size_t j = 0; j < n; j++)
        d->sort_order[j] = j;
    rc = ctools_stata_rc(ctools_order_stable(d, keys, nk));
    if (rc)
        return rc;
    cdistinct_ordered(d, keys, nk, missing, d->sort_order, total, distinct, team);
    return 0;
}

/* Phase times of one call, in seconds, for verbose. The ado adds them up over
 * its calls (one per variable, or one for joint) and drops the scalars. */
static ST_retcode cdistinct_save_times(double t_start, double t_parse, double t_load,
                                       double t_count, double t_end)
{
    ST_retcode rc = SF_scal_save("_cdistinct_time_parse", t_parse - t_start);
    if (!rc)
        rc = SF_scal_save("_cdistinct_time_load", t_load - t_parse);
    if (!rc)
        rc = SF_scal_save("_cdistinct_time_count", t_count - t_load);
    if (!rc)
        rc = SF_scal_save("_cdistinct_time_cleanup", t_end - t_count);
    if (!rc)
        rc = SF_scal_save("_cdistinct_time_total", t_end - t_start);
    if (!rc)
        rc = SF_scal_save("_cdistinct_threads_max", (double)ctools_get_max_threads());
    if (!rc)
        rc = SF_scal_save("_cdistinct_openmp_enabled", (double)CTOOLS_OPENMP_ENABLED);
    return rc;
}

ST_retcode cdistinct_main(const char *args)
{
    double t_start = ctools_timer_seconds();
    int nk = 0;
    if (ctools_parse_int_option(args, "nkeys", &nk) != CTOOLS_PARSE_OK || nk < 1 ||
        nk >= SF_nvars() || SF_nvars() != nk + 1 || SF_var_is_string(nk + 1))
        return 198;
    int missing = ctools_parse_bool_option(args, "missing");
    int verbose = ctools_parse_bool_option(args, "verbose");
    ctools_filtered_data fd;
    ctools_filtered_data_init(&fd);
    int *cols = malloc((size_t)nk * sizeof(*cols));
    ST_retcode rc = 920;
    double t_parse = 0, t_load = 0, t_count = 0;
    if (!cols)
        goto done;
    for (int k = 0; k < nk; k++)
        cols[k] = k + 1;
    t_parse = ctools_timer_seconds();
    int selection = ctools_parse_bool_option(args, "skipif") ? CTOOLS_LOAD_SKIP_IF : CTOOLS_LOAD_MARKER;
    rc = ctools_stata_rc(ctools_data_load(&fd, cols, nk, 1, SF_nobs(),
                                          selection | CTOOLS_LOAD_NO_SORT_ORDER | CTOOLS_LOAD_SMALL_TILES));
    if (rc)
        goto done;
    t_load = ctools_timer_seconds();
    for (int k = 0; k < nk; k++)
        cols[k] = k;
    size_t total, distinct;
    rc = cdistinct_fast_count(&fd.data, cols, nk, missing, &total, &distinct);
    if (rc)
        goto done;
    char value[32];
    snprintf(value, sizeof(value), "%zu", total);
    rc = SF_macro_save("_ctools_count_N", value);
    if (rc)
        goto done;
    snprintf(value, sizeof(value), "%zu", distinct);
    rc = SF_macro_save("_ctools_count_distinct", value);
    t_count = ctools_timer_seconds();
done:
    free(cols);
    ctools_filtered_data_free(&fd);
    if (!rc && verbose)
        rc = cdistinct_save_times(t_start, t_parse, t_load, t_count, ctools_timer_seconds());
    return rc;
}
