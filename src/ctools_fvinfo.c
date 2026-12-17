/*
 * ctools_fvinfo.c - factor-variable support for posting estimation results
 *
 * ctools_fv_hrows picks the rows on which an ado posts with buildfvinfo in a
 * small frame (src/ado/_ctools_fvpost.ado). See ctools_fvinfo.h.
 *
 * Part of the ctools suite for Stata.
 */

#include "ctools_fvinfo.h"
#include "ctools_config.h"
#include "ctools_spi.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Variables in one group (a term's factor variables) */
#define FVH_MAXP 32 /* (_ctools_fvh_groups in src/ado/_ctools_fvpost.ado) */
/* Rows a chunk of the parallel scan takes at least */
#define FVH_CHUNK_ROWS 100000

/* ------------------------------------------------------------------------
 * A table of cells: the distinct tuples of a group's values, each with the
 * first CTOOLS_FVH_PER_CELL rows it was seen in (ascending)
 * ------------------------------------------------------------------------ */
typedef struct
{
    ST_int P;
    size_t mask;    /* capacity - 1 */
    size_t used;
    size_t limit;   /* cells allowed */
    double *keys;   /* capacity x P */
    ST_int *rows;   /* capacity x CTOOLS_FVH_PER_CELL */
    unsigned char *n; /* rows recorded; 0xff marks an empty slot */
} fvh_table;

static inline uint64_t fvh_mix(uint64_t x)
{
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return x;
}

static inline uint64_t fvh_bits(double v)
{
    uint64_t u;
    if (v == 0)
        v = 0.0; /* -0 and 0 are one level */
    memcpy(&u, &v, sizeof(u));
    return u;
}

static void fvh_table_free(fvh_table *t)
{
    free(t->keys);
    free(t->rows);
    free(t->n);
    memset(t, 0, sizeof(*t));
}

static int fvh_table_init(fvh_table *t, ST_int P, size_t limit)
{
    size_t cap = 16;
    while (cap < 2 * limit + 2)
        cap <<= 1;
    memset(t, 0, sizeof(*t));
    t->P = P;
    t->mask = cap - 1;
    t->limit = limit;
    t->keys = (double *)malloc(cap * (size_t)P * sizeof(double));
    t->rows = (ST_int *)malloc(cap * CTOOLS_FVH_PER_CELL * sizeof(ST_int));
    t->n = (unsigned char *)malloc(cap);
    if (!t->keys || !t->rows || !t->n)
    {
        fvh_table_free(t);
        return -1;
    }
    memset(t->n, 0xff, cap);
    return 0;
}

/* The slot of the tuple key (inserted when new); -1 when the table is full */
static inline long fvh_slot(fvh_table *t, const double *key)
{
    const ST_int P = t->P;
    uint64_t h = 0x9e3779b97f4a7c15ULL;
    for (ST_int p = 0; p < P; p++)
        h = fvh_mix(h ^ fvh_bits(key[p]));
    size_t s = (size_t)h & t->mask;
    while (t->n[s] != 0xff)
    {
        const double *k = t->keys + s * (size_t)P;
        ST_int p = 0;
        while (p < P && fvh_bits(k[p]) == fvh_bits(key[p]))
            p++;
        if (p == P)
            return (long)s;
        s = (s + 1) & t->mask;
    }
    if (t->used >= t->limit)
        return -1;
    t->used++;
    memcpy(t->keys + s * (size_t)P, key, (size_t)P * sizeof(double));
    t->n[s] = 0;
    return (long)s;
}

/* Records row r of the cell in slot s, while it has fewer than the rows kept */
static inline void fvh_add(fvh_table *t, long s, ST_int r)
{
    if (t->n[s] < CTOOLS_FVH_PER_CELL)
        t->rows[(size_t)s * CTOOLS_FVH_PER_CELL + t->n[s]++] = r;
}

static int fvh_cmp_int(const void *a, const void *b)
{
    const ST_int x = *(const ST_int *)a, y = *(const ST_int *)b;
    return (x > y) - (x < y);
}

/* The cells of one group over rows [r0, r1): 0, 1 when the table filled
 * up, or an SPI return code */
static ST_retcode fvh_scan(fvh_table *t, const ST_int *vars, ST_int r0, ST_int r1,
                           const perm_idx_t *obs_map)
{
    double key[FVH_MAXP];
    for (ST_int r = r0; r < r1; r++)
    {
        const ST_int obs = obs_map ? (ST_int)obs_map[r] : r + 1;
        for (ST_int p = 0; p < t->P; p++)
        {
            ST_retcode rc = SF_vdata(vars[p], obs, &key[p]);
            if (rc)
                return rc;
        }
        const long s = fvh_slot(t, key);
        if (s < 0)
            return 1;
        fvh_add(t, s, r);
    }
    return 0;
}

ST_retcode ctools_fv_hrows(const char *stub, ST_int N, const perm_idx_t *obs_map)
{
    char name[64];
    ST_double v;
    ST_retcode rc = 0;
    int usable = 1;
    ST_int m = 0;
    ST_int *rows = NULL;
    ST_int *hvar = NULL;
    fvh_table *tabs = NULL;
    ST_int ntabs = 0;
    fvh_table all;
    memset(&all, 0, sizeof(all));

    snprintf(name, sizeof(name), "%s_hcap", stub);
    if (SF_scal_use(name, &v) != 0 || !(v >= 1 && v <= 1e8))
        return 0;
    const ST_int cap = (ST_int)v;
    if (N < 1)
    {
        usable = 0;
        goto done;
    }

    /* the factor variables and the groups */
    char vname[64], tname[64], hname[64];
    snprintf(vname, sizeof(vname), "%s_hvar", stub);
    snprintf(tname, sizeof(tname), "%s_hterm", stub);
    snprintf(hname, sizeof(hname), "%s_hrows", stub);
    const ST_int V = SF_col(vname);
    const ST_int G = SF_row(tname);
    const ST_int P = SF_col(tname);
    const ST_int nv = SF_nvars();
    if (V < 1 || SF_row(vname) != 1 || G < 1 || P < 1 || P > FVH_MAXP)
    {
        usable = 0;
        goto done;
    }
    hvar = (ST_int *)malloc((size_t)V * sizeof(ST_int));
    rows = (ST_int *)malloc((size_t)cap * sizeof(ST_int));
    if (!hvar || !rows)
    {
        rc = 920;
        goto done;
    }
    for (ST_int j = 0; j < V && usable; j++)
    {
        if (SF_mat_el(vname, 1, j + 1, &v) != 0 || !(v >= 1 && v <= nv) || v != floor(v))
            usable = 0;
        else
            hvar[j] = (ST_int)v;
    }

    /* evenly spaced rows (all of them in a small sample) */
    const ST_int spaced = N < CTOOLS_FVH_SPACED ? N : CTOOLS_FVH_SPACED;
    if (usable && spaced > cap)
        usable = 0;
    for (ST_int t = 0; usable && t < spaced; t++)
        rows[m++] = (ST_int)(((long long)t * N) / spaced);

    /* chunks of rows, each scanned into its own table, merged in order */
    ST_int chunks = 1;
#ifdef _OPENMP
    {
        const int threads = ctools_get_openmp_threads();
        const ST_int by_size = N / FVH_CHUNK_ROWS;
        chunks = threads < by_size ? threads : by_size;
        if (chunks < 1)
            chunks = 1;
    }
#endif
    const size_t limit = (size_t)(cap - spaced) / CTOOLS_FVH_PER_CELL + 1;
    tabs = (fvh_table *)calloc((size_t)chunks, sizeof(fvh_table));
    if (!tabs)
    {
        rc = 920;
        goto done;
    }
    ntabs = chunks;

    for (ST_int g = 0; g < G && usable && !rc; g++)
    {
        ST_int vars[FVH_MAXP];
        ST_int p = 0;
        for (ST_int q = 0; q < P && usable; q++)
        {
            if (SF_mat_el(tname, g + 1, q + 1, &v) != 0 || !(v >= 0 && v <= V) || v != floor(v))
                usable = 0;
            else if (v >= 1)
                vars[p++] = hvar[(ST_int)v - 1];
        }
        if (!usable || p == 0)
            break;
        if (fvh_table_init(&all, p, limit))
        {
            rc = 920;
            break;
        }
        int failed = 0;
        for (ST_int c = 0; c < chunks && !failed; c++)
            if (fvh_table_init(&tabs[c], p, limit))
                failed = 1;
        if (failed)
        {
            rc = 920;
            break;
        }
        ST_retcode scan_rc = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(chunks) if (chunks > 1) reduction(max : scan_rc)
#endif
        for (ST_int c = 0; c < chunks; c++)
        {
            const ST_int r0 = (ST_int)(((long long)c * N) / chunks);
            const ST_int r1 = (ST_int)(((long long)(c + 1) * N) / chunks);
            ST_retcode crc = fvh_scan(&tabs[c], vars, r0, r1, obs_map);
            if (crc > scan_rc)
                scan_rc = crc;
        }
        if (scan_rc)
            usable = 0; /* a full table or a failed read: no rows */
        /* merge in row order: each cell keeps its first rows */
        for (ST_int c = 0; c < chunks && usable; c++)
        {
            fvh_table *t = &tabs[c];
            for (size_t s = 0; s <= t->mask && usable; s++)
            {
                if (t->n[s] == 0xff)
                    continue;
                const long a = fvh_slot(&all, t->keys + s * (size_t)p);
                if (a < 0)
                {
                    usable = 0;
                    break;
                }
                for (unsigned k = 0; k < t->n[s]; k++)
                    fvh_add(&all, a, t->rows[s * CTOOLS_FVH_PER_CELL + k]);
            }
        }
        for (size_t s = 0; s <= all.mask && usable; s++)
        {
            if (all.n[s] == 0xff)
                continue;
            for (unsigned k = 0; k < all.n[s]; k++)
            {
                if (m >= cap)
                {
                    usable = 0;
                    break;
                }
                rows[m++] = all.rows[s * CTOOLS_FVH_PER_CELL + k];
            }
        }
        for (ST_int c = 0; c < chunks; c++)
            fvh_table_free(&tabs[c]);
        fvh_table_free(&all);
    }
    if (rc || !usable)
        goto done;

    /* ascending, each row once, as Stata observation numbers */
    qsort(rows, (size_t)m, sizeof(ST_int), fvh_cmp_int);
    {
        ST_int u = 0;
        for (ST_int i = 0; i < m; i++)
            if (!u || rows[i] != rows[u - 1])
                rows[u++] = rows[i];
        m = u;
    }
    {
        const ST_int hcols = SF_col(hname);
        if (hcols < 1 || (long long)hcols * SF_row(hname) < m)
        {
            usable = 0;
            goto done;
        }
        for (ST_int i = 0; i < m && !rc; i++)
            rc = SF_mat_store(hname, i / hcols + 1, i % hcols + 1,
                              obs_map ? (ST_double)obs_map[rows[i]] : (ST_double)(rows[i] + 1));
    }

done:
    if (tabs)
        for (ST_int c = 0; c < ntabs; c++)
            fvh_table_free(&tabs[c]);
    free(tabs);
    fvh_table_free(&all);
    free(hvar);
    free(rows);
    if (!rc)
    {
        snprintf(name, sizeof(name), "%s_nhrows", stub);
        rc = ctools_scal_save(name, usable ? (ST_double)m : 0.0);
    }
    return rc;
}
