/*
 * hdfe_coef_core.c
 *
 * Shared pieces of the coefficient-space projection (hdfe_coef.h): rows
 * grouped by an effect, the cross-tabulation of two effects, conjugate
 * gradients for several right-hand sides, and a dense Cholesky factorization
 * Part of the ctools Stata plugin suite
 */

#include "hdfe_coef_internal.h"

/* A pivot at most this fraction of its row's original diagonal is taken to
 * be rounding and its row is fixed at zero. The pivots of the directions the
 * callers know to be singular (which they fix by name) come out between
 * 1e-16 and 4e-11 of the diagonal in either sign (benchmark_hdfe_coef.c, up
 * to 5,000 levels and a million rows), so the threshold catches most but
 * not all of the rest; one that survives only shifts the solution along a
 * direction the residuals do not see. Fixing a row whose small pivot is
 * genuine would be the costlier mistake, hence no larger. */
#define HDFE_COEF_PIVOT_TOL 1e-11

/* The recurrence for the residual sum of squares subtracts each step's
 * decrease from f0, so it resolves nothing below about 1e-15 * f0. */
#define HDFE_COEF_POTENTIAL_FLOOR 1e-14

/* Rounding of a solve relative to the column it starts from. The level
 * means of B, the right-hand side and the residual recurrence are all
 * rounded at the size of the raw column, and S is singular: the part of
 * that rounding outside its range is never reduced, and an iteration that
 * reaches it starts to follow it instead of converging. Measured at about
 * one unit of 2.2e-16 of the column's root sum of squares
 * (benchmark_hdfe_coef.c, three effects, tolerance 1e-13); a level mean
 * over n rows can be off by sqrt(n / 3) units, which the margin covers up
 * to levels of a few million rows. */
#define HDFE_COEF_ROUNDING (1024.0 * 2.220446049250313e-16)

/* Per-thread stamp arrays of the cell merge may use this much memory. */
#define HDFE_COEF_STAMP_BYTES ((size_t)256 << 20)

/* ========================================================================
 * Rows grouped by one effect
 * ======================================================================== */

/* The checks of hdfe_coef_group_rows(): 198 when a level (or a level of
 * second) is out of range; otherwise *unsorted tells whether some level is
 * below the one before it and *repeats whether, among rows in ascending
 * order, a level of second fails to increase within a level. Blocks of rows
 * are taken in turn, so that a slow core holds up few of them. */
static ST_retcode hcc_group_check(ST_int N, const ST_int *levels, ST_int nlev,
                                  const ST_int *second, ST_int nsecond, int *unsorted_out,
                                  int *repeats_out)
{
    /* Split out the first row so that every lane can read a predecessor.
     * The remaining tests are independent integer OR reductions. */
    if (N < 1 || levels[0] < 1 || levels[0] > nlev ||
        (second && (second[0] < 1 || second[0] > nsecond)))
        return 198;
    int bad = 0, unsorted = 0, repeats = 0;
#pragma omp parallel for schedule(dynamic, 16384)                                                  \
    reduction(| : bad, unsorted, repeats) if (N > HDFE_COEF_PARALLEL_MIN)
    for (ST_int i = 1; i < N; i++)
    {
        bad |= (levels[i] < 1) | (levels[i] > nlev);
        unsorted |= levels[i] < levels[i - 1];
        if (second)
        {
            bad |= (second[i] < 1) | (second[i] > nsecond);
            repeats |= (levels[i] == levels[i - 1]) & (second[i] <= second[i - 1]);
        }
    }
    *unsorted_out = unsorted;
    *repeats_out = repeats;
    return bad ? 198 : 0;
}

/* rowptr (nlev + 1) of rows that arrive grouped: the first row of every
 * level; a level without rows starts where the next one does. */
static void hcc_group_sorted(ST_int N, const ST_int *levels, ST_int nlev, ST_int *rowptr)
{
    /* Each transition owns the missing levels just before it. These
     * ranges are disjoint even at a boundary between workers. */
#pragma omp parallel for schedule(dynamic, 16384) if (N > HDFE_COEF_PARALLEL_MIN)
    for (ST_int i = 0; i < N; i++)
    {
        const ST_int prev = i ? levels[i - 1] : 0;
        for (ST_int l = prev; l < levels[i]; l++)
            rowptr[l] = i;
    }
    for (ST_int l = levels[N - 1]; l < nlev; l++)
        rowptr[l] = N;
    rowptr[nlev] = N;
}

/* One scattered store per row, followed by sequential writes to the
 * output columns. The low 20 bits hold the input row and each of the
 * remaining four fields uses 11 bits. The histogram pass checks any
 * fields whose bounds the caller has not already established. */
static void hcc_pack_direct(const hdfe_coef_fields *F, ST_int N, const ST_int *levels,
                            ST_int nlev, ST_int *hist, int nc, uint64_t *tmp)
{
    const int nf = F->nint;
#pragma omp parallel for schedule(dynamic, 1)
    for (int c = 0; c < nc; c++)
    {
        ST_int *h = hist + (size_t)c * nlev;
        const ST_int i0 = (ST_int)((long long)N * c / nc);
        const ST_int i1 = (ST_int)((long long)N * (c + 1) / nc);
        for (ST_int i = i0; i < i1; i++)
        {
            uint64_t x = (unsigned)i | ((uint64_t)F->isrc[0][i] << 20) |
                         ((uint64_t)F->isrc[1][i] << 31);
            if (nf >= 3)
                x |= (uint64_t)F->isrc[2][i] << 42;
            if (nf == 4)
                x |= (uint64_t)F->isrc[3][i] << 53;
            tmp[h[levels[i] - 1]++] = x;
        }
    }
#pragma omp parallel for schedule(dynamic, 8192)
    for (ST_int i = 0; i < N; i++)
    {
        const uint64_t x = tmp[i];
        F->order[i] = (ST_int)(x & 1048575);
        F->idst[0][i] = (ST_int)((x >> 20) & 2047);
        F->idst[1][i] = (ST_int)((x >> 31) & 2047);
        if (nf >= 3)
            F->idst[2][i] = (ST_int)((x >> 42) & 2047);
        if (nf == 4)
            F->idst[3][i] = (ST_int)(x >> 53);
    }
}

/* Stable counting sort of rows that do not arrive grouped: the position of
 * every row among the rows ordered by level (*dest_out, N, the caller's to
 * free) and rowptr (nlev + 1, zeroed by the caller). Chunks of rows count
 * and place in parallel; the positions are those of the serial sort whatever
 * the number of chunks. With fields to pack, a NULL destination on
 * success means the outputs have already been filled. Returns 0 or 920. */
static ST_retcode hcc_group_positions(ST_int N, const ST_int *levels, ST_int nlev, ST_int *rowptr,
                                      ST_int **dest_out, const hdfe_coef_fields *pack)
{
    *dest_out = NULL;
    int nc = hdfe_coef_threads();
    if (pack && nc < 32 && nlev <= N / 64)
        nc *= 2;
    if (nc > 64)
        nc = 64;
    if (N <= HDFE_COEF_PARALLEL_MIN)
        nc = 1;
    while (nc > 1 && (size_t)nc * (size_t)nlev > 2 * (size_t)N + ((size_t)1 << 20))
        nc /= 2;
    ST_int *hist = nc > 1 ? (ST_int *)calloc((size_t)nc * (size_t)nlev, sizeof(ST_int)) : NULL;
    if (hist)
    {
        int fits = pack && pack->validated_nlev;
        for (int j = 0; fits && j < pack->nint; j++)
            fits = pack->validated_nlev[j] < 2048;
        unsigned used[64];
#pragma omp parallel for schedule(static, 1)
        for (int c = 0; c < nc; c++)
        {
            ST_int *h = hist + (size_t)c * (size_t)nlev;
            const ST_int i0 = (ST_int)((long long)N * c / nc);
            const ST_int i1 = (ST_int)((long long)N * (c + 1) / nc);
            for (ST_int i = i0; i < i1; i++)
                h[levels[i] - 1]++;
            if (pack && !fits)
            {
                unsigned bits = 0;
                for (int j = 0; j < pack->nint; j++)
                    for (ST_int i = i0; i < i1; i++)
                        bits |= (unsigned)pack->isrc[j][i];
                used[c] = bits;
            }
        }
#pragma omp parallel for schedule(static)
        for (ST_int l = 0; l < nlev; l++)
        {
            ST_int total = 0;
            for (int c = 0; c < nc; c++)
                total += hist[(size_t)c * (size_t)nlev + (size_t)l];
            rowptr[l + 1] = total;
        }
        for (ST_int l = 0; l < nlev; l++)
            rowptr[l + 1] += rowptr[l];
#pragma omp parallel for schedule(static)
        for (ST_int l = 0; l < nlev; l++)
        {
            ST_int run = rowptr[l];
            for (int c = 0; c < nc; c++)
            {
                ST_int *cell = &hist[(size_t)c * (size_t)nlev + (size_t)l];
                const ST_int count = *cell;
                *cell = run;
                run += count;
            }
        }
        if (pack)
        {
            unsigned bits = 0;
            if (!fits)
                for (int c = 0; c < nc; c++)
                    bits |= used[c];
            uint64_t *tmp = bits < 2048 ? (uint64_t *)malloc((size_t)N * sizeof(*tmp)) : NULL;
            if (tmp)
            {
                hcc_pack_direct(pack, N, levels, nlev, hist, nc, tmp);
                free(tmp);
                free(hist);
                return 0;
            }
        }
    }
    ST_int *dest = (ST_int *)malloc((size_t)N * sizeof(*dest));
    if (!dest)
    {
        free(hist);
        return 920;
    }
    if (hist)
    {
#pragma omp parallel for schedule(static, 1)
        for (int c = 0; c < nc; c++)
        {
            ST_int *h = hist + (size_t)c * (size_t)nlev;
            const ST_int i0 = (ST_int)((long long)N * c / nc);
            const ST_int i1 = (ST_int)((long long)N * (c + 1) / nc);
            for (ST_int i = i0; i < i1; i++)
                dest[i] = h[levels[i] - 1]++;
        }
        free(hist);
    }
    else
    {
        for (ST_int i = 0; i < N; i++)
            rowptr[levels[i]]++;
        for (ST_int l = 0; l < nlev; l++)
            rowptr[l + 1] += rowptr[l];
        /* rowptr[l] walks through level l's positions, then is restored */
        for (ST_int i = 0; i < N; i++)
            dest[i] = rowptr[levels[i] - 1]++;
        for (ST_int l = nlev - 1; l > 0; l--)
            rowptr[l] = rowptr[l - 1];
        rowptr[0] = 0;
    }
    *dest_out = dest;
    return 0;
}

ST_retcode hdfe_coef_group_rows(ST_int N, const ST_int *levels, ST_int nlev, const ST_int *second,
                                ST_int nsecond, ST_int **rowptr_out, ST_int **dest_out,
                                int *sorted_out, int *increasing_out)
{
    *rowptr_out = NULL;
    *dest_out = NULL;
    *sorted_out = 0;
    if (increasing_out)
        *increasing_out = 0;
    if (N < 1 || nlev < 1 || !levels)
        return 198;

    int unsorted = 0, repeats = 0;
    const ST_retcode check =
        hcc_group_check(N, levels, nlev, second, nsecond, &unsorted, &repeats);
    if (check)
        return check;

    ST_int *rowptr = (ST_int *)calloc((size_t)nlev + 1, sizeof(ST_int));
    if (!rowptr)
        return 920;

    if (!unsorted)
    {
        hcc_group_sorted(N, levels, nlev, rowptr);
        *rowptr_out = rowptr;
        *sorted_out = 1;
        if (increasing_out)
            *increasing_out = second && !repeats;
        return 0;
    }

    const ST_retcode placed = hcc_group_positions(N, levels, nlev, rowptr, dest_out, NULL);
    if (placed)
    {
        free(rowptr);
        return placed;
    }
    *rowptr_out = rowptr;
    return 0;
}

/* ========================================================================
 * Rows grouped by one effect, their fields moved along
 * ======================================================================== */

/* Ranges of levels that the rows are dealt into, at most, and the rows aimed
 * for in one: a range is put in order within a window of that many rows,
 * which should stay in the second-level cache, while every thread that deals
 * keeps a line of each destination open per range. */
#define HDFE_COEF_MOVE_PARTS 512
#define HDFE_COEF_MOVE_PART_ROWS 16384

/* Below this size, most panels use direct placement through positions: the
 * destinations then stay in the cache as they are, and dealing first only
 * adds a pass (measured with 16 threads: the two even at 2 million rows,
 * dealing ahead from 4 million; with a level for every ten rows it is ahead
 * at 2 million already). */
#define HDFE_COEF_MOVE_MIN_ROWS ((ST_int)1 << 21)

/* Chunks of rows per thread while the rows are dealt */
#ifndef HDFE_COEF_MOVE_CHUNKS
#define HDFE_COEF_MOVE_CHUNKS 4
#endif

/* The fields of row i to position at */
HDFE_COEF_KERNEL void hcc_move_row(const hdfe_coef_fields *F, ST_int i, ST_int at)
{
    for (int a = 0; a < F->nint; a++)
        F->idst[a][at] = F->isrc[a][i];
    if (F->want_order)
        F->order[at] = i;
    if (F->dsrc)
        F->ddst[at] = F->dsrc[i];
}

/* Rows in a row that go to the same range are dealt as one run: one after
 * another, each would wait for the range's place to come back from the row
 * before (rows sorted by period with the units in turn, or partly sorted,
 * come in runs of hundreds). A run of at least this many is copied field by
 * field. */
#define HDFE_COEF_MOVE_RUN 8

/* The fields of the n rows from i on to the positions from at on */
HDFE_COEF_KERNEL void hcc_move_run(const hdfe_coef_fields *F, ST_int i, ST_int at, ST_int n)
{
    for (int a = 0; a < F->nint; a++)
        memcpy(F->idst[a] + at, F->isrc[a] + i, (size_t)n * sizeof(ST_int));
    if (F->want_order)
    {
        ST_int *RESTRICT order = F->order + at;
        for (ST_int j = 0; j < n; j++)
            order[j] = i + j;
    }
    if (F->dsrc)
        memcpy(F->ddst + at, F->dsrc + i, (size_t)n * sizeof(ST_double));
}

/*
 * The first write to every page of a block that malloc() just returned, a
 * stretch of the block per thread. The system maps a page at its first
 * write, and where the threads that deal reach new pages of several hundred
 * destinations in no order, those faults hold one another up: dealing ten
 * million rows into two fresh arrays took 9.1 ms with 16 threads against 4.7
 * ms into arrays written before, while this pass over them costs 1 ms
 * (Windows 11). The values written are overwritten.
 */
static void hcc_first_touch(void *block, size_t bytes)
{
    char *RESTRICT p = (char *)block;
    const long long pages = (long long)(bytes >> 12);
    if (!p || !bytes)
        return;
#pragma omp parallel for schedule(static) if (bytes > ((size_t)4 << 20))
    for (long long g = 0; g < pages; g++)
        p[(size_t)g << 12] = 0;
    p[bytes - 1] = 0;
}

/* x[0..n) rearranged: the value at j goes to at[j], a permutation of 0..n-1.
 * scratch holds n values. */
HDFE_COEF_KERNEL void hcc_move_ints(ST_int *RESTRICT x, const ST_int *RESTRICT at, ST_int n,
                                    ST_int *RESTRICT scratch)
{
    memcpy(scratch, x, (size_t)n * sizeof(ST_int));
    for (ST_int j = 0; j < n; j++)
        x[at[j]] = scratch[j];
}

HDFE_COEF_KERNEL void hcc_move_doubles(ST_double *RESTRICT x, const ST_int *RESTRICT at, ST_int n,
                                       ST_double *RESTRICT scratch)
{
    memcpy(scratch, x, (size_t)n * sizeof(ST_double));
    for (ST_int j = 0; j < n; j++)
        x[at[j]] = scratch[j];
}

static void hcc_move_free(hdfe_coef_fields *F)
{
    for (int a = 0; a < HDFE_COEF_MAX_EFFECTS; a++)
    {
        free(F->idst[a]);
        F->idst[a] = NULL;
    }
    free(F->ddst);
    free(F->order);
    F->ddst = NULL;
    F->order = NULL;
}

/* Scatter a random row into a single contiguous record. Without this,
 * a thread writes one open cache line per field and range. The range
 * supplies the high bits of B. For two fields the chunk supplies the
 * high bits of the input row number as well. Larger values fall through
 * to the general grouping without ever being truncated. */
static int hcc_pack_ranges(ST_int N, const ST_int *levels, ST_int nlev, const hdfe_coef_fields *F,
                           ST_int *rowptr, int nc, int shift, ST_int P, size_t stride, ST_int *cnt,
                           ST_int *tstart)
{
    const int nf = F->nint;
    if (!F->want_order || F->dsrc || nf < 2 || nf > 4 || shift < 1 || shift > 15 || P < 32 ||
        (nf == 2 && N > (long long)nc * 1048576))
        return 0;
    const int width = nf == 2 ? 2 : 3;
    /* Each field has its own bit budget. A large first effect need
     * not force another read of the kept columns at histogram time. */
    const ST_int *limit = F->validated_nlev;
    const int fits = limit && limit[0] < 131072 && limit[1] < (nf == 2 ? 4096 : 1024) &&
                     (nf < 3 || limit[2] < 1024) && (nf < 4 || limit[3] < 4096);
    const ST_int span = (ST_int)1 << shift;
    const unsigned mask = (unsigned)span - 1;
    int bad = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(| : bad)
    for (int c = 0; c < nc; ++c)
    {
        ST_int *h = cnt + (size_t)c * stride;
        const ST_int i0 = (ST_int)((long long)N * c / nc);
        const ST_int i1 = (ST_int)((long long)N * (c + 1) / nc);
        for (ST_int i = i0; i < i1; ++i)
        {
            ++h[(levels[i] - 1) >> shift];
            if (fits)
                continue;
            bad |= (unsigned)F->isrc[0][i] >= 131072;
            bad |= (unsigned)F->isrc[1][i] >= (nf == 2 ? 4096u : 1024u);
            if (nf >= 3)
                bad |= (unsigned)F->isrc[2][i] >= 1024;
            if (nf == 4)
                bad |= (unsigned)F->isrc[3][i] >= 4096;
        }
    }
    uint32_t *tmp = bad ? NULL : (uint32_t *)malloc((size_t)N * width * sizeof(*tmp));
    if (!tmp)
    {
        memset(cnt, 0, (size_t)nc * stride * sizeof(*cnt));
        return 0;
    }
    ST_int run = 0;
    for (ST_int p = 0; p < P; ++p)
    {
        tstart[p] = run;
        for (int c = 0; c < nc; ++c)
        {
            ST_int *cell = cnt + (size_t)c * stride + p;
            const ST_int count = *cell;
            *cell = run;
            run += count;
        }
    }
    tstart[P] = N;
    for (int a = 0; a < nf; ++a)
        hcc_first_touch(F->idst[a], (size_t)N * sizeof(ST_int));
    hcc_first_touch(F->order, (size_t)N * sizeof(ST_int));
    hcc_first_touch(tmp, (size_t)N * width * sizeof(*tmp));
#pragma omp parallel for schedule(dynamic, 1)
    for (int c = 0; c < nc; ++c)
    {
        ST_int *cur = cnt + (size_t)c * stride;
        const ST_int i0 = (ST_int)((long long)N * c / nc);
        const ST_int i1 = (ST_int)((long long)N * (c + 1) / nc);
        for (ST_int i = i0; i < i1; ++i)
        {
            const unsigned lv = (unsigned)(levels[i] - 1);
            uint32_t *out = tmp + (size_t)cur[lv >> shift]++ * width;
            out[0] = (lv & mask) | ((uint32_t)F->isrc[0][i] << 15);
            if (nf == 2)
                out[1] = (unsigned)(i - i0) | ((uint32_t)F->isrc[1][i] << 20);
            else
            {
                out[1] = (unsigned)i;
                out[2] = (unsigned)F->isrc[1][i] | ((uint32_t)F->isrc[2][i] << 10) |
                         (nf == 4 ? (uint32_t)F->isrc[3][i] << 20 : 0u);
            }
        }
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (ST_int p = 0; p < P; ++p)
    {
        const ST_int l0 = p << shift;
        const ST_int nl = nlev - l0 < span ? nlev - l0 : span;
        ST_int *cur = rowptr + l0;
        const ST_int r0 = tstart[p], r1 = tstart[p + 1];
        for (ST_int j = r0; j < r1; ++j)
            ++cur[tmp[(size_t)j * width] & mask];
        ST_int pos = r0;
        for (ST_int j = 0; j < nl; ++j)
        {
            const ST_int count = cur[j];
            cur[j] = pos;
            pos += count;
        }
        ST_int j = r0;
        for (int c = 0; c < nc; ++c)
        {
            const ST_int end = cnt[(size_t)c * stride + p];
            const ST_int i0 = (ST_int)((long long)N * c / nc);
            for (; j < end; ++j)
            {
                const uint32_t *in = tmp + (size_t)j * width;
                const ST_int at = cur[in[0] & mask]++;
                F->idst[0][at] = (ST_int)(in[0] >> 15);
                if (nf == 2)
                {
                    F->idst[1][at] = (ST_int)(in[1] >> 20);
                    F->order[at] = i0 + (ST_int)(in[1] & 1048575u);
                }
                else
                {
                    F->order[at] = (ST_int)in[1];
                    F->idst[1][at] = (ST_int)(in[2] & 1023);
                    F->idst[2][at] = (ST_int)((in[2] >> 10) & 1023);
                    if (nf == 4)
                        F->idst[3][at] = (ST_int)(in[2] >> 20);
                }
            }
        }
        for (ST_int l = nl - 1; l > 0; --l)
            cur[l] = cur[l - 1];
        cur[0] = r0;
    }
    rowptr[nlev] = N;
    free(tmp);
    return 1;
}

ST_retcode hdfe_coef_group_move(ST_int N, const ST_int *levels, ST_int nlev, const ST_int *second,
                                ST_int nsecond, hdfe_coef_fields *F, ST_int **rowptr_out,
                                int *sorted_out, int *increasing_out)
{
    *rowptr_out = NULL;
    *sorted_out = 0;
    if (increasing_out)
        *increasing_out = 0;
    for (int a = 0; a < HDFE_COEF_MAX_EFFECTS; a++)
        F->idst[a] = NULL;
    F->ddst = NULL;
    F->order = NULL;
    if (N < 1 || nlev < 1 || !levels || F->nint < 0 || F->nint > HDFE_COEF_MAX_EFFECTS)
        return 198;

    int unsorted = 0, repeats = 0;
    const ST_retcode check =
        hcc_group_check(N, levels, nlev, second, nsecond, &unsorted, &repeats);
    if (check)
        return check;

    ST_int *rowptr = (ST_int *)calloc((size_t)nlev + 1, sizeof(ST_int));
    if (!rowptr)
        return 920;
    if (!unsorted)
    {
        hcc_group_sorted(N, levels, nlev, rowptr);
        *rowptr_out = rowptr;
        *sorted_out = 1;
        if (increasing_out)
            *increasing_out = second && !repeats;
        return 0;
    }

    const int nint = F->nint;
    int ok = 1;
    for (int a = 0; a < nint; a++)
    {
        F->idst[a] = (ST_int *)malloc((size_t)N * sizeof(ST_int));
        ok &= F->idst[a] != NULL;
    }
    if (F->dsrc)
    {
        F->ddst = (ST_double *)malloc((size_t)N * sizeof(ST_double));
        ok &= F->ddst != NULL;
    }
    if (F->want_order)
    {
        F->order = (ST_int *)malloc((size_t)N * sizeof(ST_int));
        ok &= F->order != NULL;
    }
    if (!ok)
    {
        free(rowptr);
        hcc_move_free(F);
        return 920;
    }
    /* a copy that the loops below can keep in registers */
    const hdfe_coef_fields L = *F;

    /* A balanced panel in period order has the same permutation of
     * units every period. Verify the whole ordering before transposing.
     * rowptr, initially zero, doubles as a set for the first period. */
    if (N >= 32768 && N % nlev == 0 && N / nlev >= 2 && N / nlev <= 1024 &&
        levels[0] == levels[nlev])
    {
        int mismatch = 0;
        for (ST_int i = 0; i < nlev; i++)
        {
            const ST_int l = levels[i] - 1;
            mismatch |= rowptr[l];
            rowptr[l] = 1;
        }
        if (!mismatch)
        {
#pragma omp parallel for schedule(static) reduction(| : mismatch) if (N > HDFE_COEF_PARALLEL_MIN)
            for (ST_int i = nlev; i < N; i++)
                mismatch |= levels[i] != levels[i - nlev];
        }
        if (!mismatch)
        {
            const ST_int periods = N / nlev;
            for (ST_int l = 0; l <= nlev; l++)
                rowptr[l] = l * periods;
#pragma omp parallel for schedule(dynamic, 32) if (N > HDFE_COEF_PARALLEL_MIN)
            for (ST_int i = 0; i < nlev; i++)
            {
                const ST_int at = (levels[i] - 1) * periods;
                for (int a = 0; a < L.nint; a++)
                    for (ST_int t = 0; t < periods; t++)
                        L.idst[a][at + t] = L.isrc[a][i + t * nlev];
                if (L.want_order)
                    for (ST_int t = 0; t < periods; t++)
                        L.order[at + t] = i + t * nlev;
                if (L.dsrc)
                    for (ST_int t = 0; t < periods; t++)
                        L.ddst[at + t] = L.dsrc[i + t * nlev];
            }
            *rowptr_out = rowptr;
            return 0;
        }
        memset(rowptr, 0, (size_t)nlev * sizeof(*rowptr));
    }

    /* Chunks of rows that count and deal: several per thread, taken in turn,
     * so that a thread on a slower core holds the others up for a fraction
     * of its share only. The rows' places do not depend on their number. */
    int nc = HDFE_COEF_MOVE_CHUNKS * hdfe_coef_threads();
    if (nc > 256)
        nc = 256;

    /* The ranges: the levels l with the same (l - 1) >> shift */
    ST_int want = N / HDFE_COEF_MOVE_PART_ROWS;
    if (want > HDFE_COEF_MOVE_PARTS)
        want = HDFE_COEF_MOVE_PARTS;
    if (want < 1)
        want = 1;
    int shift = 0;
    while (((nlev - 1) >> shift) + 1 > want)
        shift++;
    const ST_int P = ((nlev - 1) >> shift) + 1;
    const ST_int span = (ST_int)1 << shift;
    /* per chunk of rows, its rows of every range; the chunks' a few lines apart */
    const size_t stride = (size_t)P + 32;
    /* Short panels scatter each field across many cache lines. Try the
     * packed range pass sooner when there are enough ranges to share.
     * If a field is too wide to pack, retain direct placement below. */
    const int direct = N < HDFE_COEF_MOVE_MIN_ROWS;
    const int ranges = !direct || (P >= 32 && nlev > N / 64 && hdfe_coef_threads() > 1 &&
                                   L.want_order && !L.dsrc && nint >= 2 && nint <= 4 &&
                                   (N > (1 << 20) || nint < 4));
    ST_int *cnt = ranges ? (ST_int *)calloc((size_t)nc * stride, sizeof(ST_int)) : NULL;
    ST_int *tstart = ranges ? (ST_int *)malloc(((size_t)P + 1) * sizeof(ST_int)) : NULL;
    if (cnt && tstart &&
        hcc_pack_ranges(N, levels, nlev, &L, rowptr, nc, shift, P, stride, cnt, tstart))
    {
        free(cnt);
        free(tstart);
        *rowptr_out = rowptr;
        return 0;
    }
    if (direct)
    {
        free(cnt);
        free(tstart);
        ST_int *dest = NULL;
        /* At 200K rows with 200 rows per unit, direct column scatters
         * still fit comfortably in cache. Short panels benefit sooner. */
        const int compact = N > HDFE_COEF_PARALLEL_MIN && N <= (1 << 20) &&
                            (N >= (1 << 18) || nlev > N / 64) && L.want_order && !L.dsrc &&
                            nint >= 2 && nint <= 4 && hdfe_coef_threads() > 1;
        const ST_retcode placed =
            hcc_group_positions(N, levels, nlev, rowptr, &dest, compact ? &L : NULL);
        if (placed)
        {
            free(rowptr);
            hcc_move_free(F);
            return placed;
        }
        if (!dest)
        {
            *rowptr_out = rowptr;
            return 0;
        }
        /* Scatter one field at a time to keep fewer destination lines
         * active. Every field follows the same stable permutation. */
        if (!L.dsrc && N > HDFE_COEF_PARALLEL_MIN && hdfe_coef_threads() > 1)
        {
            enum { rows = 8192 };
            const ST_int blocks = 1 + (N - 1) / rows;
            const int fields = nint + (L.want_order != 0);
#pragma omp parallel for schedule(dynamic, 1)
            for (ST_int b = 0; b < blocks * fields; b++)
            {
                const int a = b / blocks;
                const ST_int lo = (b % blocks) * rows, hi = N - lo < rows ? N : lo + rows;
                if (a == nint)
                {
                    for (ST_int i = lo; i < hi; i++)
                        L.order[dest[i]] = i;
                }
                else
                {
                    const ST_int *RESTRICT src = L.isrc[a];
                    ST_int *RESTRICT dst = L.idst[a];
                    for (ST_int i = lo; i < hi; i++)
                        dst[dest[i]] = src[i];
                }
            }
        }
        else
        {
#pragma omp parallel for schedule(static) if (N > HDFE_COEF_PARALLEL_MIN)
            for (ST_int i = 0; i < N; i++)
                hcc_move_row(&L, i, dest[i]);
        }
        free(dest);
        *rowptr_out = rowptr;
        return 0;
    }

    /* the level of every dealt row, unless a range is one level */
    ST_int *tlev = shift > 0 ? (ST_int *)malloc((size_t)N * sizeof(ST_int)) : NULL;
    if (!cnt || !tstart || (shift > 0 && !tlev))
    {
        /* No memory to deal with: a counting sort that places every row
         * directly, in row order. */
        free(cnt);
        free(tstart);
        free(tlev);
        for (ST_int i = 0; i < N; i++)
            rowptr[levels[i]]++;
        for (ST_int l = 0; l < nlev; l++)
            rowptr[l + 1] += rowptr[l];
        /* rowptr[l] walks through level l's positions, then is restored */
        for (ST_int i = 0; i < N; i++)
            hcc_move_row(&L, i, rowptr[levels[i] - 1]++);
        for (ST_int l = nlev - 1; l > 0; l--)
            rowptr[l] = rowptr[l - 1];
        rowptr[0] = 0;
        *rowptr_out = rowptr;
        return 0;
    }

    for (int a = 0; a < nint; a++)
        hcc_first_touch(L.idst[a], (size_t)N * sizeof(ST_int));
    hcc_first_touch(L.order, (size_t)N * sizeof(ST_int));
    hcc_first_touch(L.ddst, (size_t)N * sizeof(ST_double));
    hcc_first_touch(tlev, (size_t)N * sizeof(ST_int));
#pragma omp parallel for schedule(dynamic, 1)
    for (int c = 0; c < nc; c++)
    {
        ST_int *RESTRICT h = cnt + (size_t)c * stride;
        const ST_int i0 = (ST_int)((long long)N * c / nc);
        const ST_int i1 = (ST_int)((long long)N * (c + 1) / nc);
        for (ST_int i = i0; i < i1;)
        {
            /* the rows from i on that go to the range of row i */
            const ST_int p = (levels[i] - 1) >> shift;
            ST_int j = i + 1;
            while (j < i1 && ((levels[j] - 1) >> shift) == p)
                j++;
            h[p] += j - i;
            i = j;
        }
    }
    /* A range's rows lie together, chunk after chunk: in row order, and
     * where they will stay, since the ranges follow one another by level */
    {
        ST_int run = 0;
        for (ST_int p = 0; p < P; p++)
        {
            tstart[p] = run;
            for (int c = 0; c < nc; c++)
            {
                ST_int *cell = &cnt[(size_t)c * stride + (size_t)p];
                const ST_int count = *cell;
                *cell = run;
                run += count;
            }
        }
        tstart[P] = N;
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (int c = 0; c < nc; c++)
    {
        ST_int *RESTRICT cur = cnt + (size_t)c * stride;
        const ST_int i0 = (ST_int)((long long)N * c / nc);
        const ST_int i1 = (ST_int)((long long)N * (c + 1) / nc);
        for (ST_int i = i0; i < i1;)
        {
            const ST_int p = (levels[i] - 1) >> shift;
            ST_int j = i + 1;
            while (j < i1 && ((levels[j] - 1) >> shift) == p)
                j++;
            const ST_int n = j - i, at = cur[p];
            cur[p] = at + n;
            if (n >= HDFE_COEF_MOVE_RUN)
            {
                if (tlev)
                    memcpy(tlev + at, levels + i, (size_t)n * sizeof(ST_int));
                hcc_move_run(&L, i, at, n);
            }
            else
            {
                for (ST_int r = 0; r < n; r++)
                {
                    if (tlev)
                        tlev[at + r] = levels[i + r];
                    hcc_move_row(&L, i + r, at + r);
                }
            }
            i = j;
        }
    }
    /* Every range by itself: the rows of each of its levels counted, then
     * every field rearranged within the range's window, a row going behind
     * the rows of its level dealt before it, which are the rows before it.
     * A range's window and its levels' entries of rowptr are its own. */
    int failed = 0;
    if (!tlev)
    {
        for (ST_int l = 0; l < nlev; l++)
            rowptr[l] = tstart[l];
    }
    else
    {
#pragma omp parallel reduction(| : failed)
        {
            ST_int *RESTRICT cur = (ST_int *)malloc((size_t)span * sizeof(ST_int));
            ST_int *RESTRICT at = NULL;
            ST_double *RESTRICT scratch = NULL;
            ST_int room = 0;
            if (!cur)
                failed |= 1;
#pragma omp for schedule(dynamic, 1)
            for (ST_int p = 0; p < P; p++)
            {
                if (failed)
                    continue;
                const ST_int l0 = (ST_int)((long long)p << shift);
                const ST_int nl = nlev - l0 < span ? nlev - l0 : span;
                const ST_int r0 = tstart[p], n = tstart[p + 1] - r0;
                if (nl == 1)
                {
                    rowptr[l0] = r0;
                    continue;
                }
                if (n > room)
                {
                    /* a window larger than any before (levels of very
                     * unequal size make some far larger than aimed for) */
                    free(at);
                    free(scratch);
                    at = (ST_int *)malloc((size_t)n * sizeof(ST_int));
                    scratch = (ST_double *)malloc((size_t)n * sizeof(ST_double));
                    room = n;
                    if (!at || !scratch)
                    {
                        room = 0;
                        failed |= 1;
                        continue;
                    }
                }
                const ST_int *RESTRICT lv = tlev + r0;
                memset(cur, 0, (size_t)nl * sizeof(ST_int));
                for (ST_int j = 0; j < n; j++)
                    cur[lv[j] - 1 - l0]++;
                ST_int pos = 0;
                for (ST_int j = 0; j < nl; j++)
                {
                    const ST_int count = cur[j];
                    rowptr[l0 + j] = r0 + pos;
                    cur[j] = pos;
                    pos += count;
                }
                for (ST_int j = 0; j < n; j++)
                    at[j] = cur[lv[j] - 1 - l0]++;
                for (int a = 0; a < nint; a++)
                    hcc_move_ints(L.idst[a] + r0, at, n, (ST_int *)scratch);
                if (L.order)
                    hcc_move_ints(L.order + r0, at, n, (ST_int *)scratch);
                if (L.ddst)
                    hcc_move_doubles(L.ddst + r0, at, n, scratch);
            }
            free(cur);
            free(at);
            free(scratch);
        }
    }
    rowptr[nlev] = N;
    free(cnt);
    free(tstart);
    free(tlev);
    if (failed)
    {
        free(rowptr);
        hcc_move_free(F);
        return 920;
    }
    *rowptr_out = rowptr;
    return 0;
}

/* ========================================================================
 * Cross-tabulation of two effects
 * ======================================================================== */

void hdfe_crosstab_free(hdfe_crosstab *C)
{
    if (!C)
        return;
    free(C->rowptr);
    free(C->col_own);
    free(C->val_own);
    memset(C, 0, sizeof(*C));
}

/* Threads that may each hold `arrays` stamp arrays over ncol levels */
static int hcc_stamp_threads(ST_int ncol, int arrays)
{
    int t = hdfe_coef_threads();
    const size_t each = (size_t)ncol * sizeof(ST_int) * (size_t)arrays;
    while (t > 1 && each * (size_t)t > HDFE_COEF_STAMP_BYTES)
        t--;
    return t;
}

/*
 * The cells of one level r of the row effect, whose rows e0..e1-1 (grouped)
 * have the column levels col[]. A column level met for the first time is
 * told by its stamp, which is then r (the stamps start at -1); the loops
 * take no branch on it: whether a level repeats is not to be predicted (a
 * few hundred rows spread over a hundred levels), and a branch that fails
 * every other row costs several times the row's work.
 */

/* The number of distinct column levels */
HDFE_COEF_KERNEL ST_int hcc_row_distinct(const ST_int *RESTRICT col, ST_int e0, ST_int e1,
                                         ST_int *RESTRICT stamp, const ST_int r)
{
    ST_int distinct = 0;
    for (ST_int e = e0; e < e1; e++)
    {
        const ST_int j = col[e] - 1;
        distinct += stamp[j] != r;
        stamp[j] = r;
    }
    return distinct;
}

/* A column level's stamp (the low half) and, while the stamp is the current
 * row level's, the position of its cell (the high half): one word, so that
 * both come with one load whether or not the position is used */
typedef uint64_t hcc_mark;
#define HCC_MARK(stamp, slot) (((uint64_t)(uint32_t)(slot) << 32) | (uint64_t)(uint32_t)(stamp))

/* The level's cells, out..end-1, in the order their first rows appear: mcol
 * their column levels and mval the sum of their rows' weights val (ones when
 * !weighted), added in row order. The sums start from -0.0, to which any
 * first weight adds up to itself, bit for bit; a row of a cell already met
 * writes that cell's column level again. */
HDFE_COEF_KERNEL void hcc_row_merge(const ST_int *RESTRICT col, const ST_double *RESTRICT val,
                                    ST_int e0, ST_int e1, hcc_mark *RESTRICT mark, const ST_int r,
                                    ST_int out, const ST_int end, ST_int *RESTRICT mcol,
                                    ST_double *RESTRICT mval, const int weighted)
{
    for (ST_int x = out; x < end; x++)
        mval[x] = -0.0;
    for (ST_int e = e0; e < e1; e++)
    {
        const ST_int j = col[e] - 1;
        const hcc_mark was = mark[j];
        const int fresh = (ST_int)(uint32_t)was != r;
        const ST_int at = fresh ? out : (ST_int)(uint32_t)(was >> 32);
        mark[j] = HCC_MARK(r, at);
        mcol[at] = j + 1;
        mval[at] += weighted ? val[e] : 1.0;
        out += fresh;
    }
}

/* The same cells without their weights: cell[e] is the position of row e's */
HDFE_COEF_KERNEL void hcc_row_cells(const ST_int *RESTRICT col, ST_int e0, ST_int e1,
                                    hcc_mark *RESTRICT mark, const ST_int r, ST_int out,
                                    ST_int *RESTRICT mcol, ST_int *RESTRICT cell)
{
    for (ST_int e = e0; e < e1; e++)
    {
        const ST_int j = col[e] - 1;
        const hcc_mark was = mark[j];
        const int fresh = (ST_int)(uint32_t)was != r;
        const ST_int at = fresh ? out : (ST_int)(uint32_t)(was >> 32);
        mark[j] = HCC_MARK(r, at);
        mcol[at] = j + 1;
        cell[e] = at;
        out += fresh;
    }
}

ST_retcode hdfe_crosstab_build(hdfe_crosstab *C, ST_int N, const ST_int *row_levels, ST_int nrow,
                               const ST_int *col_levels, ST_int ncol, const ST_double *w)
{
    memset(C, 0, sizeof(*C));
    C->nrow = nrow;
    C->ncol = ncol;
    if (!col_levels || ncol < 1)
        return 198;

    ST_int *len = NULL, *newptr = NULL, *mcol = NULL;
    ST_double *mval = NULL;
    int sorted = 0, increasing = 0;
    /* The rows in the order of the row effect */
    hdfe_coef_fields moved;
    memset(&moved, 0, sizeof(moved));
    moved.nint = 1;
    moved.isrc[0] = col_levels;
    moved.dsrc = w;
    ST_retcode rc = hdfe_coef_group_move(N, row_levels, nrow, col_levels, ncol, &moved,
                                         &C->rowptr, &sorted, &increasing);
    if (rc)
        return rc;
    C->sorted = sorted;
    const int par = N > HDFE_COEF_PARALLEL_MIN;

    const ST_int *src_col = col_levels;
    const ST_double *src_val = w;
    if (!sorted)
    {
        C->col_own = moved.idst[0];
        C->val_own = moved.ddst;
        src_col = C->col_own;
        src_val = C->val_own;
    }
    C->col = src_col;
    C->val = src_val;
    C->nnz = N;
    if (sorted && increasing)
        return 0;

    /* Smaller batches keep short effects parallel even with few groups. */
    const int stretch = nrow < 65536 ? 64 : 1024;
    /* Distinct cells of every row */
    const ST_int *rowptr = C->rowptr;
    len = (ST_int *)malloc((size_t)nrow * sizeof(ST_int));
    if (!len)
    {
        rc = 920;
        goto fail;
    }
    long long total = 0;
    int failed = 0;
    {
        const int tuse = hcc_stamp_threads(ncol, 1);
#pragma omp parallel num_threads(tuse) reduction(+ : total) reduction(| : failed) if (par)
        {
            ST_int *stamp = (ST_int *)malloc((size_t)ncol * sizeof(ST_int));
            if (!stamp)
                failed |= 1;
            else
                memset(stamp, 0xFF, (size_t)ncol * sizeof(ST_int));
#pragma omp for schedule(dynamic, stretch)
            for (ST_int r = 0; r < nrow; r++)
            {
                if (!stamp)
                    continue;
                ST_int distinct;
#if defined(__GNUC__) || defined(__clang__)
                /* All ids are checked before this point.  A short effect fits
                 * in a single register, so no stamp writes are needed. */
                if (ncol <= 64)
                {
                    uint64_t seen = 0;
                    for (ST_int e = rowptr[r]; e < rowptr[r + 1]; ++e)
                        seen |= UINT64_C(1) << (src_col[e] - 1);
                    distinct = __builtin_popcountll(seen);
                }
                else
#endif
                    distinct = hcc_row_distinct(src_col, rowptr[r], rowptr[r + 1], stamp, r);
                len[r] = distinct;
                total += distinct;
            }
            free(stamp);
        }
    }
    if (failed)
    {
        rc = 920;
        goto fail;
    }
    if (total == (long long)N)
    {
        free(len);
        return 0;
    }

    /* Merge the rows of each cell, cells in order of first appearance and
     * each cell's weights added in row order */
    newptr = (ST_int *)malloc(((size_t)nrow + 1) * sizeof(ST_int));
    mcol = (ST_int *)malloc((size_t)total * sizeof(ST_int));
    mval = (ST_double *)malloc((size_t)total * sizeof(ST_double));
    if (!newptr || !mcol || !mval)
    {
        rc = 920;
        goto fail;
    }
    newptr[0] = 0;
    for (ST_int r = 0; r < nrow; r++)
        newptr[r + 1] = newptr[r] + len[r];
    {
        const int tuse = hcc_stamp_threads(ncol, 2);
#pragma omp parallel num_threads(tuse) reduction(| : failed) if (par)
        {
            hcc_mark *mark = (hcc_mark *)malloc((size_t)ncol * sizeof(hcc_mark));
            if (!mark)
                failed |= 1;
            else
                memset(mark, 0xFF, (size_t)ncol * sizeof(hcc_mark));
#pragma omp for schedule(dynamic, stretch)
            for (ST_int r = 0; r < nrow; r++)
            {
                if (!mark)
                    continue;
                if (src_val)
                    hcc_row_merge(src_col, src_val, rowptr[r], rowptr[r + 1], mark, r, newptr[r],
                                  newptr[r + 1], mcol, mval, 1);
                else
                    hcc_row_merge(src_col, src_val, rowptr[r], rowptr[r + 1], mark, r, newptr[r],
                                  newptr[r + 1], mcol, mval, 0);
            }
            free(mark);
        }
    }
    if (failed)
    {
        rc = 920;
        goto fail;
    }
    free(len);
    free(C->rowptr);
    free(C->col_own);
    free(C->val_own);
    C->rowptr = newptr;
    C->col_own = mcol;
    C->val_own = mval;
    C->col = mcol;
    C->val = mval;
    C->nnz = (ST_int)total;
    return 0;

fail:
    free(len);
    free(newptr);
    free(mcol);
    free(mval);
    hdfe_crosstab_free(C);
    return rc;
}

ST_int *hdfe_coef_chunks(const ST_int *rowptr, const ST_int *rows, ST_int n, int nchunks)
{
    ST_int *bound = (ST_int *)malloc(((size_t)nchunks + 1) * sizeof(ST_int));
    if (!bound)
        return NULL;
    /* With all rows present, rowptr gives the prefix sums directly.
     * Find the first end of a row that crosses each target. Repeated
     * cuts are allowed and a zero total first crosses at row end 1. */
    if (!rows && n > 0)
    {
        bound[0] = 0;
        bound[nchunks] = n;
        const long long span = (long long)rowptr[n] - rowptr[0];
        ST_int lo = 1;
        for (int c = 1; c < nchunks; ++c)
        {
            ST_int hi = n;
            while (lo < hi)
            {
                const ST_int mid = lo + (hi - lo) / 2;
                if (((long long)rowptr[mid] - rowptr[0]) * nchunks < span * c)
                    lo = mid + 1;
                else
                    hi = mid;
            }
            bound[c] = lo;
        }
        return bound;
    }
    long long total = 0;
    for (ST_int a = 0; a < n; a++)
    {
        const ST_int r = rows ? rows[a] : a;
        total += rowptr[r + 1] - rowptr[r];
    }
    bound[0] = 0;
    long long seen = 0;
    int c = 1;
    for (ST_int a = 0; a < n && c < nchunks; a++)
    {
        const ST_int r = rows ? rows[a] : a;
        seen += rowptr[r + 1] - rowptr[r];
        while (c < nchunks && seen * nchunks >= total * c)
            bound[c++] = a + 1;
    }
    while (c <= nchunks)
        bound[c++] = n;
    return bound;
}

/* ========================================================================
 * A cross-tabulation kept while the weights change
 * ======================================================================== */

/* Chunks of levels of the row effect that the weights are summed in */
#define HDFE_COEF_VALUE_CHUNKS 256
#define HDFE_COEF_VALUE_CHUNK_ROWS 8192

void hdfe_crossplan_free(hdfe_crossplan *P)
{
    if (!P)
        return;
    free(P->grouprow);
    free(P->cellptr);
    free(P->order);
    free(P->cell);
    free(P->col);
    free(P->val);
    free(P->chunk);
    memset(P, 0, sizeof(*P));
}

/* As hdfe_crosstab_build(), cell for cell, without the weights: the cells of
 * a level in the order their first rows appear. */
ST_retcode hdfe_crossplan_build(hdfe_crossplan *P, ST_int N, const ST_int *row_levels,
                                ST_int nrow, const ST_int *col_levels, ST_int ncol)
{
    memset(P, 0, sizeof(*P));
    hdfe_crosstab *C = &P->C;
    C->nrow = nrow;
    C->ncol = ncol;
    P->N = N;
    if (!col_levels || ncol < 1)
        return 198;

    ST_int *len = NULL;
    int sorted = 0, increasing = 0;
    /* the rows in the order of the row effect, and where each came from */
    hdfe_coef_fields moved;
    memset(&moved, 0, sizeof(moved));
    moved.nint = 1;
    moved.isrc[0] = col_levels;
    moved.want_order = 1;
    ST_retcode rc = hdfe_coef_group_move(N, row_levels, nrow, col_levels, ncol, &moved,
                                         &P->grouprow, &sorted, &increasing);
    if (rc)
        return rc;
    C->sorted = sorted;
    const int par = N > HDFE_COEF_PARALLEL_MIN;

    const ST_int *src_col = col_levels;
    if (!sorted)
    {
        P->order = moved.order;
        P->col = moved.idst[0];
        src_col = P->col;
    }
    C->rowptr = P->grouprow;
    C->col = src_col;
    C->nnz = N;

    {
        int nchunk = N / HDFE_COEF_VALUE_CHUNK_ROWS;
        if (nchunk > HDFE_COEF_VALUE_CHUNKS)
            nchunk = HDFE_COEF_VALUE_CHUNKS;
        if (nchunk < 1)
            nchunk = 1;
        P->chunk = hdfe_coef_chunks(P->grouprow, NULL, nrow, nchunk);
        P->nchunk = nchunk;
        if (!P->chunk)
        {
            rc = 920;
            goto fail;
        }
    }

    const ST_int *rowptr = P->grouprow;
    long long total = N;
    int failed = 0;
    if (!(sorted && increasing))
    {
        /* Distinct cells of every row */
        len = (ST_int *)malloc((size_t)nrow * sizeof(ST_int));
        if (!len)
        {
            rc = 920;
            goto fail;
        }
        total = 0;
        const int tuse = hcc_stamp_threads(ncol, 1);
#pragma omp parallel num_threads(tuse) reduction(+ : total) reduction(| : failed) if (par)
        {
            ST_int *stamp = (ST_int *)malloc((size_t)ncol * sizeof(ST_int));
            if (!stamp)
                failed |= 1;
            else
                memset(stamp, 0xFF, (size_t)ncol * sizeof(ST_int));
#pragma omp for schedule(dynamic, 1024)
            for (ST_int r = 0; r < nrow; r++)
            {
                if (!stamp)
                    continue;
                const ST_int distinct = hcc_row_distinct(src_col, rowptr[r], rowptr[r + 1], stamp, r);
                len[r] = distinct;
                total += distinct;
            }
            free(stamp);
        }
        if (failed)
        {
            rc = 920;
            goto fail;
        }
    }
    if (total == (long long)N)
    {
        /* one row per cell: the weights in grouped order, or as they are */
        free(len);
        len = NULL;
        if (!sorted)
        {
            P->val = (ST_double *)malloc((size_t)N * sizeof(ST_double));
            if (!P->val)
            {
                rc = 920;
                goto fail;
            }
        }
        return 0;
    }

    /* The cell of every row, cells in order of first appearance */
    {
        ST_int *newptr = (ST_int *)malloc(((size_t)nrow + 1) * sizeof(ST_int));
        ST_int *mcol = (ST_int *)malloc((size_t)total * sizeof(ST_int));
        P->cell = (ST_int *)malloc((size_t)N * sizeof(ST_int));
        P->val = (ST_double *)malloc((size_t)total * sizeof(ST_double));
        if (!newptr || !mcol || !P->cell || !P->val)
        {
            free(newptr);
            free(mcol);
            rc = 920;
            goto fail;
        }
        newptr[0] = 0;
        for (ST_int r = 0; r < nrow; r++)
            newptr[r + 1] = newptr[r] + len[r];
        ST_int *cell = P->cell;
        const int tuse = hcc_stamp_threads(ncol, 2);
#pragma omp parallel num_threads(tuse) reduction(| : failed) if (par)
        {
            hcc_mark *mark = (hcc_mark *)malloc((size_t)ncol * sizeof(hcc_mark));
            if (!mark)
                failed |= 1;
            else
                memset(mark, 0xFF, (size_t)ncol * sizeof(hcc_mark));
#pragma omp for schedule(dynamic, 1024)
            for (ST_int r = 0; r < nrow; r++)
            {
                if (!mark)
                    continue;
                hcc_row_cells(src_col, rowptr[r], rowptr[r + 1], mark, r, newptr[r], mcol, cell);
            }
            free(mark);
        }
        if (failed)
        {
            free(newptr);
            free(mcol);
            rc = 920;
            goto fail;
        }
        free(len);
        free(P->col);
        P->col = mcol;
        P->cellptr = newptr;
        C->rowptr = newptr;
        C->col = mcol;
        C->nnz = (ST_int)total;
    }
    return 0;

fail:
    free(len);
    hdfe_crossplan_free(P);
    return rc;
}

void hdfe_crossplan_values(hdfe_crossplan *P, const ST_double *w)
{
    hdfe_crosstab *C = &P->C;
    if (!P->val)
    {
        C->val = w;
        return;
    }
    const ST_int N = P->N;
    const ST_int *RESTRICT order = P->order, *RESTRICT cell = P->cell;
    ST_double *RESTRICT val = P->val;
    const int par = N > HDFE_COEF_PARALLEL_MIN;
    if (!cell)
    {
#pragma omp parallel for schedule(static) if (par)
        for (ST_int e = 0; e < N; e++)
        {
            if (e + HDFE_COEF_PREFETCH < N)
                HDFE_COEF_PREFETCH_READ(w + order[e + HDFE_COEF_PREFETCH]);
            val[e] = w[order[e]];
        }
    }
    else
    {
        /* A level's cells belong to that level alone, and its rows come in
         * their original order: every cell's weights are added in the order
         * hdfe_crosstab_build() adds them, whichever thread has the level. */
        const ST_int *RESTRICT grouprow = P->grouprow, *RESTRICT cellptr = P->cellptr;
        const ST_int *chunk = P->chunk;
#pragma omp parallel for schedule(dynamic, 1) if (par && P->nchunk > 1)
        for (int c = 0; c < P->nchunk; c++)
        {
            const ST_int r0 = chunk[c], r1 = chunk[c + 1];
            for (ST_int x = cellptr[r0]; x < cellptr[r1]; x++)
                val[x] = 0.0;
            if (order)
            {
                const ST_int end = grouprow[r1];
                for (ST_int e = grouprow[r0]; e < end; e++)
                {
                    if (e + HDFE_COEF_PREFETCH < end)
                        HDFE_COEF_PREFETCH_READ(w + order[e + HDFE_COEF_PREFETCH]);
                    val[cell[e]] += w[order[e]];
                }
            }
            else
            {
                for (ST_int e = grouprow[r0]; e < grouprow[r1]; e++)
                    val[cell[e]] += w[e];
            }
        }
    }
    C->val = val;
}

/* ========================================================================
 * Preconditioned conjugate gradients for several right-hand sides
 * ======================================================================== */

/* The passes over the vectors take their blocks in turn: the cores are not
 * equally fast, and an equal share for each makes every pass wait for the
 * slowest (HDFE_COEF_PCG_SCHEDULE: benchmarks/benchmark_hdfe_coef.c). What a
 * block computes does not depend on who computes it. */
#ifndef HDFE_COEF_PCG_SCHEDULE
#define HDFE_COEF_PCG_SCHEDULE dynamic, 1
#endif

/* s[k] = the sums part (nblk x K) of the blocks, added in order */
static void hcc_dots_total(const ST_double *part, ST_int nblk, int K, ST_double *s)
{
    for (int k = 0; k < K; k++)
    {
        ST_double total = 0.0;
        for (ST_int blk = 0; blk < nblk; blk++)
            total += part[(size_t)blk * K + k];
        s[k] = total;
    }
}

/*
 * The passes of an iteration over the levels j0..j1-1 of one block. K is a
 * constant where they are called (HDFE_COEF_K_DISPATCH): with the columns'
 * loops of a variable trip count the sums went through memory and a pass
 * took about 1 ns an element on one thread, which is most of an iteration
 * of a system too small for its vectors to be shared out (20,000 levels and
 * four columns: 0.33 ms an iteration, 0.25 of it here). The terms and their
 * order are the same, so the bits are.
 */

/* out[k] = sum over the block of a[j,k] * b[j,k] (* m[j] when m != NULL) */
HDFE_COEF_KERNEL void hcc_dots_block(const ST_double *a, const ST_double *b, const ST_double *m,
                                     ST_int j0, ST_int j1, ST_double *out, const int K)
{
    ST_double acc[HDFE_COEF_KMAX];
    for (int k = 0; k < K; k++)
        acc[k] = 0.0;
    if (m)
    {
        for (ST_int j = j0; j < j1; j++)
        {
            const ST_double *aj = a + (size_t)j * K, *bj = b + (size_t)j * K;
            const ST_double mj = m[j];
            for (int k = 0; k < K; k++)
                acc[k] += aj[k] * bj[k] * mj;
        }
    }
    else
    {
        for (ST_int j = j0; j < j1; j++)
        {
            const ST_double *aj = a + (size_t)j * K, *bj = b + (size_t)j * K;
            for (int k = 0; k < K; k++)
                acc[k] += aj[k] * bj[k];
        }
    }
    for (int k = 0; k < K; k++)
        out[k] = acc[k];
}

/* x += alpha p, r -= alpha q, and out[k] = the block's sum of r[j,k]^2
 * (* m[j] when m != NULL) of the updated r */
HDFE_COEF_KERNEL void hcc_step_dots_block(ST_double *RESTRICT x, ST_double *RESTRICT r,
                                          const ST_double *RESTRICT p,
                                          const ST_double *RESTRICT q, const ST_double *alpha,
                                          const ST_double *m, ST_int j0, ST_int j1,
                                          ST_double *out, const int K)
{
    ST_double acc[HDFE_COEF_KMAX], al[HDFE_COEF_KMAX];
    for (int k = 0; k < K; k++)
    {
        acc[k] = 0.0;
        al[k] = alpha[k];
    }
    for (ST_int j = j0; j < j1; j++)
    {
        ST_double *RESTRICT xj = x + (size_t)j * K, *RESTRICT rj = r + (size_t)j * K;
        const ST_double *RESTRICT pj = p + (size_t)j * K, *RESTRICT qj = q + (size_t)j * K;
        const ST_double mj = m ? m[j] : 1.0;
        for (int k = 0; k < K; k++)
        {
            xj[k] += al[k] * pj[k];
            rj[k] -= al[k] * qj[k];
        }
        if (m)
        {
            for (int k = 0; k < K; k++)
                acc[k] += rj[k] * rj[k] * mj;
        }
        else
        {
            for (int k = 0; k < K; k++)
                acc[k] += rj[k] * rj[k];
        }
    }
    for (int k = 0; k < K; k++)
        out[k] = acc[k];
}

/* x += alpha p, r -= alpha q */
HDFE_COEF_KERNEL void hcc_step_block(ST_double *RESTRICT x, ST_double *RESTRICT r,
                                     const ST_double *RESTRICT p, const ST_double *RESTRICT q,
                                     const ST_double *alpha, ST_int j0, ST_int j1, const int K)
{
    ST_double al[HDFE_COEF_KMAX];
    for (int k = 0; k < K; k++)
        al[k] = alpha[k];
    for (ST_int j = j0; j < j1; j++)
    {
        ST_double *RESTRICT xj = x + (size_t)j * K, *RESTRICT rj = r + (size_t)j * K;
        const ST_double *RESTRICT pj = p + (size_t)j * K, *RESTRICT qj = q + (size_t)j * K;
        for (int k = 0; k < K; k++)
        {
            xj[k] += al[k] * pj[k];
            rj[k] -= al[k] * qj[k];
        }
    }
}

/* p = z + beta p, with z = m r (m == NULL: z = r) when z is NULL; a finished
 * column's direction is zeroed */
HDFE_COEF_KERNEL void hcc_direction_block(ST_double *RESTRICT p, const ST_double *RESTRICT z,
                                          const ST_double *RESTRICT r, const ST_double *m,
                                          const ST_double *beta, const int *done, ST_int j0,
                                          ST_int j1, const int K)
{
    ST_double be[HDFE_COEF_KMAX];
    int off[HDFE_COEF_KMAX];
    for (int k = 0; k < K; k++)
    {
        be[k] = beta[k];
        off[k] = done[k];
    }
    if (z)
    {
        for (ST_int j = j0; j < j1; j++)
        {
            ST_double *RESTRICT pj = p + (size_t)j * K;
            const ST_double *RESTRICT zj = z + (size_t)j * K;
            for (int k = 0; k < K; k++)
                pj[k] = off[k] ? 0.0 : zj[k] + be[k] * pj[k];
        }
    }
    else
    {
        for (ST_int j = j0; j < j1; j++)
        {
            ST_double *RESTRICT pj = p + (size_t)j * K;
            const ST_double *RESTRICT rj = r + (size_t)j * K;
            const ST_double mj = m ? m[j] : 1.0;
            for (int k = 0; k < K; k++)
                pj[k] = off[k] ? 0.0 : mj * rj[k] + be[k] * pj[k];
        }
    }
}

/* s[k] = sum over j of a[j,k] * b[j,k] (* m[j] when m != NULL): fixed blocks
 * summed in order, so the result does not depend on the thread count */
static void hcc_dots(const ST_double *a, const ST_double *b, const ST_double *m, ST_int n, int K,
                     ST_double *part, ST_double *s, int par)
{
    const ST_int nblk = (n + HDFE_COEF_PCG_BLOCK - 1) / HDFE_COEF_PCG_BLOCK;
#pragma omp parallel for schedule(HDFE_COEF_PCG_SCHEDULE) if (par)
    for (ST_int blk = 0; blk < nblk; blk++)
    {
        const ST_int j0 = blk * HDFE_COEF_PCG_BLOCK;
        const ST_int j1 = n - j0 > HDFE_COEF_PCG_BLOCK ? j0 + HDFE_COEF_PCG_BLOCK : n;
        HDFE_COEF_K_DISPATCH(K, hcc_dots_block(a, b, m, j0, j1, part + (size_t)blk * K, KK))
    }
    hcc_dots_total(part, nblk, K, s);
}

/* x += alpha p, r -= alpha q, and in the same pass s[k] =
 * hcc_dots(r, r, m)[k] of the updated r: the same blocks, the same terms in
 * the same order */
static void hcc_step_dots(ST_double *RESTRICT x, ST_double *RESTRICT r,
                          const ST_double *RESTRICT p, const ST_double *RESTRICT q,
                          const ST_double *alpha, const ST_double *m, ST_int n, int K,
                          ST_double *part, ST_double *s, int par)
{
    const ST_int nblk = (n + HDFE_COEF_PCG_BLOCK - 1) / HDFE_COEF_PCG_BLOCK;
#pragma omp parallel for schedule(HDFE_COEF_PCG_SCHEDULE) if (par)
    for (ST_int blk = 0; blk < nblk; blk++)
    {
        const ST_int j0 = blk * HDFE_COEF_PCG_BLOCK;
        const ST_int j1 = n - j0 > HDFE_COEF_PCG_BLOCK ? j0 + HDFE_COEF_PCG_BLOCK : n;
        HDFE_COEF_K_DISPATCH(
            K, hcc_step_dots_block(x, r, p, q, alpha, m, j0, j1, part + (size_t)blk * K, KK))
    }
    hcc_dots_total(part, nblk, K, s);
}

/* Whether a column whose solve ended at rounding level should be solved once
 * more from its residuals: the rounding of this round, a fraction of the
 * column's sum of squares scale, has to exceed what the tolerance allows,
 * and the next round has to start from a clearly smaller column (its sum of
 * squares will be pot, the residual sum of squares of this one). */
static int hcc_refine(ST_double tol2, ST_double f0, ST_double pot, ST_double scale)
{
    const ST_double least = HDFE_COEF_POTENTIAL_FLOOR * f0;
    const ST_double left = pot > least ? pot : least;
    return HDFE_COEF_ROUNDING * HDFE_COEF_ROUNDING * scale > tol2 * left && 4.0 * pot < scale;
}

/* P->predict: the iterations a column whose last HDFE_COEF_RATE_STEPS
 * decreases are recent (in turn, the latest at it) needs to reach the rule
 * decrease <= target, should its decreases keep shrinking at the rate of the
 * newer half of them against the older half (sums of each: single decreases
 * jump about, and a rate from two of them misjudged runs by a factor of
 * three either way); HUGE_VAL when they stalled. Conjugate gradients usually
 * speed up, so this errs high. */
static ST_double hcc_need(const ST_double *recent, ST_int it, ST_double target)
{
    if (it < HDFE_COEF_RATE_STEPS)
        return HUGE_VAL;
    const int half = HDFE_COEF_RATE_STEPS / 2;
    ST_double older = 0.0, newer = 0.0;
    for (int s = 0; s < half; s++)
    {
        older += recent[(it + 1 + s) % HDFE_COEF_RATE_STEPS];
        newer += recent[(it + 1 + half + s) % HDFE_COEF_RATE_STEPS];
    }
    if (!(newer > target * half))
        return 0.0;
    if (!(older > newer))
        return HUGE_VAL;
    /* steps from the newer half's mean decrease down to the target */
    return log(target * half / newer) * half / log(newer / older);
}

/* A final step needs p' S p for alpha, but the new residual is discarded.
 * With the diagonal preconditioner, alpha near one is a useful guess on
 * well connected panels. Use it only to decide whether to try the cheaper
 * sweep. Check the actual decrease before changing x or the recurrence.
 * Leave a factor of two at the boundary since the two ways of computing
 * p' S p round differently. The ordinary stopping test still runs below. */
static int hcc_try_finish(const hdfe_coef_pcg_problem *P, const ST_double *p, ST_double *q,
                          const ST_double *rz, const ST_double *pot, ST_double tol2,
                          const int *done, int active, ST_double *part, ST_double *pq, int par)
{
    const int K = P->K;
    if (P->precond)
        return 0;
    int single = -1, keep = -1;
    for (int k = 0; k < K; k++)
    {
        if (done[k])
            continue;
        if (active == 1)
            single = k;
        if (!(rz[k] <= 0.5 * tol2 * pot[k]))
        {
            if (active == 1 || keep >= 0)
                return 0;
            keep = k;
        }
    }
    P->finish(P->apply_ctx, p, q, pq, single, keep);
    for (int k = 0; k < K; k++)
    {
        if (done[k] || k == keep)
            continue;
        if (!(pq[k] > 0.0))
            return 0;
        const ST_double decrease = (rz[k] / pq[k]) * rz[k];
        if (!(decrease > 0.0 && decrease <= 0.5 * tol2 * (pot[k] - decrease)))
            return 0;
    }
    if (keep >= 0)
    {
        /* Preserve the ordinary dot and recurrence for the continuing column. */
        ST_double dots[HDFE_COEF_KMAX];
        hcc_dots(p, q, NULL, P->n, K, part, dots, par);
        pq[keep] = dots[keep];
    }
    return 1;
}

ST_retcode hdfe_coef_pcg(const hdfe_coef_pcg_problem *P, const ST_double *g, ST_double *x,
                         const ST_double *f0, const ST_double *scale, ST_double *work,
                         unsigned char *state, ST_int *iterations)
{
    const ST_int n = P->n;
    const int K = P->K;
    const size_t len = (size_t)n * (size_t)K;
    ST_double *r = work, *p = work + len, *q = work + 2 * len, *z = work + 3 * len;
    ST_double *part = work + 4 * len;
    const ST_double *minv = P->minv;
    const ST_double tol2 = P->tolerance * P->tolerance;
    const int par = len > HDFE_COEF_PARALLEL_MIN;
    const ST_int nblk = (n + HDFE_COEF_PCG_BLOCK - 1) / HDFE_COEF_PCG_BLOCK;
    ST_double rz[HDFE_COEF_KMAX], pq[HDFE_COEF_KMAX], alpha[HDFE_COEF_KMAX], beta[HDFE_COEF_KMAX];
    ST_double pot[HDFE_COEF_KMAX], next[HDFE_COEF_KMAX], noise[HDFE_COEF_KMAX];
    int done[HDFE_COEF_KMAX];
    ST_int stopped[HDFE_COEF_KMAX];
    /* predict: every column's last decreases, in turn */
    ST_double recent[HDFE_COEF_KMAX][HDFE_COEF_RATE_STEPS];

    *iterations = 0;
    for (int k = 0; k < K; k++)
    {
        pot[k] = f0[k];
        noise[k] = HDFE_COEF_ROUNDING * HDFE_COEF_ROUNDING * scale[k];
        done[k] = state[k] != HDFE_COEF_COLUMN_ACTIVE;
        stopped[k] = 0;
    }
    if (P->warm)
    {
        /* residual and residual sum of squares at the starting point:
         * E(x) = f0 - 2 x'g + x'S x */
        ST_double xq[HDFE_COEF_KMAX], xg[HDFE_COEF_KMAX];
        P->apply(P->apply_ctx, x, q);
        hcc_dots(x, q, NULL, n, K, part, xq, par);
        hcc_dots(x, g, NULL, n, K, part, xg, par);
        for (int k = 0; k < K; k++)
            pot[k] += xq[k] - 2.0 * xg[k];
#pragma omp parallel for schedule(static) if (par)
        for (ST_int j = 0; j < n; j++)
        {
            for (int k = 0; k < K; k++)
                r[(size_t)j * K + k] = g[(size_t)j * K + k] - q[(size_t)j * K + k];
        }
    }
    else
    {
        memset(x, 0, len * sizeof(ST_double));
        memcpy(r, g, len * sizeof(ST_double));
    }

    /* p = z = M^-1 r, rz = r'z */
    if (P->precond)
    {
        P->precond(P->precond_ctx, r, z);
        hcc_dots(r, z, NULL, n, K, part, rz, par);
        memcpy(p, z, len * sizeof(ST_double));
    }
    else
    {
        hcc_dots(r, r, minv, n, K, part, rz, par);
#pragma omp parallel for schedule(static) if (par)
        for (ST_int j = 0; j < n; j++)
        {
            const ST_double mj = minv ? minv[j] : 1.0;
            for (int k = 0; k < K; k++)
                p[(size_t)j * K + k] = mj * r[(size_t)j * K + k];
        }
    }
    int active = 0;
    for (int k = 0; k < K; k++)
    {
        if (done[k])
            continue;
        if (!(rz[k] > noise[k]))
        {
            /* nothing above this round's rounding to solve for */
            done[k] = 1;
            state[k] = hcc_refine(tol2, f0[k], pot[k], scale[k]) ? HDFE_COEF_COLUMN_ROUNDING
                                                                 : HDFE_COEF_COLUMN_CONVERGED;
        }
        else
            active++;
    }
    if (P->warm || active < K)
    {
        /* columns that take no part keep their x and get no direction */
#pragma omp parallel for schedule(static) if (par)
        for (ST_int j = 0; j < n; j++)
        {
            for (int k = 0; k < K; k++)
            {
                if (done[k])
                    p[(size_t)j * K + k] = 0.0;
            }
        }
    }

    ST_int it = 0;
    int closing = 0;
    /* review: the next iteration at which the columns are judged again, and
     * how far the last one lay behind it */
    ST_int review_at = (P->predict && P->review > 0) ? P->maxiter + P->review : 0;
    ST_int review_gap = P->review;
    while (active > 0 && (it < P->maxiter || (closing && it - P->maxiter < P->extend)))
    {
        if (ctools_cancel_requested())
            return 1;
        it++;
        /* with predict, the columns are judged at maxiter, and with review
         * again after review, 3 review, 7 review, ... more iterations */
        const int again = review_at > 0 && it == review_at;
        if (again)
        {
            review_gap = review_gap < 1073741823 / 2 ? 2 * review_gap : 1073741823;
            review_at = review_at < 2147483647 - review_gap ? review_at + review_gap : 0;
        }
        const int judge = !P->predict || it <= P->maxiter || again;
        ST_double worst = 0.0;
        if (judge)
            closing = 1;
        if (P->apply_dot)
        {
            P->apply_dot(P->apply_ctx, p, q, part);
            hcc_dots_total(part, nblk, K, pq);
        }
        else if (!P->finish ||
                 !hcc_try_finish(P, p, q, rz, pot, tol2, done, active, part, pq, par))
        {
            P->apply(P->apply_ctx, p, q);
            hcc_dots(p, q, NULL, n, K, part, pq, par);
        }
        for (int k = 0; k < K; k++)
            alpha[k] = (!done[k] && pq[k] > 0.0) ? rz[k] / pq[k] : 0.0;

        /* x += alpha p, r -= alpha q */
        if (P->precond)
        {
#pragma omp parallel for schedule(HDFE_COEF_PCG_SCHEDULE) if (par)
            for (ST_int blk = 0; blk < nblk; blk++)
            {
                const ST_int j0 = blk * HDFE_COEF_PCG_BLOCK;
                const ST_int j1 = n - j0 > HDFE_COEF_PCG_BLOCK ? j0 + HDFE_COEF_PCG_BLOCK : n;
                HDFE_COEF_K_DISPATCH(K, hcc_step_block(x, r, p, q, alpha, j0, j1, KK))
            }
            P->precond(P->precond_ctx, r, z);
            hcc_dots(r, z, NULL, n, K, part, next, par);
        }
        else
            hcc_step_dots(x, r, p, q, alpha, minv, n, K, part, next, par);

        for (int k = 0; k < K; k++)
        {
            beta[k] = 0.0;
            if (done[k])
                continue;
            /* the step reduced the squared distance to the projection by
             * alpha * rz; stop when that is at most tol^2 of what is left */
            const ST_double decrease = alpha[k] * rz[k];
            pot[k] -= decrease;
            stopped[k] = it;
            const ST_double least = HDFE_COEF_POTENTIAL_FLOOR * f0[k];
            const ST_double left = pot[k] > least ? pot[k] : least;
            if (pq[k] > 0.0 && decrease <= tol2 * left)
            {
                done[k] = 1;
                state[k] = HDFE_COEF_COLUMN_CONVERGED;
            }
            else if (!(pq[k] > 0.0) || !(decrease > noise[k]) || !(next[k] > noise[k]))
            {
                /* The residual is down to the rounding of the recurrence.
                 * Steps from here on divide noise by noise and can undo the
                 * digits already gained, so this is as far as the round
                 * goes. */
                done[k] = 1;
                state[k] = hcc_refine(tol2, f0[k], pot[k], scale[k]) ? HDFE_COEF_COLUMN_ROUNDING
                                                                     : HDFE_COEF_COLUMN_CONVERGED;
            }
            else
            {
                beta[k] = next[k] / rz[k];
                if (P->predict)
                    recent[k][it % HDFE_COEF_RATE_STEPS] = decrease;
                if (judge && decrease > HDFE_COEF_NEAR * tol2 * left)
                {
                    const ST_double need =
                        P->predict ? hcc_need(recent[k], it, tol2 * left) : HUGE_VAL;
                    if (!(need <= (ST_double)P->predict))
                        closing = 0;
                    if (need > worst)
                        worst = need;
                }
            }
            if (done[k])
                active--;
            rz[k] = next[k];
        }
        /* the end of the probe: a column will not finish in time; the caller
         * may rather let it go on than have it stop. The rate of a few steps
         * says little about a run that does not converge at a rate (a graph
         * of firms that workers rarely leave was given 80 to 150 more
         * iterations at every judgement of a run of 3,700): a run that is
         * not about to end is expected to take at least as long again as it
         * has taken, which bounds what the plain iterations can cost beyond
         * the alternative by what they have cost so far. */
        if (P->predict && (it == P->maxiter || again) && active > 0 && P->escalate)
        {
            ST_double need = worst;
            if (worst > 0.0 && (ST_double)it > need)
                need = (ST_double)it;
            if (!closing || need > (ST_double)P->predict)
                closing = !P->escalate(P->escalate_ctx, need);
        }

        /* p = z + beta p; a finished column's direction is zeroed */
#pragma omp parallel for schedule(HDFE_COEF_PCG_SCHEDULE) if (par)
        for (ST_int blk = 0; blk < nblk; blk++)
        {
            const ST_int j0 = blk * HDFE_COEF_PCG_BLOCK;
            const ST_int j1 = n - j0 > HDFE_COEF_PCG_BLOCK ? j0 + HDFE_COEF_PCG_BLOCK : n;
            HDFE_COEF_K_DISPATCH(K, hcc_direction_block(p, P->precond ? z : NULL, r, minv, beta,
                                                        done, j0, j1, KK))
        }
    }
    for (int k = 0; k < K; k++)
    {
        if (stopped[k] > *iterations)
            *iterations = stopped[k];
    }
    return active > 0 ? 430 : 0;
}

/* ========================================================================
 * Dense Cholesky of a positive semidefinite matrix
 * ======================================================================== */

/* Columns of the factor that are finished together: the rows below them are
 * then shared out once per block instead of once per column */
#define HDFE_COEF_CHOL_BLOCK 32

/* Row i's entries in the columns j0..j1-1 (j1 <= i): each is one dot product
 * of two row prefixes. The rows j0..j1-1 are final up to their diagonals,
 * and so is row i left of j0. */
static void hcc_chol_row(ST_double *A, ST_int n, ST_int i, ST_int j0, ST_int j1,
                         const unsigned char *dead)
{
    ST_double *RESTRICT Ai = A + (size_t)i * n;
    for (ST_int j = j0; j < j1; j++)
    {
        const ST_double *RESTRICT Aj = A + (size_t)j * n;
        if (dead[j])
        {
            Ai[j] = 0.0;
            continue;
        }
        const ST_double inv = 1.0 / Aj[j];
        ST_double s = 0.0;
#pragma omp simd reduction(+ : s)
        for (ST_int k = 0; k < j; k++)
            s += Ai[k] * Aj[k];
        Ai[j] = (Ai[j] - s) * inv;
    }
}

ST_retcode hdfe_coef_chol_factor(ST_double *A, ST_int n, const unsigned char *pin,
                                 unsigned char *dead, ST_double *weakest)
{
    ST_double *d0 = (ST_double *)malloc((size_t)(n > 0 ? n : 1) * sizeof(ST_double));
    if (!d0)
        return 920;
    for (ST_int j = 0; j < n; j++)
        d0[j] = A[(size_t)j * n + j];
    ST_double low = 1.0;

    /* A block of columns at a time: its own rows one after the other (a
     * row's entries left of its diagonal, then its pivot), then every row
     * below it by itself. Every entry is one dot product of two row
     * prefixes whichever thread forms it. */
    for (ST_int j0 = 0; j0 < n; j0 += HDFE_COEF_CHOL_BLOCK)
    {
        const ST_int j1 = n - j0 > HDFE_COEF_CHOL_BLOCK ? j0 + HDFE_COEF_CHOL_BLOCK : n;
        for (ST_int j = j0; j < j1; j++)
        {
            hcc_chol_row(A, n, j, j0, j, dead);
            ST_double *Aj = A + (size_t)j * n;
            ST_double acc = 0.0;
#pragma omp simd reduction(+ : acc)
            for (ST_int k = 0; k < j; k++)
                acc += Aj[k] * Aj[k];
            const ST_double d = Aj[j] - acc;
            if ((pin && pin[j]) || !(d0[j] > 0.0) || !(d > HDFE_COEF_PIVOT_TOL * d0[j]))
            {
                dead[j] = 1;
                Aj[j] = 1.0;
            }
            else
            {
                dead[j] = 0;
                Aj[j] = sqrt(d);
                if (d < low * d0[j])
                    low = d / d0[j];
            }
        }
        const size_t below = (size_t)(n - j1) * (size_t)(j1 - j0) * (size_t)j1;
#pragma omp parallel for schedule(static) if (below > 4 * (size_t)HDFE_COEF_PARALLEL_MIN)
        for (ST_int i = j1; i < n; i++)
            hcc_chol_row(A, n, i, j0, j1, dead);
    }
    free(d0);
    *weakest = low;
    return 0;
}

void hdfe_coef_direct_state(ST_int n, int K, const ST_double *g, const ST_double *b,
                            const ST_double *f0, const ST_double *scale, ST_double tolerance,
                            ST_double weakest, unsigned char *state)
{
    const ST_double tol2 = tolerance * tolerance;
    const ST_double unit = HDFE_COEF_ROUNDING * HDFE_COEF_ROUNDING;
    for (int k = 0; k < K; k++)
    {
        /* b'g = b'S b, the part of f0 the kept effects explain */
        ST_double explained = 0.0;
        for (ST_int j = 0; j < n; j++)
            explained += b[(size_t)j * K + k] * g[(size_t)j * K + k];
        if (!(explained > 0.0))
            explained = 0.0;
        const ST_double pot = f0[k] > explained ? f0[k] - explained : 0.0;
        const ST_double least = HDFE_COEF_POTENTIAL_FLOOR * f0[k];
        const ST_double left = pot > least ? pot : least;
        /* the solve's own error is relative to what it explains and grows
         * with the weakest pivot; a second round explains almost nothing */
        const int solve = unit * explained > tol2 * left * weakest * weakest;
        state[k] = (solve || hcc_refine(tol2, f0[k], pot, scale[k])) ? HDFE_COEF_COLUMN_ROUNDING
                                                                     : HDFE_COEF_COLUMN_CONVERGED;
    }
}

int hdfe_coef_refine_span(const unsigned char *state, int K, int *first, int *count)
{
    int lo = K, hi = -1;
    for (int k = 0; k < K; k++)
    {
        if (state[k] == HDFE_COEF_COLUMN_ROUNDING)
        {
            if (k < lo)
                lo = k;
            hi = k;
        }
    }
    if (hi < 0)
        return 0;
    *first += lo;
    *count = hi - lo + 1;
    return 1;
}

void hdfe_coef_chol_solve(const ST_double *L, ST_int n, const unsigned char *dead, ST_double *x,
                          int K)
{
    for (ST_int i = 0; i < n; i++)
    {
        const ST_double *Li = L + (size_t)i * n;
        ST_double *xi = x + (size_t)i * K;
        if (dead[i])
        {
            for (int k = 0; k < K; k++)
                xi[k] = 0.0;
            continue;
        }
        for (ST_int j = 0; j < i; j++)
        {
            const ST_double l = Li[j];
            const ST_double *xj = x + (size_t)j * K;
            for (int k = 0; k < K; k++)
                xi[k] -= l * xj[k];
        }
        const ST_double inv = 1.0 / Li[i];
        for (int k = 0; k < K; k++)
            xi[k] *= inv;
    }
    for (ST_int i = n - 1; i >= 0; i--)
    {
        ST_double *xi = x + (size_t)i * K;
        if (dead[i])
            continue;
        for (ST_int j = i + 1; j < n; j++)
        {
            const ST_double l = L[(size_t)j * n + i];
            const ST_double *xj = x + (size_t)j * K;
            for (int k = 0; k < K; k++)
                xi[k] -= l * xj[k];
        }
        const ST_double inv = 1.0 / L[(size_t)i * n + i];
        for (int k = 0; k < K; k++)
            xi[k] *= inv;
    }
}

/* ========================================================================
 * Passes over the data rows
 * ======================================================================== */

/* t[level of B] += w x over the rows i0..i1-1 */
HDFE_COEF_KERNEL void hcc_rows_sum(const hdfe_coef_rows *D, const ST_double *RESTRICT X, ST_int i0,
                                   ST_int i1, ST_double *RESTRICT t, const int K)
{
    const ST_int *RESTRICT lvB = D->lvB;
    const ST_double *RESTRICT w = D->w;
    const size_t N = (size_t)D->N;
    if (w)
    {
        for (ST_int i = i0; i < i1; i++)
        {
            ST_double *tf = t + (size_t)(lvB[i] - 1) * K;
            const ST_double wi = w[i];
            for (int k = 0; k < K; k++)
                tf[k] += wi * X[(size_t)k * N + i];
        }
    }
    else
    {
        for (ST_int i = i0; i < i1; i++)
        {
            ST_double *tf = t + (size_t)(lvB[i] - 1) * K;
            for (int k = 0; k < K; k++)
                tf[k] += X[(size_t)k * N + i];
        }
    }
}

/* hcc_rows_sum() for rows that mostly stay in the level of the row before
 * (rows grouped by B): the level's sums are carried in registers while the
 * rows are of it, and are written when the level changes. A sum in memory
 * makes every row wait for the one before it to be stored. The same values
 * are added in the same order. */
HDFE_COEF_KERNEL void hcc_rows_sum_runs(const hdfe_coef_rows *D, const ST_double *RESTRICT X,
                                        ST_int i0, ST_int i1, ST_double *RESTRICT t, const int K)
{
    const ST_int *RESTRICT lvB = D->lvB;
    const ST_double *RESTRICT w = D->w;
    const size_t N = (size_t)D->N;
    ST_double acc[HDFE_COEF_KMAX];
    if (i0 >= i1)
        return;
    ST_int l = lvB[i0];
    ST_double *tf = t + (size_t)(l - 1) * K;
    for (int k = 0; k < K; k++)
        acc[k] = tf[k];
    for (ST_int i = i0; i < i1; i++)
    {
        if (lvB[i] != l)
        {
            for (int k = 0; k < K; k++)
                tf[k] = acc[k];
            l = lvB[i];
            tf = t + (size_t)(l - 1) * K;
            for (int k = 0; k < K; k++)
                acc[k] = tf[k];
        }
        const ST_double wi = w ? w[i] : 1.0;
        for (int k = 0; k < K; k++)
            acc[k] += wi * X[(size_t)k * N + i];
    }
    for (int k = 0; k < K; k++)
        tf[k] = acc[k];
}

/* With v = x - a0[level of B]: g[level of each kept effect] += w v,
 * ss[k] += w v^2 and ss[K + k] += w x^2, over the rows i0..i1-1 */
HDFE_COEF_KERNEL void hcc_rows_rhs(const hdfe_coef_rows *D, const ST_double *RESTRICT X, ST_int i0,
                                   ST_int i1, const ST_double *RESTRICT a0, ST_double *RESTRICT g,
                                   ST_double *RESTRICT ss, const int nk, const int K)
{
    const ST_int *RESTRICT lvB = D->lvB;
    const ST_double *RESTRICT w = D->w;
    const size_t N = (size_t)D->N;
    ST_double wv[HDFE_COEF_KMAX];
    for (ST_int i = i0; i < i1; i++)
    {
        const ST_double *af = a0 + (size_t)(lvB[i] - 1) * K;
        const ST_double wi = w ? w[i] : 1.0;
        for (int k = 0; k < K; k++)
        {
            const ST_double x = X[(size_t)k * N + i];
            const ST_double v = x - af[k];
            wv[k] = wi * v;
            ss[k] += wv[k] * v;
            ss[K + k] += wi * x * x;
        }
        for (int h = 0; h < nk; h++)
        {
            ST_double *gj = g + (size_t)(D->off[h] + D->lvk[h][i] - 1) * K;
            for (int k = 0; k < K; k++)
                gj[k] += wv[k];
        }
    }
}

/* Rows of one stretch of hcc_rows_rhs_runs() */
#define HDFE_COEF_RHS_ROWS 64

/*
 * hcc_rows_rhs() for rows that tend to stay in the level of some kept effect
 * that the row before was in (years that come in blocks): such a level's
 * sums are carried in registers while the rows are of it, as in
 * hcc_rows_sum_runs(). The rows are taken a stretch at a time: their
 * weighted values are kept (they stay in the first-level cache) and the kept
 * effects taken one after the other, each in the way that suits its levels
 * in the stretch (two of four pairs of rows looked at tell). Every sum adds
 * the same values in row order as in hcc_rows_rhs().
 */
HDFE_COEF_KERNEL void hcc_rows_rhs_runs(const hdfe_coef_rows *D, const ST_double *RESTRICT X,
                                        ST_int i0, ST_int i1, const ST_double *RESTRICT a0,
                                        ST_double *RESTRICT g, ST_double *RESTRICT ss,
                                        const int nk, const int K)
{
    const ST_int *RESTRICT lvB = D->lvB;
    const ST_double *RESTRICT w = D->w;
    const size_t N = (size_t)D->N;
    ST_double wv[HDFE_COEF_RHS_ROWS * HDFE_COEF_KMAX];
    ST_double sv[HDFE_COEF_KMAX], sx[HDFE_COEF_KMAX], acc[HDFE_COEF_KMAX];
    for (int k = 0; k < K; k++)
    {
        sv[k] = ss[k];
        sx[k] = ss[K + k];
    }
    for (ST_int s = i0; s < i1; s += HDFE_COEF_RHS_ROWS)
    {
        const ST_int n = i1 - s < HDFE_COEF_RHS_ROWS ? i1 - s : HDFE_COEF_RHS_ROWS;
        const ST_int q = n / 4;
        for (ST_int r = 0; r < n; r++)
        {
            const ST_int i = s + r;
            const ST_double *af = a0 + (size_t)(lvB[i] - 1) * K;
            const ST_double wi = w ? w[i] : 1.0;
            for (int k = 0; k < K; k++)
            {
                const ST_double x = X[(size_t)k * N + i];
                const ST_double v = x - af[k];
                const ST_double p = wi * v;
                wv[(size_t)r * K + k] = p;
                sv[k] += p * v;
                sx[k] += wi * x * x;
            }
        }
        for (int h = 0; h < nk; h++)
        {
            const ST_int *RESTRICT lv = D->lvk[h] + s;
            ST_double *gh = g + (size_t)D->off[h] * K;
            if (q < 2 || (lv[1] == lv[0]) + (lv[q + 1] == lv[q]) + (lv[2 * q + 1] == lv[2 * q]) +
                                 (lv[3 * q + 1] == lv[3 * q]) <
                             2)
            {
                for (ST_int r = 0; r < n; r++)
                {
                    ST_double *gj = gh + (size_t)(lv[r] - 1) * K;
                    for (int k = 0; k < K; k++)
                        gj[k] += wv[(size_t)r * K + k];
                }
                continue;
            }
            ST_int l = lv[0];
            ST_double *gj = gh + (size_t)(l - 1) * K;
            for (int k = 0; k < K; k++)
                acc[k] = gj[k];
            for (ST_int r = 0; r < n; r++)
            {
                if (lv[r] != l)
                {
                    for (int k = 0; k < K; k++)
                        gj[k] = acc[k];
                    l = lv[r];
                    gj = gh + (size_t)(l - 1) * K;
                    for (int k = 0; k < K; k++)
                        acc[k] = gj[k];
                }
                for (int k = 0; k < K; k++)
                    acc[k] += wv[(size_t)r * K + k];
            }
            for (int k = 0; k < K; k++)
                gj[k] = acc[k];
        }
    }
    for (int k = 0; k < K; k++)
    {
        ss[k] = sv[k];
        ss[K + k] = sx[k];
    }
}

/* Whether the rows i0..i1-1 tend to stay in the level of some kept effect
 * that the row before was in: a quarter of 64 pairs of rows spread over them
 * do. It decides how their sums are formed, not what they are. */
static int hcc_rows_stay(const hdfe_coef_rows *D, ST_int i0, ST_int i1)
{
    const ST_int n = i1 - i0;
    if (n < 2)
        return 0;
    for (int h = 0; h < D->nk; h++)
    {
        const ST_int *lv = D->lvk[h];
        int stay = 0;
        for (int x = 0; x < 64; x++)
        {
            const ST_int i = i0 + (ST_int)((long long)(n - 1) * x / 64);
            stay += lv[i + 1] == lv[i];
        }
        if (stay >= 16)
            return 1;
    }
    return 0;
}

/* Values of the K columns in one stretch of rows of the fused pass below: a
 * stretch stays in the second-level cache between its two readings. */
#define HDFE_COEF_FUSED_VALUES 16384

/*
 * Rows grouped by B: hcc_rows_sum(), the division by the level counts and
 * hcc_rows_rhs() over the rows i0..i1-1 (i0 and i1 are level boundaries),
 * a stretch of whole levels at a time. A level's sum is complete when its
 * rows end, so the pass that subtracts the level means can follow at once
 * and finds the rows in the cache: the columns come from memory once
 * instead of twice. Every sum adds the same values in the same order as the
 * two separate passes.
 *
 * a0 is set here for every level from the one after row i0-1's through row
 * i1-1's (through the last one when i1 is N); levels without rows get zero.
 * stay: hcc_rows_stay() of the rows.
 */
HDFE_COEF_KERNEL void hcc_rows_rhs_grouped(const hdfe_coef_rows *D, const ST_double *RESTRICT X,
                                           ST_int i0, ST_int i1, ST_double *RESTRICT a0,
                                           ST_double *RESTRICT g, ST_double *RESTRICT ss,
                                           const int stay, const int nk, const int K)
{
    const ST_int *RESTRICT lvB = D->lvB;
    const ST_double *RESTRICT invB = D->invB;
    const ST_int step = HDFE_COEF_FUSED_VALUES / K > 256 ? HDFE_COEF_FUSED_VALUES / K : 256;
    /* levels below lo are done (0-based) */
    ST_int lo = i0 > 0 ? lvB[i0 - 1] : 0;
    ST_int s = i0;
    while (s < i1)
    {
        ST_int e = i1 - s > step ? s + step : i1;
        while (e < i1 && lvB[e] == lvB[e - 1])
            e++;
        const ST_int hi = lvB[e - 1];
        memset(a0 + (size_t)lo * K, 0, (size_t)(hi - lo) * K * sizeof(ST_double));
        if (e - s >= 2 * (hi - lo))
            hcc_rows_sum_runs(D, X, s, e, a0, K);
        else
            hcc_rows_sum(D, X, s, e, a0, K);
        for (ST_int f = lo; f < hi; f++)
        {
            const ST_double ib = invB[f];
            for (int k = 0; k < K; k++)
                a0[(size_t)f * K + k] *= ib;
        }
        if (stay)
            hcc_rows_rhs_runs(D, X, s, e, a0, g, ss, nk, K);
        else
            hcc_rows_rhs(D, X, s, e, a0, g, ss, nk, K);
        lo = hi;
        s = e;
    }
    if (i1 == D->N && lo < D->nB)
        memset(a0 + (size_t)lo * K, 0, (size_t)(D->nB - lo) * K * sizeof(ST_double));
}

void hdfe_coef_rowplan_free(hdfe_coef_rowplan *R)
{
    free(R->tbuf);
    free(R->gbuf);
    free(R->ssbuf);
    memset(R, 0, sizeof(*R));
}

/* buf holds at least bytes: kept when it already does (contents are scratch) */
static int hcc_grow(ST_double **buf, size_t *have, size_t bytes)
{
    if (*buf && *have >= bytes)
        return 1;
    free(*buf);
    *buf = (ST_double *)malloc(bytes ? bytes : 1);
    *have = *buf ? bytes : 0;
    return *buf != NULL;
}

ST_retcode hdfe_coef_rowplan_init(hdfe_coef_rowplan *R, const hdfe_coef_rows *D, int K)
{
    const ST_int N = D->N;
    const size_t per_k = (size_t)D->m * (size_t)K * sizeof(ST_double);
    const size_t per_b = (size_t)D->nB * (size_t)K * sizeof(ST_double);
    int nrc = N / HDFE_COEF_ROW_CHUNK_ROWS;
    if (nrc > HDFE_COEF_ROW_CHUNKS)
        nrc = HDFE_COEF_ROW_CHUNKS;
    if (nrc < 1)
        nrc = 1;
    while (nrc > 1 && (per_k * (size_t)nrc > HDFE_COEF_BUFFER_BYTES ||
                       (!D->sorted && per_b * (size_t)nrc > HDFE_COEF_BUFFER_BYTES)))
        nrc /= 2;
    if (nrc < 4 && N >= 4 * HDFE_COEF_ROW_CHUNK_ROWS && K > 1)
    {
        /* The buffers leave too few chunks to be worth it: one column per
         * thread, in column-major scratch. */
        R->nrc = 0;
        R->private_b = 0;
        if (!hcc_grow(&R->gbuf, &R->gbytes,
                      ((size_t)D->nB + (size_t)D->m) * (size_t)K * sizeof(ST_double)))
        {
            hdfe_coef_rowplan_free(R);
            return 920;
        }
        return 0;
    }
    R->nrc = nrc;
    R->private_b = !D->sorted && nrc > 1;
    R->bound[0] = 0;
    for (int c = 1; c < nrc; c++)
    {
        ST_int i = (ST_int)((long long)N * c / nrc);
        if (i < R->bound[c - 1])
            i = R->bound[c - 1];
        /* grouped rows: a level of B stays within one chunk */
        if (D->sorted)
        {
            while (i > 0 && i < N && D->lvB[i] == D->lvB[i - 1])
                i++;
        }
        R->bound[c] = i;
    }
    R->bound[nrc] = N;
    int ok = hcc_grow(&R->gbuf, &R->gbytes, (size_t)nrc * per_k);
    ok &= hcc_grow(&R->ssbuf, &R->ssbytes, (size_t)nrc * 2 * (size_t)K * sizeof(ST_double));
    if (R->private_b)
        ok &= hcc_grow(&R->tbuf, &R->tbytes, (size_t)nrc * per_b);
    if (!ok)
    {
        hdfe_coef_rowplan_free(R);
        return 920;
    }
    return 0;
}

void hdfe_coef_rows_rhs(const hdfe_coef_rows *D, const hdfe_coef_rowplan *R, const ST_double *X,
                        int K, ST_double *a0, ST_double *g, ST_double *f0, ST_double *scale)
{
    const ST_int N = D->N, nB = D->nB, m = D->m;
    const int nk = D->nk;
    const ST_double *invB = D->invB;
    const int par = (size_t)N * (size_t)K > HDFE_COEF_PARALLEL_MIN;

    if (R->nrc == 0)
    {
        ST_double *ca = R->gbuf, *cg = R->gbuf + (size_t)nB * (size_t)K;
        const int stay = hcc_rows_stay(D, 0, N);
#pragma omp parallel for schedule(dynamic, 1) if (par)
        for (int k = 0; k < K; k++)
        {
            const ST_double *x = X + (size_t)k * (size_t)N;
            ST_double *ak = ca + (size_t)k * nB, *gk = cg + (size_t)k * m;
            ST_double ss[2] = {0.0, 0.0};
            memset(gk, 0, (size_t)m * sizeof(ST_double));
            if (D->sorted)
                hcc_rows_rhs_grouped(D, x, 0, N, ak, gk, ss, stay, nk, 1);
            else
            {
                memset(ak, 0, (size_t)nB * sizeof(ST_double));
                hcc_rows_sum(D, x, 0, N, ak, 1);
                for (ST_int f = 0; f < nB; f++)
                    ak[f] *= invB[f];
                if (stay)
                    hcc_rows_rhs_runs(D, x, 0, N, ak, gk, ss, nk, 1);
                else
                    hcc_rows_rhs(D, x, 0, N, ak, gk, ss, nk, 1);
            }
            f0[k] = ss[0];
            scale[k] = ss[1];
        }
#pragma omp parallel for schedule(static) if (par)
        for (ST_int f = 0; f < nB; f++)
        {
            for (int k = 0; k < K; k++)
                a0[(size_t)f * K + k] = ca[(size_t)k * nB + f];
        }
#pragma omp parallel for schedule(static) if (par)
        for (ST_int j = 0; j < m; j++)
        {
            for (int k = 0; k < K; k++)
                g[(size_t)j * K + k] = cg[(size_t)k * m + j];
        }
        return;
    }

    const int nrc = R->nrc;
    const size_t stride_b = (size_t)nB * (size_t)K, stride_k = (size_t)m * (size_t)K;
    /* level means of B */
    if (R->private_b)
    {
#pragma omp parallel for schedule(dynamic, 1) if (par)
        for (int c = 0; c < nrc; c++)
        {
            ST_double *t = R->tbuf + (size_t)c * stride_b;
            memset(t, 0, stride_b * sizeof(ST_double));
            HDFE_COEF_K_DISPATCH(K, hcc_rows_sum(D, X, R->bound[c], R->bound[c + 1], t, KK))
        }
#pragma omp parallel for schedule(static) if (par)
        for (ST_int f = 0; f < nB; f++)
        {
            for (int k = 0; k < K; k++)
            {
                ST_double total = 0.0;
                for (int c = 0; c < nrc; c++)
                    total += R->tbuf[(size_t)c * stride_b + (size_t)f * K + k];
                a0[(size_t)f * K + k] = total * invB[f];
            }
        }
    }
    else if (!D->sorted)
    {
        /* one chunk */
        memset(a0, 0, stride_b * sizeof(ST_double));
#pragma omp parallel for schedule(dynamic, 1) if (par && nrc > 1)
        for (int c = 0; c < nrc; c++)
        {
            HDFE_COEF_K_DISPATCH(K, hcc_rows_sum(D, X, R->bound[c], R->bound[c + 1], a0, KK))
        }
#pragma omp parallel for schedule(static) if (par)
        for (ST_int f = 0; f < nB; f++)
        {
            for (int k = 0; k < K; k++)
                a0[(size_t)f * K + k] *= invB[f];
        }
    }
    /* Level sums of the kept effects of the B-demeaned columns. Rows grouped
     * by B (a level of B then lies within one chunk) take the level means of
     * B in the same pass. */
    const int fused = D->sorted && !R->private_b;
#pragma omp parallel for schedule(dynamic, 1) if (par && nrc > 1)
    for (int c = 0; c < nrc; c++)
    {
        ST_double *gc = R->gbuf + (size_t)c * stride_k, *ssc = R->ssbuf + (size_t)c * 2 * K;
        memset(gc, 0, stride_k * sizeof(ST_double));
        for (int k = 0; k < 2 * K; k++)
            ssc[k] = 0.0;
        const int stay = hcc_rows_stay(D, R->bound[c], R->bound[c + 1]);
        if (fused && nk == 1)
        {
            HDFE_COEF_K_DISPATCH(K, hcc_rows_rhs_grouped(D, X, R->bound[c], R->bound[c + 1], a0, gc,
                                                         ssc, stay, 1, KK))
        }
        else if (fused)
        {
            HDFE_COEF_K_DISPATCH(K, hcc_rows_rhs_grouped(D, X, R->bound[c], R->bound[c + 1], a0, gc,
                                                         ssc, stay, nk, KK))
        }
        else if (stay)
        {
            HDFE_COEF_K_DISPATCH(
                K, hcc_rows_rhs_runs(D, X, R->bound[c], R->bound[c + 1], a0, gc, ssc, nk, KK))
        }
        else if (nk == 1)
        {
            HDFE_COEF_K_DISPATCH(
                K, hcc_rows_rhs(D, X, R->bound[c], R->bound[c + 1], a0, gc, ssc, 1, KK))
        }
        else
        {
            HDFE_COEF_K_DISPATCH(
                K, hcc_rows_rhs(D, X, R->bound[c], R->bound[c + 1], a0, gc, ssc, nk, KK))
        }
    }
#pragma omp parallel for schedule(static) if (par && stride_k > 4096)
    for (ST_int j = 0; j < m; j++)
    {
        for (int k = 0; k < K; k++)
        {
            ST_double total = 0.0;
            for (int c = 0; c < nrc; c++)
                total += R->gbuf[(size_t)c * stride_k + (size_t)j * K + k];
            g[(size_t)j * K + k] = total;
        }
    }
    for (int k = 0; k < K; k++)
    {
        ST_double centred = 0.0, raw = 0.0;
        for (int c = 0; c < nrc; c++)
        {
            centred += R->ssbuf[(size_t)c * 2 * K + k];
            raw += R->ssbuf[(size_t)c * 2 * K + K + k];
        }
        f0[k] = centred;
        scale[k] = raw;
    }
}

void hdfe_coef_rows_residual(const hdfe_coef_rows *D, ST_double *X, int K, const ST_double *a,
                             const ST_double *beta)
{
    const ST_int N = D->N;
    const int nk = D->nk;
    const ST_int tile = 8192;
    const ST_int nblk = N / tile + (N % tile != 0);
#pragma omp parallel for schedule(dynamic, 2) if ((size_t)N * (size_t)K > HDFE_COEF_PARALLEL_MIN)
    for (ST_int blk = 0; blk < nblk; blk++)
    {
        const ST_int i0 = blk * tile, i1 = N - i0 > tile ? i0 + tile : N;
        if (nk == 1)
        {
            HDFE_COEF_K_DISPATCH(K, hdfe_coef_residual_block(D, X, i0, i1, a, beta, 1, KK))
        }
        else if (K <= 6 && nk == 2)
        {
            HDFE_COEF_K_DISPATCH(K, hdfe_coef_residual_block(D, X, i0, i1, a, beta, 2, KK))
        }
        else if (K <= 6 && nk == 3)
        {
            HDFE_COEF_K_DISPATCH(K, hdfe_coef_residual_block(D, X, i0, i1, a, beta, 3, KK))
        }
        else if (K <= 6 && nk == 4)
        {
            HDFE_COEF_K_DISPATCH(K, hdfe_coef_residual_block(D, X, i0, i1, a, beta, 4, KK))
        }
        else
        {
            HDFE_COEF_K_DISPATCH(K, hdfe_coef_residual_block(D, X, i0, i1, a, beta, nk, KK))
        }
    }
}
