/*
    ctools_hdfe_utils.c
    Shared utilities for HDFE regression commands (creghdfe, civreghdfe)

    Implements singleton detection, FE level remapping, and cluster ID remapping.
*/

#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#include "ctools_hdfe_utils.h"
#include "ctools_order_numeric.h"

/*
    `row` is the only row still counted in one of its levels. Drop it unless
    it is already dropped or, with fweights, its weight is not 1: reghdfe
    (FE_Factor::drop_singletons) drops a level only when its total fweight is
    1, i.e. one row of weight 1 since fweights are positive integers. Dropped
    rows wait on a stack until their level counts are decremented; the stack
    grows by copying, and each row is pushed at most once.
    Returns -1 on allocation failure.
*/
static int singleton_drop(ST_int row, ST_int *mask, const ST_double *fweights,
                          ST_int **stack, size_t *len, size_t *cap)
{
    if (!mask[row] || (fweights && fweights[row] != 1.0)) return 0;
    if (*len == *cap) {
        size_t grown_cap = *cap ? 2 * *cap : 1024;
        ST_int *grown = (ST_int *)malloc(grown_cap * sizeof(ST_int));
        if (!grown) return -1;
        if (*len) memcpy(grown, *stack, *len * sizeof(ST_int));
        free(*stack);
        *stack = grown;
        *cap = grown_cap;
    }
    mask[row] = 0;
    (*stack)[(*len)++] = row;
    return 0;
}

/*
    cx[2*l] += rows with level l, cx[2*l+1] ^= their indices, for N levels
    in 0..maxl (both are exact in any order). A table small enough to copy
    once per row block (singleton_private_table) is built in B parallel
    blocks and summed; a larger one is built serially, which on this kind of
    random update is as fast as any split of the rows that was measured
    (atomics, private copies, partitions by level range). Returns whether
    the table was built.
*/
#define CTOOLS_SINGLETON_PRIVATE_ENTRIES ((size_t)1 << 21)
static int singleton_private_table(ST_int maxl, int B)
{
    return B > 1 && ((size_t)maxl + 1) * (size_t)B <= CTOOLS_SINGLETON_PRIVATE_ENTRIES;
}

static int singleton_tables_parallel(const ST_int *lev, ST_int N, ST_int maxl, ST_int *cx, int B)
{
    const size_t levels = (size_t)maxl + 1;
    int b;
    {
        ST_int *priv = (ST_int *)calloc(2 * levels * (size_t)B, sizeof(ST_int));
        if (priv) {
            #pragma omp parallel for schedule(static)
            for (b = 0; b < B; b++) {
                ST_int *t = priv + 2 * levels * (size_t)b;
                ST_int i0, i1;
                ctools_hdfe_block_range(N, B, b, &i0, &i1);
                for (ST_int r = i0; r < i1; r++) {
                    t[2 * (size_t)lev[r]]++;
                    t[2 * (size_t)lev[r] + 1] ^= r;
                }
            }
            long long l;
            #pragma omp parallel for schedule(static)
            for (l = 0; l < (long long)levels; l++) {
                ST_int n = 0, x = 0;
                for (int t = 0; t < B; t++) {
                    n += priv[2 * (levels * (size_t)t + (size_t)l)];
                    x ^= priv[2 * (levels * (size_t)t + (size_t)l) + 1];
                }
                cx[2 * (size_t)l] = n;
                cx[2 * (size_t)l + 1] = x;
            }
            free(priv);
            return 1;
        }
    }
    return 0;
}

static void singleton_tables_serial(const ST_int *lev, ST_int N, ST_int *cx)
{
    for (ST_int r = 0; r < N; r++) {
        ST_int *slot = &cx[2 * (size_t)lev[r]];
        slot[0]++;
        slot[1] ^= r;
    }
}

/* Two large tables built at once by two threads beat one after the other
   while they fit in cache together (measured: 2 x 8 MB faster, 2 x 16 MB
   slower than in turn) */
#define CTOOLS_SINGLETON_CONCURRENT_BYTES ((size_t)16 << 20)

/*
    Iteratively detect and remove singletons across multiple FE factors.

    Peels to the fixed point, which is the sample reghdfe's cyclic loop
    reaches whatever the order of removals. Each level keeps the count of its
    undropped rows and the XOR of their row indices (side by side, one cache
    line for both), so a level left with one row names that row directly,
    and dropping a row touches only its G levels: total work is O(N*G)
    however long the singleton chains are. The per-level tables are built in
    parallel row blocks (singleton_tables); a single factor has no chains, so
    its singletons are simply the rows alone in their level, marked in
    parallel row blocks.
*/
ST_int ctools_remove_singletons(
    ST_int **fe_levels,
    ST_int G,
    ST_int N,
    ST_int *mask,
    const ST_double *fweights,
    ST_int verbose
)
{
    ST_int g, i;
    ST_int num_singletons = 0;
    ST_int result = -1;
    ST_int **cx = NULL;  /* cx[g][2*lev] = rows left in lev, cx[g][2*lev+1] = their XOR */
    ST_int *max_levels = NULL, *stack = NULL;
    unsigned char *serial = NULL;  /* tables built serially */
    size_t stack_len = 0, stack_cap = 0;
    const int B = ctools_hdfe_row_blocks(N);
    int b, failed = 0;

    /* Initialize mask to all 1s (keep all) */
    #pragma omp parallel for schedule(static) if (B > 1)
    for (i = 0; i < N; i++) mask[i] = 1;
    if (G <= 0 || N <= 0) return 0;

    max_levels = (ST_int *)calloc((size_t)G, sizeof(ST_int));
    cx = (ST_int **)calloc((size_t)G, sizeof(ST_int *));
    serial = (unsigned char *)calloc((size_t)G, 1);
    if (!max_levels || !cx || !serial) goto cleanup;

    for (g = 0; g < G; g++) {
        const ST_int *lev = fe_levels[g];
        ST_int most = 0;
        int negative = 0;
        #pragma omp parallel for schedule(static) reduction(max : most) reduction(| : negative) if (B > 1)
        for (b = 0; b < B; b++) {
            ST_int i0, i1;
            ctools_hdfe_block_range(N, B, b, &i0, &i1);
            for (ST_int r = i0; r < i1; r++) {
                negative |= lev[r] < 0;
                if (lev[r] > most) most = lev[r];
            }
        }
        if (negative) goto cleanup;  /* levels are 1-based */
        max_levels[g] = most;
        cx[g] = (ST_int *)calloc(2 * ((size_t)most + 1), sizeof(ST_int));
        if (!cx[g]) goto cleanup;
    }

    {
        /* Small tables in parallel row blocks, one factor at a time; the
           large ones serially, two or more at once while they fit in cache
           together */
        size_t serial_bytes = 0;
        int serial_tables = 0;
        for (g = 0; g < G; g++) {
            serial[g] = !(singleton_private_table(max_levels[g], B) &&
                          singleton_tables_parallel(fe_levels[g], N, max_levels[g], cx[g], B));
            if (serial[g]) {
                serial_bytes += 2 * sizeof(ST_int) * ((size_t)max_levels[g] + 1);
                serial_tables++;
            }
        }
        const int together = B > 1 && serial_tables > 1 && serial_bytes <= CTOOLS_SINGLETON_CONCURRENT_BYTES;
        #pragma omp parallel for schedule(dynamic) if (together)
        for (g = 0; g < G; g++) {
            if (serial[g]) singleton_tables_serial(fe_levels[g], N, cx[g]);
        }
        (void)together;  /* only the pragma reads it */
    }

    if (G == 1) {
        const ST_int *lev = fe_levels[0];
        const ST_int *c = cx[0];
        /* A row alone in its level is a singleton (with fweights, of
           weight 1); dropping it empties the level and nothing else */
        #pragma omp parallel for schedule(static) reduction(+ : num_singletons) if (B > 1)
        for (b = 0; b < B; b++) {
            ST_int i0, i1;
            ctools_hdfe_block_range(N, B, b, &i0, &i1);
            for (ST_int r = i0; r < i1; r++) {
                if (c[2 * (size_t)lev[r]] == 1 && (!fweights || fweights[r] == 1.0)) {
                    mask[r] = 0;
                    num_singletons++;
                }
            }
        }
        result = num_singletons;
        goto report;
    }

    /* Seed with the rows that are alone in a level */
    for (g = 0; g < G && !failed; g++) {
        const ST_int *c = cx[g];
        for (ST_int lev = 0; lev <= max_levels[g]; lev++) {
            if (c[2 * (size_t)lev] == 1 &&
                singleton_drop(c[2 * (size_t)lev + 1], mask, fweights, &stack, &stack_len, &stack_cap)) {
                failed = 1;
                break;
            }
        }
    }
    if (failed) goto cleanup;

    /* Removing a row can leave a single row in its other levels. When that
     * row is itself dropped but not yet popped, the level empties later. */
    while (stack_len > 0) {
        ST_int row = stack[--stack_len];
        num_singletons++;
        for (g = 0; g < G; g++) {
            ST_int *slot = &cx[g][2 * (size_t)fe_levels[g][row]];
            slot[0]--;
            slot[1] ^= row;
            if (slot[0] == 1 &&
                singleton_drop(slot[1], mask, fweights, &stack, &stack_len, &stack_cap))
                goto cleanup;
        }
    }
    result = num_singletons;

report:
    if (verbose && num_singletons > 0) {
        char buf[256];
        snprintf(buf, sizeof(buf), "ctools: Dropped %d singletons\n", (int)num_singletons);
        SF_display(buf);
    }

cleanup:
    for (g = 0; cx && g < G; g++) free(cx[g]);
    free(cx);
    free(max_levels);
    free(serial);
    free(stack);
    return result;
}

/* The remap of ctools_remap_cluster_ids() in B row blocks: each id's first
   row, then the ids numbered in the order of their first rows (a block's
   count of first rows gives the next block its starting number). Returns 0,
   or 1 when memory runs out (the serial passes then run). */
static int remap_cluster_ids_blocks(ST_int *ids, ST_int N, ST_int max_id, int B,
                                    ST_int *num_clusters)
{
    ST_int *first = (ST_int *)malloc(((size_t)max_id + 1) * sizeof(ST_int));
    ST_int *next = (ST_int *)malloc(((size_t)max_id + 1) * sizeof(ST_int));
    ST_int *before = (ST_int *)calloc((size_t)B + 1, sizeof(ST_int));
    if (!first || !next || !before) {
        free(first);
        free(next);
        free(before);
        return 1;
    }
    ST_int l;
    #pragma omp parallel for schedule(static) if (max_id > 100000)
    for (l = 0; l <= max_id; l++) first[l] = N;
    int b;
    #pragma omp parallel for schedule(static)
    for (b = 0; b < B; b++) {
        ST_int i0, i1;
        ctools_hdfe_block_range(N, B, b, &i0, &i1);
        for (ST_int i = i0; i < i1; i++) {
            ST_int *slot = &first[ids[i]];
            ST_int cur = CTOOLS_HDFE_LOAD(slot);
            while (i < cur && !CTOOLS_HDFE_CAS(slot, &cur, i)) {
            }
        }
    }
    #pragma omp parallel for schedule(static)
    for (b = 0; b < B; b++) {
        ST_int i0, i1, n = 0;
        ctools_hdfe_block_range(N, B, b, &i0, &i1);
        for (ST_int i = i0; i < i1; i++) n += first[ids[i]] == i;
        before[b + 1] = n;
    }
    for (b = 0; b < B; b++) before[b + 1] += before[b];
    #pragma omp parallel for schedule(static)
    for (b = 0; b < B; b++) {
        ST_int i0, i1, n = before[b];
        ctools_hdfe_block_range(N, B, b, &i0, &i1);
        for (ST_int i = i0; i < i1; i++)
            if (first[ids[i]] == i) next[ids[i]] = ++n;
    }
    *num_clusters = before[B];
    ST_int i;
    #pragma omp parallel for schedule(static)
    for (i = 0; i < N; i++) ids[i] = next[ids[i]];
    free(first);
    free(next);
    free(before);
    return 0;
}

/*
    Remap cluster IDs to contiguous 1-based indices.
*/
ST_int ctools_remap_cluster_ids(
    ST_int *cluster_ids,
    ST_int N,
    ST_int *num_clusters
)
{
    ST_int i;
    const int B = ctools_hdfe_row_blocks(N);

    /* Find max cluster ID and check for invalid (negative) values */
    ST_int max_id = 0;
    int negative = 0;
    #pragma omp parallel for schedule(static) reduction(max : max_id) reduction(| : negative) if (B > 1)
    for (i = 0; i < N; i++) {
        /* Defensive check: negative IDs indicate missing values or corruption */
        negative |= cluster_ids[i] < 0;
        if (cluster_ids[i] > max_id) max_id = cluster_ids[i];
    }
    if (negative) return -1;  /* Error: invalid cluster ID */

    if (B > 1 && max_id < N &&
        remap_cluster_ids_blocks(cluster_ids, N, max_id, B, num_clusters) == 0)
        return 0;

    /* Create remap array */
    ST_int *remap = (ST_int *)calloc(max_id + 1, sizeof(ST_int));
    if (!remap) return -1;

    /* First pass: assign contiguous IDs starting from 1 */
    ST_int next_id = 1;
    for (i = 0; i < N; i++) {
        ST_int old_id = cluster_ids[i];
        if (remap[old_id] == 0) {
            remap[old_id] = next_id++;
        }
    }

    *num_clusters = next_id - 1;

    /* Second pass: remap in place */
    for (i = 0; i < N; i++) {
        cluster_ids[i] = remap[cluster_ids[i]];
    }

    free(remap);
    return 0;
}

/*
    Compare function for string-index pairs (used by qsort in ctools_strings_to_cluster_ids).
*/
typedef struct {
    const char *str;
    ST_int index;
} StringIndexPair;

static int compare_string_index(const void *a, const void *b)
{
    const StringIndexPair *pa = (const StringIndexPair *)a;
    const StringIndexPair *pb = (const StringIndexPair *)b;
    return strcmp(pa->str, pb->str);
}

static int compare_strings(const void *a, const void *b)
{
    return strcmp(*(const char *const *)a, *(const char *const *)b);
}

/* The distinct strings of a block of rows: open addressing on slots, whose
   entries are 1 + the place of a string in str (in order of appearance) */
typedef struct {
    ST_int *slot;
    const char **str;
    ST_int *rank;   /* the string's place among all distinct strings */
    size_t mask;
    ST_int n, cap;
} ctools_string_set;

static void ctools_string_set_free(ctools_string_set *t)
{
    free(t->slot);
    free(t->str);
    free(t->rank);
}

/* Room for one more string: 0, or -1 when memory runs out */
static int ctools_string_set_grow(ctools_string_set *t)
{
    if (t->n < t->cap) return 0;
    const ST_int cap = t->cap ? 2 * t->cap : 1024;
    const char **str = (const char **)malloc((size_t)cap * sizeof(*str));
    ST_int *slot = (ST_int *)calloc(4 * (size_t)cap, sizeof(ST_int));
    if (!str || !slot) {
        free(str);
        free(slot);
        return -1;
    }
    if (t->n) memcpy(str, t->str, (size_t)t->n * sizeof(*str));
    free(t->str);
    free(t->slot);
    t->str = str;
    t->slot = slot;
    t->cap = cap;
    t->mask = 4 * (size_t)cap - 1;
    for (ST_int i = 0; i < t->n; i++) {
        unsigned long long h = 1469598103934665603ULL;
        for (const char *c = str[i]; *c; c++) h = (h ^ (unsigned char)*c) * 1099511628211ULL;
        size_t at = (size_t)(h ^ (h >> 32)) & t->mask;
        while (slot[at]) at = (at + 1) & t->mask;
        slot[at] = i + 1;
    }
    return 0;
}

/* The ids of ctools_strings_to_cluster_ids() without sorting the rows: each
   block of rows finds its distinct strings, those of all blocks are sorted
   and numbered, and the rows take their string's number. Returns 1 if done, 0
   when there are too many distinct strings for that to pay or memory ran out
   (the caller then sorts). */
static int ctools_strings_by_sets(char **strings, ST_int N, ST_int *ids, ST_int *num_groups)
{
    const int B = ctools_hdfe_row_blocks(N);
    const ST_int most = N / (3 * B) + 1024; /* distinct strings of a block */
    ctools_string_set *set = (ctools_string_set *)calloc((size_t)B, sizeof(*set));
    if (!set) return 0;
    int blk, given_up = 0;
    #pragma omp parallel for schedule(static) reduction(| : given_up)
    for (blk = 0; blk < B; blk++) {
        ctools_string_set *t = &set[blk];
        ST_int i0, i1, last = -1;
        ctools_hdfe_block_range(N, B, blk, &i0, &i1);
        for (ST_int i = i0; i < i1; i++) {
            const char *s = strings[i];
            if (s == NULL || s[0] == '\0') {
                ids[i] = -1;
                continue;
            }
            if (last >= 0 && strcmp(t->str[last], s) == 0) {
                ids[i] = last;
                continue;
            }
            if (t->n >= most || ctools_string_set_grow(t)) {
                given_up = 1;
                break;
            }
            unsigned long long h = 1469598103934665603ULL;
            for (const char *c = s; *c; c++) h = (h ^ (unsigned char)*c) * 1099511628211ULL;
            size_t at = (size_t)(h ^ (h >> 32)) & t->mask;
            while (t->slot[at] && strcmp(t->str[t->slot[at] - 1], s) != 0) at = (at + 1) & t->mask;
            if (!t->slot[at]) {
                t->str[t->n++] = s;
                t->slot[at] = t->n;
            }
            ids[i] = last = t->slot[at] - 1;
        }
    }
    size_t total = 0;
    for (blk = 0; blk < B; blk++) total += (size_t)set[blk].n;
    const char **all = given_up ? NULL : (const char **)malloc((total ? total : 1) * sizeof(*all));
    if (all) {
        size_t at = 0;
        ST_int groups = 0;
        for (blk = 0; blk < B; blk++)
            for (ST_int i = 0; i < set[blk].n; i++) all[at++] = set[blk].str[i];
        qsort(all, total, sizeof(*all), compare_strings);
        for (size_t i = 0; i < total; i++)
            if (i == 0 || strcmp(all[groups - 1], all[i]) != 0) all[groups++] = all[i];
        #pragma omp parallel for schedule(static) reduction(| : given_up)
        for (blk = 0; blk < B; blk++) {
            ctools_string_set *t = &set[blk];
            ST_int i0, i1;
            t->rank = (ST_int *)malloc((size_t)(t->n > 0 ? t->n : 1) * sizeof(ST_int));
            if (!t->rank) {
                given_up = 1;
                continue;
            }
            for (ST_int i = 0; i < t->n; i++) {
                const char *const *hit = (const char *const *)bsearch(&t->str[i], all, (size_t)groups,
                                                                      sizeof(*all), compare_strings);
                t->rank[i] = (ST_int)(hit - all);
            }
            ctools_hdfe_block_range(N, B, blk, &i0, &i1);
            for (ST_int i = i0; i < i1; i++)
                if (ids[i] >= 0) ids[i] = t->rank[ids[i]];
        }
        if (!given_up) *num_groups = groups;
    } else {
        given_up = 1;
    }
    free(all);
    for (blk = 0; blk < B; blk++) ctools_string_set_free(&set[blk]);
    free(set);
    return !given_up;
}

/*
    Convert string array to integer cluster IDs: the distinct strings numbered
    from 0 in strcmp() order, missing ones -1.
*/
ST_int ctools_strings_to_cluster_ids(
    char **strings,
    ST_int N,
    ST_int *cluster_ids,
    ST_int *num_groups
)
{
    if (N <= 0 || !strings || !cluster_ids || !num_groups) return -1;
    if (N > 50000 && ctools_strings_by_sets(strings, N, cluster_ids, num_groups)) return 0;

    /* First pass: count non-missing strings and mark missing */
    ST_int n_valid = 0;
    for (ST_int i = 0; i < N; i++) {
        if (strings[i] == NULL || strings[i][0] == '\0') {
            cluster_ids[i] = -1;  /* Missing sentinel */
        } else {
            cluster_ids[i] = 0;  /* Placeholder, will be filled */
            n_valid++;
        }
    }

    if (n_valid == 0) {
        *num_groups = 0;
        return 0;
    }

    /* Build (string, index) pairs for non-missing strings */
    StringIndexPair *pairs = (StringIndexPair *)malloc(n_valid * sizeof(StringIndexPair));
    if (!pairs) return -1;

    ST_int j = 0;
    for (ST_int i = 0; i < N; i++) {
        if (cluster_ids[i] != -1) {
            pairs[j].str = strings[i];
            pairs[j].index = i;
            j++;
        }
    }

    /* Sort by string value */
    qsort(pairs, n_valid, sizeof(StringIndexPair), compare_string_index);

    /* Assign consecutive group IDs (0-based) */
    ST_int current_group = 0;
    cluster_ids[pairs[0].index] = 0;

    for (ST_int i = 1; i < n_valid; i++) {
        if (strcmp(pairs[i].str, pairs[i - 1].str) != 0) {
            current_group++;
        }
        cluster_ids[pairs[i].index] = current_group;
    }

    *num_groups = current_group + 1;
    free(pairs);
    return 0;
}

/* (a, b) packed into one key, with the row it came from */
typedef struct { unsigned long long key; ST_int index; } ctools_pair_key;

static int ctools_compare_pair_key(const void *x, const void *y)
{
    const ctools_pair_key *p = (const ctools_pair_key *)x;
    const ctools_pair_key *q = (const ctools_pair_key *)y;
    if (p->key != q->key) return (p->key > q->key) - (p->key < q->key);
    return (p->index > q->index) - (p->index < q->index);
}

/* Dense 0-based IDs, numbered in order of first appearance, for N rows whose
   keys are in pairs (index = row). Sorts pairs. Returns 0, or -1 on
   allocation failure. */
static ST_int ctools_ids_from_pair_keys(ctools_pair_key *pairs, ST_int N,
                                        ST_int *ids, ST_int *num_groups)
{
    qsort(pairs, (size_t)N, sizeof(*pairs), ctools_compare_pair_key);

    /* Sorted-order group of every row */
    ST_int groups = 0;
    for (ST_int i = 0; i < N; i++) {
        if (i == 0 || pairs[i].key != pairs[i - 1].key) groups++;
        ids[pairs[i].index] = groups - 1;
    }

    /* Renumber in order of first appearance */
    ST_int *first_seen = (ST_int *)malloc((size_t)groups * sizeof(ST_int));
    if (!first_seen) return -1;
    for (ST_int grp = 0; grp < groups; grp++) first_seen[grp] = -1;
    ST_int next = 0;
    for (ST_int i = 0; i < N; i++) {
        if (first_seen[ids[i]] < 0) first_seen[ids[i]] = next++;
        ids[i] = first_seen[ids[i]];
    }
    free(first_seen);
    *num_groups = groups;
    return 0;
}

/* Pair IDs through a dense (a, b) table, when that table is small relative
   to N: sorted != 0 numbers the pairs in ascending (a, b) order, otherwise in
   order of first appearance, exactly as the sort-based route does. Returns 1
   if done, 0 if the table would be too large or cannot be allocated. */
static int ctools_pair_ids_by_table(const ST_int *a, const ST_int *b, ST_int N,
                                    ST_int max_a, ST_int max_b, int sorted,
                                    ST_int *ids, ST_int *num_groups)
{
    const size_t width = (size_t)max_b + 1;
    const size_t cells = ((size_t)max_a + 1) * width;
    if (cells / width != (size_t)max_a + 1 || cells > 8 * (size_t)N + 65536) return 0;
    ST_int *table = (ST_int *)calloc(cells, sizeof(ST_int));
    if (!table) return 0;

    ST_int groups = 0;
    if (sorted) {
        for (ST_int i = 0; i < N; i++) table[(size_t)a[i] * width + (size_t)b[i]] = 1;
        for (size_t c = 0; c < cells; c++) {
            if (table[c]) table[c] = ++groups;
        }
        for (ST_int i = 0; i < N; i++) ids[i] = table[(size_t)a[i] * width + (size_t)b[i]] - 1;
    } else {
        for (ST_int i = 0; i < N; i++) {
            ST_int *cell = &table[(size_t)a[i] * width + (size_t)b[i]];
            if (*cell == 0) *cell = ++groups;
            ids[i] = *cell - 1;
        }
    }
    free(table);
    *num_groups = groups;
    return 1;
}

/* Rows from which the pairs are numbered in parallel, the buckets that the
   first component is counted in and the rows a partition aims for */
#define CTOOLS_PAIR_PARALLEL_ROWS 200000
#define CTOOLS_PAIR_BUCKETS 4096
#define CTOOLS_PAIR_PART_ROWS 32768
#define CTOOLS_PAIR_DIGIT 11

/* Stable sort of n records by key - base (below 2^bits), least significant
   digit first. Returns 0 if its scratch cannot be allocated. */
static int ctools_pair_radix(ctools_pair_key *recs, size_t n, unsigned long long base, int bits)
{
    size_t count[(size_t)1 << CTOOLS_PAIR_DIGIT];
    const unsigned long long mask = ((unsigned long long)1 << CTOOLS_PAIR_DIGIT) - 1;
    int in_order = 1;
    for (size_t r = 1; r < n && in_order; r++) in_order = recs[r - 1].key <= recs[r].key;
    if (in_order) return 1;
    ctools_pair_key *const scratch = (ctools_pair_key *)malloc(n * sizeof(*scratch));
    if (!scratch) return 0;
    ctools_pair_key *src = recs, *tmp = scratch;
    for (int shift = 0; shift < bits; shift += CTOOLS_PAIR_DIGIT) {
        memset(count, 0, sizeof(count));
        for (size_t r = 0; r < n; r++) count[((src[r].key - base) >> shift) & mask]++;
        size_t at = 0;
        int one = 0;
        for (size_t d = 0; d <= mask; d++) {
            const size_t c = count[d];
            one |= c == n;
            count[d] = at;
            at += c;
        }
        if (one) continue; /* every record has this digit */
        for (size_t r = 0; r < n; r++) tmp[count[((src[r].key - base) >> shift) & mask]++] = src[r];
        ctools_pair_key *swap = src;
        src = tmp;
        tmp = swap;
    }
    if (src != recs) memcpy(recs, src, n * sizeof(*recs));
    free(scratch);
    return 1;
}

/* The IDs of ctools_pair_ids() with every step in parallel: the rows are
   dealt to partitions of consecutive values of a, in row order, and each
   partition is sorted by (a, b) on its own. The records of a pair stay in row
   order, so its first record is its first row. Ascending IDs count the pairs
   of the partitions before; IDs by first appearance are the rank of a pair's
   first row among all first rows. Both are the integers of the serial routes,
   for any number of threads. Returns 1 if done, 0 if memory ran out (nothing
   is written then that the serial route does not overwrite). */
static int ctools_pair_ids_parallel(const ST_int *a, const ST_int *b, ST_int N,
                                    ST_int max_a, ST_int max_b, int sorted,
                                    ST_int *ids, ST_int *num_groups)
{
    const int B = ctools_hdfe_row_blocks(N);
    int shift = 0, bits_b = 0;
    while (((long long)max_a >> shift) >= CTOOLS_PAIR_BUCKETS) shift++;
    while (((long long)max_b >> bits_b) > 0) bits_b++;
    const int buckets = (int)(max_a >> shift) + 1;

    ctools_pair_key *recs = (ctools_pair_key *)malloc((size_t)N * sizeof(*recs));
    size_t *count = (size_t *)calloc((size_t)B * (size_t)buckets, sizeof(size_t));
    ST_int *first = (ST_int *)malloc(((size_t)buckets + 1) * sizeof(ST_int)); /* bucket of a partition */
    size_t *start = (size_t *)malloc(((size_t)buckets + 1) * sizeof(size_t));
    ST_int *before = (ST_int *)calloc((size_t)buckets + 1, sizeof(ST_int));
    ST_int *rank = sorted ? NULL : (ST_int *)malloc((size_t)N * sizeof(ST_int));
    ST_int *block_first = (ST_int *)calloc((size_t)B + 1, sizeof(ST_int));
    int ok = recs && count && first && start && before && block_first && (sorted || rank);
    if (ok) {
        int blk;
        #pragma omp parallel for schedule(static)
        for (blk = 0; blk < B; blk++) {
            ST_int i0, i1;
            size_t *c = count + (size_t)blk * (size_t)buckets;
            ctools_hdfe_block_range(N, B, blk, &i0, &i1);
            for (ST_int i = i0; i < i1; i++) c[a[i] >> shift]++;
        }
        /* partitions: consecutive buckets with about CTOOLS_PAIR_PART_ROWS
           rows; count becomes where each row block writes in each bucket */
        int parts = 0;
        size_t at = 0, part_at = 0;
        for (int k = 0; k < buckets; k++) {
            if (k == 0 || at - part_at >= CTOOLS_PAIR_PART_ROWS) {
                first[parts] = k;
                start[parts++] = part_at = at;
            }
            for (blk = 0; blk < B; blk++) {
                size_t *c = &count[(size_t)blk * (size_t)buckets + (size_t)k];
                const size_t n = *c;
                *c = at;
                at += n;
            }
        }
        first[parts] = buckets;
        start[parts] = at;
        #pragma omp parallel for schedule(static)
        for (blk = 0; blk < B; blk++) {
            ST_int i0, i1;
            size_t *c = count + (size_t)blk * (size_t)buckets;
            ctools_hdfe_block_range(N, B, blk, &i0, &i1);
            for (ST_int i = i0; i < i1; i++) {
                ctools_pair_key *r = &recs[c[a[i] >> shift]++];
                r->key = ((unsigned long long)(unsigned int)a[i] << bits_b) | (unsigned int)b[i];
                r->index = i;
            }
        }

        int part;
        #pragma omp parallel for schedule(dynamic, 1) reduction(& : ok)
        for (part = 0; part < parts; part++) {
            const size_t n = start[part + 1] - start[part];
            const unsigned long long base =
                ((unsigned long long)first[part] << shift) << bits_b;
            const unsigned long long span =
                (((unsigned long long)first[part + 1] << shift) - ((unsigned long long)first[part] << shift));
            int bits = bits_b;
            while ((span - 1) >> (bits - bits_b)) bits++;
            const ctools_pair_key *s = recs + start[part];
            if (!ctools_pair_radix(recs + start[part], n, base, bits)) {
                ok = 0;
                continue;
            }
            ST_int groups = 0, head = 0;
            for (size_t r = 0; r < n; r++) {
                if (r == 0 || s[r].key != s[r - 1].key) {
                    groups++;
                    head = s[r].index;
                }
                if (!sorted) ids[s[r].index] = head;
            }
            before[part + 1] = groups;
        }
        for (part = 0; part < parts; part++) before[part + 1] += before[part];
        *num_groups = ok ? before[parts] : 0;

        if (!ok) {
            /* the caller's serial route writes every ID */
        } else if (sorted) {
            #pragma omp parallel for schedule(dynamic, 1)
            for (part = 0; part < parts; part++) {
                const size_t n = start[part + 1] - start[part];
                const ctools_pair_key *s = recs + start[part];
                ST_int id = before[part] - 1;
                for (size_t r = 0; r < n; r++) {
                    if (r == 0 || s[r].key != s[r - 1].key) id++;
                    ids[s[r].index] = id;
                }
            }
        } else {
            /* ids[i] is the first row of i's pair: rows that are their own
               first row are numbered along the rows */
            #pragma omp parallel for schedule(static)
            for (blk = 0; blk < B; blk++) {
                ST_int i0, i1, n = 0;
                ctools_hdfe_block_range(N, B, blk, &i0, &i1);
                for (ST_int i = i0; i < i1; i++) n += ids[i] == i;
                block_first[blk + 1] = n;
            }
            for (blk = 0; blk < B; blk++) block_first[blk + 1] += block_first[blk];
            #pragma omp parallel for schedule(static)
            for (blk = 0; blk < B; blk++) {
                ST_int i0, i1, n = block_first[blk];
                ctools_hdfe_block_range(N, B, blk, &i0, &i1);
                for (ST_int i = i0; i < i1; i++)
                    if (ids[i] == i) rank[i] = n++;
            }
            ST_int i;
            #pragma omp parallel for schedule(static)
            for (i = 0; i < N; i++) ids[i] = rank[ids[i]];
        }
    }
    free(recs);
    free(count);
    free(first);
    free(start);
    free(before);
    free(rank);
    free(block_first);
    return ok;
}

static ST_int ctools_pair_ids(const ST_int *a, const ST_int *b, ST_int N, int sorted,
                              ST_int *ids, ST_int *num_groups)
{
    if (N < 0 || !a || !b || !ids || !num_groups) return -1;
    *num_groups = 0;
    if (N == 0) return 0;

    ST_int max_a = 0, max_b = 0, low = 0;
    ST_int row;
    #pragma omp parallel for schedule(static) reduction(max : max_a, max_b) reduction(min : low) if (N > CTOOLS_PAIR_PARALLEL_ROWS)
    for (row = 0; row < N; row++) {
        const ST_int least = a[row] < b[row] ? a[row] : b[row];
        if (least < low) low = least;
        if (a[row] > max_a) max_a = a[row];
        if (b[row] > max_b) max_b = b[row];
    }
    if (low < 0) return -1;
    /* A table of no more cells than rows is the fastest route of all */
    const int small_table = ((long long)max_a + 1) * ((long long)max_b + 1) <= (long long)N;
    if (!small_table && N > CTOOLS_PAIR_PARALLEL_ROWS && ctools_hdfe_row_blocks(N) > 1 &&
        ctools_pair_ids_parallel(a, b, N, max_a, max_b, sorted, ids, num_groups))
        return 0;
    if (ctools_pair_ids_by_table(a, b, N, max_a, max_b, sorted, ids, num_groups)) return 0;

    ctools_pair_key *pairs = (ctools_pair_key *)malloc((size_t)N * sizeof(*pairs));
    if (!pairs) return -1;
    for (ST_int i = 0; i < N; i++) {
        pairs[i].key = ((unsigned long long)(unsigned int)a[i] << 32) | (unsigned int)b[i];
        pairs[i].index = i;
    }
    ST_int result = 0;
    if (sorted) {
        qsort(pairs, (size_t)N, sizeof(*pairs), ctools_compare_pair_key);
        ST_int groups = 0;
        for (ST_int i = 0; i < N; i++) {
            if (i == 0 || pairs[i].key != pairs[i - 1].key) groups++;
            ids[pairs[i].index] = groups - 1;
        }
        *num_groups = groups;
    } else {
        result = ctools_ids_from_pair_keys(pairs, N, ids, num_groups);
    }
    free(pairs);
    return result;
}

/*
    Group IDs of the pairs (a[i], b[i]), numbered in order of first appearance.
*/
ST_int ctools_intersect_cluster_ids(const ST_int *a, const ST_int *b, ST_int N,
                                    ST_int *ids, ST_int *num_groups)
{
    return ctools_pair_ids(a, b, N, 0, ids, num_groups);
}

/*
    Group IDs of the pairs (a[i], b[i]), numbered in ascending (a, b) order.
*/
ST_int ctools_intersect_cluster_ids_sorted(const ST_int *a, const ST_int *b, ST_int N,
                                           ST_int *ids, ST_int *num_groups)
{
    return ctools_pair_ids(a, b, N, 1, ids, num_groups);
}

/* Dense IDs of integer codes; sorted != 0 numbers them in ascending code
   order, otherwise in order of first appearance. A presence table over
   [min, max] is used while it is small relative to N, a sort otherwise;
   both give the same IDs. */
static ST_int ctools_code_ids(const ST_int *codes, ST_int N, int sorted,
                              ST_int *ids, ST_int *num_groups)
{
    if (N < 0 || !codes || !ids || !num_groups) return -1;
    *num_groups = 0;
    if (N == 0) return 0;

    ST_int lo = codes[0], hi = codes[0];
    for (ST_int i = 1; i < N; i++) {
        if (codes[i] < lo) lo = codes[i];
        if (codes[i] > hi) hi = codes[i];
    }
    const unsigned long long span = (unsigned long long)((long long)hi - (long long)lo) + 1ULL;
    if (span <= 8ULL * (unsigned long long)N + 65536ULL) {
        ST_int *table = (ST_int *)calloc((size_t)span, sizeof(ST_int));
        if (table) {
            ST_int groups = 0;
            if (sorted) {
                for (ST_int i = 0; i < N; i++) table[(size_t)((long long)codes[i] - lo)] = 1;
                for (size_t c = 0; c < (size_t)span; c++) {
                    if (table[c]) table[c] = ++groups;
                }
                for (ST_int i = 0; i < N; i++) ids[i] = table[(size_t)((long long)codes[i] - lo)] - 1;
            } else {
                for (ST_int i = 0; i < N; i++) {
                    ST_int *cell = &table[(size_t)((long long)codes[i] - lo)];
                    if (*cell == 0) *cell = ++groups;
                    ids[i] = *cell - 1;
                }
            }
            free(table);
            *num_groups = groups;
            return 0;
        }
    }

    ctools_pair_key *pairs = (ctools_pair_key *)malloc((size_t)N * sizeof(*pairs));
    if (!pairs) return -1;
    for (ST_int i = 0; i < N; i++) {
        /* offset by the minimum so that keys order like the signed codes */
        pairs[i].key = (unsigned long long)((long long)codes[i] - (long long)lo);
        pairs[i].index = i;
    }
    ST_int result = 0;
    if (sorted) {
        qsort(pairs, (size_t)N, sizeof(*pairs), ctools_compare_pair_key);
        ST_int groups = 0;
        for (ST_int i = 0; i < N; i++) {
            if (i == 0 || pairs[i].key != pairs[i - 1].key) groups++;
            ids[pairs[i].index] = groups - 1;
        }
        *num_groups = groups;
    } else {
        result = ctools_ids_from_pair_keys(pairs, N, ids, num_groups);
    }
    free(pairs);
    return result;
}

/*
    Group IDs of integer codes, numbered in order of first appearance.
*/
ST_int ctools_dense_cluster_ids(const ST_int *codes, ST_int N, ST_int *ids, ST_int *num_groups)
{
    return ctools_code_ids(codes, N, 0, ids, num_groups);
}

/*
    Group IDs of integer codes, numbered in ascending code order.
*/
ST_int ctools_dense_cluster_ids_sorted(const ST_int *codes, ST_int N, ST_int *ids, ST_int *num_groups)
{
    return ctools_code_ids(codes, N, 1, ids, num_groups);
}

/* ========================================================================
 * Build sorted permutation for cache-friendly FE projection
 * ======================================================================== */

/* ========================================================================
 * Union-Find implementation for connected components
 * ======================================================================== */

ctools_UnionFind *ctools_uf_create(ST_int size)
{
    ctools_UnionFind *uf = (ctools_UnionFind *)malloc(sizeof(ctools_UnionFind));
    if (!uf) return NULL;

    uf->parent = (ST_int *)malloc(size * sizeof(ST_int));
    uf->rank = (ST_int *)calloc(size, sizeof(ST_int));
    uf->size = size;

    if (!uf->parent || !uf->rank) {
        if (uf->parent) free(uf->parent);
        if (uf->rank) free(uf->rank);
        free(uf);
        return NULL;
    }

    for (ST_int i = 0; i < size; i++) {
        uf->parent[i] = i;
    }

    return uf;
}

void ctools_uf_destroy(ctools_UnionFind *uf)
{
    if (uf) {
        if (uf->parent) free(uf->parent);
        if (uf->rank) free(uf->rank);
        free(uf);
    }
}

ST_int ctools_uf_find(ctools_UnionFind *uf, ST_int x)
{
    if (uf->parent[x] != x) {
        uf->parent[x] = ctools_uf_find(uf, uf->parent[x]);
    }
    return uf->parent[x];
}

void ctools_uf_union(ctools_UnionFind *uf, ST_int x, ST_int y)
{
    ST_int root_x = ctools_uf_find(uf, x);
    ST_int root_y = ctools_uf_find(uf, y);

    if (root_x == root_y) return;

    if (uf->rank[root_x] < uf->rank[root_y]) {
        uf->parent[root_x] = root_y;
    } else if (uf->rank[root_x] > uf->rank[root_y]) {
        uf->parent[root_y] = root_x;
    } else {
        uf->parent[root_y] = root_x;
        uf->rank[root_x]++;
    }
}

/*
    Concurrent union-find for the component counts. A parent link always
    points to a smaller node, so every tree's root is its smallest node and
    no union can form a cycle. Roots are linked with compare-and-swap; the
    other links only ever move to an ancestor, so the racing path-splitting
    stores are harmless. Each edge is processed once in any order, and the
    components do not depend on that order or on the number of threads.
*/
static inline ST_int cc_find(ST_int *parent, ST_int x)
{
    ST_int cur = CTOOLS_HDFE_LOAD(&parent[x]);
    if (cur != x) {
        ST_int prev = x, next;
        while (cur > (next = CTOOLS_HDFE_LOAD(&parent[cur]))) {
            CTOOLS_HDFE_STORE(&parent[prev], next);
            prev = cur;
            cur = next;
        }
    }
    return cur;
}

/* 1 when a and b already have the same parent, which they then share a tree
 * with for good (links only join trees and move to ancestors): most rows of a
 * connected graph, and two loads instead of the two finds */
static inline int cc_same_parent(const ST_int *parent, ST_int a, ST_int b)
{
    return CTOOLS_HDFE_LOAD(&parent[a]) == CTOOLS_HDFE_LOAD(&parent[b]);
}

/* Links the trees of a and b; returns 1 when they were two */
static inline int cc_unite(ST_int *parent, ST_int a, ST_int b)
{
    ST_int ra = cc_find(parent, a), rb = cc_find(parent, b);
    while (ra != rb) {
        if (ra < rb) {
            ST_int t = ra;
            ra = rb;
            rb = t;
        }
        /* link the larger root below the smaller one, unless another
           thread linked it first */
        ST_int seen = ra;
        if (CTOOLS_HDFE_CAS(&parent[ra], &seen, rb)) return 1;
        ra = cc_find(parent, seen);
        rb = cc_find(parent, rb);
    }
    return 0;
}

/* Rows between the checks for one component: the power of two at or above
 * the number of nodes, from 256 to 8192 (a graph of few levels is joined
 * within a few hundred rows; the check reads one count per block) */
static ST_int cc_check_every(ST_int nodes)
{
    ST_int every = 256;
    while (every < 8192 && every < nodes) every *= 2;
    return every;
}

ST_int ctools_count_connected_components(
    const ST_int *fe1_levels,
    const ST_int *fe2_levels,
    ST_int N,
    ST_int num_levels1,
    ST_int num_levels2
)
{
    if (num_levels1 < 0 || num_levels2 < 0) return -1;
    const long long total_nodes = (long long)num_levels1 + num_levels2;
    if (total_nodes > 0x7fffffffLL) return -1;
    /* FE1 levels are nodes 0..L1-1, FE2 levels nodes L1..L1+L2-1 */
    ST_int *parent = (ST_int *)malloc((size_t)(total_nodes > 0 ? total_nodes : 1) * sizeof(ST_int));
    if (!parent) return -1;

    const int B = ctools_hdfe_row_blocks(N);
    const ST_int nodes = (ST_int)total_nodes;
    ST_int x;
    int b;
    #pragma omp parallel for schedule(static) if (B > 1)
    for (x = 0; x < nodes; x++) parent[x] = x;

    /* Every link joins two components, so nodes - 1 links leave one, and
       the rows not yet read cannot change that: two effects of few levels
       are joined within the first rows of a block. Each block counts its
       links (the counts a cache line apart) and adds them all up every so
       many rows (cc_check_every). Without the counts every row is read. */
    ST_int *links = (ST_int *)calloc((size_t)B * 16, sizeof(ST_int));
    int joined = 0;
    const ST_int check = cc_check_every(nodes) - 1;
    #pragma omp parallel for schedule(static) if (B > 1)
    for (b = 0; b < B; b++) {
        ST_int i0, i1, mine = 0;
        ctools_hdfe_block_range(N, B, b, &i0, &i1);
        for (ST_int i = i0; i < i1; i++) {
            if (links && ((i - i0) & check) == check) {
                long long all = 0;
                CTOOLS_HDFE_STORE(&links[(size_t)b * 16], mine);
                if (CTOOLS_HDFE_LOAD(&joined)) break;
                for (int t = 0; t < B; t++) all += CTOOLS_HDFE_LOAD(&links[(size_t)t * 16]);
                if (all >= (long long)nodes - 1) {
                    CTOOLS_HDFE_STORE(&joined, 1);
                    break;
                }
            }
            const ST_int u = fe1_levels[i] - 1, v = num_levels1 + fe2_levels[i] - 1;
            if (!cc_same_parent(parent, u, v)) mine += cc_unite(parent, u, v);
        }
    }
    free(links);

    /* The components holding an FE1 level, as before: each has its
       smallest node, an FE1 level, as its root */
    ST_int num_components = 0;
    if (joined) {
        num_components = 1;
    } else {
        #pragma omp parallel for schedule(static) reduction(+ : num_components) if (B > 1)
        for (x = 0; x < num_levels1; x++) num_components += parent[x] == x;
    }

    free(parent);
    return num_components;
}

/*
    ctools_count_connected_components() of (a, b) and of (a, c) in one pass,
    reading a once: the same union-find on two forests. Returns 0, or -1 on
    memory allocation error.
*/
static int cc_count_two(const ST_int *a, const ST_int *b, const ST_int *c, ST_int N, ST_int La,
                        ST_int Lb, ST_int Lc, ST_int *count_ab, ST_int *count_ac)
{
    const long long nodes1 = (long long)La + Lb, nodes2 = (long long)La + Lc;
    if (La < 0 || Lb < 0 || Lc < 0 || nodes1 > 0x7fffffffLL || nodes2 > 0x7fffffffLL) return -1;
    ST_int *p1 = (ST_int *)malloc((size_t)(nodes1 > 0 ? nodes1 : 1) * sizeof(ST_int));
    ST_int *p2 = (ST_int *)malloc((size_t)(nodes2 > 0 ? nodes2 : 1) * sizeof(ST_int));
    const int B = ctools_hdfe_row_blocks(N);
    ST_int *links = (ST_int *)calloc((size_t)B * 16, sizeof(ST_int));
    if (!p1 || !p2) {
        free(p1);
        free(p2);
        free(links);
        return -1;
    }
    ST_int x;
    #pragma omp parallel for schedule(static) if (B > 1)
    for (x = 0; x < (ST_int)nodes1; x++) p1[x] = x;
    #pragma omp parallel for schedule(static) if (B > 1)
    for (x = 0; x < (ST_int)nodes2; x++) p2[x] = x;
    int joined1 = 0, joined2 = 0, blk;
    const ST_int check = cc_check_every((ST_int)(nodes1 > nodes2 ? nodes1 : nodes2)) - 1;
    #pragma omp parallel for schedule(static) if (B > 1)
    for (blk = 0; blk < B; blk++) {
        ST_int i0, i1, mine1 = 0, mine2 = 0, done1 = 0, done2 = 0;
        ctools_hdfe_block_range(N, B, blk, &i0, &i1);
        for (ST_int i = i0; i < i1; i++) {
            if (links && ((i - i0) & check) == check) {
                long long all1 = 0, all2 = 0;
                CTOOLS_HDFE_STORE(&links[(size_t)blk * 16], mine1);
                CTOOLS_HDFE_STORE(&links[(size_t)blk * 16 + 1], mine2);
                for (int t = 0; t < B; t++) {
                    all1 += CTOOLS_HDFE_LOAD(&links[(size_t)t * 16]);
                    all2 += CTOOLS_HDFE_LOAD(&links[(size_t)t * 16 + 1]);
                }
                if (all1 >= nodes1 - 1) CTOOLS_HDFE_STORE(&joined1, 1);
                if (all2 >= nodes2 - 1) CTOOLS_HDFE_STORE(&joined2, 1);
                done1 = CTOOLS_HDFE_LOAD(&joined1);
                done2 = CTOOLS_HDFE_LOAD(&joined2);
                if (done1 && done2) break;
            }
            const ST_int u = a[i] - 1;
            if (!done1) {
                const ST_int v = La + b[i] - 1;
                if (!cc_same_parent(p1, u, v)) mine1 += cc_unite(p1, u, v);
            }
            if (!done2) {
                const ST_int v = La + c[i] - 1;
                if (!cc_same_parent(p2, u, v)) mine2 += cc_unite(p2, u, v);
            }
        }
    }
    ST_int n1 = 0, n2 = 0;
    if (joined1) n1 = 1;
    else {
        #pragma omp parallel for schedule(static) reduction(+ : n1) if (B > 1)
        for (x = 0; x < La; x++) n1 += p1[x] == x;
    }
    if (joined2) n2 = 1;
    else {
        #pragma omp parallel for schedule(static) reduction(+ : n2) if (B > 1)
        for (x = 0; x < La; x++) n2 += p2[x] == x;
    }
    free(links);
    free(p1);
    free(p2);
    *count_ab = n1;
    *count_ac = n2;
    return 0;
}

/*
    Component of every level of the first effect in the graph of the two
    effects' levels (ctools_hdfe_utils.h): root[l] is the smallest level of
    the first effect in l's component. The same union-find as the count
    above, over every row.
*/
ST_int ctools_connected_component_roots(
    const ST_int *fe1_levels,
    const ST_int *fe2_levels,
    ST_int N,
    ST_int num_levels1,
    ST_int num_levels2,
    ST_int *root)
{
    if (num_levels1 < 0 || num_levels2 < 0) return -1;
    const long long total_nodes = (long long)num_levels1 + num_levels2;
    if (total_nodes > 0x7fffffffLL) return -1;
    ST_int *parent = (ST_int *)malloc((size_t)(total_nodes > 0 ? total_nodes : 1) * sizeof(ST_int));
    if (!parent) return -1;
    const int B = ctools_hdfe_row_blocks(N);
    const ST_int nodes = (ST_int)total_nodes;
    ST_int x;
    int b;
    #pragma omp parallel for schedule(static) if (B > 1)
    for (x = 0; x < nodes; x++) parent[x] = x;
    #pragma omp parallel for schedule(static) if (B > 1)
    for (b = 0; b < B; b++) {
        ST_int i0, i1;
        ctools_hdfe_block_range(N, B, b, &i0, &i1);
        for (ST_int i = i0; i < i1; i++) {
            const ST_int u = fe1_levels[i] - 1, v = num_levels1 + fe2_levels[i] - 1;
            if (!cc_same_parent(parent, u, v)) (void)cc_unite(parent, u, v);
        }
    }
    /* every tree's root is its smallest node, an FE1 level */
    #pragma omp parallel for schedule(static) if (B > 1)
    for (x = 0; x < num_levels1; x++) root[x] = cc_find(parent, x);
    free(parent);
    return 0;
}

/*
    Check if a fixed effect is nested within a cluster variable.
*/
ST_int ctools_fe_nested_in_cluster(
    const ST_int *fe_levels,
    ST_int num_fe_levels,
    const ST_int *cluster_ids,
    ST_int N)
{
    ST_int *fe_to_cluster = (ST_int *)malloc((size_t)(num_fe_levels > 0 ? num_fe_levels : 1) * sizeof(ST_int));
    if (!fe_to_cluster) return -1;

    const int B = ctools_hdfe_row_blocks(N);
    ST_int is_nested = 1;
    if (B == 1) {
        for (ST_int i = 0; i < num_fe_levels; i++)
            fe_to_cluster[i] = -1;

        for (ST_int i = 0; i < N && is_nested; i++) {
            ST_int fe_level = fe_levels[i] - 1;  /* Convert 1-based to 0-based */
            ST_int clust_id = cluster_ids[i];
            if (fe_to_cluster[fe_level] == -1) {
                fe_to_cluster[fe_level] = clust_id;
            } else if (fe_to_cluster[fe_level] != clust_id) {
                is_nested = 0;
            }
        }
    } else {
        /* Each level takes the cluster of whichever of its rows claims it
           first; any other cluster among its rows ends the check (blocks
           look at the flag every 4096 rows) */
        ST_int i;
        int b;
        #pragma omp parallel for schedule(static)
        for (i = 0; i < num_fe_levels; i++) fe_to_cluster[i] = -1;
        int differs = 0;
        #pragma omp parallel for schedule(static)
        for (b = 0; b < B; b++) {
            ST_int i0, i1;
            ctools_hdfe_block_range(N, B, b, &i0, &i1);
            for (ST_int r = i0; r < i1; r++) {
                if (((r - i0) & 4095) == 0 && CTOOLS_HDFE_LOAD(&differs)) break;
                ST_int *slot = &fe_to_cluster[fe_levels[r] - 1];
                ST_int clust_id = cluster_ids[r];
                ST_int cur = CTOOLS_HDFE_LOAD(slot);
                if (cur == clust_id) continue;
                if (cur == -1 && CTOOLS_HDFE_CAS(slot, &cur, clust_id)) continue;
                if (cur != clust_id) {
                    CTOOLS_HDFE_STORE(&differs, 1);
                    break;
                }
            }
        }
        is_nested = !differs;
    }

    free(fe_to_cluster);
    return is_nested;
}

/*
    Compute degrees of freedom absorbed by fixed effects and mobility groups.
*/
ST_int ctools_compute_hdfe_dof(
    const FE_Factor *factors,
    ST_int G,
    ST_int N,
    ST_int dof_adjust_type,
    ST_int *df_a,
    ST_int *mobility_groups)
{
    ST_int dfa = 0;
    ST_int mg = 0;

    for (ST_int g = 0; g < G; g++)
        dfa += factors[g].num_levels;

    if (dof_adjust_type == 1) {
        /* none: no mobility calculation; one coefficient is still redundant
           once two effects are absorbed */
        mg = 1;
        if (G >= 2) dfa -= 1;
    } else if (G >= 2) {
        mg = ctools_count_connected_components(
            factors[0].levels, factors[1].levels,
            N, factors[0].num_levels, factors[1].num_levels);

        if (mg < 0) mg = 1;  /* Fallback on error */
        dfa -= mg;

        if (G > 2 && (dof_adjust_type == 0 || dof_adjust_type == 3)) {
            ST_int extra = G - 2;
            dfa -= extra;
            mg += extra;
        }
    }

    *df_a = dfa;
    *mobility_groups = mg;
    return 0;
}

/* An exact certificate of connectivity for pairs (0,g). In the first
 * eighth of the sample choose one row per observed level of effect 0.
 * Join the other rows of that level to it separately within each g.
 * If every g is connected, every level of 0 is necessarily attached to
 * that component in the full sample (the factors have contiguous,
 * populated IDs). Otherwise run the usual component counts. */
static int cc_large_first(const FE_Factor *f, ST_int G, ST_int N)
{
    const ST_int L = f[0].num_levels;
    if (G < 3 || G > 5 || N < 1000000 || L < 100000 || L > N / 4 ||
        f[0].max_level != L || !f[0].levels) return 0;
    ST_int offset[5], m = 0;
    for (ST_int g = 1; g < G; ++g) {
        if (f[g].num_levels <= 0 || f[g].num_levels > L / 8 || f[g].max_level != f[g].num_levels || !f[g].levels)
            return 0;
        offset[g] = m;
        m += f[g].num_levels;
    }
    if (m > N / 100) return 0;
    ST_int *row = (ST_int *)malloc((size_t)L * sizeof(*row));
    ST_int *parent = (ST_int *)malloc((size_t)m * sizeof(*parent));
    if (!row || !parent) {
        free(row);
        free(parent);
        return 0;
    }
    const ST_int sample = N / 8;
    const ST_int *a = f[0].levels;
    ST_int links = 0;
    #pragma omp parallel for schedule(static)
    for (ST_int i = 0; i < sample; ++i)
        CTOOLS_HDFE_STORE(&row[a[i] - 1], i);
    #pragma omp parallel for schedule(static)
    for (ST_int j = 0; j < m; ++j) parent[j] = j;
    #pragma omp parallel for schedule(static) reduction(+ : links)
    for (ST_int i = 0; i < sample; ++i) {
        const ST_int r = row[a[i] - 1];
        if (r == i) continue;
        for (ST_int g = 1; g < G; ++g) {
            const ST_int *v = f[g].levels;
            const ST_int u = offset[g] + v[i] - 1, w = offset[g] + v[r] - 1;
            if (!cc_same_parent(parent, u, w)) links += cc_unite(parent, u, w);
        }
    }
    free(row);
    free(parent);
    return links == m - (G - 1);
}

/* A certificate of connectivity for populated, contiguous levels. Contract
 * each level of the larger effect onto its first observed neighbour. Each
 * later neighbour supplies an actual path of length two. Once all levels of
 * the smaller effect are connected, every level of the other effect must
 * attach to that component, even those outside the rows visited here.
 * Return the number of components so far (zero on allocation failure)
 * and retain the forest only when more rows need to be checked. */
static ST_int cc_pair_probe(const FE_Factor *units, const FE_Factor *groups, ST_int N,
                            ST_int **pending)
{
    const ST_int L = units->num_levels, R = groups->num_levels;
    if (R == 1) return 1;
    ST_int *row = calloc((size_t)L + R, sizeof(*row));
    if (!row) return 0;
    ST_int *parent = row + L;
    for (ST_int j = 0; j < R; j++) parent[j] = j;
    ST_int left = R - 1;
    /* A panel may list the same units in the same order in successive
     * periods. Try pairs of rows one period apart across the sample, then
     * the prefix. In period order allow one full period before looking
     * for repeats. Otherwise repeated units usually occur much earlier.
     * Only the R groups need to connect before the probe can stop. */
    const ST_int stride = units->levels[0] == units->levels[L] ? L : 1;
    const ST_int budget = (stride == L ? L : L / 2) + 12 * R;
    const ST_int stop = budget < N / 8 ? budget : N / 8;
    for (ST_int i = 0; i < 514 + stop && left; i++) {
        const ST_int r = i < 514 ? (ST_int)((long long)(i / 2) * (N - stride) / 257) +
                                  (i % 2) * stride : i - 514;
        ST_int *prev = row + (units->levels[r] - 1);
        const ST_int now = groups->levels[r];
        if (!*prev) {
            *prev = now;
            continue;
        }
        if (*prev == now) continue;
        const ST_int u = cc_find(parent, *prev - 1);
        const ST_int v = cc_find(parent, now - 1);
        if (u != v) {
            if (u < v) parent[v] = u;
            else parent[u] = v;
            left--;
        }
    }
    if (left) *pending = row;
    else free(row);
    return left + 1;
}

/* A failed probe can still have joined most of the groups. Finish that
 * forest over all rows. For units the probe missed, one worker installs
 * a representative and the others link their groups to it. Replaying a
 * sampled edge is harmless: only successful joins reduce the count. */
static ST_int cc_pair_finish(const FE_Factor *units, const FE_Factor *groups, ST_int N,
                             ST_int *row, ST_int components)
{
    ST_int *parent = row + units->num_levels;
    ST_int joins = 0;
    #pragma omp parallel for schedule(static) reduction(+ : joins)
    for (ST_int i = 0; i < N; ++i) {
        ST_int *slot = &row[units->levels[i] - 1];
        ST_int prev = CTOOLS_HDFE_LOAD(slot);
        const ST_int now = groups->levels[i];
        if (!prev && CTOOLS_HDFE_CAS(slot, &prev, now)) continue;
        if (!cc_same_parent(parent, prev - 1, now - 1))
            joins += cc_unite(parent, prev - 1, now - 1);
    }
    free(row);
    return components - joins;
}

/*
    Redundant intercept coefficients of each absorbed effect (reghdfe's rule).
*/
ST_int ctools_hdfe_redundant_intercepts(
    const FE_Factor *factors,
    ST_int G,
    ST_int N,
    const ST_int *nested,
    ST_int flags,
    ST_int *redundant)
{
    ST_int any_nested = 0, first = -1, pairs = 0;

    for (ST_int g = 0; g < G; g++)
        if (nested && nested[g]) any_nested = 1;

    ST_int known[10][10] = {{0}};
    if (G >= 2 && G <= 10 && flags == CTOOLS_DOF_PAIRWISE && N >= 100000) {
        ST_int a[45], b[45], count = 0;
        for (ST_int g = 0; g < G; g++) {
            if (nested && nested[g]) continue;
            for (ST_int h = 0; h < g; h++) {
                if (nested && nested[h]) continue;
                const ST_int x = factors[h].num_levels, y = factors[g].num_levels;
                if (x < 1 || y < 1 || x > N / 4 || y > N / 4 ||
                    x > 65536 || y > 65536 || (x > N / 64 && y > N / 64) ||
                    !factors[g].levels || !factors[h].levels) continue;
                a[count] = x >= y ? h : g;
                b[count++] = x >= y ? g : h;
            }
        }
        /* Probe pairs in parallel, then split the remaining scans by row.
         * Each pair has a private forest during the probe. */
        ST_int *pending[45] = {0}, components[45];
        #pragma omp parallel for schedule(dynamic, 1) if (count > 1)
        for (ST_int p = 0; p < count; p++)
            components[p] = cc_pair_probe(&factors[a[p]], &factors[b[p]], N, &pending[p]);
        for (ST_int p = 0; p < count; p++) {
            const ST_int u = a[p], v = b[p];
            if (pending[p])
                components[p] = cc_pair_finish(&factors[u], &factors[v], N, pending[p],
                                               components[p]);
            known[u][v] = known[v][u] = components[p];
        }
    }

    /* Every pair is examined and the first three effects are not nested:
     * the pairs (0, 1) and (0, 2) are counted together */
    ST_int two[2] = {-1, -1};
    const int certified = G >= 3 && !any_nested && flags == CTOOLS_DOF_PAIRWISE &&
                          cc_large_first(factors, G, N);
    if (!certified && !known[1][0] && !known[2][0] && G >= 3 &&
        (flags & CTOOLS_DOF_PAIRWISE) && !(flags & CTOOLS_DOF_FIRSTPAIR) &&
        !(nested && (nested[0] || nested[1] || nested[2])) &&
        cc_count_two(factors[0].levels, factors[1].levels, factors[2].levels, N,
                     factors[0].num_levels, factors[1].num_levels, factors[2].num_levels,
                     &two[0], &two[1]) != 0)
        return -1;

    for (ST_int g = 0; g < G; g++) {
        if (nested && nested[g]) {
            redundant[g] = factors[g].num_levels;
            continue;
        }
        redundant[g] = (first >= 0 || any_nested) ? 1 : 0;
        if (first < 0) first = g;
        if (!(flags & (CTOOLS_DOF_PAIRWISE | CTOOLS_DOF_FIRSTPAIR))) continue;

        for (ST_int h = 0; h < g; h++) {
            if (nested && nested[h]) continue;
            if ((flags & CTOOLS_DOF_FIRSTPAIR) && pairs) break;
            ST_int groups = (h == 0 && certified) ? 1
                : (g < 10 && known[g][h]) ? known[g][h]
                : (h == 0 && g <= 2 && two[g - 1] >= 0) ? two[g - 1]
                : ctools_count_connected_components(
                      factors[h].levels, factors[g].levels,
                      N, factors[h].num_levels, factors[g].num_levels);
            if (groups < 0) return -1;
            pairs++;
            if (groups > redundant[g]) redundant[g] = groups;
        }
    }
    return 0;
}

/*
    Allocate per-thread CG solver buffers and compute inv_counts/inv_weighted_counts.
    Caller must set state->num_threads, state->N, state->G, state->has_weights,
    and state->factors[g].{num_levels, counts, weighted_counts} before calling.

    Only min(num_threads, max_columns) N-sized buffer sets are allocated, since the
    CG solver parallelizes over columns and never uses more threads than columns.
    This also caps state->num_threads so the OMP pragmas in partial_out_columns
    don't launch more threads than we have buffers for.
*/
/* inv_counts and inv_weighted_counts of every factor, from its counts */
ST_int ctools_hdfe_compute_inv_counts(HDFE_State *state)
{
    for (ST_int g = 0; g < state->G; g++) {
        ST_int num_lev = state->factors[g].num_levels;

        state->factors[g].inv_counts = (ST_double *)malloc((size_t)num_lev * sizeof(ST_double));
        if (!state->factors[g].inv_counts) {
            return -1;  /* Allocation failed — caller must clean up */
        }
        ST_int lev;
        #pragma omp parallel for schedule(static) if (num_lev > 200000)
        for (lev = 0; lev < num_lev; lev++) {
            state->factors[g].inv_counts[lev] =
                (state->factors[g].counts[lev] > 0) ? 1.0 / state->factors[g].counts[lev] : 0.0;
        }

        if (state->has_weights && state->factors[g].weighted_counts) {
            state->factors[g].inv_weighted_counts = (ST_double *)malloc((size_t)num_lev * sizeof(ST_double));
            if (!state->factors[g].inv_weighted_counts) {
                return -1;  /* Allocation failed — caller must clean up */
            }
            ST_int lev;
            #pragma omp parallel for schedule(static) if (num_lev > 200000)
            for (lev = 0; lev < num_lev; lev++) {
                state->factors[g].inv_weighted_counts[lev] =
                    (state->factors[g].weighted_counts[lev] > 0) ? 1.0 / state->factors[g].weighted_counts[lev] : 0.0;
            }
        } else {
            state->factors[g].inv_weighted_counts = NULL;
        }
    }
    return 0;
}

ST_int ctools_hdfe_alloc_buffers(HDFE_State *state, ST_int alloc_proj, ST_int max_columns)
{
    return ctools_hdfe_alloc_buffers_ex(state, alloc_proj, max_columns, 1);
}

ST_int ctools_hdfe_alloc_buffers_ex(HDFE_State *state, ST_int alloc_proj, ST_int max_columns,
                                    int cg_vectors)
{
    ST_int G = state->G;
    ST_int N = state->N;
    ST_int num_threads = state->num_threads;

    /* Cap threads to number of columns — the CG solver parallelizes over columns,
       so we never need more buffer sets than columns to partial out */
    if (max_columns > 0 && num_threads > max_columns) {
        num_threads = max_columns;
        state->num_threads = num_threads;
    }

    if (ctools_hdfe_compute_inv_counts(state) != 0) return -1;

    /* Allocate thread buffer arrays */
    state->thread_cg_r = (ST_double **)calloc((size_t)num_threads, sizeof(ST_double *));
    state->thread_cg_u = (ST_double **)calloc((size_t)num_threads, sizeof(ST_double *));
    state->thread_cg_v = (ST_double **)calloc((size_t)num_threads, sizeof(ST_double *));
    state->thread_proj = alloc_proj ? (ST_double **)calloc((size_t)num_threads, sizeof(ST_double *)) : NULL;
    state->thread_fe_means = (ST_double **)calloc((size_t)num_threads * G, sizeof(ST_double *));
    state->buffer_threads = num_threads;

    if (!state->thread_cg_r || !state->thread_cg_u || !state->thread_cg_v ||
        !state->thread_fe_means || (alloc_proj && !state->thread_proj)) {
        return -1;
    }

    /* Allocate per-thread buffers */
    for (ST_int t = 0; t < num_threads; t++) {
        if (cg_vectors) {
            state->thread_cg_r[t] = (ST_double *)malloc((size_t)N * sizeof(ST_double));
            state->thread_cg_u[t] = (ST_double *)malloc((size_t)N * sizeof(ST_double));
            state->thread_cg_v[t] = (ST_double *)malloc((size_t)N * sizeof(ST_double));
            if (!state->thread_cg_r[t] || !state->thread_cg_u[t] || !state->thread_cg_v[t])
                return -1;
        }

        if (alloc_proj) {
            state->thread_proj[t] = (ST_double *)malloc((size_t)N * sizeof(ST_double));
            if (!state->thread_proj[t]) return -1;
        }

        for (ST_int g = 0; g < G; g++) {
            state->thread_fe_means[t * G + g] = (ST_double *)malloc(
                (size_t)state->factors[g].num_levels * sizeof(ST_double));
            if (!state->thread_fe_means[t * G + g]) return -1;
        }
    }

    return 0;
}

ST_int ctools_hdfe_alloc_buffers_lazy(HDFE_State *state, ST_int max_columns)
{
    return ctools_hdfe_alloc_buffers_ex(state, 0, max_columns, 0);
}

/*
    Free all dynamically allocated memory inside an HDFE_State.
    Does NOT free the HDFE_State struct itself.
    Does NOT free state->weights (caller manages weight ownership).
*/
void ctools_hdfe_state_cleanup(HDFE_State *state)
{
    if (!state) return;

    if (state->factors) {
        for (ST_int g = 0; g < state->G; g++) {
            if (state->factors[g].levels) free(state->factors[g].levels);
            if (state->factors[g].counts) free(state->factors[g].counts);
            if (state->factors[g].inv_counts) free(state->factors[g].inv_counts);
            if (state->factors[g].weighted_counts) free(state->factors[g].weighted_counts);
            if (state->factors[g].inv_weighted_counts) free(state->factors[g].inv_weighted_counts);
            if (state->factors[g].means) free(state->factors[g].means);
            free(state->factors[g].slope);
            free(state->factors[g].slope_center);
        }
        free(state->factors);
        state->factors = NULL;
    }

    /* Free per-thread CG buffers: every allocated slot, whatever the active
     * thread count is now */
    const ST_int slots = state->buffer_threads > 0 ? state->buffer_threads : state->num_threads;
    if (state->thread_cg_r) {
        for (ST_int t = 0; t < slots; t++)
            if (state->thread_cg_r[t]) free(state->thread_cg_r[t]);
        free(state->thread_cg_r);
        state->thread_cg_r = NULL;
    }
    if (state->thread_cg_u) {
        for (ST_int t = 0; t < slots; t++)
            if (state->thread_cg_u[t]) free(state->thread_cg_u[t]);
        free(state->thread_cg_u);
        state->thread_cg_u = NULL;
    }
    if (state->thread_cg_v) {
        for (ST_int t = 0; t < slots; t++)
            if (state->thread_cg_v[t]) free(state->thread_cg_v[t]);
        free(state->thread_cg_v);
        state->thread_cg_v = NULL;
    }
    if (state->thread_proj) {
        for (ST_int t = 0; t < slots; t++)
            if (state->thread_proj[t]) free(state->thread_proj[t]);
        free(state->thread_proj);
        state->thread_proj = NULL;
    }
    if (state->thread_fe_means) {
        for (ST_int t = 0; t < slots * state->G; t++)
            if (state->thread_fe_means[t]) free(state->thread_fe_means[t]);
        free(state->thread_fe_means);
        state->thread_fe_means = NULL;
    }
    state->buffer_threads = 0;
}

/* Whether N values, all valid, ascend along the rows. Rows in no order are
 * told by the first few. */
static int ctools_values_ascending(const ST_double *values, ST_int N)
{
    const ST_int probe = N < 1024 ? N : 1024;
    ST_int i;
    if (SF_is_missing(values[N - 1]) || !isfinite(values[N - 1]) || !isfinite(values[0])) return 0;
    for (i = 1; i < probe; i++)
        if (!(values[i] >= values[i - 1])) return 0;
    int up = 1;
    #pragma omp parallel for schedule(static) reduction(& : up) if (N > 100000)
    for (i = probe; i < N; i++) up &= values[i] >= values[i - 1];
    return up;
}

/* Dense IDs of N values in ascending order along the rows: a row's ID is the
 * number of rows up to it that differ from the row before. Returns how many
 * IDs there are. */
static ST_int ctools_ids_of_ascending(const ST_double *values, ST_int N, ST_int *ids)
{
    enum { STRETCHES = 64 };
    ST_int before[STRETCHES + 1] = {0};
    int t;
    #pragma omp parallel for schedule(static) if (N > 100000)
    for (t = 0; t < STRETCHES; t++) {
        const ST_int end = (ST_int)((long long)N * (t + 1) / STRETCHES);
        ST_int starts = 0, i = (ST_int)((long long)N * t / STRETCHES);
        for (i = i > 0 ? i : 1; i < end; i++) starts += values[i] != values[i - 1];
        before[t + 1] = starts;
    }
    for (t = 0; t < STRETCHES; t++) before[t + 1] += before[t];
    #pragma omp parallel for schedule(static) if (N > 100000)
    for (t = 0; t < STRETCHES; t++) {
        const ST_int end = (ST_int)((long long)N * (t + 1) / STRETCHES);
        ST_int id = before[t], i = (ST_int)((long long)N * t / STRETCHES);
        if (i == 0) ids[0] = 0;
        for (i = i > 0 ? i : 1; i < end; i++) {
            id += values[i] != values[i - 1];
            ids[i] = id;
        }
    }
    return before[STRETCHES] + 1;
}

/* Ascending dense IDs of N valid values through the parallel ranking of pairs:
 * a value's place above the smallest, as a whole number, is cut into its 31
 * high bits and the rest, which order as the values do. whole: every value is
 * a whole number within 4e15; otherwise the place is taken between the bit
 * patterns of the doubles, which are ordered like the values. Returns 1 if
 * done, 0 when the values span too much or memory ran out. */
static int ctools_numeric_ids_by_pairs(const ST_double *values, ST_int N, int whole, ST_int *ids,
                                       ST_int *num_groups)
{
    ST_double lo = values[0], hi = values[0];
    ST_int i;
    #pragma omp parallel for schedule(static) reduction(min : lo) reduction(max : hi)
    for (i = 1; i < N; i++) {
        if (values[i] < lo) lo = values[i];
        if (values[i] > hi) hi = values[i];
    }
    /* -0.0 + 0.0 is 0.0: the two zeros are one value */
    const unsigned long long from = ctools_double_to_sortable(lo + 0.0);
    const unsigned long long span = whole ? (unsigned long long)((long long)hi - (long long)lo)
                                          : ctools_double_to_sortable(hi + 0.0) - from;
    int low_bits = 0;
    while (span >> low_bits > 0x7fffffffULL) low_bits++;
    if (low_bits > 31) return 0;
    const unsigned long long low = (1ULL << low_bits) - 1;
    ST_int *high_part = (ST_int *)malloc((size_t)N * sizeof(ST_int));
    ST_int *low_part = (ST_int *)malloc((size_t)N * sizeof(ST_int));
    int done = 0;
    if (high_part && low_part) {
        #pragma omp parallel for schedule(static)
        for (i = 0; i < N; i++) {
            const unsigned long long place =
                whole ? (unsigned long long)((long long)values[i] - (long long)lo)
                      : ctools_double_to_sortable(values[i] + 0.0) - from;
            high_part[i] = (ST_int)(place >> low_bits);
            low_part[i] = (ST_int)(place & low);
        }
        done = ctools_pair_ids(high_part, low_part, N, 1, ids, num_groups) == 0;
    }
    free(high_part);
    free(low_part);
    return done;
}

/* Retain the original double partition before producing integer IDs. */
typedef struct { ST_double value; ST_int index; } ctools_numeric_cluster_pair;
static int ctools_compare_numeric_cluster(const void *a, const void *b)
{
    ST_double x = ((const ctools_numeric_cluster_pair *)a)->value;
    ST_double y = ((const ctools_numeric_cluster_pair *)b)->value;
    return (x > y) - (x < y);
}

ST_int ctools_numeric_to_cluster_ids(const ST_double *values, ST_int N,
                                    ST_int *ids, ST_int *num_groups)
{
    if (N < 0 || !values || !ids || !num_groups) return -1;
    *num_groups = 0;
    if (N == 0) return 0;

    if (ctools_values_ascending(values, N)) {
        *num_groups = ctools_ids_of_ascending(values, N, ids);
        return 0;
    }

    int all_valid = 1, whole = 1;
    /* Integer codes in a compact range (the usual cluster variable) are
     * ranked by counting: same dense IDs in ascending value order as the
     * sort below, in O(N + range). The three passes over the rows (whether
     * every value is such a code and their range, which codes occur, each
     * row's ID) are exact in any order and run in parallel. */
    {
        ST_double lo = INFINITY, hi = -INFINITY;
        int compact = 1, any = 0;
        ST_int i;
        #pragma omp parallel for schedule(static) reduction(min : lo) reduction(max : hi)          \
            reduction(& : compact, all_valid) reduction(| : any) if (N > 100000)
        for (i = 0; i < N; i++) {
            const ST_double v = values[i];
            if (SF_is_missing(v) || !isfinite(v)) { all_valid = 0; continue; }
            /* a whole number: within 4e15 the conversion and back is exact */
            if (fabs(v) > 4.0e15 || v != (ST_double)(long long)v) compact = 0;
            else {
                any = 1;
                if (v < lo) lo = v;
                if (v > hi) hi = v;
            }
        }
        if (compact && any && hi - lo < 4.0 * (ST_double)N + 1024.0) {
            size_t range = (size_t)(hi - lo) + 1;
            ST_int *rank = (ST_int *)calloc(range, sizeof(ST_int));
            if (rank) {
                #pragma omp parallel for schedule(static) if (N > 100000)
                for (i = 0; i < N; i++) {
                    const ST_double v = values[i];
                    if (!SF_is_missing(v) && isfinite(v)) {
                        /* every writer stores the same 1; a code already
                         * marked is only read */
                        ST_int *slot = &rank[(size_t)(v - lo)];
                        if (!CTOOLS_HDFE_LOAD(slot)) CTOOLS_HDFE_STORE(slot, 1);
                    }
                }
                ST_int groups = 0;
                for (size_t r = 0; r < range; r++) {
                    if (rank[r]) rank[r] = ++groups;
                }
                #pragma omp parallel for schedule(static) if (N > 100000)
                for (i = 0; i < N; i++) {
                    const ST_double v = values[i];
                    ids[i] = (!SF_is_missing(v) && isfinite(v)) ? rank[(size_t)(v - lo)] - 1 : -1;
                }
                free(rank);
                *num_groups = groups;
                return 0;
            }
        }
        if (compact && !any) {
            for (ST_int i = 0; i < N; i++) ids[i] = -1;
            return 0;
        }
        whole = compact;
    }

    if (all_valid && N > CTOOLS_PAIR_PARALLEL_ROWS &&
        ctools_numeric_ids_by_pairs(values, N, whole, ids, num_groups))
        return 0;

    /* Sparse and fractional labels retain their exact numerical ordering.
     * Leave invalid rows to the original path, which gives them ID -1. */
    perm_idx_t *order = all_valid ? ctools_numeric_indices(values, (size_t)N) : NULL;
    if (order) {
        ST_int group = -1;
        for (ST_int i = 0; i < N; i++) {
            if (!i || values[order[i]] != values[order[i-1]]) group++;
            ids[order[i]] = group;
        }
        free(order);
        *num_groups = group + 1;
        return 0;
    }

    ctools_numeric_cluster_pair *pairs = malloc((size_t)N * sizeof(*pairs));
    if (!pairs) return -1;
    ST_int count = 0;
    for (ST_int i = 0; i < N; i++) {
        ids[i] = -1;
        if (!SF_is_missing(values[i]) && isfinite(values[i])) {
            pairs[count].value = values[i];
            pairs[count++].index = i;
        }
    }
    qsort(pairs, (size_t)count, sizeof(*pairs), ctools_compare_numeric_cluster);
    ST_int group = -1;
    for (ST_int i = 0; i < count; i++) {
        if (i == 0 || pairs[i].value != pairs[i - 1].value) group++;
        ids[pairs[i].index] = group;
    }
    *num_groups = group + 1;
    free(pairs);
    return 0;
}
