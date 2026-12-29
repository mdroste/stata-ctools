/*
 * cppmlhdfe_separation.c
 *
 * FE-based sample selection for PPML estimation: iteratively drops
 * singletons and FE groups whose outcome is all zero until stable.
 * Part of the ctools Stata plugin suite
 */

#include "cppmlhdfe_separation.h"
#include <stdint.h>
#include <string.h>

ST_int ppml_select_fe_sample(const ST_double *y, ST_int *const *levels,
    const ST_int *num_levels, ST_int G, ST_int N, ST_int *mask,
    ST_int *num_singletons, ST_int *num_separated)
{
    return ppml_select_fe_sample_ex(y, levels, num_levels, G, N, mask,
        num_singletons, num_separated, NULL, 0, 1);
}

/* Most bytes of per-block marks ppml_fe_sample_is_whole() may take */
#define PPML_WHOLE_MARK_BYTES ((size_t)64 << 20)

/*
 * One pass instead of the selection's counts when it finds nothing to do:
 * each row block marks, in bit sets of its own, the levels in which it has a
 * positive outcome; a level that no block marked has none.
 */
int ppml_fe_sample_is_whole(const ST_double *y, ST_int *const *levels,
    const ST_int *num_levels, const ST_int *num_single, ST_int G, ST_int N,
    const ST_int *slope_only, ST_int keep_singletons, ST_int check_separation)
{
    ST_int g;
    if (G <= 0 || N <= 0) return 0;
    if (!keep_singletons) {
        if (!num_single) return 0;
        for (g = 0; g < G; g++)
            if (num_single[g] != 0) return 0;  /* a single row, or not known */
    }
    if (!check_separation) return 1;

    /* Bit l of factor g's words: level l (1-based) has a positive outcome */
    size_t *first = (size_t *)calloc((size_t)G + 1, sizeof(size_t));
    if (!first) return 0;
    for (g = 0; g < G; g++) {
        /* every absorbed term, slope-only ones included: ppmlhdfe's
           drop_singletons(zero_threshold) runs on each absvar's levels */
        const int checked = 1;
        (void)slope_only;
        if (num_levels[g] < 1) {
            free(first);
            return 0;
        }
        first[g + 1] = first[g] + (checked ? ((size_t)num_levels[g] + 64) / 64 : 0);
    }
    const size_t words = first[G];
    const int B = ctools_hdfe_row_blocks(N);
    int whole = 0, bad = 0, b;
    uint64_t *marks = NULL;
    if (words == 0) {
        whole = 1;
        goto done;
    }
    if (words > PPML_WHOLE_MARK_BYTES / 8 / (size_t)B) goto done;
    /* a block's marks at least two cache lines from the next block's */
    const size_t stride = words < 16 ? 16 : words;
    marks = (uint64_t *)calloc((size_t)B * stride, sizeof(uint64_t));
    if (!marks) goto done;

    #pragma omp parallel for schedule(static) reduction(| : bad) if (B > 1)
    for (b = 0; b < B; b++) {
        uint64_t *m = marks + (size_t)b * stride;
        ST_int i0, i1;
        ctools_hdfe_block_range(N, B, b, &i0, &i1);
        for (ST_int i = i0; i < i1; i++) {
            if (!(y[i] > 0)) continue;
            for (ST_int h = 0; h < G; h++) {
                if (first[h + 1] == first[h]) continue;
                const ST_int level = levels[h][i];
                if (level < 1 || level > num_levels[h]) {
                    bad = 1;
                    continue;
                }
                m[first[h] + ((size_t)level >> 6)] |= (uint64_t)1 << (level & 63);
            }
        }
    }
    if (bad) goto done;
    whole = 1;
    for (g = 0; g < G && whole; g++) {
        ST_int marked = 0;
        for (size_t k = first[g]; k < first[g + 1]; k++) {
            uint64_t any = 0;
            for (b = 0; b < B; b++) any |= marks[(size_t)b * stride + k];
            marked += (ST_int)__builtin_popcountll(any);
        }
        if (first[g + 1] > first[g] && marked != num_levels[g]) whole = 0;
    }

done:
    free(marks);
    free(first);
    return whole;
}

/* Rows a block removed in the current round, in row order */
typedef struct {
    ST_int *rows;
    size_t len, cap;
} ppml_removed;

static int ppml_removed_push(ppml_removed *list, ST_int row)
{
    if (list->len == list->cap) {
        size_t cap = list->cap ? 2 * list->cap : 1024;
        ST_int *grown = (ST_int *)malloc(cap * sizeof(ST_int));
        if (!grown) return -1;
        if (list->len) memcpy(grown, list->rows, list->len * sizeof(ST_int));
        free(list->rows);
        list->rows = grown;
        list->cap = cap;
    }
    list->rows[list->len++] = row;
    return 0;
}

/* A factor's count pass takes a table per row block while the tables hold
   this many levels at most */
#ifndef PPML_COUNT_TABLE_LEVELS /* tests set a small one */
#define PPML_COUNT_TABLE_LEVELS ((size_t)1 << 22)
#endif

static inline void ppml_count_row(ST_int *c, ST_int level, ST_int kept, ST_double y)
{
    if (kept) {
        ST_int *slot = &c[2 * (size_t)level];
        slot[0]++;
        slot[1] += y > 0;
    }
}

/* One factor's counts, one pass on one thread: c[2 * l] is the number of
   kept rows of level l and c[2 * l + 1] of those with a positive outcome.
   Returns 1 when a level is not in 1..L. */
static int ppml_count_levels_serial(const ST_double *y, const ST_int *lev, ST_int L, ST_int N,
    const ST_int *mask, ST_int *c)
{
    int bad = 0;
    for (ST_int i = 0; i < N; i++) {
        if (lev[i] < 1 || lev[i] > L) {
            bad = 1;
            continue;
        }
        ppml_count_row(c, lev[i], mask[i], y[i]);
    }
    return bad;
}

/* The same with all the threads (the counts are whole numbers, exact in any
   grouping): few levels in B row blocks with a table each, many in B ranges
   of levels with a thread each. Returns 1 when a level is not in 1..L. */
static int ppml_count_levels(const ST_double *y, const ST_int *lev, ST_int L, ST_int N,
    const ST_int *mask, int B, ST_int *c)
{
    int bad = 0, b;
    if (B <= 1) return ppml_count_levels_serial(y, lev, L, N, mask, c);
    if (((size_t)L + 1) * (size_t)B <= PPML_COUNT_TABLE_LEVELS) {
        const size_t entries = 2 * ((size_t)L + 1);
        /* tables at least four cache lines apart */
        const size_t stride = entries < 64 ? 64 : entries;
        ST_int *priv = calloc((size_t)B * stride, sizeof(ST_int));
        if (priv) {
            long long l;
            #pragma omp parallel for schedule(static) reduction(| : bad)
            for (b = 0; b < B; b++) {
                ST_int *p = priv + (size_t)b * stride;
                ST_int i0, i1;
                ctools_hdfe_block_range(N, B, b, &i0, &i1);
                for (ST_int i = i0; i < i1; i++) {
                    if (lev[i] < 1 || lev[i] > L) {
                        bad = 1;
                        continue;
                    }
                    ppml_count_row(p, lev[i], mask[i], y[i]);
                }
            }
            #pragma omp parallel for schedule(static) if (L >= 65536)
            for (l = 0; l <= (long long)L; l++) {
                ST_int rows = 0, positive = 0;
                for (int t = 0; t < B; t++) {
                    rows += priv[(size_t)t * stride + 2 * (size_t)l];
                    positive += priv[(size_t)t * stride + 2 * (size_t)l + 1];
                }
                c[2 * (size_t)l] = rows;
                c[2 * (size_t)l + 1] = positive;
            }
            free(priv);
            return bad;
        }
    }
    /* a level out of range would be in no range of levels */
    #pragma omp parallel for schedule(static) reduction(| : bad)
    for (b = 0; b < B; b++) {
        ST_int i0, i1;
        ctools_hdfe_block_range(N, B, b, &i0, &i1);
        for (ST_int i = i0; i < i1; i++) bad |= lev[i] < 1 || lev[i] > L;
    }
    if (bad) return 1;
    #pragma omp parallel for schedule(static)
    for (b = 0; b < B; b++) {
        uint32_t lo, width;
        ctools_hdfe_level_range(L, B, b, &lo, &width);
        CTOOLS_HDFE_ROWS_IN_RANGE(lev, N, lo, width, 0, ppml_count_row(c, lev[row], mask[row], y[row]));
    }
    return 0;
}

/*
 * Each round removes, at once, every kept row that is alone in a level (a
 * singleton) or in a level with no positive outcome (separated), judged on
 * the rows kept when the round starts; rounds repeat until none is removed.
 * The per-level counts of kept rows and of kept positive outcomes (side by
 * side, entries 2 * level and 2 * level + 1 of a factor's table) are built
 * once, and each round subtracts the rows it removed instead of recounting;
 * the rows are judged in parallel row blocks. The
 * rounds, and so the removals and their classification, are those of a
 * recount every round.
 */
ST_int ppml_select_fe_sample_ex(const ST_double *y, ST_int *const *levels,
    const ST_int *num_levels, ST_int G, ST_int N, ST_int *mask,
    ST_int *num_singletons, ST_int *num_separated,
    const ST_int *slope_only, ST_int keep_singletons, ST_int check_separation)
{
    return ppml_select_fe_sample_counted(y, levels, num_levels, G, N, mask,
        num_singletons, num_separated, slope_only, keep_singletons, check_separation, NULL);
}

ST_int ppml_select_fe_sample_counted(const ST_double *y, ST_int *const *levels,
    const ST_int *num_levels, ST_int G, ST_int N, ST_int *mask,
    ST_int *num_singletons, ST_int *num_separated,
    const ST_int *slope_only, ST_int keep_singletons, ST_int check_separation,
    ST_int ***rows_left)
{
    return ppml_select_fe_sample_counted_fw(y, levels, num_levels, G, N, mask, num_singletons,
        num_separated, slope_only, keep_singletons, check_separation, NULL, rows_left);
}

ST_int ppml_select_fe_sample_counted_fw(const ST_double *y, ST_int *const *levels,
    const ST_int *num_levels, ST_int G, ST_int N, ST_int *mask,
    ST_int *num_singletons, ST_int *num_separated,
    const ST_int *slope_only, ST_int keep_singletons, ST_int check_separation,
    const ST_double *fw, ST_int ***rows_left)
{
    (void)slope_only;
    /* counts[g][2 * l]: kept rows of level l; counts[g][2 * l + 1]: those
       with a positive outcome */
    ST_int **counts = calloc((size_t)(G > 0 ? G : 1), sizeof(*counts));
    /* fw: wsum[g][l], the fweights of level l's kept rows */
    ST_double **wsum = fw && !keep_singletons ? calloc((size_t)(G > 0 ? G : 1), sizeof(*wsum)) : NULL;
    const int B = ctools_hdfe_row_blocks(N);
    ppml_removed *removed = calloc((size_t)B, sizeof(*removed));
    ST_int rc = -1, g;
    int bad = 0, b;
    *num_singletons = *num_separated = 0;
    if (rows_left) *rows_left = NULL;
    if (!counts || !removed) goto cleanup;
    for (g = 0; g < G; g++) {
        if (num_levels[g] < 1) goto cleanup;
        counts[g] = calloc(2 * ((size_t)num_levels[g] + 1), sizeof(**counts));
        if (!counts[g]) goto cleanup;
    }

    /* Every row's levels must be valid; the kept rows are counted. A factor
       of few levels takes the row blocks; of the others, one alone takes all
       the threads by ranges of levels, and several go side by side with a
       thread each (measured: a factor then costs one thread no more than it
       costs all of them, unless its rows are in no order of many levels) */
    {
        ST_int many = 0, last = -1;
        for (g = 0; g < G; g++) {
            if (B > 1 && ((size_t)num_levels[g] + 1) * (size_t)B <= PPML_COUNT_TABLE_LEVELS) {
                bad |= ppml_count_levels(y, levels[g], num_levels[g], N, mask, B, counts[g]);
            } else {
                many++;
                last = g;
            }
        }
        if (many == 1 && B > 1) {
            bad |= ppml_count_levels(y, levels[last], num_levels[last], N, mask, B, counts[last]);
        } else if (many > 0) {
            #pragma omp parallel for schedule(dynamic) reduction(| : bad) if (B > 1)
            for (g = 0; g < G; g++) {
                if (B > 1 && ((size_t)num_levels[g] + 1) * (size_t)B <= PPML_COUNT_TABLE_LEVELS) continue;
                bad |= ppml_count_levels_serial(y, levels[g], num_levels[g], N, mask, counts[g]);
            }
        }
    }
    if (bad) goto cleanup;
    if (fw && !keep_singletons) {
        if (!wsum) goto cleanup;
        for (g = 0; g < G; g++) {
            wsum[g] = calloc((size_t)num_levels[g] + 1, sizeof(**wsum));
            if (!wsum[g]) goto cleanup;
            for (ST_int i = 0; i < N; i++)
                if (mask[i]) wsum[g][levels[g][i]] += fw[i];
        }
    }

    for (;;) {
        ST_int round_singletons = 0, round_separated = 0;
        int failed = 0;
        #pragma omp parallel for schedule(static) if (B > 1) \
            reduction(+ : round_singletons, round_separated) reduction(| : failed)
        for (b = 0; b < B; b++) {
            ST_int i0, i1;
            ctools_hdfe_block_range(N, B, b, &i0, &i1);
            ppml_removed *list = &removed[b];
            list->len = 0;
            for (ST_int i = i0; i < i1; i++) {
                if (!mask[i]) continue;
                ST_int singleton = 0, separated = 0;
                for (ST_int h = 0; h < G; h++) {
                    const ST_int *slot = &counts[h][2 * (size_t)levels[h][i]];
                    singleton |= !keep_singletons &&
                                 (wsum ? wsum[h][levels[h][i]] == 1.0 : slot[0] == 1);
                    /* slope-only terms too, as ppmlhdfe screens every absvar */
                    separated |= check_separation && slot[1] == 0;
                }
                if (singleton || separated) {
                    if (ppml_removed_push(list, i)) {
                        failed = 1;
                        break;
                    }
                    mask[i] = 0;
                    if (singleton) round_singletons++;
                    else round_separated++;
                }
            }
        }
        if (failed) goto cleanup;
        *num_singletons += round_singletons;
        *num_separated += round_separated;
        if (!round_singletons && !round_separated) break;

        /* The next round's counts: the removed rows leave their levels */
        #pragma omp parallel for schedule(dynamic) if (B > 1)
        for (g = 0; g < G; g++) {
            const ST_int *lev = levels[g];
            ST_int *c = counts[g];
            for (int t = 0; t < B; t++) {
                const ppml_removed *list = &removed[t];
                for (size_t k = 0; k < list->len; k++) {
                    const ST_int i = list->rows[k];
                    ST_int *slot = &c[2 * (size_t)lev[i]];
                    slot[0]--;
                    slot[1] -= y[i] > 0;
                    if (wsum) wsum[g][lev[i]] -= fw[i];
                }
            }
        }
    }
    rc = 0;
    if (rows_left) {
        /* the kept rows of every level, for the caller */
        *rows_left = counts;
        counts = NULL;
    }
cleanup:
    for (g = 0; wsum && g < G; g++) free(wsum[g]);
    free(wsum);
    for (g = 0; counts && g < G; g++) free(counts[g]);
    for (b = 0; removed && b < B; b++) free(removed[b].rows);
    free(counts); free(removed);
    return rc;
}

/*
 * Separation by two fixed effects.
 *
 * a + b that is zero on every row with a positive outcome is constant on the
 * levels those rows connect: a = c and b = -c throughout a connected
 * component of the graph that has the levels of both effects for nodes and
 * the rows with a positive outcome for edges. On a row with a zero outcome
 * that has its first level in component p and its second in q it is
 * c[p] - c[q]. So the rows such an a + b can make positive, with none
 * negative, are those of a system of differences: draw an arc from q to p
 * for every such row (c[p] >= c[q]); arcs on a cycle force equality, so the
 * strongly connected components of that graph share one c, and numbering
 * them along the arcs makes every row between two of them positive. Those
 * are all the rows the two effects separate, and c is the certificate.
 *
 * A level without a positive outcome is a component of its own with arcs
 * one way only, which is the one-effect rule of the selection above.
 */
static ST_int ppml_pair_root(ST_int *parent, ST_int node)
{
    while (parent[node] != node) {
        parent[node] = parent[parent[node]];
        node = parent[node];
    }
    return node;
}

static inline int ppml_pair_join(ST_int *parent, unsigned char *positive, ST_int a, ST_int b)
{
    positive[a] = positive[b] = 1;
    a = ppml_pair_root(parent, a);
    b = ppml_pair_root(parent, b);
    if (a == b) return 0;
    if (a < b) parent[b] = a;
    else parent[a] = b;
    return 1;
}

ST_int ppml_pair_separated(const ST_double *y, const ST_int *first, ST_int first_levels,
    const ST_int *second, ST_int second_levels, ST_int N, ST_int *mask, int take,
    ST_double *certificate)
{
    const size_t nodes = (size_t)first_levels + (size_t)second_levels;
    ST_int rc = -1, found = 0, components = 0, i;
    /* joins left before the rows with a positive outcome connect every
     * level: nothing is separated then, whatever the rest of the rows */
    size_t apart = nodes ? nodes - 1 : 0;
    ST_int *parent = malloc((nodes ? nodes : 1) * sizeof(*parent));
    /* positive[n]: node n has a row with a positive outcome */
    unsigned char *positive = calloc(nodes ? nodes : 1, 1);
    ST_int *start = NULL, *arc = NULL, *order = NULL, *low = NULL, *group = NULL, *stack = NULL,
           *path = NULL, *next = NULL, *depth = NULL;
    if (!parent || !positive) goto done;
    for (size_t n = 0; n < nodes; n++) parent[n] = (ST_int)n;
    /* With the larger effect in runs, a prefix misses most of its
     * levels. Try two positive edges near each run start. The ordinary
     * pass can revisit them safely: a repeated edge never joins trees. */
    const ST_int units = first_levels > second_levels ? first_levels : second_levels;
    const ST_int *unit = first_levels > second_levels ? first : second;
    const ST_int width = N >= 100000 && units > 1 && units <= N / 32 && N % units == 0 &&
                         unit[0] == unit[1] ? N / units : 0;
    if (width) {
        for (ST_int lo = 0; lo < N; lo += width) {
            int hits = 0;
            for (i = lo; i < lo + 16 && hits < 2; i++) {
                if (!(y[i] > 0) || (mask && !mask[i])) continue;
                hits++;
                if (ppml_pair_join(parent, positive, first[i] - 1, first_levels + second[i] - 1)
                    && --apart == 0) {
                    rc = 0;
                    goto done;
                }
            }
        }
    }
    for (i = 0; i < N; i++) {
        if (!(y[i] > 0) || (mask && !mask[i])) continue;
        if (ppml_pair_join(parent, positive, first[i] - 1, first_levels + second[i] - 1)
            && --apart == 0) {
            rc = 0;
            goto done;
        }
    }
    /* the components, numbered from 0 in the order of their lowest node */
    for (size_t n = 0; n < nodes; n++)
        if (parent[n] == (ST_int)n) parent[n] = -(++components);
    for (size_t n = 0; n < nodes; n++)
        if (parent[n] >= 0) {
            ST_int root = (ST_int)n;
            while (parent[root] >= 0) root = parent[root];
            /* the path's nodes all take the root's number */
            ST_int node = (ST_int)n;
            while (parent[node] >= 0) {
                const ST_int up = parent[node];
                parent[node] = parent[root];
                node = up;
            }
        }
    for (size_t n = 0; n < nodes; n++) parent[n] = -parent[n] - 1;
    if (components < 2) {
        rc = 0;
        goto done;
    }

    /* arcs from the second level's component to the first's */
    start = calloc((size_t)components + 2, sizeof(*start));
    if (!start) goto done;
    ST_int arcs = 0;
    for (i = 0; i < N; i++) {
        if (y[i] > 0 || (mask && !mask[i])) continue;
        if (!positive[first[i] - 1] || !positive[first_levels + second[i] - 1]) continue;
        const ST_int p = parent[first[i] - 1], q = parent[first_levels + second[i] - 1];
        if (p != q) {
            start[q + 2]++;
            arcs++;
        }
    }
    if (!arcs) {
        rc = 0;
        goto done;
    }
    for (ST_int c = 0; c < components; c++) start[c + 2] += start[c + 1];
    arc = malloc((size_t)arcs * sizeof(*arc));
    order = malloc((size_t)components * 6 * sizeof(*order));
    if (!arc || !order) goto done;
    low = order + components;
    group = low + components;
    stack = group + components;
    path = stack + components;
    next = path + components;
    for (i = 0; i < N; i++) {
        if (y[i] > 0 || (mask && !mask[i])) continue;
        if (!positive[first[i] - 1] || !positive[first_levels + second[i] - 1]) continue;
        const ST_int p = parent[first[i] - 1], q = parent[first_levels + second[i] - 1];
        if (p != q) arc[start[q + 1]++] = p;
    }
    /* start[c] .. start[c + 1]: the arcs out of component c */

    /* Strongly connected components (Tarjan, without recursion). A group is
     * complete only after every group its arcs lead to, so depth, one more
     * than the deepest of those, is known when it completes. */
    depth = calloc((size_t)components, sizeof(*depth));
    if (!depth) goto done;
    ST_int visited = 0, groups = 0, held = 0;
    for (ST_int c = 0; c < components; c++) order[c] = group[c] = -1;
    for (ST_int root = 0; root < components; root++) {
        if (order[root] >= 0) continue;
        ST_int top = 0;
        path[0] = root;
        order[root] = low[root] = visited++;
        next[root] = start[root];
        stack[held++] = root;
        while (top >= 0) {
            const ST_int node = path[top];
            if (next[node] < start[node + 1]) {
                const ST_int to = arc[next[node]++];
                if (order[to] < 0) {
                    order[to] = low[to] = visited++;
                    next[to] = start[to];
                    stack[held++] = to;
                    path[++top] = to;
                } else if (group[to] < 0 && order[to] < low[node])
                    low[node] = order[to];
                continue;
            }
            if (low[node] == order[node]) {
                /* the group's members are the stack down to node; its depth
                 * from the groups their arcs reach, all complete */
                ST_int deepest = 0, member = held;
                do {
                    const ST_int m = stack[--member];
                    group[m] = groups;
                } while (stack[member] != node);
                for (ST_int k = member; k < held; k++) {
                    const ST_int m = stack[k];
                    for (ST_int e = start[m]; e < start[m + 1]; e++) {
                        const ST_int g = group[arc[e]];
                        if (g != groups && depth[g] + 1 > deepest) deepest = depth[g] + 1;
                    }
                }
                depth[groups++] = deepest;
                held = member;
            }
            top--;
            if (top >= 0 && low[node] < low[path[top]]) low[path[top]] = low[node];
        }
    }
    /* c = -depth: a row from q to p between two groups has c[p] - c[q] =
     * depth[q's] - depth[p's], 1 or more */
    for (i = 0; i < N; i++) {
        if (y[i] > 0 || (mask && !mask[i])) continue;
        if (!positive[first[i] - 1] || !positive[first_levels + second[i] - 1]) continue;
        const ST_int p = parent[first[i] - 1], q = parent[first_levels + second[i] - 1];
        if (p == q || group[p] == group[q]) continue;
        if (!take) {
            found = 1;
            break;
        }
        mask[i] = 0;
        if (certificate) certificate[i] = (ST_double)(depth[group[q]] - depth[group[p]]);
        found++;
    }
    rc = found;
done:
    free(parent);
    free(positive);
    free(start);
    free(arc);
    free(order);
    free(depth);
    return rc;
}

ST_int ppml_pairs_separated(const ST_double *y, ST_int *const *levels,
    const ST_int *num_levels, const ST_int *skip, ST_int G, ST_int N, ST_int *mask,
    ST_double *certificate)
{
    ST_int first[45], second[45], has[45], pairs = 0, found = 0;
    for (ST_int g = 0; g < G && g < 10; g++)
        for (ST_int h = g + 1; h < G && h < 10; h++) {
            if (skip && (skip[g] || skip[h])) continue;
            first[pairs] = g;
            second[pairs++] = h;
        }
    ST_int p;
    #pragma omp parallel for schedule(dynamic, 1) if (pairs > 1 && N > 20000)
    for (p = 0; p < pairs; p++)
        has[p] = ppml_pair_separated(y, levels[first[p]], num_levels[first[p]],
            levels[second[p]], num_levels[second[p]], N, mask, 0, NULL);
    for (p = 0; p < pairs; p++) {
        if (has[p] < 0) return -1;
        if (!has[p]) continue;
        if (!mask) return 1;
        const ST_int taken = ppml_pair_separated(y, levels[first[p]], num_levels[first[p]],
            levels[second[p]], num_levels[second[p]], N, mask, 1, certificate);
        if (taken < 0) return -1;
        found += taken;
    }
    return found;
}

ST_int ppml_effects_settled(const ST_double *y, ST_int *const *levels,
    const ST_int *num_levels, ST_int G, ST_int N)
{
    if (G < 2 || N < 1) return 0;
    ST_int rc = -1, g, i;
    /* first[g]: where effect g's levels start in one numbering of them all */
    size_t first[11];
    first[0] = 0;
    for (g = 0; g < G; g++) first[g + 1] = first[g] + (size_t)num_levels[g];
    const size_t nodes = first[G];
    ST_int *parent = malloc((nodes ? nodes : 1) * sizeof(*parent));
    ST_int *rows = NULL, *start = NULL, *seen = NULL, *last = NULL, *lead = NULL, *nest = NULL;
    if (!parent) goto done;

    /* every level has a positive outcome: parent doubles as the marks */
    memset(parent, 0, nodes * sizeof(*parent));
    for (g = 0; g < G; g++) {
        const ST_int *lev = levels[g];
        ST_int *mark = parent + first[g];
        ST_int left = num_levels[g];
        for (i = 0; i < N && left; i++)
            if (y[i] > 0 && !mark[lev[i] - 1]) {
                mark[lev[i] - 1] = 1;
                left--;
            }
        if (left) {
            rc = 0;
            goto done;
        }
    }
    if (G == 2) {
        rc = 1;
        goto done;
    }

    /* B and F: the two effects with the most levels (the first of equals) */
    ST_int B = 0, F = -1;
    for (g = 1; g < G; g++)
        if (num_levels[g] > num_levels[B]) B = g;
    for (g = 0; g < G; g++)
        if (g != B && (F < 0 || num_levels[g] > num_levels[F])) F = g;
    const ST_int LB = num_levels[B], LF = num_levels[F];

    /* the rows by level of B, in their order */
    rows = malloc((size_t)N * sizeof(*rows));
    start = calloc((size_t)LB + 2, sizeof(*start));
    /* seen[f]: the level of B whose rows last met level f of F; last[f] and
     * lead[f]: the latest and the first of that level's rows with a positive
     * outcome that did */
    seen = calloc((size_t)LF * 3, sizeof(*seen));
    if (!rows || !start || !seen) goto done;
    last = seen + LF;
    lead = last + LF;
    for (i = 0; i < N; i++) start[levels[B][i] + 1]++;
    for (ST_int b = 0; b < LB; b++) start[b + 2] += start[b + 1];
    for (i = 0; i < N; i++) rows[start[levels[B][i]]++] = i;
    /* start[b] .. start[b + 1]: the rows of level b + 1 */

    /* Ties: two rows with a positive outcome in one cell of B and F whose
     * other effects differ in one coefficient only tie that one. A tie can
     * make another pair differ in one only, so the passes repeat until one
     * ties nothing. */
    for (size_t n = 0; n < nodes; n++) parent[n] = (ST_int)n;
    for (;;) {
        ST_int tied = 0;
        memset(seen, 0, (size_t)LF * sizeof(*seen));
        for (ST_int b = 0; b < LB; b++) {
            for (ST_int k = start[b]; k < start[b + 1]; k++) {
                const ST_int r = rows[k];
                if (!(y[r] > 0)) continue;
                const ST_int f = levels[F][r] - 1;
                if (seen[f] != b + 1) {
                    seen[f] = b + 1;
                    last[f] = lead[f] = r;
                    continue;
                }
                for (int which = 0; which < 2; which++) {
                    const ST_int q = which ? lead[f] : last[f];
                    if (which && lead[f] == last[f]) break;
                    ST_int differing = 0, one = 0, mine = 0;
                    for (g = 0; g < G && differing < 2; g++) {
                        if (g == B || g == F) continue;
                        const ST_int u = ppml_pair_root(parent, (ST_int)first[g] + levels[g][r] - 1);
                        const ST_int v = ppml_pair_root(parent, (ST_int)first[g] + levels[g][q] - 1);
                        if (u != v) {
                            differing++;
                            one = u;
                            mine = v;
                        }
                    }
                    if (differing == 1) {
                        if (one < mine) parent[mine] = one;
                        else parent[one] = mine;
                        tied++;
                    }
                }
                last[f] = r;
            }
        }
        if (!tied) break;
    }

    /* Each other effect: one group, or groups that B or F nests */
    nest = malloc(((size_t)(LB > LF ? LB : LF) + 1) * sizeof(*nest));
    if (!nest) goto done;
    rc = 1;
    for (g = 0; g < G && rc == 1; g++) {
        if (g == B || g == F) continue;
        const ST_int *lev = levels[g];
        const ST_int base = (ST_int)first[g];
        ST_int groups = 0;
        for (ST_int l = 0; l < num_levels[g]; l++) groups += parent[base + l] == base + l;
        if (groups == 1) continue;
        int nested = 0;
        for (int side = 0; side < 2 && !nested; side++) {
            const ST_int *outer = levels[side ? F : B];
            const ST_int L = side ? LF : LB;
            for (ST_int l = 0; l < L; l++) nest[l] = -1;
            nested = 1;
            for (i = 0; i < N; i++) {
                const ST_int group = ppml_pair_root(parent, base + lev[i] - 1);
                ST_int *slot = &nest[outer[i] - 1];
                if (*slot < 0) *slot = group;
                else if (*slot != group) {
                    nested = 0;
                    break;
                }
            }
        }
        if (!nested) rc = 0;
    }
done:
    free(parent);
    free(rows);
    free(start);
    free(seen);
    free(nest);
    return rc;
}
