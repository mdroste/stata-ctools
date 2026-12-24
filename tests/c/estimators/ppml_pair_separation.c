/* Separation by two fixed effects (ppml_pair_separated, ppml_pairs_separated)
 * against a reference that shares none of its steps, the certificate it
 * returns, the rows it must leave alone, whether the effects can separate
 * anything more (ppml_effects_settled), and every allocation failure. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#undef NDEBUG
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "stplugin.h"
static ST_plugin mock;
ST_plugin *_stata_ = &mock;
double ctools_timer_seconds(void) { return 0; }
static int calls, fail_at, live;
static void *alloc(size_t n)
{
    if (++calls == fail_at) return NULL;
    void *p = malloc(n);
    if (p) live++;
    return p;
}
static void *zero(size_t n, size_t k)
{
    if (++calls == fail_at) return NULL;
    void *p = calloc(n, k);
    if (p) live++;
    return p;
}
static void release(void *p)
{
    if (p) live--;
    free(p);
}
#define malloc alloc
#define calloc zero
#define free release
#include "ctools_hdfe_utils.c"
#include "cppmlhdfe/cppmlhdfe_separation.c"
#undef malloc
#undef calloc
#undef free

static uint64_t state = 88172645463325252ULL;
static int below(int n)
{
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return (int)(state % (uint64_t)n);
}

/* The reference: components by passing labels along the rows with a
 * positive outcome until nothing changes, then which component reaches
 * which along the rows with a zero outcome (a closure, not a search). A zero
 * row from q to p is separated when p does not reach q. want[i]: 1 for the
 * rows separated. Returns their number. */
static int reference(const double *y, const int *a, int la, const int *b, int lb, int n,
                     const int *mask, int *want, int *label)
{
    const int nodes = la + lb;
    char *positive = calloc((size_t)nodes, 1);
    char *reach = calloc((size_t)nodes * nodes, 1);
    assert(positive && reach);
    for (int k = 0; k < nodes; k++) label[k] = k;
    for (int changed = 1; changed;)
    {
        changed = 0;
        for (int i = 0; i < n; i++)
        {
            if (!(y[i] > 0) || (mask && !mask[i])) continue;
            int u = a[i] - 1, v = la + b[i] - 1;
            positive[u] = positive[v] = 1;
            if (label[u] != label[v])
            {
                const int low = label[u] < label[v] ? label[u] : label[v];
                label[u] = label[v] = low;
                changed = 1;
            }
        }
    }
    for (int i = 0; i < n; i++)
    {
        if (y[i] > 0 || (mask && !mask[i])) continue;
        int u = a[i] - 1, v = la + b[i] - 1;
        if (!positive[u] || !positive[v]) continue;
        reach[(size_t)label[v] * nodes + label[u]] = 1; /* q -> p */
    }
    for (int k = 0; k < nodes; k++)
        for (int i = 0; i < nodes; i++)
            if (reach[(size_t)i * nodes + k])
                for (int j = 0; j < nodes; j++)
                    if (reach[(size_t)k * nodes + j]) reach[(size_t)i * nodes + j] = 1;
    int found = 0;
    for (int i = 0; i < n; i++)
    {
        want[i] = 0;
        if (y[i] > 0 || (mask && !mask[i])) continue;
        int u = a[i] - 1, v = la + b[i] - 1;
        if (!positive[u] || !positive[v] || label[u] == label[v]) continue;
        want[i] = !reach[(size_t)label[u] * nodes + label[v]];
        found += want[i];
    }
    free(positive);
    free(reach);
    return found;
}

/* z is a certificate: some c per component gives z = c[p] - c[q] on every
 * zero row between two components (0 where the row was not found), which
 * makes a + b zero on the positive rows and z on these. c is fixed by
 * walking the rows from one component of each connected piece; every row
 * must then agree. */
static void certificate_holds(const double *y, const int *a, int la, const int *b, int n,
                              const int *mask, const int *want, const double *z,
                              const int *label, int nodes)
{
    double *c = malloc((size_t)nodes * sizeof(double));
    char *set = calloc((size_t)nodes, 1), *positive = calloc((size_t)nodes, 1);
    assert(c && set && positive);
    /* a level without a positive outcome has a number of its own to choose:
     * its rows bind nothing */
    for (int i = 0; i < n; i++)
        if (y[i] > 0 && (!mask || mask[i])) positive[a[i] - 1] = positive[la + b[i] - 1] = 1;
    for (int start = 0; start < nodes; start++)
    {
        if (set[start] || label[start] != start) continue;
        set[start] = 1;
        c[start] = 0;
        for (int changed = 1; changed;)
        {
            changed = 0;
            for (int i = 0; i < n; i++)
            {
                if (y[i] > 0 || (mask && !mask[i])) continue;
                if (!positive[a[i] - 1] || !positive[la + b[i] - 1]) continue;
                const int p = label[a[i] - 1], q = label[la + b[i] - 1];
                const double w = want[i] ? z[i] : 0.0;
                if (set[p] && !set[q])
                {
                    c[q] = c[p] - w;
                    set[q] = changed = 1;
                }
                else if (set[q] && !set[p])
                {
                    c[p] = c[q] + w;
                    set[p] = changed = 1;
                }
            }
        }
    }
    for (int i = 0; i < n; i++)
    {
        if (y[i] > 0 || (mask && !mask[i])) continue;
        if (!positive[a[i] - 1] || !positive[la + b[i] - 1]) continue;
        const int p = label[a[i] - 1], q = label[la + b[i] - 1];
        assert(set[p] && set[q]);
        const double value = c[p] - c[q];
        if (want[i]) assert(value == z[i] && z[i] >= 1 && z[i] == floor(z[i]));
        else assert(value == 0);
    }
    free(c);
    free(set);
    free(positive);
}

static void random_designs(void)
{
    int total = 0, some = 0;
    for (int trial = 0; trial < 4000; trial++)
    {
        const int la = 2 + below(9), lb = 2 + below(9), n = 4 + below(60);
        const int zeros = 1 + below(4), masked = trial % 3 == 0;
        double *y = malloc((size_t)n * sizeof(double)), *z = calloc((size_t)n, sizeof(double));
        int *a = malloc((size_t)n * sizeof(int)), *b = malloc((size_t)n * sizeof(int));
        int *mask = malloc((size_t)n * sizeof(int)), *kept = malloc((size_t)n * sizeof(int));
        int *want = malloc((size_t)n * sizeof(int)), *label = malloc((size_t)(la + lb) * sizeof(int));
        assert(y && z && a && b && mask && kept && want && label);
        for (int i = 0; i < n; i++)
        {
            a[i] = 1 + below(la);
            /* levels of the second effect near those of the first, so that
             * the positive rows leave several components */
            b[i] = 1 + (a[i] * lb / la + below(3)) % lb;
            y[i] = below(5) < zeros ? 0 : 1 + below(3);
            mask[i] = !masked || below(6) > 0;
            kept[i] = mask[i];
        }
        const int expect = reference(y, a, la, b, lb, n, masked ? mask : NULL, want, label);

        /* asking only: nothing written, and the answer is whether there is one */
        assert(ppml_pair_separated(y, a, la, b, lb, n, masked ? mask : NULL, 0, NULL) == (expect > 0));
        assert(!memcmp(mask, kept, (size_t)n * sizeof(int)) && live == 0);

        const int found = ppml_pair_separated(y, a, la, b, lb, n, mask, 1, z);
        assert(found == expect && live == 0);
        for (int i = 0; i < n; i++)
        {
            assert(mask[i] == (kept[i] && !want[i]));
            if (!want[i]) assert(z[i] == 0);
        }
        certificate_holds(y, a, la, b, n, kept, want, z, label, la + lb);
        /* what is left has no such row */
        assert(ppml_pair_separated(y, a, la, b, lb, n, mask, 1, NULL) == 0);

        /* every allocation failure: -1, nothing written, nothing left */
        memcpy(mask, kept, (size_t)n * sizeof(int));
        for (int fail = 1;; fail++)
        {
            calls = 0;
            fail_at = fail;
            const int rc = ppml_pair_separated(y, a, la, b, lb, n, mask, 1, NULL);
            fail_at = 0;
            assert(live == 0);
            if (rc >= 0)
            {
                assert(rc == expect);
                break;
            }
            assert(rc == -1 && !memcmp(mask, kept, (size_t)n * sizeof(int)));
            assert(fail < 20);
        }
        total += expect;
        some += expect > 0;
        free(y); free(z); free(a); free(b); free(mask); free(kept); free(want); free(label);
    }
    /* the designs do separate rows, and not in every trial */
    assert(some > 400 && some < 3600 && total > some);
}

/* A worker who moves to a firm where every outcome is zero, the only link
 * between two groups: those rows are separated, with certificate 1; a move
 * back with a zero outcome too makes a cycle and separates nothing. */
static void moves(void)
{
    /* workers 1-2 at firm 1, workers 3-4 at firm 2; worker 2 moves to firm 2 */
    int w[] = {1, 1, 2, 2, 3, 3, 4, 4, 2, 2}, f[] = {1, 1, 1, 1, 2, 2, 2, 2, 2, 2};
    double y[] = {1, 2, 1, 0, 3, 1, 0, 2, 0, 0};
    int mask[10];
    double z[10] = {0};
    for (int i = 0; i < 10; i++) mask[i] = 1;
    assert(ppml_pair_separated(y, w, 4, f, 2, 10, mask, 1, z) == 2);
    for (int i = 0; i < 10; i++) assert(mask[i] == (i < 8) && z[i] == (i >= 8));
    /* worker 3 at firm 1 with a zero outcome closes the cycle */
    int w2[] = {1, 1, 2, 2, 3, 3, 4, 4, 2, 2, 3}, f2[] = {1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 1};
    double y2[] = {1, 2, 1, 0, 3, 1, 0, 2, 0, 0, 0};
    assert(ppml_pair_separated(y2, w2, 4, f2, 2, 11, NULL, 0, NULL) == 0);
    /* a chain of three groups, each linked to the next by zero rows one way:
     * the certificate of a row is the number of links it spans */
    int w3[] = {1, 2, 3, 1, 2, 1}, f3[] = {1, 2, 3, 2, 3, 3};
    double y3[] = {1, 1, 1, 0, 0, 0}, z3[6] = {0};
    int mask3[] = {1, 1, 1, 1, 1, 1};
    assert(ppml_pair_separated(y3, w3, 3, f3, 3, 6, mask3, 1, z3) == 3);
    assert(z3[3] == 1 && z3[4] == 1 && z3[5] == 2);
    /* a level without a positive outcome is its effect's own to drop: its
     * rows are left, and do not hide the others */
    int w4[] = {1, 1, 2, 2, 3, 2}, f4[] = {1, 1, 2, 2, 1, 1};
    double y4[] = {1, 1, 1, 1, 0, 0};
    int mask4[] = {1, 1, 1, 1, 1, 1};
    assert(ppml_pair_separated(y4, w4, 3, f4, 2, 6, mask4, 1, NULL) == 1);
    assert(mask4[4] == 1 && mask4[5] == 0);
    assert(live == 0);
}

/* Every pair of several effects, with one left out, on one sample */
static void several(void)
{
    enum { N = 400 };
    for (int trial = 0; trial < 300; trial++)
    {
        int *lv[4], nl[4] = {12, 9, 5, 3}, skip[4] = {0, 0, 0, trial % 2};
        double y[N];
        int mask[N], ref[N], want[N], label[64];
        for (int g = 0; g < 4; g++)
        {
            lv[g] = malloc(N * sizeof(int));
            assert(lv[g]);
        }
        for (int i = 0; i < N; i++)
        {
            lv[0][i] = 1 + below(nl[0]);
            lv[1][i] = 1 + (lv[0][i] * nl[1] / nl[0] + (below(8) == 0)) % nl[1];
            lv[2][i] = 1 + below(nl[2]);
            lv[3][i] = 1 + (lv[1][i] + (below(9) == 0)) % nl[3];
            y[i] = below(3) ? 1 : 0;
            mask[i] = ref[i] = 1;
        }
        /* the pairs one after the other, each on what the others left */
        int expect = 0;
        for (int g = 0; g < 4; g++)
            for (int h = g + 1; h < 4; h++)
            {
                if (skip[g] || skip[h]) continue;
                expect += reference(y, lv[g], nl[g], lv[h], nl[h], N, ref, want, label);
                for (int i = 0; i < N; i++)
                    if (want[i]) ref[i] = 0;
            }
        assert(ppml_pairs_separated(y, lv, nl, skip, 4, N, NULL, NULL) == (expect > 0));
        assert(ppml_pairs_separated(y, lv, nl, skip, 4, N, mask, NULL) == expect);
        assert(!memcmp(mask, ref, sizeof(mask)) && live == 0);
        calls = 0;
        fail_at = 1;
        assert(ppml_pairs_separated(y, lv, nl, skip, 4, N, mask, NULL) == -1 && live == 0);
        fail_at = 0;
        for (int g = 0; g < 4; g++) free(lv[g]);
    }
}

static int settled(const double *y, int **lv, const int *nl, int g, int n)
{
    const int rc = ppml_effects_settled(y, lv, nl, g, n);
    assert(live == 0);
    for (int fail = 1; fail < 12; fail++)
    {
        calls = 0;
        fail_at = fail;
        const int failed = ppml_effects_settled(y, lv, nl, g, n);
        fail_at = 0;
        assert(live == 0 && (failed == -1 || failed == rc));
    }
    return rc;
}

static void whether_settled(void)
{
    /* two effects: settled when every level has a positive outcome */
    {
        int w[] = {1, 1, 2, 2, 3, 3}, f[] = {1, 2, 1, 2, 1, 2};
        double y[] = {1, 0, 0, 1, 1, 0};
        int *lv[] = {w, f}, nl[] = {3, 2};
        assert(settled(y, lv, nl, 2, 6) == 1);
        y[4] = 0;
        assert(settled(y, lv, nl, 2, 6) == 0);
    }
    /* three effects that separate a row which no two of them do: positive
     * outcomes at (1,1,1), (1,2,2) and (2,1,2), a zero at (1,1,2); the third
     * effect's two coefficients are free of each other */
    {
        int a[] = {1, 1, 2, 1}, b[] = {1, 2, 1, 1}, c[] = {1, 2, 2, 2};
        double y[] = {1, 1, 1, 0};
        int *lv[] = {a, b, c}, nl[] = {2, 2, 2};
        assert(ppml_pairs_separated(y, lv, nl, NULL, 3, 4, NULL, NULL) == 0);
        assert(settled(y, lv, nl, 3, 4) == 0);
    }
    /* workers, firms and years: a worker's years at one firm tie the years */
    {
        enum { W = 30, T = 6, N = W * T };
        int w[N], f[N], t[N], ind[N];
        double y[N];
        for (int i = 0; i < N; i++)
        {
            w[i] = 1 + i / T;
            t[i] = 1 + i % T;
            f[i] = 1 + (w[i] + (t[i] > 3 && w[i] % 4 == 0)) % 7;
            ind[i] = 1 + f[i] % 3; /* the firm's industry */
            y[i] = (i * 7 + 3) % 5 ? 1 : 0;
        }
        int *lv[] = {w, f, t}, nl[] = {W, 7, T};
        assert(settled(y, lv, nl, 3, N) == 1);
        /* an effect one of the two nests is tied to nothing and settled */
        int *lv4[] = {t, ind, f, w}, nl4[] = {T, 3, 7, W};
        assert(settled(y, lv4, nl4, 4, N) == 1);
        /* a year without a positive outcome is not */
        for (int i = 0; i < N; i++)
            if (t[i] == 2) y[i] = 0;
        assert(settled(y, lv, nl, 3, N) == 0);
        /* years that no worker spans at one firm with positive outcomes:
         * each worker-firm cell seen in one year only */
        for (int i = 0; i < N; i++)
        {
            y[i] = 1;
            f[i] = 1 + (w[i] + t[i]) % 7;
        }
        assert(settled(y, lv, nl, 3, N) == 0);
        /* a second effect that moves with the year (age) is tied once the
         * years are: rows of a cell that differ in both tie neither alone */
        int age[N];
        for (int i = 0; i < N; i++)
        {
            f[i] = 1 + w[i] % 7;
            age[i] = t[i] + w[i] % 3;
        }
        int *lv5[] = {w, f, t, age}, nl5[] = {W, 7, T, T + 2};
        assert(settled(y, lv5, nl5, 4, N) == 0);
    }
}

int main(void)
{
    random_designs();
    moves();
    several();
    whether_settled();
    assert(live == 0);
    printf("PASS: rows two fixed effects separate, against a closure; certificates; masks; "
           "several effects; settled effects; every allocation failure\n");
    return 0;
}
