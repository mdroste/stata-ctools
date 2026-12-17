/* The record sort for string keys wider than 16 bytes (the dispatcher's auto
   choice for every string key) against a stable reference merge sort, and the
   ordered-input screen the dispatcher and csort share (ctools_sort_ordered.h).
   Strings are allocated at their exact length, so AddressSanitizer reports any
   read past a terminator. Keys cover widths 17 to 244, every length up to the
   width, prefixes shared across 8-byte word boundaries, strings that are
   prefixes of one another, bytes above 127, NULL strings, numeric keys with -0
   and extended missing values, heavy duplicates, and identity or shuffled
   incoming orders; row counts cross the parallel thresholds. */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ctools_sort.h"
#include "ctools_convert.h"
#include "ctools_sort_ordered.h"

static int threads = 1;
int ctools_get_max_threads(void) { return threads; }

static uint64_t rng = 0x9E3779B97F4A7C15ULL;
static uint64_t next(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
static int uni(int n) { return (int)(next() % (uint64_t)n); }

static const stata_variable *ref_vars;
static const int *ref_keys;
static int ref_nkeys;

static int compare(perm_idx_t a, perm_idx_t b)
{
    for (int k = 0; k < ref_nkeys; k++) {
        const stata_variable *v = &ref_vars[ref_keys[k] - 1];
        if (v->type == STATA_TYPE_DOUBLE) {
            uint64_t x = ctools_double_to_sortable(v->data.dbl[a]);
            uint64_t y = ctools_double_to_sortable(v->data.dbl[b]);
            if (x != y) return x < y ? -1 : 1;
        } else {
            int r = strcmp(v->data.str[a] ? v->data.str[a] : "", v->data.str[b] ? v->data.str[b] : "");
            if (r) return r < 0 ? -1 : 1;
        }
    }
    return 0;
}

static void merge_sort(perm_idx_t *a, perm_idx_t *t, size_t n)
{
    if (n < 2) return;
    size_t m = n / 2, i = 0, j = m, k = 0;
    merge_sort(a, t, m);
    merge_sort(a + m, t, n - m);
    while (i < m && j < n) t[k++] = compare(a[j], a[i]) < 0 ? a[j++] : a[i++];
    while (i < m) t[k++] = a[i++];
    while (j < n) t[k++] = a[j++];
    memcpy(a, t, n * sizeof(perm_idx_t));
}

static const unsigned char alphabet[] = {' ', 'a', 'b', 'z', '0', '~', 0x80, 0xC8, 0xFF};

/* Length 0..width, or with `full` exactly width; the first `prefix` bytes are
   shared by every value of the column. */
static char *random_string(int width, int prefix, int full)
{
    int len = full ? width : uni(width + 1);
    char *s = malloc((size_t)len + 1);
    assert(s);
    for (int i = 0; i < len; i++) s[i] = (char)(i < prefix ? 'P' : alphabet[uni(sizeof alphabet)]);
    s[len] = 0;
    return s;
}

static void fill_column(stata_variable *v, size_t n, int force_string)
{
    static const int widths[] = {17, 23, 24, 25, 31, 40, 64, 80, 244};
    v->nobs = n;
    if (!force_string && uni(3) == 0) {
        v->type = STATA_TYPE_DOUBLE;
        v->data.dbl = malloc(n * sizeof(double));
        assert(v->data.dbl);
        for (size_t i = 0; i < n; i++) {
            double x = uni(9) ? (double)uni(5) - 2 : -0.0;
            if (uni(25) == 0) {
                uint64_t bits = 0x7FE0000000000000ULL + ((uint64_t)uni(27) << 40);
                memcpy(&x, &bits, sizeof x);
            }
            v->data.dbl[i] = x;
        }
        return;
    }
    int width = widths[uni(9)];
    /* no prefix, one ending inside a word, one on a word boundary, or all
       but the last few bytes */
    int choice = uni(4);
    int prefix = choice == 0 ? 0 : choice == 1 ? 1 + uni(width - 1)
               : choice == 2 ? 8 * (1 + uni(width / 8 > 1 ? width / 8 - 1 : 1)) : width - 1 - uni(3);
    if (prefix > width) prefix = width;
    int full = uni(4) == 0, few = uni(3) == 0, npool = 1 + uni(6);
    char *pool[6];
    for (int p = 0; p < npool; p++) pool[p] = random_string(width, prefix, full);
    v->type = STATA_TYPE_STRING;
    v->str_maxlen = (size_t)width;
    v->data.str = malloc(n * sizeof(char *));
    assert(v->data.str);
    for (size_t i = 0; i < n; i++) {
        if (uni(1000) == 0) {
            v->data.str[i] = NULL;
        } else if (few) {
            const char *s = pool[uni(npool)];
            v->data.str[i] = malloc(strlen(s) + 1);
            assert(v->data.str[i]);
            strcpy(v->data.str[i], s);
        } else {
            v->data.str[i] = random_string(width, prefix, full);
        }
    }
    for (int p = 0; p < npool; p++) free(pool[p]);
}

static void free_columns(stata_variable *vars, int nvars, size_t n)
{
    for (int c = 0; c < nvars; c++) {
        if (vars[c].type == STATA_TYPE_DOUBLE) {
            free(vars[c].data.dbl);
        } else {
            for (size_t i = 0; i < n; i++) free(vars[c].data.str[i]);
            free(vars[c].data.str);
        }
    }
}

static void run(size_t n, int nvars, int team, int shuffle)
{
    stata_variable vars[3];
    stata_data data = {n, (size_t)nvars, vars, malloc(n * sizeof(perm_idx_t))};
    perm_idx_t *expect = malloc(n * sizeof(perm_idx_t)), *scratch = malloc(n * sizeof(perm_idx_t));
    int keys[3];
    assert(data.sort_order && expect && scratch);
    memset(vars, 0, sizeof vars);
    for (int c = 0; c < nvars; c++) {
        fill_column(&vars[c], n, c == 0);
        keys[c] = nvars - c;  /* key order differs from storage order */
    }
    for (size_t i = 0; i < n; i++) data.sort_order[i] = (perm_idx_t)i;
    for (size_t i = n; shuffle && i > 1; i--) {
        size_t j = next() % i;
        perm_idx_t t = data.sort_order[i - 1];
        data.sort_order[i - 1] = data.sort_order[j];
        data.sort_order[j] = t;
    }
    memcpy(expect, data.sort_order, n * sizeof(perm_idx_t));
    ref_vars = vars;
    ref_keys = keys;
    ref_nkeys = nvars;
    merge_sort(expect, scratch, n);

    threads = team;
    if (ctools_sort_radix_records_order_only(&data, keys, (size_t)nvars) != STATA_OK ||
        memcmp(expect, data.sort_order, n * sizeof(perm_idx_t)) != 0) {
        fprintf(stderr, "mismatch: n=%zu keys=%d threads=%d shuffled=%d\n", n, nvars, team, shuffle);
        abort();
    }
    free_columns(vars, nvars, n);
    free(data.sort_order);
    free(expect);
    free(scratch);
}

/* The screen: rows already in order, from the identity order, and every
   single inversion or non-identity entry at the screen's seams. */
static void check_ordered_screen(size_t n, int team)
{
    double *x = malloc(n * sizeof(double));
    char **s = malloc(n * sizeof(char *));
    char (*text)[48] = malloc(n * sizeof(*text));
    perm_idx_t *order = malloc(n * sizeof(perm_idx_t));
    assert(x && s && text && order);
    for (size_t i = 0; i < n; i++) {
        /* ties on the long string key, broken by the numeric key */
        x[i] = (double)(i % 4);
        snprintf(text[i], sizeof(text[i]), "shared prefix over a word %09zu", i / 4);
        s[i] = text[i];
        order[i] = (perm_idx_t)i;
    }
    if (n > 3) x[1] = -0.0, x[0] = 0.0;  /* equal keys: still in order */
    stata_variable vars[2] = {0};
    vars[0].type = STATA_TYPE_STRING;
    vars[0].data.str = s;
    vars[1].type = STATA_TYPE_DOUBLE;
    vars[1].data.dbl = x;
    stata_data data = {.nobs = n, .nvars = 2, .vars = vars, .sort_order = order};
    int keys[] = {1, 2};
    threads = team;
    assert(ctools_sort_keys_are_ordered(&data, keys, 2, order));
    assert(ctools_sort_keys_are_ordered(&data, keys, 2, NULL));
    const size_t probes[] = {1, 2, 1023, 1024, 1025, 1026, n / 2, n - 65, n - 64, n - 63, n - 2, n - 1};
    for (size_t p = 0; p < sizeof(probes) / sizeof(probes[0]); p++) {
        size_t i = probes[p];
        if (i < 1 || i >= n) continue;
        /* a later row with a smaller numeric key within the same string */
        if (i % 4 != 0) {
            double keep = x[i];
            x[i] = -1.0;
            assert(!ctools_sort_keys_are_ordered(&data, keys, 2, NULL));
            x[i] = keep;
        }
        /* keys in order, but an incoming order that is not the identity */
        perm_idx_t a = order[i - 1], b = order[i];
        order[i - 1] = b;
        order[i] = a;
        assert(!ctools_sort_keys_are_ordered(&data, keys, 2, order));
        assert(ctools_sort_keys_are_ordered(&data, keys, 2, NULL));
        order[i - 1] = a;
        order[i] = b;
    }
    assert(ctools_sort_keys_are_ordered(&data, keys, 2, order));
    free(x);
    free(s);
    free(text);
    free(order);
}

int main(void)
{
    for (int iteration = 0; iteration < 80; iteration++) {
        int band = uni(10);
        size_t n = band < 5 ? 1 + (size_t)uni(200)
                 : band < 8 ? 1000 + (size_t)uni(20000)
                 : band < 9 ? 140000 + (size_t)uni(60000)
                            : 420000 + (size_t)uni(100000);
        run(n, 1 + uni(3), 1 + uni(4), uni(2));
    }
    const size_t sizes[] = {2, 3, 1025, 1026, 1089, 1090, 5000, 450000};
    for (size_t j = 0; j < sizeof(sizes) / sizeof(sizes[0]); j++) {
        check_ordered_screen(sizes[j], 1);
        check_ordered_screen(sizes[j], 4);
    }
    return 0;
}
