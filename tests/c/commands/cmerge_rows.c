/* cmerge's row planners (cmerge_rows.c) against the plain join of cmerge_join.c on
 * 6,000 small random merges: numeric and string keys, extended missing values,
 * duplicates on either side, every keep() and assert() choice, both row orders.
 * Parts of 8 rows make the parallel split cut these small cases. */
#define CM_ROWS_PER_PART 8
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "stplugin.h"
#include "ctools_types.h"
#include "cmerge/cmerge_join.c"
#include "cmerge/cmerge_rows.c"
#include "ctools_threads.h"
int ctools_get_max_threads(void) { return 4; }
ctools_persistent_pool *ctools_get_global_pool(void) { return NULL; }
int ctools_persistent_pool_submit_batch(ctools_persistent_pool *p, ctools_thread_func f, void *a, size_t n, size_t s) { (void)p; (void)f; (void)a; (void)n; (void)s; return -1; }
int ctools_persistent_pool_wait(ctools_persistent_pool *p) { (void)p; return 0; }
static ST_plugin spi;
ST_plugin *_stata_ = &spi;
static ST_boolean missing(ST_double x) { return x >= spi.missval; }
static double miss(int m) { unsigned long long b = 0x7FE0000000000000ULL + ((unsigned long long)m << 40); double d; memcpy(&d, &b, 8); return d; }
typedef struct { int n, nkeys; double *k[2]; char (*s)[8]; char **sp; int str; } side;
static int cmp_rows(const side *S, int a, int b)
{
    for (int j = 0; j < S->nkeys; j++) {
        if (S->str && j == 0) { int c = strcmp(S->sp[a], S->sp[b]); if (c) return c; }
        else { double x = S->k[j][a], y = S->k[j][b]; if (x < y) return -1; if (x > y) return 1; }
    }
    return 0;
}
static const side *sort_side;
static int cmp_idx(const void *a, const void *b) { int x = *(const int *)a, y = *(const int *)b; int c = cmp_rows(sort_side, x, y); return c ? c : x - y; }
static void make(side *S, int n, int nkeys, int str, int span, int missings, int uniq)
{
    S->n = n; S->nkeys = nkeys; S->str = str;
    for (int j = 0; j < 2; j++) S->k[j] = malloc((n + 1) * 8);
    S->s = calloc(n + 1, 8); S->sp = malloc((n + 1) * sizeof(char *));
    for (int i = 0; i < n; i++) {
        S->sp[i] = S->s[i];
        for (;;) {
            for (int j = 0; j < 2; j++) {
                S->k[j][i] = rand() % (j ? 5 : span) - 3;
                if (missings && rand() % 9 == 0) S->k[j][i] = miss(rand() % 27);
            }
            snprintf(S->s[i], 8, "%d", rand() % span);
            if (!uniq) break;
            int dup = 0;
            for (int q = 0; q < i && !dup; q++) dup = cmp_rows(S, q, i) == 0;
            if (!dup) break;
        }
    }
}
static void columns(const side *S, const int *ord, stata_data *d)
{
    memset(d, 0, sizeof(*d));
    d->nobs = S->n; d->nvars = S->nkeys; d->vars = calloc(S->nkeys, sizeof(stata_variable));
    for (int j = 0; j < S->nkeys; j++) {
        stata_variable *v = &d->vars[j];
        v->nobs = S->n;
        if (S->str && j == 0) { v->type = STATA_TYPE_STRING; v->data.str = malloc((S->n + 1) * sizeof(char *)); for (int i = 0; i < S->n; i++) v->data.str[i] = S->sp[ord ? ord[i] : i]; }
        else { v->type = STATA_TYPE_DOUBLE; v->data.dbl = malloc((S->n + 1) * 8); for (int i = 0; i < S->n; i++) v->data.dbl[i] = S->k[j][ord ? ord[i] : i]; }
    }
}
static void free_cols(stata_data *d) { for (size_t j = 0; j < d->nvars; j++) free(d->vars[j].data.dbl); free(d->vars); }
/* reference: join, then merge's order or the master's, then keep */
static int reference(const cmerge_output_spec_t *sp, int n, const int *mo, int M, int keep, int need, int po, int *m, int *u, size_t cnt[4])
{
    int out = 0, *tm = malloc((n + 1) * 4), *tu = malloc((n + 1) * 4);
    memset(cnt, 0, 4 * sizeof(size_t));
    for (int i = 0; i < n; i++) cnt[sp[i].merge_result]++;
    if ((cnt[1] && (need & 1)) || (cnt[2] && (need & 2)) || (cnt[3] && (need & 4))) keep = 7;
    int t = 0;
    if (po) {
        for (int r = 0; r < M; r++) for (int i = 0; i < n; i++) if (sp[i].master_sorted_row >= 0 && mo[sp[i].master_sorted_row] == r) { tm[t] = r; tu[t++] = sp[i].using_sorted_row; }
        for (int i = 0; i < n; i++) if (sp[i].master_sorted_row < 0) { tm[t] = -1; tu[t++] = sp[i].using_sorted_row; }
    } else {
        char *seen = calloc(M + 1, 1), *head = calloc(n + 1, 1);
        for (int i = 0; i < n; i++) { int r = sp[i].master_sorted_row; head[i] = r >= 0 && !seen[r]; if (head[i]) seen[r] = 1; }
        for (int pass = 1; pass >= 0; pass--) for (int i = 0; i < n; i++) if (head[i] == pass) { tm[t] = sp[i].master_sorted_row < 0 ? -1 : mo[sp[i].master_sorted_row]; tu[t++] = sp[i].using_sorted_row; }
        free(seen); free(head);
    }
    for (int i = 0; i < t; i++) {
        int c = tm[i] < 0 ? 2 : tu[i] < 0 ? 1 : 4;
        if (keep & c) { m[out] = tm[i]; u[out++] = tu[i]; }
    }
    free(tm); free(tu);
    return out;
}
int main(void)
{
    spi.missval = 8.98846567431158e307;
    unsigned long long mb = 0x7FE0000000000000ULL; memcpy(&spi.missval, &mb, 8);
    spi.ismissing = missing;
    srand(12345);
    int joins = 0, directs = 0, dups = 0;
    for (int it = 0; it < 6000; it++) {
        const int type = it % 4, nkeys = 1 + (it / 4) % 2, str = (it / 8) % 3 == 2;
        const int M = 1 + rand() % 60, U = 1 + rand() % 60, span = 2 + rand() % 120;
        side a, b;
        const int mu = (type == MERGE_1_1 || type == MERGE_1_M) && rand() % 8, uu = (type == MERGE_1_1 || type == MERGE_M_1) && rand() % 8;
        const int big = 400; /* enough values for unique keys */
        make(&a, M, nkeys, str, mu ? big : span, it % 5 == 0, mu);
        make(&b, U, nkeys, str, uu ? big : span, it % 5 == 0, uu);
        int *mo = malloc((M + 1) * 4), *uo = malloc((U + 1) * 4);
        for (int i = 0; i < M; i++) mo[i] = i;
        for (int i = 0; i < U; i++) uo[i] = i;
        sort_side = &a; qsort(mo, M, 4, cmp_idx);
        sort_side = &b; qsort(uo, U, 4, cmp_idx);
        stata_data ms, us, m0, u0;
        columns(&a, mo, &ms); columns(&b, uo, &us); columns(&a, NULL, &m0); columns(&b, NULL, &u0);
        cmerge_output_spec_t *sp = NULL;
        int64_t n = cmerge_sorted_join(&ms, &us, nkeys, (cmerge_type_t)type, &sp);
        const int keep = rand() % 3 ? rand() % 8 : 7, need = rand() % 4 ? 0 : rand() % 8, po = rand() % 2;
        cmerge_rows r;
        perm_idx_t *perm = malloc((M + 1) * sizeof(perm_idx_t));
        for (int i = 0; i < M; i++) perm[i] = (perm_idx_t)mo[i];
        int rc = cmerge_rows_join(&ms, perm, &us, nkeys, (cmerge_type_t)type, keep, need, po, &r);
        if (n < 0) { assert(rc == (int)n); dups++; }
        else {
            assert(rc == 0);
            int *m = malloc((n + 1) * 4), *u = malloc((n + 1) * 4);
            size_t cnt[4];
            int want = reference(sp, (int)n, mo, M, keep, need, po, m, u, cnt);
            assert(r.n_master == cnt[1] && r.n_using == cnt[2] && r.n_match == cnt[3]);
            assert((int)r.n == want && r.filtered == (want != (int)n));
            for (int i = 0; i < want; i++) assert(r.mrow[i] == m[i] && r.urow[i] == u[i]);
            free(m); free(u); joins++;
        }
        if (rc == 0) cmerge_rows_free(&r);
        rc = cmerge_rows_direct(&m0, &u0, nkeys, (cmerge_type_t)type, keep, need, po, &r);
        if (rc != CMERGE_ROWS_NOT_DIRECT) {
            if (n < 0) assert(rc == (int)n);
            else {
                assert(rc == 0);
                int *m = malloc((n + 1) * 4), *u = malloc((n + 1) * 4);
                size_t cnt[4];
                int want = reference(sp, (int)n, mo, M, keep, need, po, m, u, cnt);
                assert(r.n_master == cnt[1] && r.n_using == cnt[2] && r.n_match == cnt[3]);
                assert((int)r.n == want && r.filtered == (want != (int)n));
                /* the direct planner names using rows in their own order */
                for (int i = 0; i < want; i++) assert(r.mrow[i] == m[i] && r.urow[i] == (u[i] < 0 ? -1 : uo[u[i]]));
                free(m); free(u); directs++;
            }
            if (rc == 0) cmerge_rows_free(&r);
        }
        free(sp); free(perm); free(mo); free(uo);
        free_cols(&ms); free_cols(&us); free_cols(&m0); free_cols(&u0);
        for (int j = 0; j < 2; j++) { free(a.k[j]); free(b.k[j]); }
        free(a.s); free(a.sp); free(b.s); free(b.sp);
    }
    assert(joins > 1000 && directs > 1000 && dups > 100);
    printf("ok: %d joins, %d direct, %d with duplicates\n", joins, directs, dups);
    return 0;
}
