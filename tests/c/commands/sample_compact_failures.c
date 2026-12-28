/* Compaction read, store and scalar publication failures. */
/* ctools-test: own-includes */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ctools_types.h"
#include "ctools_parse.c"
#include "ctools_group.c"
#include "stplugin.h"
static ST_plugin host;
ST_plugin *_stata_ = &host;
static double payload[12], keep[12], compacted;
static char text[12][16];
static int publish_at, publishes, load_at, loads, store_at, stores, restore_fail, live;
static ST_int one(void) { return 1; }
static ST_int twelve(void) { return 12; }
static ST_int three(void) { return 3; }
static ST_boolean no(ST_int v) { (void)v; return 0; }
static ST_boolean yes(ST_int i) { (void)i; return 1; }
static ST_retcode message(char *s) { (void)s; return 0; }
static ST_retcode save(char *k, double v) {
    if (++publishes == publish_at) return 459;
    if (!strcmp(k, "_csample_compacted")) compacted = v;
    return 0;
}
static ST_retcode flag(ST_int v, ST_int i, double x) {
    assert(v == 3 && i >= 1 && i <= 12); keep[i-1] = x; return 0;
}
int ctools_get_max_threads(void) { return 4; }
double ctools_timer_seconds(void) { return 0; }
void ctools_error(const char *a, const char *b, ...) { (void)a; (void)b; }
void ctools_error_alloc(const char *a) { (void)a; }
void ctools_msg(const char *a, const char *b, ...) { (void)a; (void)b; }
void ctools_filtered_data_init(ctools_filtered_data *d) { memset(d, 0, sizeof(*d)); }
void ctools_filtered_data_free(ctools_filtered_data *d) {
    for (size_t v=0; v<d->data.nvars; v++) {
        if (d->data.vars[v].type == STATA_TYPE_STRING) {
            for (size_t i=0; i<d->data.nobs; i++) { free(d->data.vars[v].data.str[i]); live--; }
            free(d->data.vars[v].data.str);
        } else free(d->data.vars[v].data.dbl);
        live--;
    }
    if (d->data.vars) { free(d->data.vars); live--; }
    memset(d, 0, sizeof(*d));
}
stata_retcode ctools_data_load(ctools_filtered_data *d, int *v, size_t nv,
                               size_t s, size_t e, int flags) {
    (void)nv; assert(!v);
    if (++loads == load_at) return STATA_ERR_MEMORY;
    if (!s) s=1;
    if (!e) e=12;
    int marker = (flags & CTOOLS_LOAD_MARKER) != 0, selected[12], n=0;
    for (size_t i=s-1; i<e; i++) if (!marker || keep[i]) selected[n++]=(int)i;
    d->data.nobs=(size_t)n; d->data.nvars=marker ? 2 : 3;
    d->data.vars=calloc(d->data.nvars, sizeof(stata_variable)); assert(d->data.vars); live++;
    for (size_t j=0; j<d->data.nvars; j++) {
        stata_variable *col=&d->data.vars[j];
        if (j==1) {
            col->type=STATA_TYPE_STRING;
            col->data.str=calloc((size_t)n, sizeof(char *)); assert(col->data.str); live++;
            for (int i=0; i<n; i++) { col->data.str[i]=strdup(text[selected[i]]); assert(col->data.str[i]); live++; }
        } else {
            col->data.dbl=calloc((size_t)n, sizeof(double)); assert(col->data.dbl); live++;
            for (int i=0; i<n; i++) col->data.dbl[i]=(j==0 ? payload : keep)[selected[i]];
        }
    }
    return STATA_OK;
}
stata_retcode ctools_data_store(stata_data *d, size_t first) {
    stores++;
    for (size_t i=0; i<d->nobs; i++) {
        size_t row=first-1+i;
        payload[row]=d->vars[0].data.dbl[i];
        strcpy(text[row], d->vars[1].data.str[i]);
        if (d->nvars==3) keep[row]=d->vars[2].data.dbl[i];
        /* Fail after a real payload write, not before it. */
        if (stores==store_at || (restore_fail && stores==2)) return STATA_ERR_STATA_WRITE;
    }
    return STATA_OK;
}
/* These cases exercise unmarked draws. An unexpected marker read is a failure. */
stata_retcode ctools_data_select(ctools_filtered_data *d, size_t first, size_t last, int flags) {
    (void)d; (void)first; (void)last; (void)flags;
    abort();
}
stata_retcode ctools_sort_dispatch(stata_data *d,int *v,size_t n,sort_algorithm_t a) {
    (void)d; (void)v; (void)n; (void)a; abort();
}
stata_retcode ctools_apply_permutation(stata_data *d) { (void)d; abort(); }
#include "csample/csample_impl.c"
static void reset(void) {
    assert(live==0);
    for (int i=0;i<12;i++) { payload[i]=i+1; snprintf(text[i], sizeof(text[i]), "row%d", i+1); keep[i]=0; }
    compacted=-1; publishes=loads=stores=0;
    publish_at=load_at=store_at=restore_fail=0;
}
static void unchanged(void) {
    for (int i=0;i<12;i++) {
        char expected[16]; snprintf(expected,sizeof(expected),"row%d",i+1);
        assert(payload[i]==i+1 && !strcmp(text[i],expected));
    }
    assert(live==0);
}
int main(void) {
    host.nobs1=one; host.nobs2=twelve; host.nobs=twelve; host.nvars=three;
    host.isstrl=no; host.selobs=yes; host.scalsave=save;
    host.store=flag; host.safestore=flag; host.spouterr=message;
    /* One of the 12 rows: compaction keeps at most a tenth of the data */
    const char *args="3 0 count=1 seedhi=1 seedlo=2 skipif compact verbose";
    reset(); assert(csample_main(args)==0);
    int publications=publishes;
    assert(publications==16 && compacted==1 && payload[0]==12 && payload[1]==2);
    assert(!strcmp(text[0],"row12") && !strcmp(text[1],"row2") && live==0);
    for (int failure=1;failure<=publications;failure++) {
        reset(); publish_at=failure;
        assert(csample_main(args)==459);
        assert(stores==2);
        unchanged();
        reset(); assert(csample_main(args)==0); assert(compacted==1 && live==0);
    }
    for (int failure=1;failure<=11;failure++) {
        reset(); publish_at=failure;
        assert(csample_main("3 0 count=2 seedhi=1 seedlo=2 skipif")==459);
        unchanged();
        assert(stores==0);
        /* A subsequent draw has no retained buffers or failed command state. */
        reset(); assert(csample_main(args)==0); assert(compacted==1 && live==0);
    }
    for (int failure=1;failure<=2;failure++) {
        reset(); load_at=failure; assert(csample_main(args)==0);
        assert(compacted==0 && stores==0); unchanged();
    }
    reset(); store_at=1; assert(csample_main(args)==0);
    assert(compacted==0 && stores==2); unchanged();
    reset(); publish_at=1;
    assert(csample_main("3 0 count=6 seedhi=1 seedlo=2 skipif compact")==459);
    assert(stores==0); unchanged();
    puts("PASS csample compaction: read/store recovery, numeric/string payloads, scalar publication errors");
    return 0;
}
