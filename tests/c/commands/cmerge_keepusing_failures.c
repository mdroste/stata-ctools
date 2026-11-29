/* cmerge's keepusing writer reports read and store failures and can be rerun. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#ifdef NDEBUG
#error These checks require assertions
#endif
#include <assert.h>
#include <string.h>
#include "cmerge/cmerge_io.c"
cmerge_using_cache_t g_using_cache;
static ST_plugin spi;
ST_plugin *_stata_ = &spi;
static int fail_read, fail_store, calls;
static ST_retcode readnum(ST_int v, ST_int i, ST_double *out) {
    (void)v; calls++;
    if (i == fail_read) return 459;
    *out = 0; return 0;
}
static ST_retcode store(ST_int v, ST_int i, ST_double x) {
    (void)v; (void)x; calls++; return i == fail_store ? 459 : 0;
}
static ST_retcode readstr(ST_int v, ST_int i, char *out) {
    double d; int rc = readnum(v,i,&d); if (!rc) strcpy(out, ""); return rc;
}
static ST_retcode strstore(ST_int v, ST_int i, char *s) { (void)s; return store(v,i,0); }
static ST_boolean missing(ST_double x) { return x >= spi.missval; }
int main(void) {
    spi.safevdata = readnum; spi.vdata = readnum; spi.safestore = store;
    spi.sdata = readstr; spi.sstore = strstore; spi.missval = 8.98846567431158e307;
    spi.ismissing = missing;
    double nums[] = {1,2,3}; char *strs[] = {"a","b","c"};
    stata_variable column = {0}; column.nobs = 3;
    g_using_cache.keepusing.data.vars = &column;
    cmerge_output_spec_t specs[3] = {0};
    for (int i=0;i<3;i++) { specs[i].using_sorted_row=i; specs[i].merge_result=MERGE_RESULT_BOTH; }
    for (int string=0;string<2;string++) {
        column.type=string ? STATA_TYPE_STRING : STATA_TYPE_DOUBLE;
        if (string) column.data.str=strs; else column.data.dbl=nums;
        for (int read=0;read<2;read++) for (int row=1;row<=3;row++) {
            cmerge_keepusing_write_args_t a = {0};
            a.dest_idx=1; a.output_nobs=3; a.specs=specs;
            a.is_shared=read; a.replace_mode=1;
            fail_read=read ? row : 0; fail_store=read ? 0 : row; calls=0;
            assert(cmerge_write_keepusing_var_thread(&a) != NULL);
            assert(!a.success && a.error == 459);
            fail_read=fail_store=0;
            assert(cmerge_write_keepusing_var_thread(&a) == NULL && a.success && !a.error);
        }
    }
    return 0;
}
