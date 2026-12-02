/* Frozen selection: original column count, range, failures and one-use state. */
/* ctools-test: own-includes */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "stplugin.h"
static ST_plugin host;
ST_plugin *_stata_=&host;
static int fail_alloc;
static void *sample_calloc(size_t n,size_t size) { return fail_alloc ? NULL : calloc(n,size); }
#define calloc sample_calloc
#include "ctools_sample.h"
#undef calloc
static int rows=8, columns=1, first=2, last=7, fail_store, writes, string_target;
static double out[8];
static ST_int nobs(void) { return rows; }
static ST_int begin(void) { return first; }
static ST_int end(void) { return last; }
static ST_int nvars(void) { return 1; }
static ST_boolean isstr(ST_int v) { (void)v; return string_target; }
static ST_boolean selected(ST_int i) { return columns==1 && i%2; }
static ST_retcode store(ST_int v,ST_int i,double value) {
    assert(v==1 && i>=1 && i<=8);
    if (++writes==fail_store) return 459;
    out[i-1]=value; return 0;
}
int main(void) {
    host.nobs=nobs; host.nobs1=begin; host.nobs2=end; host.nvars=nvars;
    host.isstr=isstr; host.selobs=selected; host.safestore=store;
    ctools_sample sample={0};
    assert(ctools_sample_store(&sample)==198);
    assert(ctools_sample_capture(&sample)==0);
    columns=3; assert(ctools_sample_store(&sample)==0);
    for (int i=1;i<=8;i++) assert(out[i-1]==(i>=2 && i<=7 && i%2));
    assert(!sample.ready && !sample.selected && ctools_sample_store(&sample)==198);
    for (int fault=1;fault<=8;fault++) {
        columns=1; writes=0; fail_store=fault;
        assert(ctools_sample_capture(&sample)==0);
        assert(ctools_sample_store(&sample)==459);
        assert(!sample.ready && !sample.selected);
    }
    fail_store=0; fail_alloc=1;
    assert(ctools_sample_capture(&sample)==920 && !sample.ready);
    fail_alloc=0; assert(ctools_sample_capture(&sample)==0);
    rows=7; assert(ctools_sample_store(&sample)==198 && !sample.ready); rows=8;
    assert(ctools_sample_capture(&sample)==0); string_target=1;
    assert(ctools_sample_store(&sample)==198 && !sample.ready); string_target=0;
    first=1; last=0; rows=0;
    assert(ctools_sample_capture(&sample)==0 && ctools_sample_store(&sample)==0);
    ST_int interrupted=1;
    host.stopflag=&interrupted; rows=last=8192; first=1;
    assert(ctools_sample_capture(&sample)==1 && !sample.ready && !sample.selected);
    host.stopflag=NULL;
    ctools_sample_clear(&sample); ctools_sample_clear(&sample);
    puts("PASS frozen selection: ranges, original state, allocation/store errors, stale state");
    return 0;
}
