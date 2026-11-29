/* cencode and cgroup report every failed scalar save. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#ifdef NDEBUG
#error These checks require assertions
#endif
#include <assert.h>
#include <string.h>
#include "ctools_types.h"
#include "ctools_parse.c"
#include "ctools_arena.c"
#include "ctools_hash.c"
#include "formats/ctools_dta_schema.c"
#include "cencode/cencode_impl.c"
#include "cgroup/cgroup_impl.c"
static ST_plugin host;
ST_plugin *_stata_=&host;
static int rows=3, fail_scalar, scalar_calls;
static char *input[]={"a","b","c"};
static double output[3];
static perm_idx_t map[]={1,2,3}, order[]={0,1,2};
static stata_variable col;
static ST_int one(void){return 1;}
static ST_int last(void){return rows;}
static ST_int vars(void){return 2;}
static ST_boolean isstring(ST_int v){return v==1;}
static ST_boolean islong(ST_int v){(void)v;return 0;}
static ST_boolean ismissing(ST_double x){return x>=host.missval;}
static ST_retcode message(char *s){(void)s;return 0;}
static ST_retcode scalar(char *s, double x){(void)s;(void)x;return ++scalar_calls==fail_scalar?459:0;}
static ST_retcode readstring(ST_int v,ST_int i,char *s){assert(v==1);strcpy(s,input[i-1]);return 0;}
static ST_retcode writevalue(ST_int v,ST_int i,double x){assert(v==2&&i>=1&&i<=rows);output[i-1]=x;return 0;}
static ST_retcode getmacro(char *n,char *s,ST_int size){(void)n;assert(size>9);strcpy(s,"1 7 1 b |");return 0;}
int ctools_get_max_threads(void){return 1;}
int ctools_io_strl_readable(int v,int i){(void)v;(void)i;abort();}
double ctools_timer_seconds(void){return 0;}
void ctools_filtered_data_init(ctools_filtered_data *d){memset(d,0,sizeof(*d));}
void ctools_filtered_data_free(ctools_filtered_data *d){(void)d;}
stata_retcode ctools_data_select(ctools_filtered_data *d,size_t a,size_t b,int f){(void)d;(void)a;(void)b;(void)f;abort();}
stata_retcode ctools_data_load(ctools_filtered_data *d,int *v,size_t n,size_t a,size_t b,int f){
    (void)v;(void)n;(void)a;(void)b;(void)f;
    col.type=STATA_TYPE_STRING;col.nobs=rows;col.data.str=input;
    d->data.vars=&col;d->data.nvars=1;d->data.nobs=rows;d->data.sort_order=order;d->obs_map=map;
    return STATA_OK;
}
stata_retcode ctools_sort_dispatch(stata_data *d,int *v,size_t n,sort_algorithm_t a){(void)d;(void)v;(void)n;(void)a;return STATA_OK;}
stata_retcode ctools_store_filtered_rowpar(double *v,size_t n,int j,perm_idx_t *m){
    for(size_t i=0;i<n;i++)writevalue(j,m[i],v[i]);return STATA_OK;
}
int main(void){
    host.nobs1=one;host.nobs2=last;host.nobs=last;host.nvars=vars;
    host.isstr=isstring;host.isstrl=islong;host.ismissing=ismissing;
    host.sdata=readstring;host.safestore=writevalue;host.store=writevalue;
    host.scalsave=scalar;host.spouterr=message;host.macuse=getmacro;host.missval=8.98846567431158e307;
    const char *args[]={"1 2", "1 2 stream", "1 2 stream labelmap=9", "1 2 stream labelmap=9 noextend"};
    for(int mode=0;mode<4;mode++)for(int shape=0;shape<3;shape++){
        rows=shape==0?0:3;input[0]=shape==1?"":"a";input[1]=shape==1?"":"b";input[2]=shape==1?"":"c";
        fail_scalar=scalar_calls=0;assert(cencode_main(args[mode])==0);
        int total=scalar_calls;assert(total>=10);
        for(int f=1;f<=total;f++){
            fail_scalar=f;scalar_calls=0;assert(cencode_main(args[mode])==459);
        }
        fail_scalar=scalar_calls=0;assert(cencode_main(args[mode])==0);
    }
    rows=3;input[0]="a";input[1]="b";input[2]="c";
    fail_scalar=1;scalar_calls=0;assert(cgroup_main("nkeys=1 out skipif")==459);
    fail_scalar=0;scalar_calls=0;assert(cgroup_main("nkeys=1 out skipif")==0);
    assert(output[0]==1&&output[1]==2&&output[2]==3);
    return 0;
}
