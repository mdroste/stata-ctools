/* csort's streamed permutation under read, write, validation, width, Break and
 * restore failures. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#ifdef NDEBUG
#error These checks require assertions
#endif
#include <assert.h>
#include <stdatomic.h>
#include "csort/csort_stream.c"
static ST_plugin spi;
ST_plugin *_stata_ = &spi;
static double numbers[4][65];
static char strings[2][65][16];
static int fail_var, fail_row, fail_write, status=459;
static int undo_trap; /* writes to var 1 fail once it was written in full */
static atomic_int read_count, store_count;
int ctools_get_max_threads(void) { return 2; }
double ctools_timer_seconds(void) { return 0; }
/* The transfer entry point under test must not call the key-loader/sorter. */
void stata_data_init(stata_data *d) { (void)d; abort(); }
void ctools_filtered_data_init(ctools_filtered_data *d) { (void)d; abort(); }
void ctools_filtered_data_free(ctools_filtered_data *d) { (void)d; abort(); }
stata_retcode ctools_data_load(ctools_filtered_data *d,int *v,size_t n,size_t a,size_t b,int f) {
    (void)d;(void)v;(void)n;(void)a;(void)b;(void)f;abort();
}
stata_retcode ctools_sort_dispatch(stata_data *d,int *v,size_t n,sort_algorithm_t a) {
    (void)d;(void)v;(void)n;(void)a;abort();
}
stata_retcode ctools_apply_permutation(stata_data *d) { (void)d;abort(); }
stata_retcode ctools_store_filtered(double *v,size_t n,int j,perm_idx_t *m) {
    (void)v;(void)n;(void)j;(void)m;abort();
}
stata_retcode ctools_store_filtered_str(char **v,size_t n,int j,perm_idx_t *m) {
    (void)v;(void)n;(void)j;(void)m;abort();
}
static ST_boolean isstr(ST_int v) { return v>=5; }
static ST_retcode getnum(ST_int v,ST_int i,double *out) {
    atomic_fetch_add(&read_count,1);
    if (!fail_write && v==fail_var && i==fail_row) return status;
    *out=numbers[v-1][i-1]; return 0;
}
static ST_retcode putnum(ST_int v,ST_int i,double x) {
    int n=atomic_fetch_add(&store_count,1)+1;
    if (undo_trap && v==1 && n>33) return status;
    if (fail_write && v==fail_var && i==fail_row) return status;
    numbers[v-1][i-1]=x; return 0;
}
static ST_retcode getstr(ST_int v,ST_int i,char *out) {
    atomic_fetch_add(&read_count,1);
    if (!fail_write && v==fail_var && i==fail_row) return status;
    strcpy(out,strings[v-5][i-1]); return 0;
}
static ST_retcode putstr(ST_int v,ST_int i,char *s) {
    atomic_fetch_add(&store_count,1);
    if (fail_write && v==fail_var && i==fail_row) return status;
    strcpy(strings[v-5][i-1],s); return 0;
}
static void reset_data(void) {
    for(int v=0;v<4;v++) for(int i=0;i<65;i++) numbers[v][i]=v*100+i+1;
    for(int v=0;v<2;v++) for(int i=0;i<65;i++) snprintf(strings[v][i],16,"%d:%d",v,i+1);
    atomic_store(&read_count,0); atomic_store(&store_count,0);
}
/* A failed pass leaves every variable in its original rows. */
static void assert_original(void) {
    for(int v=0;v<4;v++) for(int i=0;i<65;i++) assert(numbers[v][i]==v*100+i+1);
    for(int v=0;v<2;v++) for(int i=0;i<65;i++) {
        char expected[16];snprintf(expected,16,"%d:%d",v,i+1);
        assert(!strcmp(strings[v][i],expected));
    }
}
static atomic_int undo_messages;
static ST_retcode message(char *s) {
    if (strstr(s,"could not be fully restored")) atomic_fetch_add(&undo_messages,1);
    return 0;
}
int main(void) {
    spi.isstr=isstr; spi.safevdata=getnum; spi.safestore=putnum;
    spi.sdata=getstr; spi.sstore=putstr;
    int vars[]={1,2,3,4,5,6}, widths[]={0,0,0,0,15,15};
    perm_idx_t perm[33],map[33];
    for(int i=0;i<33;i++) {perm[i]=32-i;map[i]=2*i+1;}
    const int rows[]={1,33,65};
    for(int batch=1;batch<=2;batch++) {
        for(int v=1;v<=6;v++) for(int w=0;w<2;w++) for(int r=0;r<3;r++) {
            reset_data(); fail_var=v;fail_row=rows[r];fail_write=w;
            stata_retcode rc=csort_stream_apply_permutation(perm,33,vars,6,map,0,batch,widths,NULL);
            assert(rc == (w ? STATA_ERR_STATA_WRITE : STATA_ERR_STATA_READ));
            assert_original();
        }
        /* The validation hook: variable v fails after k sorted rows */
        fail_var=0;
        for(int v=1;v<=6;v++) for(int k=0;k<33;k+=16) {
            reset_data(); csort_stream_set_fault(v,(size_t)k);
            assert(csort_stream_apply_permutation(perm,33,vars,6,map,0,batch,widths,NULL)==STATA_ERR_STATA_WRITE);
            csort_stream_set_fault(0,0);
            assert_original();
        }
        reset_data();fail_var=0;
        assert(csort_stream_apply_permutation(perm,33,vars,6,map,0,batch,widths,NULL)==STATA_OK);
        for(int v=0;v<4;v++) for(int i=0;i<65;i++)
            assert(numbers[v][i] == v*100 + (i%2 ? i+1 : 65-i));
        for(int v=0;v<2;v++) for(int i=0;i<65;i++) {
            char expected[16];snprintf(expected,16,"%d:%d",v,i%2 ? i+1 : 65-i);
            assert(!strcmp(strings[v][i],expected));
        }
    }
    reset_data();fail_var=5;fail_row=33;fail_write=0;
    assert(csort_stream_apply_permutation(perm,33,vars,6,map,0,1,NULL,NULL)!=STATA_OK);
    assert(atomic_load(&store_count)==0); /* Width preflight failed before writing. */
    reset_data();fail_var=1;fail_row=1;fail_write=0;status=1;
    assert(csort_stream_apply_permutation(perm,33,vars,6,map,0,1,widths,NULL)==STATA_ERR_CANCELLED);
    assert_original();
    /* A restore that fails as well is reported; the error stays the first one.
       Var 6 fails after var 1 was written in full, and var 1 cannot be put back. */
    spi.spouterr=message; status=459;
    reset_data();fail_var=0;undo_trap=1;
    csort_stream_set_fault(6,16);
    assert(csort_stream_apply_permutation(perm,33,vars,6,map,0,1,widths,NULL)==STATA_ERR_STATA_WRITE);
    csort_stream_set_fault(0,0);
    undo_trap=0;
    assert(atomic_load(&undo_messages)>0);
    return 0;
}
