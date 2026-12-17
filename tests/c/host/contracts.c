/* Plugin runtime contracts: command cleanup, parsing, allocation and linear algebra. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include <assert.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "stplugin.h"
#include "ctools_config.h"
#include "ctools_parse.h"
#include "ctools_runtime.h"
#include "ctools_types.h"
#include "ctools_ols.h"
static ST_plugin mock;
ST_plugin *_stata_ = &mock;
static int freed[64];
void cmerge_cleanup_cache(void) { freed[CTOOLS_CMD_CMERGE]++; }
void cimport_cleanup_cache(void) { freed[CTOOLS_CMD_CIMPORT]++; }
void cio_cleanup(void) { freed[CTOOLS_CMD_CIO]++; }
void csplit_cleanup_cache(void) { freed[CTOOLS_CMD_CSPLIT]++; }
void crangejoin_cleanup_cache(void) { freed[CTOOLS_CMD_CRANGEJOIN]++; }
void creghdfe_cleanup_state(void) { freed[CTOOLS_CMD_CREGHDFE]++; }
void civreghdfe_cleanup_state(void) { freed[CTOOLS_CMD_CIVREGHDFE]++; }
void cppmlhdfe_cleanup_state(void) { freed[CTOOLS_CMD_CPPMLHDFE]++; }
void cexport_cleanup_state(void) { freed[CTOOLS_CMD_CEXPORT]++; }
void cwinsor_cleanup_state(void) { freed[CTOOLS_CMD_CWINSOR]++; }
void csort_cleanup_state(void) { freed[CTOOLS_CMD_CSORT]++; }
static const ctools_command_descriptor merge={"cmerge",CTOOLS_CMD_CMERGE,NULL,cmerge_cleanup_cache};
static const ctools_command_descriptor import={"cimport",CTOOLS_CMD_CIMPORT,NULL,cimport_cleanup_cache};
static const ctools_command_descriptor io={"cio",CTOOLS_CMD_CIO,NULL,cio_cleanup};
static const ctools_command_descriptor join={"crangejoin",CTOOLS_CMD_CRANGEJOIN,NULL,crangejoin_cleanup_cache};
static const ctools_command_descriptor winsor={"cwinsor",CTOOLS_CMD_CWINSOR,NULL,cwinsor_cleanup_state};
static const ctools_command_descriptor sorter={"csort",CTOOLS_CMD_CSORT,NULL,csort_cleanup_state};
void cencode_cleanup_state(void) { freed[CTOOLS_CMD_CENCODE]++; }
void cdecode_cleanup_state(void) { freed[CTOOLS_CMD_CDECODE]++; }
static const ctools_command_descriptor encoder={"cencode",CTOOLS_CMD_CENCODE,NULL,cencode_cleanup_state};
void cstatsby_cleanup_state(void) { freed[CTOOLS_CMD_CSTATSBY]++; }
static const ctools_command_descriptor statsby={"cstatsby",CTOOLS_CMD_CSTATSBY,NULL,cstatsby_cleanup_state};
static const ctools_command_descriptor decoder={"cdecode",CTOOLS_CMD_CDECODE,NULL,cdecode_cleanup_state};
static void invoke(const ctools_command_descriptor *d,const char *phase,int rc) {
 assert(ctools_command_begin(d,phase)==0); ctools_command_finish(rc);
}
static void lifecycle(void) {
 invoke(&merge,"load_using",0); invoke(&merge,"plan",0); invoke(&merge,"execute",0);
 assert(freed[CTOOLS_CMD_CMERGE]==0); // execute keeps its undo copy for commit or rollback
 invoke(&merge,"commit",0);
 assert(freed[CTOOLS_CMD_CMERGE]==1);
 invoke(&merge,"load_using",0); invoke(&merge,"plan",0); invoke(&merge,"execute",0);
 invoke(&merge,"rollback",0);
 assert(freed[CTOOLS_CMD_CMERGE]==2);
 invoke(&merge,"load_using",0); assert(ctools_command_begin(&merge,"execute")==198);
 assert(freed[CTOOLS_CMD_CMERGE]==3); // execute requires plan
 invoke(&merge,"load_using",0); invoke(&import,"scan",0); invoke(&merge,"load_using",0);
 assert(freed[CTOOLS_CMD_CIMPORT]==1); // Regression: A -> B -> A.
 invoke(&import,"scan",0); invoke(&io,"scan",0);
 assert(freed[CTOOLS_CMD_CIMPORT]==2); // A -> B -> C, distinct CSV and generic IO.
 invoke(&io,"column 1",0); invoke(&io,"load",0); invoke(&io,"blob 1 1 0",459);
 assert(freed[CTOOLS_CMD_CIO]==1);
 assert(ctools_command_begin(&io,"column 1")==198);
 invoke(&io,"scanrange",0); invoke(&io,"column 1",0); invoke(&io,"load",0);
 invoke(&io,"scanfirsttab",0); invoke(&io,"column 1",0); invoke(&io,"load",0);
 ctools_command_reset();
 assert(freed[CTOOLS_CMD_CIO]==3);
 invoke(&join,"using 1",0); invoke(&join,"prepare 1",920);
 assert(ctools_command_begin(&join,"write")==198);
 invoke(&join,"using 1",0); invoke(&join,"prepare 1",0); invoke(&join,"write",0);
 invoke(&import,"scan",459); assert(ctools_command_begin(&import,"blob 1")==198);
 invoke(&import,"scan",0); invoke(&import,"scan",0); // Interrupted/restarted scan frees old state.
 int count=freed[CTOOLS_CMD_CIMPORT];
 ctools_command_reset(); ctools_command_reset(); assert(freed[CTOOLS_CMD_CIMPORT]==count+1);
 invoke(&import,"scan",0); assert(ctools_command_begin(NULL,"")==198);
 assert(freed[CTOOLS_CMD_CIMPORT]==count+2);
 // crangejoin write keeps the master copy for rollback or clear; cwinsor keeps
 // an in-place undo copy until commit or rollback, or until another command.
 int joins=freed[CTOOLS_CMD_CRANGEJOIN], winsors=freed[CTOOLS_CMD_CWINSOR];
 invoke(&join,"using 1",0); invoke(&join,"prepare 1",0); invoke(&join,"write",0);
 assert(freed[CTOOLS_CMD_CRANGEJOIN]==joins);
 invoke(&join,"rollback",0); assert(freed[CTOOLS_CMD_CRANGEJOIN]==joins+1);
 invoke(&winsor,"1 0 1 undo",0); assert(freed[CTOOLS_CMD_CWINSOR]==winsors);
 invoke(&winsor,"commit",0); assert(freed[CTOOLS_CMD_CWINSOR]==winsors+1);
 invoke(&winsor,"1 0 1 undo",0); invoke(&winsor,"rollback",0);
 assert(freed[CTOOLS_CMD_CWINSOR]==winsors+2);
 invoke(&winsor,"1 0 1 undo",0); invoke(&join,"using 1",0);
 assert(freed[CTOOLS_CMD_CWINSOR]==winsors+3);
 ctools_command_reset();
 assert(ctools_command_begin(&winsor,"apply")==198);
 winsors=freed[CTOOLS_CMD_CWINSOR];
 invoke(&winsor,"1 0 1 deferbounds undo",0);
 invoke(&winsor,"apply",0);
 assert(freed[CTOOLS_CMD_CWINSOR]==winsors);
 invoke(&winsor,"rollback",0);
 assert(freed[CTOOLS_CMD_CWINSOR]==winsors+1);
 invoke(&winsor,"1 0 1 deferbounds",0); invoke(&winsor,"apply",0);
 assert(ctools_command_begin(&winsor,"apply")==198);
 invoke(&winsor,"1 0 1 deferbounds",0); invoke(&winsor,"apply",459);
 assert(ctools_command_begin(&winsor,"apply")==198);
 // csort hold keeps the sorted observations for put; put, a failed put or
 // any other call frees them, and put needs a hold just before it.
 ctools_command_reset();
 int sorts=freed[CTOOLS_CMD_CSORT];
 invoke(&sorter,"hold keyslocal",0); assert(freed[CTOOLS_CMD_CSORT]==sorts);
 invoke(&sorter,"put",0); assert(freed[CTOOLS_CMD_CSORT]==sorts+1);
 assert(ctools_command_begin(&sorter,"put")==198);
 invoke(&sorter,"hold keyslocal",0); invoke(&sorter,"put",459);
 assert(freed[CTOOLS_CMD_CSORT]==sorts+2);
 invoke(&sorter,"hold keyslocal",0); invoke(&merge,"load_using",0);
 assert(freed[CTOOLS_CMD_CSORT]==sorts+3);
 assert(ctools_command_begin(&sorter,"put")==198);
 invoke(&sorter,"hold keyslocal",0); invoke(&sorter,"keyslocal",0);
 assert(ctools_command_begin(&sorter,"put")==198);
 // cstatsby plan keeps the groups and results for rows (any number of
 // calls) and store; store, a failure or any other call frees them, and rows
 // and store need a plan.
 ctools_command_reset();
 int stats=freed[CTOOLS_CMD_CSTATSBY];
 invoke(&statsby,"plan nby=1",0); invoke(&statsby,"rows",0); invoke(&statsby,"rows",0);
 assert(freed[CTOOLS_CMD_CSTATSBY]==stats);
 invoke(&statsby,"store",0); assert(freed[CTOOLS_CMD_CSTATSBY]==stats+1);
 assert(ctools_command_begin(&statsby,"rows")==198);
 assert(ctools_command_begin(&statsby,"store")==198);
 invoke(&statsby,"plan nby=1",0); invoke(&statsby,"rows",459);
 assert(ctools_command_begin(&statsby,"store")==198);
 stats=freed[CTOOLS_CMD_CSTATSBY];
 invoke(&statsby,"plan nby=1",0); invoke(&merge,"load_using",0);
 assert(freed[CTOOLS_CMD_CSTATSBY]==stats+1);
 assert(ctools_command_begin(&statsby,"store")==198);
 invoke(&statsby,"plan nby=1",0); invoke(&statsby,"discard",0);
 assert(ctools_command_begin(&statsby,"store")==198);
 // Qualifier snapshots are consumed once and invalidated by every other call.
 ctools_command_reset();
 invoke(&encoder,"sample",0); invoke(&encoder,"sample_store",0);
 assert(ctools_command_begin(&encoder,"sample_store")==198);
 invoke(&decoder,"sample",0); invoke(&decoder,"sample_store",459);
 assert(ctools_command_begin(&decoder,"sample_store")==198);
 invoke(&encoder,"sample",0); invoke(&decoder,"sample",0);
 assert(ctools_command_begin(&encoder,"sample_store")==198);
 invoke(&encoder,"sample",0); invoke(&encoder,"v3",0);
 assert(ctools_command_begin(&encoder,"sample_store")==198);
 invoke(&decoder,"sample",920);
 assert(ctools_command_begin(&decoder,"sample_store")==198);
}
static void parsing(void) {
 char b[32]="untouched";int n=47;uint64_t u=47;double d=47;
 assert(ctools_parse_bool_option("notverbose verbose","verbose"));
 assert(!ctools_parse_bool_option("notverbose","verbose"));
 assert(ctools_parse_string_option("nolabel=wrong label=right","label",b,sizeof b)==1&&!strcmp(b,"right"));
 assert(ctools_parse_string_option("label=\"with spaces\"","label",b,sizeof b)==1&&!strcmp(b,"with spaces"));
 assert(ctools_parse_string_option("label=\"unterminated","label",b,sizeof b)==-1);
 assert(ctools_parse_string_option("label=x label=y","label",b,sizeof b)==-1);
 assert(ctools_parse_string_option("label=1234","label",b,4)==-1);
 assert(ctools_parse_int_option("n=2147483647","n",&n)==1&&n==INT_MAX);
 assert(ctools_parse_int_option("n=-2147483648","n",&n)==1&&n==INT_MIN);
 for(size_t i=0;i<6;i++){
  const char *bad[]={"n=2147483648","n=-2147483649","n=1x","n=","n","n=1 n=2"};
  n=47;assert(ctools_parse_int_option(bad[i],"n",&n)==-1&&n==47);
 }
 assert(ctools_parse_int_option("other=3","n",&n)==0&&n==47);
 assert(ctools_parse_u64_option("n=18446744073709551615","n",&u)==1&&u==UINT64_MAX);
 assert(ctools_parse_u64_option("n=18446744073709551616","n",&u)==-1);
 assert(ctools_parse_u64_option("n=-1","n",&u)==-1);
 assert(ctools_parse_double_checked("d=nan","d",&d)==-1&&d==47);
 assert(ctools_parse_double_checked("d=1e999","d",&d)==-1);
 assert(ctools_parse_double_checked("d=1.5junk","d",&d)==-1);
 assert(ctools_parse_seed_option("seedhi=2147483647 seedlo=2147483647",&u)==1&&u==((UINT64_C(1)<<62)-1));
 assert(ctools_parse_seed_option("seedhi=1",&u)==-1);
 assert(ctools_parse_seed_option("seedhi=2147483648 seedlo=0",&u)==-1);
 const char *p=" \t2147483648",*saved=p;assert(ctools_parse_next_int(&p,&n)==-1&&p==saved);
 const char bounded[]={'a','=','1',' ','b'};ctools_arg_cursor c;ctools_arg_token t;
 ctools_args_init(&c,bounded,3);assert(ctools_args_next(&c,&t)==1&&t.length==3);assert(ctools_args_next(&c,&t)==0);
}
/* Model Windows allocator separation on every host: a wrong deallocator aborts.
 * Real Windows builds use _aligned_free through the same explicit storage mode. */
static void *aligned[32];static int live;
static void *alloc_aligned(size_t n) {void *p=ctools_cacheline_alloc(n);assert(p);aligned[live++]=p;return p;}
static void release_aligned(void *p) {if(!p)return;int found=0;for(int i=0;i<live;i++)if(aligned[i]==p){aligned[i]=aligned[--live];found=1;break;}assert(found);ctools_aligned_free(p);}
static void release_heap(void *p) {for(int i=0;i<live;i++)assert(aligned[i]!=p);free(p);}
#define ctools_aligned_free release_aligned
#define free release_heap
#include "ctools_types.c"
#include "ctools_platform.c"
#undef free
#undef ctools_aligned_free
static void ownership(void) {
 for(int stage=0;stage<5;stage++){
  stata_data d={.nobs=2,.nvars=2};
  if(stage>=1)d.sort_order=alloc_aligned(2*sizeof(perm_idx_t));
  if(stage>=2){d.vars=alloc_aligned(2*sizeof(stata_variable));memset(d.vars,0,2*sizeof(stata_variable));}
  if(stage>=3){stata_variable *v=d.vars;v->nobs=2;v->data.dbl=alloc_aligned(2*sizeof(double));}
  if(stage>=4){stata_variable *v=d.vars+1;v->type=STATA_TYPE_STRING;v->nobs=2;v->buffer_storage=CTOOLS_BUFFER_HEAP;v->string_storage=CTOOLS_STRINGS_BORROWED;v->data.str=calloc(2,sizeof(char*));v->data.str[0]="borrowed";v->data.str[1]="literal";}
  stata_data_free(&d);stata_data_free(&d);assert(live==0&&!d.vars&&!d.sort_order);
 }
 char *owner=strdup("survives"); char *view[]={owner};
 stata_variable v={.type=STATA_TYPE_STRING,.nobs=1,.data.str=view,.buffer_storage=CTOOLS_BUFFER_BORROWED,.string_storage=CTOOLS_STRINGS_BORROWED};
 perm_idx_t order[]={0};stata_data view_data={.nobs=1,.nvars=1,.vars=&v,.sort_order=order};
 assert(ctools_apply_permutation(&view_data)==STATA_ERR_UNSUPPORTED_TYPE);
 stata_variable_free(&v);assert(!strcmp(owner,"survives"));free(owner);
}
int main(void) {
 lifecycle();parsing();ownership();
 int rank=41;assert(ctools_cholesky(NULL,0)==STATA_OK);
 assert(ctools_invsym(NULL,0,NULL,&rank)==STATA_OK&&rank==0);
 /* ctools_invert_from_cholesky reads L completely before it writes inv, so
  * L == inv (the in-place call several estimators make) gives the
  * out-of-place result bit for bit */
 for(int n=1;n<=17;n+=(n==1?2:14)){
  double *A=malloc((size_t)n*n*sizeof*A),*L=malloc((size_t)n*n*sizeof*L),*out=malloc((size_t)n*n*sizeof*out);
  assert(A&&L&&out);
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)A[i*n+j]=(i==j?n+1.0:0.0)+1.0/(1.0+i+j);
  memcpy(L,A,(size_t)n*n*sizeof*L);
  assert(ctools_cholesky(L,n)==STATA_OK);
  assert(ctools_invert_from_cholesky(L,n,out)==STATA_OK);
  assert(ctools_invert_from_cholesky(L,n,L)==STATA_OK);
  assert(!memcmp(L,out,(size_t)n*n*sizeof*L));
  free(A);free(L);free(out);
 }
 /* invsym in the given order (Mata's invsym(A, 1..K)) zeroes the later of
  * two nearly collinear columns; pivoting on the largest diagonal zeroes the
  * one with the smaller diagonal */
 {
  double A[]={1,1-1e-12,1-1e-12,1+1e-10},inv[4];
  assert(ctools_invsym_ordered(A,2,inv,&rank)==STATA_OK&&rank==1&&inv[0]==1&&inv[3]==0);
  assert(ctools_invsym(A,2,inv,&rank)==STATA_OK&&rank==1&&inv[0]==0&&inv[3]!=0);
 }
 double bad[]={1,2,2,1}, b[]={1,1}, x[]={41,42};
 assert(ctools_solve_cholesky(NULL,b,2,x)==STATA_ERR_INVALID_INPUT);
 assert(ctools_solve_cholesky(bad,b,2,x)==STATA_ERR_SINGULAR);
 assert(x[0]==41&&x[1]==42);
 assert(ctools_spi_status(1,STATA_ERR_STATA_READ)==STATA_ERR_CANCELLED);
 assert(ctools_spi_status(459,STATA_ERR_STATA_WRITE)==STATA_ERR_STATA_WRITE);
 assert(ctools_stata_rc(STATA_ERR_MEMORY)==920);
 assert(ctools_stata_rc(STATA_ERR_INVALID_INPUT)==198);
 assert(ctools_stata_rc(STATA_ERR_STATA_READ)==459);
 assert(ctools_stata_rc(STATA_ERR_STATA_WRITE)==459);
 assert(ctools_stata_rc(STATA_ERR_CANCELLED)==1);
 assert(ctools_stata_rc(STATA_ERR_UNSUPPORTED_TYPE)==109);
 puts("PASS parser, lifecycle, partial ownership, allocator pairing, and status contracts");
}
