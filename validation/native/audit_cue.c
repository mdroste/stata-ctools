/* November audit IV-18: deterministic CUE warning and singular-final-V paths. */
#include <assert.h>
#include <math.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#endif
#include "stplugin.h"
static ST_plugin mock;
ST_plugin *_stata_=&mock;
#include "ctools_matrix.c"
#include "ctools_ols.c"
#include "ctools_hdfe_utils.c"
#include "ctools_spi.c"
#include "civreghdfe/civreghdfe_matrix.c"
#include "civreghdfe/civreghdfe_tests.c"
#include "civreghdfe/civreghdfe_vce.c"
#include "civreghdfe/civreghdfe_ffirst.c"
#include "ctools_conley.c"
#include "cgeonear/cgeo_math.c"
#include "civreghdfe/civreghdfe_omega.c"
#include "civreghdfe/civreghdfe_estimate.c"
static int warnings;
static int message(char *s) { if(strstr(s,"iteration limit")) warnings++; return 0; }
int main(void) {
 mock.spouterr=message; mock.spoutsml=message;
 double y[]={1,3,2,5},x[]={1,2,3,4},z[]={1,2,3,4},zx[]={30};
 double initial[]={0},beta[1],resid[4],V[]={123};
 civ_omega om={.N=4,.N_eff=4,.kind=CIV_OMEGA_ROBUST};
 IVEstContext ctx={.N=4,.K_iv=1,.K_total=1,.X_all=x,.Z=z,.ZtX=zx,.om=&om,.report=1};
 assert(ivest_compute_cue(&ctx,y,initial,beta,resid,0,1e-10,V)==0);
 assert(warnings==1 && V[0]>0 && V[0]!=123);
 ctx.report=0; warnings=0;
 assert(ivest_compute_cue(&ctx,y,initial,beta,resid,0,1e-10,V)==0);
 assert(warnings==0); /* workers cannot call SPI */
 /* Perfect residuals make final moment covariance singular. */
 initial[0]=1; V[0]=123;
 assert(ivest_compute_cue(&ctx,x,initial,beta,resid,0,1e-10,V)==498);
 assert(V[0]==123);
 /* An invertible moment covariance with singular X'ZWZX is also an error. */
 initial[0]=0; zx[0]=0; V[0]=123;
 assert(ivest_compute_cue(&ctx,y,initial,beta,resid,0,1e-10,V)==498);
 assert(V[0]==123);
 zx[0]=30;
 assert(ivest_compute_cue(&ctx,y,initial,beta,resid,100,1e-10,V)==0);
 assert(isfinite(beta[0]) && V[0]>0);
 return 0;
}
