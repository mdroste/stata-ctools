* Regression tests for the November 28 estimator audit.
gettoken __case 0 : 0
if "`__case'" == "" local __case "estimator_audit"
if "`__case'" == "estimator_audit" {
do "validation/support/validate_setup.do"
set seed 28112026
set varabbrev on
sysuse auto, clear
clonevar original_turn = turn
quietly creghdfe price weight, absorb(original_turn)
matrix reference = e(b)
quietly creghdfe price weight, absorb(turn=turn, replace)
assert mreldif(reference,e(b)) < 1e-10
test_pass "REG-01 output also used as input"
sysuse auto, clear
gen double myfe=12345
label var myfe "original label"
local oldk=c(k)
capture creghdfe price weight, absorb(myfe=make, replace)
assert _rc != 0
assert myfe == 12345
assert c(k)==`oldk'
local lab : variable label myfe
assert "`lab'"=="original label"
foreach fault in outputs post {
  foreach mode in "" fast {
    global CTOOLS_creghdfe_fault `fault'
    capture creghdfe price weight, absorb(myfe=turn, replace) resid `mode'
    local rc=_rc
    global CTOOLS_creghdfe_fault
    assert `rc'==1
    assert myfe==12345
    assert c(k)==`oldk'
}
}
test_pass "REG-02 transactional replacements on all failure stages"
quietly creghdfe price weight, absorb(turn)
confirm matrix r(table)
quietly creghdfe
confirm matrix r(table)
test_pass "REG-05 fit and replay retain coefficient table"
quietly creghdfe price, absorb(turn) noconstant
capture confirm matrix e(b)
assert _rc!=0
test_pass "REG-06 no phantom constant"
sysuse auto, clear
gen double huge=price*1e200
capture creghdfe huge weight, absorb(turn)
assert _rc==498
test_pass "REG-08 rejects overflowing sums of squares"
sysuse auto, clear
gen double lat=100
gen double lon=10
capture creghdfe price weight, absorb(turn) vce(conley, latitude(lat) longitude(lon) cutoff(10))
assert _rc==198
test_pass "REG-09 invalid latitude"
clear
set obs 2000
set seed 28112026
gen long id=ceil(_n/10)
gen long firm=cond(mod(_n,10)==0,mod(id,17),mod(id,20))
gen double x=rnormal()+id/20
gen double y=x+rnormal()+id/10+firm
quietly creghdfe y x, absorb(id firm)
scalar expected=_b[x]
capture noisily creghdfe y x, absorb(id firm) transform(kaczmarz)
local rc=_rc
assert inlist(`rc',0,430)
if !`rc' assert abs(_b[x]-expected)<1e-6
quietly chdfe y x, absorb(id firm) gen(ref_)
capture noisily chdfe y x, absorb(id firm) gen(got_) transform(kaczmarz)
local rc=_rc
assert inlist(`rc',0,430)
if !`rc' {
    assert abs(got_y-ref_y)<1e-6
    assert abs(got_x-ref_x)<1e-6
}
test_pass "HDFE-01 nonsymmetric projection cannot falsely converge"
gen double x_keep=123
gen double y_old=456
quietly chdfe y x, absorb(id firm) clear keepvars(x_keep y_old)
assert x_keep==123 & y_old==456
test_pass "HDFE-02 exact destination drops"
clear
set obs 3000
set seed 28112026
gen double z1=rnormal()
gen double z2=rnormal()
gen double u=rnormal()
gen double x=.7*z1+.4*z2+u
gen double y=2*x+.6*u+rnormal()
foreach method in liml "gmm2s robust" "cue robust" robust {
    quietly civreghdfe y (x=z1 z2), `method' ffirst
    scalar bx=_b[x]
    scalar jj=e(j)
    scalar ff=e(F_first1)
    scalar pr=e(partial_r2_1)
    scalar lam=e(lambda)
    matrix main_S=e(S)
    capture confirm matrix e(W)
    local have_W=(_rc==0)
    if `have_W' matrix main_W=e(W)
    foreach shift in 2000 10000 {
        replace x=x+`shift'
        replace z1=z1+`shift'
        replace z2=z2+`shift'
        quietly civreghdfe y (x=z1 z2), `method' ffirst
        assert abs(_b[x]-bx)<1e-6
        assert abs(e(j)-jj)<1e-5
        assert abs(e(F_first1)-ff)<1e-4
        assert abs(e(partial_r2_1)-pr)<1e-7
        if "`method'"=="liml" assert abs(e(lambda)-lam)<1e-8
        matrix coordinates=(1,0,`shift' \ 0,1,`shift' \ 0,0,1)
        matrix expected_S=coordinates*main_S*coordinates'
        assert mreldif(expected_S,e(S))<1e-7
        if `have_W' {
            matrix inverse=inv(coordinates)
            matrix expected_W=inverse'*main_W*inverse
            assert mreldif(expected_W,e(W))<1e-7
        }
        confirm matrix r(table)
        replace x=x-`shift'
        replace z1=z1-`shift'
        replace z2=z2-`shift'
    }
}
test_pass "IV-01 IV-02 IV-16 translation and first-stage diagnostics"
gen long id=ceil(_n/10)
gen byte id2=mod(_n,7)
gen double __hdfe9__=987
gen double __hdfe1x=rnormal()
quietly civreghdfe y (x=z1 z2), absorb(id id2, savefe) groupvar(gv)
assert __hdfe9__==987
confirm variable __hdfe1x __hdfe1__ __hdfe2__ gv
quietly civreghdfe y (x=z1 z2), absorb(id) depname(alternate) residuals(rr)
quietly predict double prr, resid
assert abs(prr-rr)<1e-10
test_pass "IV-04 IV-07 saved effects and original prediction outcome"
capture civreghdfe y (x=z1 z2), cluster(id) vce(cluster id2)
assert _rc==198
test_pass "IV-12 contradictory clusters rejected"
gen double yp=rpoisson(exp(.2*x+.1))
foreach opt in "irlstolerance(-2)" "itolerance(-2)" {
    capture cppmlhdfe yp x, absorb(id) `opt'
    assert _rc==198
}
test_pass "PPML-06 rejects negative tolerances"
quietly cppmlhdfe yp x, absorb(id) nolog d(dd)
confirm matrix r(table)
drop yp
gen yp_suffix=1
capture predict double py, response
assert _rc!=0
test_pass "PPML-10 no dependent variable abbreviation"
clear
set obs 20000
set seed 28112026
gen double x=rnormal()
gen double y=2*x+rnormal()
foreach tau in .01 .99 {
    quietly qreg y x, quantile(`tau')
    matrix reference=e(b)
    quietly cqreg y x, quantile(`tau')
    assert mreldif(reference,e(b))<1e-5
}
test_pass "QR-01 extreme quantiles converge"

* A second fit must use the original evaluated sample and preserve user Mata.
clear
set obs 2000
set seed 28112027
gen id=ceil(_n/4)
gen g=mod(_n,4)
replace id=10000 in 1
replace g=9 in 1
gen double x=rnormal()
gen double y=x+rnormal()
set seed 5
gen byte chosen=runiform()<.9 | _n==1
quietly creghdfe y x i.g if chosen, absorb(id)
matrix reference=e(b)
scalar nn=e(N)
set seed 5
quietly creghdfe y x i.g if runiform()<.9 | _n==1, absorb(id)
assert mreldif(reference,e(b))==0 & e(N)==nn
quietly summarize x
quietly creghdfe y x i.g if x>r(mean)-100, absorb(id)
test_pass "REG-03 freeze random and r() qualifiers across refits"
clear
set obs 200
set seed 28112028
gen pid=_n
gen firm=ceil(runiform()*5)
gen y=rnormal()
gen x=rnormal()
expand 2
bysort pid: gen inv=ceil(runiform()*30) if _n==1
bysort pid: replace inv=mod(inv[1],30)+1 if _n==2
replace firm=99 if pid==1
gen g=mod(pid,3)
replace g=7 if pid==1
mata: _g=42; _s="mine"; _k=7; _i=8; _r=9
quietly reghdfe y x i.g, absorb(firm inv) group(pid) individual(inv)
matrix reference=e(b)
quietly creghdfe y x i.g, absorb(firm inv) group(pid) individual(inv)
assert mreldif(reference,e(b))<1e-7
mata: assert(_g==42 & _s=="mine" & _k==7 & _i==8 & _r==9)
mata: mata drop _g _s _k _i _r
test_pass "REG-04 individual refit leaves Mata untouched"
clear
set obs 1000
set seed 28112029
gen id=ceil(_n/10)
gen t=mod(_n-1,10)+1
xtset id t
gen double z1=rnormal()
gen double z2=rnormal()
gen double z4=2*z1
gen double x=.7*L.z1+.4*z2+rnormal()
gen double y=2*x+rnormal()
gen double ex=rnormal()
gen double ex2=2*ex
gen byte f=mod(_n,3)+1
quietly ivreg2 y ex (x=L.z1 L.z4 z2)
scalar wid=e(widstat)
scalar iddf=e(iddf)
quietly civreghdfe y ex (x=L.z1 L.z4 z2)
assert abs(e(widstat)-wid)<1e-5 & e(iddf)==iddf
test_pass "IV-03 duplicate lagged instrument counts"
quietly creghdfe y x L.i.f, absorb(id)
quietly qreg y x i.f
matrix reference=e(b)
quietly cqreg y x i.f
local ref_names : colnames reference
local got_names : colnames e(b)
assert "`ref_names'"=="`got_names'"
assert _b[1b.f]==0
test_pass "PPML-09 QR-02 lagged base markers and FV posting"
replace id=2000+_n in 1/15
quietly civreghdfe y ex ex2 (x=z1 z2), absorb(id)
scalar dropped=e(num_singletons)
scalar full=e(N_full)
quietly civreghdfe y ex (x=z1 z2), absorb(id)
assert e(num_singletons)==dropped & e(N_full)==full
test_pass "IV-06 singleton count survives collinearity refit"
set seed 28112030
gen double w=1+runiform()
quietly civreghdfe y ex ex2 (x=z1 z2) [aw=w], absorb(id)
matrix reference=e(b)
set seed 28112030
quietly civreghdfe y ex ex2 (x=z1 z2) [aw=1+runiform()], absorb(id)
assert mreldif(reference,e(b))<1e-12
test_pass "IV-17 weight expression evaluated once"
quietly civreghdfe y ex (x=z1 z2), cluster(id)
local cv `"`e(clustvar)'"'
local vt `"`e(vcetype)'"'
set cformat %9.0g
capture noisily civreghdfe, eform(bad)
assert `"`e(clustvar)'"'==`"`cv'"' & `"`e(vcetype)'"'==`"`vt'"'
test_pass "IV-14 IV-15 display metadata and rank"
clear
set obs 1000
set seed 28112031
gen id=ceil(_n/10)
gen t=mod(_n,10)
gen double x1=rnormal()
gen double x2=runiform()
gen x3=x1+x2
gen g=cond(id<=10,1,2+mod(_n,3))
gen double y=rpoisson(exp(.3*x1-.5*x2+.2*g))
replace y=0 if id<=10
quietly ppmlhdfe y x1 i.g, absorb(id t) nolog
matrix reference=e(b)
local names : colnames reference
quietly cppmlhdfe y x1 i.g, absorb(id t) nolog
local got : colnames e(b)
assert "`names'"=="`got'"
assert mreldif(reference,e(b))<1e-6
test_pass "PPML-01 re-expand bases after separation"
quietly cppmlhdfe y x1 x2 x3, absorb(id t) nolog
matrix reference=e(b)
foreach option in "use_exact_solver(1)" "remove_collinear_variables(0)" {
    quietly cppmlhdfe y x1 x2 x3, absorb(id t) nolog `option'
    assert mreldif(reference,e(b))<1e-6
}
test_pass "PPML-02 same estimable columns throughout IRLS"
gen double tiny=y*1e-25
quietly cppmlhdfe tiny x1 x2, absorb(id t) nolog
scalar ll0=e(ll_0)
quietly summarize tiny if e(sample), meanonly
scalar ym=r(mean)
gen double null_ll=tiny*ln(ym)-ym-lngamma(tiny+1) if e(sample)
quietly summarize null_ll, meanonly
assert abs(ll0-r(sum))<1e-10*max(abs(ll0),abs(r(sum)))
test_pass "PPML-04 null likelihood retains tiny positive means"
gen double huge=x1*1e200
capture noisily cppmlhdfe y huge x2, absorb(id t) nolog
local rc=_rc
if !`rc' assert e(chi2)<.
local leftovers : all scalars "__cppmlhdfe_*"
local matrices : all matrices "__cppmlhdfe_*"
assert "`leftovers'`matrices'"==""
test_pass "PPML-03 all exits release scalar and matrix state"
gen double _ppmlhdfe_d=1
capture cppmlhdfe y x1, absorb(id) d2 guess(_ppmlhdfe_d)
assert _rc==198
assert _ppmlhdfe_d==1
test_pass "PPML-07 automatic output cannot replace guess input"


clear
set obs 10
set seed 28112032
gen id=ceil(_n/2)
forvalues k=1/5 {
    gen double x`k'=rnormal()
}
gen double y=rnormal()
gen double z=rnormal()
capture civreghdfe y x2 x3 x4 x5 (x1=z), absorb(id)
assert _rc==504
test_pass "IV-05 saturated absorbed model rejected"
clear
set obs 1000
set seed 28112033
gen id=ceil(_n/10)
gen double z1=rnormal()
gen double z2=rnormal()
gen double ex=2+rnormal()
gen double x=z1+z2+rnormal()
gen double y=4+2*x+.4*ex+rnormal()
quietly ivreghdfe y ex (x=z1 z2), absorb(id#c.ex)
scalar rr=e(r2)
scalar yy=e(yy)
scalar mss=e(mss)
quietly civreghdfe y ex (x=z1 z2), absorb(id#c.ex)
assert abs(e(r2)-rr)<1e-7
assert abs(e(yy)-yy)<1e-6
assert abs(e(mss)-mss)<1e-6
test_pass "IV-08 slopes-only sums of squares"
gen double _reghdfe_resid=777
local k_before=c(k)
global CTOOLS_civreghdfe_fault publish
capture civreghdfe y ex (x=z1 z2), absorb(id) residuals2
local rc=_rc
global CTOOLS_civreghdfe_fault
assert `rc'==459
assert _reghdfe_resid==777 & c(k)==`k_before'
test_pass "IV-09 residual replacement waits for successful publication"
gen double iw=.3+runiform()
quietly ivreg2 y ex (x=z1 z2) [iw=iw]
scalar fref=e(widstat)
scalar nn=e(N)
quietly civreghdfe y ex (x=z1 z2) [iw=iw]
assert e(N)==nn
assert abs(e(widstat)-fref)<1e-5
test_pass "IV-13 iweight diagnostics use integer effective N"
capture civreghdfe y ex (x=z1 z2), cluster(id) cformat(bad)
assert _rc!=0
assert "`e(clustvar)'"=="id" & "`e(vcetype)'"=="Robust"
test_pass "IV-15 failing coefficient display restores stored labels"


sysuse auto, clear
gen byte onecluster=1
capture noisily creghdfe price weight, absorb(turn) vce(cluster onecluster)
assert _rc==498
test_pass "REG-07 explicit one-cluster diagnostic"
quietly creghdfe price weight length, absorb(turn) vce(cluster turn foreign)
assert e(V)[1,1]>0
test_pass "REG-10 repaired covariance remains usable"
clear
set obs 500
set seed 28112040
gen t=_n
tsset t
gen id=ceil(_n/10)
gen f=mod(_n,3)+1
gen double x=rnormal()
gen double y=rpoisson(exp(.2*x+.3*f))
quietly cppmlhdfe y x L.i.f, absorb(id) nolog
matrix bp=e(b)
quietly ppmlhdfe y x L.i.f, absorb(id) nolog
assert mreldif(bp,e(b))<1e-6
test_pass "PPML-09 lagged factor base in Poisson estimation"
quietly cppmlhdfe y x i.f, absorb(id) nolog d(audit_d)
quietly margins f
confirm matrix r(b)
assert colsof(r(b))==3
test_pass "PPML-08 factor information supports margins"

capture noisily cppmlhdfe y x i.f, absorb(id) nolog maxiter(1)
assert _rc==430
local leftovers : all scalars "__cppmlhdfe_*"
local matrices : all matrices "__cppmlhdfe_*"
assert "`leftovers'`matrices'"==""
quietly cppmlhdfe y x i.f, absorb(id) nolog
assert e(converged)==1
test_pass "PPML-05 explicit nonconvergence cleans up and permits reuse"


clear
set obs 510
set seed 28112041
gen long id=cond(_n<=500,ceil(_n/10),_n)
gen double z1=rnormal()
gen double z2=rnormal()
gen double x=z1+z2+rnormal()
gen double y=2*x+rnormal()
tempfile audit_messages
quietly log using `audit_messages', text replace name(audit_messages)
civreghdfe y (x=z1 z2), absorb(id, savefe) groupvar(audit_group) tolerance(1e-10) maxiter(3000) threads(1)
quietly log close audit_messages
tempname audit_file
file open `audit_file' using `audit_messages', read text
local singleton_note=0
local false_warning=0
file read `audit_file' line
while r(eof)==0 {
    if strpos(`"`line'"',"dropped 10 singleton observations") local singleton_note=1
    if strpos(`"`line'"',"Singleton observations not dropped") local false_warning=1
    file read `audit_file' line
}
file close `audit_file'
assert `singleton_note' & !`false_warning'
test_pass "IV-10 IV-11 visible singleton note without internal false warning"


quietly civreghdfe y (x=z1 z2), robust savefirst saverf savesfirst
local firsteq `e(firsteqs)'
local rfeq `e(rfeq)'
local sfeq `e(sfirsteq)'
quietly estimates restore `firsteq'
matrix first_b=e(b)
matrix first_V=e(V)
quietly estimates restore `rfeq'
matrix rf_b=e(b)
matrix rf_V=e(V)
quietly estimates restore `sfeq'
matrix sys_b=e(b)
matrix sys_V=e(V)
matrix sys_S=e(S)
replace x=x+10000
replace z1=z1+10000
replace z2=z2+10000
matrix translate=(1,0,0 \ 0,1,0 \ -10000,-10000,1)
matrix first_b=first_b*translate'
matrix first_b[1,3]=first_b[1,3]+10000
matrix first_V=translate*first_V*translate'
matrix rf_b=rf_b*translate'
matrix rf_V=translate*rf_V*translate'
matrix sys_T=J(6,6,0)
matrix sys_T[1,1]=translate
matrix sys_T[4,4]=translate
matrix sys_b=sys_b*sys_T'
matrix sys_b[1,6]=sys_b[1,6]+10000
matrix sys_V=sys_T*sys_V*sys_T'
matrix sys_A=inv(sys_T')
matrix sys_S=sys_A*sys_S*sys_A' 
quietly civreghdfe y (x=z1 z2), robust savefirst saverf savesfirst
local firsteq `e(firsteqs)'
local rfeq `e(rfeq)'
local sfeq `e(sfirsteq)'
quietly estimates restore `firsteq'
assert mreldif(first_b,e(b))<1e-7
assert mreldif(first_V,e(V))<1e-7
quietly estimates restore `rfeq'
assert mreldif(rf_b,e(b))<1e-7
assert mreldif(rf_V,e(V))<1e-7
quietly estimates restore `sfeq'
assert mreldif(sys_b,e(b))<1e-7
assert mreldif(sys_V,e(V))<1e-7
assert mreldif(sys_S,e(S))<1e-7
test_pass "IV-01 saved auxiliary coefficients and covariance retain original units"

print_summary "estimator_audit"
global CTOOLS_CASE_COMPLETE "estimator_audit"
}
