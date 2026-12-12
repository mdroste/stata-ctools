* Historical estimators, reference solver state and staged Mata calls.
do tests/stata/lib/validate_setup.do
set seed 612120
sysuse auto, clear
foreach v in 3 5 {
    quietly reghdfe price weight, absorb(turn) version(`v')
    matrix b=e(b)
    matrix V=e(V)
    gen byte used=e(sample)
    quietly predict double want, xb
    quietly creghdfe price weight, absorb(turn) version(`v') compat(reghdfe)
    assert mreldif(e(b),b)==0 & mreldif(e(V),V)==0
    assert "`e(predict)'"=="reghdfe`v'_p"
    assert used==e(sample)
    quietly creghdfe
    quietly predict double got, xb
    assert want==got
    drop want got used
}
test_pass "historical reghdfe fits, replay, predictions and sample"

* As in reghdfe_programming, load the class definition for direct use.
clear mata
quietly include reghdfe.mata, adopath
quietly creghdfe price weight, absorb(turn) nopartialout compat(reghdfe)
mata: assert(HDFE.N==70 & HDFE.num_singletons==4 & rows(HDFE.solution.data)==0)
mata: mata drop HDFE
gen byte useme = !missing(rep78)
quietly creghdfe useme, absorb(turn) nopartialout varlist_is_touse compat(reghdfe)
mata: assert(HDFE.N==sum(st_data(.,"useme")))
mata: mata drop HDFE
quietly creghdfe price weight, absorb(turn) noregress compat(reghdfe)
mata: assert(rows(HDFE.solution.data)==HDFE.N & cols(HDFE.solution.data)==2)
mata: HDFE.solution.report_constant = HDFE.has_intercept
mata: reghdfe_solve_ols(HDFE, HDFE.solution, "vce_small")
mata: st_numscalar("slope",HDFE.solution.b[1])
mata: mata drop HDFE
quietly creghdfe price weight, absorb(turn) keepmata compat(reghdfe)
assert reldif(_b[weight],slope)<1e-7
mata: assert(HDFE.N==st_numscalar("e(N)"))
mata: mata drop HDFE
test_pass "staged marksample, singleton count, later solve and re-entry"

quietly creghdfe price weight length, absorb(turn foreign) ///
    compact poolsize(1) fastregress parallel(1) keepmata compat(reghdfe)
mata: assert(HDFE.poolsize==1 & HDFE.compact & HDFE.solution.fast_regression)
mata: assert(HDFE.parallel_maxproc==0)
mata: mata drop HDFE
quietly creghdfe price weight length, absorb(turn foreign) ///
    min_ok(2) accel_start(3) accel_freq(2) acceleration(aitken) keepmata compat(reghdfe)
mata: assert(HDFE.min_ok==2 & HDFE.accel_start==3 & HDFE.accel_freq==2)
mata: mata drop HDFE
foreach pre in none diagonal block_diagonal {
    quietly creghdfe price weight, absorb(turn foreign) ///
        technique(lsmr) miniter(2) preconditioner(`pre') keepmata compat(reghdfe)
    mata: assert(HDFE.preconditioner=="`pre'" & HDFE.miniter==2)
    mata: mata drop HDFE
}
test_pass "resource policy, acceleration schedule and preconditioners on the reference object"

clear
set obs 400
gen team = _n
gen y = rnormal()
gen x = rnormal()
gen w = .1 + runiform()
gen a = floor(runiform()*9)
expand 2
bysort team: gen j = mod(team*3+_n*ceil(team/26),31)
foreach pre in none diagonal block_diagonal {
    local opts group(team) individual(j) absorb(a j) keepsingletons preconditioner(`pre') iterate(2) abort(0)
    quietly reghdfe y x [aw=w], `opts'
    matrix ref=e(b)
    scalar iters=e(ic)
    scalar converged=e(converged)
    quietly creghdfe y x [aw=w], `opts' compat(reghdfe)
    assert mreldif(e(b),ref)==0 & e(ic)==iters & e(converged)==converged
}
test_pass "weighted individual preconditioning and a short abort(0) budget"
print_summary "OLS reference programming"
global CTOOLS_TEST_COMPLETE "checks"
