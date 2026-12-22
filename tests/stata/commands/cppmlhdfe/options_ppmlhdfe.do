* cppmlhdfe against ppmlhdfe through ppml_native_compare (lib/ppml_helpers.do):
* e() results, retained rows and every prediction, for separation, absorbed
* interactions and slopes, DOF adjustments, vce() spellings, guess() and a
* variable named verbose.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/ppml_helpers.do"

quietly {

noi di "--- Native parity: separation, absorption, and prediction ---"
forvalues seed=1/10 {
    clear
    set seed `seed'
    set obs 1000
    gen g=runiformint(1,20)
    gen h=runiformint(1,10)
    gen double x=rnormal()
    gen double z=rnormal()
    gen double off=rnormal()*.3
    gen double y=rpoisson(exp(.5*x-.3*z+.03*g+off))
    gen fw=runiformint(1,4)
    gen double pw=exp(rnormal())
    gen byte sep=(_n<=100)
    replace y=0 if sep
    gen double combo=x+sep
    foreach wt in "" "[fw=fw]" "[pw=pw]" {
        ppml_native_compare y x z combo `wt', absorb(g h) vce(cluster g h) offset(off) ///
            name("separating combination seed `seed' `wt'") predict
    }
    drop combo sep
    ppml_native_compare y x z, absorb(g#h) offset(off) name("categorical interaction `seed'") predict
    ppml_native_compare y x, absorb(g##c.z h) vce(cluster g) offset(off) name("heterogeneous slopes `seed'") predict
    ppml_native_compare y x, absorb(g#c.z h) offset(off) name("slope-only component `seed'") predict
    ppml_native_compare y, absorb(g h) offset(off) name("pure fixed effects `seed'") predict
    ppml_native_compare y x z, offset(off) name("no fixed effects `seed'") predict
    ppml_native_compare y, offset(off) name("constant only `seed'") predict
}

* The FE design itself separates one off-diagonal cell. No individual level
* is all-zero, so an all-zero-FE screen cannot find this case.
clear
set seed 2201
set obs 240
gen g=1+(_n>80)
gen h=1+(_n>160)
gen double x=rnormal()
gen double y=cond(inrange(_n,81,160),0,1+runiformint(0,3))
ppml_native_compare y x, absorb(g h) name("separation from FE combination") predict
ppml_native_compare y, absorb(g h) name("pure-FE separation") predict

* Base levels, interaction omissions, disconnected FE graphs, and missing rows.
clear
set seed 9121
set obs 800
gen g=runiformint(1,12)
gen h=runiformint(1,8)+20*(g>6)
gen t=runiformint(1,5)+10*(g>6)
gen double x=rnormal()
gen double z=rnormal()
gen byte cat=runiformint(1,3)
gen double y=rpoisson(exp(.4*x+.2*z+.03*g))
replace y=0 if g==1
replace x=. in 101/105
ppml_native_compare y x z, absorb(g h t) name("disconnected three-way DOF") predict
ppml_native_compare y x z, absorb(g h t) vce(cluster g) name("nested and connected DOF") predict
ppml_native_compare y i.cat##c.x z, absorb(g h) name("factor bases and interactions") predict
ppml_native_compare y x z, absorb(g h) vce(cluster g#h) name("interaction cluster") predict
ppml_native_compare y x z, absorb(g h) extra("keepsingletons") name("keepsingletons") predict

* Exposure must be logged exactly once, including after estimates restore.
gen double exposure=exp(z)
ppml_native_compare y x, absorb(g h) extra("exposure(exposure)") name("exposure prediction") predict
ppml_native_compare y x, extra("exposure(exposure)") name("no-FE exposure prediction") predict
* The installed reference's preconditioner errors for multiple slopes in a
* single factor. Its equivalent explicit slope design remains a valid oracle.
capture noisily {
    tempvar rd cd rs rm cm
    quietly ppmlhdfe y x ibn.g#c.z ibn.g#c.exposure, absorb(g h) d(`rd') ///
        tol(1e-14) use_exact_partial(1) use_exact_solver(1) min_ok(3)
    scalar slope_b=_b[x]
    scalar slope_se=_se[x]
    gen byte `rs'=e(sample)
    quietly predict double `rm', mu
    quietly cppmlhdfe y x, absorb(g##c.(z exposure) h) d(`cd') tol(1e-14)
    assert e(sample)==`rs'
    assert reldif(_b[x],slope_b)<1e-10
    assert abs(_se[x]-slope_se)<1e-10*slope_se+1e-12
    quietly predict double `cm', mu
    assert abs(`cm'-`rm')<1e-9*(1+abs(`rm')) if e(sample)
}
if _rc test_fail "native multiple heterogeneous slopes" "r(`=_rc')"
else test_pass "native multiple heterogeneous slopes"

foreach dof in none firstpair pairwise clusters continuous "pairwise clusters" "firstpair continuous" all {
    ppml_native_compare y x z, absorb(g h t) vce(cluster g) extra("dof(`dof')") ///
        name("DOF adjustment `dof'")
}
* Invalid values are refused with r(198). ppmlhdfe gives no usable code
* here: dof(bogus) fails inside Mata (r(3598)), guess(bogus) on an assertion
* (r(9)) and relu_maxiter(0) is accepted; cppmlhdfe deliberately reports
* them as the syntax errors they are.
capture noisily {
    foreach option in "dof(bogus)" "guess(bogus)" "relu_maxiter(0)" {
        capture cppmlhdfe y x, absorb(g h) `option'
        assert _rc==198
    }
    local scratch : all scalars
    foreach name of local scratch {
        assert substr("`name'",1,12)!="__cppmlhdfe_"
    }
}
if _rc test_fail "native invalid options and scratch cleanup" "r(`=_rc')"
else test_pass "native invalid options and scratch cleanup"

* vce() as ppmlhdfe's ms_parse_vce reads it: ols, un and r prefixes and
* conventional; iid is rejected by both
clear
set seed 9122
set obs 600
gen g=runiformint(1,10)
gen h=runiformint(1,6)
gen double x=rnormal()
gen double z=rnormal()
gen double y=rpoisson(exp(.3*x-.2*z+.05*g))
foreach v in ols conventional un unadj rob r {
    ppml_native_compare y x z, absorb(g h) vce(`v') name("vce(`v')")
}
test_error_match, stata_cmd(ppmlhdfe y x z, absorb(g h) vce(iid)) ///
    ctools_cmd(cppmlhdfe y x z, absorb(g h) vce(iid)) testname("vce(iid) rejected")
* A variable named verbose is data, never the legacy bare verbose option
gen double verbose=rnormal()
ppml_native_compare y verbose x, absorb(g h) name("regressor named verbose")
ppml_native_compare y x if verbose > 0, absorb(g h) name("if condition on verbose")
replace verbose=runiformint(1,4)
ppml_native_compare y x z, absorb(g verbose h) name("absorb() term named verbose")
drop verbose
capture quietly cppmlhdfe y x z, absorb(g h) verbose
local rc=_rc
if `rc'==0 & `"`e(cmdline)'"'=="cppmlhdfe y x z, absorb(g h) verbose" test_pass "bare verbose option; e(cmdline) as typed"
else test_fail "bare verbose option; e(cmdline) as typed" `"rc=`rc' cmdline=`e(cmdline)'"'
* guess(variable): a missing value in the estimation sample is reported
gen double m=1+y
replace m=. in 5
capture cppmlhdfe y x z, absorb(g h) guess(variable m)
local rc=_rc
local scratch : all scalars "__cppmlhdfe_*"
if `rc'==198 & "`scratch'"=="" test_pass "guess() variable with a missing value rejected"
else test_fail "guess() variable with a missing value rejected" "rc=`rc' scratch=`scratch'"
quietly cppmlhdfe y x z if _n!=5, absorb(g h) guess(simple) tol(1e-12)
matrix guess_ref=e(b)
matrix guess_V=e(V)
capture quietly cppmlhdfe y x z if _n!=5, absorb(g h) guess(variable m) tol(1e-12)
local rc=_rc
if `rc'==0 {
    matrix guess_got=e(b)
    ppml_min_sigfigs guess_got guess_ref b guess_ref guess_V
    if r(min_sigfigs)>=$DEFAULT_SIGFIGS test_pass "guess() variable missing only outside the sample"
    else test_fail "guess() variable missing only outside the sample" "sigfigs=`r(min_sigfigs)'"
}
else test_fail "guess() variable missing only outside the sample" "rc=`rc'"

* absorb(id##(c.x c.z)): one slope against ppmlhdfe; two slopes (where
* ppmlhdfe 2.3 fails) against id##c.(x z)
sysuse auto, clear
capture noisily {
    quietly ppmlhdfe price length, absorb(rep78##(c.mpg))
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local absvars `e(absvars)'
    quietly cppmlhdfe price length, absorb(rep78##(c.mpg))
    assert mreldif(`b', e(b)) < 1e-10 & mreldif(`V', e(V)) < 1e-10
    assert "`absvars'" == "`e(absvars)'"
}
if _rc test_fail "PPML-04 cppmlhdfe absorb(id##(c.x)) vs ppmlhdfe" "r(`=_rc')"
else test_pass "PPML-04 cppmlhdfe absorb(id##(c.x)) vs ppmlhdfe"
* ppmlhdfe 2.3 fails (r(3201)) with two slopes in one effect; the
* alternative syntax must give what id##c.(x z) gives
capture noisily {
    quietly cppmlhdfe price length, absorb(rep78##c.(mpg weight) foreign)
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local dfa = e(df_a)
    quietly cppmlhdfe price length, absorb(rep78##(c.mpg c.weight) foreign)
    assert mreldif(`b', e(b)) == 0 & mreldif(`V', e(V)) == 0 & e(df_a) == `dfa'
    assert "`e(absvars)'" == "rep78##(c.mpg c.weight) foreign"
    quietly cppmlhdfe price length, absorb(rep78#c.(mpg weight) foreign)
    matrix `b' = e(b)
    quietly cppmlhdfe price length, absorb(PF=rep78#(c.mpg c.weight) foreign)
    assert mreldif(`b', e(b)) == 0
    confirm numeric variable PFSlope1 PFSlope2
}
if _rc test_fail "PPML-04 absorb(id##(c.x c.z)) equals id##c.(x z)" "r(`=_rc')"
else test_pass "PPML-04 absorb(id##(c.x c.z)) equals id##c.(x z)"
* ppmlhdfe accepts the term (r(0)) without saying how it reads mpg;
* cppmlhdfe refuses the ambiguous term instead of guessing
capture cppmlhdfe price length, absorb(rep78##(mpg c.weight))
if _rc == 198 test_pass "PPML-04 a non-continuous term in id##( ) is r(198)"
else test_fail "PPML-04 a non-continuous term in id##( ) is r(198)" "r(`=_rc')"

* PPC-01: with fe left out of separation(), the first pass still counts
* singletons in rows (ppmlhdfe's screen), not in fweights
clear
set seed 1
set obs 400
gen id = ceil(_n/4)
replace id = 1000 + _n in 1/3
gen fw = 1 + mod(_n, 3)
gen double x = rnormal()
gen y = rpoisson(exp(.3*x))
foreach sep in "simplex relu" "none" {
    capture noisily {
        ppmlhdfe y x [fw=fw], absorb(id) separation(`sep')
        local N = e(N)
        local sing = e(num_singletons)
        local ll = e(ll)
        local se = _se[x]
        cppmlhdfe y x [fw=fw], absorb(id) separation(`sep')
        assert e(N) == `N' & e(num_singletons) == `sing'
        assert reldif(_se[x], `se') < 1e-6
        if !missing(`ll') assert reldif(e(ll), `ll') < 1e-7
    }
    if _rc test_fail "PPC-01 fweight singletons with separation(`sep')" "r(`=_rc')"
    else test_pass "PPC-01 fweight singletons with separation(`sep')"
}

* PPA-01, PPA-02, PPA-04: refusals with ppmlhdfe's return codes
sysuse auto, clear
gen y = round(price/1000)
gen double w = 1 + mod(_n,3)/3
foreach o in "d(dd) d2" "guess(variable nosuchvar)" "guess(variable make)" "guess(variable)" ///
    "separation(foo)" {
    capture cppmlhdfe y mpg, absorb(rep78) `o'
    local rc = _rc
    capture confirm variable dd
    if `rc' == 9 & _rc test_pass "PPA-01 `o' is r(9)"
    else test_fail "PPA-01 `o' is r(9)" "r(`rc')"
}
foreach v in unadjusted ols conventional {
    capture cppmlhdfe y mpg [pw=w], absorb(rep78) vce(`v')
    if _rc == 9 test_pass "PPA-02 pweights with vce(`v') is r(9)"
    else test_fail "PPA-02 pweights with vce(`v') is r(9)" "r(`=_rc')"
}
foreach m in "price make" "make price" {
    capture cppmlhdfe `m', absorb(rep78)
    if _rc == 109 test_pass "PPA-04 string variable in `m' is r(109)"
    else test_fail "PPA-04 string variable in `m' is r(109)" "r(`=_rc')"
}

}

print_summary "cppmlhdfe_options_ppmlhdfe"
global CTOOLS_TEST_COMPLETE "checks"
