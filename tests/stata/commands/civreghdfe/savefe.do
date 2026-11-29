* civreghdfe, absorb(..., savefe) and absorb(newvar=absvar).
* The effects are those of
* d = y - Xb - e (the actual regressors, the IV residual), normalized as
* reghdfe's, with the constant in the first effect as ivreghdfe saves them.

do "tests/stata/lib/validate_setup.do"

quietly {

noi di as text "Running civreghdfe saved fixed-effect checks..."

capture program drop _cs_data
program define _cs_data
    webuse nlswork, clear
    keep if inrange(idcode, 1, 300) & !missing(ln_wage, tenure, ttl_exp, hours, union)
    gen w = 0.5 + mod(idcode, 7) / 5
end

print_section "Effects against the oracles"

capture which ivreghdfe
local have_iv = !_rc
capture which reghdfe
local have_rh = !_rc

* 2SLS, clusters: ivreghdfe's saved effects, and reghdfe on y - Xb
_cs_data
civreghdfe ln_wage (tenure = union hours) ttl_exp, absorb(fid=idcode year, savefe) vce(cluster idcode)
local saved `e(savefe)'
gen double yd = ln_wage - _b[tenure] * tenure - _b[ttl_exp] * ttl_exp if e(sample)
gen byte smp = e(sample)
rename __hdfe2__ fyr
if `have_rh' {
    reghdfe yd if smp, absorb(o1=idcode o2=year)
    replace o1 = o1 + _b[_cons]
    count if smp & (reldif(fid, o1) > 1e-6 | reldif(fyr, o2) > 1e-6)
    if r(N) == 0 & "`saved'" == "fid __hdfe2__" ///
        test_pass "2SLS: effects equal reghdfe's on y - Xb (constant in the first); e(savefe)"
    else test_fail "2SLS reghdfe oracle" "`r(N)' rows differ; e(savefe) `saved'"
}
else test_skip "reghdfe oracle" "reghdfe is not installed"
if `have_iv' {
    ivreghdfe ln_wage (tenure = union hours) ttl_exp, absorb(i1=idcode i2=year) cluster(idcode)
    count if smp & (reldif(fid, i1) > 1e-6 | reldif(fyr, i2) > 1e-6)
    if r(N) == 0 test_pass "2SLS: effects equal ivreghdfe's"
    else test_fail "2SLS ivreghdfe" "`r(N)' rows differ"

    * LIML with aweights
    _cs_data
    civreghdfe ln_wage (tenure = union hours) ttl_exp [aw=w], absorb(idcode year, savefe) liml
    rename (__hdfe1__ __hdfe2__) (c1 c2)
    ivreghdfe ln_wage (tenure = union hours) ttl_exp [aw=w], absorb(i1=idcode i2=year) liml
    count if e(sample) & (reldif(c1, i1) > 1e-6 | reldif(c2, i2) > 1e-6)
    if r(N) == 0 test_pass "LIML with aweights: effects equal ivreghdfe's"
    else test_fail "LIML aweights" "`r(N)' rows differ"
}
else test_skip "ivreghdfe oracle" "ivreghdfe is not installed"

print_section "Names, results and errors"

* e(b) and e(V) are those of the fit without savefe; one named effect
_cs_data
civreghdfe ln_wage (tenure = union hours) ttl_exp, absorb(idcode year) vce(cluster idcode)
matrix b0 = e(b)
matrix V0 = e(V)
civreghdfe ln_wage (tenure = union hours) ttl_exp, absorb(fid=idcode year) vce(cluster idcode)
capture confirm variable __hdfe2__
local none2 = _rc != 0
local lab : variable label fid
if mreldif(b0, e(b)) == 0 & mreldif(V0, e(V)) == 0 & `none2' & "`e(savefe)'" == "fid" & "`lab'" == "FE for idcode" ///
    test_pass "e(b), e(V) unchanged; only the named effect is saved, labeled"
else test_fail "names" "b `=mreldif(b0, e(b))' none2 `none2' savefe `e(savefe)' label `lab'"

* The second pass after ivreg2's collinearity rules (a duplicated regressor)
_cs_data
gen double ttl2 = 2 * ttl_exp
civreghdfe ln_wage (tenure = union hours) ttl_exp ttl2, absorb(idcode year, savefe)
capture confirm variable __hdfe1__ __hdfe2__
local rc1 = _rc
local sv `e(savefe)'
rename (__hdfe1__ __hdfe2__) (a1 a2)
civreghdfe ln_wage (tenure = union hours) ttl_exp, absorb(idcode year, savefe)
count if e(sample) & (reldif(a1, __hdfe1__) > 1e-9 | reldif(a2, __hdfe2__) > 1e-9)
if `rc1' == 0 & r(N) == 0 & "`sv'" == "__hdfe1__ __hdfe2__" ///
    test_pass "savefe through the collinearity rerun"
else test_fail "rerun" "rc `rc1' rows `r(N)' savefe `sv'"

* Refusals
_cs_data
gen fid = 0
foreach bad in "absorb(idcode year, other)" "absorb(fid=idcode year)" {
    capture civreghdfe ln_wage (tenure = union hours) ttl_exp, `bad'
    local want = cond(strpos("`bad'", "fid="), 110, 198)
    if _rc == `want' test_pass "refuses: `bad'"
    else test_fail "refuses: `bad'" "rc=`=_rc'"
}

noi print_summary "civreghdfe_savefe"
}

    global CTOOLS_TEST_COMPLETE "checks"
