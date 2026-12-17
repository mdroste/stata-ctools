do "tests/stata/lib/validate_setup.do"
* A rejected fit exits with ppmlhdfe's error, leaves the data as they were and
* leaves no estimates behind
set seed 615
clear
set obs 100
gen g=mod(_n,5)
gen double x=rnormal()
gen double y=rpoisson(exp(.2*x))
gen double exposure=1
cppmlhdfe y x, absorb(g) d(saved_sum)
tempfile valid_ppml
save `valid_ppml'
foreach invalid in negative empty exposure {
    use `valid_ppml', clear
    cppmlhdfe y x, absorb(g)
    local qualifier ""
    local opts ""
    if "`invalid'"=="negative" {
        * as ppmlhdfe: the dependent variable must be greater than or equal
        * to zero, r(459)
        replace y=-1 in 1
        local expected_rc=459
    }
    if "`invalid'"=="empty" {
        * as ppmlhdfe: an empty estimation sample is r(2001)
        local qualifier "if 0"
        local expected_rc=2001
    }
    if "`invalid'"=="exposure" {
        * as ppmlhdfe: exposure() must be greater than zero, r(459)
        replace exposure=-1 in 1
        local opts "exposure(exposure)"
        local expected_rc=459
    }
    quietly datasignature
    local signature `"`r(datasignature)'"'
    capture cppmlhdfe y x `qualifier', absorb(g) `opts'
    local rc = _rc
    quietly datasignature
    * as ppmlhdfe: a rejected fit leaves no estimates behind (the old e()
    * is released before the sample is marked), never stale ones
    capture assert `rc'==`expected_rc' & `"`r(datasignature)'"'==`"`signature'"' & "`e(cmd)'"==""
    if _rc test_fail "ASTRA-19 `invalid' exact error, data unchanged, no stale estimates" "r(`rc'), e(cmd) `e(cmd)'"
    else test_pass "ASTRA-19 `invalid' exact error, data unchanged, no stale estimates"
}
print_summary "cppmlhdfe rejected fit state"
global CTOOLS_TEST_COMPLETE "checks"
