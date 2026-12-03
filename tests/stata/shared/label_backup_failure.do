do "tests/stata/lib/validate_setup.do"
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
    matrix previous_b=e(b)
    local qualifier ""
    local opts ""
    local expected_rc=198
    if "`invalid'"=="negative" replace y=-1 in 1
    if "`invalid'"=="empty" {
        local qualifier "if 0"
        local expected_rc=2000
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
    assert _rc==`expected_rc'
    quietly datasignature
    assert `"`r(datasignature)'"'==`"`signature'"'
    * as ppmlhdfe: a rejected fit leaves no estimates behind (the old e()
    * is released before the sample is marked), never stale ones
    assert "`e(cmd)'"==""
    test_pass "ASTRA-19 `invalid' exact error, data unchanged, no stale estimates"
}
clear
set obs 2
gen str3 s="old"
cencode s, gen(n)
drop n
mata: __cencode_vl_names = 1
capture cencode s, gen(n)
assert _rc!=0
confirm new variable n
assert s=="old"
assert "`: label n 1'"=="old"
test_pass "ASTRA-39 label-backup failure aborts before mutation"
print_summary "label_backup_failure"
if $TESTS_FAILED exit 9
global CTOOLS_TEST_COMPLETE "asserts"
