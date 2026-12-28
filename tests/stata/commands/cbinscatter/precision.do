do tests/stata/lib/validate_setup.do
clear
set seed 911
quietly set obs 20000
gen double Wage = 1e9 + rnormal()
gen double Outcome = Wage-1e9 + rnormal()
clonevar copy = Outcome
gen byte grp = mod(_n,2)
capture noisily {
    set seed 431
    gen double w = runiform()
    local state = c(rngstate)
    quietly cbinscatter Outcome copy Wage [aw=w], nograph
    matrix ref = e(bindata_y1)
    set seed 431
    quietly cbinscatter Outcome copy Wage [aw=runiform()], nograph
    assert mreldif(e(bindata_y1),ref)==0 & mreldif(e(bindata_y2),ref)==0
    assert c(rngstate)=="`state'"
}
if _rc test_fail "one weight vector for all outcomes" "r(`=_rc')"
else test_pass "one weight vector for all outcomes"
tempfile anchor
mata: st_local("stem", pathrmsuffix(st_local("anchor")) + " data")
clonevar earnings_per_hour_in_2026_usd = Wage
foreach group in 0 1 {
    local x Wage
    local opt
    if `group' {
        local x earnings_per_hour_in_2026_usd
        local opt by(grp)
    }
    preserve
    capture noisily {
        quietly cbinscatter Outcome `x', nograph savedata("`stem'") `opt'
        matrix bins = e(bindata)
        use "`stem'.dta", clear
        assert x_mean==bins[_n,3] & y_mean==bins[_n,4]
        assert "`: type x_mean'"=="double" & x_mean[1] != x_mean[2]
        clear
        quietly do "`stem'.do"
        if !`group' {
            confirm variable Outcome Wage, exact
            assert Wage==bins[_n,3] & Outcome==bins[_n,4]
        }
        else confirm variable bin0_by1 bin0_by2 bin1_by1 bin1_by2, exact
    }
    local rc = _rc
    restore
    foreach ext in do dta csv {
        capture erase "`stem'.`ext'"
    }
    if `rc' test_fail "double saved coordinates and script replay, grouped=`group'" "r(`rc')"
    else test_pass "double saved coordinates and script replay, grouped=`group'"
}
print_summary "saved bins and weights"
global CTOOLS_TEST_COMPLETE "checks"
