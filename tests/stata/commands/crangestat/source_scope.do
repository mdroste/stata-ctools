do "tests/stata/lib/validate_setup.do"
* Weight expressions, qualifiers, open endpoints and earlier statistics
* create helper columns. Wildcards may only refer to the input columns.
tempfile base
set obs 6
gen double t = _n
gen double x = _n
gen double lo = 0
quietly save `base'
foreach source in "*" "_all" "t x lo" {
    foreach mode in "" "casewise" {
        foreach qual in "" "if t <= 6 [fw=1 + 0*t]" {
            quietly use `base', clear
            capture noisily {
                crangestat (mean) `source' (sum) `source' `qual', interval(t lo .) `mode' local(out)
                assert c(k) == 9 & x_mean == 3.5 & x_sum == 21
                assert t_mean == x_mean & t_sum == x_sum & lo_mean == 0 & lo_sum == 0
                local out : list retokenize out
                assert "`out'" == "t_mean x_mean lo_mean t_sum x_sum lo_sum"
            }
            if _rc test_fail "input scope `source' `mode' `qual'" "r(`=_rc')"
            else test_pass "input scope `source' `mode' `qual'"
        }
    }
}
quietly use `base', clear
drop lo
capture noisily {
    crangestat (corr) * if t <= 6, interval(t . .)
    assert corr_nobs == 6 & corr_x == 1
}
if _rc test_fail "flexible statistic expands input variables only" "r(`=_rc')"
else test_pass "flexible statistic expands input variables only"

print_summary "crangestat source scope"
global CTOOLS_TEST_COMPLETE "checks"
