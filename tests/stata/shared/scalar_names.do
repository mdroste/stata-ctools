do tests/stata/lib/validate_setup.do
set seed 746
clear
set obs 1000
gen x = _n
gen g = mod(_n,5)
gen byte t = mod(_n,2)
gen double p = runiform()
capture noisily {
    foreach name in ngroups minJ maxJ {
        gen _cwinsor_`name' = 12345
    }
    cwinsor x, by(g) compat(gstats) suffix(_test)
    assert r(J)==5 & r(minJ)==200 & r(maxJ)==200
}
if _rc test_fail "winsor group sizes use plugin scalars" "r(`=_rc')"
else test_pass "winsor group sizes use plugin scalars"

foreach cmd in cexport cpsmatch {
    capture noisily {
        foreach name in threads_max openmp_enabled time_total time_load {
            gen str8 _`cmd'_`name' = "user"
        }
        if "`cmd'"=="cexport" {
            tempfile output
            cexport delimited x using "`output'.csv", verbose replace
            confirm file "`output'.csv"
        }
        else {
            cpsmatch t, pscore(p) outcome(x) verbose
            assert !missing(r(att))
        }
        assert _`cmd'_time_total=="user"
    }
    if _rc test_fail "`cmd' verbose diagnostics ignore similarly named variables" "r(`=_rc')"
    else test_pass "`cmd' verbose diagnostics ignore similarly named variables"
}
print_summary "scalar names and columns"
global CTOOLS_TEST_COMPLETE "checks"
