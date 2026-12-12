* Window membership, complete cases and regression outputs for multivariate statistics.
do "tests/stata/lib/validate_setup.do"
set seed 420113
capture noisily {
    clear
    set obs 720
    gen long id = _n
    gen int day = floor((_n-1)/4)
    gen strL panel = string(mod(id, 3))
    gen byte firm = mod(id, 5)
    gen double x = rnormal()
    gen double y = 0.2*x + rnormal()
    gen double z = rnormal()
    replace y = .z if mod(id, 23)==0
    replace z = . if mod(id, 13)==0
    gen double lo = day - 24 + mod(day, 7)
    gen double hi = day + mod(day, 4)
    replace lo = . if mod(day, 17)==0
    replace hi = .a if mod(day, 31)==0
    gen double u = runiform()
    sort u
    local stats (reg) y x z (corr) y x (cov) x z
    foreach opts in "interval(day -25 1)" "interval(day lo hi) excludeself" {
        preserve
        quietly rangestat `stats' if id>19, `opts' by(panel) local(ref)
        rename (`ref') ref_=
        quietly crangestat `stats' if id>19, `opts' by(panel) local(got)
        assert "`ref'"=="`got'"
        foreach v of local ref {
            assert `v'==ref_`v' | reldif(`v',ref_`v')<1e-9
        }
        restore
    }
    * Mask one class at a time to obtain reference results for excludeby().
    quietly crangestat `stats', interval(day lo hi) by(panel) excludeby(firm) local(got)
    rename (`got') got_=
    forvalues f=0/4 {
        preserve
        foreach v in y x z {
            quietly replace `v' = . if firm==`f'
        }
        quietly rangestat `stats', interval(day lo hi) by(panel) local(ref)
        foreach v of local ref {
            assert `v'==got_`v' | reldif(`v',got_`v')<1e-9 if firm==`f'
        }
        restore
    }
}
if _rc test_fail "multivariate windows with ties, variable bounds and exclusions" "r(`=_rc')"
else test_pass "multivariate windows with ties, variable bounds and exclusions"

capture noisily {
    gen double near = x + 1e-4*y
    gen double level = 1e12 + x
    foreach vars in "y x near" "level x z" {
        preserve
        quietly rangestat (reg) `vars', interval(day -22 2) local(ref)
        rename (`ref') ref_=
        quietly crangestat (reg) `vars', interval(day -22 2) local(got)
        assert "`ref'"=="`got'"
        foreach v of local ref {
            assert `v'==ref_`v' | reldif(`v',ref_`v')<1e-9
        }
        restore
    }
}
if _rc test_fail "rolling regression with large offsets or nearly collinear predictors" "r(`=_rc')"
else test_pass "rolling regression with large offsets or nearly collinear predictors"
print_summary "multivariate_windows"
global CTOOLS_TEST_COMPLETE "checks"
