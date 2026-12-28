* An additive shift with an explicit constant leaves the design space,
* sample and structural residuals unchanged, including in bootstrap draws.
do tests/stata/lib/validate_setup.do
clear
set seed 82716
set obs 20000
gen double x = rnormal()
gen double z = rnormal()
gen double y = 2*x+z+rnormal()
gen double zz = x+rnormal()
gen double z2 = x+rnormal()
foreach more in "" z2 {
    foreach opts in "robust ffirst" "vce(bootstrap, reps(20) seed(52) nodots)" {
        capture noisily {
            quietly civreghdfe y z (x=zz `more'), `opts' residuals(original)
            scalar slope = _b[x]
            scalar se = _se[x]
            scalar cons = _b[_cons]
            scalar first = e(F_first1)
            foreach name in rankxx rankzz rankV rankS {
                local expected_`name' = e(`name')
            }
            foreach team in 1 4 {
                foreach shift in 100000 1000000 {
                    gen double big = x + `shift'
                    gen double inst = zz + `shift'
                    foreach pair in "big zz" "x inst" "big inst" {
                        gettoken reg iv : pair
                        quietly civreghdfe y z (`reg'=`iv' `more'), `opts' residuals(res) threads(`team')
                        assert reldif(_b[`reg'],slope)<1e-9 & reldif(_se[`reg'],se)<1e-9
                        assert reldif(_b[_cons],cons-("`reg'"=="big")*`shift'*slope)<1e-9
                        assert abs(res-original)<1e-7
                        assert e(cons)==1 & _se[_cons]>0 & _se[_cons]<.
                        if "`opts'"=="robust ffirst" assert reldif(first,e(F_first1))<1e-7
                        foreach name in rankxx rankzz rankV rankS {
                            assert `expected_`name'' < . & e(`name') == `expected_`name''
                        }
                        drop res
                    }
                    drop big inst
                }
            }
            drop original
        }
        if _rc test_fail "IV intercept translation `more' `opts'" "r(`=_rc')"
        else test_pass "IV intercept translation `more' `opts'"
        keep x z y zz z2
    }
}
print_summary "civreghdfe_intercept_translation"
global CTOOLS_TEST_COMPLETE "checks"
