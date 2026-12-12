* Variance and sd of large-offset values (1e12 + n) match those of the
* offsets alone, in infinite and sliding windows and on 400,000 rows
do tests/stata/lib/validate_setup.do
set seed 530467
program p1_variance
    foreach n in 10 200 {
        foreach exclude in "" "excludeself" {
            clear
            set obs `n'
            gen time = _n
            gen double x = 1e12 + _n
            gen double small = _n
            crangestat (variance) vx=x (variance) vs=small (sd) sx=x, interval(time . .) `exclude'
            assert abs(vx-vs) < 1e-8
            assert abs(sx^2-vx) < 1e-8
            summarize small
            if "`exclude'" == "" assert abs(vx-r(Var)) < 1e-8
            crangestat (variance) wx=x (variance) ws=small, interval(time -2 2) `exclude'
            assert abs(wx-ws) < 1e-8
        }
    }
    clear
    set obs 400000
    gen time = _n
    gen double x = 1e12 + _n
    crangestat (variance) vx=x, interval(time -99 0)
    assert abs(vx-100*101/12) < 1e-8 in 399900/400000

end

capture noisily p1_variance
if _rc test_fail "P1 variance" "r(`=_rc')"
else test_pass "P1 variance"
print_summary "variance"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
