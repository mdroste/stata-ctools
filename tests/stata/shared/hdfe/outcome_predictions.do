* predict after creghdfe and civreghdfe: the statistics that need the
* outcome (d, xbd, dresiduals, residuals) refuse when it is dropped, with or
* without variable abbreviation and for a lagged outcome; residuals equal
* residuals().
do tests/stata/lib/validate_setup.do
set seed 1201
clear
set obs 160
gen double x=rnormal()
gen double z=rnormal()
gen double d=.7*z+rnormal()
gen int id=ceil(_n/10)
gen double y=2*x+3*d+id+rnormal()
gen double y_wrong=1000
gen int time=_n
tsset time
tempfile original
save `original'
foreach estimator in creghdfe civreghdfe {
    foreach abbrev in on off {
        foreach outcome in y L.y {
            use `original', clear
            set varabbrev `abbrev'
            capture noisily {
                if "`estimator'"=="creghdfe" quietly creghdfe `outcome' x, absorb(id) residuals(res)
                else quietly civreghdfe `outcome' x (d=z), absorb(id) residuals(res)
                predict double fitted, xbd
                drop y
                foreach stat in d xbd dresiduals {
                    capture predict double bad, `stat'
                    assert _rc==111
                    capture confirm variable bad, exact
                    assert _rc==111
                }
                predict double xb, xb
                predict double stdp, stdp
                predict double residual, residuals
                assert residual==res if e(sample)
            }
            local name "`estimator' `outcome', varabbrev `abbrev': no d, xbd or dresiduals without the outcome; residuals = residuals()"
            if _rc test_fail "`name'" "r(`=_rc')"
            else test_pass "`name'"
        }
    }
}
* IV residuals without absorption read the outcome as well, including partial().
foreach partial in "" "partial(x)" {
    use `original', clear
    set varabbrev on
    capture noisily {
        quietly civreghdfe y x (d=z), `partial'
        drop y
        capture predict double bad, residuals
        assert _rc==111
        capture confirm variable bad, exact
        assert _rc==111
    }
    local name = cond("`partial'" == "", "civreghdfe residuals without absorb() need the outcome", "civreghdfe residuals with `partial' need the outcome")
    if _rc test_fail "`name'" "r(`=_rc')"
    else test_pass "`name'"
}
set varabbrev on
print_summary "hdfe_outcome_predictions"
global CTOOLS_TEST_COMPLETE "checks"
