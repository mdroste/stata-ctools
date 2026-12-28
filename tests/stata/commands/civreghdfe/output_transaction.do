* Fixed effects, mobility groups, residuals and stored equations must
* either be published together or leave the caller's results alone.
do "tests/stata/lib/validate_setup.do"
clear
set seed 82716
set obs 2000
gen double x = rnormal()
gen double z = rnormal()
gen double y = 2*x+z+rnormal()
gen byte f = 1+mod(_n,4)
gen byte g = mod(_n,25)
gen double zz = x+rnormal()
gen double fixedvar = 177
gen double __hdfe1__Slopeold = 444
label var fixedvar "original"
quietly datasignature
local before `r(datasignature)'

foreach abbrev in on off {
    set varabbrev `abbrev'
    capture noisily {
        quietly civreghdfe y (x=zz), absorb(g#c.z f#c.z)
        foreach opts in "absorb(g#c.z f#c.z) groupvar(fixed)" "absorb(fixed=g#c.z)" {
            capture civreghdfe y (x=zz), `opts'
            assert _rc == 198
            quietly datasignature
            assert "`before'" == "`r(datasignature)'"
            assert "`: variable label fixedvar'" == "original"
        }
    }
    if _rc test_fail "IV slope-only recovery protects existing names (varabbrev `abbrev')" "r(`=_rc')"
    else test_pass "IV slope-only recovery protects existing names (varabbrev `abbrev')"
}
set varabbrev on

capture noisily {
    foreach opts in "absorb(fixed=g) residuals(fixed)" "absorb(g f) groupvar(fixed) residuals(fixed)" ///
        "absorb(g, savefe) residuals(__hdfe1__)" "absorb(fixed=g f) groupvar(fixed)" ///
        "absorb(fixed=g##c.z) residuals(fixedSlope1)" "absorb(_reghdfe_resid=g) residuals2" ///
        "absorb(fixed=g) fevce(bootstrap, reps(5) nodots) residuals(fixed_se)" {
        capture civreghdfe y z (x=zz), `opts'
        assert _rc == 198
        quietly datasignature
        assert "`before'" == "`r(datasignature)'"
    }
}
if _rc test_fail "IV rejects collisions across output options" "r(`=_rc')"
else test_pass "IV rejects collisions across output options"

capture noisily {
    quietly regress y z
    matrix original = e(b)
    estimates store _ivreg2_x
    quietly datasignature
    local before `r(datasignature)'
    global CTOOLS_civreghdfe_fault publish
    capture civreghdfe y z (x=zz), absorb(fixed=g f) groupvar(mob) residuals(rr) savefirst saverf savesfirst
    local rc = _rc
    global CTOOLS_civreghdfe_fault
    assert `rc' == 459 & "`e(cmd)'" == ""
    quietly datasignature
    assert "`before'" == "`r(datasignature)'"
    quietly estimates dir
    assert "`r(names)'" == "_ivreg2_x"
    quietly estimates restore _ivreg2_x
    assert mreldif(e(b), original) == 0
    assert e(sample)
    estimates clear
}
if _rc test_fail "IV late failure rolls back joint outputs and restores saved equations" "r(`=_rc')"
else test_pass "IV late failure rolls back joint outputs and restores saved equations"

capture noisily {
    gen double __hdfe1__ = 410
    quietly civreghdfe y z (x=zz), absorb(ref=g f)
    quietly civreghdfe y z (x=zz), absorb(g f) groupvar(gref)
    quietly civreghdfe y z (x=zz), absorb(g f) residuals(rref)
    quietly civreghdfe y z (x=zz), absorb(fixed=g f) groupvar(mob) residuals(rr) savefirst
    assert fixed == ref & mob == gref & rr == rref
    assert __hdfe1__ == 410 & __hdfe1__Slopeold == 444 & fixedvar == 177
    assert "`e(savefe)'" == "fixed" & "`e(resid)'" == "rr" & "`e(firsteqs)'" == "_ivreg2_x"
    quietly estimates restore _ivreg2_x
    matrix firstfit = e(b)
    quietly civreghdfe y z (x=zz), first
    quietly estimates restore _ivreg2_x
    assert mreldif(e(b), firstfit) == 0
    estimates store __civsys0
    estimates store __civsys1
    quietly civreghdfe y z (x=zz), absorb(g) first rf
    foreach eq in __civsys0 __civsys1 {
        quietly estimates restore `eq'
        assert mreldif(e(b), firstfit) == 0
    }
    estimates clear
}
if _rc test_fail "IV joint outputs use private staging and match separate fits" "r(`=_rc')"
else test_pass "IV joint outputs use private staging and match separate fits"

print_summary "civreghdfe_output_transaction"
global CTOOLS_TEST_COMPLETE "checks"
