* A volatile expression must describe the same observations and weights
* in every pass through an estimator, even during factor expansion.
do tests/stata/lib/validate_setup.do
clear
set seed 82716
set obs 20000
gen double x = rnormal()
gen double z = rnormal()
gen double y = 2*x+z+rnormal()
gen byte f = 1+mod(_n,4)
gen byte b = y>0
set seed 579
gen byte chosen = runiform() > .5
local state `c(rngstate)'
foreach cmd in cregress cqreg clogistic cprobit {
    local dep = cond(inlist("`cmd'","clogistic","cprobit"),"b","y")
    foreach rhs in "x z" "x z i.f" {
        foreach kind in if fw {
            local spec = cond("`kind'"=="if","if chosen","[fw=chosen]")
            local expr : subinstr local spec "chosen" "runiform()>.5"
            capture noisily {
                quietly `cmd' `dep' `rhs' `spec'
                matrix reference = e(b)
                matrix variance = e(V)
                local n = e(N)
                set seed 579
                quietly `cmd' `dep' `rhs' `expr'
                assert "`state'" == "`c(rngstate)'"
                assert chosen == e(sample)
                assert `n' == e(N)
                assert mreldif(reference,e(b)) == 0 & mreldif(variance,e(V)) == 0
                if "`kind'"=="fw" assert strpos("`e(wexp)'","runiform()")
            }
            if _rc test_fail "`cmd' evaluates `kind' once (`rhs')" "r(`=_rc')"
            else test_pass "`cmd' evaluates `kind' once (`rhs')"
        }
    }
}
capture noisily {
    set seed 579
    gen double aw = uniform() + .001
    quietly cregress y x z [aw=aw]
    matrix reference = e(b)
    matrix variance = e(V)
    set seed 579
    quietly cregress y x z [aw=uniform()+.001]
    assert mreldif(reference,e(b)) == 0 & mreldif(variance,e(V)) == 0
    local state `c(rngstate)'
    capture predict double h, hat
    assert _rc == 198
    assert "`state'" == "`c(rngstate)'"
}
if _rc test_fail "cregress diagnostics refuse to redraw weights" "r(`=_rc')"
else test_pass "cregress diagnostics refuse to redraw weights"
foreach cmd in cregress cqreg clogistic cprobit {
    local dep = cond(inlist("`cmd'","clogistic","cprobit"),"b","y")
    local opt = cond("`cmd'"=="cqreg",", vce(robust,hsheather)","")
    capture noisily {
        quietly `cmd' `dep' x z [pw=aw] `opt'
        matrix reference = e(b)
        matrix variance = e(V)
        local n = e(N)
        set seed 579
        quietly `cmd' `dep' x z [pw=uniform()+.001] `opt'
        assert e(sample)
        assert "`state'" == "`c(rngstate)'"
        assert `n' == e(N)
        assert mreldif(reference,e(b)) == 0 & mreldif(variance,e(V)) == 0
    }
    if _rc test_fail "`cmd' draws continuous weights once" "r(`=_rc')"
    else test_pass "`cmd' draws continuous weights once"
}
capture noisily {
    quietly summarize x
    quietly cregress y x z [aw=cond(x<r(mean),1,3)]
    capture predict double h1, hat
    assert _rc == 198
    quietly cregress y x z [aw=round(aw)+1]
    quietly predict double h2, hat
    assert h2<.
}
if _rc test_fail "cregress refits distinguish stored results from stable functions" "r(`=_rc')"
else test_pass "cregress refits distinguish stored results from stable functions"
print_summary "estimator_expressions"
global CTOOLS_TEST_COMPLETE "checks"
