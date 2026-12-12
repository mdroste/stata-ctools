* Distinguish the compiled IV fit from both original IV implementations.
do tests/stata/lib/validate_setup.do
set seed 112214
quietly civreghdfe, version
local plugin `e(version)'
assert "`plugin'" != "" & "`e(ivreg2cmd)'" == "civreghdfe"
local original `e(ivreg2_version)'
local embedded `e(ivreghdfe_ivreg2_version)'
quietly ivreg2, version
assert "`e(version)'" == "`original'"
quietly ivreghdfe, version
assert "`e(version)'" == "`embedded'"
set obs 500
gen double z = rnormal()
gen double v = rnormal()
gen double w = rnormal()
gen double t = rnormal()
gen double x = z + v + rnormal()
gen double d = t - v + rnormal()
gen double y = x - d + .4*w + rnormal()
gen double wt = 1
gen long g = mod(_n,13)
quietly civreghdfe y w (x=z v), absorb(g) iterate(.)
estimates store model
quietly regress y w
quietly estimates restore model
assert "`e(version)' `e(ivreg2cmd)'" == "`plugin' civreghdfe"
assert "`e(ivreg2_version)' `e(ivreghdfe_ivreg2_version)'" == "`original' `embedded'"
quietly civreghdfe
estimates clear
test_pass "standalone version, two IV pins and native identity after restoration"

foreach q in 0.99 1.01 {
    replace wt = `q' in 1
    foreach endog in x "x d" {
        foreach cmd in ivreg2 ivreghdfe civreghdfe {
            quietly `cmd' y w (`endog'=z v t) [iw=wt], first
            assert e(N) == floor(499 + `q')
            if "`cmd'"=="ivreg2" {
                matrix first = e(first)
                foreach stat in idstat widstat idp {
                    scalar ref_`stat' = e(`stat')
                }
            }
            else {
                assert mreldif(e(first),first) < 1e-7
                foreach stat in idstat widstat idp {
                    assert abs(e(`stat')/ref_`stat'-1) < 1e-7
                }
            }
        }
    }
}
test_pass "fractional iweights straddling 500, one and two endogenous regressors"

replace wt=.2+runiform()*w^2
foreach opt in "partial(w)" "partial(_cons)" "partial(w) noconstant" {
    quietly ivreg2 y w (x=z t v) [aw=wt] if _n<=425, `opt'
    quietly predict double wanted, residuals
    quietly civreghdfe y w (x=z t v) [aw=wt] if inrange(_n,1,425), `opt' compat(ivreg2)
    quietly predict double delegated, residuals
    assert delegated==wanted
    drop delegated
    quietly civreghdfe y w (x=z t v) [aw=wt] if _n<=425, `opt'
    quietly predict double ref, residuals compat(ivreg2)
    quietly predict double got, residuals
    quietly predict double subset if _n>425, residuals compat(ivreg2)
    assert reldif(ref,wanted)<1e-7
    assert subset==ref if _n>425
    assert missing(subset) if _n<=425
    quietly count if reldif(got,ref)>1e-7
    assert r(N)>0
    local nc
    if strpos("`opt'","noconstant") local nc noconstant
    quietly civreghdfe y w (x=z t v) [aw=wt] if _n<=425, `nc'
    predict double full, residuals
    assert reldif(got,full)<1e-7
    capture predict double invalid, residuals compat(ivreg2)
    assert _rc==198
    drop wanted ref subset got full
}
test_pass "weighted FWL and requested ivreg2 prediction, including out of sample"

gen byte a = mod(_n,4)
gen double close_w = w + 1e-6*rnormal()
foreach cmd in ivreg2 ivreghdfe {
    foreach opt in "cue kclass(1) robust" "cue fuller(1) robust" "fvall" "fvsep" "useqr" "fastregress poolsize(1)" {
        if "`cmd'"=="ivreg2" & strpos("`opt'","fastregress") continue
        local spec y w (x=z v t)
        if inlist("`opt'","fvall","fvsep") local spec y i.a##c.w (x=z v i.a#c.t)
        if "`opt'"=="useqr" local spec y w close_w (x=z v t)
        if "`cmd'"=="ivreghdfe" & !strpos("`opt'","cue") local opt `opt' absorb(g)
        quietly `cmd' `spec', `opt'
        local model `e(model)'
        local title `"`e(title)'"'
        local names : colfullnames e(b)
        local exexog0 `e(exexog0)'
        foreach stat in j rankxx rankzz converged {
            scalar ref_`stat' = e(`stat')
        }
        foreach mat in b V S W {
            capture matrix ref_`mat'=e(`mat')
            local rc_`mat' = _rc
        }
        quietly civreghdfe `spec', `opt' compat(`cmd')
        assert "`e(cmd)' `e(ctools_cmd)'"=="`cmd' civreghdfe"
        assert "`e(model)'"=="`model'" & `"`e(title)'"'==`"`title'"'
        assert "`: colfullnames e(b)'"=="`names'" & "`e(exexog0)'"=="`exexog0'"
        foreach stat in j rankxx rankzz converged {
            assert e(`stat') == ref_`stat'
        }
        foreach mat in b V S W {
            capture matrix got_`mat'=e(`mat')
            assert _rc==`rc_`mat''
            if !`rc_`mat'' assert mreldif(got_`mat',ref_`mat')==0
        }
        quietly civreghdfe
    }
}
capture civreghdfe y (x=z v), absorb(g) compat(ivreg2)
assert _rc==198
test_pass "reference IV expansion, QR, mixed CUE options, pooling and replay"

capture noisily {
    sysuse auto, clear
    sort foreign
    foreach cmd in ivreg2 ivreghdfe {
        quietly by foreign: `cmd' price (mpg=length) if weight>2000 [fw=rep78], robust
        matrix bby = e(b)
        matrix vby = e(V)
        local nby = e(N)
        gen byte expected = e(sample)
        quietly by foreign: civreghdfe price (mpg=length) if weight>2000 [fw=rep78], robust compat(`cmd')
        assert mreldif(bby,e(b))==0 & mreldif(vby,e(V))==0
        assert e(N)==`nby' & e(sample)==expected
        drop expected
    }
}
if _rc test_fail "reference IV restricts each by-group with weights and a qualifier" "r(`=_rc')"
else test_pass "reference IV restricts each by-group with weights and a qualifier"

print_summary "IV reference controls"
global CTOOLS_TEST_COMPLETE "checks"
