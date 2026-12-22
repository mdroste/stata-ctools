* civreghdfe: estimates and diagnostics invariant to translating the
* regressors, saved effects and outputs that leave user variables alone,
* refusals (contradictory clusters, saturated models), instrument and
* singleton counts, weights evaluated once, stored labels kept on a failing
* display, and the singleton note.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"
set varabbrev on

clear
set obs 3000
set seed 28112026
gen double z1=rnormal()
gen double z2=rnormal()
gen double u=rnormal()
gen double x=.7*z1+.4*z2+u
gen double y=2*x+.6*u+rnormal()
capture noisily {
    foreach method in liml "gmm2s robust" "cue robust" robust {
        quietly civreghdfe y (x=z1 z2), `method' ffirst
        scalar bx=_b[x]
        scalar jj=e(j)
        scalar ff=e(F_first1)
        scalar pr=e(partial_r2_1)
        scalar lam=e(lambda)
        matrix main_S=e(S)
        capture confirm matrix e(W)
        local have_W=(_rc==0)
        if `have_W' matrix main_W=e(W)
        foreach shift in 2000 10000 {
            replace x=x+`shift'
            replace z1=z1+`shift'
            replace z2=z2+`shift'
            quietly civreghdfe y (x=z1 z2), `method' ffirst
            assert abs(_b[x]-bx)<1e-6
            assert abs(e(j)-jj)<1e-5
            assert abs(e(F_first1)-ff)<1e-4
            assert abs(e(partial_r2_1)-pr)<1e-7
            if "`method'"=="liml" assert abs(e(lambda)-lam)<1e-8
            matrix coordinates=(1,0,`shift' \ 0,1,`shift' \ 0,0,1)
            matrix expected_S=coordinates*main_S*coordinates'
            assert mreldif(expected_S,e(S))<1e-7
            if `have_W' {
                matrix inverse=inv(coordinates)
                matrix expected_W=inverse'*main_W*inverse
                assert mreldif(expected_W,e(W))<1e-7
            }
            confirm matrix r(table)
            replace x=x-`shift'
            replace z1=z1-`shift'
            replace z2=z2-`shift'
        }
    }
}
if _rc test_fail "IV-01 IV-02 IV-16 translation and first-stage diagnostics" "r(`=_rc')"
else test_pass "IV-01 IV-02 IV-16 translation and first-stage diagnostics"

gen long id=ceil(_n/10)
gen byte id2=mod(_n,7)
capture noisily {
    gen double __hdfe9__=987
    gen double __hdfe1x=rnormal()
    quietly civreghdfe y (x=z1 z2), absorb(id id2, savefe) groupvar(gv)
    assert __hdfe9__==987
    confirm variable __hdfe1x __hdfe1__ __hdfe2__ gv
    quietly civreghdfe y (x=z1 z2), absorb(id) depname(alternate) residuals(rr)
    quietly predict double prr, resid
    assert abs(prr-rr)<1e-10
}
if _rc test_fail "IV-04 IV-07 saved effects and original prediction outcome" "r(`=_rc')"
else test_pass "IV-04 IV-07 saved effects and original prediction outcome"

capture civreghdfe y (x=z1 z2), cluster(id) vce(cluster id2)
if _rc==198 test_pass "IV-12 contradictory clusters rejected"
else test_fail "IV-12 contradictory clusters rejected" "r(`=_rc')"

clear
set obs 1000
set seed 28112029
gen id=ceil(_n/10)
gen t=mod(_n-1,10)+1
xtset id t
gen double z1=rnormal()
gen double z2=rnormal()
gen double z4=2*z1
gen double x=.7*L.z1+.4*z2+rnormal()
gen double y=2*x+rnormal()
gen double ex=rnormal()
gen double ex2=2*ex
gen byte f=mod(_n,3)+1
* a lagged instrument collinear with another (L.z4 = 2 L.z1) and one
* listed twice: the counts, lists, estimates and statistics as ivreg2's
local iv03_bad
foreach sp in "y ex (x=L.z1 L.z4 z2)" "y ex (x=L.z1 L.z1 z2)" {
    capture noisily {
        quietly ivreg2 `sp'
        matrix iv03_b = e(b)
        matrix iv03_V = e(V)
        local iv03_ls "`e(collin)'|`e(dups)'|`e(exexog)'|`e(insts)'|`: colfullnames e(b)'"
        foreach s in widstat idstat iddf exexog_ct N rss j jdf {
            scalar iv03_`s' = e(`s')
        }
        quietly civreghdfe `sp'
        if "`e(collin)'|`e(dups)'|`e(exexog)'|`e(insts)'|`: colfullnames e(b)'" != "`iv03_ls'" {
            local iv03_bad `iv03_bad' [`sp': lists `e(collin)'|`e(dups)'|`e(exexog)'|`e(insts)'|`: colfullnames e(b)' vs `iv03_ls']
        }
        if mreldif(e(b), iv03_b) > 1e-10 | mreldif(e(V), iv03_V) > 1e-10 {
            local iv03_bad `iv03_bad' [`sp': b `=mreldif(e(b), iv03_b)' V `=mreldif(e(V), iv03_V)']
        }
        foreach s in widstat idstat iddf exexog_ct N rss j jdf {
            if !(missing(e(`s')) & missing(iv03_`s')) & !(reldif(e(`s'), iv03_`s') < 1e-10) {
                local iv03_bad `iv03_bad' [`sp': `s' `=e(`s')' vs `=iv03_`s'']
            }
        }
    }
    if _rc local iv03_bad `iv03_bad' [`sp': r(`=_rc')]
}
if `"`iv03_bad'"' != "" test_fail "IV-03 duplicate lagged instrument counts" `"`iv03_bad'"'
else test_pass "IV-03 duplicate lagged instrument counts"

replace id=2000+_n in 1/15
capture noisily {
    quietly civreghdfe y ex ex2 (x=z1 z2), absorb(id)
    scalar dropped=e(num_singletons)
    scalar full=e(N_full)
    quietly civreghdfe y ex (x=z1 z2), absorb(id)
    assert e(num_singletons)==dropped & e(N_full)==full
}
if _rc test_fail "IV-06 singleton count survives collinearity refit" "r(`=_rc')"
else test_pass "IV-06 singleton count survives collinearity refit"

set seed 28112030
gen double w=1+runiform()
capture noisily {
    quietly civreghdfe y ex ex2 (x=z1 z2) [aw=w], absorb(id)
    matrix reference=e(b)
    set seed 28112030
    quietly civreghdfe y ex ex2 (x=z1 z2) [aw=1+runiform()], absorb(id)
    assert mreldif(reference,e(b))<1e-12
}
if _rc test_fail "IV-17 weight expression evaluated once" "r(`=_rc')"
else test_pass "IV-17 weight expression evaluated once"

capture noisily {
    quietly civreghdfe y ex (x=z1 z2), cluster(id)
    local cv `"`e(clustvar)'"'
    local vt `"`e(vcetype)'"'
    set cformat %9.0g
    capture noisily civreghdfe, eform(bad)
    assert `"`e(clustvar)'"'==`"`cv'"' & `"`e(vcetype)'"'==`"`vt'"'
}
if _rc test_fail "IV-14 IV-15 display metadata and rank" "r(`=_rc')"
else test_pass "IV-14 IV-15 display metadata and rank"

clear
set obs 10
set seed 28112032
gen id=ceil(_n/2)
forvalues k=1/5 {
    gen double x`k'=rnormal()
}
gen double y=rnormal()
gen double z=rnormal()
capture civreghdfe y x2 x3 x4 x5 (x1=z), absorb(id)
if _rc==504 test_pass "IV-05 saturated absorbed model rejected"
else test_fail "IV-05 saturated absorbed model rejected" "r(`=_rc')"

clear
set obs 1000
set seed 28112033
gen id=ceil(_n/10)
gen double z1=rnormal()
gen double z2=rnormal()
gen double ex=2+rnormal()
gen double x=z1+z2+rnormal()
gen double y=4+2*x+.4*ex+rnormal()
capture noisily {
    quietly ivreghdfe y ex (x=z1 z2), absorb(id#c.ex)
    scalar rr=e(r2)
    scalar yy=e(yy)
    scalar mss=e(mss)
    quietly civreghdfe y ex (x=z1 z2), absorb(id#c.ex)
    assert abs(e(r2)-rr)<1e-7
    assert abs(e(yy)-yy)<1e-6
    assert abs(e(mss)-mss)<1e-6
}
if _rc test_fail "IV-08 slopes-only sums of squares" "r(`=_rc')"
else test_pass "IV-08 slopes-only sums of squares"

gen double _reghdfe_resid=777
local k_before=c(k)
capture noisily {
    global CTOOLS_civreghdfe_fault publish
    capture civreghdfe y ex (x=z1 z2), absorb(id) residuals2
    local rc=_rc
    global CTOOLS_civreghdfe_fault
    assert `rc'==459
    assert _reghdfe_resid==777 & c(k)==`k_before'
}
if _rc test_fail "IV-09 residual replacement waits for successful publication" "r(`=_rc')"
else test_pass "IV-09 residual replacement waits for successful publication"

gen double iw=.3+runiform()
capture noisily {
    quietly ivreg2 y ex (x=z1 z2) [iw=iw]
    scalar fref=e(widstat)
    scalar nn=e(N)
    quietly civreghdfe y ex (x=z1 z2) [iw=iw]
    assert e(N)==nn
    assert abs(e(widstat)-fref)<1e-5
}
if _rc test_fail "IV-13 iweight diagnostics use integer effective N" "r(`=_rc')"
else test_pass "IV-13 iweight diagnostics use integer effective N"

capture noisily {
    capture civreghdfe y ex (x=z1 z2), cluster(id) cformat(bad)
    assert _rc!=0
    assert "`e(clustvar)'"=="id" & "`e(vcetype)'"=="Robust"
}
if _rc test_fail "IV-15 failing coefficient display restores stored labels" "r(`=_rc')"
else test_pass "IV-15 failing coefficient display restores stored labels"

clear
set obs 510
set seed 28112041
gen long id=cond(_n<=500,ceil(_n/10),_n)
gen double z1=rnormal()
gen double z2=rnormal()
gen double x=z1+z2+rnormal()
gen double y=2*x+rnormal()
capture noisily {
    tempfile audit_messages
    run_logged `"`audit_messages'"' : civreghdfe y (x=z1 z2), absorb(id, savefe) groupvar(audit_group) tolerance(1e-10) maxiter(3000) threads(1)
    log_lines `"`audit_messages'"' "dropped 10 singleton observations"
    local singleton_note = r(n) > 0
    log_lines `"`audit_messages'"' "Singleton observations not dropped"
    assert `singleton_note' & r(n) == 0
}
if _rc test_fail "IV-10 IV-11 visible singleton note without internal false warning" "r(`=_rc')"
else test_pass "IV-10 IV-11 visible singleton note without internal false warning"

capture noisily {
    quietly civreghdfe y (x=z1 z2), robust savefirst saverf savesfirst
    local firsteq `e(firsteqs)'
    local rfeq `e(rfeq)'
    local sfeq `e(sfirsteq)'
    quietly estimates restore `firsteq'
    matrix first_b=e(b)
    matrix first_V=e(V)
    quietly estimates restore `rfeq'
    matrix rf_b=e(b)
    matrix rf_V=e(V)
    quietly estimates restore `sfeq'
    matrix sys_b=e(b)
    matrix sys_V=e(V)
    matrix sys_S=e(S)
    replace x=x+10000
    replace z1=z1+10000
    replace z2=z2+10000
    matrix translate=(1,0,0 \ 0,1,0 \ -10000,-10000,1)
    matrix first_b=first_b*translate'
    matrix first_b[1,3]=first_b[1,3]+10000
    matrix first_V=translate*first_V*translate'
    matrix rf_b=rf_b*translate'
    matrix rf_V=translate*rf_V*translate'
    matrix sys_T=J(6,6,0)
    matrix sys_T[1,1]=translate
    matrix sys_T[4,4]=translate
    matrix sys_b=sys_b*sys_T'
    matrix sys_b[1,6]=sys_b[1,6]+10000
    matrix sys_V=sys_T*sys_V*sys_T'
    matrix sys_A=inv(sys_T')
    matrix sys_S=sys_A*sys_S*sys_A'
    quietly civreghdfe y (x=z1 z2), robust savefirst saverf savesfirst
    local firsteq `e(firsteqs)'
    local rfeq `e(rfeq)'
    local sfeq `e(sfirsteq)'
    quietly estimates restore `firsteq'
    assert mreldif(first_b,e(b))<1e-7
    assert mreldif(first_V,e(V))<1e-7
    quietly estimates restore `rfeq'
    assert mreldif(rf_b,e(b))<1e-7
    assert mreldif(rf_V,e(V))<1e-7
    quietly estimates restore `sfeq'
    assert mreldif(sys_b,e(b))<1e-7
    assert mreldif(sys_V,e(V))<1e-7
    assert mreldif(sys_S,e(S))<1e-7
}
if _rc test_fail "IV-01 saved auxiliary coefficients and covariance retain original units" "r(`=_rc')"
else test_pass "IV-01 saved auxiliary coefficients and covariance retain original units"

* IVA-02: noreturn with a collinear instrument (the rerun path) leaves
* the previous estimation results untouched
capture noisily {
    sysuse auto, clear
    quietly gen w2 = 2 * weight
    quietly regress price mpg
    local prev_cmdline `"`e(cmdline)'"'
    civreghdfe price (mpg = weight w2) turn, noreturn
    assert "`e(cmd)'" == "regress"
    assert `"`e(cmdline)'"' == `"`prev_cmdline'"'
    assert missing(e(N_full)) & missing(e(num_singletons))
}
if _rc test_fail "IVA-02 noreturn collinearity rerun leaves previous e()" "r(`=_rc')"
else test_pass "IVA-02 noreturn collinearity rerun leaves previous e()"

print_summary "civreghdfe_translation_and_outputs"
global CTOOLS_TEST_COMPLETE "checks"
