* creghdfe: an absorb() output that is also an input, replacements undone at
* every failure stage, replay, refusals (overflow, invalid coordinates, one
* cluster), refits on the evaluated sample, and user Mata left alone.
do "tests/stata/lib/validate_setup.do"
set varabbrev on

sysuse auto, clear
clonevar original_turn = turn
capture noisily {
    quietly creghdfe price weight, absorb(original_turn)
    matrix reference = e(b)
    quietly creghdfe price weight, absorb(turn=turn, replace)
    assert mreldif(reference,e(b)) < 1e-10
}
if _rc test_fail "REG-01 output also used as input" "r(`=_rc')"
else test_pass "REG-01 output also used as input"

sysuse auto, clear
gen double myfe=12345
label var myfe "original label"
local oldk=c(k)
capture noisily {
    capture creghdfe price weight, absorb(myfe=make, replace)
    assert _rc != 0
    assert myfe == 12345
    assert c(k)==`oldk'
    local lab : variable label myfe
    assert "`lab'"=="original label"
    foreach fault in outputs post {
        foreach mode in "" fast {
            global CTOOLS_creghdfe_fault `fault'
            capture creghdfe price weight, absorb(myfe=turn, replace) resid `mode'
            local rc=_rc
            global CTOOLS_creghdfe_fault
            assert `rc'==1
            assert myfe==12345
            assert c(k)==`oldk'
        }
    }
}
if _rc test_fail "REG-02 transactional replacements on all failure stages" "r(`=_rc')"
else test_pass "REG-02 transactional replacements on all failure stages"

capture noisily {
    quietly creghdfe price weight, absorb(turn)
    confirm matrix r(table)
    quietly creghdfe
    confirm matrix r(table)
}
if _rc test_fail "REG-05 fit and replay retain coefficient table" "r(`=_rc')"
else test_pass "REG-05 fit and replay retain coefficient table"

capture noisily {
    quietly creghdfe price, absorb(turn) noconstant
    capture confirm matrix e(b)
    assert _rc!=0
}
if _rc test_fail "REG-06 no phantom constant" "r(`=_rc')"
else test_pass "REG-06 no phantom constant"

sysuse auto, clear
gen double huge=price*1e200
capture creghdfe huge weight, absorb(turn)
if _rc==498 test_pass "REG-08 rejects overflowing sums of squares"
else test_fail "REG-08 rejects overflowing sums of squares" "r(`=_rc')"

sysuse auto, clear
gen double lat=100
gen double lon=10
capture creghdfe price weight, absorb(turn) vce(conley, latitude(lat) longitude(lon) cutoff(10))
if _rc==198 test_pass "REG-09 invalid latitude"
else test_fail "REG-09 invalid latitude" "r(`=_rc')"

* A second fit must use the original evaluated sample and preserve user Mata.
clear
set obs 2000
set seed 28112027
gen id=ceil(_n/4)
gen g=mod(_n,4)
replace id=10000 in 1
replace g=9 in 1
gen double x=rnormal()
gen double y=x+rnormal()
set seed 5
gen byte chosen=runiform()<.9 | _n==1
* References: reghdfe on the sample the qualifier picks the first time
* (chosen; x above the mean, with the mean as a literal)
capture noisily {
    quietly reghdfe y x i.g if chosen, absorb(id)
    matrix reference=e(b)
    scalar nn=e(N)
    set seed 5
    quietly creghdfe y x i.g if runiform()<.9 | _n==1, absorb(id)
    assert mreldif(reference,e(b))<1e-7 & e(N)==nn
    quietly summarize x
    local m=string(r(mean),"%21.17g")
    quietly reghdfe y x i.g if x>`m', absorb(id)
    matrix reference=e(b)
    scalar nn=e(N)
    quietly summarize x
    quietly creghdfe y x i.g if x>r(mean), absorb(id)
    assert mreldif(reference,e(b))<1e-7 & e(N)==nn
}
if _rc test_fail "REG-03 freeze random and r() qualifiers across refits" "r(`=_rc')"
else test_pass "REG-03 freeze random and r() qualifiers across refits"

clear
set obs 200
set seed 28112028
gen pid=_n
gen firm=ceil(runiform()*5)
gen y=rnormal()
gen x=rnormal()
expand 2
bysort pid: gen inv=ceil(runiform()*30) if _n==1
bysort pid: replace inv=mod(inv[1],30)+1 if _n==2
replace firm=99 if pid==1
gen g=mod(pid,3)
replace g=7 if pid==1
capture noisily {
    mata: _g=42; _s="mine"; _k=7; _i=8; _r=9
    quietly reghdfe y x i.g, absorb(firm inv) group(pid) individual(inv)
    matrix reference=e(b)
    quietly creghdfe y x i.g, absorb(firm inv) group(pid) individual(inv)
    assert mreldif(reference,e(b))<1e-7
    mata: assert(_g==42 & _s=="mine" & _k==7 & _i==8 & _r==9)
    mata: mata drop _g _s _k _i _r
}
if _rc test_fail "REG-04 individual refit leaves Mata untouched" "r(`=_rc')"
else test_pass "REG-04 individual refit leaves Mata untouched"

sysuse auto, clear
gen byte onecluster=1
capture noisily creghdfe price weight, absorb(turn) vce(cluster onecluster)
if _rc==498 test_pass "REG-07 explicit one-cluster diagnostic"
else test_fail "REG-07 explicit one-cluster diagnostic" "r(`=_rc')"
capture noisily {
    quietly creghdfe price weight length, absorb(turn) vce(cluster turn foreign)
    assert e(V)[1,1]>0
}
if _rc test_fail "REG-10 repaired covariance remains usable" "r(`=_rc')"
else test_pass "REG-10 repaired covariance remains usable"

* REG-11 to REG-15: the fit's overlap with Stata's e(sample) post (a plain
* model large enough for it: fitstart, _creghdfe_async, ctools_async.h).
* $CTOOLS_creghdfe_async off fits in one call; trace records whether the fit
* overlapped and how many of its calls to Stata waited for the second call.
clear
set seed 2026
set obs 120000
generate double x1 = rnormal()
generate double x2 = rnormal()
generate double x3 = rnormal()
generate long g = runiformint(1, 40)
generate long h = runiformint(1, 300)
replace h = -_n if mod(_n, 211) == 0
generate long cl = runiformint(1, 500)
generate double w = 0.5 + runiform()
generate double y = 1 + x1 - x2 + g / 10 + rnormal()
replace y = . if mod(_n, 997) == 0
local k0 = c(k)
tempfile before_async
quietly save `before_async'
local REG11_ok 1
foreach spec in "y x1-x3, absorb(g h)" "y x1-x3 [aw=w], absorb(g h) vce(cluster cl)" ///
    "y x1-x3 if x1 > -1, absorb(g) vce(robust)" "y x1 x2 x3, absorb(h) noconstant" {
    global CTOOLS_creghdfe_async off
    quietly creghdfe `spec'
    tempname sb sV
    matrix `sb' = e(b)
    matrix `sV' = e(V)
    local s_scalars
    foreach s in N df_r df_a r2 r2_within rss tss F rmse ll N_clust {
        local s_scalars `s_scalars' `: display %21x cond(missing(e(`s')), -1, e(`s'))'
    }
    quietly generate byte s_seq = e(sample)
    global CTOOLS_creghdfe_async trace
    global CTOOLS_creghdfe_async_last
    quietly creghdfe `spec'
    local a_scalars
    foreach s in N df_r df_a r2 r2_within rss tss F rmse ll N_clust {
        local a_scalars `a_scalars' `: display %21x cond(missing(e(`s')), -1, e(`s'))'
    }
    quietly count if s_seq != e(sample)
    local esame = r(N) == 0
    drop s_seq
    if !(mreldif(e(b), `sb') == 0 & mreldif(e(V), `sV') == 0 & "`s_scalars'" == "`a_scalars'" & ///
        `esame' & "`: colfullnames e(b)'" == "`: colfullnames `sb''" & "$CTOOLS_creghdfe_async_last" == "1 0") {
        local REG11_ok 0
        di as error "overlap differs: `spec' (trace $CTOOLS_creghdfe_async_last)"
    }
}
global CTOOLS_creghdfe_async
global CTOOLS_creghdfe_async_last
if `REG11_ok' test_pass "REG-11 an overlapped fit equals the fit in one call"
else test_fail "REG-11 an overlapped fit equals the fit in one call" "differs"

quietly creghdfe y x1-x3, absorb(g h)
matrix ref_b = e(b)
matrix ref_V = e(V)
foreach fault in between finish {
    quietly regress y x1
    global CTOOLS_creghdfe_fault `fault'
    capture quietly creghdfe y x1-x3, absorb(g h)
    local crc = _rc
    global CTOOLS_creghdfe_fault
    capture confirm matrix e(b)
    local noresults = _rc != 0 & "`e(cmd)'" == ""
    capture cf _all using `before_async'
    local same = !_rc & c(k) == `k0'
    if `crc' & `noresults' & `same' test_pass "REG-12 an overlap failure (`fault') leaves no results"
    else test_fail "REG-12 an overlap failure (`fault') leaves no results" "rc `crc' results gone `noresults' data same `same'"
    quietly creghdfe y x1-x3, absorb(g h)
    if mreldif(e(b), ref_b) == 0 & mreldif(e(V), ref_V) == 0 test_pass "REG-13 the next fit after an overlap failure (`fault')"
    else test_fail "REG-13 the next fit after an overlap failure (`fault')" "differs"
}

* a failure of the fit itself after the sample is posted: the same error as
* in one call, and no results
global CTOOLS_creghdfe_async off
quietly regress y x1
capture quietly creghdfe y x1-x3, absorb(g h cl) iterate(1)
local rc_one = _rc
global CTOOLS_creghdfe_async
quietly regress y x1
capture quietly creghdfe y x1-x3, absorb(g h cl) iterate(1)
local rc_two = _rc
capture confirm matrix e(b)
if `rc_one' == 430 & `rc_two' == 430 & _rc != 0 & "`e(cmd)'" == "" test_pass "REG-14 a failure after the e(sample) post"
else test_fail "REG-14 a failure after the e(sample) post" "rc `rc_one' and `rc_two'"

* a small fit is finished in the first call: the fault hooks never run
sysuse auto, clear
global CTOOLS_creghdfe_fault between
capture quietly creghdfe price weight length, absorb(rep78)
local crc = _rc
global CTOOLS_creghdfe_fault
if !`crc' & "`e(cmd)'" == "creghdfe" test_pass "REG-15 a small fit posts as usual"
else test_fail "REG-15 a small fit posts as usual" "rc `crc'"

* RGA-01: an omitted interaction with a base part (1b.rep78#1o.foreign, an
* empty cell) still posts buildfvinfo, so margins finds it not estimable
sysuse auto, clear
capture noisily {
    quietly reghdfe price i.rep78#i.foreign if rep78 != 2, noabsorb
    quietly margins rep78#foreign
    matrix m_ref = r(table)
    quietly creghdfe price i.rep78#i.foreign if rep78 != 2
    quietly margins rep78#foreign
    matrix m_c = r(table)
    assert colsof(m_c) == colsof(m_ref) & colsof(m_c) == 8
    assert missing(m_c[1,2]) & missing(m_ref[1,2])
    forvalues j = 1/8 {
        if `j' != 2 assert reldif(m_c[1,`j'], m_ref[1,`j']) < 1e-8 & reldif(m_c[2,`j'], m_ref[2,`j']) < 1e-7
    }
}
if _rc test_fail "RGA-01 margins after an omitted base-level interaction" "r(`=_rc')"
else test_pass "RGA-01 margins after an omitted base-level interaction"

* RGA-02: a weight expression naming r() is evaluated before helpers
* replace r(); e(wexp) keeps it as typed
sysuse auto, clear
capture noisily {
    quietly creghdfe price mpg [aw=weight], absorb(rep78)
    matrix b_ref = e(b)
    quietly summarize weight
    quietly creghdfe price mpg [aw=weight/r(mean)], absorb(rep78)
    assert mreldif(e(b), b_ref) < 1e-10
    assert `"`e(wexp)'"' == "= weight/r(mean)"
}
if _rc test_fail "RGA-02 r() in a weight expression" "r(`=_rc')"
else test_pass "RGA-02 r() in a weight expression"

* RHD-01: without _cons in e(b), the saved effects hold the constant (the
* first effect with an intercept), as reghdfe's: every saved variable equals
* reghdfe's, and xb, the effects and the residual add up to y. In the last
* two models a slope comes first, and in the very last the slopes span the
* constant (the slope variable is constant within the level).
sysuse auto, clear
quietly drop if missing(rep78)
generate double z = 2 * rep78 + 1
local spec1 "absorb(foreign, savefe)"
local spec2 "absorb(foreign rep78, savefe)"
local spec3 "absorb(FE=foreign)"
local spec4 "absorb(foreign##c.turn, savefe)"
local spec5 "absorb(foreign#c.turn, savefe)"
local spec6 "absorb(rep78#c.turn foreign, savefe)"
local spec7 "absorb(rep78#c.z foreign, savefe)"
foreach wgt in "" "[aw=length]" {
    forvalues i = 1/7 {
        capture noisily {
            local slopevar = cond(`i' == 7, "z", "turn")
            quietly reghdfe price weight mpg `wgt', `spec`i'' resid(ref_e) noconstant tolerance(1e-11)
            unab saved : `=cond(`i' == 3, "FE", "__hdfe*")'
            foreach v of local saved {
                rename `v' ref_`v'
            }
            quietly creghdfe price weight mpg `wgt', `spec`i'' resid(e) noconstant tolerance(1e-11)
            quietly predict double xb, xb
            quietly predict double d, d
            quietly generate double total = 0
            foreach v of local saved {
                assert reldif(`v', ref_`v') < 1e-7
                quietly replace total = total + `v' * cond(strpos("`v'", "Slope"), `slopevar', 1)
            }
            assert reldif(xb + total + e, price) < 1e-7 & reldif(total, d) < 1e-7
        }
        if _rc test_fail "RHD-01 noconstant `spec`i'' `wgt'" "r(`=_rc')"
        else test_pass "RHD-01 noconstant `spec`i'' `wgt'"
        foreach v in __hdfe* FE* ref_* e xb d total {
            capture drop `v'
        }
    }
}

* RHD-03: base levels are not listed as empty cells, and pwcompare sees the
* design as after reghdfe, below and above the size of the overlapped fit
foreach n in 74 120000 {
    capture noisily {
        sysuse auto, clear
        if `n' > 74 {
            expand ceil(`n'/_N)
            set seed 1
            quietly replace price = price + 100*rnormal()
        }
        quietly reghdfe price i.rep78, absorb(foreign)
        quietly pwcompare rep78
        local balanced = r(balanced)
        quietly creghdfe price i.rep78, absorb(foreign)
        tempfile shown
        quietly log using "`shown'", text replace name(rhd03)
        noisily ereturn display
        quietly log close rhd03
        mata: st_local("empty", strofreal(any(strpos(cat(st_local("shown")), "(empty)"))))
        mata: st_local("table", strofreal(any(strpos(cat(st_local("shown")), "rep78"))))
        assert `table' & !`empty'
        quietly pwcompare rep78
        assert r(balanced) == `balanced'
    }
    if _rc test_fail "RHD-03 base level display, `n' rows" "r(`=_rc')"
    else test_pass "RHD-03 base level display, `n' rows"
    capture log close rhd03
}

* LRG-02: the saved effects of a rolling panel (long chains of ids and days)
* are recovered at the default options, and add up to the fit
clear
set obs 20000
set seed 5
gen id = _n
gen start = ceil(_n/5)
gen double a = rnormal()
expand 4
bysort id: gen day = start + _n - 1
gen double z = rnormal()
gen double x = rnormal() + a
gen double y = x + a + sin(day/50) + rnormal()
foreach spec in "absorb(I=id D=day)" "absorb(I=id D=day##c.z)" {
    capture noisily {
        quietly creghdfe y x, `spec' resid(e)
        quietly predict double xb, xb
        quietly gen double gap = abs(y - xb - I - D - e)
        if strpos("`spec'", "##") quietly replace gap = abs(y - xb - I - D - DSlope1*z - e)
        quietly summarize gap
        noisily display "largest gap: " r(max)
        assert r(N) == _N & r(max) < 1e-6
    }
    if _rc test_fail "LRG-02 `spec'" "r(`=_rc')"
    else test_pass "LRG-02 `spec'"
    capture drop I D* e xb gap
}

* No reported constant and every regressor omitted: e(b) and e(V) are zeros;
* without regressors there is none
sysuse auto, clear
generate z = 2*foreign
foreach spec in "price weight, absorb(foreign#c.weight)" "price z, absorb(foreign) noconstant" {
    capture noisily {
        quietly reghdfe `spec'
        local names : colfullnames e(b)
        quietly creghdfe `spec'
        local got : colfullnames e(b)
        assert "`got'" == "`names'" & el(e(b), 1, 1) == 0 & el(e(V), 1, 1) == 0
        quietly test `=word("`spec'", 2)'
    }
    if _rc test_fail "omitted regressors only: `spec'" "r(`=_rc')"
    else test_pass "omitted regressors only: `spec'"
}
capture noisily {
    quietly creghdfe price, absorb(foreign) noconstant
    capture confirm matrix e(b)
    assert _rc
}
if _rc test_fail "no regressors and no constant: no e(b)" "r(`=_rc')"
else test_pass "no regressors and no constant: no e(b)"

* A factor-variable outcome with several levels is refused with e() kept
capture noisily {
    quietly regress price mpg
    capture quietly creghdfe i.foreign mpg, absorb(rep78)
    assert _rc == 9 & "`e(cmd)'" == "regress"
    quietly summarize mpg
    local mean = r(mean)
    quietly creghdfe 1.foreign weight if mpg > r(mean), absorb(rep78)
    local n = e(N)
    quietly reghdfe 1.foreign weight if mpg > `mean', absorb(rep78)
    assert e(N) == `n'
}
if _rc test_fail "factor-variable outcome: refused with e() kept, r() readable" "r(`=_rc')"
else test_pass "factor-variable outcome: refused with e() kept, r() readable"

print_summary "creghdfe_outputs_and_refits"
global CTOOLS_TEST_COMPLETE "checks"
