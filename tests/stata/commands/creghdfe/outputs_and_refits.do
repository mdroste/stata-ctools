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

print_summary "creghdfe_outputs_and_refits"
global CTOOLS_TEST_COMPLETE "checks"
