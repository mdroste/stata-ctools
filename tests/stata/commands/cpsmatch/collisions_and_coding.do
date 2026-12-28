* cpsmatch refuses inputs named like its outputs and leaves them alone,
* refuses invalid options, and matches nothing (missing ATT) when a caliper,
* a bandwidth or the treatment coding leaves no match.
do "tests/stata/lib/validate_setup.do"
version 16
set seed 9854
clear
set obs 10
gen t=mod(_n,2)
gen double p=_n/11
gen y=_n
gen double _pscore=p
* psmatch2 drops the user's _pscore and then stops with r(111); cpsmatch
* stops with the same code before touching it
preserve
capture psmatch2 t, pscore(_pscore) outcome(y)
local rc_ref=_rc
restore
capture cpsmatch t, pscore(_pscore) outcome(y)
local rc=_rc
capture assert `rc_ref'!=0 & `rc'==`rc_ref' & _pscore==p
if _rc test_fail "cpsmatch refuses pscore(_pscore) and leaves it unchanged" "rc `rc', psmatch2 `rc_ref'"
else test_pass "cpsmatch refuses pscore(_pscore) and leaves it unchanged"
drop _pscore
capture psmatch2 t, pscore(p) neighbor(0)
local ref1=_rc
capture drop _*
capture psmatch2 t, pscore(p) kerneltype(unknown)
local ref2=_rc
capture drop _*
capture cpsmatch t, pscore(p) neighbor(0)
local rc1=_rc
capture cpsmatch t, pscore(p) kerneltype(unknown)
local rc2=_rc
if `ref1' & `ref2' & `rc1'==`ref1' & `rc2'==`ref2' test_pass "cpsmatch neighbor(0) and kerneltype(unknown) refused"
else test_fail "cpsmatch neighbor(0) and kerneltype(unknown) refused" "rc `rc1' and `rc2', psmatch2 `ref1' and `ref2'"
capture noisily {
    psmatch2 t, pscore(p) outcome(y) caliper(-1)
    assert missing(r(att))
    assert _nn==0 if t==1
    capture drop _*
    cpsmatch t, pscore(p) outcome(y) caliper(-1)
    assert missing(r(att))
    assert _nn==0 if t==1
}
if _rc test_fail "cpsmatch caliper(-1): no treated row matched, missing ATT" "r(`=_rc')"
else test_pass "cpsmatch caliper(-1): no treated row matched, missing ATT"
capture noisily {
    capture drop _*
    psmatch2 t, pscore(p) outcome(y) kernel bwidth(0)
    assert missing(r(att))
    capture drop _*
    cpsmatch t, pscore(p) outcome(y) kernel bwidth(0)
    assert missing(r(att))
}
if _rc test_fail "cpsmatch kernel bwidth(0): missing ATT" "r(`=_rc')"
else test_pass "cpsmatch kernel bwidth(0): missing ATT"
replace t=2*t
capture noisily {
    capture drop _*
    psmatch2 t, pscore(p) outcome(y)
    assert missing(r(att))
    assert _nn == 0
    assert missing(_weight) if t==0
    capture drop _*
    cpsmatch t, pscore(p) outcome(y)
    assert missing(r(att))
    assert _nn == 0
    * psmatch2 leaves the controls' _weight missing
    assert missing(_weight) if t==0
}
if _rc test_fail "cpsmatch treatment coded 0/2: no match, missing ATT and control weights" "r(`=_rc')"
else test_pass "cpsmatch treatment coded 0/2: no match, missing ATT and control weights"
* Without ai(), neither an exact name nor a unique abbreviation is an
* output. Exercise both on a sample with observations off support.
clear
input t x y z
0 0 4 5
0 5 2 5
0 2 1 4
1 0 2 1
1 5 1 2
1 9 3 5
end
gen _self_yesterday = _n
gen _self_z = 100 + _n
foreach abbrev in on off {
    preserve
    set varabbrev `abbrev'
    capture noisily {
        cpsmatch t, mahalanobis(x) outcome(y z) caliper(.0001)
        assert _support[6] == 0 & missing(_y[6]) & missing(_z[6])
        assert _self_yesterday == _n & _self_z == 100 + _n
    }
    if _rc test_fail "cpsmatch protects unrelated _self_ variables (varabbrev `abbrev')" "r(`=_rc')"
    else test_pass "cpsmatch protects unrelated _self_ variables (varabbrev `abbrev')"
    restore
}
set varabbrev on
print_summary "cpsmatch_collisions_and_coding"
    global CTOOLS_TEST_COMPLETE "checks"
