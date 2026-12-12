/* Failures late in a call, in cjoinby, crangejoin, creshape, ctsfill,
   ccollapse and cgeonear. Each wrapper's fault hook $CTOOLS_<command>_fault
   fails the call at the named stage. A failure after the result was
   committed (stage "committed") keeps the result: the data equal those of a
   call that succeeds. A failure before that (after outputs were made, or
   while the data are being changed) leaves the data as they were.
   _ctools_rb_state (lib/rollback_helpers.do) describes the data: values,
   variables, types, formats, labels, characteristics, sort marker and
   c(changed). */
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/rollback_helpers.do"
tempfile usingdata master
set obs 4
gen byte g=ceil(_n/2)
gen strL payload="using"+string(_n)
quietly save `usingdata'
clear
set obs 2
gen byte g=_n
gen strL original="master"+string(_n)
quietly save `master'
quietly cjoinby g using `usingdata'
_ctools_rb_state
local want `"`r(state)'"'
quietly use `master', clear
global CTOOLS_cjoinby_fault committed
capture cjoinby g using `usingdata'
local rc=_rc
global CTOOLS_cjoinby_fault
_ctools_rb_state
local state `"`r(state)'"'
mata: st_local("same", strofreal(st_local("state") == st_local("want")))
if `rc'==1 & `same' test_pass "cjoinby fault committed keeps the joined result"
else test_fail "cjoinby fault committed keeps the joined result" "r(`rc'), the data differ from a successful call's"
clear
set obs 2
gen byte g=_n
gen double t=_n
gen strL payload="using"+string(_n)
quietly save `usingdata', replace
clear
set obs 2
gen byte g=_n
gen double t=_n
gen strL original="master"+string(_n)
quietly save `master', replace
quietly crangejoin t 0 0 using `usingdata', by(g)
_ctools_rb_state
local want `"`r(state)'"'
quietly use `master', clear
global CTOOLS_crangejoin_fault committed
capture crangejoin t 0 0 using `usingdata', by(g)
local rc=_rc
global CTOOLS_crangejoin_fault
_ctools_rb_state
local state `"`r(state)'"'
mata: st_local("same", strofreal(st_local("state") == st_local("want")))
if `rc'==1 & `same' test_pass "crangejoin fault committed keeps the joined result"
else test_fail "crangejoin fault committed keeps the joined result" "r(`rc'), the data differ from a successful call's"
clear
set seed 281106
set obs 100
gen id=ceil(_n/2)
gen j=mod(_n,2)+1
gen double x=rnormal()
quietly regress x j
local N=e(N)
* like reshape, creshape keeps the request's settings (_dta[ReS_*]) with the
* data when it fails: the data as they were, with the settings native
* reshape declares for this request
preserve
quietly reshape i id
quietly reshape j j
quietly reshape xij x
_ctools_rb_state
local want `"`r(state)'"'
restore
global CTOOLS_creshape_fault schema
capture creshape wide x, i(id) j(j)
local rc=_rc
global CTOOLS_creshape_fault
_ctools_rb_state
local state `"`r(state)'"'
capture noisily {
    assert `rc'==1
    mata: assert(st_local("state") == st_local("want"))
    quietly count if e(sample)
    assert r(N)==`N'
}
if _rc test_fail "creshape fault schema keeps the data and e(sample)" "r(`=_rc')"
else test_pass "creshape fault schema keeps the data and e(sample)"
clear
set obs 10
gen id=1
gen t=2*_n
tsset id t
_ctools_rb_state
local want `"`r(state)'"'
global CTOOLS_ctsfill_route stage
global CTOOLS_ctsfill_fault grow
capture ctsfill
local rc=_rc
global CTOOLS_ctsfill_route
global CTOOLS_ctsfill_fault
_ctools_rb_state
local state `"`r(state)'"'
capture noisily {
    assert `rc'==909
    mata: assert(st_local("state") == st_local("want"))
}
if _rc test_fail "ctsfill fault grow keeps the data and sort order" "r(`=_rc')"
else test_pass "ctsfill fault grow keeps the data and sort order"
sysuse auto, clear
preserve
collapse (mean) price, by(foreign)
tempfile collapsed
quietly save `collapsed'
restore
_ctools_rb_state
local want `"`r(state)'"'
global CTOOLS_ccollapse_fault computed
capture ccollapse (mean) price, by(foreign)
local rc=_rc
global CTOOLS_ccollapse_fault
_ctools_rb_state
local state `"`r(state)'"'
capture noisily {
    assert `rc'==1
    mata: assert(st_local("state") == st_local("want"))
    ccollapse (mean) price, by(foreign)
    cf _all using `collapsed'
    assert _N==2 & c(k)==2
}
if _rc test_fail "ccollapse fault computed keeps the data, and a later call works" "r(`=_rc')"
else test_pass "ccollapse fault computed keeps the data, and a later call works"
clear
set obs 2
gen uid=_n
gen lat=_n
gen lon=_n
quietly save `usingdata', replace
rename uid id
_ctools_rb_state
local want `"`r(state)'"'
global CTOOLS_cgeonear_fault outputs
capture cgeonear id lat lon using `usingdata', neighbors(uid lat lon) long nearcount(1)
local rc=_rc
global CTOOLS_cgeonear_fault
_ctools_rb_state
local state `"`r(state)'"'
capture noisily {
    assert `rc'==909
    mata: assert(st_local("state") == st_local("want"))
}
if _rc test_fail "cgeonear fault outputs keeps the data" "r(`=_rc')"
else test_pass "cgeonear fault outputs keeps the data"
clear
set obs 2
gen double g=_n
gen double t=_n
quietly save `usingdata', replace
clear
set obs 2
gen byte g=_n
gen double t=_n
_ctools_rb_state
local want `"`r(state)'"'
global CTOOLS_crangejoin_fault widen
capture crangejoin t 0 0 using `usingdata', by(g)
local rc=_rc
global CTOOLS_crangejoin_fault
_ctools_rb_state
local state `"`r(state)'"'
capture noisily {
    assert `rc'==1
    mata: assert(st_local("state") == st_local("want"))
    assert "`: type g'"=="byte"
}
if _rc test_fail "crangejoin fault widen keeps the key storage and data" "r(`=_rc')"
else test_pass "crangejoin fault widen keeps the key storage and data"
clear
set obs 3
gen byte g=_n
gen double x=_n
_ctools_rb_state
local want `"`r(state)'"'
global CTOOLS_ccollapse_fault outputs
capture ccollapse (mean) x, by(g)
local rc=_rc
global CTOOLS_ccollapse_fault
_ctools_rb_state
local state `"`r(state)'"'
capture noisily {
    assert `rc'==909
    mata: assert(st_local("state") == st_local("want"))
}
if _rc test_fail "ccollapse fault outputs keeps the data" "r(`=_rc')"
else test_pass "ccollapse fault outputs keeps the data"
print_summary "late fault rollback"
global CTOOLS_TEST_COMPLETE "checks"
