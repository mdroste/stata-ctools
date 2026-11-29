* Regression coverage for audit A01-A29. Run from the repository root.
version 16
clear all
set more off
set seed 9854
adopath ++ build
local candidate : environment CTOOLS_TEST_PLUGIN_DIR
if `"`candidate'"' != "" adopath ++ `"`candidate'"'
args fixtures
if `"`fixtures'"' == "" local fixtures "tests/data/oct22"
* A23-A25: preserve collided inputs; reference domains and treatment coding.
clear
set obs 10
gen t=mod(_n,2)
gen double p=_n/11
gen y=_n
gen double _pscore=p
capture cpsmatch t, pscore(_pscore) outcome(y)
assert _rc==111
assert _pscore==p
capture cpsmatch t, pscore(p) neighbor(0)
assert _rc==111
capture cpsmatch t, pscore(p) kerneltype(unknown)
assert _rc==198
cpsmatch t, pscore(p) outcome(y) caliper(-1)
assert missing(r(att))
assert _nn==0 if t==1
cpsmatch t, pscore(p) outcome(y) kernel bwidth(0)
assert missing(r(att))
replace t=2*t
cpsmatch t, pscore(p) outcome(y)
assert missing(r(att))
assert _nn == 0
* psmatch2 leaves the controls' _weight missing
assert missing(_weight) if t==0
noi di "OCT22_REGRESSIONS_COMPLETE"
    global CTOOLS_TEST_COMPLETE "asserts"
