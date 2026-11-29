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
* A10: prefix threshold, multi-row windows and excludeself cancellation.
clear
set obs 64
gen double x=_n-1
replace x=1e16 in 1
gen key=_n
crangestat (mean) m=x (sum) s=x, interval(key 0 0)
assert m==x & s==x
crangestat (mean) m2=x (sum) s2=x, interval(key -1 1) excludeself
assert m2==x & s2==2*x if inrange(_n,3,63)
    global CTOOLS_TEST_COMPLETE "asserts"
