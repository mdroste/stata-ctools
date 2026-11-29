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
* A05: weight() inside a quoted condition must remain data.
clear
set obs 6
gen str30 s=cond(_n<=3,"weight(w)","other")
gen w=42
cbsample if s=="weight(w)"
assert _N==3 & w==42 & s=="weight(w)"
cbsample, weight(w)
quietly summarize w
assert r(sum)==3
    global CTOOLS_TEST_COMPLETE "asserts"
