do "tests/stata/lib/validate_setup.do"
set seed 612
clear
set obs 20
gen double x = _n
gen double y = x^2
gen double key = 21-_n
gen str8 payload = string(x)
tempfile original
save `original'
csort key, stream(2) nosortedby
assert key == _n
assert x == 21-_n
assert payload == string(x)
test_pass "ASTRA-01 streaming sort moves every column of a mixed payload"
use `original', clear
foreach scale in 1 1e306 1e307 1e-300 {
    gen double w = `scale'
    cwinsor x [aw=w], gen(result) cuts(50 50)
    capture assert result == 10.5
    if !_rc test_pass "ASTRA-35 weighted median scale `scale'"
    else test_fail "ASTRA-35 weighted median scale `scale'" "expected 10.5"
    drop w result
}
foreach thread in -1 257 {
    capture csample 50, threads(`thread')
    if _rc == 198 test_pass "ASTRA-30 sample rejects threads `thread'"
    else test_fail "ASTRA-30 sample threads" "wrong status"
    capture crangestat (mean) x, interval(key -1 1) threads(`thread')
    if _rc == 198 test_pass "ASTRA-30 range rejects threads `thread'"
    else test_fail "ASTRA-30 range threads" "wrong status"
}
scalar _csample_kept = 999
csample 50 if 0, verbose
if _csample_kept == 0 & _csample_nobs == 0 & _csample_ngroups == 0 & _csample_threads == 0 test_pass "ASTRA-45 empty sample current counts"
else test_fail "ASTRA-45 empty sample" "stale counts"
foreach miss in . .a .z {
    crangestat (mean) result=x, interval(key `miss' `miss')
    assert result == 10.5
    drop result
}
test_pass "ASTRA-29 extended missing constant bounds"
crangestat (cov) x y, interval(key . .) verbose
assert !missing(cov_x)
test_pass "ASTRA-28 flexible-only verbose succeeds"
foreach tol in 0 -1 2 . {
    capture cqreg y x, tolerance(`tol')
    if _rc == 198 test_pass "ASTRA-21 rejects tolerance `tol'"
    else test_fail "ASTRA-21 tolerance `tol'" "wrong status"
}
capture cqreg y x, nopreprocess(-2)
if _rc == 198 test_pass "ASTRA-21 rejects negative preprocessing"
else test_fail "ASTRA-21 preprocessing" "wrong status"
* Subscript sizing is independent of the sampler's intentional RNG difference.
use `original', clear
bsample x[1] if x>5
local want = _N
use `original', clear
cbsample x[1] if x>5
if _N == `want' & _N == 6 test_pass "ASTRA-44 eligible-order sizing"
else test_fail "ASTRA-44 sizing" "wrong count"
* Force the strL/native path; counts describe categories before keep().
clear
set obs 2
gen id = _n+1
gen strL s = "using"
tempfile usingdata
save `usingdata'
foreach extra in "" "nogenerate" {
    clear
    set obs 2
    gen id = _n
    gen strL s = "master"
    cmerge 1:1 id using `usingdata', keep(match) `extra'
    if r(N)==1 & r(N_1)==1 & r(N_2)==1 & r(N_3)==1 & r(N_4)==0 & r(N_5)==0 & missing(r(time)) test_pass "ASTRA-04 fallback category counts `extra'"
    else test_fail "ASTRA-04 fallback `extra'" "wrong category counts"
}
print_summary "astra_nov6_contracts"
if $TESTS_FAILED exit 9
global CTOOLS_TEST_COMPLETE "asserts"
