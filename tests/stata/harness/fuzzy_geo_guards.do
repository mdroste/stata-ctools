/* Mutation tests for two comparison helpers:
   _cfj_cpar (lib/cfuzzyjoin_helpers.do), which compares cfuzzyjoin match
   with matchit on two columns, must fail when matchit stops and cfuzzyjoin
   stops with another code (it once accepted any code); and _cgd_vars
   (lib/cgeonear_helpers.do), which compares cgeonear's distance form with
   geodist, must fail a "stops" case where geodist does not stop and a
   "runs" case where it does (it once passed both commands succeeding).
   Each helper also gets a right result, which must pass. The injected
   failures are counted, then the counters are reset, and each verdict
   becomes one check. Requires matchit and geodist from SSC, as the cfuzzyjoin
   and cgeonear suites do. */
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/cfuzzyjoin_helpers.do"
do "tests/stata/lib/cgeonear_helpers.do"
which matchit
which geodist

* _fg_verdict name reject : helper call
* runs the helper and records in $FG_RESULTS whether it failed (reject 1) or
* passed (reject 0) as it should, then resets the counters
capture program drop _fg_verdict
program define _fg_verdict
    gettoken name 0 : 0
    gettoken reject 0 : 0
    gettoken colon 0 : 0, parse(":")
    reset_counters
    capture noisily `0'
    local rc = _rc
    local failed = $TESTS_FAILED
    local passed = $TESTS_PASSED
    reset_counters
    if `reject' local ok = `rc' == 0 & `failed' > 0
    else local ok = `rc' == 0 & `failed' == 0 & `passed' > 0
    global FG_RESULTS `"$FG_RESULTS `"`name'|`ok'|rc `rc', failures `failed', passes `passed'"'"'
end
global FG_RESULTS

* ---------------------------------------------------------------------------
* _cfj_cpar: an error code that differs from matchit's
* ---------------------------------------------------------------------------
clear
quietly set obs 20
quietly gen str20 a = word("john jon jane joan mark marc", mod(_n, 6) + 1)
quietly gen str20 b = word("jon john joan jane marc mark", mod(_n, 6) + 1)
* right: matchit and cfuzzyjoin both stop with r(3499) for sim(nosuch)
_fg_verdict "_cfj_cpar passes matchit's error code" 0 : ///
    _cfj_cpar a b, testname("same code") opts(sim(nosuch))
* wrong: a cfuzzyjoin that stops with r(459)
capture program drop cfuzzyjoin
program cfuzzyjoin
    exit 459
end
_fg_verdict "_cfj_cpar fails another error code" 1 : ///
    _cfj_cpar a b, testname("other code") opts(sim(nosuch))
program drop cfuzzyjoin
* right: scores equal (the real cfuzzyjoin again)
_fg_verdict "_cfj_cpar passes equal scores" 0 : ///
    _cfj_cpar a b, testname("equal scores") opts(sim(bigram))

* ---------------------------------------------------------------------------
* _cgd_vars: "stops" and "runs" cases
* ---------------------------------------------------------------------------
clear
quietly set obs 50
quietly gen double lat1 = -60 + _n
quietly gen double lon1 = -100 + 3 * _n
quietly gen double lat2 = lat1 + 1
quietly gen double lon2 = lon1 - 2
* wrong: a "stops" case where both commands succeed
_fg_verdict "_cgd_vars stops fails when geodist succeeds" 1 : ///
    _cgd_vars lat1 lon1 lat2 lon2, name("no error at all") stops
* right: a "stops" case where both stop with the same code
_fg_verdict "_cgd_vars stops passes the same error" 0 : ///
    _cgd_vars lat1 lon1 95 lon2, name("latitude out of range") stops
* wrong: a "runs" case where geodist stops
_fg_verdict "_cgd_vars runs fails when geodist stops" 1 : ///
    _cgd_vars lat1 lon1 95 lon2, name("an error after all") runs
* right: a "runs" case with equal distances
_fg_verdict "_cgd_vars runs passes equal distances" 0 : ///
    _cgd_vars lat1 lon1 lat2 lon2, name("equal distances") runs
* wrong: a cgeonear that leaves different distances
capture program drop cgeonear
program cgeonear
    syntax anything, GENerate(name) *
    geodist `anything', gen(`generate') `options'
    quietly replace `generate' = `generate' * (1 + 1e-6)
end
_fg_verdict "_cgd_vars fails distances that differ" 1 : ///
    _cgd_vars lat1 lon1 lat2 lon2, name("distances differ")
program drop cgeonear

* ---------------------------------------------------------------------------
* the verdicts
* ---------------------------------------------------------------------------
reset_counters
local results `"$FG_RESULTS"'
foreach r of local results {
    gettoken name r : r, parse("|")
    gettoken bar r : r, parse("|")
    gettoken ok r : r, parse("|")
    gettoken bar why : r, parse("|")
    if `ok' test_pass "`name'"
    else test_fail "`name'" "`why'"
}
macro drop FG_RESULTS
print_summary "fuzzy and geo comparison guards"
global CTOOLS_TEST_COMPLETE "checks"
