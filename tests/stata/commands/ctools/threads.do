/* Thread settings: ctools, threads() session and saved settings, and how the
   dispatcher applies them. The harness supplies a disposable settings home. */
do tests/stata/lib/validate_setup.do
clear
set obs 2000
set seed 4412
gen double x = runiform()

* csort skips the plugin when x is already sorted, so reshuffle before each call.
capture program drop shuffle_x
program define shuffle_x
    quietly replace x = runiform()
end

local orig_session "$CTOOLS_THREADS"
global CTOOLS_THREADS
quietly ctools, environment_check
local home : environment CTOOLS_TEST_SETTINGS_HOME
assert `"`home'"' != ""
local expected = subinstr(`"`home'"', "\", "/", .) + "/"
assert strpos(subinstr(`"`r(threads_file)'"', "\", "/", .), `"`expected'"') == 1
local orig_saved "`r(threads_saved)'"
local limit = r(threads_limit)
local cap = r(threads_cap)
local env_threads : env CTOOLS_NUM_THREADS

if "`orig_saved'" == "4" & "`r(threads_source)'" == "saved setting" & r(threads)==min(4, `limit') {
    test_pass "saved setting loaded by a new Stata process"
}
else test_fail "saved setting loaded by a new Stata process" "saved=`orig_saved' source=`r(threads_source)'"

* Defaults: capped, never above the usable CPUs.
if `cap' == 16 & r(threads) >= 1 & r(threads) <= `limit' & r(cpus_available) <= r(cpus_detected) {
    test_pass "default is capped and within usable CPUs"
}
else test_fail "default is capped and within usable CPUs" "threads=`r(threads)' limit=`limit' cap=`cap'"
if "`r(threads_source)'" != "session setting" & r(threads) == r(threads_default) {
    test_pass "no session setting after clearing"
}
else test_fail "no session setting after clearing" "source=`r(threads_source)'"

* Session setting applies to commands without threads().
quietly ctools, threads(2)
local expect = min(2, `limit')
if "$CTOOLS_THREADS" == "2" & r(threads) == `expect' & "`r(threads_source)'" == "session setting" {
    test_pass "session setting stored"
}
else test_fail "session setting stored" "global=$CTOOLS_THREADS threads=`r(threads)'"
shuffle_x
csort x
if r(threads_max) == `expect' test_pass "commands use the session setting"
else test_fail "commands use the session setting" "threads_max=`r(threads_max)'"
shuffle_x
csort x, threads(1)
if r(threads_max) == 1 test_pass "threads() overrides the session setting"
else test_fail "threads() overrides the session setting" "threads_max=`r(threads_max)'"
shuffle_x
csort x, threads(256)
if r(threads_max) == `limit' test_pass "explicit request clamped to usable CPUs"
else test_fail "explicit request clamped to usable CPUs" "threads_max=`r(threads_max)' limit=`limit'"

* Invalid settings fail clearly and can be cleared.
global CTOOLS_THREADS abc
shuffle_x
capture csort x
if _rc == 198 test_pass "invalid session global rejected"
else test_fail "invalid session global rejected" "rc=`=_rc'"
quietly ctools, environment_check
if "`r(threads_session)'" == "invalid" test_pass "invalid session global reported"
else test_fail "invalid session global reported" "session=`r(threads_session)'"
quietly ctools, threads(default)
if "$CTOOLS_THREADS" == "" & "`r(threads_source)'" != "session setting" test_pass "threads(default) clears the session"
else test_fail "threads(default) clears the session" "global=$CTOOLS_THREADS"
local default_threads = r(threads)
shuffle_x
capture csort x
local rc = _rc
local used = r(threads_max)
capture assert x[_n-1] <= x if _n > 1
if !`rc' & !_rc & `used' == `default_threads' test_pass "commands run after clearing"
else test_fail "commands run after clearing" "rc=`rc' threads_max=`used' default=`default_threads'"
foreach bad in 0 257 -1 1.5 abc "2 3" {
    capture ctools, threads(`bad')
    if _rc == 198 test_pass "rejected threads(`bad')"
    else test_fail "rejected threads(`bad')" "rc=`=_rc'"
}
capture ctools, permanently
if _rc == 198 test_pass "permanently requires threads()"
else test_fail "permanently requires threads()" "rc=`=_rc'"

foreach mode in on off {
    quietly ctools, exact(`mode')
    local before "$CTOOLS_EXACT"
    local request = cond("`mode'"=="on","off","on")
    foreach bad in 0 bad {
        capture ctools, exact(`request') threads(`bad')
        assert _rc==198 & "$CTOOLS_EXACT"=="`before'" & "$CTOOLS_THREADS"==""
    }
}
test_pass "rejected combined settings leave session globals unchanged"

* Saved setting: written outside the ado tree, applies in this session once
* the session setting is cleared, and is removed by threads(default).
if "`orig_saved'" == "invalid" {
    test_skip "saved setting" "existing settings file has an invalid threads= value"
}
else {
    quietly ctools, threads(3) permanently
    local file `"`r(threads_file)'"'
    capture confirm file `"`file'"'
    if !_rc & "`r(threads_saved)'" == "3" & "$CTOOLS_THREADS" == "3" test_pass "saved setting written"
    else test_fail "saved setting written" "saved=`r(threads_saved)' file=`file'"
    quietly ctools, threads(default)
    * CTOOLS_NUM_THREADS in the environment takes precedence over the saved
    * setting, so the saved default cannot be seen under it
    if "`env_threads'" != "" test_skip "saved setting is the default" "CTOOLS_NUM_THREADS=`env_threads' is set in the environment"
    else if r(threads) == min(3, `limit') & "`r(threads_source)'" == "saved setting" {
        test_pass "saved setting is the default"
    }
    else test_fail "saved setting is the default" "threads=`r(threads)' source=`r(threads_source)'"
    quietly ctools, threads(default) permanently
    if "`r(threads_saved)'" == "" & "$CTOOLS_THREADS" == "" test_pass "saved setting removed"
    else test_fail "saved setting removed" "saved=`r(threads_saved)'"
    if "`orig_saved'" != "" quietly ctools, threads(`orig_saved') permanently
}

* An invalid session global leaves no thread count in force.
foreach bad in abc 0 -4 {
    global CTOOLS_THREADS `bad'
    quietly ctools, environment_check
    if missing(r(threads)) & inrange(r(threads_default), 1, r(threads_limit)) & "`r(threads_session)'" == "invalid" {
        test_pass "invalid session global `bad' reports no thread count"
    }
    else test_fail "invalid session global `bad' reports no thread count" "threads=`r(threads)' default=`r(threads_default)'"
}
quietly ctools, threads(default)
if !missing(r(threads)) & r(threads) == r(threads_default) test_pass "threads(default) restores the thread count"
else test_fail "threads(default) restores the thread count" "threads=`r(threads)'"

global CTOOLS_THREADS `orig_session'
print_summary "threads"
global CTOOLS_TEST_COMPLETE "checks"
