do tests/stata/lib/validate_setup.do
do tests/stata/lib/coverage_helpers.do

* audit_check, command() reject(0|1) [rc(#)]: runs a comparison helper on a
* right (reject(0)) or wrong (reject(1)) result. A right result must give rc 0
* and no recorded failure. A wrong one must be reported the way the helper
* reports it: a recorded failure with rc 0, or, with rc(#), that return code.
* A helper that stops with any other code (a crash) is not a rejection.
* Each verdict becomes "comparator negative control #" at the end, after the
* counters the injected failures raised are reset.
program audit_check
    syntax, COMMAND(string asis) REJECT(integer) [RC(integer 0)]
    capture quietly `command'
    local got = _rc
    local failed = $TESTS_FAILED
    if `reject' local ok = `got' == `rc' & (`failed' > 0 | `rc' != 0)
    else local ok = `got' == 0 & `failed' == 0
    * Only these deliberately injected failures are consumed.
    reset_counters
    global AUDIT_GUARDS = $AUDIT_GUARDS + 1
    if !`ok' {
        global AUDIT_BAD $AUDIT_BAD $AUDIT_GUARDS
        noisily di as error `"Incorrect comparator verdict $AUDIT_GUARDS: `command' (rc=`got', expected `rc'; failures=`failed')"'
    }
end
global AUDIT_GUARDS = 0
global AUDIT_BAD

* audit_check itself: a helper that crashes (r(459), nothing recorded), or
* that records a failure and then stops with a code it is not meant to raise,
* is not a rejection. Each such verdict must be flagged, and is then turned
* into a correct one (an unflagged one stays flagged as wrong).
capture program drop audit_crash
program audit_crash
    exit 459
end
capture program drop audit_fail_crash
program audit_fail_crash
    test_fail "injected failure" "negative control"
    exit 198
end
foreach cmd in audit_crash audit_fail_crash {
    audit_check, command(`cmd') reject(1)
    local idx $AUDIT_GUARDS
    local bad $AUDIT_BAD
    local flagged : list idx in bad
    local bad : list bad - idx
    if !`flagged' local bad `bad' `idx'
    global AUDIT_BAD `bad'
}
* and the expected code, when given, is accepted
audit_check, command(audit_crash) reject(1) rc(459)
program drop audit_crash audit_fail_crash

* Byte comparisons must read through EOF, not accept an equal 10 MB prefix.
tempfile prefix_a prefix_b
mata:
chunk="x"
for (i=1;i<=20;i++) chunk=chunk+chunk
fa=fopen(st_local("prefix_a"),"w"); fb=fopen(st_local("prefix_b"),"w")
for (i=1;i<=10;i++) {
    fwrite(fa,chunk)
    fwrite(fb,chunk)
}
fwrite(fa,"a"); fwrite(fb,"b"); fclose(fa); fclose(fb)
st_local("prefix_ok", strofreal(strlen(coverage_read_bytes(st_local("prefix_a")))==10*1048576+1))
end
* the fixture: 10 MB and one byte read back whole
global AUDIT_GUARDS = $AUDIT_GUARDS + 1
if !`prefix_ok' global AUDIT_BAD $AUDIT_BAD $AUDIT_GUARDS
audit_check, command(mata: assert(coverage_read_bytes("`prefix_a'")==coverage_read_bytes("`prefix_a'"))) reject(0)
* (a false Mata assert() stops with r(3498))
audit_check, command(mata: assert(coverage_read_bytes("`prefix_a'")==coverage_read_bytes("`prefix_b'"))) reject(1) rc(3498)

audit_check, command(test_error_match, stata_cmd(error 198) ctools_cmd(error 198) testname("matching errors")) reject(0)
audit_check, command(test_error_match, stata_cmd(error 198) ctools_cmd(error 199) testname("different errors")) reject(1)
audit_check, command(test_error_match, stata_cmd(error 198) ctools_cmd(display 1) testname("error versus success")) reject(1)

* Extended missing codes are values: .a must not compare equal to .b or .
capture program drop cdestring
program cdestring
    syntax varlist [, GENerate(namelist) REPLACE]
    if "`replace'" != "" {
        destring `varlist', replace
        local output `varlist'
    }
    else {
        destring `varlist', generate(`generate')
        local output `generate'
    }
    if "$AUDIT_MUTATION" == "missing" {
        foreach v of local output {
            replace `v' = .b if `v' == .a
        }
    }
end
clear
set obs 3
gen str2 x = cond(_n == 1, ".a", "1")
foreach mutation in correct missing {
    global AUDIT_MUTATION `mutation'
    local bad = ("`mutation'" == "missing")
    audit_check, command(assert_same_destring x, generate(n) testname("generate missing code")) reject(`bad')
    audit_check, command(assert_same_destring x, replace testname("replace missing code")) reject(`bad')
}
program drop cdestring

capture program drop cencode
program cencode
    syntax varname, GENerate(name)
    if "$AUDIT_MUTATION" == "source" replace `varlist' = "z" in 2
    encode `varlist', generate(`generate')
    if "$AUDIT_MUTATION" == "missing" replace `generate' = .a if missing(`generate')
end
clear
set obs 3
gen str1 x = cond(_n == 1, "", "a")
foreach mutation in correct missing source {
    global AUDIT_MUTATION `mutation'
    local bad = ("`mutation'" != "correct")
    audit_check, command(assert_same_encode x, testname("encode missing code")) reject(`bad')
}
program drop cencode

* cf _all compares only variables in memory. Dropping a non-key output
* column must fail even if all remaining merge values/statuses are correct.
capture program drop cmerge
program cmerge
    merge `0'
    if "$AUDIT_MUTATION" == "dropvar" drop payload
end
clear
set obs 3
gen id = _n
gen payload = 10 * id
tempfile using_data
save "`using_data'"
drop payload
foreach mutation in correct dropvar {
    global AUDIT_MUTATION `mutation'
    local bad = ("`mutation'" == "dropvar")
    audit_check, command(assert_same_merge 1:1 id using "`using_data'", testname("merge dropped column")) reject(`bad')
}
program drop cmerge

tempfile ordered changed
save "`ordered'"
save "`changed'"
audit_check, command(assert_data_equal "`ordered'" "`changed'" "dataset identity") reject(0)
gsort -id
save "`changed'", replace
audit_check, command(assert_data_equal "`ordered'" "`changed'" "wrong row order") reject(1)
sort id
gen extra = 1
save "`changed'", replace
audit_check, command(assert_data_equal "`ordered'" "`changed'" "extra using variable") reject(1)

* Scalar dimension checks must still run when there are no observations.
clear
gen id = .
save "`ordered'", replace
save "`changed'", replace
audit_check, command(assert_data_equal "`ordered'" "`changed'" "empty dataset identity") reject(0)
gen extra = .
save "`changed'", replace
audit_check, command(assert_data_equal "`ordered'" "`changed'" "empty dataset extra variable") reject(1)

* Tiny score changes below 1e-7 and isolated missing scores used to bypass
* the propensity-score check. Incorrect treatment weights were never read.
capture program drop cpsmatch
program cpsmatch, rclass
    psmatch2 `0'
    if "$AUDIT_MUTATION" == "tiny" replace _pscore = 2 * _pscore in 1
    if "$AUDIT_MUTATION" == "missing" replace _pscore = . in 1
    if "$AUDIT_MUTATION" == "weight" replace _weight = 2 if _treated == 1
end
clear
set obs 8
gen byte treat = mod(_n, 2)
gen double p = _n * 1e-10
foreach mutation in correct tiny missing weight {
    global AUDIT_MUTATION `mutation'
    local bad = ("`mutation'" != "correct")
    audit_check, command(assert_same_psmatch2 treat, pscore(p) testname("matching mutation `mutation'")) reject(`bad')
}
program drop cpsmatch

* A no-op must not inherit the reference estimator's e() or the last graph.
program audit_noop, eclass
    exit
end
audit_noop
clear
set obs 8
gen x = _n
gen y = x + mod(_n, 3)
audit_check, command(coverage_estimate, reference(regress y x) candidate(regress y x) name("estimate identity")) reject(0)
audit_check, command(coverage_estimate, reference(regress y x) candidate(audit_noop) name("stale estimate")) reject(1)
audit_check, command(coverage_graph, reference(scatter y x) candidate(scatter y x) name("graph identity")) reject(0)
audit_check, command(coverage_graph, reference(scatter y x) candidate(audit_noop) name("stale graph")) reject(1)
audit_check, command(coverage_graph, reference(scatter y x) candidate(scatter x y) name("wrong graph coordinates")) reject(1)
program drop audit_noop

* Exercise the main e()-comparison helpers as well as coverage_estimate.
program audit_estimator, eclass
    if "$AUDIT_MUTATION" == "noop" exit
    $AUDIT_REFERENCE `0'
end
capture program drop cqreg
program cqreg, eclass
    audit_estimator `0'
end
capture program drop creghdfe
program creghdfe, eclass
    audit_estimator `0'
end
capture program drop civreghdfe
program civreghdfe, eclass
    audit_estimator `0'
end
capture program drop cppmlhdfe
program cppmlhdfe, eclass
    audit_estimator `0'
end
foreach pair in "qreg cqreg" "reghdfe creghdfe" "ivreghdfe civreghdfe" "ppmlhdfe cppmlhdfe" {
    gettoken ref candidate : pair
    global AUDIT_REFERENCE `ref'
    sysuse auto, clear
    foreach mutation in correct noop {
        global AUDIT_MUTATION `mutation'
        local bad = ("`mutation'" == "noop")
        if "`ref'" == "qreg" audit_check, command(assert_same_qreg price mpg weight, testname("qreg `mutation'")) reject(`bad')
        if "`ref'" == "reghdfe" audit_check, command(assert_same_reghdfe price mpg weight, absorb(foreign) testname("reghdfe `mutation'")) reject(`bad')
        if "`ref'" == "ivreghdfe" audit_check, command(assert_same_ivreghdfe price (mpg=weight), absorb(foreign) testname("IV `mutation'")) reject(`bad')
        if "`ref'" == "ppmlhdfe" audit_check, command(assert_same_ppmlhdfe price mpg weight, absorb(foreign) testname("PPML `mutation'")) reject(`bad')
    }
    program drop `candidate'
}
program drop audit_estimator
macro drop AUDIT_REFERENCE

* _ase_fit used directly, one fit after the other, as command tests do: a
* candidate that posts nothing must not be compared with the reference's e().
program audit_noop, eclass
    exit
end
program audit_two_fits
    args candidate
    global ASE_DIFFS
    _ase_fit first "N rmse" "two fits" : regress y x
    if `failed' exit
    _ase_fit second "N rmse" "two fits" : `candidate'
    if `failed' exit
    _ase_scalars first second, minsf(7) exact(N) sigfigs(rmse)
    _ase_names first_b second_b b
    _ase_matrix first_b second_b 7 b
    _ase_matrix first_V second_V 7 V
    _ase_report "two fits"
end
clear
set obs 8
gen x = _n
gen y = x + mod(_n, 3)
audit_check, command(audit_two_fits "regress y x") reject(0)
audit_check, command(audit_two_fits audit_noop) reject(1)
program drop audit_noop audit_two_fits

* A helper that reads a command's output back from a log captures nothing
* when the call reaches it quietly, and then compares nothing with nothing.
* _ct_loud must stop a quiet call, including one whose callee says noisily
* (noisily cannot undo a caller's quietly), and let a noisy call run.
program audit_loud_nested
    noisily _ct_loud audit_loud_nested
end
capture quietly _ct_loud negative_control
local rc1 = _rc
capture quietly audit_loud_nested
local rc2 = _rc
quietly {
    capture audit_loud_nested
    local rc3 = _rc
    capture noisily audit_loud_nested
    local rc4 = _rc
}
capture noisily _ct_loud negative_control
local rc5 = _rc
program drop audit_loud_nested
global AUDIT_GUARDS = $AUDIT_GUARDS + 1
if !(`rc1'==198 & `rc2'==198 & `rc3'==198 & `rc4'==0 & `rc5'==0) {
    global AUDIT_BAD $AUDIT_BAD $AUDIT_GUARDS
    di as error "Incorrect _ct_loud verdicts: `rc1' `rc2' `rc3' `rc4' `rc5' (198 198 198 0 0)"
}

* Summary/runner state must never describe skipped work as all tests passed.
test_skip "injected skip" "negative control"
capture print_summary "injected skip"
local rc = _rc
reset_counters
global AUDIT_GUARDS = $AUDIT_GUARDS + 1
if !(`rc' == 9 & $TESTS_SKIPPED == 0) {
    global AUDIT_BAD $AUDIT_BAD $AUDIT_GUARDS
    di as error "print_summary with a skip: rc=`rc' (9)"
}

local bad $AUDIT_BAD
forvalues i = 1/$AUDIT_GUARDS {
    if `: list i in bad' test_fail "comparator negative control `i'" "wrong verdict (see the log)"
    else test_pass "comparator negative control `i'"
}
program drop audit_check
macro drop AUDIT_GUARDS AUDIT_MUTATION AUDIT_BAD
print_summary "comparison_guards"
global CTOOLS_TEST_COMPLETE "checks"
