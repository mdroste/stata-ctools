* Mutation tests of the ccollapse, cegen, creshape and cjoinby comparison
* helpers: each wrong result of a kind the helpers used to miss must fail,
* and a faithful result must pass.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/rollback_helpers.do"
do "tests/stata/lib/ccollapse_helpers.do"
do "tests/stata/lib/cegen_helpers.do"
do "tests/stata/lib/creshape_helpers.do"
do "tests/stata/lib/cjoinby_helpers.do"

* _arc_check "name" reject : helper call   runs the helper on the data in
* memory and records whether its verdict is the expected one; the helper's
* own pass or fail is not counted
capture program drop _arc_check
program define _arc_check
    gettoken name 0 : 0
    gettoken reject 0 : 0
    gettoken colon 0 : 0, parse(":")
    local passed0 = $TESTS_PASSED
    local failed0 = $TESTS_FAILED
    local total0 = $TESTS_TOTAL
    local count0 = $FAILURE_COUNT
    * the helpers preserve the data themselves: keep a copy in a file
    tempfile before
    quietly save `"`before'"', emptyok orphans
    capture noisily `0'
    local rc = _rc
    quietly use `"`before'"', clear
    local rejected = (`rc' != 0 | $TESTS_FAILED != `failed0')
    global TESTS_PASSED = `passed0'
    global TESTS_FAILED = `failed0'
    global TESTS_TOTAL = `total0'
    global FAILURE_COUNT = `count0'
    if `rejected' == `reject' test_pass "`name'"
    else test_fail "`name'" "verdict `rejected' (rc `rc'), expected `reject'"
end

* ccollapse: a stand-in that runs collapse and then makes one mistake
capture program drop ccollapse
program ccollapse
    collapse `0'
    if "$ARC_MUTATION" == "char" char x[note1] "changed"
    if "$ARC_MUTATION" == "label" label define glab 1 "other", modify
    if "$ARC_MUTATION" == "dta" char _dta[note1] "changed"
end
clear
set obs 40
gen byte g = mod(_n, 4) + 1
gen double x = _n
label define glab 1 "one" 2 "two"
label values g glab
char x[note1] "original"
char _dta[note1] "original"
foreach m in none char label dta {
    global ARC_MUTATION `m'
    local bad = "`m'" != "none"
    _arc_check "_cc_pair catches a changed characteristic or value label: `m'" `bad' : ///
        _cc_pair "mutation `m'" 0 : (mean) x, by(g)
}
global ARC_MUTATION none
* a misspelt statistic makes both commands fail: no comparison happened
_arc_check "_cc_pair fails when collapse fails too" 1 : _cc_pair "typo" 0 : (meen) x, by(g)
_arc_check "_cc_error passes the same error" 0 : _cc_error "typo" : (meen) x, by(g)
_arc_check "_cc_error fails when collapse succeeds" 1 : _cc_error "no error" : (mean) x, by(g)
program drop ccollapse

* cegen: a stand-in that runs egen and then makes one mistake
capture program drop cegen
program cegen
    egen `0'
    if "$ARC_MUTATION" == "labeltext" {
        capture label define c_lab 99 "not egen's", add
    }
end
clear
set obs 30
gen byte g = mod(_n, 3)
gen str1 s = word("a b c", g + 1)
global ARC_MUTATION none
_arc_check "_cegen_cmp passes a faithful result" 0 : _cegen_cmp : NEW = group(s), label(NEWL)
global ARC_MUTATION labeltext
_arc_check "_cegen_cmp catches a label entry no observation uses" 1 : _cegen_cmp : NEW = group(s), label(NEWL)
global ARC_MUTATION none
_arc_check "_cegen_cmp fails when egen fails too" 1 : _cegen_cmp : NEW = meen(g)
_arc_check "_cegen_cmp fails expects an error" 0 : _cegen_cmp fails : NEW = meen(g)
_arc_check "_cegen_cmp fails rejects two successes" 1 : _cegen_cmp fails : NEW = mean(g)
program drop cegen

* creshape: a stand-in that runs reshape, keeps the value labels reshape
* drops (as creshape does, documented), and then makes one mistake
capture program drop creshape
program creshape
    tempfile lb
    capture label save using `"`lb'"'
    local saved = !_rc
    reshape `0'
    if "$ARC_MUTATION" != "dropped" & `saved' quietly do `"`lb'"'
    if "$ARC_MUTATION" == "label" label define klab 1 "other", modify
    if "$ARC_MUTATION" == "spare" label define spare 5 "changed", modify
    if "$ARC_MUTATION" == "extra" label define extra 1 "x"
end
clear
set obs 6
gen id = _n
gen byte k1 = 1
gen byte k2 = 2
label define klab 1 "one" 2 "two"
label values k1 k2 klab
* a value label no variable uses: reshape drops it, creshape keeps it
label define spare 5 "five"
foreach m in none label spare dropped extra {
    global ARC_MUTATION `m'
    local bad = "`m'" != "none"
    _arc_check "_rsh_cmp catches a changed, dropped or extra value label: `m'" `bad' : ///
        _rsh_cmp "mutation `m'" long k, i(id) j(t)
}
global ARC_MUTATION none
_arc_check "_rsh_cmp fails when reshape refuses too" 1 : _rsh_cmp "typo" long k, i(nosuch) j(t)
_arc_check "_rsh_cmp refuses expects a refusal" 0 : _rsh_cmp "typo" refuses long k, i(nosuch) j(t)
_arc_check "_rsh_cmp refuses rejects two successes" 1 : _rsh_cmp "ok" refuses long k, i(id) j(t)
program drop creshape

* cjoinby: joinby itself as the stand-in
capture program drop cjoinby
program cjoinby
    joinby `0'
end
tempfile m u
clear
set obs 4
gen id = mod(_n, 2)
gen a = _n
quietly save `m'
clear
set obs 3
gen id = mod(_n, 2)
gen b = _n
quietly save `u'
_arc_check "_cjoinby_parity passes a faithful join" 0 : ///
    _cjoinby_parity, master(`m') using(`u') keys(id) testname("faithful")
_arc_check "_cjoinby_parity fails when joinby fails too" 1 : ///
    _cjoinby_parity, master(`m') using(`u') keys(nosuch) testname("typo")
_arc_check "_cjoinby_parity rc() expects that error" 0 : ///
    _cjoinby_parity, master(`m') using(`u') keys(nosuch) rc(111) testname("typo")
program drop cjoinby

print_summary "aggregate and reshape comparisons"
global CTOOLS_TEST_COMPLETE "checks"
