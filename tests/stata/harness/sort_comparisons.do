* Mutation tests for assert_same_sort: a csort stand-in that orders the rows
* wrongly in one specific way must be reported, and a correct one must pass.
* Each mutation is one the helper used to miss: a wrong plugin order that
* csort.ado's final sort, stable repaired; a broken plugin hidden behind the
* early exit for data already marked as sorted; tie order on data with only
* the key variable.
do "tests/stata/lib/validate_setup.do"

* _sortmut_verdict name reject : command
* runs the command with the counters reset; records whether it reported a
* failure (or stopped) and whether that is what was expected
capture program drop _sortmut_verdict
program define _sortmut_verdict
    gettoken name 0 : 0
    gettoken reject 0 : 0
    gettoken colon 0 : 0
    reset_counters
    capture quietly `0'
    local rejected = (_rc != 0 | $TESTS_FAILED != 0)
    reset_counters
    global SORTMUT_N = $SORTMUT_N + 1
    global SORTMUT_NAME_$SORTMUT_N `"`name'"'
    global SORTMUT_OK_$SORTMUT_N = (`rejected' == `reject')
end
global SORTMUT_N = 0

* The stand-in: $SORTMUT selects the mutation. Without nosortedby it ends
* as csort.ado does, with sort varlist, stable; with nosortedby the
* mutation's order stays.
capture program drop csort
program define csort, rclass
    syntax varlist [, ALGorithm(string) STReam(integer 0) VERBOSE NOSORTEDby]
    local marked : sortedby
    if "$SORTMUT" == "earlyexit" & "`marked'" == "`varlist'" {
        * the early exit itself is right; the "plugin" behind it is broken
        return scalar stream = (`stream' > 0)
        exit
    }
    tempvar order
    if "$SORTMUT" == "correct" {
        sort `varlist', stable
    }
    else if "$SORTMUT" == "reverse_ties" {
        quietly gen double `order' = -_n
        sort `varlist' `order'
    }
    else if "$SORTMUT" == "unsorted" {
        * the rows are left as they were
    }
    else if "$SORTMUT" == "earlyexit" {
        quietly gen double `order' = -_n
        sort `order'
    }
    else if "$SORTMUT" == "drop_row" {
        sort `varlist', stable
        quietly drop in l
    }
    else if "$SORTMUT" == "marker" {
        sort `varlist', stable
        return scalar stream = (`stream' > 0)
        exit
    }
    if "`nosortedby'" == "" sort `varlist', stable
    else if _N {
        * drop the marker sort set, as csort's nosortedby does
        local v : word 1 of `varlist'
        capture confirm string variable `v'
        if _rc {
            mata: __sortmut_hold = st_data(1, "`v'")
            quietly replace `v' = cond(`v' == 0, 1, 0) in 1
            mata: st_store(1, "`v'", __sortmut_hold)
        }
        else {
            mata: __sortmut_hold = st_sdata(1, "`v'")
            quietly replace `v' = cond(`v' == "", "x", "") in 1
            mata: st_sstore(1, "`v'", __sortmut_hold)
        }
        mata: mata drop __sortmut_hold
    }
    return scalar stream = (`stream' > 0)
end

* Data with ties and only the key variable: tie order is visible only
* through the helper's witness
clear
set seed 4401
set obs 500
gen x = runiformint(1, 20)
tempfile keyonly
save `keyonly'

foreach m in correct reverse_ties unsorted drop_row marker {
    global SORTMUT `m'
    use `keyonly', clear
    local reject = ("`m'" != "correct")
    _sortmut_verdict "`m' on key-only data with ties" `reject' : assert_same_sort x, testname("mutation `m'")
}
* the same, through the algorithm() and stream() options
foreach m in correct reverse_ties {
    global SORTMUT `m'
    use `keyonly', clear
    local reject = ("`m'" != "correct")
    _sortmut_verdict "`m' with algorithm(msd) stream(1)" `reject' : ///
        assert_same_sort x, testname("mutation `m' options") algorithm(msd) stream(1)
}

* Data already marked as sorted by the key: the helper must make the
* "plugin" run, so a broken one behind the early exit is caught
foreach m in correct earlyexit {
    global SORTMUT `m'
    use `keyonly', clear
    sort x, stable
    local reject = ("`m'" != "correct")
    _sortmut_verdict "`m' on data already sorted by the key" `reject' : assert_same_sort x, testname("mutation `m' sorted")
}

* A string key with ties, and two keys
clear
set obs 300
gen str3 s = char(97 + mod(_n * 7, 5))
gen y = mod(_n, 3)
tempfile strkey
save `strkey'
foreach m in correct reverse_ties unsorted {
    global SORTMUT `m'
    use `strkey', clear
    local reject = ("`m'" != "correct")
    _sortmut_verdict "`m' on a string key and a second key" `reject' : assert_same_sort s y, testname("mutation `m' strings")
}

program drop csort
macro drop SORTMUT
forvalues i = 1/$SORTMUT_N {
    local what "${SORTMUT_NAME_`i'}"
    if strpos("`what'", "correct") == 1 local label "assert_same_sort accepts a right order: `what'"
    else local label "assert_same_sort catches a wrong order: `what'"
    if ${SORTMUT_OK_`i'} test_pass "`label'"
    else test_fail "`label'" "the helper's verdict was wrong"
    macro drop SORTMUT_NAME_`i' SORTMUT_OK_`i'
}
macro drop SORTMUT_N
print_summary "sort_comparisons"
global CTOOLS_TEST_COMPLETE "checks"
