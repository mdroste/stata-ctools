* assert_same_destring against fake cdestring programs that run destring and
* then break one thing each. The helper must report every break, including
* the ones its earlier version missed (values within 7 significant digits,
* storage types, row order, an ignore("") it never passed, two calls that both
* failed alike), and must pass the faithful program.
do tests/stata/lib/validate_setup.do

capture program drop cdestring
program cdestring
    syntax varlist [, GENerate(namelist) REPLACE IGnore(string asis) ///
        FORCE FLOAT PERCENT DPCOMMA]
    local m "$MDS_MUTATION"
    local opts `generate'
    if "`opts'" != "" local opts "generate(`opts')"
    local opts "`opts' `replace' `force' `float' `percent' `dpcomma'"
    if `"`ignore'"' != "" local opts `"`opts' ignore(`ignore')"'
    if "`m'" == "wrong_rc" exit 459
    if "`m'" == "always_fails" exit 198
    if "`m'" == "fail_after_change" {
        gen byte junk = 1
        exit 198
    }
    destring `varlist', `opts'
    local output = cond("`replace'" != "", "`varlist'", "`generate'")
    local first : word 1 of `output'
    local source : word 1 of `varlist'
    if "`m'" == "row_order" {
        tempvar back
        gen long `back' = -_n
        sort `back'
    }
    * id is already in order: only the sort marker changes
    if "`m'" == "sort_marker" sort id
    if "`m'" == "storage_type" recast double `first'
    if "`m'" == "format" format `first' %9.2f
    if "`m'" == "variable_label" label variable `first' "another label"
    if "`m'" == "variable_order" order `first'
    if "`m'" == "extra_variable" gen byte extra = 1
    * 1e-9 relative: inside the 7 significant digits the old helper allowed
    if "`m'" == "last_digits" replace `first' = `first' * (1 + 1e-9) in 1
    if "`m'" == "source_changed" replace `source' = "9" in 2
    if "`m'" == "missing_code" replace `first' = .b if `first' == .a
    * Wrong only when ignore("") arrives, which the old helper never sent
    local text `ignore'
    if "`m'" == "empty_ignore" & `"`ignore'"' != "" & `"`text'"' == "" {
        replace `first' = `first' + 1 in 1
    }
end

* _mds_check mutation reject options: load the input, run assert_same_destring
* with cdestring broken as named; record whether its verdict was right
capture program drop _mds_check
program define _mds_check
    gettoken mutation 0 : 0
    gettoken reject opts : 0
    gettoken name : mutation, parse(":")
    global MDS_MUTATION `name'
    use "$MDS_INPUT", clear
    capture noisily assert_same_destring x, `opts' testname("destring mutation `mutation'")
    local rejected = (_rc != 0 | $TESTS_FAILED != 0)
    * Only these deliberately injected failures are consumed.
    reset_counters
    if `rejected' == `reject' global MDS_RIGHT $MDS_RIGHT `mutation'
    global MDS_ALL $MDS_ALL `mutation'
end

* Input: an id in row order (no sort marker), then decimals with full
* precision (a double output) and an extended missing code
clear
input byte id str20 x
1 "0.1234567891234"
2 "2.5"
3 ".a"
4 "-17.125"
5 "1e-3"
end
tempfile input
save "`input'"
global MDS_INPUT "`input'"

_mds_check faithful_generate 0 generate(n)
_mds_check faithful_replace 0 replace
_mds_check faithful_empty_ignore 0 generate(n) ignore("")
_mds_check faithful_float 0 replace float
foreach m in row_order sort_marker format variable_label ///
    variable_order extra_variable last_digits missing_code {
    _mds_check `m':generate 1 generate(n)
    _mds_check `m':replace 1 replace
}
_mds_check storage_type:float 1 replace float
_mds_check source_changed 1 generate(n)
_mds_check empty_ignore 1 generate(n) ignore("")
* Both calls fail alike (two names for one variable): a failure, unless the
* caller expects that error
_mds_check always_fails:typo 1 generate(a b)
_mds_check faithful_expected_error 0 generate(a b) rc(198)
_mds_check wrong_rc 1 generate(a b) rc(198)
_mds_check fail_after_change 1 generate(a b) rc(198)
_mds_check always_fails 1 generate(n)
* An expected error that never comes is a failure too
_mds_check faithful_unexpected_success 1 generate(n) rc(198)

* Small integers: destring stores them as byte, so a double is a wrong type
clear
input byte id str4 x
1 "1"
2 "20"
3 "-3"
end
save "`input'", replace
_mds_check faithful_byte 0 generate(n)
_mds_check storage_type:generate 1 generate(n)
_mds_check storage_type:replace 1 replace
capture program drop cdestring

local right $MDS_RIGHT
foreach mutation in $MDS_ALL {
    if strpos("`mutation'", "faithful") & !strpos("`mutation'", "unexpected") {
        local name "assert_same_destring passes a faithful destring (`mutation')"
    }
    else local name "assert_same_destring catches `mutation'"
    if `: list mutation in right' test_pass "`name'"
    else test_fail "`name'" "wrong verdict (see the log)"
}
macro drop MDS_*
print_summary "destring_comparisons"
global CTOOLS_TEST_COMPLETE "checks"
