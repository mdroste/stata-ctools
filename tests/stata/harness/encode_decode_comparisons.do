* assert_same_encode and assert_same_decode against fake cencode and cdecode
* programs that run encode or decode and then break one thing each. The
* helpers must report every break, including the ones their earlier versions
* missed (a value-label entry no row uses, rows reordered together with the
* source, storage type, format, variable label, the label attached, two calls
* that both failed alike through a typo), and must pass the faithful program.
do tests/stata/lib/validate_setup.do

capture program drop cencode
program cencode
    syntax varname [if] [in], GENerate(name) [LABel(name) NOEXTend VERBOSE THREADS(integer 0)]
    local m "$MED_MUTATION"
    local opts "generate(`generate')"
    if "`label'" != "" local opts "`opts' label(`label')"
    if "`noextend'" != "" local opts "`opts' noextend"
    if "`m'" == "wrong_rc" exit 459
    if "`m'" == "always_fails" exit 198
    if "`m'" == "fail_after_output" {
        gen byte `generate' = 1
        exit 107
    }
    encode `varlist' `if' `in', `opts'
    local lab : value label `generate'
    if "`m'" == "code_shift" replace `generate' = `generate' + 1 in 1
    if "`m'" == "missing_code" replace `generate' = .a if missing(`generate')
    if "`m'" == "label_text" {
        local first = `generate'[1]
        label define `lab' `first' "wrong text", modify
    }
    if "`m'" == "extra_label_entry" label define `lab' 999 "never used", add
    if "`m'" == "attached_label" {
        label copy `lab' _med_other
        label values `generate' _med_other
    }
    if "`m'" == "storage_type" recast double `generate'
    if "`m'" == "format" format `generate' %9.2f
    if "`m'" == "variable_label" label variable `generate' "another label"
    if "`m'" == "row_order" {
        tempvar back
        gen long `back' = -_n
        sort `back'
    }
    if "`m'" == "source_changed" replace `varlist' = "zz" in 2
end

capture program drop cdecode
program cdecode
    syntax varname [if] [in], GENerate(name) [MAXLength(integer 0) VERBOSE THREADS(integer 0)]
    local m "$MED_MUTATION"
    local opts "generate(`generate')"
    if `maxlength' > 0 & "`m'" != "maxlength_ignored" local opts "`opts' maxlength(`maxlength')"
    if "`m'" == "wrong_rc" exit 459
    if "`m'" == "always_fails" exit 198
    if "`m'" == "fail_after_output" {
        gen str1 `generate' = "x"
        exit 182
    }
    decode `varlist' `if' `in', `opts'
    if "`m'" == "text_changed" replace `generate' = `generate' + "!" in 1
    if "`m'" == "missing_filled" replace `generate' = "." if missing(`varlist')
    if "`m'" == "storage_type" recast str244 `generate'
    if "`m'" == "variable_label" label variable `generate' "another label"
    if "`m'" == "row_order" {
        tempvar back
        gen long `back' = -_n
        sort `back'
    }
    if "`m'" == "source_changed" replace `varlist' = 2 in 1
end

* _med_check helper mutation reject options: load the input, run the helper
* with the command broken as named; record whether its verdict was right
capture program drop _med_check
program define _med_check
    gettoken helper 0 : 0
    gettoken mutation 0 : 0
    gettoken reject opts : 0
    gettoken name : mutation, parse(":")
    global MED_MUTATION `name'
    use "$MED_INPUT", clear
    capture noisily `helper' x, `opts' testname("`helper' mutation `mutation'")
    local rejected = (_rc != 0 | $TESTS_FAILED != 0)
    * Only these deliberately injected failures are consumed.
    reset_counters
    capture label drop _med_other
    if `rejected' == `reject' global MED_RIGHT $MED_RIGHT `helper':`mutation'
    global MED_ALL $MED_ALL `helper':`mutation'
end

* encode input: repeated strings in no sorted order, an empty string, and a
* price to select rows on
clear
input str8 x int price
"pear" 10
"apple" 20
"" 30
"fig" 40
"apple" 50
"kiwi" 60
end
tempfile input
save "`input'"
global MED_INPUT "`input'"

_med_check assert_same_encode faithful 0
_med_check assert_same_encode faithful_label 0 label(fruit)
_med_check assert_same_encode faithful_if 0 if2("price > 15")
_med_check assert_same_encode faithful_in 0 in2("2/5")
foreach m in code_shift missing_code label_text extra_label_entry ///
    attached_label storage_type format variable_label row_order ///
    source_changed always_fails {
    _med_check assert_same_encode `m' 1
}
_med_check assert_same_encode extra_label_entry:label 1 label(fruit)
_med_check assert_same_encode row_order:if 1 if2("price > 15")
* Both calls fail alike through a typo in the condition (the fake runs encode
* unchanged): a failure, unless the caller expects that error
_med_check assert_same_encode typo_in_if 1 if2("nosuch > 15")
_med_check assert_same_encode faithful_expected_error 0 if2("nosuch > 15") rc(111)
* An expected error that never comes is a failure too
_med_check assert_same_encode faithful_unexpected_success 1 rc(111)
* A numeric source: both commands refuse it with r(107)
drop x
gen int x = price
save "`input'", replace
_med_check assert_same_encode numeric_source 1
_med_check assert_same_encode faithful_numeric_expected 0 rc(107)
_med_check assert_same_encode wrong_rc 1 rc(107)
_med_check assert_same_encode fail_after_output 1 rc(107)

* decode input: labeled codes in no sorted order, a missing, an extended
* missing and a code without a label
clear
input byte x int price
3 10
1 20
. 30
2 40
.a 50
9 60
end
label define fruit 1 "apple" 2 "fig" 3 "pear and more"
label values x fruit
save "`input'", replace

_med_check assert_same_decode faithful 0
_med_check assert_same_decode faithful_maxlength 0 maxlength(4)
_med_check assert_same_decode faithful_if 0 if2("price > 15")
_med_check assert_same_decode faithful_in 0 in2("2/5")
foreach m in text_changed missing_filled storage_type variable_label ///
    row_order source_changed always_fails {
    _med_check assert_same_decode `m' 1
}
_med_check assert_same_decode maxlength_ignored 1 maxlength(4)
_med_check assert_same_decode row_order:if 1 if2("price > 15")
_med_check assert_same_decode typo_in_if 1 if2("nosuch > 15")
_med_check assert_same_decode faithful_expected_error 0 if2("nosuch > 15") rc(111)
_med_check assert_same_decode faithful_unexpected_success 1 rc(111)
* A variable without a value label: both commands refuse it with r(182)
label values x
save "`input'", replace
_med_check assert_same_decode unlabeled_source 1
_med_check assert_same_decode faithful_unlabeled_expected 0 rc(182)
_med_check assert_same_decode fail_after_output 1 rc(182)
_med_check assert_same_decode wrong_rc 1 rc(182)
capture program drop cencode
capture program drop cdecode

local right $MED_RIGHT
foreach check in $MED_ALL {
    gettoken helper mutation : check, parse(":")
    local mutation = substr("`mutation'", 2, .)
    if strpos("`mutation'", "faithful") & !strpos("`mutation'", "unexpected") {
        local name "`helper' passes a faithful command (`mutation')"
    }
    else local name "`helper' catches `mutation'"
    if `: list check in right' test_pass "`name'"
    else test_fail "`name'" "wrong verdict (see the log)"
}
macro drop MED_*
print_summary "encode_decode_comparisons"
global CTOOLS_TEST_COMPLETE "checks"
