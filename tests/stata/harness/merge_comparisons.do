* assert_same_merge and merge_vs_cmerge against fake cmerge programs that run
* merge and then break one thing each. Each helper must report every break,
* and must pass the faithful program.
do tests/stata/lib/validate_setup.do

capture program drop cmerge
program cmerge
    local m "$MSM_MUTATION"
    if "`m'" == "ignore_nolabel" local 0 : subinstr local 0 "nolabel" "", word
    if "`m'" == "ignore_nonotes" local 0 : subinstr local 0 "nonotes" "", word
    merge `0'
    if "`m'" == "row_order" {
        tempvar back
        gen long `back' = -_n
        sort `back'
    }
    if "`m'" == "sort_marker" {
        tempvar row
        gen long `row' = _n
        sort `row'
    }
    if "`m'" == "label_text" label define origin 1 "Imported", modify
    if "`m'" == "label_attached" label values foreign
    if "`m'" == "note" note price: an extra note
    if "`m'" == "storage_type" recast long price
    if "`m'" == "format" format price %9.2f
    if "`m'" == "variable_label" label variable price "another label"
    if "`m'" == "data_label" label data "another data label"
    if "`m'" == "characteristic" char price[extra] "x"
    if "`m'" == "variable_order" order weight
end

* _msm_check mutation reject [options]: run assert_same_merge with cmerge
* broken as named; record whether its verdict (reject or pass) was right
capture program drop _msm_check
program define _msm_check
    gettoken mutation 0 : 0
    gettoken reject opts : 0
    global MSM_MUTATION `mutation'
    use "$MSM_MASTER", clear
    capture noisily assert_same_merge 1:1 id using "$MSM_USING", `opts' testname("merge mutation `mutation'")
    local rejected = (_rc != 0 | $TESTS_FAILED != 0)
    * Only these deliberately injected failures are consumed.
    reset_counters
    if `rejected' == `reject' global MSM_RIGHT $MSM_RIGHT `mutation'
    global MSM_ALL $MSM_ALL `mutation'
end

* Master: a value-labeled variable, notes; using: a label the master lacks,
* notes on a variable and on the data
tempfile master using
sysuse auto, clear
gen id = _n
keep id price foreign
note price: master note
save "`master'"
sysuse auto, clear
gen id = 75 - _n
keep id weight
gen byte heavy = weight > 3000
label define heavy_lab 0 "light" 1 "heavy"
label values heavy heavy_lab
note weight: using note
note: using data note
save "`using'"
global MSM_MASTER `master'
global MSM_USING `using'
global MSM_RIGHT
global MSM_ALL

_msm_check faithful 0
foreach mutation in row_order sort_marker label_text label_attached note ///
    storage_type format variable_label data_label characteristic variable_order {
    _msm_check `mutation' 1
}
_msm_check faithful_nolabel 0 nolabel
_msm_check ignore_nolabel 1 nolabel
_msm_check faithful_nonotes 0 nonotes
_msm_check ignore_nonotes 1 nonotes
capture program drop cmerge

* merge_vs_cmerge: the same, and after a failure other than assert()'s the
* master must be as it was before (merge itself leaves it sorted)
program cmerge
    local m "$MSM_MUTATION"
    preserve
    capture noisily merge `0'
    local rc = _rc
    if `rc' & "`m'" != "vs_failure_leaves_sorted" restore
    else restore, not
    if "`m'" == "vs_note" & !`rc' note: an extra note
    if "`m'" == "vs_wrong_rc" & `rc' exit 198
    exit `rc'
end
capture program drop _msm_vs_check
program define _msm_vs_check
    args mutation reject master
    global MSM_MUTATION `mutation'
    use "`master'", clear
    capture noisily merge_vs_cmerge 1:1 id using "$MSM_USING"
    local rejected = (_rc != 0)
    if `rejected' == `reject' global MSM_RIGHT $MSM_RIGHT `mutation'
    global MSM_ALL $MSM_ALL `mutation'
end
tempfile unique_master dup_master
clear
input long id double x
3 30
1 10
2 20
end
save "`unique_master'"
clear
input long id double x
2 20
1 10
1 11
end
save "`dup_master'"
_msm_vs_check vs_faithful 0 "`unique_master'"
_msm_vs_check vs_note 1 "`unique_master'"
_msm_vs_check vs_faithful_failure 0 "`dup_master'"
_msm_vs_check vs_failure_leaves_sorted 1 "`dup_master'"
_msm_vs_check vs_wrong_rc 1 "`dup_master'"
capture program drop cmerge

local right $MSM_RIGHT
foreach mutation in $MSM_ALL {
    local helper = cond(substr("`mutation'", 1, 3) == "vs_", "merge_vs_cmerge", "assert_same_merge")
    if strpos("`mutation'", "faithful") local name "`helper' passes a faithful merge (`mutation')"
    else local name "`helper' catches `mutation'"
    if `: list mutation in right' test_pass "`name'"
    else test_fail "`name'" "wrong verdict (see the log)"
}
macro drop MSM_*
print_summary "merge_comparisons"
global CTOOLS_TEST_COMPLETE "checks"
