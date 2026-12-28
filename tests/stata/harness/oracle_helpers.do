/* Output oracles reject corruptions and require actual reference output.
   Matching-error compatibility is covered by test_error_match controls.
   The oracles' own checks fail on purpose below; each outcome is recorded
   with _oh_record and reported as a check after the counters are reset. */
do tests/stata/lib/validate_setup.do
do tests/stata/lib/coverage_helpers.do
global OH_N 0
capture program drop _oh_record
program define _oh_record
    args ok name
    global OH_N = $OH_N + 1
    global OH_OK_$OH_N = `ok'
    global OH_NAME_$OH_N `"`name'"'
end
coverage_fixture 1
capture mata: assert(coverage_isnumeric_equal((1e-16,1),(9e-16,1))==0)
_oh_record `=!_rc' "numeric equality rejects 1e-16 against 9e-16"
capture mata: assert(coverage_isnumeric_equal((.a,.),(.b,.))==0)
_oh_record `=!_rc' "numeric equality rejects .a against .b"
capture mata: assert(coverage_isnumeric_equal((1,2),(1\2))==0)
_oh_record `=!_rc' "numeric equality rejects a row against a column"
capture mata: assert(coverage_isnumeric_equal((0,1),(0,1))==1)
_oh_record `=!_rc' "numeric equality accepts equal values"
capture mata: assert(coverage_isnumeric_equal((1e12),(1e12+1))==1)
_oh_record `=!_rc' "numeric equality accepts 1e12 against 1e12+1"

program coverage_bad_data
    args mutation
    if "`mutation'"=="value" replace y=0 in 1
    if "`mutation'"=="missing" replace y=.a in 1
    if "`mutation'"=="dropvar" drop y
    if "`mutation'"=="dropobs" drop in 1
    if "`mutation'"=="name" rename y changed_y
    if "`mutation'"=="order" order y
    if "`mutation'"=="label" label var y "wrong label"
    if "`mutation'"=="valuelabel" label define groups 1 "wrong value label", modify
    if "`mutation'"=="note" notes: incorrect extra note
    if "`mutation'"=="format" format y %21.6f
    if "`mutation'"=="roworder" gsort -id
    if "`mutation'"=="error" exit 198
end
foreach mutation in value missing dropvar dropobs name order label valuelabel note format roworder error {
    local before=$TESTS_FAILED
    coverage_data, reference(coverage_bad_data correct) candidate(coverage_bad_data `mutation') name("mutation `mutation'")
    _oh_record `=$TESTS_FAILED==`before'+1' "mutation `mutation' caught"
}
local before=$TESTS_FAILED
coverage_data, reference(coverage_bad_data error) candidate(coverage_bad_data error) name("two failing commands")
_oh_record `=$TESTS_FAILED==`before'+1' "two failing commands caught"
local before=$TESTS_FAILED
coverage_data, reference(coverage_bad_data correct) candidate(coverage_bad_data correct) name("identity")
_oh_record `=$TESTS_FAILED==`before'' "identity accepted"

// Empty label mappings and empty datasets must pass identity comparisons.
foreach state in no_labels no_observations {
    preserve
    label values group
    if "`state'"=="no_observations" keep if 0
    local before=$TESTS_FAILED
    coverage_data, reference(coverage_bad_data correct) candidate(coverage_bad_data correct) name("identity `state'")
    _oh_record `=$TESTS_FAILED==`before'' "identity `state' accepted"
    restore
}
local before=$TESTS_FAILED
coverage_data, reference(coverage_export_readback, ctools(0) kind(delimited)) candidate(coverage_export_readback, ctools(0) kind(delimited)) name("native CSV identity")
_oh_record `=$TESTS_FAILED==`before'' "native CSV identity accepted"

program coverage_bad_estimate, eclass
    args mutation
    quietly regress y x z
    tempname b V
    matrix `b'=e(b)
    matrix `V'=e(V)
    if "`mutation'"=="coefficient" matrix `b'[1,1]=0
    if "`mutation'"=="covariance" matrix `V'[1,1]=10*`V'[1,1]
    if "`mutation'"=="names" matrix colnames `b'=wrong z _cons
    if "`mutation'"=="sample" {
        tempvar sample
        gen byte `sample'=e(sample)
        replace `sample'=0 in 1
        ereturn repost b=`b' V=`V', esample(`sample') rename
    }
    else ereturn repost b=`b' V=`V', rename
    if "`mutation'"=="count" ereturn scalar N=e(N)-1
end
foreach mutation in coefficient covariance names sample count {
    local before=$TESTS_FAILED
    coverage_estimate, reference(regress y x z) candidate(coverage_bad_estimate `mutation') name("estimation mutation `mutation'")
    _oh_record `=$TESTS_FAILED>`before'' "estimation mutation `mutation' caught"
}
local before=$TESTS_FAILED
coverage_estimate, reference(regress y x z) candidate(regress y x z) name("required absent diagnostic") required("absent_statistic")
_oh_record `=$TESTS_FAILED>`before'' "required absent diagnostic caught"
local before=$TESTS_FAILED
coverage_display, reference(regress y x z, level(90)) candidate(regress y x z, level(90)) name("native display identity") has("90%") table
_oh_record `=$TESTS_FAILED==`before'' "native display identity accepted"
coverage_display, reference(regress y x z, level(90)) candidate(regress y x z, level(95)) name("wrong confidence level") has("90%") table
_oh_record `=$TESTS_FAILED>`before'' "wrong confidence level caught"
// The precision adapter must reproduce native results and CSV bytes exactly.
coverage_prepare_bins_reference
forvalues variant=1/3 {
    coverage_fixture `variant'
    tempfile native_csv exposed_csv
    binscatter y x, controls(z) by(group) nquantiles(10) nodraw savedata("`native_csv'") replace
    local native_N=e(N)
    matrix native_coefs=e(y1_coefs)
    coverage_binscatter y x, controls(z) by(group) nquantiles(10) nodraw savedata("`exposed_csv'") replace
    capture noisily {
        assert e(N)==`native_N'
        matrix exposed_coefs=e(y1_coefs)
        mata: assert(st_matrix("native_coefs")==st_matrix("exposed_coefs"))
        mata: fh=fopen(st_local("native_csv")+".csv","r"); native_bytes=fread(fh,1000000); fclose(fh)
        mata: fh=fopen(st_local("exposed_csv")+".csv","r"); exposed_bytes=fread(fh,1000000); fclose(fh)
        mata: assert(native_bytes==exposed_bytes)
    }
    _oh_record `=!_rc' "binscatter adapter matches native results and CSV bytes, variant `variant'"
    erase "`native_csv'.csv"
    erase "`native_csv'.do"
    erase "`exposed_csv'.csv"
    erase "`exposed_csv'.do"
}
// Storage, label attachment, arbitrary characteristics and exact IDs
// remain part of equality even when one computed column allows rounding.
program coverage_mutate_field
    args mutation
    if "`mutation'"=="swap" replace id=2000000003-id in 1/2
    if "`mutation'"=="round" recast float id, force
    if "`mutation'"=="type" recast double g
    if "`mutation'"=="width" recast str20 s
    if "`mutation'"=="source" char x[source]
    if "`mutation'"=="attachment" {
        label copy groups identical
        label values group identical
    }
    if "`mutation'"=="perturb" replace computed=computed*(1+1e-8)
end
coverage_fixture 1
quietly recast double id
quietly replace id=id+1000000000
char x[source] "original"
gen double computed=x
foreach mutation in swap round type width source attachment perturb {
    local before=$TESTS_FAILED
    coverage_data, reference(coverage_mutate_field none) candidate(coverage_mutate_field `mutation') ///
        approximate(computed) name("field `mutation'")
    _oh_record `=$TESTS_FAILED==`before'+("`mutation'"!="perturb")' "field `mutation' evaluated correctly"
}

foreach result in 1.5 1.1 {
    gen double out=`result'
    coverage_median_autotype
    local target=cond(`result'==float(`result'),"float","double")
    capture assert "`: type out'"=="`target'" & out==`result'
    _oh_record `=!_rc' "median reference preserves `result' exactly in `target'"
    drop out
}

// The candidate may use a different random stream. Entirely ineligible
// draws and changes to retained excluded observations are both errors.
program coverage_bad_sample
    args mutation
    if "`mutation'"=="omit" {
        * Substitute an eligible ID of the same stratum for an excluded ID.
        keep if id>451 | id==1
        exit
    }
    sample 0 if id<451, by(group)
    quietly replace y=999999
end
coverage_fixture 1
foreach side in "<451" ">450" {
    local before=$TESTS_FAILED
    coverage_sampling, reference(bsample 25 if id<451, strata(group)) ///
        candidate(bsample 25 if id`side', strata(group)) eligible(if id<451) name("bootstrap `side'")
    _oh_record `=$TESTS_FAILED==`before'+("`side'"==">450")' "bootstrap eligibility `side'"
}
foreach mutation in omit change {
    local before=$TESTS_FAILED
    coverage_sampling, reference(sample 0 if id<451, by(group)) candidate(coverage_bad_sample `mutation') ///
        eligible(if id<451) name("excluded rows `mutation'")
    _oh_record `=$TESTS_FAILED==`before'+1' "excluded rows `mutation' rejected"
}

// An omitted or incorrect first row is invisible in the last r() pair.
program coverage_distinct_table, rclass
    args mutation
    preserve
    if "`mutation'"=="wrong" quietly replace g=1
    if "`mutation'"=="omit" distinct s if id<451
    else distinct g s if id<451
    return add
end
foreach mutation in omit wrong correct {
    local before=$TESTS_FAILED
    coverage_count, reference(distinct g s if id<451) candidate(coverage_distinct_table `mutation') ///
        name("distinct `mutation'")
    _oh_record `=$TESTS_FAILED==`before'+("`mutation'"!="correct")' "distinct table `mutation'"
}

// idcluster(): ids that split or merge cluster copies are rejected
program coverage_bad_idcluster
    args mutation
    bsample, cluster(g) idcluster(newid)
    if "`mutation'"=="split" replace newid=newid+1 in 1
    if "`mutation'"=="merge" replace newid=1 if newid==2
end
coverage_fixture 1
quietly replace g=ceil(id/3)
local before=$TESTS_FAILED
coverage_sampling, reference(bsample, cluster(g) idcluster(newid)) candidate(coverage_bad_idcluster none idcluster(newid)) name("idcluster identity")
_oh_record `=$TESTS_FAILED==`before'' "idcluster identity accepted"
foreach mutation in split merge {
    local before=$TESTS_FAILED
    coverage_sampling, reference(bsample, cluster(g) idcluster(newid)) candidate(coverage_bad_idcluster `mutation' idcluster(newid)) name("idcluster `mutation'")
    _oh_record `=$TESTS_FAILED==`before'+1' "idcluster `mutation' caught"
}
* All failures above were deliberate. Do not let them escape as real failures,
* or teach the runner to ignore failed counters: reset the counters, then
* report each recorded outcome.
reset_counters
local all_ok 1
forvalues i=1/$OH_N {
    if ${OH_OK_`i'} test_pass `"${OH_NAME_`i'}"'
    else test_fail `"${OH_NAME_`i'}"' "not as expected"
    local all_ok = `all_ok' & ${OH_OK_`i'}
    macro drop OH_OK_`i' OH_NAME_`i'
}
macro drop OH_N
capture program drop _oh_record
if `all_ok' test_pass "coverage helpers reject every injected mutation"
else test_fail "coverage helpers reject every injected mutation" "an outcome was not as expected"
print_summary "oracle helpers"
global CTOOLS_TEST_COMPLETE "checks"
