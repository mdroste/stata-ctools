/* Regression contracts for the 21 SEP24_ASTRA_AUDIT findings. */
do tests/stata/lib/validate_setup.do
capture erase "temp/space threads(2) name.csv"
capture erase "temp/space threads(2) name.xlsx"

capture noisily {
    clear
    set obs 1
    forvalues i=1/1100 {
        gen double long_variable_name_for_test_`i' = `i'+.125
    }
    cexport delimited using "temp/sep24_wide.csv", replace
    cexport excel using "temp/sep24_wide.xlsx", firstrow(variables) replace
    import delimited using "temp/sep24_wide.csv", clear varnames(1)
    assert c(k) == 1100
    forvalues i=1/1100 {
        assert long_variable_name_for_test_`i' == `i'+.125
    }
    import excel using "temp/sep24_wide.xlsx", clear firstrow
    assert c(k) == 1100
    forvalues i=1/1100 {
        assert long_variable_name_for_test_`i' == `i'+.125
    }
}
if _rc test_fail "A13 complete wide export metadata" "r(`=_rc')"
else test_pass "A13 complete wide export metadata"
print_summary "wide_metadata"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
