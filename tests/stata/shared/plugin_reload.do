/* Regression contracts for the 21 SEP24_ASTRA_AUDIT findings. */
do tests/stata/lib/validate_setup.do
capture erase "temp/sep24_wide.csv"
capture erase "temp/sep24_wide.xlsx"

capture noisily {
    _ctools_load
    assert "`__ctools_plugin_version'" != ""
    local revision "`__ctools_plugin_revision'"
    _ctools_load
    assert "`__ctools_plugin_revision'" == "`revision'"
}
if _rc test_fail "A20 repeated shared plugin loading" "r(`=_rc')"
else test_pass "A20 repeated shared plugin loading"
print_summary "plugin_reload"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
