/* Targeted regression tests for audit findings A18--A29. */
do tests/stata/lib/validate_setup.do
set seed 516083
program p2_identity
    ctools, version
    assert "`r(version)'" != ""
    assert "`r(version)'" == "`r(plugin_version)'"
    assert "`r(plugin_revision)'" != ""
end

capture noisily p2_identity
if _rc test_fail "A18-A29: identity" "r(`=_rc')"
else test_pass "A18-A29: identity"
print_summary "version_identity"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
