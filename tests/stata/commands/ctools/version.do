/* ctools, version and ctools, environment_check report the same package and
   plugin identity, and ctools, verbose leaves the data alone. */
do tests/stata/lib/validate_setup.do
do tests/stata/lib/coverage_helpers.do
coverage_fixture 3
quietly ctools, version
local version "`r(version)'"
local plugin "`r(plugin_version)'"
local revision "`r(plugin_revision)'"
* The package version is the one ctools.ado states in its header line.
quietly findfile ctools.ado
tempname fh
file open `fh' using `"`r(fn)'"', read text
file read `fh' header
file close `fh'
local stated
if ustrregexm(`"`macval(header)'"', "version ([0-9]+\.[0-9]+\.[0-9]+)") local stated = ustrregexs(1)
quietly ctools, environment_check
local ok = "`version'"!="" & "`plugin'"!="" & "`revision'"!="" & "`version'"=="`plugin'" & "`version'"=="`stated'"
local ok = `ok' & "`r(version)'"=="`version'" & "`r(plugin_version)'"=="`plugin'" & "`r(plugin_revision)'"=="`revision'"
if `ok' test_pass "ctools version and environment identity"
else test_fail "ctools version and environment identity" "version=`version' plugin=`plugin' header=`stated' revision=`revision'; environment_check: `r(version)' `r(plugin_version)' `r(plugin_revision)'"
* ctools, verbose against the data as they were: values, storage, labels,
* characteristics, sort order and the changed flag.
quietly sort id
tempfile before
quietly save "`before'"
local sorted : sortedby
local signature
quietly datasignature
local signature "`r(datasignature)'"
quietly ctools, verbose
local rc = _rc
capture noisily {
    assert `rc' == 0
    cf _all using "`before'", all
    quietly datasignature
    assert "`r(datasignature)'" == "`signature'"
    assert "`: sortedby'" == "`sorted'"
    assert c(changed) == 0
}
if _rc test_fail "ctools verbose preserves data" "r(`=_rc')"
else test_pass "ctools verbose preserves data"
print_summary "ctools version"
global CTOOLS_TEST_COMPLETE "checks"
