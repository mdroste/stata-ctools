/* Ado/plugin handshake and load failures. A copy of _ctools_load that expects
   another protocol, or that reads no protocol, stands in for a plugin from
   another release; a file that is not a plugin stands in for a damaged one.
   Loading the shared plugin twice keeps its identity. */
do tests/stata/lib/validate_setup.do
tempfile scratch
local root "`scratch'_loader"
foreach sub in "" /mismatch /none /damaged {
    capture mkdir "`root'`sub'"
}
* Each command carries _ctools_load as its own subprogram
* (scripts/ado_helpers.py), so the mocks are copies of the commands tested,
* edited in their own loader.
local mocked 1
local mocked_cmds csort cexport cimport creplace
foreach cmd of local mocked_cmds {
    findfile `cmd'.ado
    local source `"`r(fn)'"'
    filefilter `"`source'"' "`root'/mismatch/`cmd'.ado", from("__ado_protocol \Q") to("__ado_protocol \Q0")
    local mocked = `mocked' & r(occurrences) == cond("`cmd'"=="creplace", 2, 1)
    filefilter `"`source'"' "`root'/none/`cmd'.ado", from("ctools_plugin, \Qversion\Q") to("ctools_plugin, \Qclock\Q")
    local mocked = `mocked' & r(occurrences) == cond("`cmd'"=="creplace", 2, 1)
}
if `mocked' test_pass "loader mocks built from the commands' own _ctools_load"
else test_fail "loader mocks built from the commands' own _ctools_load" "the protocol stamp or the identity call was not found"

_ctools_load
local plugin "`__ctools_plugin'"
local protocol "`__ctools_plugin_protocol'"
quietly ctools, version
if "`protocol'" != "" & "`r(plugin_protocol)'" == "`protocol'" test_pass "plugin reports its protocol"
else test_fail "plugin reports its protocol" "loader=`protocol' ctools=`r(plugin_protocol)'"

clear
set obs 5
gen double x = 6 - _n
gen str4 s = "v" + string(_n)
tempfile original
quietly save "`original'"
quietly export delimited using "`root'/in.csv", replace
if c(stata_version) >= 16 quietly export sasxport5 * using "`root'/in.xpt", replace vallabfile(none)

foreach mock in mismatch none {
    adopath ++ "`root'/`mock'"
    * the next call of each command loads its mock from the adopath
    discard
    capture csort x
    local rc_sort = _rc
    capture cf _all using "`original'"
    local same_sort = !_rc
    capture erase "`root'/out.csv"
    capture cexport delimited using "`root'/out.csv", delimiter(";") replace
    local rc_export = _rc
    capture confirm file "`root'/out.csv"
    local wrote = !_rc
    capture cimport delimited using "`root'/in.csv", clear
    local rc_import = _rc
    capture cf _all using "`original'"
    local same_import = !_rc
    local rc_xpt = .
    local same_xpt = 0
    if c(stata_version) >= 16 {
        capture cimport sasxport5 using "`root'/in.xpt", clear
        local rc_xpt = _rc
        capture cf _all using "`original'"
        local same_xpt = !_rc
    }
    preserve
    clear
    quietly set obs 1000000
    generate double x=1
    capture creplace x=2
    local rc_replace=_rc
    capture assert x==1
    local same_replace = !_rc
    restore
    if `rc_replace'==9 & `same_replace' test_pass "`mock' protocol: accelerated creplace refuses before writing"
    else test_fail "`mock' protocol: accelerated creplace refuses before writing" "rc=`rc_replace' unchanged=`same_replace'"
    adopath - "`root'/`mock'"
    discard
    use "`original'", clear
    if `rc_sort' == 9 & `same_sort' test_pass "`mock' protocol: csort stops before changing data"
    else test_fail "`mock' protocol: csort stops before changing data" "rc=`rc_sort' unchanged=`same_sort'"
    if `rc_export' == 9 & !`wrote' test_pass "`mock' protocol: cexport stops before writing"
    else test_fail "`mock' protocol: cexport stops before writing" "rc=`rc_export' wrote=`wrote'"
    if `rc_import' == 9 & `same_import' test_pass "`mock' protocol: cimport keeps the data"
    else test_fail "`mock' protocol: cimport keeps the data" "rc=`rc_import' unchanged=`same_import'"
    * export sasxport5 (the fixture) needs Stata 16
    if c(stata_version) < 16 test_skip "`mock' protocol: cimport sasxport5 keeps the data" "Stata `c(stata_version)' cannot write the sasxport5 fixture"
    else if `rc_xpt' == 9 & `same_xpt' test_pass "`mock' protocol: cimport sasxport5 keeps the data"
    else test_fail "`mock' protocol: cimport sasxport5 keeps the data" "rc=`rc_xpt' unchanged=`same_xpt'"
}

* A damaged plugin exits with the loader's own return code, not r(601).
tempname fh
file open `fh' using "`root'/damaged/`plugin'", write replace
file write `fh' "not a plugin"
file close `fh'
capture program loader_damaged_plugin, plugin using("`root'/damaged/`plugin'")
local expected = _rc
adopath ++ "`root'/damaged"
capture program drop _ctools_load
capture _ctools_load
local rc_damaged = _rc
adopath - "`root'/damaged"
capture program drop _ctools_load
if `expected' & `rc_damaged' == `expected' test_pass "damaged plugin returns the loader's code"
else test_fail "damaged plugin returns the loader's code" "loader rc=`expected' _ctools_load rc=`rc_damaged'"

capture csort x
local rc_sort = _rc
capture assert x == _n & s == "v" + string(6 - _n)
if !`rc_sort' & !_rc & "`: sortedby'" == "x" test_pass "commands run after the mocks are removed"
else test_fail "commands run after the mocks are removed" "rc=`rc_sort': csort did not sort"

* Loading the shared plugin a second time keeps the plugin's identity.
capture noisily {
    _ctools_load
    assert "`__ctools_plugin_version'" != ""
    local revision "`__ctools_plugin_revision'"
    _ctools_load
    assert "`__ctools_plugin_revision'" == "`revision'"
}
if _rc test_fail "A20 repeated shared plugin loading" "r(`=_rc')"
else test_pass "A20 repeated shared plugin loading"

foreach cmd of local mocked_cmds {
    capture erase "`root'/mismatch/`cmd'.ado"
    capture erase "`root'/none/`cmd'.ado"
}
foreach file in damaged/`plugin' in.csv in.xpt out.csv {
    capture erase "`root'/`file'"
}
print_summary "ctools loader"
global CTOOLS_TEST_COMPLETE "checks"
