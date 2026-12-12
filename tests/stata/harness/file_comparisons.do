* The file comparison helpers reject what they used to let through:
* assert_same_import with other names, types, formats or labels than native's;
* assert_same_export with other bytes (quoting, number text); cio_error_test
* when both commands succeed with different results (data for an import, the
* written file or workbook for an export). Each helper runs against stub
* cimport and cexport programs that call the native command and then make
* one mistake of the kind the helper used to miss; the right result must
* still pass. (assert_same_import_errtol, which passed when both commands
* failed, is gone: its calls now use assert_same_import.)
do "tests/stata/lib/io_test_helpers.do"

* Run one helper call that must record a failure (or a pass), and report
* whether it did; the helper's own record is taken back out of the counts.
capture program drop _fc_expect
program define _fc_expect
    syntax, name(string) expect(string) cmd(string asis)
    local p0 = $TESTS_PASSED
    local f0 = $TESTS_FAILED
    capture noisily `cmd'
    local rc = _rc
    local dp = $TESTS_PASSED - `p0'
    local df = $TESTS_FAILED - `f0'
    global TESTS_PASSED = `p0'
    global TESTS_FAILED = `f0'
    global TESTS_TOTAL = $TESTS_PASSED + $TESTS_FAILED + $TESTS_SKIPPED
    global FAILURE_COUNT = $TESTS_FAILED
    if "`expect'" == "fail" local ok = `rc' == 0 & `df' == 1 & `dp' == 0
    else local ok = `rc' == 0 & `dp' == 1 & `df' == 0
    if `ok' test_pass "`name'"
    else test_fail "`name'" "rc=`rc', passes `dp', failures `df'"
end

tempfile __base
local dir `"`__base'_fc"'
capture mkdir `"`dir'"'
sysuse auto, clear
keep make price mpg foreign
keep in 1/12
replace make = `"say "hi", "' + make in 2
tempfile data
quietly save `data'
quietly export delimited using `"`dir'/data.csv"', replace

* ---------------------------------------------------------------------------
* cimport stub: native import, then $FC_MUTATION
* ---------------------------------------------------------------------------
capture program drop cimport
program define cimport
    import `0'
    if "$FC_MUTATION" == "rename" rename price cost
    if "$FC_MUTATION" == "type" recast double mpg
    if "$FC_MUTATION" == "format" format price %12.2f
    if "$FC_MUTATION" == "label" label variable price "a price"
    if "$FC_MUTATION" == "value" replace mpg = mpg + 1 in 3
    if "$FC_MUTATION" == "order" gsort -price
    if "$FC_MUTATION" == "fail" error 198
end

* assert_same_import compares names, types, formats and variable labels by
* position as well as values
foreach m in rename type format label value order {
    global FC_MUTATION "`m'"
    _fc_expect, name("assert_same_import fails on a different `m'") expect(fail) ///
        cmd(assert_same_import using `"`dir'/data.csv"', testname("mutation `m'"))
}
global FC_MUTATION ""
_fc_expect, name("assert_same_import passes native's own result") expect(pass) ///
    cmd(assert_same_import using `"`dir'/data.csv"', testname("mutation none"))

* cio_error_test, import: both succeed, so the data must match
foreach m in value type label {
    global FC_MUTATION "`m'"
    _fc_expect, name("cio_error_test import fails when both succeed with a different `m'") expect(fail) ///
        cmd(cio_error_test, name("mutation `m'") cmd(delimited using `"`dir'/data.csv"', clear))
}
global FC_MUTATION "fail"
_fc_expect, name("cio_error_test import fails on a different return code") expect(fail) ///
    cmd(cio_error_test, name("mutation fail") cmd(delimited using `"`dir'/data.csv"', clear))
global FC_MUTATION ""
_fc_expect, name("cio_error_test import passes native's own result") expect(pass) ///
    cmd(cio_error_test, name("mutation none") cmd(delimited using `"`dir'/data.csv"', clear))
program drop cimport

* ---------------------------------------------------------------------------
* cexport stub: native export (without cexport's crlf), then $FC_MUTATION
* ---------------------------------------------------------------------------
capture program drop cexport
program define cexport
    local 0 : subinstr local 0 " crlf" "", all
    preserve
    * the same values written as 4099.00 and so on
    if "$FC_MUTATION" == "number" {
        format price %12.2f
        local 0 `"`0' datafmt"'
    }
    if "$FC_MUTATION" == "value" replace mpg = mpg + 1 in 3
    if "$FC_MUTATION" == "quote" local 0 `"`0' quote"'
    if "$FC_MUTATION" == "sheet" local 0 : subinstr local 0 `"sheet("S1""' `"sheet("S2""'
    export `0'
    if "$FC_MUTATION" == "extrasheet" {
        gettoken kind rest : 0
        gettoken usingword rest : rest
        gettoken file : rest, parse(",")
        export excel using `"`file'"', sheet("Extra") sheetmodify
    }
    restore
end

* assert_same_export compares the bytes, so quoting and number text count
use `data', clear
foreach m in number quote value {
    global FC_MUTATION "`m'"
    _fc_expect, name("assert_same_export fails on a different `m'") expect(fail) ///
        cmd(assert_same_export, testname("mutation `m'"))
}
global FC_MUTATION ""
_fc_expect, name("assert_same_export passes native's own bytes") expect(pass) ///
    cmd(assert_same_export, testname("mutation none"))
* a value label exported as text, the same on both sides
use `data', clear
_fc_expect, name("assert_same_export passes labelled values") expect(pass) ///
    cmd(assert_same_export make foreign, testname("labels"))

* cio_error_test, export: both succeed, so the files must match
foreach m in number value {
    use `data', clear
    global FC_MUTATION "`m'"
    _fc_expect, name("cio_error_test delimited export fails when both succeed with a different `m'") expect(fail) ///
        cmd(cio_error_test, name("mutation `m'") verb(export) cmd(delimited using `"`dir'/d_<side>.csv"', replace))
}
use `data', clear
global FC_MUTATION ""
_fc_expect, name("cio_error_test delimited export passes native's own file") expect(pass) ///
    cmd(cio_error_test, name("mutation none") verb(export) cmd(delimited using `"`dir'/d_<side>.csv"', replace))
foreach m in value sheet extrasheet {
    use `data', clear
    global FC_MUTATION "`m'"
    _fc_expect, name("cio_error_test excel export fails when both succeed with a different `m'") expect(fail) ///
        cmd(cio_error_test, name("mutation `m'") verb(export) cmd(excel using `"`dir'/x_<side>.xlsx"', sheet("S1") firstrow(variables) replace))
}
use `data', clear
global FC_MUTATION ""
_fc_expect, name("cio_error_test excel export passes native's own workbook") expect(pass) ///
    cmd(cio_error_test, name("mutation none") verb(export) cmd(excel using `"`dir'/x_<side>.xlsx"', sheet("S1") firstrow(variables) replace))
program drop cexport
global FC_MUTATION

print_summary "file_comparisons"
global CTOOLS_TEST_COMPLETE "checks"
