* Failures keep the caller's data and publish no partial files; Unicode
* paths work for every format.
version 14.1
args fixtures plugin_dir
do "tests/stata/lib/validate_setup.do"
if `"`plugin_dir'"' != "" adopath ++ `"`plugin_dir'"'

* CRC and XML corruption fail before replacing the caller's data.
foreach name in bitflip truncated-xml {
    clear
    set obs 1
    gen sentinel = 42
    capture noisily cimport excel `"`fixtures'/`name'.xlsx"', clear
    local rc = _rc
    capture noisily {
        assert `rc' != 0
        assert _N == 1 & c(k) == 1
        assert sentinel == 42
    }
    if _rc test_fail "xlsx `name' fails and keeps the data" "r(`=_rc')"
    else test_pass "xlsx `name' fails and keeps the data"
}
capture noisily {
    cimport excel `"`fixtures'/valid.xlsx"', clear
    assert _N == 2 & A[1] == 123 & A[2] == 456
}
if _rc test_fail "xlsx valid workbook imports" "r(`=_rc')"
else test_pass "xlsx valid workbook imports"

* An existing companion must not leave a newly published geometry file.
capture noisily {
    cimport shp `"`fixtures'/point.shp"', clear
    capture noisily cexport shp using `"`fixtures'/partial.shp"', shx
    assert _rc == 602
    capture confirm file `"`fixtures'/partial.shp"'
    assert _rc == 601
    cexport shp using `"`fixtures'/complete.shp"', shx
    confirm file `"`fixtures'/complete.shx"'
}
if _rc test_fail "shp export with an existing companion publishes no geometry file" "r(`=_rc')"
else test_pass "shp export with an existing companion publishes no geometry file"

* Explicit protection precedes scans for every binary reader.
foreach kind in dbase shp sas spss sasxport5 sasxport8 {
    clear
    set obs 2
    gen sentinel = 43 - _n
    sort sentinel
    label var sentinel "snapshot label"
    char _dta[protected] "yes"
    capture noisily cimport `kind' `"`fixtures'/corrupt.dbf"', clear snapshot
    local rc = _rc
    capture noisily {
        assert `rc' != 0
        assert _N == 2 & c(k) == 1
        assert sentinel[1] == 41 & sentinel[2] == 42
        local label : variable label sentinel
        assert `"`label'"' == "snapshot label"
        local protected : char _dta[protected]
        assert "`protected'" == "yes"
    }
    if _rc test_fail "`kind' import of a corrupt file keeps the data, labels and characteristics" "r(`=_rc')"
    else test_pass "`kind' import of a corrupt file keeps the data, labels and characteristics"
}
* Preserve/restore on failures after the scan as well as before it.
capture noisily {
    clear
    set obs 2
    gen x = _n
    cexport dbase using `"`fixtures'/valid.dbf"'
    replace x = 42
    global CTOOLS_cimport_fault load
    capture noisily cimport dbase `"`fixtures'/valid.dbf"', clear snapshot
    local failed = _rc
    macro drop CTOOLS_cimport_fault
    assert `failed' != 0
    assert _N == 2 & x[1] == 42 & x[2] == 42
    cimport dbase `"`fixtures'/valid.dbf"', clear snapshot
    assert x[1] == 1 & x[2] == 2
}
macro drop CTOOLS_cimport_fault
if _rc test_fail "dBase import failing after the scan restores the data" "r(`=_rc')"
else test_pass "dBase import failing after the scan restores the data"

* A blocked second companion must leave neither the transport nor the first companion.
capture noisily {
    format x %9.0g
    label define yesno 1 "one" 2 "two"
    label values x yesno
    capture noisily cexport sasxport5 using `"`fixtures'/transport.xpt"', vallabfile(both)
    assert _rc == 602
    foreach file in transport.xpt formats.xpf {
        capture confirm file `"`fixtures'/`file'"'
        assert _rc == 601
    }
    label values x
}
if _rc test_fail "XPORT5 export blocked at its second companion leaves no file" "r(`=_rc')"
else test_pass "XPORT5 export blocked at its second companion leaves no file"

* Unicode paths exercise staging, direct IO, vendor codecs and commit.
local unicode = uchar(233) + uchar(28204) + uchar(35430)
mkdir `"`fixtures'/`unicode'"'
foreach format in delimited dbase excel sas spss sasxport8 {
    local ext csv
    if "`format'" == "dbase" local ext dbf
    if "`format'" == "excel" local ext xlsx
    if "`format'" == "sas" local ext sas7bdat
    if "`format'" == "spss" local ext sav
    if "`format'" == "sasxport8" local ext v8xpt
    local filename `"`fixtures'/`unicode'.`ext'"'
    * XPORT derives an ASCII SAS member name from the basename.
    if "`format'" == "sasxport8" local filename `"`fixtures'/`unicode'/data.`ext'"'
    capture noisily {
        cexport `format' using `"`filename'"', replace
        cimport `format' `"`filename'"', clear
        assert _N == 2
    }
    if _rc test_fail "`format' export and import through a Unicode path" "r(`=_rc')"
    else test_pass "`format' export and import through a Unicode path"
}

capture noisily {
    cexport excel using `"`fixtures'/`unicode'.xls"', replace
    cimport excel `"`fixtures'/`unicode'.xls"', clear
    assert _N == 2
}
if _rc test_fail "xls export and import through a Unicode path" "r(`=_rc')"
else test_pass "xls export and import through a Unicode path"

print_summary "file integrity"
global CTOOLS_TEST_COMPLETE "checks"
