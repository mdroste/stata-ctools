* Encodings, labels, dates, file names and failure paths of cimport and
* cexport, mostly against the native commands. The argument is the fixture
* folder.
gettoken fixtures 0 : 0
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/byte_files.do"
set more off
capture mkdir "temp"
capture mkdir "temp/audit_io"
local dir "temp/audit_io"

* strL SPI reads must stay on the host thread above the parallel cutoff.
clear
set obs 20000
gen long id = _n
gen strL text = "long text " + string(id) + char(10) + "tail"
tempfile expected
save `expected'
capture noisily {
    cexport parquet using "`dir'/long.parquet", replace threads(4)
    cimport parquet using "`dir'/long.parquet", clear
    unab columns : _all
    assert "`columns'" == "id text" & _N == 20000
    cf id text using `expected'
}
if _rc test_fail "parquet round trip of 20,000 strL values on four threads" "r(`=_rc')"
else test_pass "parquet round trip of 20,000 strL values on four threads"

* The metadata-aware round trip is in csql/parquet_labels.do.
global audit_global "EXPANDED"

* valid legacy dates; invalid display masks fail before creating a file.
clear
set obs 2
gen double d = 22000 + _n
format d %d
foreach kind in delimited excel {
    local ext = cond("`kind'"=="excel", "xlsx", "csv")
    capture erase "`dir'/bad.`ext'"
    capture cexport `kind' using "`dir'/bad.`ext'", datestring("YYYY-MM-DD") replace
    local rc = _rc
    capture confirm file "`dir'/bad.`ext'"
    if `rc' == 198 & _rc test_pass "`kind' export refuses an invalid datestring() mask and writes no file"
    else test_fail "`kind' export refuses an invalid datestring() mask and writes no file" "r(`rc')"
}
capture noisily {
    cexport parquet using "`dir'/date.parquet", replace
    cimport parquet using "`dir'/date.parquet", clear
    assert d == 22000 + _n
    assert substr("`: format d'",1,3) == "%td" | substr("`: format d'",1,2) == "%d"
}
if _rc test_fail "parquet round trip of %d dates" "r(`=_rc')"
else test_pass "parquet round trip of %d dates"

* filenames containing macro characters are not reinterpreted.
capture noisily {
    mata: st_local("literal", "temp/audit_io/file"+char(36)+"audit_global.csv")
    cexport delimited using `"`macval(literal)'"', replace
    confirm file `"`macval(literal)'"'
    mata: st_local("literal", "temp/audit_io/file"+char(36)+"audit_global.parquet")
    cexport parquet using `"`macval(literal)'"', replace
    confirm file `"`macval(literal)'"'
    cimport parquet `"`macval(literal)'"', clear
    assert d == 22000 + _n
}
if _rc test_fail "file names with a dollar sign are not expanded" "r(`=_rc')"
else test_pass "file names with a dollar sign are not expanded"

* rejected values preserve the destination and unrelated temp names.
tempname fh
file open `fh' using "`dir'/safe.parquet", write replace text
file write `fh' "keep destination"
file close `fh'
file open `fh' using "`dir'/safe.parquet.ctools-tmp", write replace text
file write `fh' "keep sibling"
file close `fh'
clear
set obs 1
gen str20 bad = "invalid" + char(255)
capture noisily cexport parquet using "`dir'/safe.parquet", replace
local rc = _rc
file open `fh' using "`dir'/safe.parquet", read text
file read `fh' line
file close `fh'
local destination `"`line'"'
file open `fh' using "`dir'/safe.parquet.ctools-tmp", read text
file read `fh' line
file close `fh'
if `rc' == 459 & "`destination'" == "keep destination" & "`line'" == "keep sibling" test_pass "parquet export of invalid UTF-8 fails and keeps the destination and a sibling temp file"
else test_fail "parquet export of invalid UTF-8 fails and keeps the destination and a sibling temp file" "r(`rc')"
drop bad
set obs 1
gen double d = 1e12
format d %td
capture noisily cexport parquet using "`dir'/safe.parquet", replace
if _rc == 459 test_pass "parquet export refuses a %td date out of range with r(459)"
else test_fail "parquet export refuses a %td date out of range with r(459)" "r(`=_rc')"

* SAS transport refuses values it cannot represent.
format d %20.0g
replace d = 1e200
capture cexport sasxport5 using "`dir'/bad.xpt", replace
if _rc == 459 test_pass "XPORT5 export refuses 1e200 with r(459)"
else test_fail "XPORT5 export refuses 1e200 with r(459)" "r(`=_rc')"
drop d
set obs 1
gen str300 longtext = "a"*300
capture cexport sasxport5 using "`dir'/bad.xpt", replace
if _rc == 459 test_pass "XPORT5 export refuses a 300-byte string with r(459)"
else test_fail "XPORT5 export refuses a 300-byte string with r(459)" "r(`=_rc')"

* empty labels stay empty and hex-looking missing() stays text.
clear
set obs 2
gen byte x = _n
label define emptylabel 1 ""
label values x emptylabel
capture noisily {
    cexport excel using "`dir'/emptylabel.xlsx", replace firstrow(variables)
    import excel using "`dir'/emptylabel.xlsx", clear firstrow allstring
    assert x[1] == "" & x[2] == "2"
}
if _rc test_fail "excel export writes an empty value label as an empty cell" "r(`=_rc')"
else test_pass "excel export writes an empty value label as an empty cell"
clear
set obs 2
gen x = .
capture noisily {
    cexport excel using "`dir'/hex.xls", replace missing("0x1A")
    import excel using "`dir'/hex.xls", clear allstring
    assert A == "0x1A"
}
if _rc test_fail "xls export writes a hex-looking missing() as text" "r(`=_rc')"
else test_pass "xls export writes a hex-looking missing() as text"

* malformed DBCS lead before a record separator must not swallow it.
foreach enc in big5 shift_jis euc-kr {
    local lead = cond("`enc'"=="euc-kr", 161, 252)
    foreach ending in 10 13 44 9 34 {
        mata: cio_write_file(st_local("dir")+"/badbyte.csv", "a,b,c"+char(10)+"1,2,J"+char(strtoreal(st_local("lead")))+char(strtoreal(st_local("ending")))+"4,5,6"+char(10))
        import delimited using "`dir'/badbyte.csv", clear encoding(`enc')
        save `expected', replace
        capture noisily {
            cimport delimited using "`dir'/badbyte.csv", clear encoding(`enc')
            cf _all using `expected'
        }
        if _rc test_fail "`enc' malformed lead byte before char(`ending') matches import delimited" "r(`=_rc')"
        else test_pass "`enc' malformed lead byte before char(`ending') matches import delimited"
    }
}

* apostrophe and backtick delimiter bytes survive ado parsing.
foreach sep in 39 96 {
    mata: cio_write_file(st_local("dir")+"/quoted.csv", "a"+char(strtoreal(st_local("sep")))+"b"+char(10)+"1"+char(strtoreal(st_local("sep")))+"2"+char(10))
    mata: st_local("septext", char(strtoreal(st_local("sep"))))
    capture noisily {
        cimport delimited using "`dir'/quoted.csv", clear delimiters("`macval(septext)'")
        assert c(k)==2 & _N==1
        assert a==1 & b==2
    }
    if _rc test_fail "delimiter char(`sep') survives option parsing" "r(`=_rc')"
    else test_pass "delimiter char(`sep') survives option parsing"
}

* uppercase reserved names still get safe fallbacks.
file open `fh' using "`dir'/reserved.csv", write replace text
file write `fh' "if,int,str5" _n "1,2,3" _n
file close `fh'
import delimited using "`dir'/reserved.csv", clear case(upper) varnames(1)
unab native_names : _all
capture noisily {
    cimport delimited using "`dir'/reserved.csv", clear case(upper) varnames(1)
    unab candidate_names : _all
    assert "`native_names'" == "`candidate_names'"
    assert V1==1 & V2==2 & V3==3
}
if _rc test_fail "case(upper) reserved names get native's fallback names" "r(`=_rc')"
else test_pass "case(upper) reserved names get native's fallback names"

* A reserved word in another case is a valid name: native keeps "IF" under
* case(preserve) and case(upper), in both delimited and Excel files
foreach header in IF Byte STR5 if str5 {
    file open `fh' using "`dir'/reserved_case.csv", write replace text
    file write `fh' "`header',other" _n "1,2" _n
    file close `fh'
    clear
    set obs 1
    gen first = 1
    gen second = 2
    label variable first "`header'"
    label variable second "other"
    export excel using "`dir'/reserved_case.xlsx", firstrow(varlabels) replace
    foreach case in preserve lower upper {
        foreach kind in delimited excel {
            local file = cond("`kind'" == "excel", "reserved_case.xlsx", "reserved_case.csv")
            local opts = cond("`kind'" == "excel", "firstrow", "varnames(1)")
            capture import `kind' using "`dir'/`file'", clear `opts' case(`case')
            local native_rc = _rc
            local native_names
            if !_rc unab native_names : _all
            capture cimport `kind' using "`dir'/`file'", clear `opts' case(`case')
            local candidate_rc = _rc
            local candidate_names
            if !_rc unab candidate_names : _all
            if `native_rc' == `candidate_rc' & "`native_names'" == "`candidate_names'" test_pass "`kind' header `header' under case(`case') as native"
            else test_fail "`kind' header `header' under case(`case') as native" "rc `native_rc'/`candidate_rc': `native_names' / `candidate_names'"
        }
    }
}

* DECIMAL(p,p) needs a sign, leading zero, decimal point, and p digits.
capture noisily {
    cimport parquet using "`fixtures'/decimal.parquet", clear
    assert fraction[1] == "-0.99" & fraction[2] == "0.99" & fraction[3] == ""
}
if _rc test_fail "parquet DECIMAL(p,p) reads with sign, leading zero and p digits" "r(`=_rc')"
else test_pass "parquet DECIMAL(p,p) reads with sign, leading zero and p digits"

* an overlapping XLS shared/array formula edit fails atomically.
foreach kind in shared array {
    checksum "`fixtures'/`kind'.xls"
    local before = r(checksum)
    clear
    set obs 1
    gen x = 99
    capture cexport excel using "`fixtures'/`kind'.xls", sheetmodify cell(A2)
    local rc = _rc
    checksum "`fixtures'/`kind'.xls"
    if `rc' == 198 & r(checksum) == `before' test_pass "xls edit overlapping a `kind' formula fails and keeps the file"
    else test_fail "xls edit overlapping a `kind' formula fails and keeps the file" "r(`rc')"
}

* keep styles reached through a nonstandard relationship target.
import excel using "`fixtures'/custom_styles.xlsx", clear cellrange(B2:B5)
save `expected', replace
clear
set obs 1
gen x = 99
capture noisily {
    cexport excel using "`fixtures'/custom_styles.xlsx", sheetmodify cell(A2)
    import excel using "`fixtures'/custom_styles.xlsx", clear cellrange(B2:B5)
    cf _all using `expected'
}
if _rc test_fail "xlsx edit through a nonstandard styles target keeps the other cells" "r(`=_rc')"
else test_pass "xlsx edit through a nonstandard styles target keeps the other cells"

* interruption after scan releases the Windows mapping and preserves data.
clear
set obs 2
gen sentinel = _n
save `expected', replace
mata: cio_write_file(st_local("dir")+"/scan.csv", "x"+char(10)+"1"+char(10))
global CTOOLS_cimport_fault "scan"
capture cimport delimited using "`dir'/scan.csv", clear
local scan_rc = _rc
macro drop CTOOLS_cimport_fault
capture noisily {
    assert `scan_rc' == 1
    cf _all using `expected'
    mata: cio_write_file(st_local("dir")+"/scan.csv", "x"+char(10)+"2"+char(10))
    cimport delimited using "`dir'/scan.csv", clear
    assert x==2
}
if _rc test_fail "interrupted import after the scan keeps the data and releases the file" "r(`=_rc')"
else test_pass "interrupted import after the scan keeps the data and releases the file"

* a single whitespace field is one empty string observation.
mata: cio_write_file(st_local("dir")+"/space.csv", " ")
import delimited using "`dir'/space.csv", clear
save `expected', replace
capture noisily {
    cimport delimited using "`dir'/space.csv", clear
    cf _all using `expected'
}
if _rc test_fail "a single space field matches import delimited" "r(`=_rc')"
else test_pass "a single space field matches import delimited"

* Native ignores a space as a decimal/group separator; preserve the text.
foreach opt in groupseparator decimalseparator {
    mata: cio_write_file(st_local("dir")+"/space_numbers.csv", "x;y"+char(10)+"1 234;5"+char(10)+"2 345;6"+char(10))
    import delimited using "`dir'/space_numbers.csv", clear delimiters(";") `opt'(" ")
    save `expected', replace
    capture noisily {
        cimport delimited using "`dir'/space_numbers.csv", clear delimiters(";") `opt'(" ")
        cf _all using `expected'
    }
    if _rc test_fail "`opt'(space) matches import delimited" "r(`=_rc')"
    else test_pass "`opt'(space) matches import delimited"
}

* Display formats and terminal unmatched quotes must match native import.
mata: cio_write_file(st_local("dir")+"/formats.csv", "a,b,c"+char(10)+"123456,1234567890123,1.23456789"+char(10)+"123457,1234567890124,3.5"+char(10))
import delimited using "`dir'/formats.csv", clear
foreach v of varlist _all {
    local native_format_`v' : format `v'
}
save `expected', replace
capture noisily {
    cimport delimited using "`dir'/formats.csv", clear
    cf _all using `expected'
    foreach v of varlist _all {
        assert "`: format `v''" == "`native_format_`v''"
    }
}
if _rc test_fail "display formats of large integers and decimals match import delimited" "r(`=_rc')"
else test_pass "display formats of large integers and decimals match import delimited"
foreach prefix in 0 1 {
    mata: cio_write_file(st_local("dir")+"/quote.csv", (st_local("prefix")=="1" ? "a,b"+char(10)+"1,2"+char(10) : "") + char(34))
    import delimited using "`dir'/quote.csv", clear
    save `expected', replace
    capture noisily {
        cimport delimited using "`dir'/quote.csv", clear
        cf _all using `expected'
    }
    if _rc test_fail "a terminal unmatched quote (after rows `prefix') matches import delimited" "r(`=_rc')"
    else test_pass "a terminal unmatched quote (after rows `prefix') matches import delimited"
}

foreach encoding in UTF-32LE UTF-32BE {
    capture noisily {
        local source "`fixtures'/`encoding'.csv"
        local opts clear encoding(`encoding') delimiters(",") varnames(1) stringcols(_all)
        import delimited using "`source'", `opts'
        local enc "`r(encoding)'"
        save `expected', replace
        cimport delimited using "`source'", `opts'
        assert "`r(encoding)'" == "`enc'" & c(k)==2 & _N==2
        cf _all using `expected', all
        assert a[1]==uchar(65533) & b[1]=="bar" & a[2]=="baz?" & b[2]=="42"
    }
    if _rc test_fail "`encoding' malformed units and partial tail preserve delimiters" "r(`=_rc')"
    else test_pass "`encoding' malformed units and partial tail preserve delimiters"
}

* A malformed UTF-16 surrogate is rejected before it can merge records.
clear
set obs 2
gen sentinel = _n
save `expected', replace
capture cimport delimited using "`fixtures'/surrogate.csv", clear encoding(utf-16)
local rc = _rc
capture noisily {
    assert `rc' == 459
    cf _all using `expected'
}
if _rc test_fail "a malformed UTF-16 surrogate fails with r(459) and keeps the data" "r(`=_rc')"
else test_pass "a malformed UTF-16 surrogate fails with r(459) and keeps the data"

* Excel cellrange() cannot start above/left of the data area.
clear
set obs 2
gen x = _n
foreach ext in xls xlsx {
    cexport excel using "`dir'/offset.`ext'", replace cell(C3)
    save `expected', replace
    capture cimport excel using "`dir'/offset.`ext'", clear cellrange(A1:B2)
    local rc = _rc
    capture noisily {
        assert `rc' == 198
        cf _all using `expected'
    }
    if _rc test_fail "`ext' cellrange() above and left of the data fails and keeps the data" "r(`=_rc')"
    else test_pass "`ext' cellrange() above and left of the data fails and keeps the data"
}

* A failed Excel import must not create or overwrite Mata globals.
mata: __ctools_cio_sets = "user value"
clear
set obs 1
gen str8 invalid = "_cons"
cexport excel using "`dir'/bad_header.xlsx", replace
capture cimport excel using "`dir'/bad_header.xlsx", clear firstrow
local rc = _rc
capture noisily {
    assert `rc' == 198
    mata: assert(__ctools_cio_sets == "user value")
}
if _rc test_fail "a failed Excel import leaves Mata globals alone" "r(`=_rc')"
else test_pass "a failed Excel import leaves Mata globals alone"
mata: mata drop __ctools_cio_sets

* maxquotedrows reports its own error, without a normalization error.
mata: cio_write_file(st_local("dir")+"/too_many.csv", "x,y"+char(10)+"1,"+char(34)+"a"+char(10)+"b"+char(10)+"c"+char(34)+char(10))
log using "`dir'/quote_error.log", text replace name(audit_quote)
capture noisily cimport delimited using "`dir'/too_many.csv", clear bindquotes(strict) maxquotedrows(1)
local quote_rc = _rc
log close audit_quote
clear
set obs 1
gen strL diagnostic = fileread("`dir'/quote_error.log")
capture noisily {
    assert `quote_rc' != 0
    assert strpos(diagnostic,"maxquotedrows") > 0
    assert strpos(diagnostic,"could not normalize delimiters") == 0
}
if _rc test_fail "maxquotedrows() reports its own error only" "r(`=_rc')"
else test_pass "maxquotedrows() reports its own error only"

* the binary-strL refusal identifies the affected variable.
mata: cio_write_file(st_local("dir")+"/binary.dat", "a"+char(0)+"b")
clear
set obs 1
gen strL binary_payload = fileread("`dir'/binary.dat")
log using "`dir'/binary_error.log", text replace name(audit_binary)
capture noisily cexport excel using "`dir'/binary.xlsx", replace
local binary_rc = _rc
log close audit_binary
gen strL diagnostic = fileread("`dir'/binary_error.log")
capture noisily {
    assert `binary_rc' == 109
    assert strpos(diagnostic,"binary_payload") > 0
    capture confirm file "`dir'/binary.xlsx"
    assert _rc != 0
}
if _rc test_fail "excel export refuses a binary strL, names it and writes no file" "r(`=_rc')"
else test_pass "excel export refuses a binary strL, names it and writes no file"

macro drop audit_global
print_summary "encodings and I/O edge cases"
global CTOOLS_TEST_COMPLETE "checks"
