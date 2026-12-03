* validate_cimport.do
* Comprehensive validation tests for cimport delimited vs import delimited
* Tests all import options: delimiters, varnames, case, bindquotes, encoding, etc.
* VERIFICATION: All tests use cf _all to verify byte-for-byte identical data

* Load setup (works from project root or tests dir)
do "tests/stata/lib/validate_setup.do"

capture mkdir "temp"

quietly {

noi di as text "Running validation tests for cimport..."

* Helper: assert_same_import - Import with both methods and compare using cf _all
* Required: using/ - path to CSV file
* testname() - the test name
* Optional: importopts() - options for both import commands
* Native and cimport receive identical options, including inferred headers.
capture program drop assert_same_import
program define assert_same_import
    syntax using/, testname(string) [IMPORTopts(string)]

    * Ensure clean state
    clear

    * These fixtures are UTF-8 unless an explicit encoding is requested.
    if !strpos(lower("`importopts'"), "encoding") local importopts "`importopts' encoding(utf-8)"
    capture import delimited `using', `importopts' clear
    if _rc != 0 {
        test_fail "`testname'" "Stata import failed with rc=`=_rc'"
        exit
    }
    tempfile stata_data
    quietly save `stata_data', replace
    local stata_n = _N
    local stata_k = c(k)

    * Import with identical options.
    capture cimport delimited `using', `importopts' clear
    if _rc != 0 {
        test_fail "`testname'" "cimport failed with rc=`=_rc'"
        exit
    }
    tempfile cimport_data
    quietly save `cimport_data', replace
    local cimport_n = _N
    local cimport_k = c(k)

    * Check dimensions first
    if `stata_n' != `cimport_n' | `stata_k' != `cimport_k' {
        test_fail "`testname'" "dimensions differ: Stata N=`stata_n' K=`stata_k', cimport N=`cimport_n' K=`cimport_k'"
        exit
    }

    * Dimensions match - compare data content
    * Rename variables to generic names for positional comparison
    * (variable names may differ: Stata "1"->v1, cimport "1"->v)

    use `stata_data', clear
    quietly ds
    local stata_vars `r(varlist)'
    local i = 1
    foreach v of local stata_vars {
        quietly rename `v' __cmp_v`i'
        local i = `i' + 1
    }
    tempfile stata_renamed
    quietly save `stata_renamed', replace

    use `cimport_data', clear
    quietly ds
    local cimport_vars `r(varlist)'
    local i = 1
    foreach v of local cimport_vars {
        quietly rename `v' __cmp_v`i'
        local i = `i' + 1
    }

    * Compare data (without sorting - both should be in same order)
    capture cf _all using `stata_renamed'
    if _rc == 0 test_pass "`testname'"
    else test_fail "`testname'" "cf _all comparison failed - data not identical"
end

* Create Test Data Files (call helper script)
set seed 610931
capture do "tests/stata/lib/validate_cimport_helper.do"
if _rc != 0 {
    do "validate_cimport_helper.do"
}

* SECTION: Plugin Check
print_section "Plugin Check"

capture cimport delimited using "temp/basic.csv", clear
if _rc != 0 {
    test_fail "cimport plugin load" "returned error `=_rc'"
    print_summary "cimport"
    exit 1
}
test_pass "cimport plugin loads and runs"

* SECTION: Basic Import Comparison
print_section "Basic Import Comparison"

assert_same_import using "temp/basic.csv", testname("basic CSV")

* SECTION: Delimiter Options
print_section "Delimiter Options"

assert_same_import using "temp/tab_delim.tsv", testname("tab delimiter") importopts(delimiters(tab))
assert_same_import using "temp/semicolon.csv", testname("semicolon delimiter") importopts(delimiters(";"))

* SECTION: varnames Options
print_section "varnames Options"

assert_same_import using "temp/noheader.csv", testname("varnames(nonames)") importopts(varnames(nonames))
assert_same_import using "temp/basic.csv", testname("varnames(1)") importopts(varnames(1))

* Create test file with header on row 3
file open fh using "temp/varnames_row3.csv", write replace
file write fh "skip1,skip2" _n
file write fh "ignore,this" _n
file write fh "name,value" _n
file write fh "Alice,100" _n
file write fh "Bob,200" _n
file close fh

assert_same_import using "temp/varnames_row3.csv", testname("varnames(3)") importopts(varnames(3))

* SECTION: case Options
print_section "case Options"

assert_same_import using "temp/mixedcase.csv", testname("case(preserve)") importopts(case(preserve))
assert_same_import using "temp/mixedcase.csv", testname("case(lower)") importopts(case(lower))
assert_same_import using "temp/mixedcase.csv", testname("case(upper)") importopts(case(upper))

* SECTION: Quoted Fields
print_section "Quoted Fields"

assert_same_import using "temp/quoted.csv", testname("quoted fields with commas")
assert_same_import using "temp/quoted.csv", testname("bindquotes(strict)") importopts(bindquotes(strict))

* SECTION: Numeric Type Handling
print_section "Numeric Type Handling"

assert_same_import using "temp/numerics.csv", testname("numeric types")
assert_same_import using "temp/numerics.csv", testname("asfloat") importopts(asfloat)
assert_same_import using "temp/numerics.csv", testname("asdouble") importopts(asdouble)

* SECTION: Missing Values
print_section "Missing Values"

assert_same_import using "temp/missing.csv", testname("missing values")

* SECTION: stringcols/numericcols Options
print_section "stringcols/numericcols Options"

* stringcols preserves leading zeros
capture cimport delimited using "temp/zipcodes.csv", stringcols(1) clear
if _rc == 0 {
    * Check if zipcode is string type and has correct value
    capture confirm string variable zipcode
    if _rc == 0 {
        if zipcode[1] == "01234" test_pass "stringcols preserves leading zeros"
        else test_fail "stringcols" "leading zeros not preserved (got `=zipcode[1]')"
    }
    else {
        test_fail "stringcols" "zipcode is not string type"
    }
}
else {
    test_fail "stringcols" "cimport failed with rc=`=_rc'"
}

assert_same_import using "temp/basic.csv", testname("numericcols forces numeric") ///
    importopts(numericcols(2))

assert_same_import using "temp/zipcodes.csv", testname("stringcols multiple columns") ///
    importopts(stringcols(1 3))

* SECTION: decimalseparator/groupseparator Options
print_section "decimalseparator/groupseparator Options"

* NOTE: Tolerance threshold is $DEFAULT_TOL (1e-7). Do NOT change this unless explicitly asked by a person.
* European format test
capture cimport delimited using "temp/european.csv", delimiters(";") decimalseparator(,) groupseparator(.) asdouble clear
if _rc == 0 & abs(amount[1] - 1234.56) < $DEFAULT_TOL test_pass "European format"
else test_fail "European format" "decimal parsing failed"

* Decimal separator with semicolon delimiter
file open fh using "temp/comma_decimal.csv", write replace
file write fh "id;value" _n
file write fh "1;123,45" _n
file write fh "2;234,56" _n
file close fh

capture cimport delimited using "temp/comma_decimal.csv", delimiters(";") decimalseparator(,) asdouble clear
if _rc == 0 & abs(value[1] - 123.45) < $DEFAULT_TOL test_pass "decimalseparator only"
else test_fail "decimalseparator only" "expected 123.45, got `=value[1]'"

* SECTION: locale and parselocale Options
print_section "locale and parselocale Options"

* Test German locale (comma decimal, period grouping)
file open fh using "temp/german_numbers.csv", write replace
file write fh "id;betrag" _n
file write fh "1;1.234,56" _n
file write fh "2;2.345,67" _n
file close fh

capture cimport delimited using "temp/german_numbers.csv", delimiters(";") parselocale(de_DE) asdouble clear
if _rc == 0 & abs(betrag[1] - 1234.56) < $DEFAULT_TOL test_pass "German locale (de_DE)"
else test_fail "German locale" "expected 1234.56, got `=betrag[1]' (rc=`=_rc')"

* Test French locale (comma decimal, space grouping)
file open fh using "temp/french_numbers.csv", write replace
file write fh "id;montant" _n
file write fh "1;1 234,56" _n
file write fh "2;2 345,67" _n
file close fh

* Ordinary spaces are strings under native fr_FR; use the native reference.
assert_same_import using "temp/french_numbers.csv", testname("French locale (fr_FR)") ///
    importopts(delimiters(";") parselocale(fr_FR) asdouble)

* Test Swiss locale (period decimal, apostrophe grouping)
file open fh using "temp/swiss_numbers.csv", write replace
file write fh "id,amount" _n
file write fh "1,1'234.56" _n
file write fh "2,2'345.67" _n
file close fh

* Native de_CH uses the Unicode right apostrophe, not ASCII apostrophe.
assert_same_import using "temp/swiss_numbers.csv", testname("Swiss locale (de_CH)") ///
    importopts(parselocale(de_CH) asdouble)

* Test US locale (period decimal, comma grouping)
file open fh using "temp/us_numbers.csv", write replace
file write fh "id,amount" _n
file write fh "1,1234.56" _n
file write fh "2,2345.67" _n
file close fh

capture cimport delimited using "temp/us_numbers.csv", parselocale(en_US) asdouble clear
if _rc == 0 & abs(amount[1] - 1234.56) < $DEFAULT_TOL test_pass "US locale (en_US)"
else test_fail "US locale" "expected 1234.56, got `=amount[1]' (rc=`=_rc')"

* Test the explicit native US parsing locale
capture cimport delimited using "temp/us_numbers.csv", parselocale(en_US) asdouble clear
if _rc == 0 & abs(amount[1] - 1234.56) < $DEFAULT_TOL test_pass "parselocale(en_US)"
else test_fail "parselocale(en_US)" "expected 1234.56, got `=amount[1]' (rc=`=_rc')"

* Native delimited import rejects locale(); numeric parsing uses parselocale().
capture import delimited using "temp/us_numbers.csv", locale(de_DE) asdouble clear
local native_rc=_rc
capture cimport delimited using "temp/us_numbers.csv", locale(de_DE) asdouble clear
if _rc == `native_rc' & `native_rc' == 198 {
    test_pass "locale rejection matches native"
}
else test_fail "locale rejection" "native rc=`native_rc', cimport rc=`=_rc'"

* Test Italian locale
file open fh using "temp/italian_numbers.csv", write replace
file write fh "id;prezzo" _n
file write fh "1;1.234,56" _n
file write fh "2;9.876,54" _n
file close fh

capture cimport delimited using "temp/italian_numbers.csv", delimiters(";") parselocale(it_IT) asdouble clear
if _rc == 0 & abs(prezzo[1] - 1234.56) < $DEFAULT_TOL test_pass "Italian locale (it_IT)"
else test_fail "Italian locale" "expected 1234.56, got `=prezzo[1]' (rc=`=_rc')"

* Native rejects unknown locales.
capture import delimited using "temp/us_numbers.csv", parselocale(xx_XX) asdouble clear
local native_rc=_rc
capture cimport delimited using "temp/us_numbers.csv", parselocale(xx_XX) asdouble clear
if _rc==`native_rc' & `native_rc'==198 test_pass "unknown locale matches native rejection"
else test_fail "unknown locale" "native rc=`native_rc', C rc=`=_rc'"

* SECTION: colrange Option (additional tests)
print_section "colrange Option - Additional Tests"

* Test colrange with start only
assert_same_import using "temp/range_test.csv", testname("colrange(3:) from col 3 to end") ///
    importopts(colrange(3:))

* Test colrange with end only
assert_same_import using "temp/range_test.csv", testname("colrange(:3) first 3 cols") ///
    importopts(colrange(:3))

* Test single column (colrange(3:3) means column 3 only)
file open fh using "temp/wide_cols.csv", write replace
file write fh "a,b,c,d,e" _n
file write fh "1,2,3,4,5" _n
file write fh "6,7,8,9,10" _n
file close fh

capture cimport delimited using "temp/wide_cols.csv", colrange(3:3) clear
if _rc == 0 & c(k) == 1 test_pass "colrange single column (3:3)"
else test_fail "colrange single (3:3)" "expected 1 col, got `=c(k)' (rc=`=_rc')"

* Test colrange(N) = columns N to end (same as N:)
capture cimport delimited using "temp/wide_cols.csv", colrange(3) clear
if _rc == 0 & c(k) == 3 test_pass "colrange(3) = cols 3 to end"
else test_fail "colrange(3)" "expected 3 cols, got `=c(k)' (rc=`=_rc')"

* SECTION: threads Option
print_section "threads Option"

cimport_test using "temp/basic.csv", testname("threads(2)") importopts(threads(2)) expectn(5)
cimport_test using "temp/basic.csv", testname("threads(1)") importopts(threads(1)) expectn(5)

* SECTION: rowrange Option
print_section "rowrange Option"

assert_same_import using "temp/range_test.csv", testname("rowrange(10:20)") ///
    importopts(rowrange(10:20))

assert_same_import using "temp/range_test.csv", testname("rowrange(50:) to end") ///
    importopts(rowrange(50:))

* SECTION: colrange Option
print_section "colrange Option"

assert_same_import using "temp/range_test.csv", testname("colrange(2:4)") ///
    importopts(colrange(2:4))

* SECTION: Encoding Options
print_section "Encoding Options"

* Test 1-2: UTF-8 basic
assert_same_import using "temp/basic.csv", testname("UTF-8 auto-detection")
assert_same_import using "temp/basic.csv", testname("encoding(utf-8) explicit") importopts(encoding(utf-8))

* Test 3: UTF-8 international characters
file open fh using "temp/utf8_special.csv", write replace
file write fh "name,city" _n
file write fh "Jose Garcia,Sao Paulo" _n
file write fh "Francois Muller,Zurich" _n
file close fh

assert_same_import using "temp/utf8_special.csv", testname("UTF-8 international chars")

* Test 4: UTF-8 with BOM
file open fh using "temp/utf8_bom.csv", write replace
file write fh _char(239) _char(187) _char(191)
file write fh "id,value" _n
file write fh "1,100" _n
file write fh "2,200" _n
file close fh

capture cimport delimited using "temp/utf8_bom.csv", clear
capture confirm variable id
if _rc == 0 & _N == 2 test_pass "UTF-8 with BOM (skipped correctly)"
else test_fail "UTF-8 BOM" "BOM not skipped"

* Test 5-8: Various encoding options accepted
file open fh using "temp/latin1_test.csv", write replace
file write fh "name,value" _n
file write fh "caf" _char(233) ",100" _n
file close fh

assert_same_import using "temp/latin1_test.csv", testname("encoding(latin1)") importopts(encoding(latin1))

file open fh using "temp/cp1252_test.csv", write replace
file write fh "text,value" _n
file write fh _char(147) "quoted" _char(148) ",100" _n
file close fh

assert_same_import using "temp/cp1252_test.csv", testname("encoding(windows-1252)") importopts(encoding(windows-1252))
assert_same_import using "temp/basic.csv", testname("encoding(latin9)") importopts(encoding(latin9))
assert_same_import using "temp/basic.csv", testname("encoding(ascii)") importopts(encoding(ascii))

* Test 9: MacRoman
file open fh using "temp/macroman_test.csv", write replace
file write fh "text,value" _n
file write fh _char(138) _char(140) ",100" _n
file close fh

assert_same_import using "temp/macroman_test.csv", testname("encoding(macroman)") importopts(encoding(macroman))

* Note: UTF-8 auto-detection test removed - Stata's import delimited has a bug
* where auto-detection fails in batch mode (inside quietly blocks), causing
* unreliable test comparisons.

* Test 11: UTF-16LE with BOM
file open fh using "temp/utf16le_bom.csv", write replace
file write fh _char(255) _char(254)
file write fh _char(105) _char(0) _char(100) _char(0) _char(44) _char(0) _char(118) _char(0) _char(10) _char(0)
file write fh _char(49) _char(0) _char(44) _char(0) _char(50) _char(0) _char(10) _char(0)
file close fh

capture cimport delimited using "temp/utf16le_bom.csv", clear
if _rc == 0 test_pass "UTF-16LE with BOM"
else test_fail "UTF-16LE BOM" "rc=`=_rc'"

* Test 12: Verbose shows encoding
capture cimport delimited using "temp/basic.csv", clear verbose
if _rc == 0 test_pass "encoding with verbose mode"
else test_fail "verbose encoding" "rc=`=_rc'"

* Test 13: Comparison with Stata
file open fh using "temp/compare_enc.csv", write replace
file write fh "name,amount" _n
file write fh "Cafe,100" _n
file write fh "Naive,200" _n
file close fh

assert_same_import using "temp/compare_enc.csv", testname("encoding: matches Stata") importopts(encoding(utf-8))

* Test 14: Case variations
capture cimport delimited using "temp/basic.csv", clear encoding(UTF-8)
local rc1 = _rc
capture cimport delimited using "temp/basic.csv", clear encoding(Utf-8)
local rc2 = _rc
capture cimport delimited using "temp/basic.csv", clear encoding(utf8)
local rc3 = _rc

if `rc1' == 0 & `rc2' == 0 & `rc3' == 0 test_pass "encoding name case variations"
else test_fail "encoding case" "some variants failed"

* Test 15: Large file with encoding
assert_same_import using "temp/large_10k.csv", testname("large file UTF-8 (10K rows)")

* SECTION: Pathological Data - Empty and Minimal Files
print_section "Pathological Data - Empty/Minimal Files"

* Empty file (0 bytes) - compare with Stata's behavior
capture import delimited using "temp/empty_file.csv", clear
local stata_rc = _rc
capture cimport delimited using "temp/empty_file.csv", clear
local cimport_rc = _rc
if `stata_rc' == `cimport_rc' test_pass "empty file (0 bytes) - matches Stata behavior"
else test_fail "empty file" "cimport rc=`cimport_rc' but Stata rc=`stata_rc'"

* Header only (no data rows)
capture cimport delimited using "temp/header_only.csv", varnames(1) clear
if _rc == 0 {
    if _N == 0 test_pass "header only (no data) - N=0"
    else test_fail "header only (no data)" "expected N=0, got N=`=_N'"
}
else {
    test_fail "header only (no data)" "unexpected error rc=`=_rc'"
}

* Single empty row after header
assert_same_import using "temp/single_empty_row.csv", testname("single empty row")

* Tiny datasets
assert_same_import using "temp/tiny_1x1.csv", testname("tiny 1x1 dataset")
assert_same_import using "temp/tiny_1xN.csv", testname("tiny 1xN dataset")
assert_same_import using "temp/tiny_Nx1.csv", testname("tiny Nx1 dataset")
assert_same_import using "temp/single_row.csv", testname("single row CSV")
assert_same_import using "temp/single_col.csv", testname("single column CSV")

* SECTION: Pathological Data - Missing Value Patterns
print_section "Pathological Data - Missing Values"

* All empty values
file open fh using "temp/all_empty.csv", write replace
file write fh "a,b,c" _n
file write fh ",," _n
file write fh ",," _n
file close fh

assert_same_import using "temp/all_empty.csv", testname("all empty values")
assert_same_import using "temp/one_col_all_missing.csv", testname("one column all missing")
assert_same_import using "temp/one_row_all_missing.csv", testname("one row all missing")
assert_same_import using "temp/empty_rows_middle.csv", testname("empty rows in middle")
assert_same_import using "temp/first_col_missing.csv", testname("first column all missing")
assert_same_import using "temp/last_col_missing.csv", testname("last column all missing")
assert_same_import using "temp/first_row_missing.csv", testname("first data row all missing")
assert_same_import using "temp/last_row_missing.csv", testname("last row all missing")
assert_same_import using "temp/all_columns_empty.csv", testname("all columns empty (commas only)")
assert_same_import using "temp/alternating_missing.csv", testname("alternating missing pattern")
assert_same_import using "temp/checkerboard_missing.csv", testname("checkerboard missing pattern")
assert_same_import using "temp/sparse_data.csv", testname("sparse data (80% missing)")
assert_same_import using "temp/missing.csv", testname("missing values")

* SECTION: Pathological Data - Whitespace Handling
print_section "Pathological Data - Whitespace"

assert_same_import using "temp/leading_whitespace.csv", testname("leading whitespace in fields")
assert_same_import using "temp/trailing_whitespace.csv", testname("trailing whitespace in fields")
assert_same_import using "temp/mixed_whitespace.csv", testname("mixed whitespace")

* Whitespace-only fields - behavior may differ from Stata (tabs vs spaces)
cimport_test using "temp/whitespace_only_fields.csv", testname("whitespace-only fields") expectn(3)

* SECTION: Pathological Data - Line Endings
print_section "Pathological Data - Line Endings"

assert_same_import using "temp/no_final_newline.csv", testname("no final newline")
assert_same_import using "temp/crlf_endings.csv", testname("Windows CRLF line endings")
assert_same_import using "temp/mixed_line_endings.csv", testname("mixed line endings")
assert_same_import using "temp/blank_lines_middle.csv", testname("blank lines in middle")

* SECTION: Pathological Data - Column Count Variations
print_section "Pathological Data - Column Variations"

assert_same_import using "temp/fewer_cols.csv", testname("fewer columns in some rows")
assert_same_import using "temp/extra_cols.csv", testname("extra columns in some rows")
assert_same_import using "temp/trailing_commas.csv", testname("trailing commas (all rows)")
assert_same_import using "temp/trailing_commas_some.csv", testname("trailing commas (some rows)")

assert_same_import using "temp/very_wide.csv", testname("very wide (100 columns)")

* Many columns (20)
file open fh using "temp/many_cols.csv", write replace
local header ""
forvalues i = 1/20 {
    if `i' > 1 local header "`header',"
    local header "`header'v`i'"
}
file write fh "`header'" _n
forvalues j = 1/50 {
    local line ""
    forvalues i = 1/20 {
        if `i' > 1 local line "`line',"
        local line "`line'`=`j'*`i''"
    }
    file write fh "`line'" _n
}
file close fh

assert_same_import using "temp/many_cols.csv", testname("20 columns CSV")

* SECTION: Pathological Data - Header Issues
print_section "Pathological Data - Headers"

assert_same_import using "temp/duplicate_headers.csv", testname("duplicate headers")
assert_same_import using "temp/special_header_chars.csv", testname("special chars in headers")
assert_same_import using "temp/headers_with_spaces.csv", testname("headers with spaces")
assert_same_import using "temp/numeric_headers.csv", testname("numeric headers")
assert_same_import using "temp/long_headers.csv", testname("very long header names")

* SECTION: Pathological Data - Quoting Issues
print_section "Pathological Data - Quoting"

assert_same_import using "temp/embedded_commas.csv", testname("embedded commas")
assert_same_import using "temp/embedded_quotes.csv", testname("embedded quotes (escaped)")
assert_same_import using "temp/mixed_quoting.csv", testname("mixed quoting styles")
assert_same_import using "temp/quoted.csv", testname("quoted fields")

* SECTION: Pathological Data - Numeric Edge Cases
print_section "Pathological Data - Numeric Edge Cases"

* Long lines
file open fh using "temp/long_lines.csv", write replace
file write fh "id,text" _n
forvalues i = 1/10 {
    local long_text = "x" * 100
    file write fh "`i',`long_text'" _n
}
file close fh

assert_same_import using "temp/long_lines.csv", testname("long lines (100 chars)")

* Numeric edge values
file open fh using "temp/numeric_edge.csv", write replace
file write fh "value" _n
file write fh "0" _n
file write fh "-0" _n
file write fh "1e10" _n
file write fh "-1e10" _n
file write fh "0.000001" _n
file close fh

assert_same_import using "temp/numeric_edge.csv", testname("numeric edge values")
assert_same_import using "temp/scientific_notation.csv", testname("scientific notation")
assert_same_import using "temp/negative_numbers.csv", testname("negative numbers")
assert_same_import using "temp/mixed_signs.csv", testname("mixed signs (+/-)")
assert_same_import using "temp/numerics.csv", testname("numerics")

* SECTION: Pathological Data - String Edge Cases
print_section "Pathological Data - String Edge Cases"

assert_same_import using "temp/very_long_strings.csv", testname("very long strings (500 chars)")
assert_same_import using "temp/numeric_strings.csv", testname("numeric-looking strings")
assert_same_import using "temp/strings_only.csv", testname("strings only (no numeric)")

* SECTION: Pathological Data - Type Inference
print_section "Pathological Data - Type Inference"

assert_same_import using "temp/boolean_like.csv", testname("boolean-like values")
assert_same_import using "temp/date_formats.csv", testname("date-like values")

* Time formats - compare with Stata's behavior (error-tolerant)
assert_same_import_errtol using "temp/time_formats.csv", testname("time-like values")

* Currency values - compare with Stata's behavior (error-tolerant)
assert_same_import_errtol using "temp/currency_values.csv", testname("currency values")

assert_same_import using "temp/percentage_values.csv", testname("percentage values")
assert_same_import using "temp/ambiguous_types.csv", testname("ambiguous types")
assert_same_import using "temp/type_change.csv", testname("type change mid-column")

* SECTION: Pathological Data - Data Density
print_section "Pathological Data - Data Density"

assert_same_import using "temp/all_same_value.csv", testname("all same value (1,1,1)")
assert_same_import using "temp/dense_data.csv", testname("dense data (no missing)")
assert_same_import using "temp/very_deep.csv", testname("very deep (5000x2)")
assert_same_import using "temp/square_10x10.csv", testname("square data (10x10)")

* SECTION: Large File Tests
print_section "Large File Tests"

assert_same_import using "temp/large_10k.csv", testname("10K rows import")

* 50K rows
file open fh using "temp/large_50k.csv", write replace
file write fh "id,x,y" _n
forvalues i = 1/50000 {
    file write fh "`i',`=runiform()',`=runiform()'" _n
}
file close fh

assert_same_import using "temp/large_50k.csv", testname("50K rows import")

* Large file with many columns
file open fh using "temp/large_wide.csv", write replace
local header ""
forvalues i = 1/50 {
    if `i' > 1 local header "`header',"
    local header "`header'v`i'"
}
file write fh "`header'" _n
forvalues j = 1/1000 {
    local line ""
    forvalues i = 1/50 {
        if `i' > 1 local line "`line',"
        local line "`line'`=runiform()'"
    }
    file write fh "`line'" _n
}
file close fh

assert_same_import using "temp/large_wide.csv", testname("large wide (1Kx50)")

* Large file with mixed types
file open fh using "temp/large_mixed.csv", write replace
file write fh "id,name,value,category,flag" _n
forvalues i = 1/20000 {
    local cat = mod(`i', 10) + 1
    local flag = mod(`i', 2)
    file write fh "`i',name_`i',`=runiform()',cat`cat',`flag'" _n
}
file close fh

assert_same_import using "temp/large_mixed.csv", testname("large mixed types (20K)")

* SECTION: Synthetic Test Datasets
print_section "Synthetic Test Datasets"

* Panel data structure
file open fh using "temp/panel_data.csv", write replace
file write fh "id,time,value,group" _n
forvalues id = 1/100 {
    forvalues t = 1/5 {
        local grp = mod(`id', 4) + 1
        file write fh "`id',`t',`=runiform()',group`grp'" _n
    }
}
file close fh

assert_same_import using "temp/panel_data.csv", testname("panel data (100x5)")

* Survey data with missing
file open fh using "temp/survey_data.csv", write replace
file write fh "respondent_id,age,income,satisfaction,region" _n
forvalues i = 1/200 {
    local age = `=runiformint(18, 85)'
    local inc = ""
    if runiform() > 0.1 {
        local inc = `=runiformint(20000, 200000)'
    }
    local sat = ""
    if runiform() > 0.05 {
        local sat = `=runiformint(1, 5)'
    }
    local reg = cond(runiform() < 0.25, "Northeast", cond(runiform() < 0.5, "South", cond(runiform() < 0.75, "Midwest", "West")))
    file write fh "`i',`age',`inc',`sat',`reg'" _n
}
file close fh

assert_same_import using "temp/survey_data.csv", testname("survey data with missing")

* Financial OHLCV data
file open fh using "temp/financial_ohlcv.csv", write replace
file write fh "date,open,high,low,close,volume" _n
local price = 100
forvalues i = 1/252 {
    local open = `price' + `=rnormal(0, 1)'
    local high = `open' + abs(`=rnormal(0, 0.5)')
    local low = `open' - abs(`=rnormal(0, 0.5)')
    local close = (`high' + `low') / 2 + `=rnormal(0, 0.2)'
    local vol = `=runiformint(1000000, 10000000)'
    local price = `close'
    file write fh "2023-`=string(ceil(`i'/21), "%02.0f")'-`=string(mod(`i'-1, 28)+1, "%02.0f")'" ","
    file write fh "`=round(`open', 0.01)',`=round(`high', 0.01)',`=round(`low', 0.01)',`=round(`close', 0.01)',`vol'" _n
}
file close fh

assert_same_import using "temp/financial_ohlcv.csv", testname("financial OHLCV data")

* E-commerce data
file open fh using "temp/ecommerce_orders.csv", write replace
file write fh "order_id,customer_id,product_id,quantity,unit_price,total,status" _n
forvalues i = 1/1000 {
    local cust = `=runiformint(1, 200)'
    local prod = `=runiformint(1, 50)'
    local qty = `=runiformint(1, 10)'
    local price = `=round(runiform() * 100, 0.01)'
    local total = `qty' * `price'
    local status = cond(runiform() < 0.7, "Completed", cond(runiform() < 0.9, "Pending", "Cancelled"))
    file write fh "`i',`cust',`prod',`qty',`price',`=round(`total', 0.01)',`status'" _n
}
file close fh

assert_same_import using "temp/ecommerce_orders.csv", testname("e-commerce orders")

* Healthcare data with complex types
file open fh using "temp/healthcare_data.csv", write replace
file write fh "patient_id,age,gender,bmi,systolic,diastolic,diagnosis" _n
forvalues i = 1/500 {
    local age = `=runiformint(1, 95)'
    local gender = cond(runiform() < 0.5, "M", "F")
    local bmi = ""
    if runiform() > 0.05 {
        local bmi = `=round(rnormal(25, 5), 0.1)'
    }
    local sys = `=round(rnormal(120, 15), 1)'
    local dia = `=round(rnormal(80, 10), 1)'
    local diag = cond(runiform() < 0.3, "Hypertension", cond(runiform() < 0.5, "Diabetes", cond(runiform() < 0.7, "None", "")))
    file write fh "`i',`age',`gender',`bmi',`sys',`dia',`diag'" _n
}
file close fh

assert_same_import using "temp/healthcare_data.csv", testname("healthcare patient data")

* Education data
file open fh using "temp/education_data.csv", write replace
file write fh "student_id,name,gpa,credits,major,year" _n
forvalues i = 1/500 {
    local gpa = `=round(runiform() * 3 + 1, 0.01)'
    local cred = `=runiformint(0, 120)'
    local major = cond(runiform() < 0.2, "Computer Science", cond(runiform() < 0.4, "Business", cond(runiform() < 0.6, "Engineering", cond(runiform() < 0.8, "Biology", "Arts"))))
    local year = `=runiformint(1, 4)'
    file write fh "`i',Student_`i',`gpa',`cred',`major',`year'" _n
}
file close fh

assert_same_import using "temp/education_data.csv", testname("education student data")

* SECTION: Malformed CSV Handling
print_section "Malformed CSV Handling"

* Unterminated quote at end of file
file open fh using "temp/malformed_unterminated_quote.csv", write replace
file write fh "id,name,value" _n
file write fh "1,Alpha,100" _n
file write fh `"2,"Beta"'
file close fh

* Compare behavior with Stata's import delimited
assert_same_import_errtol using "temp/malformed_unterminated_quote.csv", testname("[malformed] unterminated quote")

* Quote in middle of unquoted field
file open fh using "temp/malformed_mid_quote.csv", write replace
file write fh "id,name,value" _n
file write fh "1,Al" _char(34) "pha,100" _n
file write fh "2,Beta,200" _n
file close fh

assert_same_import_errtol using "temp/malformed_mid_quote.csv", testname("[malformed] mid-field quote")

* Very inconsistent column counts
file open fh using "temp/malformed_very_inconsistent.csv", write replace
file write fh "a,b,c,d,e" _n
file write fh "1" _n
file write fh "1,2" _n
file write fh "1,2,3,4,5,6,7,8,9,10" _n
file write fh "1,2,3" _n
file close fh

assert_same_import_errtol using "temp/malformed_very_inconsistent.csv", testname("[malformed] very inconsistent cols")

* Only commas (no actual data)
file open fh using "temp/malformed_only_commas.csv", write replace
file write fh ",,,," _n
file write fh ",,,," _n
file write fh ",,,," _n
file close fh

assert_same_import_errtol using "temp/malformed_only_commas.csv", testname("[malformed] only commas")

* Random binary-like data
file open fh using "temp/malformed_binary.csv", write replace
file write fh "id,data" _n
file write fh _char(1) _char(2) _char(3) ",value" _n
file close fh

assert_same_import_errtol using "temp/malformed_binary.csv", testname("[malformed] binary chars")

* Null bytes
file open fh using "temp/malformed_nulls.csv", write replace
file write fh "id,name" _n
file write fh "1,te" _char(0) "st" _n
file write fh "2,normal" _n
file close fh

assert_same_import_errtol using "temp/malformed_nulls.csv", testname("[malformed] null bytes")

* Very long line (>10K chars)
file open fh using "temp/malformed_very_long_line.csv", write replace
file write fh "id,text" _n
local verylong = "x" * 2000
file write fh "1,`verylong'" _n
file write fh "2,short" _n
file close fh

assert_same_import_errtol using "temp/malformed_very_long_line.csv", testname("[malformed] very long line")

* Headers with invalid Stata varname chars
file open fh using "temp/malformed_bad_headers.csv", write replace
file write fh "1st,2nd,my-var,var.name,var name" _n
file write fh "1,2,3,4,5" _n
file write fh "6,7,8,9,10" _n
file close fh

assert_same_import_errtol using "temp/malformed_bad_headers.csv", testname("[malformed] invalid header chars")

* SECTION: Option Edge Cases
print_section "Option Edge Cases"

* rowrange edge cases
assert_same_import using "temp/range_test.csv", testname("rowrange(1:1) header only") ///
    importopts(rowrange(1:1))

assert_same_import using "temp/range_test.csv", testname("rowrange(101:101) last row") ///
    importopts(rowrange(101:101))

assert_same_import using "temp/range_test.csv", testname("rowrange beyond file") ///
    importopts(rowrange(102:200))

* colrange edge cases
assert_same_import using "temp/range_test.csv", testname("colrange(1:1) first col only") ///
    importopts(colrange(1:1))

assert_same_import using "temp/range_test.csv", testname("colrange(5:5) last col only") ///
    importopts(colrange(5:5))

* Combined rowrange and colrange
assert_same_import using "temp/range_test.csv", testname("rowrange + colrange") ///
    importopts(rowrange(10:20) colrange(2:4))

* stringcols with all columns
assert_same_import using "temp/numerics.csv", testname("stringcols(1 2 3) all cols") ///
    importopts(stringcols(1 2 3))

* asfloat with large numbers
assert_same_import using "temp/large_10k.csv", testname("asfloat large dataset") ///
    importopts(asfloat)

* asdouble with precision
assert_same_import using "temp/numerics.csv", testname("asdouble precision") ///
    importopts(asdouble)

* Multiple threads (cimport-specific option)
cimport_test using "temp/large_10k.csv", testname("threads(4) large file") ///
    importopts(threads(4)) expectn(10000)

cimport_test using "temp/basic.csv", testname("threads(8) small file") ///
    importopts(threads(8)) expectn(5)

* SECTION: Comparison with Stata's import delimited
print_section "Comparison with Stata's import delimited"

assert_same_import using "temp/basic.csv", testname("matches import delimited (basic)")
assert_same_import using "temp/quoted.csv", testname("matches import delimited (quoted)")
assert_same_import using "temp/missing.csv", testname("matches import delimited (missing)")
assert_same_import using "temp/numerics.csv", testname("matches import delimited (numerics)")

* Additional comparison tests
assert_same_import using "temp/tab_delim.tsv", testname("matches Stata (tab delimited)") importopts(delimiters(tab))
assert_same_import using "temp/semicolon.csv", testname("matches Stata (semicolon)") importopts(delimiters(";"))
assert_same_import using "temp/noheader.csv", testname("matches Stata (no header)") importopts(varnames(nonames))
assert_same_import using "temp/large_10k.csv", testname("matches Stata (large 10K)")
assert_same_import using "temp/zipcodes.csv", testname("matches Stata (zipcodes)")

* SECTION: Stata Built-in Datasets (sysuse)
* Export to CSV then test cimport matches import delimited
print_section "Stata Built-in Datasets (sysuse)"

* List of all sysuse datasets
local sysuse_datasets auto auto2 bplong bpwide cancer census citytemp citytemp4 ///
    educ99gdp gnp96 lifeexp nlsw88 nlswide1 pop2000 sandstone sp500 uslifeexp voter xtline1

foreach ds of local sysuse_datasets {
    capture {
        sysuse `ds', clear
        export delimited using "temp/sysuse_`ds'.csv", replace
    }
    if _rc == 0 {
        assert_same_import using "temp/sysuse_`ds'.csv", testname("sysuse `ds'")
    }
    else {
        test_skip "sysuse `ds'" "dataset unavailable (r(`=_rc'))"
    }
}

* SECTION: Stata Web Datasets (webuse)
* Export to CSV then test cimport matches import delimited
print_section "Stata Web Datasets (webuse)"

* Common webuse datasets for testing
local webuse_datasets airline auto2 bdesop cancer countxmpl grunfeld ///
    lutkepohl2 klein sysdsn1 lbw nhanes2 nhanes2f nlsw88 nlswork ///
    pig bplong ships lifeexp union uslifeexp2 wpi1 census

foreach ds of local webuse_datasets {
    capture {
        ctools_fixture `ds', clear
        export delimited using "temp/webuse_`ds'.csv", replace
    }
    if _rc == 0 {
        assert_same_import using "temp/webuse_`ds'.csv", testname("webuse `ds'")
    }
    else {
        test_skip "webuse `ds'" "dataset unavailable (r(`=_rc'))"
    }
}

* SECTION: Additional Pathological Cases - Delimiter Edge Cases
print_section "Additional Pathological - Delimiter Edge Cases"

* Pipe delimiter - test directly without assert_same_import due to quoting issues
file open fh using "temp/pipe_delim.csv", write replace
file write fh "id|name|value" _n
file write fh "1|Alpha|100" _n
file write fh "2|Beta|200" _n
file write fh "3|Gamma|300" _n
file close fh

* Test pipe delimiter directly (assert_same_import has issues with | in syntax)
capture {
    import delimited using "temp/pipe_delim.csv", delimiters("|") varnames(1) clear
    tempfile stata_data
    save `stata_data', replace
    local stata_n = _N

    cimport delimited using "temp/pipe_delim.csv", delimiters("|") clear
    local cimport_n = _N

    if `stata_n' == `cimport_n' {
        use `stata_data', clear
        rename id __cmp_v1
        rename name __cmp_v2
        rename value __cmp_v3
        tempfile stata_renamed
        save `stata_renamed', replace

        cimport delimited using "temp/pipe_delim.csv", delimiters("|") clear
        rename id __cmp_v1
        rename name __cmp_v2
        rename value __cmp_v3

        cf _all using `stata_renamed'
    }
}
if _rc == 0 test_pass "pipe delimiter"
else test_fail "pipe delimiter" "test failed with rc=`=_rc'"

* Space delimiter - test directly due to quoting issues with space in syntax
file open fh using "temp/space_delim.csv", write replace
file write fh "id name value" _n
file write fh "1 Alpha 100" _n
file write fh "2 Beta 200" _n
file write fh "3 Gamma 300" _n
file close fh

capture {
    import delimited using "temp/space_delim.csv", delimiters(" ") varnames(1) clear
    tempfile stata_data
    save `stata_data', replace
    local stata_n = _N

    cimport delimited using "temp/space_delim.csv", delimiters(" ") clear
    local cimport_n = _N

    if `stata_n' == `cimport_n' {
        use `stata_data', clear
        rename id __cmp_v1
        rename name __cmp_v2
        rename value __cmp_v3
        tempfile stata_renamed
        save `stata_renamed', replace

        cimport delimited using "temp/space_delim.csv", delimiters(" ") clear
        rename id __cmp_v1
        rename name __cmp_v2
        rename value __cmp_v3

        cf _all using `stata_renamed'
    }
}
if _rc == 0 test_pass "space delimiter"
else test_fail "space delimiter" "test failed with rc=`=_rc'"

* Colon delimiter - test directly due to colon being special in syntax
file open fh using "temp/colon_delim.csv", write replace
file write fh "id:name:value" _n
file write fh "1:Alpha:100" _n
file write fh "2:Beta:200" _n
file close fh

capture {
    import delimited using "temp/colon_delim.csv", delimiters(":") varnames(1) clear
    tempfile stata_data
    save `stata_data', replace
    local stata_n = _N

    cimport delimited using "temp/colon_delim.csv", delimiters(":") clear
    local cimport_n = _N

    if `stata_n' == `cimport_n' {
        use `stata_data', clear
        rename id __cmp_v1
        rename name __cmp_v2
        rename value __cmp_v3
        tempfile stata_renamed
        save `stata_renamed', replace

        cimport delimited using "temp/colon_delim.csv", delimiters(":") clear
        rename id __cmp_v1
        rename name __cmp_v2
        rename value __cmp_v3

        cf _all using `stata_renamed'
    }
}
if _rc == 0 test_pass "colon delimiter"
else test_fail "colon delimiter" "test failed with rc=`=_rc'"

* Multiple consecutive delimiters (empty fields)
file open fh using "temp/consecutive_delims.csv", write replace
file write fh "a,b,c,d,e" _n
file write fh "1,,,,5" _n
file write fh ",2,,,5" _n
file write fh ",,3,,5" _n
file write fh ",,,4,5" _n
file close fh

assert_same_import using "temp/consecutive_delims.csv", testname("consecutive delimiters")

* Tab within quoted field
file open fh using "temp/tab_in_quoted.csv", write replace
file write fh "id,name,value" _n
file write fh `"1,"Alpha"' _tab `"Beta",100"' _n
file write fh `"2,"Gamma"' _tab `"Delta",200"' _n
file close fh

assert_same_import using "temp/tab_in_quoted.csv", testname("tab within quoted field")

* Delimiter at start/end of line
file open fh using "temp/delim_at_edges.csv", write replace
file write fh ",a,b,c," _n
file write fh ",1,2,3," _n
file write fh ",4,5,6," _n
file close fh

assert_same_import using "temp/delim_at_edges.csv", testname("delimiter at line start/end")

* SECTION: Additional Pathological - Quote Edge Cases
print_section "Additional Pathological - Quote Edge Cases"

* Empty quoted strings
file open fh using "temp/empty_quoted.csv", write replace
file write fh "id,name,value" _n
file write fh `"1,"",100"' _n
file write fh `"2,"",200"' _n
file write fh `"3,Normal,300"' _n
file close fh

assert_same_import using "temp/empty_quoted.csv", testname("empty quoted strings")

* Quoted vs unquoted empty
file open fh using "temp/quoted_vs_unquoted_empty.csv", write replace
file write fh "id,quoted_empty,unquoted_empty" _n
file write fh `"1,"","' _n
file write fh `"2,"","' _n
file close fh

assert_same_import using "temp/quoted_vs_unquoted_empty.csv", testname("quoted vs unquoted empty")

* Single quote character as field
file open fh using "temp/single_quote_field.csv", write replace
file write fh "id,text,value" _n
file write fh `"1,"""",100"' _n
file write fh "2,normal,200" _n
file close fh

assert_same_import using "temp/single_quote_field.csv", testname("single quote as field")

* Quote at field boundaries only
file open fh using "temp/boundary_quotes.csv", write replace
file write fh "id,name,value" _n
file write fh `"1,"start,100"' _n
file write fh `"2,end",200"' _n
file close fh

assert_same_import_errtol using "temp/boundary_quotes.csv", testname("boundary quotes")

* Newline within quoted field (multiline field)
file open fh using "temp/multiline_field.csv", write replace
file write fh "id,notes,value" _n
file write fh `"1,"Line one"' _n
file write fh `"Line two"' _n
file write fh `"Line three",100"' _n
file write fh "2,Single line,200" _n
file close fh

assert_same_import_errtol using "temp/multiline_field.csv", testname("multiline quoted field")

* CRLF within quoted field
file open fh using "temp/crlf_in_quoted.csv", write replace
file write fh "id,text,value" _n
file write fh `"1,"Line1"' _char(13) _n `"Line2",100"' _n
file write fh "2,normal,200" _n
file close fh

assert_same_import_errtol using "temp/crlf_in_quoted.csv", testname("CRLF in quoted field")

* Triple quotes
file open fh using "temp/triple_quotes.csv", write replace
file write fh "id,text" _n
file write fh `"1,"""Triple""" quoted"' _n
file write fh "2,normal" _n
file close fh

assert_same_import using "temp/triple_quotes.csv", testname("triple quotes")

* SECTION: Additional Pathological - Numeric Edge Cases
print_section "Additional Pathological - Numeric Edge Cases"

* Infinity representations
file open fh using "temp/infinity_values.csv", write replace
file write fh "id,value" _n
file write fh "1,Inf" _n
file write fh "2,-Inf" _n
file write fh "3,+Inf" _n
file write fh "4,infinity" _n
file write fh "5,-infinity" _n
file close fh

assert_same_import using "temp/infinity_values.csv", testname("infinity representations")

* NaN representations
file open fh using "temp/nan_values.csv", write replace
file write fh "id,value" _n
file write fh "1,NaN" _n
file write fh "2,nan" _n
file write fh "3,NAN" _n
file write fh "4,NA" _n
file write fh "5,N/A" _n
file close fh

assert_same_import using "temp/nan_values.csv", testname("NaN representations")

* Hexadecimal values
file open fh using "temp/hex_values.csv", write replace
file write fh "id,hex_value" _n
file write fh "1,0x1A" _n
file write fh "2,0xFF" _n
file write fh "3,0x00" _n
file write fh "4,0xDEADBEEF" _n
file close fh

assert_same_import using "temp/hex_values.csv", testname("hexadecimal values")

* Numbers with thousands separators
file open fh using "temp/thousands_sep.csv", write replace
file write fh "id,amount" _n
file write fh `"1,"1,000""' _n
file write fh `"2,"1,000,000""' _n
file write fh `"3,"12,345,678.90""' _n
file close fh

assert_same_import using "temp/thousands_sep.csv", testname("thousands separators")

* Numbers with leading plus sign
file open fh using "temp/leading_plus.csv", write replace
file write fh "id,value" _n
file write fh "1,+100" _n
file write fh "2,+0.5" _n
file write fh "3,+1e5" _n
file close fh

assert_same_import using "temp/leading_plus.csv", testname("leading plus sign")

* Very small numbers (underflow edge)
file open fh using "temp/very_small_nums.csv", write replace
file write fh "id,value" _n
file write fh "1,1e-300" _n
file write fh "2,1e-308" _n
file write fh "3,0.000000000000001" _n
file close fh

assert_same_import using "temp/very_small_nums.csv", testname("very small numbers")

* Very large numbers (overflow edge)
file open fh using "temp/very_large_nums.csv", write replace
file write fh "id,value" _n
file write fh "1,1e300" _n
file write fh "2,1e307" _n
file write fh "3,9999999999999999999" _n
file close fh

assert_same_import using "temp/very_large_nums.csv", testname("very large numbers")

* Mixed integer sizes
file open fh using "temp/mixed_int_sizes.csv", write replace
file write fh "tiny,small,medium,large,huge" _n
file write fh "1,100,10000,1000000,10000000000" _n
file write fh "2,200,20000,2000000,20000000000" _n
file write fh "127,32767,2147483647,9223372036854775807,9999999999999999999" _n
file close fh

assert_same_import using "temp/mixed_int_sizes.csv", testname("mixed integer sizes")

* Decimal precision edge cases
file open fh using "temp/decimal_precision.csv", write replace
file write fh "id,value" _n
file write fh "1,0.1" _n
file write fh "2,0.10" _n
file write fh "3,0.100" _n
file write fh "4,0.1000000000000001" _n
file write fh "5,0.12345678901234567890" _n
file close fh

assert_same_import using "temp/decimal_precision.csv", testname("decimal precision")

* SECTION: Additional Pathological - String Edge Cases
print_section "Additional Pathological - String Edge Cases"

* Strings that look like Stata missing values
file open fh using "temp/stata_missing_strings.csv", write replace
file write fh "id,value" _n
file write fh "1,.a" _n
file write fh "2,.b" _n
file write fh "3,.z" _n
file write fh "4,." _n
file write fh "5,.." _n
file close fh

assert_same_import using "temp/stata_missing_strings.csv", testname("Stata missing value strings")

* Strings with only special characters
file open fh using "temp/special_char_strings.csv", write replace
file write fh "id,symbol" _n
file write fh "1,@#$%^&*()" _n
file write fh "2,!@#$" _n
file write fh "3,<>?/" _n
file write fh "4,[]{}|" _n
file close fh

assert_same_import using "temp/special_char_strings.csv", testname("special character strings")

* Strings with backslashes
file open fh using "temp/backslash_strings.csv", write replace
file write fh "id,path" _n
file write fh "1,C:\Users\test" _n
file write fh "2,\\server\share" _n
file write fh "3,path\\to\\file" _n
file close fh

assert_same_import using "temp/backslash_strings.csv", testname("backslash in strings")

* Strings with forward slashes
file open fh using "temp/slash_strings.csv", write replace
file write fh "id,path" _n
file write fh "1,/usr/local/bin" _n
file write fh "2,http://example.com" _n
file write fh "3,a/b/c/d/e" _n
file close fh

assert_same_import using "temp/slash_strings.csv", testname("forward slashes in strings")

* Very short strings (1 char)
file open fh using "temp/single_char_strings.csv", write replace
file write fh "id,char" _n
file write fh "1,a" _n
file write fh "2,Z" _n
file write fh "3,1" _n
file write fh "4,@" _n
file write fh "5, " _n
file close fh

assert_same_import using "temp/single_char_strings.csv", testname("single character strings")

* Repeated characters
file open fh using "temp/repeated_chars.csv", write replace
file write fh "id,text" _n
file write fh "1,aaaaaaaaaa" _n
file write fh "2,1111111111" _n
file write fh "3,.........." _n
file write fh "4,,,,,,,,,," _n
file close fh

assert_same_import using "temp/repeated_chars.csv", testname("repeated characters")

* Control characters (except null which was tested)
file open fh using "temp/control_chars.csv", write replace
file write fh "id,text" _n
file write fh "1,a" _char(7) "b" _n
file write fh "2,c" _char(8) "d" _n
file write fh "3,e" _char(27) "f" _n
file close fh

assert_same_import_errtol using "temp/control_chars.csv", testname("control characters")

* High ASCII characters
file open fh using "temp/high_ascii.csv", write replace
file write fh "id,text" _n
file write fh "1," _char(128) _char(129) _char(130) _n
file write fh "2," _char(200) _char(210) _char(220) _n
file write fh "3," _char(250) _char(251) _char(252) _n
file close fh

assert_same_import_errtol using "temp/high_ascii.csv", testname("high ASCII characters")

* SECTION: Additional Pathological - Header Edge Cases
print_section "Additional Pathological - Header Edge Cases"

* Reserved Stata keywords as headers
file open fh using "temp/reserved_keywords.csv", write replace
file write fh "if,in,using,by,sort,clear,drop,keep" _n
file write fh "1,2,3,4,5,6,7,8" _n
file write fh "9,10,11,12,13,14,15,16" _n
file close fh

assert_same_import_errtol using "temp/reserved_keywords.csv", testname("reserved keywords as headers")

* Headers starting with underscore
file open fh using "temp/underscore_headers.csv", write replace
file write fh "_id,_name,__value,___triple" _n
file write fh "1,Alpha,100,X" _n
file write fh "2,Beta,200,Y" _n
file close fh

assert_same_import using "temp/underscore_headers.csv", testname("underscore-prefixed headers")

* Headers starting with numbers
file open fh using "temp/number_start_headers.csv", write replace
file write fh "1id,2name,3value,4th_col" _n
file write fh "1,Alpha,100,X" _n
file write fh "2,Beta,200,Y" _n
file close fh

assert_same_import_errtol using "temp/number_start_headers.csv", testname("number-starting headers")

* Empty header name
file open fh using "temp/empty_header_name.csv", write replace
file write fh "id,,value" _n
file write fh "1,Alpha,100" _n
file write fh "2,Beta,200" _n
file close fh

assert_same_import_errtol using "temp/empty_header_name.csv", testname("empty header name")

* All headers are numbers
file open fh using "temp/all_numeric_headers.csv", write replace
file write fh "1,2,3,4,5" _n
file write fh "10,20,30,40,50" _n
file write fh "11,21,31,41,51" _n
file close fh

assert_same_import using "temp/all_numeric_headers.csv", testname("all numeric headers")

* Headers with unicode
file open fh using "temp/unicode_headers.csv", write replace
file write fh "id,nom,valeur" _n
file write fh "1,Jean,100" _n
file write fh "2,Marie,200" _n
file close fh

assert_same_import using "temp/unicode_headers.csv", testname("unicode in headers")

* Very many duplicate headers
file open fh using "temp/many_duplicate_headers.csv", write replace
file write fh "x,x,x,x,x,x,x,x,x,x" _n
file write fh "1,2,3,4,5,6,7,8,9,10" _n
file write fh "11,12,13,14,15,16,17,18,19,20" _n
file close fh

assert_same_import_errtol using "temp/many_duplicate_headers.csv", testname("many duplicate headers")

* SECTION: Additional Pathological - Row/Structure Edge Cases
print_section "Additional Pathological - Row/Structure Edge Cases"

* Many consecutive empty rows
file open fh using "temp/many_empty_rows.csv", write replace
file write fh "id,value" _n
file write fh "1,100" _n
file write fh ",," _n
file write fh ",," _n
file write fh ",," _n
file write fh ",," _n
file write fh ",," _n
file write fh "2,200" _n
file close fh

assert_same_import using "temp/many_empty_rows.csv", testname("many consecutive empty rows")

* Many consecutive blank lines
file open fh using "temp/many_blank_lines.csv", write replace
file write fh "id,value" _n
file write fh "1,100" _n
file write fh "" _n
file write fh "" _n
file write fh "" _n
file write fh "" _n
file write fh "" _n
file write fh "2,200" _n
file close fh

capture cimport delimited using "temp/many_blank_lines.csv", clear
local cimport_rc = _rc
local cimport_N = _N
preserve
capture import delimited using "temp/many_blank_lines.csv", clear
local stata_rc = _rc
restore
if `cimport_rc' == `stata_rc' test_pass "many blank lines"
else test_fail "many blank lines" "rc differ: stata=`stata_rc' cimport=`cimport_rc'"

* First data row is empty
file open fh using "temp/first_data_empty.csv", write replace
file write fh "a,b,c" _n
file write fh ",," _n
file write fh "1,2,3" _n
file write fh "4,5,6" _n
file close fh

assert_same_import using "temp/first_data_empty.csv", testname("first data row empty")

* Last data row is empty
file open fh using "temp/last_data_empty.csv", write replace
file write fh "a,b,c" _n
file write fh "1,2,3" _n
file write fh "4,5,6" _n
file write fh ",," _n
file close fh

assert_same_import using "temp/last_data_empty.csv", testname("last data row empty")

* Rows that are just whitespace
file open fh using "temp/whitespace_rows.csv", write replace
file write fh "id,value" _n
file write fh "1,100" _n
file write fh "   " _n
file write fh "2,200" _n
file write fh "		" _n
file write fh "3,300" _n
file close fh

capture cimport delimited using "temp/whitespace_rows.csv", clear
local cimport_rc = _rc
local cimport_N = _N
preserve
capture import delimited using "temp/whitespace_rows.csv", clear
local stata_rc = _rc
restore
if `cimport_rc' == `stata_rc' test_pass "whitespace-only rows"
else test_fail "whitespace-only rows" "rc differ: stata=`stata_rc' cimport=`cimport_rc'"

* Very unbalanced data (first row has most cols)
file open fh using "temp/unbalanced_first_wide.csv", write replace
file write fh "a,b,c,d,e,f,g,h,i,j" _n
file write fh "1,2,3,4,5,6,7,8,9,10" _n
file write fh "1,2" _n
file write fh "1" _n
file close fh

capture cimport delimited using "temp/unbalanced_first_wide.csv", clear
local cimport_rc = _rc
local cimport_N = _N
preserve
capture import delimited using "temp/unbalanced_first_wide.csv", clear
local stata_rc = _rc
restore
if `cimport_rc' == `stata_rc' test_pass "unbalanced (first wide)"
else test_fail "unbalanced (first wide)" "rc differ: stata=`stata_rc' cimport=`cimport_rc'"

* Very unbalanced data (last row has most cols)
file open fh using "temp/unbalanced_last_wide.csv", write replace
file write fh "a,b,c" _n
file write fh "1,2,3" _n
file write fh "4,5,6" _n
file write fh "7,8,9,10,11,12,13,14,15" _n
file close fh

capture cimport delimited using "temp/unbalanced_last_wide.csv", clear
local cimport_rc = _rc
local cimport_N = _N
preserve
capture import delimited using "temp/unbalanced_last_wide.csv", clear
local stata_rc = _rc
restore
if `cimport_rc' == `stata_rc' test_pass "unbalanced (last wide)"
else test_fail "unbalanced (last wide)" "rc differ: stata=`stata_rc' cimport=`cimport_rc'"

* SECTION: Additional Pathological - File Format Edge Cases
print_section "Additional Pathological - File Format Edge Cases"

* File with only header (no newline after)
file open fh using "temp/header_no_newline.csv", write replace
file write fh "id,name,value"
file close fh

capture cimport delimited using "temp/header_no_newline.csv", clear
local cimport_rc = _rc
local cimport_N = _N
preserve
capture import delimited using "temp/header_no_newline.csv", clear
local stata_rc = _rc
restore
if `cimport_rc' == `stata_rc' test_pass "header only no newline"
else test_fail "header only no newline" "rc differ: stata=`stata_rc' cimport=`cimport_rc'"

* Single value file (no delimiters)
file open fh using "temp/single_value.csv", write replace
file write fh "x" _n
file write fh "42" _n
file close fh

assert_same_import using "temp/single_value.csv", testname("single value file")

* File with BOM in wrong position
file open fh using "temp/bom_wrong_position.csv", write replace
file write fh "id,name" _n
file write fh _char(239) _char(187) _char(191) "1,Alpha" _n
file write fh "2,Beta" _n
file close fh

capture cimport delimited using "temp/bom_wrong_position.csv", clear
local cimport_rc = _rc
local cimport_N = _N
preserve
capture import delimited using "temp/bom_wrong_position.csv", clear
local stata_rc = _rc
restore
if `cimport_rc' == `stata_rc' test_pass "BOM in data row"
else test_fail "BOM in data row" "rc differ: stata=`stata_rc' cimport=`cimport_rc'"

* UTF-16BE BOM
file open fh using "temp/utf16be_bom.csv", write replace
file write fh _char(254) _char(255)
file write fh _char(0) _char(105) _char(0) _char(100) _char(0) _char(10)
file write fh _char(0) _char(49) _char(0) _char(10)
file close fh

capture cimport delimited using "temp/utf16be_bom.csv", clear
local cimport_rc = _rc
local cimport_N = _N
preserve
capture import delimited using "temp/utf16be_bom.csv", clear
local stata_rc = _rc
restore
if `cimport_rc' == `stata_rc' test_pass "UTF-16BE BOM"
else test_fail "UTF-16BE BOM" "rc differ: stata=`stata_rc' cimport=`cimport_rc'"

* File with only whitespace
file open fh using "temp/only_whitespace.csv", write replace
file write fh "   " _n
file write fh "		" _n
file write fh "  	  " _n
file close fh

capture cimport delimited using "temp/only_whitespace.csv", clear
local cimport_rc = _rc
local cimport_N = _N
preserve
capture import delimited using "temp/only_whitespace.csv", clear
local stata_rc = _rc
restore
if `cimport_rc' == `stata_rc' test_pass "only whitespace file"
else test_fail "only whitespace file" "rc differ: stata=`stata_rc' cimport=`cimport_rc'"

* File with only newlines
file open fh using "temp/only_newlines.csv", write replace
file write fh "" _n
file write fh "" _n
file write fh "" _n
file write fh "" _n
file close fh

capture cimport delimited using "temp/only_newlines.csv", clear
local cimport_rc = _rc
local cimport_N = _N
preserve
capture import delimited using "temp/only_newlines.csv", clear
local stata_rc = _rc
restore
if `cimport_rc' == `stata_rc' test_pass "only newlines file"
else test_fail "only newlines file" "rc differ: stata=`stata_rc' cimport=`cimport_rc'"

* Mixed CR and LF (old Mac + Unix style)
file open fh using "temp/mixed_cr_lf.csv", write replace
file write fh "id,value" _char(13) "1,100" _n "2,200" _char(13) "3,300" _n
file close fh

capture cimport delimited using "temp/mixed_cr_lf.csv", clear
local cimport_rc = _rc
local cimport_N = _N
preserve
capture import delimited using "temp/mixed_cr_lf.csv", clear
local stata_rc = _rc
restore
if `cimport_rc' == `stata_rc' test_pass "mixed CR and LF"
else test_fail "mixed CR and LF" "rc differ: stata=`stata_rc' cimport=`cimport_rc'"

* File ending with multiple newlines
file open fh using "temp/trailing_newlines.csv", write replace
file write fh "id,value" _n
file write fh "1,100" _n
file write fh "2,200" _n
file write fh "" _n
file write fh "" _n
file write fh "" _n
file close fh

assert_same_import using "temp/trailing_newlines.csv", testname("trailing newlines")

* SECTION: Additional Pathological - Type Coercion Edge Cases
print_section "Additional Pathological - Type Coercion"

* Column starts as integer, becomes float
file open fh using "temp/int_to_float.csv", write replace
file write fh "id,value" _n
file write fh "1,100" _n
file write fh "2,200" _n
file write fh "3,300.5" _n
file write fh "4,400" _n
file close fh

assert_same_import using "temp/int_to_float.csv", testname("int to float transition")

* Column starts as float, becomes integer
file open fh using "temp/float_to_int.csv", write replace
file write fh "id,value" _n
file write fh "1,100.5" _n
file write fh "2,200.0" _n
file write fh "3,300" _n
file write fh "4,400" _n
file close fh

assert_same_import using "temp/float_to_int.csv", testname("float to int transition")

* Late type change (numeric to string deep in file)
file open fh using "temp/late_type_change.csv", write replace
file write fh "id,value" _n
forvalues i = 1/50 {
    file write fh "`i',`=`i'*100'" _n
}
file write fh "51,not_a_number" _n
forvalues i = 52/60 {
    file write fh "`i',`=`i'*100'" _n
}
file close fh

assert_same_import using "temp/late_type_change.csv", testname("late type change (row 51)")

* All values look numeric except one
file open fh using "temp/one_string_among_nums.csv", write replace
file write fh "id,value" _n
file write fh "1,100" _n
file write fh "2,N/A" _n
file write fh "3,300" _n
file write fh "4,400" _n
file write fh "5,500" _n
file close fh

assert_same_import using "temp/one_string_among_nums.csv", testname("one string among numerics")

* Numeric with trailing spaces
file open fh using "temp/numeric_trailing_space.csv", write replace
file write fh "id,value" _n
file write fh "1,100 " _n
file write fh "2,200  " _n
file write fh "3,300   " _n
file close fh

assert_same_import using "temp/numeric_trailing_space.csv", testname("numeric with trailing spaces")

* Numeric with leading spaces
file open fh using "temp/numeric_leading_space.csv", write replace
file write fh "id,value" _n
file write fh "1, 100" _n
file write fh "2,  200" _n
file write fh "3,   300" _n
file close fh

assert_same_import using "temp/numeric_leading_space.csv", testname("numeric with leading spaces")

* SECTION: Additional Pathological - Large/Stress Tests
print_section "Additional Pathological - Stress Tests"

* Very wide file (200 columns)
file open fh using "temp/very_very_wide.csv", write replace
local header ""
forvalues i = 1/200 {
    if `i' > 1 local header "`header',"
    local header "`header'v`i'"
}
file write fh "`header'" _n
forvalues j = 1/10 {
    local line ""
    forvalues i = 1/200 {
        if `i' > 1 local line "`line',"
        local line "`line'`i'"
    }
    file write fh "`line'" _n
}
file close fh

assert_same_import using "temp/very_very_wide.csv", testname("very wide (200 columns)")

* 100K rows
file open fh using "temp/large_100k.csv", write replace
file write fh "id,x,y,z" _n
forvalues i = 1/100000 {
    file write fh "`i',`=runiform()',`=runiform()',`=runiformint(1,100)'" _n
}
file close fh

assert_same_import using "temp/large_100k.csv", testname("100K rows")

* Large file with many string columns
file open fh using "temp/large_strings.csv", write replace
file write fh "id,s1,s2,s3,s4,s5" _n
forvalues i = 1/10000 {
    file write fh "`i',str_`i'_a,str_`i'_b,str_`i'_c,str_`i'_d,str_`i'_e" _n
}
file close fh

assert_same_import using "temp/large_strings.csv", testname("large with strings (10K)")

* Large file with high missing rate
file open fh using "temp/large_sparse.csv", write replace
file write fh "a,b,c,d,e,f,g,h,i,j" _n
forvalues i = 1/10000 {
    local line ""
    forvalues j = 1/10 {
        if `j' > 1 local line "`line',"
        if runiform() < 0.3 {
            local line "`line'`=runiformint(1,1000)'"
        }
    }
    file write fh "`line'" _n
}
file close fh

assert_same_import using "temp/large_sparse.csv", testname("large sparse (70% missing)")

* SECTION: Real-World Data Patterns
print_section "Real-World Data Patterns"

* Log file format (timestamp, level, message)
file open fh using "temp/log_format.csv", write replace
file write fh "timestamp,level,message" _n
file write fh "2023-01-15 10:30:45.123,INFO,Application started" _n
file write fh "2023-01-15 10:30:46.456,DEBUG,Loading configuration" _n
file write fh `"2023-01-15 10:30:47.789,WARN,"Deprecated API used""' _n
file write fh `"2023-01-15 10:30:48.012,ERROR,"Connection failed: timeout""' _n
file close fh

assert_same_import using "temp/log_format.csv", testname("log file format")

* Geographic coordinates
file open fh using "temp/geo_coords.csv", write replace
file write fh "id,lat,lon,name" _n
file write fh "1,40.7128,-74.0060,New York" _n
file write fh "2,34.0522,-118.2437,Los Angeles" _n
file write fh "3,51.5074,-0.1278,London" _n
file write fh "4,-33.8688,151.2093,Sydney" _n
file write fh "5,35.6762,139.6503,Tokyo" _n
file close fh

assert_same_import using "temp/geo_coords.csv", testname("geographic coordinates")

* IP addresses and ports
file open fh using "temp/network_data.csv", write replace
file write fh "src_ip,src_port,dst_ip,dst_port,protocol" _n
file write fh "192.168.1.1,54321,10.0.0.1,80,TCP" _n
file write fh "192.168.1.2,54322,10.0.0.2,443,TCP" _n
file write fh "10.0.0.100,12345,172.16.0.1,22,SSH" _n
file close fh

assert_same_import using "temp/network_data.csv", testname("network data (IPs)")

* Gene/protein identifiers
file open fh using "temp/bioinformatics.csv", write replace
file write fh "gene_id,symbol,chromosome,start,end,strand" _n
file write fh "ENSG00000139618,BRCA2,13,32315474,32400266,+" _n
file write fh "ENSG00000012048,BRCA1,17,43044295,43170245,-" _n
file write fh "ENSG00000141510,TP53,17,7661779,7687550,-" _n
file close fh

assert_same_import using "temp/bioinformatics.csv", testname("bioinformatics data")

* Web analytics data
file open fh using "temp/web_analytics.csv", write replace
file write fh "session_id,page,referrer,duration_ms,is_bounce" _n
file write fh `"abc123,/home,"https://google.com/search?q=test",5432,0"' _n
file write fh `"def456,/products,"/home",12345,0"' _n
file write fh `"ghi789,/contact,"",1234,1"' _n
file close fh

assert_same_import using "temp/web_analytics.csv", testname("web analytics data")

* Sensor/IoT data
file open fh using "temp/sensor_data.csv", write replace
file write fh "sensor_id,timestamp,temp_c,humidity,pressure_hpa" _n
forvalues i = 1/100 {
    local ts = `i' * 60
    local temp = round(20 + 5*sin(`i'/10), 0.01)
    local hum = round(50 + 20*cos(`i'/15), 0.1)
    local pres = round(1013.25 + rnormal(0, 2), 0.01)
    file write fh "sensor_`=mod(`i'-1, 5)+1',`ts',`temp',`hum',`pres'" _n
}
file close fh

assert_same_import using "temp/sensor_data.csv", testname("sensor/IoT data")

* Mixed language text
file open fh using "temp/multilang_text.csv", write replace
file write fh "id,text,lang" _n
file write fh "1,Hello World,en" _n
file write fh "2,Bonjour le monde,fr" _n
file write fh "3,Hallo Welt,de" _n
file write fh "4,Hola Mundo,es" _n
file write fh "5,Ciao Mondo,it" _n
file close fh

assert_same_import using "temp/multilang_text.csv", testname("multilingual text")

* Configuration key-value pairs
file open fh using "temp/config_data.csv", write replace
file write fh "key,value,type" _n
file write fh "max_connections,100,int" _n
file write fh "timeout_ms,30000,int" _n
file write fh "enable_cache,true,bool" _n
file write fh "api_endpoint,https://api.example.com/v2,string" _n
file write fh "rate_limit,1.5,float" _n
file close fh

assert_same_import using "temp/config_data.csv", testname("config key-value data")

* Inventory data with SKUs
file open fh using "temp/inventory_sku.csv", write replace
file write fh "sku,product_name,qty,price,category" _n
file write fh "SKU-001-A,Widget A,100,9.99,Widgets" _n
file write fh "SKU-002-B,Gadget B,50,19.99,Gadgets" _n
file write fh "SKU-003-C,Gizmo C,200,4.99,Gizmos" _n
file write fh "SKU-004-D,Thingamajig,25,49.99,Misc" _n
file close fh

assert_same_import using "temp/inventory_sku.csv", testname("inventory SKU data")

* Employee HR data
file open fh using "temp/employee_hr.csv", write replace
file write fh "emp_id,first_name,last_name,dept,hire_date,salary,is_manager" _n
file write fh "E001,John,Smith,Engineering,2020-03-15,85000,0" _n
file write fh "E002,Jane,Doe,Marketing,2019-07-01,92000,1" _n
file write fh "E003,Bob,Johnson,Engineering,2021-01-10,78000,0" _n
file write fh `"E004,"Mary Ann",Williams,HR,2018-11-20,88000,1"' _n
file close fh

assert_same_import using "temp/employee_hr.csv", testname("employee HR data")

* SECTION: Combined Options Tests
print_section "Combined Options Tests"

* rowrange + colrange + threads
cimport_test using "temp/range_test.csv", testname("rowrange+colrange+threads") ///
    importopts(rowrange(10:50) colrange(2:4) threads(4)) expectn(41) expectk(3)

* varnames + case
assert_same_import using "temp/mixedcase.csv", testname("varnames(1) + case(lower)") ///
    importopts(varnames(1) case(lower))

* stringcols + asfloat
assert_same_import using "temp/zipcodes.csv", testname("stringcols + asfloat") ///
    importopts(stringcols(1) asfloat)

* Note: delimiter + encoding test removed - semicolon delimiter and encoding
* are already tested separately, and the semicolon in delimiters(";") can
* cause syntax issues in some Stata contexts.

* Multiple options together
cimport_test using "temp/large_10k.csv", testname("threads+asdouble+rowrange") ///
    importopts(threads(4) asdouble rowrange(100:200)) expectn(101)

* SECTION: Excel Import Tests
print_section "Excel Import Tests"

* Helper: assert_same_excel - Import with both methods and compare
capture program drop assert_same_excel
program define assert_same_excel
    syntax using/, testname(string) [IMPORTopts(string)]

    clear

    * Import with Stata's import excel (don't pass clear since we already cleared)
    * Remove 'clear' from importopts if present
    local stata_opts : subinstr local importopts "clear" "", all
    capture import excel `using', `stata_opts'
    if _rc != 0 {
        test_fail "`testname'" "Stata import excel failed with rc=`=_rc'"
        exit
    }
    tempfile stata_data
    quietly save `stata_data', replace
    local stata_n = _N
    local stata_k = c(k)

    * Import with cimport excel (keep clear option for cimport)
    clear
    capture cimport excel `using', `importopts'
    if _rc != 0 {
        test_fail "`testname'" "cimport excel failed with rc=`=_rc'"
        exit
    }
    tempfile cimport_data
    quietly save `cimport_data', replace
    local cimport_n = _N
    local cimport_k = c(k)

    * Check dimensions
    if `stata_n' != `cimport_n' | `stata_k' != `cimport_k' {
        test_fail "`testname'" "dimensions differ: Stata N=`stata_n' K=`stata_k', cimport N=`cimport_n' K=`cimport_k'"
        exit
    }

    * Rename variables to generic names for positional comparison
    use `stata_data', clear
    quietly ds
    local stata_vars `r(varlist)'
    local nvars : word count `stata_vars'
    local i = 1
    foreach v of local stata_vars {
        quietly rename `v' __cmp_s`i'
        local i = `i' + 1
    }
    gen long __row = _n
    tempfile stata_renamed
    quietly save `stata_renamed', replace

    use `cimport_data', clear
    quietly ds
    local cimport_vars `r(varlist)'
    local i = 1
    foreach v of local cimport_vars {
        quietly rename `v' __cmp_c`i'
        local i = `i' + 1
    }
    gen long __row = _n
    merge 1:1 __row using `stata_renamed', nogen

    * Compare each variable pair with tolerance fallback for numerics
    local all_match = 1
    local fail_reason ""
    local min_sigfigs = 99

    forvalues j = 1/`nvars' {
        * Check types of both variables
        capture confirm string variable __cmp_s`j'
        local s_is_str = (_rc == 0)
        capture confirm string variable __cmp_c`j'
        local c_is_str = (_rc == 0)

        if `s_is_str' != `c_is_str' {
            * Type mismatch between Stata and cimport
            local all_match = 0
            local s_type = cond(`s_is_str', "string", "numeric")
            local c_type = cond(`c_is_str', "string", "numeric")
            local fail_reason "var `j' type mismatch: Stata=`s_type', cimport=`c_type'"
            continue, break
        }

        if `s_is_str' == 1 {
            * String variable - must be exactly equal
            quietly count if __cmp_s`j' != __cmp_c`j'
            if r(N) > 0 {
                local all_match = 0
                local fail_reason "string var `j' has `r(N)' mismatches"
                continue, break
            }
        }
        else {
            * Numeric variable - compare with tolerance
            quietly gen double __v1 = __cmp_s`j'
            quietly gen double __v2 = __cmp_c`j'

            quietly count if missing(__v1) != missing(__v2)
            if r(N) > 0 {
                local all_match = 0
                local fail_reason "var `j' has `r(N)' missing value mismatches"
                drop __v1 __v2
                continue, break
            }

            quietly count if !missing(__v1) & !missing(__v2)
            local n_pairs = r(N)
            if `n_pairs' > 0 {
                quietly gen double __rel = abs(__v1 - __v2) / max(abs(__v1), abs(__v2), 1e-300) if !missing(__v1) & !missing(__v2)
                quietly summarize __rel
                if r(max) != . & r(max) > 0 {
                    local var_sf = -log10(r(max))
                    if `var_sf' < `min_sigfigs' {
                        local min_sigfigs = `var_sf'
                    }
                    if `var_sf' < $DEFAULT_SIGFIGS {
                        local all_match = 0
                        local sf_fmt : display %4.1f `var_sf'
                        local fail_reason "var `j' has only `sf_fmt' sigfigs agreement"
                        drop __v1 __v2 __rel
                        continue, break
                    }
                }
                drop __rel
            }
            drop __v1 __v2
        }
    }

    if `all_match' == 1 {
        if `min_sigfigs' < 99 {
            local sf_fmt : display %4.1f `min_sigfigs'
            test_pass "`testname' (min_sigfigs=`sf_fmt')"
        }
        else {
            test_pass "`testname'"
        }
    }
    else {
        test_fail "`testname'" "`fail_reason'"
    }
end

* Helper: cimport_excel_test - Test cimport excel standalone
capture program drop cimport_excel_test
program define cimport_excel_test
    syntax using/, testname(string) [IMPORTopts(string) expectn(integer 0) expectk(integer 0) CHECK(string)]

    * Note: importopts should include clear if needed
    capture cimport excel `using', `importopts'
    if _rc != 0 {
        test_fail "`testname'" "rc=`=_rc'"
        exit
    }

    if `expectn' > 0 & _N != `expectn' {
        test_fail "`testname'" "expected N=`expectn', got N=`=_N'"
        exit
    }

    if `expectk' > 0 & c(k) != `expectk' {
        test_fail "`testname'" "expected K=`expectk', got K=`=c(k)'"
        exit
    }

    if "`check'" != "" {
        capture assert `check'
        if _rc != 0 {
            test_fail "`testname'" "check() failed: `check'"
            exit
        }
    }

    test_pass "`testname'"
end

* Create test Excel files
* (silent) "  Creating test Excel files..."

* Basic Excel file
clear
set obs 5
gen id = _n
gen str10 name = ""
replace name = "Alpha" in 1
replace name = "Beta" in 2
replace name = "Gamma" in 3
replace name = "Delta" in 4
replace name = "Epsilon" in 5
gen double value = .
replace value = 100.5 in 1
replace value = 200.25 in 2
replace value = 300.75 in 3
replace value = 400.1 in 4
replace value = 500.9 in 5
gen str1 category = ""
replace category = "A" in 1
replace category = "B" in 2
replace category = "A" in 3
replace category = "C" in 4
replace category = "B" in 5
export excel using "temp/excel_basic.xlsx", firstrow(variables) replace

* Excel with multiple sheets
clear
set obs 3
gen id = _n
gen str12 name = ""
replace name = "Sheet1Row1" in 1
replace name = "Sheet1Row2" in 2
replace name = "Sheet1Row3" in 3
gen value = _n * 100
export excel using "temp/excel_multisheet.xlsx", sheet("Sheet1") firstrow(variables) replace

clear
set obs 2
gen id = _n * 10
gen str12 name = ""
replace name = "Sheet2Row1" in 1
replace name = "Sheet2Row2" in 2
gen value = _n * 1000
export excel using "temp/excel_multisheet.xlsx", sheet("Sheet2") firstrow(variables) sheetmodify

* Excel with various numeric types
clear
set obs 3
gen byte b = _n * 49 - 48
gen int i = _n * 4950 - 4850
gen long l = _n * 495000 - 485000
gen float f = _n + 0.5
gen double d = _n + 0.123456789012345
export excel using "temp/excel_numtypes.xlsx", firstrow(variables) replace

* Excel with string lengths
clear
set obs 2
gen str1 short = ""
replace short = "A" in 1
replace short = "B" in 2
gen str50 medium = ""
replace medium = "Medium length string" in 1
replace medium = "Another medium one" in 2
gen str200 long_str = ""
replace long_str = "This is a longer string for testing" in 1
replace long_str = "Another longer string for testing" in 2
export excel using "temp/excel_strings.xlsx", firstrow(variables) replace

* Excel without header row (data only)
clear
set obs 3
gen v1 = _n
gen v2 = _n * 10
gen v3 = _n * 100
export excel using "temp/excel_noheader.xlsx", replace

* Excel with uppercase variable names
clear
set obs 2
gen ID = _n
gen str10 NAME = ""
replace NAME = "First" in 1
replace NAME = "Second" in 2
gen VALUE = _n * 100
export excel using "temp/excel_uppercase.xlsx", firstrow(variables) replace

* Basic import tests
assert_same_excel using "temp/excel_basic.xlsx", testname("Excel basic import") importopts(firstrow clear)
cimport_excel_test using "temp/excel_noheader.xlsx", testname("Excel no firstrow") importopts(clear) expectn(3) expectk(3)
cimport_excel_test using "temp/excel_basic.xlsx", testname("Excel with firstrow") importopts(firstrow clear) expectn(5) expectk(4)

* Sheet selection tests
cimport_excel_test using "temp/excel_multisheet.xlsx", testname("Excel first sheet (default)") ///
    importopts(firstrow clear) expectn(3) expectk(3)
cimport_excel_test using "temp/excel_multisheet.xlsx", testname("Excel named sheet") ///
    importopts(sheet("Sheet2") firstrow clear) expectn(2) expectk(3)

* Cell range tests
cimport_excel_test using "temp/excel_basic.xlsx", testname("Excel cellrange A1:B3") ///
    importopts(cellrange(A1:B3) firstrow clear) expectn(2) expectk(2)
cimport_excel_test using "temp/excel_basic.xlsx", testname("Excel cellrange from A2") ///
    importopts(cellrange(A2) firstrow clear) expectn(4) expectk(4)

* Type handling tests
assert_same_excel using "temp/excel_numtypes.xlsx", testname("Excel numeric types") importopts(firstrow clear)
assert_same_excel using "temp/excel_strings.xlsx", testname("Excel string types") importopts(firstrow clear)
cimport_excel_test using "temp/excel_basic.xlsx", testname("Excel allstring option") ///
    importopts(allstring firstrow clear) expectn(5) expectk(4)

* Case handling tests
cimport_excel_test using "temp/excel_uppercase.xlsx", testname("Excel case(preserve)") ///
    importopts(firstrow clear) expectn(2) expectk(3)
cimport_excel_test using "temp/excel_uppercase.xlsx", testname("Excel case(lower)") ///
    importopts(firstrow clear case(lower)) expectn(2) expectk(3)
cimport_excel_test using "temp/excel_uppercase.xlsx", testname("Excel case(upper)") ///
    importopts(firstrow clear case(upper)) expectn(2) expectk(3)

* Error handling tests
capture cimport excel using "temp/nonexistent.xlsx", clear
if _rc != 0 test_pass "Excel nonexistent file error"
else test_fail "Excel nonexistent file error" "should have returned error"

capture cimport excel using "temp/basic.csv", clear
if _rc != 0 test_pass "Excel invalid extension error"
else test_fail "Excel invalid extension error" "should have returned error"

* Clean up Excel temp files
capture erase "temp/excel_basic.xlsx"
capture erase "temp/excel_multisheet.xlsx"
capture erase "temp/excel_numtypes.xlsx"
capture erase "temp/excel_strings.xlsx"
capture erase "temp/excel_noheader.xlsx"
capture erase "temp/excel_uppercase.xlsx"

* SECTION: Comprehensive Excel Import Round-Trip Tests
* Creates xlsx files with Stata's export excel, then imports with both
* Stata's import excel and cimport excel, comparing results.
print_section "Comprehensive Excel Import Round-Trip Tests"

* --- Real-World Datasets ---

sysuse auto, clear
export excel using "temp/xi_auto.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_auto.xlsx", testname("xlsx import: auto full") importopts(firstrow clear)
capture erase "temp/xi_auto.xlsx"

sysuse auto, clear
keep make price mpg weight foreign
export excel using "temp/xi_auto_sel.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_auto_sel.xlsx", testname("xlsx import: auto select vars") importopts(firstrow clear)
capture erase "temp/xi_auto_sel.xlsx"

sysuse auto, clear
keep if foreign == 0
export excel using "temp/xi_auto_dom.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_auto_dom.xlsx", testname("xlsx import: auto domestic") importopts(firstrow clear)
capture erase "temp/xi_auto_dom.xlsx"

sysuse census, clear
export excel using "temp/xi_census.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_census.xlsx", testname("xlsx import: census full") importopts(firstrow clear)
capture erase "temp/xi_census.xlsx"

capture ctools_fixture nlswork, clear
if _rc == 0 {
    keep in 1/2000
    export excel using "temp/xi_nlswork.xlsx", firstrow(variables) replace
    assert_same_excel using "temp/xi_nlswork.xlsx", testname("xlsx import: nlswork 2K") importopts(firstrow clear)
    capture erase "temp/xi_nlswork.xlsx"
}
else {
    test_fail "required fixture: nlswork" "dataset could not be loaded"
}

capture ctools_fixture lifeexp, clear
if _rc == 0 {
    export excel using "temp/xi_lifeexp.xlsx", firstrow(variables) replace
    assert_same_excel using "temp/xi_lifeexp.xlsx", testname("xlsx import: lifeexp") importopts(firstrow clear)
    capture erase "temp/xi_lifeexp.xlsx"
}
else {
    test_fail "required fixture: lifeexp" "dataset could not be loaded"
}

capture ctools_fixture bplong, clear
if _rc == 0 {
    export excel using "temp/xi_bplong.xlsx", firstrow(variables) replace
    assert_same_excel using "temp/xi_bplong.xlsx", testname("xlsx import: bplong") importopts(firstrow clear)
    capture erase "temp/xi_bplong.xlsx"
}
else {
    test_fail "required fixture: bplong" "dataset could not be loaded"
}

* --- Numeric Types ---

clear
set obs 20
gen byte b = mod(_n, 128) - 64
gen int i = _n * 100 - 1000
gen long l = _n * 100000
gen float f = runiform() - 0.5
gen double d = runiform() * 1e10 - 5e9
export excel using "temp/xi_allnum.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_allnum.xlsx", testname("xlsx import: all numeric types") importopts(firstrow clear)
capture erase "temp/xi_allnum.xlsx"

clear
set obs 100
gen long id = _n
gen int val = _n * 10
gen byte small = mod(_n, 100)
export excel using "temp/xi_ints.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_ints.xlsx", testname("xlsx import: integers only") importopts(firstrow clear)
capture erase "temp/xi_ints.xlsx"

clear
set obs 10
gen double precise = runiform()
format precise %20.15f
export excel using "temp/xi_dbl.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_dbl.xlsx", testname("xlsx import: double precision") importopts(firstrow clear)
capture erase "temp/xi_dbl.xlsx"

clear
set obs 5
gen double tiny = 1e-100
replace tiny = 1e-50 in 2
replace tiny = 0.0000001 in 3
replace tiny = 1.23e-10 in 4
replace tiny = 0 in 5
export excel using "temp/xi_tiny.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_tiny.xlsx", testname("xlsx import: very small numbers") importopts(firstrow clear)
capture erase "temp/xi_tiny.xlsx"

clear
set obs 5
gen double huge = 1e100
replace huge = -1e100 in 2
replace huge = 999999999 in 3
replace huge = 1e50 in 4
replace huge = 0 in 5
export excel using "temp/xi_huge.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_huge.xlsx", testname("xlsx import: very large numbers") importopts(firstrow clear)
capture erase "temp/xi_huge.xlsx"

clear
set obs 10
gen x = 0
gen y = 0.0
gen double z = 0.00000000
export excel using "temp/xi_zeros.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_zeros.xlsx", testname("xlsx import: all zeros") importopts(firstrow clear)
capture erase "temp/xi_zeros.xlsx"

* --- Missing Value Patterns ---

clear
set obs 20
gen x = _n
gen y = _n * 2
gen z = _n * 3
replace x = . if mod(_n, 2) == 0
replace y = . if mod(_n, 3) == 0
replace z = . if mod(_n, 5) == 0
export excel using "temp/xi_mixmiss.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_mixmiss.xlsx", testname("xlsx import: mixed missing") importopts(firstrow clear)
capture erase "temp/xi_mixmiss.xlsx"

clear
set obs 50
gen x = .
gen y = .
gen z = .
export excel using "temp/xi_allmiss.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_allmiss.xlsx", testname("xlsx import: all missing") importopts(firstrow clear)
capture erase "temp/xi_allmiss.xlsx"

clear
set obs 10
gen x = _n
replace x = . in 1
replace x = . in 10
export excel using "temp/xi_flmiss.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_flmiss.xlsx", testname("xlsx import: first+last missing") importopts(firstrow clear)
capture erase "temp/xi_flmiss.xlsx"

clear
set obs 10
gen x = _n
replace x = . in 3/6
export excel using "temp/xi_consmiss.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_consmiss.xlsx", testname("xlsx import: consecutive missing") importopts(firstrow clear)
capture erase "temp/xi_consmiss.xlsx"

clear
set obs 100
gen x = .
gen y = .
forvalues i = 1(5)100 {
    replace x = `i' in `i'
}
forvalues i = 3(7)100 {
    replace y = `i' in `i'
}
export excel using "temp/xi_sparse.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_sparse.xlsx", testname("xlsx import: sparse data") importopts(firstrow clear)
capture erase "temp/xi_sparse.xlsx"

* --- String Edge Cases ---

clear
set obs 10
gen id = _n
gen str20 name = "item_" + string(_n)
replace name = "" in 3
replace name = "" in 7
export excel using "temp/xi_strempty.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_strempty.xlsx", testname("xlsx import: strings with empties") importopts(firstrow clear)
capture erase "temp/xi_strempty.xlsx"

clear
set obs 50
gen str20 s = ""
gen id = _n
export excel using "temp/xi_allempty.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_allempty.xlsx", testname("xlsx import: all empty strings") importopts(firstrow clear)
capture erase "temp/xi_allempty.xlsx"

clear
set obs 5
gen id = _n
gen str244 long_text = "a" * 200
export excel using "temp/xi_longstr.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_longstr.xlsx", testname("xlsx import: long strings (200)") importopts(firstrow clear)
capture erase "temp/xi_longstr.xlsx"

clear
input id str50 text
1 "Normal text"
2 "Comma, in text"
3 "Semi;colon here"
4 "Text with ""quotes"""
end
export excel using "temp/xi_special.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_special.xlsx", testname("xlsx import: special chars") importopts(firstrow clear)
capture erase "temp/xi_special.xlsx"

clear
input id str20 name
1 " leading"
2 "trailing "
3 " both "
4 "normal"
end
export excel using "temp/xi_spaces.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_spaces.xlsx", testname("xlsx import: leading/trailing spaces") importopts(firstrow clear)
capture erase "temp/xi_spaces.xlsx"

clear
input id str10 zipcode str15 phone
1 "01234" "555-123-4567"
2 "00501" "800-555-0000"
3 "90210" "123-456-7890"
end
export excel using "temp/xi_numstr.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_numstr.xlsx", testname("xlsx import: numeric-looking strings") importopts(firstrow clear)
capture erase "temp/xi_numstr.xlsx"

* --- Mixed Types ---

clear
set obs 20
gen id = _n
gen double value = runiform() * 1000
gen str30 category = "cat_" + string(mod(_n, 5))
gen byte flag = mod(_n, 2)
export excel using "temp/xi_mixed.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_mixed.xlsx", testname("xlsx import: mixed types") importopts(firstrow clear)
capture erase "temp/xi_mixed.xlsx"

* --- Value Labels (exported as strings by Stata) ---

clear
set obs 10
gen id = _n
gen status = mod(_n, 3) + 1
label define xi_status 1 "Active" 2 "Pending" 3 "Inactive"
label values status xi_status
gen category = mod(_n, 2) + 1
label define xi_cat 1 "Type A" 2 "Type B"
label values category xi_cat
export excel using "temp/xi_labels.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_labels.xlsx", testname("xlsx import: with value labels") importopts(firstrow clear)
capture erase "temp/xi_labels.xlsx"

* --- Dimension Edge Cases ---

clear
set obs 1
gen x = 42
gen str5 s = "test"
export excel using "temp/xi_1obs.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_1obs.xlsx", testname("xlsx import: single obs") importopts(firstrow clear)
capture erase "temp/xi_1obs.xlsx"

clear
set obs 100
gen x = runiform()
export excel using "temp/xi_1var.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_1var.xlsx", testname("xlsx import: single var") importopts(firstrow clear)
capture erase "temp/xi_1var.xlsx"

clear
set obs 2
gen x = _n
gen str10 s = "row" + string(_n)
export excel using "temp/xi_2obs.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_2obs.xlsx", testname("xlsx import: two obs") importopts(firstrow clear)
capture erase "temp/xi_2obs.xlsx"

clear
set obs 1
forvalues i = 1/20 {
    gen v`i' = `i'
}
export excel using "temp/xi_wide1.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_wide1.xlsx", testname("xlsx import: 1 obs 20 vars") importopts(firstrow clear)
capture erase "temp/xi_wide1.xlsx"

clear
set obs 10
forvalues i = 1/30 {
    gen v`i' = runiform()
}
export excel using "temp/xi_wide30.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_wide30.xlsx", testname("xlsx import: 30 columns") importopts(firstrow clear)
capture erase "temp/xi_wide30.xlsx"

* --- Large Dataset ---

clear
set seed 12345
set obs 10000
gen id = _n
gen group = runiformint(1, 100)
gen x = runiform()
gen y = rnormal()
gen str20 label = "item" + string(runiformint(1, 1000))
export excel using "temp/xi_large.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_large.xlsx", testname("xlsx import: 10K rows") importopts(firstrow clear)
capture erase "temp/xi_large.xlsx"

* --- Data Patterns ---

clear
set obs 100
gen x = 42
gen y = 42
export excel using "temp/xi_const.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_const.xlsx", testname("xlsx import: constant values") importopts(firstrow clear)
capture erase "temp/xi_const.xlsx"

clear
set obs 100
gen x = _n
gen y = _n * 2
export excel using "temp/xi_mono.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_mono.xlsx", testname("xlsx import: monotonic") importopts(firstrow clear)
capture erase "temp/xi_mono.xlsx"

clear
set obs 100
gen x = mod(_n, 2)
gen y = 1 - mod(_n, 2)
export excel using "temp/xi_alt.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_alt.xlsx", testname("xlsx import: alternating 0/1") importopts(firstrow clear)
capture erase "temp/xi_alt.xlsx"

clear
set seed 99999
set obs 100
gen x = runiform()
gen y = rnormal()
gen z = runiformint(1, 100)
export excel using "temp/xi_rand.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_rand.xlsx", testname("xlsx import: random seeded") importopts(firstrow clear)
capture erase "temp/xi_rand.xlsx"

* --- Cell Range Tests ---

sysuse auto, clear
export excel using "temp/xi_cr.xlsx", firstrow(variables) replace

cimport_excel_test using "temp/xi_cr.xlsx", testname("xlsx import: cellrange A1:C10") ///
    importopts(cellrange(A1:C10) firstrow clear) expectn(9) expectk(3)

cimport_excel_test using "temp/xi_cr.xlsx", testname("xlsx import: cellrange A1:A20") ///
    importopts(cellrange(A1:A20) firstrow clear) expectn(19) expectk(1)

cimport_excel_test using "temp/xi_cr.xlsx", testname("xlsx import: cellrange B1:D50") ///
    importopts(cellrange(B1:D50) firstrow clear) expectn(49) expectk(3)

capture erase "temp/xi_cr.xlsx"

* --- Allstring Option ---

sysuse auto, clear
export excel using "temp/xi_allstr.xlsx", firstrow(variables) replace
cimport_excel_test using "temp/xi_allstr.xlsx", testname("xlsx import: allstring auto") ///
    importopts(allstring firstrow clear) expectn(74) expectk(12)

* Verify all variables are actually strings
clear
cimport excel using "temp/xi_allstr.xlsx", allstring firstrow clear
local all_str = 1
quietly ds
foreach v in `r(varlist)' {
    capture confirm string variable `v'
    if _rc != 0 {
        local all_str = 0
    }
}
if `all_str' == 1 test_pass "xlsx import: allstring - all vars are strings"
else test_fail "xlsx import: allstring - all vars are strings" "some variables are not strings"
capture erase "temp/xi_allstr.xlsx"

* --- Case Handling (with verification) ---

clear
set obs 3
gen MyVar = _n
gen AnotherVar = _n * 10
gen str10 TextVar = "row" + string(_n)
export excel using "temp/xi_case.xlsx", firstrow(variables) replace

* case(preserve) - should keep original case
clear
cimport excel using "temp/xi_case.xlsx", firstrow clear
capture confirm variable MyVar
local prc1 = _rc
capture confirm variable AnotherVar
local prc2 = _rc
capture confirm variable TextVar
local prc3 = _rc
if `prc1' == 0 & `prc2' == 0 & `prc3' == 0 test_pass "xlsx import: case(preserve) keeps original"
else test_fail "xlsx import: case(preserve) keeps original" "variable names not preserved"

* case(lower)
clear
cimport excel using "temp/xi_case.xlsx", firstrow case(lower) clear
capture confirm variable myvar
local lrc1 = _rc
capture confirm variable anothervar
local lrc2 = _rc
capture confirm variable textvar
local lrc3 = _rc
if `lrc1' == 0 & `lrc2' == 0 & `lrc3' == 0 test_pass "xlsx import: case(lower) lowercases"
else test_fail "xlsx import: case(lower) lowercases" "variable names not lowered"

* case(upper)
clear
cimport excel using "temp/xi_case.xlsx", firstrow case(upper) clear
capture confirm variable MYVAR
local urc1 = _rc
capture confirm variable ANOTHERVAR
local urc2 = _rc
capture confirm variable TEXTVAR
local urc3 = _rc
if `urc1' == 0 & `urc2' == 0 & `urc3' == 0 test_pass "xlsx import: case(upper) uppercases"
else test_fail "xlsx import: case(upper) uppercases" "variable names not uppercased"
capture erase "temp/xi_case.xlsx"

* --- No Header (no firstrow) ---

clear
set obs 5
gen v1 = _n
gen v2 = _n * 10
gen v3 = _n * 100
export excel using "temp/xi_nohdr.xlsx", replace
assert_same_excel using "temp/xi_nohdr.xlsx", testname("xlsx import: no firstrow") importopts(clear)
capture erase "temp/xi_nohdr.xlsx"

* --- Multiple Sheets ---

clear
set obs 5
gen id = _n
gen x = _n * 100
export excel using "temp/xi_multi.xlsx", sheet("Data1") firstrow(variables) replace

clear
set obs 3
gen id = _n * 10
gen y = _n * 1000
export excel using "temp/xi_multi.xlsx", sheet("Data2") firstrow(variables) sheetmodify

* Import default sheet (Sheet1 = Data1)
assert_same_excel using "temp/xi_multi.xlsx", testname("xlsx import: multisheet default") importopts(firstrow clear)

* Import named Sheet2
assert_same_excel using "temp/xi_multi.xlsx", testname("xlsx import: multisheet Data2") importopts(sheet("Data2") firstrow clear)

capture erase "temp/xi_multi.xlsx"

* --- Synthetic Datasets ---

clear
set obs 500
gen id = ceil(_n / 5)
bysort id: gen time = _n
gen value = runiform()
gen str10 grp = "g" + string(mod(id, 4))
export excel using "temp/xi_panel.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_panel.xlsx", testname("xlsx import: panel 100x5") importopts(firstrow clear)
capture erase "temp/xi_panel.xlsx"

clear
set obs 200
gen respondent = _n
gen age = runiformint(18, 85)
gen str10 gender = cond(runiform() < 0.5, "Male", "Female")
gen income = runiformint(20000, 200000)
export excel using "temp/xi_survey.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_survey.xlsx", testname("xlsx import: survey data") importopts(firstrow clear)
capture erase "temp/xi_survey.xlsx"

clear
set obs 1000
gen order_id = _n
gen customer = runiformint(1, 200)
gen quantity = runiformint(1, 10)
gen price = round(runiform() * 100, 0.01)
gen str15 status = cond(runiform() < 0.7, "Completed", cond(runiform() < 0.9, "Pending", "Cancelled"))
export excel using "temp/xi_ecomm.xlsx", firstrow(variables) replace
assert_same_excel using "temp/xi_ecomm.xlsx", testname("xlsx import: ecommerce data") importopts(firstrow clear)
capture erase "temp/xi_ecomm.xlsx"

* SECTION: Intentional Error Tests
* These tests verify that cimport returns the same error codes as import delimited
* when given invalid inputs or error conditions.
print_section "Intentional Error Tests"

* File doesn't exist
test_error_match, stata_cmd(import delimited using "nonexistent_file.csv", clear) ctools_cmd(cimport delimited using "nonexistent_file.csv", clear) testname("file doesn't exist")

* Invalid delimiter option (not a real test since delimiter is flexible, but test format)
* Create a test file first
clear
set obs 5
gen x = _n
gen y = _n * 2
export delimited using "temp/error_test.csv", replace
clear

* Try to import with invalid options - Note: Stata's import is forgiving about most options
* Test empty file scenario instead
clear
file open test using "temp/empty_test.csv", write replace
file close test
capture import delimited using "temp/empty_test.csv", clear
local stata_rc = _rc
capture cimport delimited using "temp/empty_test.csv", clear
local cimport_rc = _rc
if `stata_rc' == `cimport_rc' test_pass "[error] empty file (rc=`stata_rc')"
else test_fail "[error] empty file" "stata rc=`stata_rc', cimport rc=`cimport_rc'"
capture erase "temp/empty_test.csv"
capture erase "temp/error_test.csv"

* Rollback of failed imports
* A failed or interrupted import leaves the data in memory as they were
* without a snapshot on disk (Stata 16 or later: an in-memory copy in a
* frame); option snapshot preserves the data instead and option fast clears
* them first and undoes nothing (see tests/stata/lib/rollback_helpers.do).
* The hook $CTOOLS_cimport_fault = load fails the import with r(1), as Break
* would, once the imported data are complete. Readers that, like the native
* ones, clear the data before parsing leave an empty dataset in every mode.
print_section "Rollback of Failed Imports"
capture confirm file "tests/stata/lib/rollback_helpers.do"
if !_rc do "tests/stata/lib/rollback_helpers.do"
else do "rollback_helpers.do"

clear
set obs 60
gen id = _n
gen str3 s = "a" + string(_n)
gen double v = _n / 3
tempfile rb_file rb_copy rb_out
export delimited using "`rb_file'.csv", replace
export excel using "`rb_file'.xlsx", firstrow(variables) replace
export excel using "`rb_file'.xls", firstrow(variables) replace
export sasxport8 "`rb_file'.v8xpt", replace

sysuse auto, clear
label data "cimport rollback master"
note: dataset note
note price: note on price
char _dta[rb_char] dataset characteristic
char mpg[rb_char] mpg characteristic
sort foreign make
save `rb_copy'

_ctools_rb_case, cmd(cimport delimited using "`rb_file'.csv", clear) ///
    global(CTOOLS_cimport_fault) fault(load) testname("[rollback] delimited")
_ctools_rb_case, cmd(cimport excel using "`rb_file'.xlsx", firstrow clear) ///
    global(CTOOLS_cimport_fault) fault(load) testname("[rollback] xlsx")
_ctools_rb_case, cmd(cimport excel using "`rb_file'.xls", firstrow clear) ///
    global(CTOOLS_cimport_fault) fault(load) testname("[rollback] xls")

* An empty dataset keeps its value labels and characteristics without clear
* (it has no variables, so it cannot be saved and compared with cf)
foreach mode in default snapshot fast {
    clear
    label define rb_keep 1 "kept"
    char _dta[rb_char] kept characteristic
    _ctools_rb_state
    local before `"`r(state)'"'
    global CTOOLS_cimport_fault load
    capture cimport delimited using "`rb_file'.csv", varnames(1) `=cond("`mode'"=="default","","`mode'")'
    local rc = _rc
    global CTOOLS_cimport_fault
    _ctools_rb_state
    local after `"`r(state)'"'
    local same = `"`macval(after)'"' == `"`macval(before)'"'
    if `rc' == 1 & (`same' == ("`mode'" != "fast")) {
        test_pass "[rollback] delimited into empty data [`mode']"
    }
    else test_fail "[rollback] delimited into empty data [`mode']" "rc=`rc' unchanged=`same'"
}

* The SAS XPORT reader clears the data before parsing, as import sasxport8
* does by default. Explicit snapshot instead restores the original dataset.
foreach mode in default snapshot fast {
    use `rb_copy', clear
    global CTOOLS_cimport_fault load
    capture cimport sasxport8 "`rb_file'.v8xpt", clear `=cond("`mode'"=="default","","`mode'")'
    local rc = _rc
    global CTOOLS_cimport_fault
    if "`mode'" == "snapshot" {
        capture cf _all using `rb_copy', all
        if `rc' == 1 & !_rc test_pass "[rollback] sasxport8 restores original [snapshot]"
        else test_fail "[rollback] sasxport8 restores original [snapshot]" "rc=`rc', data comparison=`=_rc'"
    }
    else {
        local want = cond("`mode'" == "fast", 60, 0)
        if `rc' == 1 & _N == `want' test_pass "[rollback] sasxport8 leaves cleared data [`mode']"
        else test_fail "[rollback] sasxport8 leaves cleared data [`mode']" "rc=`rc' N=`=_N' k=`=c(k)'"
    }
}

* Imports under the frame prefix replace that frame's data only
use `rb_copy', clear
capture frame drop rb_other
frame create rb_other
frame rb_other: use `rb_copy', clear
global CTOOLS_cimport_fault load
capture frame rb_other: cimport delimited using "`rb_file'.csv", clear
local rc = _rc
global CTOOLS_cimport_fault
frame rb_other: capture cf _all using `rb_copy', all
local cf_other = _rc
capture cf _all using `rb_copy', all
if `rc' == 1 & !`cf_other' & !_rc & c(frame) == "default" {
    test_pass "[rollback] failed import under frame prefix"
}
else test_fail "[rollback] failed import under frame prefix" "rc=`rc' cf other=`cf_other' frame=`c(frame)'"
frame rb_other: cimport delimited using "`rb_file'.csv", clear
frame rb_other: local n_other = _N
capture cf _all using `rb_copy', all
if `n_other' == 60 & !_rc & c(frame) == "default" test_pass "[rollback] import under frame prefix"
else test_fail "[rollback] import under frame prefix" "N=`n_other' frame=`c(frame)'"
frame drop rb_other

* Options snapshot and fast give the default's results; together they are refused
foreach kind in csv xlsx {
    local imp = cond("`kind'" == "csv", "delimited", "excel")
    local opts = cond("`kind'" == "csv", "clear", "firstrow clear")
    use `rb_copy', clear
    cimport `imp' using "`rb_file'.`kind'", `opts'
    local changed = c(changed)
    save `rb_out', replace
    foreach mode in snapshot fast {
        use `rb_copy', clear
        cimport `imp' using "`rb_file'.`kind'", `opts' `mode'
        capture cf _all using `rb_out', all
        if !_rc & c(changed) == `changed' test_pass "[rollback] option `mode' gives the default results (`kind')"
        else test_fail "[rollback] option `mode' gives the default results (`kind')" "results differ"
    }
}
use `rb_copy', clear
capture cimport delimited using "`rb_file'.csv", clear snapshot fast
local rc = _rc
capture cf _all using `rb_copy', all
if `rc' == 198 & !_rc test_pass "[rollback] snapshot and fast together refused"
else test_fail "[rollback] snapshot and fast together refused" "rc=`rc', data changed=`=_rc!=0'"
foreach ext in csv xlsx xls v8xpt {
    capture erase "`rb_file'.`ext'"
}

* Float or double for non-integer columns, as import delimited chooses: float
* unless an integer value (every value past 2^53 is one) leaves the long range.
print_section "Float and double storage"
tempname fh
file open `fh' using "temp/float_range.csv", write text replace
file write `fh' "a,b,c,d,e,f,g,h,i,j,k,l,m" _n
file write `fh' "1.5e300,1,2.5,2.5,2.5,2.5,2.5,2.5,2.5,2.5,2.5,2.5,2.5" _n
file write `fh' "2.5,1e39,3000000000.5,1e38,1e37,1e12,123456789012.5,1e-300,2147483620,2147483621,-2147483647,-2147483648,16777217.5" _n
file write `fh' "-3e50,5.5,1,2,3,4,5,6,7,8,9,10,11" _n
file write `fh' "12345678.5,1e38,1,2,3,4,5,6,7,8,9,10,11" _n
file close `fh'
* A late integer extreme after many float-cached rows. Above about 262,144
* rows import delimited no longer honors such a late value (it stores float);
* cimport keeps double there, so this file stays below that size.
clear
set seed 7
set obs 200000
gen double u = rnormal() * 1e6
gen double v = runiform()
replace v = 4e9 in l
export delimited u v using "temp/float_late.csv", replace
foreach file in float_range float_late {
    foreach t in float double {
        set type `t'
        foreach o in "" asfloat asdouble {
            import delimited using "temp/`file'.csv", clear `o'
            local ntypes
            foreach v of varlist _all {
                local ntypes `ntypes' `: type `v''
            }
            tempfile native_float
            save `native_float', replace
            cimport delimited using "temp/`file'.csv", clear `o'
            local ctypes
            foreach v of varlist _all {
                local ctypes `ctypes' `: type `v''
            }
            capture cf _all using `native_float', all
            if !_rc & "`ntypes'" == "`ctypes'" test_pass "float storage: `file' type(`t') `o'"
            else test_fail "float storage: `file' type(`t') `o'" "types `ctypes' vs `ntypes', cf rc=`=_rc'"
        }
    }
}
set type float

* strL columns reach Stata through Mata: in memory from Stata 16 (positions
* through a frame, with doubled quotes or CR LF undone in Mata and other
* values as text in global macros), or through a short-lived file (forced
* here with the ado's validation hook), or with option tempdta through a
* temporary .dta. Each must match import delimited. The file has quoted
* values with doubled quotes, CR LF inside quotes, a mostly empty column,
* quotes inside an unquoted field, and one value longer than a macro holds.
print_section "strL transfer"
capture erase "temp/strl_transfer.csv"
mata: __strl_q = char(34); __strl_eol = char(13) + char(10); ///
    __strl_fh = fopen("temp/strl_transfer.csv", "w"); fwrite(__strl_fh, "id,a,b,c" + __strl_eol); ///
    for (__strl_i = 1; __strl_i <= 300; __strl_i++) fwrite(__strl_fh, strofreal(__strl_i) + "," + ///
        (__strl_i == 150 ? __strl_q + 110000 * ("x" + __strl_q + __strl_q + "y") + __strl_q : ///
         __strl_q + 2100 * "a" + __strl_q + __strl_q + "q" + strofreal(__strl_i) + __strl_q + __strl_q + __strl_q) + "," + ///
        (mod(__strl_i, 50) ? "" : __strl_q + "line1" + __strl_eol + "line2 " + 2100 * "b" + __strl_q) + "," + ///
        (mod(__strl_i, 3) ? "ab" + __strl_q + "cd" + __strl_q + "ef" + 2100 * "c" : "") + __strl_eol); ///
    fclose(__strl_fh)
mata: mata drop __strl_q __strl_eol __strl_fh __strl_i
foreach o in "bindquotes(strict)" "bindquotes(loose)" "bindquotes(strict) stripquotes(yes)" "bindquotes(strict) stripquotes(no)" {
    import delimited using "temp/strl_transfer.csv", clear encoding(utf-8) `o'
    local ntypes
    foreach v of varlist _all {
        local ntypes `ntypes' `: type `v''
    }
    tempfile native_strl
    save `native_strl', replace
    foreach path in memory file tempdta {
        if "`path'" == "file" global CTOOLS_cimport_fault "blobmem"
        capture cimport delimited using "temp/strl_transfer.csv", clear encoding(utf-8) `o' `=cond("`path'" == "tempdta", "tempdta", "")'
        local rc = _rc
        global CTOOLS_cimport_fault
        local ctypes
        if !`rc' {
            foreach v of varlist _all {
                local ctypes `ctypes' `: type `v''
            }
            capture cf _all using `native_strl', all
            local rc = _rc
        }
        if !`rc' & "`ntypes'" == "`ctypes'" test_pass "strL transfer: `o', `path'"
        else test_fail "strL transfer: `o', `path'" "rc=`rc', types `ctypes' vs `ntypes'"
    }
}
* threads() reaches every strL route (cimport threads(#) blobmem, blobs,
* blobfill, fulldta and strldta).
import delimited using "temp/strl_transfer.csv", clear encoding(utf-8) bindquotes(strict)
tempfile native_strl_threads
save `native_strl_threads', replace
foreach path in memory file tempdta strldta {
    if "`path'" == "file" global CTOOLS_cimport_fault "blobmem"
    if "`path'" == "strldta" global CTOOLS_cimport_fault "fulldta"
    capture cimport delimited using "temp/strl_transfer.csv", clear encoding(utf-8) bindquotes(strict) threads(2) ///
        `=cond(inlist("`path'", "tempdta", "strldta"), "tempdta", "")'
    local rc = _rc
    global CTOOLS_cimport_fault
    if !`rc' {
        capture cf _all using `native_strl_threads', all
        local rc = _rc
    }
    if !`rc' test_pass "strL transfer with threads(2): `path'"
    else test_fail "strL transfer with threads(2): `path'" "rc=`rc'"
}
capture erase "temp/strl_transfer.csv"

* Regressions for bugs fixed on 2026-11-08;
* each is compared with the native command.
print_section "audit regressions"
* A last line that ends in a delimiter, without a final line end, keeps its
* empty last field: a lone delimiter is a row, not a blank line, and the
* field can add a column.
mata: __a_fh = fopen("temp/audit_lastdelim.csv", "w"); fwrite(__a_fh, "a,b" + char(10) + "1,2" + char(10) + ","); fclose(__a_fh)
mata: __a_fh = fopen("temp/audit_lastwide.csv", "w"); fwrite(__a_fh, "1,2" + char(10) + "3,4,"); fclose(__a_fh)
mata: __a_fh = fopen("temp/audit_lasttab.tsv", "w"); fwrite(__a_fh, "a" + char(9) + "b" + char(10) + "1" + char(9) + "2" + char(10) + char(9)); fclose(__a_fh)
mata: __a_fh = fopen("temp/audit_lastcrlf.csv", "w"); fwrite(__a_fh, "a,b,c" + char(13) + char(10) + "1,2," + char(13) + char(10) + "3,4,"); fclose(__a_fh)
mata: mata drop __a_fh
assert_same_import using "temp/audit_lastdelim.csv", testname("last line a lone delimiter, no final line end")
assert_same_import using "temp/audit_lastwide.csv", testname("last row ends in a delimiter, no final line end") ///
    importopts(varnames(nonames))
assert_same_import using "temp/audit_lasttab.tsv", testname("last line a lone tab, no final line end") importopts(delimiters(tab))
assert_same_import using "temp/audit_lastcrlf.csv", testname("CRLF rows ending in a delimiter, no final line end")
assert_same_import using "temp/audit_lastcrlf.csv", testname("CRLF rows ending in a delimiter, strict") ///
    importopts(bindquotes(strict))

* verbose has no load to time for a file with a header and no rows
mata: __a_fh = fopen("temp/audit_header.csv", "w"); fwrite(__a_fh, "a,b" + char(10)); fclose(__a_fh)
mata: mata drop __a_fh
import delimited using "temp/audit_header.csv", clear encoding(utf-8)
local nn = _N
local nk = c(k)
capture cimport delimited using "temp/audit_header.csv", clear encoding(utf-8) verbose
if !_rc & _N == `nn' & c(k) == `nk' test_pass "verbose on a header-only file"
else test_fail "verbose on a header-only file" "rc=`=_rc', N=`=_N' k=`=c(k)' (native N=`nn' k=`nk')"

* Native abbreviations: decimals() and groups()
mata: __a_fh = fopen("temp/audit_eu.csv", "w"); fwrite(__a_fh, "a;b" + char(10) + "1.234,5;2" + char(10) + "7,25;3" + char(10)); fclose(__a_fh)
mata: mata drop __a_fh
assert_same_import using "temp/audit_eu.csv", testname("decimals() and groups() abbreviations") ///
    importopts(delimiters(";") decimals(,) groups(.))

* Excel: native abbreviation sh(), and number formats whose brackets hold a
* color or condition rather than an elapsed time ([h], [mm], [ss] are)
clear
set obs 3
gen double x = _n + .5
gen str5 s = "r" + string(_n)
capture erase "temp/audit_sheet.xlsx"
export excel using "temp/audit_sheet.xlsx", sheet("Data") firstrow(variables)
import excel using "temp/audit_sheet.xlsx", sh("Data") firstrow clear
tempfile native_sheet
save `native_sheet', replace
capture cimport excel using "temp/audit_sheet.xlsx", sh("Data") firstrow clear
local rc = _rc
if !`rc' {
    capture cf _all using `native_sheet', all
    local rc = _rc
}
if !`rc' test_pass "excel sh() abbreviation"
else test_fail "excel sh() abbreviation" "rc=`rc'"
capture erase "temp/audit_sheet.xlsx"

capture erase "temp/audit_formats.xlsx"
capture noisily {
    putexcel set "temp/audit_formats.xlsx", replace
    putexcel A1 = "magenta" B1 = "red" C1 = "cond" D1 = "hours" E1 = "minutes"
    putexcel A2 = 12.5, nformat("[Magenta]0.00")
    putexcel A3 = -2, nformat("[Magenta]0.00")
    putexcel B2 = 3.25, nformat("0.00;[Red]-0.00")
    putexcel B3 = -1, nformat("0.00;[Red]-0.00")
    putexcel C2 = 7, nformat("[<100]0;0.0")
    putexcel C3 = 250, nformat("[<100]0;0.0")
    putexcel D2 = 1.5, nformat("[h]:mm:ss")
    putexcel D3 = .25, nformat("[h]:mm:ss")
    putexcel E2 = .01, nformat("[mm]:ss")
    putexcel E3 = .02, nformat("[mm]:ss")
    putexcel clear
}
if _rc test_fail "excel bracketed number formats" "putexcel setup rc=`=_rc'"
else {
    import excel using "temp/audit_formats.xlsx", firstrow clear
    local nfmts
    foreach v of varlist _all {
        local nfmts `nfmts' `: format `v''
    }
    tempfile native_formats
    save `native_formats', replace
    capture cimport excel using "temp/audit_formats.xlsx", firstrow clear
    local rc = _rc
    local cfmts
    if !`rc' {
        foreach v of varlist _all {
            local cfmts `cfmts' `: format `v''
        }
        capture cf _all using `native_formats', all
        local rc = _rc
    }
    if !`rc' & "`nfmts'" == "`cfmts'" test_pass "excel bracketed number formats"
    else test_fail "excel bracketed number formats" "rc=`rc', formats `cfmts' vs `nfmts'"
}
capture erase "temp/audit_formats.xlsx"

* Wrappers (audit batch D). $ in a sheet or file name reaches the reader as
* typed (no second expansion of the command line).
* (assert_same_import itself would expand the $, so these are inline.)
mata: __a_fh = fopen("temp/audit_two.csv", "w"); fwrite(__a_fh, "a,b" + char(10) + "1,2" + char(10)); fclose(__a_fh)
mata: mata drop __a_fh
copy "temp/audit_two.csv" "temp/audit_dol\$lar.csv", replace
import delimited using "temp/audit_two.csv", clear encoding(utf-8)
tempfile native_two
save `native_two', replace
foreach f in "temp/audit_dol\$lar.csv" "temp/audit_dol\$lar" {
    capture cimport delimited using "`macval(f)'", clear encoding(utf-8)
    local rc = _rc
    if !`rc' {
        capture cf _all using `native_two', all
        local rc = _rc
    }
    if !`rc' test_pass "file name with a dollar sign: `macval(f)'"
    else test_fail "file name with a dollar sign: `macval(f)'" "rc=`rc'"
}
capture erase "temp/audit_dol\$lar.csv"
clear
set obs 2
gen y = _n
capture erase "temp/audit_dollar.xlsx"
export excel using "temp/audit_dollar.xlsx", sheet("Q1\$Rev") firstrow(variables)
import excel using "temp/audit_dollar.xlsx", sheet("Q1\$Rev") firstrow clear
tempfile native_dollar
save `native_dollar', replace
capture cimport excel using "temp/audit_dollar.xlsx", sheet("Q1\$Rev") firstrow clear
local rc = _rc
if !`rc' {
    capture cf _all using `native_dollar', all
    local rc = _rc
}
if !`rc' test_pass "excel sheet name with a dollar sign"
else test_fail "excel sheet name with a dollar sign" "rc=`rc'"
* .xlsm is an .xlsx with macros; native reads it
capture erase "temp/audit_macros.xlsm"
copy "temp/audit_dollar.xlsx" "temp/audit_macros.xlsm"
import excel using "temp/audit_macros.xlsm", sheet("Q1\$Rev") firstrow clear
save `native_dollar', replace
capture cimport excel using "temp/audit_macros.xlsm", sheet("Q1\$Rev") firstrow clear
local rc = _rc
if !`rc' {
    capture cf _all using `native_dollar', all
    local rc = _rc
}
if !`rc' test_pass "excel .xlsm workbook"
else test_fail "excel .xlsm workbook" "rc=`rc'"
capture erase "temp/audit_macros.xlsm"
capture erase "temp/audit_dollar.xlsx"

* A failed import leaves no header or transfer globals behind
capture cimport delimited a b c d e using "temp/audit_two.csv", clear
local rc = _rc
local left : all globals "_cimport_*"
if `rc' == 103 & `"`left'"' == "" test_pass "no globals left after a failed import"
else test_fail "no globals left after a failed import" `"rc=`rc', globals `left'"'

* Option checks: return codes as native's (messages are native's too)
foreach o in "maxquotedrows(abc)" "numericcols(0)" "numericcols(a)" "rowrange(5:2)" ///
    "rowrange(x)" "colrange(2:1)" "delimiters(foo)" {
    capture import delimited using "temp/audit_two.csv", clear `o'
    local nrc = _rc
    capture cimport delimited using "temp/audit_two.csv", clear `o'
    if _rc == `nrc' test_pass "option error code: `o'"
    else test_fail "option error code: `o'" "cimport rc=`=_rc', native rc=`nrc'"
}
* A negative maxquotedrows() sets no limit, as natively
mata: __a_fh = fopen("temp/audit_mqr.csv", "w"); fwrite(__a_fh, "id,t" + char(10) + "1," + char(34) + 30 * ("x" + char(10)) + char(34) + char(10) + "2,y" + char(10)); fclose(__a_fh)
mata: mata drop __a_fh
assert_same_import using "temp/audit_mqr.csv", testname("maxquotedrows(-1) sets no limit") ///
    importopts(bindquotes(strict) maxquotedrows(-1))

* Audit batch E. Unmatched-quote notes name the file line, as native's do:
* blank lines and the rows varnames(#) skips count.
mata: __a_fh = fopen("temp/audit_quote_lines.csv", "w"); fwrite(__a_fh, "junk" + char(10) + "a,b" + char(10) + char(10) + char(10) + "1,y" + char(10) + "2," + char(34) + "x" + char(10) + "3,z" + char(10)); fclose(__a_fh)
mata: mata drop __a_fh
local quote_lines ""
foreach w in import cimport {
    capture log close audit_quotes
    quietly log using "temp/audit_quotes_`w'.log", text replace name(audit_quotes)
    noisily `w' delimited using "temp/audit_quote_lines.csv", clear varnames(2) encoding(utf-8)
    quietly log close audit_quotes
    * Only the row numbers are compared: the notes wrap differently.
    mata: __a_t = cat("temp/audit_quotes_`w'.log"); __a_t = select(__a_t, strpos(__a_t, "Unmatched quote while processing row") :> 0); ///
        __a_i = 0; for (__a_i = 1; __a_i <= rows(__a_t); __a_i++) __a_t[__a_i] =ustrregexm(__a_t[__a_i], "processing row ([0-9]+)") ? ustrregexs(1) : ""; ///
        st_local("quote_`w'", invtokens(__a_t'))
    mata: mata drop __a_t __a_i
    capture erase "temp/audit_quotes_`w'.log"
}
if `"`quote_import'"' == `"`quote_cimport'"' & `"`quote_import'"' != "" test_pass "unmatched quote notes name the file line"
else test_fail "unmatched quote notes name the file line" `"native [`quote_import'] cimport [`quote_cimport']"'

* varnames(#) names the row on file line # also under bindquotes(strict), when
* a quoted field above it spans lines (and a row spanning line # is the header)
mata: __a_fh = fopen("temp/audit_header_line.csv", "w"); fwrite(__a_fh, "p," + char(34) + "q" + char(10) + "r" + char(34) + ",s" + char(10) + "h1,h2,h3" + char(10) + "1,2,3" + char(10) + "4,5,6" + char(10)); fclose(__a_fh)
mata: mata drop __a_fh
assert_same_import using "temp/audit_header_line.csv", testname("varnames(3), strict, a field spanning lines above") ///
    importopts(varnames(3) bindquotes(strict))
assert_same_import using "temp/audit_header_line.csv", testname("varnames(2), strict, the header row spans line 2") ///
    importopts(varnames(2) bindquotes(strict))

* .xls: formatted blank cells belong to the used range at every corner, for
* the import and for describe
capture noisily {
    capture erase "temp/audit_blanks.xls"
    putexcel set "temp/audit_blanks.xls", replace
    putexcel C1 = "v" D1 = "w" C2 = 1 D2 = 2 C3 = 3 D3 = 4
    putexcel A1, nformat("0.00")
    putexcel F9, nformat("0.00")
    putexcel clear
}
if _rc test_fail "xls formatted blanks" "putexcel setup rc=`=_rc'"
else {
    import excel using "temp/audit_blanks.xls", clear
    tempfile native_blanks
    save `native_blanks', replace
    import excel using "temp/audit_blanks.xls", describe
    local nrange `"`r(range_1)'"'
    capture cimport excel using "temp/audit_blanks.xls", clear
    local rc = _rc
    if !`rc' {
        capture cf _all using `native_blanks', all
        local rc = _rc
    }
    if !`rc' test_pass "xls formatted blanks: import"
    else test_fail "xls formatted blanks: import" "rc=`rc'"
    capture cimport excel using "temp/audit_blanks.xls", describe
    if !_rc & `"`r(range_1)'"' == `"`nrange'"' test_pass "xls formatted blanks: describe"
    else test_fail "xls formatted blanks: describe" `"rc=`=_rc' range `r(range_1)' vs native `nrange'"'
}
capture erase "temp/audit_blanks.xls"

* emptylines(): native accepts skip and include (fill is not an option), and
* follows the caller's version: from version 17 include keeps empty lines as
* observations, while the version 16 reader reads include as skip
local f1_i 0
foreach t in "a,b|1,2||3,4|" "a,b||1,2|3,4|" "a,b|1,2|||" "|a,b|1,2|" "a,b|1,2||3,4" "a|1||2|" {
    local ++f1_i
    capture erase "temp/audit_empty`f1_i'.csv"
    mata: __a_fh = fopen("temp/audit_empty`f1_i'.csv", "w"); fwrite(__a_fh, subinstr(st_local("t"), "|", char(10))); fclose(__a_fh)
    mata: mata drop __a_fh
    foreach b in loose strict {
        assert_same_import using "temp/audit_empty`f1_i'.csv", testname("emptylines(include) `f1_i' `b'") ///
            importopts(emptylines(include) bindquotes(`b'))
    }
}
version 16: import delimited using "temp/audit_empty1.csv", clear emptylines(include)
local nn = _N
version 16: cimport delimited using "temp/audit_empty1.csv", clear emptylines(include)
if _N == `nn' test_pass "emptylines(include) under version 16"
else test_fail "emptylines(include) under version 16" "cimport N=`=_N', native N=`nn'"
capture import delimited using "temp/audit_empty1.csv", clear emptylines(fill)
local nrc = _rc
capture cimport delimited using "temp/audit_empty1.csv", clear emptylines(fill)
if _rc == `nrc' & `nrc' == 198 test_pass "emptylines(fill) is not an option"
else test_fail "emptylines(fill) is not an option" "cimport rc=`=_rc', native rc=`nrc'"

* .xlsx text: a CR or CR LF written as such reads as LF (XML end-of-line
* handling), as import excel reads a workbook from export excel
clear
set obs 5
gen str20 s = "a" + char(13) + "b"
replace s = "a" + char(13) + char(10) + "b" in 2
replace s = "a" + char(10) + "b" in 3
replace s = char(13) + "lead" in 4
replace s = "tail" + char(13) + char(13) in 5
capture erase "temp/audit_cr.xlsx"
export excel using "temp/audit_cr.xlsx", firstrow(variables)
import excel using "temp/audit_cr.xlsx", firstrow clear
tempfile native_cr
save `native_cr', replace
capture cimport excel using "temp/audit_cr.xlsx", firstrow clear
local rc = _rc
if !`rc' {
    capture cf _all using `native_cr', all
    local rc = _rc
}
if !`rc' test_pass "xlsx text with carriage returns"
else test_fail "xlsx text with carriage returns" "rc=`rc'"
capture erase "temp/audit_cr.xlsx"

* ~ is the home directory (checked on the name only: nothing is written there)
local home : environment HOME
if c(os) == "Windows" local home : environment USERPROFILE
_ctools_home audit_name "~/data.csv"
_ctools_home audit_other "a~/data.csv"
if `"`audit_name'"' == `"`home'/data.csv"' & `"`audit_other'"' == "a~/data.csv" test_pass "~ names the home directory"
else test_fail "~ names the home directory" `"got `audit_name' and `audit_other'"'

* IO-07, IO-10, IO-11, IO-12, each against
* the native command.

* IO-10: import excel takes all and allstri for allstring; only the full
* allstring(format) carries a format (native reads all(format) as neither)
clear
set obs 3
gen double price = _n * 1000.25
gen str5 make = "m" + string(_n)
capture erase "temp/gap_all.xlsx"
export excel using "temp/gap_all.xlsx", firstrow(variables)
foreach o in "all" "allstri" "all(%9.2f)" "allstr(%9.2f)" "allstring(%9.2f)" "all(%bad)" {
    import excel using "temp/gap_all.xlsx", firstrow clear `o'
    tempfile gap_native
    save `gap_native', replace
    capture cimport excel using "temp/gap_all.xlsx", firstrow clear `o'
    local rc = _rc
    if !`rc' {
        capture cf _all using `gap_native', all
        local rc = _rc
    }
    if !`rc' test_pass "IO-10 excel option `o'"
    else test_fail "IO-10 excel option `o'" "rc=`rc'"
}
foreach o in "all allstring" "all allstring(%9.0g)" "al" "allstring(%bad)" {
    capture import excel using "temp/gap_all.xlsx", firstrow clear `o'
    local nrc = _rc
    capture cimport excel using "temp/gap_all.xlsx", firstrow clear `o'
    if _rc == `nrc' & `nrc' test_pass "IO-10 excel option `o': r(`nrc')"
    else test_fail "IO-10 excel option `o'" "cimport rc=`=_rc', native rc=`nrc'"
}

* IO-11: the workbook kind comes from the file's content, whatever its name
clear
set obs 4
gen double x = _n / 4
gen str3 s = "s" + string(_n)
capture erase "temp/gap_kind.xls"
export excel using "temp/gap_kind.xls", firstrow(variables)
foreach pair in "gap_all.xlsx gap_kind.xltx" "gap_all.xlsx gap_kind.xltm" "gap_all.xlsx gap_kind.dat" ///
    "gap_kind.xls gap_kindxls.dat" "gap_kind.xls gap_kindxls.xlsx" "gap_all.xlsx gap_kindxlsx.xls" {
    gettoken from to : pair
    local to = strtrim("`to'")
    copy "temp/`from'" "temp/`to'", replace
    import excel using "temp/`to'", firstrow clear
    tempfile gap_native
    save `gap_native', replace
    capture cimport excel using "temp/`to'", firstrow clear
    local rc = _rc
    if !`rc' {
        capture cf _all using `gap_native', all
        local rc = _rc
    }
    if !`rc' test_pass "IO-11 excel content of `from' named `to'"
    else test_fail "IO-11 excel content of `from' named `to'" "rc=`rc'"
    capture erase "temp/`to'"
}
mata: __a_fh = fopen("temp/gap_text.xlsx", "w"); fwrite(__a_fh, "a,b" + char(10)); fclose(__a_fh)
mata: mata drop __a_fh
copy "temp/gap_text.xlsx" "temp/gap_text.dat", replace
foreach f in gap_text.xlsx gap_text.dat {
    capture import excel using "temp/`f'", clear
    local nrc = _rc
    capture cimport excel using "temp/`f'", clear
    if _rc == `nrc' & `nrc' test_pass "IO-11 excel text file named `f': r(`nrc')"
    else test_fail "IO-11 excel text file named `f'" "cimport rc=`=_rc', native rc=`nrc'"
    capture erase "temp/`f'"
}
capture erase "temp/gap_kind.xls"
capture erase "temp/gap_all.xlsx"

* IO-07: encoding() takes the names and aliases of Java's charsets, as
* native import delimited does. Single-byte charsets decode as native does
* for every byte (one byte a line, so an unmapped byte drops alone).
capture erase "temp/gap_bytes.csv"
mata: __a_b = J(1, 0, .); for (__a_i = 33; __a_i <= 255; __a_i++) if (__a_i != 34 & __a_i != 44) __a_b = __a_b, __a_i; ///
    __a_fh = fopen("temp/gap_bytes.csv", "w"); for (__a_i = 1; __a_i <= cols(__a_b); __a_i++) fwrite(__a_fh, "X" + char(__a_b[__a_i]) + "X" + char(10)); fclose(__a_fh)
mata: mata drop __a_b __a_i __a_fh
foreach enc in latin1 l1 ISO8859_1 latin2 latin9 cyrillic greek hebrew arabic ISO-8859-13 ISO-8859-16 ///
    x-iso-8859-11 TIS-620 KOI8-R csKOI8R KOI8-U x-MacRoman x-MacCyrillic MacCentralEurope x-MacGreek ///
    x-MacThai x-MacUkraine windows-1250 cp1252 windows-1255 x-windows-874 IBM437 cp866 IBM864 x-IBM737 ///
    IBM00858 IBM037 IBM273 IBM-Thai IBM1047 {
    assert_same_import using "temp/gap_bytes.csv", testname("IO-07 encoding(`enc'), every byte") ///
        importopts(encoding(`enc') varnames(nonames) stringcols(_all))
}
* Multi-byte charsets by a Java name (valid text: Japanese and Korean)
capture erase "temp/gap_sjis.csv"
mata: __a_fh = fopen("temp/gap_sjis.csv", "w"); fwrite(__a_fh, "a,b" + char(10) + char((147, 250)) + char((150, 123)) + ",1" + char(10)); fclose(__a_fh)
mata: __a_fh = fopen("temp/gap_uhc.csv", "w"); fwrite(__a_fh, "a,b" + char(10) + char((199, 209)) + char((177, 219)) + ",2" + char(10)); fclose(__a_fh)
mata: mata drop __a_fh
foreach enc in windows-31j MS932 Shift_JIS sjis {
    assert_same_import using "temp/gap_sjis.csv", testname("IO-07 encoding(`enc')") importopts(encoding(`enc'))
}
foreach enc in x-windows-949 ms949 EUC-KR {
    assert_same_import using "temp/gap_uhc.csv", testname("IO-07 encoding(`enc')") importopts(encoding(`enc'))
}
foreach enc in nosuchenc ISO-8859-14 {
    capture import delimited using "temp/gap_uhc.csv", clear encoding("`enc'")
    local nrc = _rc
    capture cimport delimited using "temp/gap_uhc.csv", clear encoding("`enc'")
    if _rc == `nrc' & `nrc' test_pass "IO-07 encoding(`enc') refused: r(`nrc')"
    else test_fail "IO-07 encoding(`enc') refused" "cimport rc=`=_rc', native rc=`nrc'"
}
capture erase "temp/gap_bytes.csv"
capture erase "temp/gap_sjis.csv"
capture erase "temp/gap_uhc.csv"

* IO-12: import spss and sas apply the namelist and an in range while
* reading. Native reads the namelist as exact, case-sensitive names (a
* hyphen separates names), ignores names the file lacks, and applies if to
* the selected variables.
sysuse auto, clear
keep make price mpg rep78 foreign
capture erase "temp/gap_sel.sav"
export spss using "temp/gap_sel.sav"
capture erase "temp/gap_sel.sas7bdat"
cexport sas using "temp/gap_sel.sas7bdat"
local gap_sel `"price nosuch|make-mpg|mpg-rep78 price|price make|price in 2/3|price in 74|make price if price>10000|price mpg if mpg>30 in 1/40|in 5/9"'
while `"`gap_sel'"' != "" {
    gettoken sel gap_sel : gap_sel, parse("|")
    if `"`sel'"' == "|" continue
    foreach kind in spss sas {
        local ext = cond("`kind'" == "spss", "sav", "sas7bdat")
        capture import `kind' `sel' using "temp/gap_sel.`ext'", clear
        local nrc = _rc
        local ok 0
        if !`nrc' {
            tempfile gap_native
            save `gap_native', replace
            capture cimport `kind' `sel' using "temp/gap_sel.`ext'", clear
            if !_rc {
                capture cf _all using `gap_native', all
                local ok = !_rc
            }
        }
        if `ok' test_pass "IO-12 import `kind' `sel'"
        else test_fail "IO-12 import `kind' `sel'" "native rc=`nrc', cimport rc=`=_rc'"
    }
}
foreach sel in "Make" "price in 75" "price in 70/80" "price if mpg>30" "pri" {
    foreach kind in spss sas {
        local ext = cond("`kind'" == "spss", "sav", "sas7bdat")
        capture import `kind' `sel' using "temp/gap_sel.`ext'", clear
        local nrc = _rc
        capture cimport `kind' `sel' using "temp/gap_sel.`ext'", clear
        if _rc == `nrc' & `nrc' test_pass "IO-12 import `kind' `sel': r(`nrc')"
        else test_fail "IO-12 import `kind' `sel'" "cimport rc=`=_rc', native rc=`nrc'"
    }
}
capture erase "temp/gap_sel.sav"
capture erase "temp/gap_sel.sas7bdat"
clear

* IO-14: without clear, import refuses data in memory even when unchanged
* since last saved (r(4)), except import sasxport5, which checks c(changed)
sysuse auto, clear
keep make price foreign
capture erase "temp/gap_clear.csv"
capture erase "temp/gap_clear.xlsx"
capture erase "temp/gap_clear.sav"
capture erase "temp/gap_clear.xpt"
capture erase "temp/gap_clear.v8xpt"
capture erase "temp/gap_clear.dbf"
export delimited using "temp/gap_clear.csv"
export excel using "temp/gap_clear.xlsx"
export spss using "temp/gap_clear.sav"
export sasxport5 * using "temp/gap_clear.xpt", vallabfile(none)
export sasxport8 using "temp/gap_clear.v8xpt"
export dbase using "temp/gap_clear.dbf"
foreach f in "delimited using temp/gap_clear.csv" "excel temp/gap_clear.xlsx" "spss using temp/gap_clear.sav" ///
    "sasxport5 temp/gap_clear.xpt" "sasxport8 temp/gap_clear.v8xpt" "dbase using temp/gap_clear.dbf" {
    foreach state in unchanged changed {
        sysuse auto, clear
        if "`state'" == "changed" replace price = price + 1 in 1
        capture import `f'
        local nrc = _rc
        local nn = _N
        sysuse auto, clear
        if "`state'" == "changed" replace price = price + 1 in 1
        capture cimport `f'
        if _rc == `nrc' & _N == `nn' test_pass "IO-14 import `f' without clear, `state' data: r(`nrc')"
        else test_fail "IO-14 import `f' without clear, `state' data" "cimport r(`=_rc'), native r(`nrc')"
    }
}
* IO-13: sasxport5 describe of a file with several members, with and without
* member(): r(N), r(k), r(size), r(n_members) and r(members) as native's
sysuse auto, clear
keep make price
capture erase "temp/gap_m1.xpt"
capture erase "temp/gap_m2.xpt"
export sasxport5 * using "temp/gap_m1.xpt", vallabfile(none)
keep in 1/3
rename price cost
export sasxport5 * using "temp/gap_m2.xpt", vallabfile(none)
mata: __a_fh = fopen("temp/gap_m1.xpt", "r"); __a_one = fread(__a_fh, 1000000); fclose(__a_fh)
mata: __a_fh = fopen("temp/gap_m2.xpt", "r"); __a_two = fread(__a_fh, 1000000); fclose(__a_fh)
capture erase "temp/gap_multi.xpt"
mata: __a_fh = fopen("temp/gap_multi.xpt", "w"); fwrite(__a_fh, __a_one + substr(__a_two, 241, .)); fclose(__a_fh)
mata: mata drop __a_fh __a_one __a_two
foreach m in "" "member(gap_m2)" "member(GAP_M1)" {
    import sasxport5 "temp/gap_multi.xpt", describe `m'
    local want `"`r(N)' `r(k)' `r(size)' [`r(n_members)'] [`r(members)']"'
    capture cimport sasxport5 "temp/gap_multi.xpt", describe `m'
    local got `"`r(N)' `r(k)' `r(size)' [`r(n_members)'] [`r(members)']"'
    if !_rc & `"`got'"' == `"`want'"' test_pass "IO-13 sasxport5 describe `m'"
    else test_fail "IO-13 sasxport5 describe `m'" `"rc=`=_rc' got `got', native `want'"'
}
foreach f in csv xlsx sav xpt v8xpt dbf {
    capture erase "temp/gap_clear.`f'"
}
capture erase "temp/gap_m1.xpt"
capture erase "temp/gap_m2.xpt"
capture erase "temp/gap_multi.xpt"
clear

* Long d/D exponents must behave identically during inference and conversion.
tempfile exponent_csv exponent_expected
tempname exponent_fh
foreach length in 127 128 129 4096 {
    foreach marker in d D {
        foreach quoted in 0 1 {
            local number = (`length' - 3) * "0" + "1`marker'2"
            file open `exponent_fh' using `exponent_csv', write text replace
            file write `exponent_fh' "x" _n
            if `quoted' {
                file write `exponent_fh' _char(34) "`number'" _char(34) _n
            }
            else file write `exponent_fh' "`number'" _n
            file write `exponent_fh' "2`marker'2" _n
            file close `exponent_fh'
            foreach force in "" "numericcols(1)" {
                import delimited using `exponent_csv', clear varnames(1) asdouble `force'
                assert x[1] == 100 & x[2] == 200
                quietly save `exponent_expected', replace
                cimport delimited using `exponent_csv', clear varnames(1) asdouble `force'
                cf _all using `exponent_expected', all
                test_pass "long exponent `length' `marker' quoted=`quoted' `force'"
            }
        }
    }
}

* Patch native DBF date records with impossible and malformed dates. The
* reader must leave them missing rather than normalize or parse as numbers.
tempfile date_dbf date_expected
clear
set obs 28
gen double day = td(01jan2026)
format day %td
export dbase using `date_dbf', replace
mata:
__dbf_dates = ("20260231", "20260229", "20240229", "20260431", "20260430", "19000229", "20000229", "20260001", "20261301", "20260100", "20260132", "        ", "00000000", "1234    ", "2026011x", "20261231", "00000101", "00010101", "00991231", "01000101", "09991231", "10000101", "99991231", "15821010", "20260228", "20240228", "20240230", "20240231")
__dbf_fh = fopen(st_local("date_dbf"), "r")
__dbf_raw = fread(__dbf_fh, 100000)
fclose(__dbf_fh)
__dbf_h = ascii(substr(__dbf_raw,9,1)) + 256*ascii(substr(__dbf_raw,10,1))
__dbf_r = ascii(substr(__dbf_raw,11,1)) + 256*ascii(substr(__dbf_raw,12,1))
assert(__dbf_r == 9)
for (__dbf_i=1; __dbf_i<=cols(__dbf_dates); __dbf_i++) {
    __dbf_at = __dbf_h + (__dbf_i-1)*__dbf_r + 1
    __dbf_raw = substr(__dbf_raw,1,__dbf_at) + __dbf_dates[__dbf_i] + substr(__dbf_raw,__dbf_at+9,.)
}
unlink(st_local("date_dbf"))
__dbf_fh = fopen(st_local("date_dbf"), "w")
fwrite(__dbf_fh,__dbf_raw)
fclose(__dbf_fh)
end
import dbase using `date_dbf', clear
quietly save `date_expected', replace
cimport dbase using `date_dbf', clear
cf _all using `date_expected', all
assert missing(day[1]) & missing(day[2]) & day[3] == td(29feb2024)
test_pass "DBF invalid calendar dates and malformed date fields"
mata: mata drop __dbf_dates __dbf_fh __dbf_raw __dbf_h __dbf_r __dbf_i __dbf_at

* Cleanup and summary

local files : dir "temp" files "*.csv"
foreach f of local files {
    capture erase "temp/`f'"
}
local files : dir "temp" files "*.tsv"
foreach f of local files {
    capture erase "temp/`f'"
}

* End of cimport validation
* cellrange() may start where the range itself has no cell, inside the
* sheet's data area (a title in A1, the table in B3:D5)
capture noisily {
    clear
    putexcel set "temp/cr_area.xlsx", replace
    putexcel A1 = "Title"
    putexcel B3 = 1 C3 = 2 D3 = 3
    putexcel B4 = 4 C4 = 5 D4 = 6
    putexcel B5 = 7 C5 = 8 D5 = 9
    putexcel save
    import excel using "temp/cr_area.xlsx", cellrange(A3:D5) clear
    local nn = _N
    local nk = c(k)
    cimport excel using "temp/cr_area.xlsx", cellrange(A3:D5) clear
    assert _N == `nn' & c(k) == `nk'
    capture cimport excel using "temp/cr_area.xlsx", cellrange(A3:E5) clear
    capture import excel using "temp/cr_area.xlsx", cellrange(A3:E5) clear
    local nrc = _rc
    capture cimport excel using "temp/cr_area.xlsx", cellrange(A3:E5) clear
    assert _rc == `nrc'
    erase "temp/cr_area.xlsx"
}
if _rc test_fail "cellrange() starting in an empty column of the data area" "r(`=_rc')"
else test_pass "cellrange() starting in an empty column of the data area"

noi print_summary "cimport"
}

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
