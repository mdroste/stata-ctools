* cexport: named cases share this file, each do-call has its own local scope.
gettoken __case 0 : 0
macro shift
if "`__case'" == "" local __case "cexport"

if "`__case'" == "cexport" {
* validate_cexport.do
* Comprehensive validation tests for cexport delimited vs export delimited
* Tests all export options: delimiter, novarnames, quote, nolabel, if/in
* VERIFICATION: Exports both CSVs, imports them back into Stata, and compares:
* - First attempts cf _all for byte-for-byte comparison
* - Falls back to ABSOLUTE tolerance-based comparison (1e-7)
* to handle floating point precision differences in CSV formatting
* - String variables must match exactly
* - Reports max difference even when tests pass (if tolerance check was needed)

* Load setup (works from project root or validation dir)
do "validation/support/validate_setup.do"

* Single numeric column: compare every CSV cell, including the exact missing
* token. Numeric formatting may differ, but must retain seven significant digits.
capture program drop _cexport_numeric_cells
program define _cexport_numeric_cells
    args reference candidate
    tempname a b
    file open `a' using `"`reference'"', read text
    file open `b' using `"`candidate'"', read text
    file read `a' left
    file read `b' right
    assert `"`left'"' == `"`right'"'
    while 1 {
        file read `a' left
        local eof_a = r(eof)
        file read `b' right
        assert r(eof)==`eof_a'
        if `eof_a' continue, break
        local x = real(`"`left'"')
        local y = real(`"`right'"')
        if missing(`x') | missing(`y') | `x'==0 {
            assert `"`left'"' == `"`right'"'
        }
        else assert abs((`x'-`y')/`x')<=1e-7
    }
    file close `a'
    file close `b'
end

mata:
/* These fixtures have no embedded line breaks. Compare exact record bytes;
   _fget removes the host's LF/CRLF terminator, which differs on Windows. */
real scalar _cexport_same_records(string scalar ref, string scalar got)
{
    real scalar fa, fb, same
    string matrix a, b
    fa=fopen(ref,"r"); fb=fopen(got,"r"); same=1
    while (1) {
        a=_fget(fa); b=_fget(fb)
        if (!rows(a) | !rows(b)) {
            same=(rows(a)==rows(b))
            break
        }
        if (a!=b) {
            same=0
            break
        }
    }
    fclose(fa); fclose(fb)
    return(same)
}
end

capture mkdir "temp"

quietly {

noi di as text "Running validation tests for cexport..."

* SECTION 1: Plugin check
print_section "Plugin Check"

sysuse auto, clear
capture cexport delimited using "temp/test.csv", replace
if _rc != 0 {
    test_fail "cexport plugin load" "returned error `=_rc'"
    print_summary "cexport"
    exit 1
}
test_pass "cexport plugin loads and runs"

* SECTION 2: Basic comma-delimited export
print_section "Basic Comma-Delimited Export"

sysuse auto, clear
benchmark_export, testname("basic export")

* SECTION 3: Tab delimiter
print_section "Tab Delimiter"

sysuse auto, clear
benchmark_export, testname("tab delimiter") exportopts(delimiter(tab)) importopts(delimiters(tab))

* SECTION 4: Semicolon delimiter
print_section "Semicolon Delimiter"

sysuse auto, clear
benchmark_export, testname("semicolon delimiter") exportopts(delimiter(";")) importopts(delimiters(";"))

* SECTION 5: novarnames option
print_section "novarnames Option"

sysuse auto, clear
benchmark_export, testname("novarnames") exportopts(novarnames) importopts(varnames(nonames))

* SECTION 6: quote option
print_section "quote Option"

sysuse auto, clear
benchmark_export, testname("quote option")  exportopts(quote)

* SECTION 7: nolabel option
print_section "nolabel Option"

sysuse auto, clear
benchmark_export, testname("with labels")

sysuse auto, clear
benchmark_export, testname("nolabel") exportopts(nolabel)

* SECTION 8: Variable selection
print_section "Variable Selection"

sysuse auto, clear
benchmark_export make price mpg, testname("variable selection (3 vars)")

* SECTION 9: if condition
print_section "if Condition"

sysuse auto, clear
benchmark_export, testname("if foreign==1") ifcond(foreign == 1)

sysuse auto, clear
benchmark_export, testname("if price>10000") ifcond(price > 10000)

* SECTION 10: in condition
print_section "in Condition"

sysuse auto, clear
benchmark_export, testname("in 1/20") incond(1/20)

sysuse auto, clear
benchmark_export, testname("in 30/50") incond(30/50)

* SECTION 11: Combined if and in
print_section "Combined if and in"

sysuse auto, clear
benchmark_export, testname("if and in combined") ifcond(price > 5000) incond(1/50)

* SECTION 12: Census dataset
print_section "Census Dataset"

sysuse census, clear
benchmark_export, testname("census")

* SECTION 13: Large dataset export
print_section "Large Dataset Export"

clear
set seed 12345
set obs 50000
gen id = _n
gen group = runiformint(1, 100)
gen x = runiform()
gen y = rnormal()
gen str20 label = "item" + string(runiformint(1, 1000))

benchmark_export, testname("large dataset (50K)")

* SECTION 14: Panel data (nlswork)
print_section "Panel Data (nlswork)"

ctools_fixture nlswork, clear
keep in 1/10000

benchmark_export, testname("panel data")

* SECTION 15: verbose option
print_section "verbose Option"

sysuse auto, clear

capture cexport delimited using "temp/test.csv", verbose replace
if _rc == 0 test_pass "verbose option accepted"
else test_fail "verbose option" "returned error `=_rc'"

* SECTION 16: replace behavior
print_section "replace Behavior"

sysuse auto, clear
cexport delimited using "temp/repl.csv", replace

capture cexport delimited using "temp/repl.csv"
if _rc != 0 test_pass "without replace: fails for existing file"
else test_fail "without replace" "should fail"

capture cexport delimited using "temp/repl.csv", replace
if _rc == 0 test_pass "with replace: overwrites file"
else test_fail "with replace" "failed"

* SECTION 17: Edge cases - Basic
print_section "Edge Cases - Basic"

* Single observation
clear
set obs 1
gen x = 42
gen str5 s = "test"
benchmark_export, testname("single observation")

* Single variable
clear
set obs 100
gen x = runiform()
benchmark_export x, testname("single variable")

* String with commas
clear
input id str40 name
1 "Smith, John"
2 "Doe, Jane"
3 "Regular Name"
end
benchmark_export, testname("strings with commas")

* SECTION: Pathological Data - Empty/Minimal Datasets
print_section "Pathological - Empty/Minimal Datasets"

* Empty dataset (0 observations)
clear
set obs 1
gen x = .
gen str10 s = ""
drop in 1

* Compare empty dataset behavior with Stata's export delimited
capture export delimited using "temp/empty_dataset_stata.csv", replace
local stata_rc = _rc
capture cexport delimited using "temp/empty_dataset.csv", replace
local cexport_rc = _rc
if `stata_rc' == `cexport_rc' test_pass "empty dataset (0 obs) - matches Stata behavior"
else test_fail "empty dataset" "cexport rc=`cexport_rc' but Stata rc=`stata_rc'"

* Single observation, single variable
clear
set obs 1
gen x = 1
benchmark_export, testname("1x1 dataset")

* Single observation, many variables
clear
set obs 1
forvalues i = 1/20 {
    gen v`i' = `i'
}
benchmark_export, testname("1 obs, 20 vars")

* Many observations, single variable
clear
set obs 1000
gen x = _n
benchmark_export, testname("1000 obs, 1 var")

* Two observations
clear
set obs 2
gen x = _n
gen str10 s = "row" + string(_n)
benchmark_export, testname("2 observations")

* SECTION: Pathological Data - Missing Value Patterns
print_section "Pathological - Missing Value Patterns"

* All missing numeric
clear
set obs 100
gen x = .
gen y = .
gen z = .
benchmark_export, testname("all missing numeric")

* All missing string (empty)
clear
set obs 50
gen str20 s1 = ""
gen str20 s2 = ""
benchmark_export, testname("all empty strings")

* First column all missing
clear
set obs 20
gen missing_col = .
gen value = _n
gen str10 name = "item" + string(_n)
benchmark_export, testname("first column all missing")

* Last column all missing
clear
set obs 20
gen id = _n
gen value = runiform()
gen missing_col = .
benchmark_export, testname("last column all missing")

* Middle column all missing
clear
set obs 20
gen id = _n
gen empty_middle = .
gen value = runiform()
benchmark_export, testname("middle column all missing")

* First row all missing
clear
set obs 20
gen x = _n
gen y = _n * 2
gen z = _n * 3
replace x = . in 1
replace y = . in 1
replace z = . in 1
benchmark_export, testname("first row all missing")

* Last row all missing
clear
set obs 20
gen x = _n
gen y = _n * 2
gen z = _n * 3
replace x = . in 20
replace y = . in 20
replace z = . in 20
benchmark_export, testname("last row all missing")

* Alternating missing pattern
clear
set obs 20
gen x = _n
gen y = _n * 2
gen z = _n * 3
forvalues i = 1(2)20 {
    replace y = . in `i'
}
benchmark_export, testname("alternating missing")

* Checkerboard missing pattern
clear
set obs 10
gen a = _n
gen b = _n * 2
gen c = _n * 3
gen d = _n * 4
forvalues i = 1(2)10 {
    replace a = . in `i'
    replace c = . in `i'
}
forvalues i = 2(2)10 {
    replace b = . in `i'
    replace d = . in `i'
}
benchmark_export, testname("checkerboard missing")

* Sparse data (mostly missing)
clear
set obs 100
gen x = .
gen y = .
gen z = .
forvalues i = 1(5)100 {
    replace x = `i' in `i'
}
forvalues i = 3(7)100 {
    replace y = `i' in `i'
}
forvalues i = 1(11)100 {
    replace z = `i' in `i'
}
benchmark_export, testname("sparse data (mostly missing)")

* Extended missing values - compare with Stata's behavior
clear
set obs 28
gen x = .
forvalues j=1/26 {
    local letter = char(96+`j')
    replace x = .`letter' in `j'
}
replace x = 100 in 28
capture noisily {
    export delimited using "temp/ext_missing_stata.csv", replace
    cexport delimited using "temp/ext_missing.csv", replace
    _cexport_numeric_cells "temp/ext_missing_stata.csv" "temp/ext_missing.csv"
}
if !_rc test_pass "extended missing CSV cells (.a-.z) match native"
else test_fail "extended missing CSV cells" "r(`=_rc')"

* SECTION: Pathological Data - String Edge Cases
print_section "Pathological - String Edge Cases"

* Empty strings
clear
set obs 10
gen id = _n
gen str20 name = ""
benchmark_export, testname("empty strings")

* Very long strings
clear
set obs 5
gen id = _n
gen str244 long_text = "a" * 200
benchmark_export, testname("very long strings (200 chars)")

* Maximum string length
clear
set obs 3
gen id = _n
gen strL very_long = "x" * 1000
benchmark_export, testname("strL very long (1000 chars)")

* Strings with special characters
clear
input id str50 text
1 "Tab	here"
2 "Quote""here"
3 "Comma,here"
4 "Semi;colon"
5 "New
line"
end
benchmark_export, testname("strings with special chars")

* Strings with leading/trailing spaces
clear
input id str20 name
1 " leading"
2 "trailing "
3 " both "
4 "   lots   "
end
benchmark_export, testname("strings with spaces")

* Numeric-looking strings (leading zeros)
clear
input id str10 zipcode str15 phone
1 "01234" "555-123-4567"
2 "00501" "800-555-0000"
3 "90210" "123-456-7890"
end
benchmark_export, testname("numeric-looking strings")

* Mixed string and numeric
clear
set obs 10
gen id = _n
gen double value = runiform() * 1000
gen str30 category = "cat_" + string(mod(_n, 5))
gen byte flag = mod(_n, 2)
benchmark_export, testname("mixed string and numeric")

* Unicode characters (basic Latin extended)
clear
input id str50 name
1 "Jose Garcia"
2 "Francois Muller"
3 "Soren Jensen"
4 "Cafe Creme"
end
benchmark_export, testname("basic Latin extended chars")

* SECTION: Pathological Data - Numeric Edge Cases
print_section "Pathological - Numeric Edge Cases"

* Zero values
clear
set obs 10
gen x = 0
gen y = 0.0
gen double z = 0.00000000
benchmark_export, testname("all zeros")

* Negative zeros
clear
set obs 5
gen double x = -0.0
gen y = 0
benchmark_export, testname("negative zero")

* Very small numbers
clear
set obs 5
gen double tiny = 1e-300
replace tiny = 1e-100 in 2
replace tiny = 1e-50 in 3
replace tiny = 0.0000001 in 4
replace tiny = 0 in 5
benchmark_export, testname("very small numbers")

* Very large numbers
clear
set obs 5
gen double huge = 1e300
replace huge = 1e100 in 2
replace huge = 1e50 in 3
replace huge = 999999999 in 4
replace huge = 0 in 5
benchmark_export, testname("very large numbers")

* Extreme numeric range - compare behavior with Stata's export delimited
clear
set obs 6
gen double extreme = .
replace extreme = 8e307 in 1
replace extreme = -8e307 in 2
replace extreme = 1e-308 in 3
replace extreme = -1e-308 in 4
replace extreme = 0 in 5
replace extreme = . in 6
capture noisily {
    export delimited using "temp/extreme_range_stata.csv", replace
    cexport delimited using "temp/extreme_range.csv", replace
    _cexport_numeric_cells "temp/extreme_range_stata.csv" "temp/extreme_range.csv"
}
if !_rc test_pass "extreme numeric CSV cells match native"
else test_fail "extreme numeric CSV cells" "r(`=_rc')"

* All numeric types
clear
set obs 20
gen byte b = mod(_n, 128) - 64
gen int i = _n * 100 - 1000
gen long l = _n * 100000
gen float f = runiform() - 0.5
gen double d = runiform() * 1e10 - 5e9
benchmark_export, testname("all numeric types (byte/int/long/float/double)")

* Integers only
clear
set obs 100
gen long id = _n
gen int value = _n * 10
gen byte small = mod(_n, 100)
benchmark_export, testname("integers only")

* Floats with many decimal places
clear
set obs 10
gen double precise = runiform()
format precise %20.15f
benchmark_export, testname("floats with many decimals")

* Scientific notation range
clear
set obs 8
gen double sci = .
replace sci = 1.23e10 in 1
replace sci = -4.56e-10 in 2
replace sci = 7.89e0 in 3
replace sci = 1e1 in 4
replace sci = 1e-1 in 5
replace sci = 0 in 6
replace sci = . in 7
replace sci = -0 in 8
benchmark_export, testname("scientific notation values")

* SECTION: Pathological Data - Dimensions
print_section "Pathological - Dimensions"

* Very wide (many columns)
clear
set obs 10
forvalues i = 1/20 {
    gen v`i' = runiform()
}
benchmark_export, testname("very wide (20 columns)")

* Very deep (many rows)
clear
set obs 100000
gen id = _n
gen value = runiform()
benchmark_export, testname("very deep (100K rows)")

* Square dataset
clear
set obs 50
forvalues i = 1/10 {
    gen v`i' = runiform()
}
benchmark_export, testname("square dataset (50x10)")

* SECTION: Pathological Data - Data Patterns
print_section "Pathological - Data Patterns"

* All same value (numeric)
clear
set obs 100
gen x = 42
gen y = 42
gen z = 42
benchmark_export, testname("all same numeric value")

* All same value (string)
clear
set obs 100
gen str10 s = "constant"
benchmark_export, testname("all same string value")

* Monotonic increasing
clear
set obs 100
gen x = _n
gen y = _n * 2
gen z = _n * 3
benchmark_export, testname("monotonic increasing")

* Monotonic decreasing
clear
set obs 100
gen x = 100 - _n
gen y = 200 - _n * 2
benchmark_export, testname("monotonic decreasing")

* Alternating pattern
clear
set obs 100
gen x = mod(_n, 2)
gen y = 1 - mod(_n, 2)
benchmark_export, testname("alternating 0/1 pattern")

* Repeating sequence
clear
set obs 100
gen x = mod(_n - 1, 5) + 1
gen str5 s = "cat" + string(mod(_n - 1, 3) + 1)
benchmark_export, testname("repeating sequence")

* Random with seed (reproducible)
clear
set seed 12345
set obs 100
gen x = runiform()
gen y = rnormal()
gen z = runiformint(1, 100)
benchmark_export, testname("random with seed")

* SECTION: Option Combinations
print_section "Option Combinations"

* quote + tab delimiter
sysuse auto, clear
benchmark_export, testname("quote + tab") exportopts(quote delimiter(tab)) importopts(delimiters(tab))

* novarnames + semicolon
sysuse auto, clear
benchmark_export, testname("novarnames + semicolon") exportopts(novarnames delimiter(";")) importopts(varnames(nonames) delimiters(";"))

* quote + nolabel
sysuse auto, clear
benchmark_export, testname("quote + nolabel") exportopts(quote nolabel)

* All options combined
sysuse auto, clear
benchmark_export make price mpg, testname("varlist + if + quote + nolabel") ifcond(price > 5000) exportopts(quote nolabel)

* SECTION: Date Formatting (datafmt and datestring)
print_section "Date Formatting (datafmt/datestring)"

* Create test data with various date formats
clear
set obs 10
gen id = _n

* Daily date (%td)
gen daily_date = mdy(1, _n, 2024)
format daily_date %td

* Datetime (%tc)
gen datetime = clock("2024-01-0" + string(_n) + " 12:30:45", "YMDhms")
format datetime %tc

* Weekly date (%tw)
gen weekly_date = yw(2024, _n)
format weekly_date %tw

* Monthly date (%tm)
gen monthly_date = ym(2024, _n)
format monthly_date %tm

* Quarterly date (%tq)
gen quarterly_date = yq(2024, mod(_n-1, 4) + 1)
format quarterly_date %tq

* Yearly date (%ty)
gen yearly_date = 2020 + _n
format yearly_date %ty

* Non-date numeric (should not be affected by datafmt)
gen value = _n * 100.5

* String variable (should not be affected)
gen str20 label = "item" + string(_n)

tempfile date_testdata
save `date_testdata', replace

* Test 1: datafmt option - basic daily date
use `date_testdata', clear
benchmark_export id daily_date value, testname("datafmt: daily date") exportopts(datafmt)

* Test 2: datafmt option - datetime
use `date_testdata', clear
benchmark_export id datetime value, testname("datafmt: datetime") exportopts(datafmt)

* Test 3: datafmt option - weekly date
use `date_testdata', clear
benchmark_export id weekly_date value, testname("datafmt: weekly date") exportopts(datafmt)

* Test 4: datafmt option - monthly date
use `date_testdata', clear
benchmark_export id monthly_date value, testname("datafmt: monthly date") exportopts(datafmt)

* Test 5: datafmt option - quarterly date
use `date_testdata', clear
benchmark_export id quarterly_date value, testname("datafmt: quarterly date") exportopts(datafmt)

* Test 6: datafmt option - yearly date
use `date_testdata', clear
benchmark_export id yearly_date value, testname("datafmt: yearly date") exportopts(datafmt)

* Test 7: datafmt option - all date types together
use `date_testdata', clear
benchmark_export, testname("datafmt: all date types") exportopts(datafmt)

* Test 8: datestring with custom format (ISO 8601) - cexport-specific option
* Note: Stata's export delimited doesn't have datestring(), so we test cexport alone
use `date_testdata', clear
capture cexport delimited id daily_date value using "temp/datestring_iso.csv", datestring("%tdCCYY-NN-DD") replace
if _rc == 0 {
    * Verify the output contains ISO-formatted dates
    import delimited using "temp/datestring_iso.csv", clear
    capture confirm string variable daily_date
    if _rc == 0 {
        * Check if first date looks like ISO format (starts with year)
        local firstval = daily_date[1]
        if substr("`firstval'", 1, 4) == "2024" test_pass "datestring: ISO format"
        else test_fail "datestring: ISO format" "date not in ISO format: `firstval'"
    }
    else {
        test_fail "datestring: ISO format" "daily_date should be string"
    }
}
else {
    test_fail "datestring: ISO format" "cexport failed with rc=`=_rc'"
}

* Test 9: datestring with different format (US format)
use `date_testdata', clear
capture cexport delimited id daily_date value using "temp/datestring_us.csv", datestring("%tdNN/DD/CCYY") replace
if _rc == 0 {
    import delimited using "temp/datestring_us.csv", clear
    capture confirm string variable daily_date
    if _rc == 0 {
        local firstval = daily_date[1]
        if strpos("`firstval'", "/") > 0 test_pass "datestring: US format"
        else test_fail "datestring: US format" "date not in US format: `firstval'"
    }
    else {
        test_fail "datestring: US format" "daily_date should be string"
    }
}
else {
    test_fail "datestring: US format" "cexport failed with rc=`=_rc'"
}

* Test 10: datestring with datetime
use `date_testdata', clear
capture cexport delimited id datetime value using "temp/datestring_datetime.csv", datestring("%tcCCYY-NN-DD!THH:MM:SS") replace
if _rc == 0 {
    import delimited using "temp/datestring_datetime.csv", clear
    capture confirm string variable datetime
    if _rc == 0 {
        local firstval = datetime[1]
        if strpos("`firstval'", "T") > 0 test_pass "datestring: datetime ISO"
        else test_fail "datestring: datetime ISO" "datetime not in ISO format: `firstval'"
    }
    else {
        test_fail "datestring: datetime ISO" "datetime should be string"
    }
}
else {
    test_fail "datestring: datetime ISO" "cexport failed with rc=`=_rc'"
}

* Test 11: datafmt combined with value labels
clear
set obs 5
gen id = _n
gen daily_date = mdy(6, _n, 2024)
format daily_date %td
gen category = mod(_n, 2) + 1
label define cat_lbl 1 "Type A" 2 "Type B"
label values category cat_lbl
benchmark_export, testname("datafmt with value labels") exportopts(datafmt)

* Test 12: datafmt combined with if condition
use `date_testdata', clear
benchmark_export, testname("datafmt with if condition") exportopts(datafmt) ifcond(id <= 5)

* Test 13: datafmt combined with in condition
use `date_testdata', clear
benchmark_export, testname("datafmt with in range") exportopts(datafmt) incond(3/8)

* Test 14: datafmt combined with quote option
use `date_testdata', clear
benchmark_export, testname("datafmt with quote") exportopts(datafmt quote)

* Test 15: datafmt combined with tab delimiter
use `date_testdata', clear
benchmark_export, testname("datafmt with tab delimiter") exportopts(datafmt delimiter(tab)) importopts(delimiters(tab))

* Test 16: datestring with missing dates (cexport-specific)
* Compare cexport datestring behavior against Stata's datafmt export for missing dates
clear
set obs 10
gen id = _n
gen daily_date = mdy(1, _n, 2024)
replace daily_date = . if mod(_n, 3) == 0
format daily_date %td
gen value = _n * 10
tempfile missing_dates_data
save `missing_dates_data'

* First: export with Stata's export delimited using datafmt to see how Stata handles missing dates
use `missing_dates_data', clear
export delimited using "temp/datestring_missing_stata.csv", datafmt replace
import delimited using "temp/datestring_missing_stata.csv", clear
* Count missing date values in Stata's export
capture confirm string variable daily_date
if _rc == 0 {
    count if daily_date == "" | missing(daily_date)
}
else {
    count if missing(daily_date)
}
local stata_n_missing = r(N)

* Now: export with cexport datestring
use `missing_dates_data', clear
capture cexport delimited using "temp/datestring_missing.csv", datestring("%tdCCYY-NN-DD") replace
if _rc == 0 {
    import delimited using "temp/datestring_missing.csv", clear
    * Count missing date values in cexport's output
    capture confirm string variable daily_date
    if _rc == 0 {
        count if daily_date == "" | missing(daily_date)
    }
    else {
        count if missing(daily_date)
    }
    local cexport_n_missing = r(N)

    * Both should agree on how many missing dates there are
    if `cexport_n_missing' == `stata_n_missing' test_pass "datestring with missing dates (matches Stata: `stata_n_missing' missing)"
    else test_fail "datestring with missing dates" "cexport has `cexport_n_missing' missing but Stata has `stata_n_missing' missing"
}
else {
    test_fail "datestring with missing dates" "cexport failed with rc=`=_rc'"
}
capture erase "temp/datestring_missing_stata.csv"

* Test 17: Negative format prefix (%-t)
clear
set obs 5
gen id = _n
gen daily_date = mdy(1, _n, 2024)
format daily_date %-td
benchmark_export, testname("datafmt: negative format (%-td)") exportopts(datafmt)

* Test 18: Real-world dataset with dates (nlswork)
* Note: We only test the date variable since datafmt affects all numeric formatting
* and cexport doesn't implement full numeric display format support (only dates)
capture ctools_fixture nlswork, clear
if _rc == 0 {
    keep in 1/1000
    keep idcode year
    * Create a date variable from year
    gen interview_date = mdy(6, 15, year)
    format interview_date %td
    benchmark_export, testname("datafmt: nlswork with dates") exportopts(datafmt)
}
else {
    test_fail "required fixture: nlswork" "dataset could not be loaded"
}

* SECTION 18: Missing values
print_section "Missing Values"

clear
set obs 10
gen x = _n
replace x = . if mod(_n, 3) == 0
gen str10 s = "val" + string(_n)
replace s = "" if mod(_n, 4) == 0

benchmark_export, testname("missing values - basic")

* Mixed missing patterns
clear
set obs 20
gen id = _n
gen x = _n
gen y = _n * 2
gen z = _n * 3
replace x = . if mod(_n, 2) == 0
replace y = . if mod(_n, 3) == 0
replace z = . if mod(_n, 5) == 0
benchmark_export, testname("mixed missing patterns")

* First and last values missing
clear
set obs 10
gen x = _n
replace x = . in 1
replace x = . in 10
benchmark_export, testname("first and last missing")

* Consecutive missing values
clear
set obs 10
gen x = _n
replace x = . in 3/6
benchmark_export, testname("consecutive missing (rows 3-6)")

* SECTION 19: Numeric precision
print_section "Numeric Precision"

clear
set obs 100
gen double precise = runiform() * 1e10
gen float approx = runiform()
gen long bigint = runiformint(1, 2147483647)
gen byte tinyint = runiformint(-127, 127)

benchmark_export, testname("numeric precision")

* SECTION 20: Special characters in strings
print_section "Special Characters"

clear
input id str50 text
1 "Normal text"
2 "Text with tabs	here"
3 "Text with newlines here"
4 "Text with ""quotes"""
end

benchmark_export, testname("special characters")

* SECTION: Large Dataset Tests
print_section "Large Datasets"

* 10K rows export - full comparison
clear
set seed 12345
set obs 10000
gen id = _n
gen value = runiform()
gen str20 name = "item_" + string(_n)

benchmark_export, testname("10K rows export")

* 50K rows - full comparison
clear
set seed 54321
set obs 50000
gen id = _n
gen x = runiform()
gen y = runiform()

benchmark_export, testname("50K rows export")

* Many columns (20) - full comparison
clear
set seed 11111
set obs 1000
forvalues i = 1/20 {
    gen var`i' = runiform()
}

benchmark_export, testname("20 columns export")

* SECTION: Pathological Data (Original)
print_section "Pathological Data"

* All missing values
clear
set obs 100
gen x = .
gen y = .
gen z = .

capture cexport delimited using "temp/all_missing.csv", replace
if _rc == 0 test_pass "all missing values"
else test_fail "all missing" "rc=`=_rc'"

* Empty strings
clear
set obs 50
gen str20 name = ""
gen value = _n

capture cexport delimited using "temp/empty_strings.csv", replace
if _rc == 0 test_pass "empty strings"
else test_fail "empty strings" "rc=`=_rc'"

* Single column
clear
set obs 100
gen only_col = runiform()

capture cexport delimited using "temp/single_col.csv", replace
if _rc == 0 test_pass "single column"
else test_fail "single column" "rc=`=_rc'"

* Single row
clear
set obs 1
gen a = 1
gen b = 2
gen c = 3

capture cexport delimited using "temp/single_row.csv", replace
if _rc == 0 test_pass "single row"
else test_fail "single row" "rc=`=_rc'"

* Very long strings
clear
set obs 10
gen str244 long_text = "a" * 200

capture cexport delimited using "temp/long_strings.csv", replace
if _rc == 0 test_pass "long strings (200 chars)"
else test_fail "long strings" "rc=`=_rc'"

* Extreme numeric values
clear
set obs 5
gen double extreme = .
replace extreme = 1e308 in 1
replace extreme = -1e308 in 2
replace extreme = 1e-308 in 3
replace extreme = 0 in 4
replace extreme = . in 5

capture cexport delimited using "temp/extreme_nums.csv", replace
if _rc == 0 test_pass "extreme numeric values"
else test_fail "extreme nums" "rc=`=_rc'"

* SECTION: Additional Pathological - Comparison Tests
print_section "Pathological Comparison Tests"

* All missing vs Stata
clear
set obs 50
gen x = .
gen y = .
benchmark_export, testname("all missing matches Stata")

* Empty strings vs Stata
clear
set obs 30
gen str20 s = ""
gen id = _n
benchmark_export, testname("empty strings match Stata")

* Mixed empty and non-empty strings
clear
set obs 20
gen id = _n
gen str20 name = ""
replace name = "filled" if mod(_n, 3) == 0
benchmark_export, testname("mixed empty/filled strings")

* Strings with only whitespace vs Stata
clear
input id str20 name
1 " "
2 "  "
3 "   "
4 "normal"
end
benchmark_export, testname("whitespace-only strings")

* Extreme values vs Stata
clear
set obs 8
gen double x = .
replace x = 1e100 in 1
replace x = -1e100 in 2
replace x = 1e-100 in 3
replace x = -1e-100 in 4
replace x = 0 in 5
replace x = -0 in 6
replace x = . in 7
replace x = 999999999 in 8
benchmark_export, testname("extreme values match Stata")

* Very long strings vs Stata
clear
set obs 5
gen id = _n
gen str244 text = "x" * 200
benchmark_export, testname("long strings match Stata")

* Single column vs Stata
clear
set obs 50
gen x = runiform()
benchmark_export, testname("single column matches Stata")

* Single row vs Stata
clear
set obs 1
gen a = 1
gen b = 2
gen c = 3
gen d = 4
gen e = 5
benchmark_export, testname("single row matches Stata")

* Many columns vs Stata
clear
set obs 10
forvalues i = 1/30 {
    gen v`i' = runiform()
}
benchmark_export, testname("30 columns matches Stata")

* SECTION: Real-World Datasets
print_section "Real-World Datasets"

* auto dataset
sysuse auto, clear
benchmark_export, testname("auto dataset full")

* auto dataset subsets
sysuse auto, clear
benchmark_export make price mpg weight, testname("auto: select variables")

sysuse auto, clear
benchmark_export, testname("auto: domestic only") ifcond(foreign == 0)

sysuse auto, clear
benchmark_export, testname("auto: first 20 rows") incond(1/20)

* census dataset
sysuse census, clear
benchmark_export, testname("census dataset")

* census subsets
sysuse census, clear
benchmark_export state pop, testname("census: state and pop only")

* nlswork dataset
ctools_fixture nlswork, clear
capture cexport delimited using "temp/nlswork.csv", replace
if _rc == 0 test_pass "nlswork dataset export"
else test_fail "nlswork" "rc=`=_rc'"

* nlswork first 5000 rows (benchmark comparison)
ctools_fixture nlswork, clear
keep in 1/5000
benchmark_export, testname("nlswork: first 5K rows")

* lifeexp dataset
ctools_fixture lifeexp, clear
benchmark_export, testname("lifeexp dataset")

* voter dataset
capture ctools_fixture voter, clear
if _rc == 0 {
    benchmark_export, testname("voter dataset")
}
else {
    test_fail "required fixture: voter" "dataset could not be loaded"
}

* bplong dataset (repeated measures)
capture ctools_fixture bplong, clear
if _rc == 0 {
    benchmark_export, testname("bplong (repeated measures)")
}
else {
    test_fail "required fixture: bplong" "dataset could not be loaded"
}

* cancer dataset (survival)
capture ctools_fixture cancer, clear
if _rc == 0 {
    benchmark_export, testname("cancer (survival data)")
}
else {
    test_fail "required fixture: cancer" "dataset could not be loaded"
}

* SECTION: Synthetic Datasets for Testing
print_section "Synthetic Test Datasets"

* Panel data structure
clear
set obs 500
gen id = ceil(_n / 5)
bysort id: gen time = _n
gen value = runiform()
gen str10 grp = "g" + string(mod(id, 4))
benchmark_export, testname("panel structure (100 ids x 5 times)")

* Survey-like data
clear
set obs 200
gen respondent_id = _n
gen age = runiformint(18, 85)
gen str10 gender = cond(runiform() < 0.5, "Male", "Female")
gen income = runiformint(20000, 200000)
gen satisfaction = runiformint(1, 5)
benchmark_export, testname("survey-like data")

* Cross-sectional data
clear
set obs 100
gen firm_id = _n
gen revenue = runiform() * 1000000
gen employees = runiformint(10, 1000)
benchmark_export, testname("cross-sectional firm data")

* Healthcare data
clear
set obs 500
gen patient_id = _n
gen age = runiformint(1, 95)
gen str10 gender = cond(runiform() < 0.5, "M", "F")
gen bmi = rnormal(25, 5)
replace bmi = . if runiform() < 0.05
gen systolic = rnormal(120, 15)
gen diastolic = rnormal(80, 10)
gen str30 diagnosis = cond(runiform() < 0.3, "Hypertension", cond(runiform() < 0.5, "Diabetes", cond(runiform() < 0.7, "None", "")))
benchmark_export, testname("healthcare patient data")

* E-commerce data
clear
set obs 1000
gen order_id = _n
gen customer_id = runiformint(1, 200)
gen product_id = runiformint(1, 50)
gen quantity = runiformint(1, 10)
gen unit_price = round(runiform() * 100, 0.01)
gen total = quantity * unit_price
gen str20 status = cond(runiform() < 0.7, "Completed", cond(runiform() < 0.9, "Pending", "Cancelled"))
benchmark_export, testname("e-commerce order data")

* Education data
clear
set obs 500
gen student_id = _n
gen str30 name = "Student_" + string(_n)
gen gpa = round(runiform() * 3 + 1, 0.01)
gen credits = runiformint(0, 120)
gen str20 major = cond(runiform() < 0.2, "Computer Science", cond(runiform() < 0.4, "Business", cond(runiform() < 0.6, "Engineering", cond(runiform() < 0.8, "Biology", "Arts"))))
gen year = runiformint(1, 4)
benchmark_export, testname("education student data")

* SECTION: Comparison Tests
print_section "Comparison with export delimited"

* Basic comparison
sysuse auto, clear
export delimited using "temp/compare_stata.csv", replace
cexport delimited using "temp/compare_cexport.csv", replace

* Compare file sizes (should be similar)
capture file open f1 using "temp/compare_stata.csv", read
local rc1 = _rc
capture file open f2 using "temp/compare_cexport.csv", read
local rc2 = _rc
capture file close f1
capture file close f2
if `rc1' == 0 & `rc2' == 0 test_pass "comparison files created"
else test_fail "comparison files" "file open errors: stata_rc=`rc1' cexport_rc=`rc2'"

* Round-trip test: export then import
clear
set obs 100
gen id = _n
gen value = runiform()
gen str20 name = "test_" + string(_n)
tempfile original
save `original'

cexport delimited using "temp/roundtrip.csv", replace
import delimited using "temp/roundtrip.csv", clear
local imported_N = _N

if `imported_N' == 100 test_pass "round-trip export/import"
else test_fail "round-trip" "wrong N"

* SECTION: Edge Cases
print_section "Edge Cases"

* Variable names with underscores
clear
set obs 10
gen my_var_name = _n
gen another_var = runiform()

capture cexport delimited using "temp/underscores.csv", replace
if _rc == 0 test_pass "variable names with underscores"
else test_fail "underscores" "rc=`=_rc'"

* Numeric-looking strings
clear
set obs 5
gen str10 numstr = string(_n * 100)

capture cexport delimited using "temp/numstr.csv", replace
if _rc == 0 test_pass "numeric-looking strings"
else test_fail "numstr" "rc=`=_rc'"

* Mixed types
clear
set obs 20
gen byte b = mod(_n, 128)
gen int i = _n * 100
gen long l = _n * 10000
gen float f = runiform()
gen double d = runiform() * 1e10
gen str20 s = "text_" + string(_n)

capture cexport delimited using "temp/mixed_types.csv", replace
if _rc == 0 test_pass "mixed variable types"
else test_fail "mixed types" "rc=`=_rc'"

* SECTION: Excel Export Tests
print_section "Excel Export Tests"

* Helper: benchmark_export_excel - Export with both methods and compare
capture program drop benchmark_export_excel
program define benchmark_export_excel
    syntax, testname(string) [EXPORTopts(string)]

    * Export with Stata's export excel
    capture export excel using "temp/stata_export.xlsx", `exportopts' replace
    if _rc != 0 {
        test_fail "`testname'" "Stata export excel failed with rc=`=_rc'"
        exit
    }
    local stata_n = _N
    local stata_k = c(k)

    * Export with cexport excel
    capture cexport excel using "temp/cexport_export.xlsx", `exportopts' replace
    if _rc != 0 {
        test_fail "`testname'" "cexport excel failed with rc=`=_rc'"
        exit
    }

    * Re-import Stata output
    clear
    capture import excel using "temp/stata_export.xlsx", firstrow clear
    if _rc != 0 {
        test_fail "`testname'" "Failed to re-import Stata export"
        exit
    }
    local reimport_stata_n = _N
    local reimport_stata_k = c(k)
    tempfile stata_reimport
    quietly save `stata_reimport', replace

    * Re-import cexport output
    clear
    capture import excel using "temp/cexport_export.xlsx", firstrow clear
    if _rc != 0 {
        test_fail "`testname'" "Failed to re-import cexport output"
        exit
    }
    local reimport_cexport_n = _N
    local reimport_cexport_k = c(k)

    * Check dimensions match
    if `reimport_stata_n' != `reimport_cexport_n' | `reimport_stata_k' != `reimport_cexport_k' {
        test_fail "`testname'" "dimensions differ: Stata N=`reimport_stata_n' K=`reimport_stata_k', cexport N=`reimport_cexport_n' K=`reimport_cexport_k'"
        exit
    }

    * Rename variables for positional comparison
    quietly ds
    local cexport_vars `r(varlist)'
    local i = 1
    foreach v of local cexport_vars {
        quietly rename `v' __cmp_v`i'
        local i = `i' + 1
    }
    tempfile cexport_reimport
    quietly save `cexport_reimport', replace

    use `stata_reimport', clear
    quietly ds
    local stata_vars `r(varlist)'
    local i = 1
    foreach v of local stata_vars {
        quietly rename `v' __cmp_v`i'
        local i = `i' + 1
    }

    * Compare data
    capture cf _all using `cexport_reimport'
    if _rc == 0 test_pass "`testname'"
    else test_fail "`testname'" "cf _all comparison failed - data not identical"

    * Clean up temp files
    capture erase "temp/stata_export.xlsx"
    capture erase "temp/cexport_export.xlsx"
end

* Helper: cexport_excel_test - Test cexport excel standalone
capture program drop cexport_excel_test
program define cexport_excel_test
    syntax, testname(string) [EXPORTopts(string) expectn(integer 0) expectk(integer 0)]

    capture cexport excel using "temp/test_export.xlsx", `exportopts' firstrow(variables) replace
    if _rc != 0 {
        test_fail "`testname'" "rc=`=_rc'"
        exit
    }

    * Re-import and check
    local orig_n = _N
    local orig_k = c(k)

    clear
    capture import excel using "temp/test_export.xlsx", firstrow clear
    if _rc != 0 {
        test_fail "`testname'" "Failed to re-import"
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

    * Clean up
    capture erase "temp/test_export.xlsx"

    test_pass "`testname'"
end

* Create test data for Excel export
clear
set obs 5
gen id = _n
gen str10 name = ""
replace name = "Alpha" in 1
replace name = "Beta" in 2
replace name = "Gamma" in 3
replace name = "Delta" in 4
replace name = "Epsilon" in 5
gen double value = _n * 100.5
gen byte category = mod(_n, 3) + 1
tempfile excel_basic_data
save `excel_basic_data', replace

* Data with missing values
clear
set obs 5
gen id = _n
gen double x = _n * 10
replace x = . in 2
replace x = . in 4
gen str10 y = ""
replace y = "A" in 1
replace y = "" in 2
replace y = "C" in 3
replace y = "" in 4
replace y = "E" in 5
tempfile excel_missing_data
save `excel_missing_data', replace

* Data with value labels
clear
set obs 4
gen id = _n
gen status = mod(_n, 2) + 1
label define status_lbl 1 "Active" 2 "Inactive"
label values status status_lbl
tempfile excel_labeled_data
save `excel_labeled_data', replace

* Data with various numeric types
clear
set obs 3
gen byte b = _n * 10
gen int i = _n * 1000
gen long l = _n * 100000
gen float f = _n + 0.5
gen double d = _n + 0.123456789
tempfile excel_numeric_data
save `excel_numeric_data', replace

* Basic Excel export tests
use `excel_basic_data', clear
benchmark_export_excel, testname("Excel basic export") exportopts(firstrow(variables))

* Export without firstrow
use `excel_basic_data', clear
cexport excel using "temp/excel_nofirstrow.xlsx", firstrow(nonames) replace
clear
import excel using "temp/excel_nofirstrow.xlsx", clear
if _N == 5 test_pass "Excel export without firstrow"
else test_fail "Excel export without firstrow" "expected N=5, got N=`=_N'"
capture erase "temp/excel_nofirstrow.xlsx"

* Export with sheet name
use `excel_basic_data', clear
cexport_excel_test, testname("Excel export with sheet name") exportopts(sheet("TestData")) expectn(5) expectk(4)

* Variable selection
use `excel_basic_data', clear
cexport excel id name using "temp/excel_varsel.xlsx", firstrow(variables) replace
clear
import excel using "temp/excel_varsel.xlsx", firstrow clear
if _N == 5 & c(k) == 2 test_pass "Excel export selected variables"
else test_fail "Excel export selected variables" "expected N=5 K=2, got N=`=_N' K=`=c(k)'"
capture erase "temp/excel_varsel.xlsx"

* Type handling tests
use `excel_numeric_data', clear
benchmark_export_excel, testname("Excel numeric types export") exportopts(firstrow(variables))

use `excel_missing_data', clear
benchmark_export_excel, testname("Excel missing values export") exportopts(firstrow(variables))

* Value label tests
use `excel_labeled_data', clear
cexport excel using "temp/excel_labeled.xlsx", firstrow(variables) replace
clear
import excel using "temp/excel_labeled.xlsx", firstrow clear
capture confirm string variable status
if _rc == 0 test_pass "Excel export with value labels"
else test_fail "Excel export with value labels" "status should be string with labels"
capture erase "temp/excel_labeled.xlsx"

use `excel_labeled_data', clear
cexport excel using "temp/excel_nolabel.xlsx", firstrow(variables) nolabel replace
clear
import excel using "temp/excel_nolabel.xlsx", firstrow clear
capture confirm numeric variable status
if _rc == 0 test_pass "Excel export with nolabel option"
else test_fail "Excel export with nolabel option" "status should be numeric with nolabel"
capture erase "temp/excel_nolabel.xlsx"

* If/in tests
use `excel_basic_data', clear
cexport excel using "temp/excel_iftest.xlsx" if id <= 3, firstrow(variables) replace
clear
import excel using "temp/excel_iftest.xlsx", firstrow clear
if _N == 3 test_pass "Excel export with if condition"
else test_fail "Excel export with if condition" "expected N=3, got N=`=_N'"
capture erase "temp/excel_iftest.xlsx"

use `excel_basic_data', clear
cexport excel using "temp/excel_intest.xlsx" in 2/4, firstrow(variables) replace
clear
import excel using "temp/excel_intest.xlsx", firstrow clear
if _N == 3 test_pass "Excel export with in range"
else test_fail "Excel export with in range" "expected N=3, got N=`=_N'"
capture erase "temp/excel_intest.xlsx"

* Error handling tests
use `excel_basic_data', clear
cexport excel using "temp/excel_exists_test.xlsx", firstrow(variables) replace
capture cexport excel using "temp/excel_exists_test.xlsx"
if _rc != 0 test_pass "Excel file exists error"
else test_fail "Excel file exists error" "should have returned error"
capture erase "temp/excel_exists_test.xlsx"

use `excel_basic_data', clear
capture export excel using "temp/native_wrong.csv", firstrow(variables) replace
local native_rc=_rc
capture erase "temp/wrong.csv.xlsx"
capture cexport excel using "temp/wrong.csv", firstrow(variables) replace
local c_rc=_rc
* As native: the name is kept (an .xlsx workbook named wrong.csv)
capture confirm file "temp/native_wrong.csv"
local n_kept = !_rc
capture confirm file "temp/wrong.csv.xlsx"
local c_renamed = !_rc
capture confirm file "temp/wrong.csv"
if `c_rc' == `native_rc' & `native_rc' == 0 & !_rc & `n_kept' & !`c_renamed' {
    test_pass "Excel non-Excel extension kept like native"
}
else test_fail "Excel extension resolution" "native rc=`native_rc', cexport rc=`c_rc'"
capture erase "temp/native_wrong.csv"
capture erase "temp/wrong.csv"
capture erase "temp/native_wrong.csv.xlsx"
capture erase "temp/wrong.csv.xlsx"

* Clean up Excel temp files
capture erase "temp/stata_export.xlsx"
capture erase "temp/cexport_export.xlsx"
capture erase "temp/test_export.xlsx"

* SECTION: Excel Export - New Options (cell, missing, keepcellfmt)
print_section "Excel Export - New Options"

* Test cell() option - starting cell offset
use `excel_basic_data', clear
cexport excel using "temp/excel_cell_b5.xlsx", firstrow(variables) cell(B5) replace
clear
import excel using "temp/excel_cell_b5.xlsx", clear
* When imported, data should be in columns B-E starting at row 5
* Check that column A is empty and row 1-4 are empty
capture confirm variable A
if _rc != 0 {
    test_pass "Excel cell(B5) - column A empty"
}
else {
    * Column A exists - check if it's all missing
    count if !missing(A)
    if r(N) == 0 test_pass "Excel cell(B5) - column A all missing"
    else test_fail "Excel cell(B5)" "column A should be empty"
}
capture erase "temp/excel_cell_b5.xlsx"

* Test cell() with various references
use `excel_basic_data', clear
foreach cellref in A1 Z1 AA1 C10 {
    capture cexport excel id name using "temp/excel_cell_`cellref'.xlsx", firstrow(variables) cell(`cellref') replace
    if _rc == 0 test_pass "Excel cell(`cellref') accepted"
    else test_fail "Excel cell(`cellref')" "rc=`=_rc'"
    capture erase "temp/excel_cell_`cellref'.xlsx"
}

* Test missing() option - replacement value for missing data
use `excel_missing_data', clear
cexport excel using "temp/excel_missing_na.xlsx", firstrow(variables) missing("NA") replace
clear
import excel using "temp/excel_missing_na.xlsx", firstrow clear
* Check that missing values are now "NA" strings
capture confirm string variable x
if _rc == 0 {
    count if x == "NA"
    if r(N) == 2 test_pass "Excel missing(NA) - numeric missing replaced"
    else test_fail "Excel missing(NA)" "expected 2 NA values, got `r(N)'"
}
else {
    test_fail "Excel missing(NA)" "x should be string with NA values"
}
capture erase "temp/excel_missing_na.xlsx"

* Test missing(".") option
use `excel_missing_data', clear
cexport excel using "temp/excel_missing_dot.xlsx", firstrow(variables) missing(".") replace
clear
import excel using "temp/excel_missing_dot.xlsx", firstrow clear
capture confirm string variable x
if _rc == 0 {
    count if x == "."
    if r(N) == 2 test_pass "Excel missing(.) - periods for missing"
    else test_fail "Excel missing(.)" "expected 2 period values, got `r(N)'"
}
else {
    test_fail "Excel missing(.)" "x should be string with . values"
}
capture erase "temp/excel_missing_dot.xlsx"

* Test missing("") option - explicit empty string
use `excel_missing_data', clear
cexport excel using "temp/excel_missing_empty.xlsx", firstrow(variables) missing("") replace
clear
import excel using "temp/excel_missing_empty.xlsx", firstrow clear
* Empty string missing values - should result in empty cells
if _N == 5 test_pass "Excel missing('') - empty string replacement"
else test_fail "Excel missing('')" "expected N=5, got N=`=_N'"
capture erase "temp/excel_missing_empty.xlsx"

* Test keepcellfmt option - preserves styles from existing file
use `excel_basic_data', clear
* First create a file
cexport excel using "temp/excel_keepfmt.xlsx", firstrow(variables) replace
* Then update it with keepcellfmt
cexport excel id name value using "temp/excel_keepfmt.xlsx", firstrow(variables) keepcellfmt replace
clear
import excel using "temp/excel_keepfmt.xlsx", firstrow clear
if _N == 5 & c(k) == 3 test_pass "Excel keepcellfmt - file updated"
else test_fail "Excel keepcellfmt" "expected N=5 K=3, got N=`=_N' K=`=c(k)'"
capture erase "temp/excel_keepfmt.xlsx"

* Compare every read-back value at the requested Excel location. A nonempty
* sheet alone does not establish that cell(), missing(), or the update worked.
capture program drop assert_excel_readback
program define assert_excel_readback
    syntax [varlist] using/, TESTname(string) [CELLrange(string) MISSING(string)]
    preserve
    keep `varlist'
    quietly ds, has(type numeric)
    foreach v in `r(varlist)' {
        tempvar wasmissing
        gen byte `wasmissing' = missing(`v')
        tostring `v', replace force format(%18.0g)
        replace `v' = "`missing'" if `wasmissing'
        drop `wasmissing'
    }
    tempfile expected actual
    quietly save "`expected'"
    local rangeopt
    if "`cellrange'" != "" local rangeopt cellrange(`cellrange')
    import excel using "`using'", firstrow allstring `rangeopt' clear
    quietly save "`actual'"
    assert_data_equal "`expected'" "`actual'" "`testname'"
    restore
end

* Test combination: cell() + missing()
use `excel_missing_data', clear
cexport excel using "temp/excel_combo.xlsx", firstrow(variables) cell(C3) missing("N/A") replace
use `excel_missing_data', clear
assert_excel_readback using "temp/excel_combo.xlsx", cellrange(C3:E8) missing("N/A") ///
    testname("Excel cell() + missing(): exact location and values")
capture erase "temp/excel_combo.xlsx"

* Test combination: cell() + keepcellfmt
use `excel_basic_data', clear
cexport excel using "temp/excel_combo2.xlsx", firstrow(variables) replace
use `excel_missing_data', clear
cexport excel using "temp/excel_combo2.xlsx", firstrow(variables) cell(F1) keepcellfmt replace
use `excel_missing_data', clear
assert_excel_readback using "temp/excel_combo2.xlsx", cellrange(F1:H6) ///
    testname("Excel cell() + keepcellfmt: exact updated values")
capture erase "temp/excel_combo2.xlsx"

* Test all three options together
use `excel_missing_data', clear
cexport excel using "temp/excel_allopts.xlsx", firstrow(variables) replace
cexport excel using "temp/excel_allopts.xlsx", firstrow(variables) cell(B2) missing("--") keepcellfmt replace
use `excel_missing_data', clear
assert_excel_readback using "temp/excel_allopts.xlsx", cellrange(B2:D7) missing("--") ///
    testname("Excel cell() + missing() + keepcellfmt: exact location and values")
capture erase "temp/excel_allopts.xlsx"

* Test with real dataset (auto) and new options
sysuse auto, clear
replace price = . in 1/5
tempfile excel_auto_options
save `excel_auto_options'
cexport excel make price mpg using "temp/excel_auto_opts.xlsx", firstrow(variables) cell(B2) missing("N/A") replace
use `excel_auto_options', clear
assert_excel_readback make price mpg using "temp/excel_auto_opts.xlsx", cellrange(B2:D76) missing("N/A") ///
    testname("Excel auto dataset: exact location and missing replacements")
capture erase "temp/excel_auto_opts.xlsx"
program drop assert_excel_readback

* SECTION: Comprehensive Excel Export Round-Trip Tests
* These tests export with both Stata's export excel and cexport excel,
* re-import both files with import excel, and compare to ensure identical data.
print_section "Comprehensive Excel Export Round-Trip Tests"

* Enhanced helper: supports varlist, if/in conditions
* Always exports with firstrow(variables) and re-imports with firstrow
capture program drop benchmark_xlsx_export
program define benchmark_xlsx_export
    syntax [varlist], testname(string) [EXPORTopts(string) IFcond(string) INcond(string)]

    local ifin ""
    if "`ifcond'" != "" local ifin "`ifin' if `ifcond'"
    if "`incond'" != "" local ifin "`ifin' in `incond'"

    * Export with Stata's export excel
    if "`varlist'" != "" {
        capture export excel `varlist' using "temp/__s_xlsx.xlsx" `ifin', `exportopts' replace
    }
    else {
        capture export excel using "temp/__s_xlsx.xlsx" `ifin', `exportopts' replace
    }
    if _rc != 0 {
        test_fail "`testname'" "Stata export excel failed rc=`=_rc'"
        exit
    }

    * Export with cexport excel
    if "`varlist'" != "" {
        capture cexport excel `varlist' using "temp/__c_xlsx.xlsx" `ifin', `exportopts' replace
    }
    else {
        capture cexport excel using "temp/__c_xlsx.xlsx" `ifin', `exportopts' replace
    }
    if _rc != 0 {
        test_fail "`testname'" "cexport excel failed rc=`=_rc'"
        exit
    }

    preserve

    * Re-import Stata's output
    import excel using "temp/__s_xlsx.xlsx", firstrow clear
    local sn = _N
    local sk = c(k)
    tempfile stata_ri
    quietly save `stata_ri', replace

    * Re-import cexport's output
    import excel using "temp/__c_xlsx.xlsx", firstrow clear
    local cn = _N
    local ck = c(k)

    if `sn' != `cn' | `sk' != `ck' {
        restore
        test_fail "`testname'" "dims differ: Stata N=`sn' K=`sk', cexport N=`cn' K=`ck'"
        capture erase "temp/__s_xlsx.xlsx"
        capture erase "temp/__c_xlsx.xlsx"
        exit
    }

    * Try exact comparison first
    quietly ds
    local cvars `r(varlist)'
    local nvars : word count `cvars'
    local i = 1
    foreach v of local cvars {
        quietly rename `v' __cmp_c`i'
        local i = `i' + 1
    }
    tempfile cexport_ri
    quietly save `cexport_ri', replace

    use `stata_ri', clear
    quietly ds
    local svars `r(varlist)'
    local i = 1
    foreach v of local svars {
        quietly rename `v' __cmp_s`i'
        local i = `i' + 1
    }

    gen long __row = _n
    quietly save `stata_ri', replace
    use `cexport_ri', clear
    gen long __row = _n
    merge 1:1 __row using `stata_ri', nogen

    * Compare each variable pair with tolerance fallback for numerics
    local all_match = 1
    local fail_reason ""
    local min_sigfigs = 99

    forvalues j = 1/`nvars' {
        capture confirm string variable __cmp_s`j'
        if _rc == 0 {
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

    restore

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

    capture erase "temp/__s_xlsx.xlsx"
    capture erase "temp/__c_xlsx.xlsx"
end

* --- Real-World Datasets ---

sysuse auto, clear
benchmark_xlsx_export, testname("xlsx export: auto full") exportopts(firstrow(variables))

sysuse auto, clear
benchmark_xlsx_export make price mpg weight, testname("xlsx export: auto select vars") exportopts(firstrow(variables))

sysuse auto, clear
benchmark_xlsx_export, testname("xlsx export: auto domestic") exportopts(firstrow(variables)) ifcond(foreign == 0)

sysuse auto, clear
benchmark_xlsx_export, testname("xlsx export: auto foreign") exportopts(firstrow(variables)) ifcond(foreign == 1)

sysuse auto, clear
benchmark_xlsx_export, testname("xlsx export: auto first 20") exportopts(firstrow(variables)) incond(1/20)

sysuse auto, clear
benchmark_xlsx_export, testname("xlsx export: auto if+in") exportopts(firstrow(variables)) ifcond(price > 5000) incond(1/50)

sysuse census, clear
benchmark_xlsx_export, testname("xlsx export: census full") exportopts(firstrow(variables))

sysuse census, clear
benchmark_xlsx_export state pop, testname("xlsx export: census select") exportopts(firstrow(variables))

capture ctools_fixture nlswork, clear
if _rc == 0 {
    keep in 1/2000
    benchmark_xlsx_export, testname("xlsx export: nlswork 2K") exportopts(firstrow(variables))
}
else {
    test_fail "required fixture: nlswork" "dataset could not be loaded"
}

capture ctools_fixture lifeexp, clear
if _rc == 0 {
    benchmark_xlsx_export, testname("xlsx export: lifeexp") exportopts(firstrow(variables))
}
else {
    test_fail "required fixture: lifeexp" "dataset could not be loaded"
}

capture ctools_fixture bplong, clear
if _rc == 0 {
    benchmark_xlsx_export, testname("xlsx export: bplong") exportopts(firstrow(variables))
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
benchmark_xlsx_export, testname("xlsx export: all numeric types") exportopts(firstrow(variables))

clear
set obs 100
gen long id = _n
gen int val = _n * 10
gen byte small = mod(_n, 100)
benchmark_xlsx_export, testname("xlsx export: integers only") exportopts(firstrow(variables))

clear
set obs 10
gen double precise = runiform()
format precise %20.15f
benchmark_xlsx_export, testname("xlsx export: double precision") exportopts(firstrow(variables))

clear
set obs 5
gen double tiny = 1e-300
replace tiny = 1e-100 in 2
replace tiny = 1e-50 in 3
replace tiny = 0.0000001 in 4
replace tiny = 0 in 5
benchmark_xlsx_export, testname("xlsx export: very small numbers") exportopts(firstrow(variables))

clear
set obs 5
gen double huge = 1e100
replace huge = 1e50 in 2
replace huge = 999999999 in 3
replace huge = 0 in 4
replace huge = -1e100 in 5
benchmark_xlsx_export, testname("xlsx export: very large numbers") exportopts(firstrow(variables))

clear
set obs 10
gen x = 0
gen y = 0.0
gen double z = 0.00000000
benchmark_xlsx_export, testname("xlsx export: all zeros") exportopts(firstrow(variables))

* --- Missing Value Patterns ---

clear
set obs 20
gen x = _n
gen y = _n * 2
gen z = _n * 3
replace x = . if mod(_n, 2) == 0
replace y = . if mod(_n, 3) == 0
replace z = . if mod(_n, 5) == 0
benchmark_xlsx_export, testname("xlsx export: mixed missing") exportopts(firstrow(variables))

clear
set obs 50
gen x = .
gen y = .
gen z = .
benchmark_xlsx_export, testname("xlsx export: all missing") exportopts(firstrow(variables))

clear
set obs 10
gen x = .
replace x = .a in 1
replace x = .b in 2
replace x = .c in 3
replace x = .z in 4
replace x = 100 in 5
benchmark_xlsx_export, testname("xlsx export: extended missing") exportopts(firstrow(variables))

clear
set obs 10
gen x = _n
replace x = . in 1
replace x = . in 10
benchmark_xlsx_export, testname("xlsx export: first+last missing") exportopts(firstrow(variables))

clear
set obs 10
gen x = _n
replace x = . in 3/6
benchmark_xlsx_export, testname("xlsx export: consecutive missing") exportopts(firstrow(variables))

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
benchmark_xlsx_export, testname("xlsx export: sparse data") exportopts(firstrow(variables))

* --- String Edge Cases ---

clear
set obs 10
gen id = _n
gen str20 name = "item_" + string(_n)
replace name = "" in 3
replace name = "" in 7
benchmark_xlsx_export, testname("xlsx export: strings with empties") exportopts(firstrow(variables))

clear
set obs 50
gen str20 s = ""
gen id = _n
benchmark_xlsx_export, testname("xlsx export: all empty strings") exportopts(firstrow(variables))

clear
set obs 5
gen id = _n
gen str244 long_text = "a" * 200
benchmark_xlsx_export, testname("xlsx export: long strings (200)") exportopts(firstrow(variables))

clear
input id str50 text
1 "Normal text"
2 "Comma, in text"
3 "Semi;colon here"
4 "Text with ""quotes"""
end
benchmark_xlsx_export, testname("xlsx export: special chars") exportopts(firstrow(variables))

clear
input id str20 name
1 " leading"
2 "trailing "
3 " both "
4 "normal"
end
benchmark_xlsx_export, testname("xlsx export: leading/trailing spaces") exportopts(firstrow(variables))

clear
input id str10 zipcode str15 phone
1 "01234" "555-123-4567"
2 "00501" "800-555-0000"
3 "90210" "123-456-7890"
end
benchmark_xlsx_export, testname("xlsx export: numeric-looking strings") exportopts(firstrow(variables))

* --- Mixed Types ---

clear
set obs 20
gen id = _n
gen double value = runiform() * 1000
gen str30 category = "cat_" + string(mod(_n, 5))
gen byte flag = mod(_n, 2)
benchmark_xlsx_export, testname("xlsx export: mixed types") exportopts(firstrow(variables))

* --- Value Labels ---

clear
set obs 10
gen id = _n
gen status = mod(_n, 3) + 1
label define xlbl_status 1 "Active" 2 "Pending" 3 "Inactive"
label values status xlbl_status
gen category = mod(_n, 2) + 1
label define xlbl_cat 1 "Type A" 2 "Type B"
label values category xlbl_cat
benchmark_xlsx_export, testname("xlsx export: value labels") exportopts(firstrow(variables))

clear
set obs 10
gen id = _n
gen status = mod(_n, 3) + 1
label define xlbl_st2 1 "Active" 2 "Pending" 3 "Inactive"
label values status xlbl_st2
benchmark_xlsx_export, testname("xlsx export: nolabel") exportopts(firstrow(variables) nolabel)

* --- Date Variables ---

clear
set obs 10
gen id = _n
gen daily = mdy(1, _n, 2024)
format daily %td
gen monthly = ym(2024, _n)
format monthly %tm
gen value = _n * 100
benchmark_xlsx_export, testname("xlsx export: date variables") exportopts(firstrow(variables))

clear
set obs 10
gen id = _n
gen daily = mdy(6, _n, 2024)
format daily %td
replace daily = . in 3
replace daily = . in 7
gen value = _n * 10
benchmark_xlsx_export, testname("xlsx export: dates with missing") exportopts(firstrow(variables))

* --- Dimension Edge Cases ---

clear
set obs 1
gen x = 42
gen str5 s = "test"
benchmark_xlsx_export, testname("xlsx export: single obs") exportopts(firstrow(variables))

clear
set obs 100
gen x = runiform()
benchmark_xlsx_export x, testname("xlsx export: single var") exportopts(firstrow(variables))

clear
set obs 2
gen x = _n
gen str10 s = "row" + string(_n)
benchmark_xlsx_export, testname("xlsx export: two obs") exportopts(firstrow(variables))

clear
set obs 1
forvalues i = 1/20 {
    gen v`i' = `i'
}
benchmark_xlsx_export, testname("xlsx export: 1 obs 20 vars") exportopts(firstrow(variables))

clear
set obs 10
forvalues i = 1/30 {
    gen v`i' = runiform()
}
benchmark_xlsx_export, testname("xlsx export: 30 columns") exportopts(firstrow(variables))

* --- Large Dataset ---

clear
set seed 12345
set obs 10000
gen id = _n
gen group = runiformint(1, 100)
gen x = runiform()
gen y = rnormal()
gen str20 label = "item" + string(runiformint(1, 1000))
benchmark_xlsx_export, testname("xlsx export: 10K rows") exportopts(firstrow(variables))

* --- Data Patterns ---

clear
set obs 100
gen x = 42
gen y = 42
benchmark_xlsx_export, testname("xlsx export: constant values") exportopts(firstrow(variables))

clear
set obs 100
gen x = _n
gen y = _n * 2
benchmark_xlsx_export, testname("xlsx export: monotonic") exportopts(firstrow(variables))

clear
set obs 100
gen x = mod(_n, 2)
gen y = 1 - mod(_n, 2)
benchmark_xlsx_export, testname("xlsx export: alternating 0/1") exportopts(firstrow(variables))

clear
set seed 99999
set obs 100
gen x = runiform()
gen y = rnormal()
gen z = runiformint(1, 100)
benchmark_xlsx_export, testname("xlsx export: random seeded") exportopts(firstrow(variables))

* --- Sheet Name ---

sysuse auto, clear
benchmark_xlsx_export, testname("xlsx export: sheet name") exportopts(firstrow(variables) sheet("MyData"))

* --- firstrow(nonames) - cexport-specific test ---
* Note: Stata's export excel does not support firstrow(nonames), so we compare
* cexport excel without firstrow against Stata's export excel without firstrow
* Uses tolerance-based comparison since float→double→string→double round-trip
* can differ by ~1 ULP between Stata's and cexport's dtoa implementations.

sysuse auto, clear
capture export excel using "temp/__s_nn.xlsx", replace
local snn_rc = _rc
capture cexport excel using "temp/__c_nn.xlsx", firstrow(nonames) replace
local cnn_rc = _rc
if `snn_rc' == 0 & `cnn_rc' == 0 {
    preserve
    import excel using "temp/__s_nn.xlsx", clear
    local sn = _N
    local sk = c(k)
    quietly ds
    local svars `r(varlist)'
    local nvars : word count `svars'
    local i = 1
    foreach v of local svars {
        quietly rename `v' __cmp_s`i'
        local i = `i' + 1
    }
    gen long __row = _n
    tempfile s_nn
    quietly save `s_nn', replace
    import excel using "temp/__c_nn.xlsx", clear
    local cn = _N
    local ck = c(k)
    quietly ds
    local cvars `r(varlist)'
    local i = 1
    foreach v of local cvars {
        quietly rename `v' __cmp_c`i'
        local i = `i' + 1
    }
    gen long __row = _n
    merge 1:1 __row using `s_nn', nogen
    if `sn' == `cn' & `sk' == `ck' {
        local all_match = 1
        local fail_reason ""
        forvalues j = 1/`nvars' {
            capture confirm string variable __cmp_s`j'
            if _rc == 0 {
                quietly count if __cmp_s`j' != __cmp_c`j'
                if r(N) > 0 {
                    local all_match = 0
                    local fail_reason "string var `j' has `r(N)' mismatches"
                    continue, break
                }
            }
            else {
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
                if r(N) > 0 {
                    quietly gen double __rel = abs(__v1 - __v2) / max(abs(__v1), abs(__v2), 1e-300) if !missing(__v1) & !missing(__v2)
                    quietly summarize __rel
                    if r(max) != . & r(max) > 0 {
                        local var_sf = -log10(r(max))
                        if `var_sf' < $DEFAULT_SIGFIGS {
                            local all_match = 0
                            local sf_fmt : display %4.1f `var_sf'
                            local fail_reason "var `j' has only `sf_fmt' sigfigs"
                            drop __v1 __v2 __rel
                            continue, break
                        }
                    }
                    drop __rel
                }
                drop __v1 __v2
            }
        }
        if `all_match' test_pass "xlsx export: firstrow(nonames)"
        else test_fail "xlsx export: firstrow(nonames)" "`fail_reason'"
    }
    else {
        test_fail "xlsx export: firstrow(nonames)" "dims differ: Stata N=`sn' K=`sk', cexport N=`cn' K=`ck'"
    }
    restore
}
else {
    if `cnn_rc' != 0 {
        test_fail "xlsx export: firstrow(nonames)" "cexport failed rc=`cnn_rc'"
    }
    else {
        test_fail "xlsx export: firstrow(nonames)" "Stata failed rc=`snn_rc'"
    }
}
capture erase "temp/__s_nn.xlsx"
capture erase "temp/__c_nn.xlsx"

* --- Synthetic Datasets ---

clear
set obs 500
gen id = ceil(_n / 5)
bysort id: gen time = _n
gen value = runiform()
gen str10 grp = "g" + string(mod(id, 4))
benchmark_xlsx_export, testname("xlsx export: panel 100x5") exportopts(firstrow(variables))

clear
set obs 200
gen respondent = _n
gen age = runiformint(18, 85)
gen str10 gender = cond(runiform() < 0.5, "Male", "Female")
gen income = runiformint(20000, 200000)
benchmark_xlsx_export, testname("xlsx export: survey data") exportopts(firstrow(variables))

clear
set obs 1000
gen order_id = _n
gen customer = runiformint(1, 200)
gen quantity = runiformint(1, 10)
gen price = round(runiform() * 100, 0.01)
gen str15 status = cond(runiform() < 0.7, "Completed", cond(runiform() < 0.9, "Pending", "Cancelled"))
benchmark_xlsx_export, testname("xlsx export: ecommerce data") exportopts(firstrow(variables))

* SECTION: Intentional Error Tests
* These tests verify that cexport returns the same error codes as export delimited
* when given invalid inputs or error conditions.
print_section "Intentional Error Tests"

* Variable doesn't exist
sysuse auto, clear
test_error_match, stata_cmd(export delimited nonexistent_var using "temp/error_test.csv", replace) ctools_cmd(cexport delimited nonexistent_var using "temp/error_test.csv", replace) testname("nonexistent variable")

* No data loaded (empty dataset with no variables)
clear
test_error_match, stata_cmd(export delimited using "temp/error_test.csv", replace) ctools_cmd(cexport delimited using "temp/error_test.csv", replace) testname("no data loaded")

* Invalid path (directory doesn't exist)
sysuse auto, clear
test_error_match, stata_cmd(export delimited using "nonexistent_dir/test.csv", replace) ctools_cmd(cexport delimited using "nonexistent_dir/test.csv", replace) testname("invalid path")

* File already exists without replace
sysuse auto, clear
export delimited using "temp/exist_test.csv", replace
sysuse auto, clear
capture export delimited using "temp/exist_test.csv"
local stata_rc = _rc
capture cexport delimited using "temp/exist_test.csv"
local cexport_rc = _rc
if `stata_rc' == `cexport_rc' test_pass "[error] file exists without replace (rc=`stata_rc')"
else test_fail "[error] file exists without replace" "stata rc=`stata_rc', cexport rc=`cexport_rc'"
capture erase "temp/exist_test.csv"

* datafmt with comma formats: export delimited writes a decimal-comma format
* with a decimal point and drops other formats' thousands separators.
print_section "datafmt comma formats"
clear
set seed 3
set obs 300
local i 0
foreach f in %12.0gc %15.2fc %-10.2fc %9,2f %9,2fc %8.0gc %12,3g %20,4fc %-9,2f %10.0fc %021.3fc %-08.2f %-09,2f %-012.0gc %tc %td {
    local ++i
    gen double v`i' = rnormal() * 10^runiformint(0, 7)
    if "`f'" == "%tc" replace v`i' = abs(v`i') * 1000
    if "`f'" == "%td" replace v`i' = round(abs(v`i')) / 100
    replace v`i' = . in `i'
    replace v`i' = .b in `=`i' + 20'
    format v`i' `f'
}
gen str12 s = "a" + string(_n)
gen byte lab = mod(_n, 3)
label define cx_datafmt 0 "zero" 1 "one, two"
label values lab cx_datafmt
tempfile cx_native cx_ctools
foreach o in "datafmt" "datafmt quote" `"datafmt delimiter(";")"' `"datafmt quote delimiter(";")"' "datafmt nolabel" {
    export delimited using "`cx_native'", `o' replace
    cexport delimited using "`cx_ctools'", `o' replace
    mata: st_local("same", strofreal(_cexport_same_records(st_local("cx_native"), st_local("cx_ctools"))))
    if `same' test_pass `"datafmt comma formats bytes: `o'"'
    else test_fail `"datafmt comma formats bytes: `o'"' "file differs from export delimited"
}
sysuse auto, clear
export delimited using "`cx_native'", datafmt replace
cexport delimited using "`cx_ctools'", datafmt replace
mata: st_local("same", strofreal(_cexport_same_records(st_local("cx_native"), st_local("cx_ctools"))))
if `same' test_pass "datafmt bytes: auto (price %8.0gc)"
else test_fail "datafmt bytes: auto (price %8.0gc)" "file differs from export delimited"

* Value labels: any variable name, and no str2045 copies of the decoded text
print_section "value labels: long names and memory"
clear
set obs 3
gen byte respondent_employment_status_cat = _n
label define cx_emp 1 "employed" 2 "un, employed"
label values respondent_employment_status_cat cx_emp
gen byte abcdefghijklmnopqrstuvwxyzabcdef = 3 - _n
label values abcdefghijklmnopqrstuvwxyzabcdef cx_emp
foreach o in "" "quote" {
    export delimited using "`cx_native'", `o' replace
    capture noisily cexport delimited using "`cx_ctools'", `o' replace
    local rc = _rc
    local same = 0
    if !`rc' {
        mata: st_local("same", strofreal(_cexport_same_records(st_local("cx_native"), st_local("cx_ctools"))))
    }
    if `same' test_pass `"labeled 32-character names bytes: `o'"'
    else test_fail `"labeled 32-character names bytes: `o'"' "rc=`rc' or file differs from export delimited"
}
* 200,000 observations of two labeled bytes fit in 64 MB as for export
* delimited and export excel; decoded copies of str2045 would need 800 MB.
clear
capture noisily {
    set max_memory 64m
    set obs 200000
    gen byte a = mod(_n, 3)
    gen byte b = mod(_n, 2)
    label define cx_ab 0 "zero" 1 "one" 2 "two"
    label values a cx_ab
    label values b cx_ab
    export delimited using "`cx_native'", replace
    capture noisily cexport delimited using "`cx_ctools'", replace
    local rc = _rc
    local same = 0
    if !`rc' {
        mata: st_local("same", strofreal(_cexport_same_records(st_local("cx_native"), st_local("cx_ctools"))))
    }
    if `same' test_pass "labeled export within max_memory: delimited"
    else test_fail "labeled export within max_memory: delimited" "rc=`rc' or file differs from export delimited"
    keep in 1/50000
    capture noisily cexport excel using "temp/cx_memory.xlsx", replace
    if !_rc test_pass "labeled export within max_memory: excel"
    else test_fail "labeled export within max_memory: excel" "rc=`=_rc'"
}
if _rc test_fail "labeled export within max_memory" "setup rc=`=_rc'"
clear
set max_memory .

* Fixed with the 2026-11-08 audit (docs/development/CIMPORT_CEXPORT_AUDIT.md);
* each is compared with the native command. Delimited output is compared
* byte for byte (native ends lines with CRLF on Windows: option crlf).
print_section "audit regressions"
capture program drop audit_samefile
program define audit_samefile, rclass
    args a b
    mata: __n = fopen(st_local("a"), "r"); __x = fread(__n, 100000000); fclose(__n); ///
        __n = fopen(st_local("b"), "r"); __y = fread(__n, 100000000); fclose(__n); ///
        st_local("same", strofreal(__x == __y))
    mata: mata drop __n __x __y
    return scalar same = `same'
end
local audit_crlf = cond(c(os) == "Windows", "crlf", "")

* Values just below a power of ten keep all their digits (floor(log10())
* rounds up there)
clear
set obs 9
gen double x = .
replace x = 99.99999999999999 in 1
replace x = 999.9999999999999 in 2
replace x = 9999.999999999998 in 3
replace x = .9999999999999999 in 4
replace x = 999999999999999.875 in 5
replace x = 100 in 6
replace x = 1000.0000000000001 in 7
replace x = 9.999999999999999e22 in 8
replace x = -99.99999999999999 in 9
gen float f = 99.99999
replace f = 999.99994 in 2
replace f = 9999999 in 3
replace f = .99999994 in 4
export delimited using "temp/audit_digits_native.csv", replace
capture cexport delimited using "temp/audit_digits.csv", replace `audit_crlf'
if _rc test_fail "values just below a power of ten" "cexport rc=`=_rc'"
else {
    audit_samefile "temp/audit_digits_native.csv" "temp/audit_digits.csv"
    if r(same) test_pass "values just below a power of ten"
    else test_fail "values just below a power of ten" "output differs from export delimited"
}

* Value labels: unlabeled values of a labeled variable are written as in an
* unlabeled column (floats to float precision, display formats ignored), and
* a label attached but never defined labels nothing.
clear
set obs 6
gen float f = 1
replace f = .1 in 2
replace f = 1234567.5 in 3
replace f = 1e-6 in 4
replace f = 123.456 in 5
replace f = .b in 6
gen double d = 1
replace d = .1 in 2
replace d = 1/3 in 3
replace d = 1e-6 in 4
replace d = 123456789.123 in 5
replace d = .b in 6
gen float g = f
format g %6.2f
gen long l = 1
replace l = 123456789 in 2
label define audit_one 1 "one"
label values f d g l audit_one
gen y = 5
label values y audit_undefined
foreach q in "" quote {
    export delimited using "temp/audit_labels_native.csv", replace `q'
    capture cexport delimited using "temp/audit_labels.csv", replace `q' `audit_crlf'
    if _rc test_fail "unlabeled values of labeled variables `q'" "cexport rc=`=_rc'"
    else {
        audit_samefile "temp/audit_labels_native.csv" "temp/audit_labels.csv"
        if r(same) test_pass "unlabeled values of labeled variables `q'"
        else test_fail "unlabeled values of labeled variables `q'" "output differs from export delimited"
    }
}
* Excel writes unlabeled values as text in %9.0g
tempfile audit_labeled
save `audit_labeled'
capture erase "temp/audit_labels_native.xlsx"
capture erase "temp/audit_labels.xlsx"
export excel using "temp/audit_labels_native.xlsx", firstrow(variables)
capture cexport excel using "temp/audit_labels.xlsx", firstrow(variables)
if _rc test_fail "unlabeled values of labeled variables: excel" "cexport rc=`=_rc'"
else {
    local rc 0
    foreach a in "" allstring {
        import excel using "temp/audit_labels_native.xlsx", firstrow clear `a'
        tempfile audit_native_xlsx
        save `audit_native_xlsx', replace
        import excel using "temp/audit_labels.xlsx", firstrow clear `a'
        capture cf _all using `audit_native_xlsx', all
        if _rc local rc = _rc
    }
    if !`rc' test_pass "unlabeled values of labeled variables: excel"
    else test_fail "unlabeled values of labeled variables: excel" "cf rc=`rc'"
}
use `audit_labeled', clear
capture erase "temp/audit_labels_native.xlsx"
capture erase "temp/audit_labels.xlsx"

* Excel: text that goes to the shared-string table (text holding _x) in many
* columns, each cell written with its column's prefix
clear
set obs 50
forvalues j = 1/40 {
    gen str40 s`j' = cond(mod(_n + `j', 3) == 0, "file_x`j'.csv", ///
        cond(mod(_n + `j', 3) == 1, "dir_x/`j'", "plain`j'"))
}
capture erase "temp/audit_shared_native.xlsx"
capture erase "temp/audit_shared.xlsx"
export excel using "temp/audit_shared_native.xlsx", firstrow(variables)
capture cexport excel using "temp/audit_shared.xlsx", firstrow(variables)
if _rc test_fail "excel shared strings in many columns" "cexport rc=`=_rc'"
else {
    import excel using "temp/audit_shared_native.xlsx", firstrow clear allstring
    tempfile audit_shared_native
    save `audit_shared_native', replace
    capture import excel using "temp/audit_shared.xlsx", firstrow clear allstring
    local rc = _rc
    if !`rc' {
        capture cf _all using `audit_shared_native', all
        local rc = _rc
    }
    if !`rc' test_pass "excel shared strings in many columns"
    else test_fail "excel shared strings in many columns" "rc=`rc'"
}
capture erase "temp/audit_shared_native.xlsx"
capture erase "temp/audit_shared.xlsx"

* Parallel export of rows of very different widths: the file is pre-sized
* from the average row, not the longest (which could ask for far more disk
* than the output needs); output still matches export delimited.
clear
set obs 120000
gen long id = _n
gen str2000 note = cond(mod(_n, 40000) == 1, 1900 * "z", "")
gen double x = _n / 7
export delimited using "temp/audit_skew_native.csv", replace
capture cexport delimited using "temp/audit_skew.csv", replace threads(4) `audit_crlf'
if _rc test_fail "parallel export of skewed row widths" "cexport rc=`=_rc'"
else {
    audit_samefile "temp/audit_skew_native.csv" "temp/audit_skew.csv"
    if r(same) test_pass "parallel export of skewed row widths"
    else test_fail "parallel export of skewed row widths" "output differs from export delimited"
}

* Editing a workbook again and again reuses ctools' cell styles and date-time
* format rather than appending 11 more cell formats each time (Excel limits
* both). styles.xml is read back with unzipfile.
clear
set obs 5
gen double t = clock("2024-01-0" + string(_n) + " 10:00:00", "YMDhms")
format t %tc
gen x = _n
capture erase "temp/audit_styles.xlsx"
cexport excel using "temp/audit_styles.xlsx", firstrow(variables)
forvalues i = 2/6 {
    cexport excel using "temp/audit_styles.xlsx", sheet("S`i'") firstrow(variables)
}
rename (t x) (t2 x2)
cexport excel using "temp/audit_styles.xlsx", sheet("S3", modify) cell(D1) firstrow(variables)
local here `"`c(pwd)'"'
capture mkdir "temp/audit_unzip"
quietly cd "temp/audit_unzip"
capture erase "xl/styles.xml"
capture noisily unzipfile "../audit_styles.xlsx", replace
local urc = _rc
local xfs = .
local fmts = .
if !`urc' {
    mata: __f = fopen("xl/styles.xml", "r"); __s = fread(__f, 10000000); fclose(__f)
    mata: __c = substr(__s, strpos(__s, "<cellXfs"), .); __c = substr(__c, 1, strpos(__c, "</cellXfs>"))
    mata: st_local("xfs", strofreal((strlen(__c) - strlen(subinstr(__c, "<xf ", ""))) / 4))
    mata: st_local("fmts", strofreal((strlen(__s) - strlen(subinstr(__s, "<numFmt ", ""))) / 8))
    mata: mata drop __s __f __c
}
quietly cd `"`here'"'
if !`urc' & `xfs' == 11 & `fmts' == 1 test_pass "repeated excel edits reuse cell styles"
else test_fail "repeated excel edits reuse cell styles" "unzip rc=`urc', cellXfs `xfs' (11 expected), numFmts `fmts' (1)"
import excel using "temp/audit_styles.xlsx", sheet("S3") firstrow clear
capture confirm variable t x t2 x2
if !_rc & _N == 5 test_pass "repeated excel edits keep the data"
else test_fail "repeated excel edits keep the data" "sheet S3 N=`=_N' rc=`=_rc'"
capture erase "temp/audit_styles.xlsx"
clear

* Audit batch E. missing(): at most 16 bytes, and a number only when it is a
* decimal number (hex such as 0x1A is text), as export excel writes it
clear
set obs 2
gen x = 1 in 1
local rc_n 0
local rc_c 0
capture export excel using "temp/audit_mlong_n.xlsx", missing("`=17*"z"'") replace
local rc_n = _rc
capture cexport excel using "temp/audit_mlong_c.xlsx", missing("`=17*"z"'") replace
local rc_c = _rc
if `rc_n' == `rc_c' & `rc_c' == 198 test_pass "excel missing() longer than 16 bytes"
else test_fail "excel missing() longer than 16 bytes" "cexport rc=`rc_c', native rc=`rc_n'"
local rc 0
foreach m in "0x1A" " 2" "1e3" "1,5" "inf" {
    clear
    set obs 2
    gen x = 1 in 1
    capture erase "temp/audit_miss_n.xlsx"
    capture erase "temp/audit_miss_c.xlsx"
    export excel using "temp/audit_miss_n.xlsx", missing("`m'")
    cexport excel using "temp/audit_miss_c.xlsx", missing("`m'")
    import excel using "temp/audit_miss_n.xlsx", clear
    tempfile audit_miss
    save `audit_miss', replace
    import excel using "temp/audit_miss_c.xlsx", clear
    capture cf _all using `audit_miss', all
    if _rc local rc = _rc
}
if !`rc' test_pass "excel missing(): numbers and text as native"
else test_fail "excel missing(): numbers and text as native" "cf rc=`rc'"
capture erase "temp/audit_miss_n.xlsx"
capture erase "temp/audit_miss_c.xlsx"

* A sheet name equal to another only ignoring the case of non-ASCII letters
* fails as natively (r(9901)) and adds no second sheet
clear
set obs 2
gen y = _n
capture erase "temp/audit_case.xlsx"
export excel using "temp/audit_case.xlsx", sheet("Données") firstrow(variables)
capture cexport excel using "temp/audit_case.xlsx", sheet("DONNÉES")
local rc = _rc
import excel using "temp/audit_case.xlsx", describe
if `rc' == 9901 & r(N_worksheet) == 1 test_pass "excel sheet names differing only in case"
else test_fail "excel sheet names differing only in case" "rc=`rc', sheets `=r(N_worksheet)'"
capture erase "temp/audit_case.xlsx"

* A carriage return is written as export excel writes it (as such), so a
* reader takes CR and CR LF for LF in both workbooks
clear
set obs 5
gen str20 s = "a" + char(13) + "b"
replace s = "a" + char(13) + char(10) + "b" in 2
replace s = "a" + char(10) + "b" in 3
replace s = char(13) + "lead" in 4
replace s = "tail" + char(13) + char(13) in 5
capture erase "temp/audit_cr_n.xlsx"
capture erase "temp/audit_cr_c.xlsx"
export excel using "temp/audit_cr_n.xlsx", firstrow(variables)
capture cexport excel using "temp/audit_cr_c.xlsx", firstrow(variables)
local rc = _rc
if !`rc' {
    import excel using "temp/audit_cr_n.xlsx", firstrow clear
    tempfile audit_cr
    save `audit_cr', replace
    import excel using "temp/audit_cr_c.xlsx", firstrow clear
    capture cf _all using `audit_cr', all
    local rc = _rc
}
if !`rc' test_pass "excel text with carriage returns"
else test_fail "excel text with carriage returns" "rc=`rc'"
capture erase "temp/audit_cr_n.xlsx"
capture erase "temp/audit_cr_c.xlsx"

* Data past column XFD: r(198), as natively
clear
set obs 2
gen a = 1
gen b = 2
capture export excel using "temp/audit_xfd_n.xlsx", cell(XFD1) replace
local rc_n = _rc
capture cexport excel using "temp/audit_xfd_c.xlsx", cell(XFD1) replace
if _rc == `rc_n' & `rc_n' == 198 test_pass "excel data past column XFD"
else test_fail "excel data past column XFD" "cexport rc=`=_rc', native rc=`rc_n'"
clear

* S3 gaps (FUNCTIONALITY_GAPS IO-11, IO-15, IO-16, IO-18): native option
* abbreviations and file names, each against the native command.
sysuse auto, clear
keep make price foreign rep78
replace rep78 = .b in 3
* IO-15: export delimited takes q (quote) and novar (novarnames)
capture erase "temp/gap_q_n.csv"
capture erase "temp/gap_q_c.csv"
export delimited using "temp/gap_q_n.csv", q novar
capture cexport delimited using "temp/gap_q_c.csv", q novar
local rc = _rc
if !`rc' {
    import delimited using "temp/gap_q_n.csv", clear varnames(nonames) stringcols(_all) bindquotes(strict) stripquotes(no)
    tempfile gap_n
    save `gap_n', replace
    import delimited using "temp/gap_q_c.csv", clear varnames(nonames) stringcols(_all) bindquotes(strict) stripquotes(no)
    capture cf _all using `gap_n', all
    local rc = _rc
}
if !`rc' test_pass "IO-15 export delimited q novar"
else test_fail "IO-15 export delimited q novar" "rc=`rc'"
capture erase "temp/gap_q_n.csv"
capture erase "temp/gap_q_c.csv"

* IO-16: export excel takes sh(), date() and miss(); IO-11: any file name
* but one ending in .xls holds an .xlsx workbook under that name, and a name
* without an extension gets .xlsx
sysuse auto, clear
keep make price foreign rep78
gen int day = 21000 + _n
format day %td
foreach w in n c {
    local cmd = cond("`w'" == "n", "export", "cexport")
    capture erase "temp/gap_sh_`w'.xlsx"
    capture noisily `cmd' excel using "temp/gap_sh_`w'.xlsx", sh("S1") date("%tdCCYY-NN-DD") miss("NA") firstrow(variables)
    local rc_`w' = _rc
}
local rc = `rc_c'
if !`rc' & !`rc_n' {
    import excel using "temp/gap_sh_n.xlsx", sheet("S1") firstrow clear allstring
    tempfile gap_n
    save `gap_n', replace
    import excel using "temp/gap_sh_c.xlsx", sheet("S1") firstrow clear allstring
    capture cf _all using `gap_n', all
    local rc = _rc
}
if !`rc' & !`rc_n' test_pass "IO-16 export excel sh() date() miss()"
else test_fail "IO-16 export excel sh() date() miss()" "cexport rc=`rc_c', native rc=`rc_n', compare rc=`rc'"
capture erase "temp/gap_sh_n.xlsx"
capture erase "temp/gap_sh_c.xlsx"
sysuse auto, clear
keep make price
foreach e in xlsm xltx dat "" {
    local dot = cond("`e'" == "", "", ".")
    foreach w in n c {
        local cmd = cond("`w'" == "n", "export", "cexport")
        capture erase "temp/gap_ext_`w'`dot'`e'"
        capture erase "temp/gap_ext_`w'.xlsx"
        capture erase "temp/gap_ext_`w'`dot'`e'.xlsx"
        capture `cmd' excel using "temp/gap_ext_`w'`dot'`e'", firstrow(variables)
        local rc_`w' = _rc
        local f_`w' = cond("`e'" == "", "temp/gap_ext_`w'.xlsx", "temp/gap_ext_`w'.`e'")
        capture confirm file "`f_`w''"
        local there_`w' = !_rc
        capture confirm file "temp/gap_ext_`w'.`e'.xlsx"
        local renamed_`w' = !_rc & "`e'" != ""
    }
    local rc = `rc_c'
    if !`rc' & `there_c' & !`renamed_c' & `there_n' {
        import excel using "`f_n'", firstrow clear
        tempfile gap_n
        save `gap_n', replace
        import excel using "`f_c'", firstrow clear
        capture cf _all using `gap_n', all
        local rc = _rc
    }
    else local rc = 9
    if !`rc' test_pass "IO-11 export excel file name [`dot'`e']"
    else test_fail "IO-11 export excel file name [`dot'`e']" "cexport rc=`rc_c', kept=`there_c', renamed=`renamed_c'"
    capture erase "`f_n'"
    capture erase "`f_c'"
}

* Literal macro text in Excel paths/sheets must survive every dispatch step.
* A colliding expanded destination must remain untouched, even with replace.
local oldctxl : copy global CTXL
global CTXL expanded
local xl_local local_expansion
tempfile xlbase
foreach ext in xls xlsx {
    foreach positional in 0 1 {
        clear
        set obs 2
        gen x = 999
        local collision "`xlbase'_`ext'_`positional'_expanded.`ext'"
        export excel using "`collision'", replace
        replace x = _n
        mata: st_local("literal", st_local("xlbase") + "_`ext'_`positional'_" + char(36) + "CTXL" + (`positional' ? char(96) + "xl_local" + char(39) : "") + ".`ext'")
        mata: st_local("sheet", "sales" + char(36) + "CTXL" + char(96) + "xl_local" + char(39) + "_end")
        local syntax using
        if `positional' local syntax
        cexport excel `syntax' `"`macval(literal)'"', sheet(`"`macval(sheet)'"') replace
        mata: assert(st_global("r(filename)") == st_local("literal"))
        confirm file `"`macval(literal)'"'
        import excel using `"`macval(literal)'"', sheet(`"`macval(sheet)'"') clear
        assert A == _n
        replace A = 7
        cexport excel using `"`macval(literal)'"', sheet(`"`macval(sheet)'"', modify) cell(B1)
        import excel using `"`macval(literal)'"', sheet(`"`macval(sheet)'"') clear
        assert A == _n & B == 7
        keep A
        replace A = 8
        cexport excel using `"`macval(literal)'"', sheet(`"`macval(sheet)'"') sheetreplace
        import excel using `"`macval(literal)'"', sheet(`"`macval(sheet)'"') clear
        assert c(k) == 1 & A == 8
        import excel using "`collision'", clear
        assert A == 999
        erase `"`macval(literal)'"'
        erase "`collision'"
        test_pass "Excel literal path/sheet `ext', positional=`positional'"
    }
}
mata: st_global("CTXL", st_local("oldctxl"))

* DBF literal paths must never replace the macro-expanded destination.
local dbf_oldglobal : copy global CTDBF
global CTDBF expanded
local dbf_local local_expansion
tempfile dbfbase
mata: st_local("dbfbase", pathrmsuffix(st_local("dbfbase")))
foreach positional in 0 1 {
    foreach extension in 0 1 {
        foreach macros in dollar local both {
            clear
            set obs 2
            gen x = 999
            local stem "`dbfbase'_`positional'_`extension'_`macros'_"
            mata: st_local("suffix", (st_local("macros") != "local" ? char(36)+"CTDBF" : "") + (st_local("macros") != "dollar" ? char(96)+"dbf_local"+char(39) : ""))
            local expanded = cond("`macros'" == "local", "", "expanded") + cond("`macros'" == "dollar", "", "local_expansion")
            local collision "`stem'`expanded'.dbf"
            export dbase using "`collision'", replace
            replace x = _n
            mata: st_local("literal", st_local("stem") + st_local("suffix") + (strtoreal(st_local("extension")) ? ".dbf" : ""))
            mata: st_local("destination", st_local("stem") + st_local("suffix") + ".dbf")
            local using using
            if `positional' local using
            cexport dbase `using' `"`macval(literal)'"'
            mata: assert(st_global("r(filename)") == st_local("destination"))
            confirm file `"`macval(destination)'"'
            capture export dbase using `"`macval(destination)'"'
            local native_rc = _rc
            capture cexport dbase `using' `"`macval(literal)'"'
            assert _rc == `native_rc' & `native_rc' != 0
            replace x = 7
            cexport dbase `using' `"`macval(literal)'"', replace
            import dbase using `"`macval(destination)'"', clear
            assert x == 7
            import dbase using "`collision'", clear
            assert x == 999
            erase `"`macval(destination)'"'
            erase "`collision'"
            test_pass "DBF literal path `macros', positional=`positional', extension=`extension'"
        }
    }
}
mata: st_global("CTDBF", st_local("dbf_oldglobal"))

* IO-18: export sasxport5 takes val() for vallabfile()
sysuse auto, clear
keep make price foreign
foreach w in n c {
    local cmd = cond("`w'" == "n", "export", "cexport")
    capture erase "temp/gap_val_`w'.xpt"
    capture erase "temp/formats.xpf"
    capture `cmd' sasxport5 * using "temp/gap_val_`w'.xpt", val(none)
    local rc_`w' = _rc
    capture confirm file "temp/formats.xpf"
    local xpf_`w' = !_rc
}
if !`rc_c' & !`rc_n' & `xpf_c' == `xpf_n' {
    import sasxport5 "temp/gap_val_n.xpt", clear novallabels
    tempfile gap_n
    save `gap_n', replace
    import sasxport5 "temp/gap_val_c.xpt", clear novallabels
    capture cf _all using `gap_n', all
    local rc = _rc
}
else local rc = 9
if !`rc' test_pass "IO-18 export sasxport5 val(none)"
else test_fail "IO-18 export sasxport5 val(none)" "cexport rc=`rc_c', native rc=`rc_n'"
capture erase "temp/gap_val_n.xpt"
capture erase "temp/gap_val_c.xpt"
capture erase "temp/formats.xpf"
clear

* SECTION: display formats and value labels written by the plugin
* The plugin writes %t formats and value-label text itself, from the numeric
* variable; a format or label it does not handle is formatted in Stata first.
* Either way the file is export delimited's.
print_section "Plugin-written dates and value labels"

clear
set obs 400
set seed 20261125
gen long id = _n
gen double d = floor(-679350 + (2936549 + 679350) * runiform())
replace d = floor(-20000 + 60000 * runiform()) if mod(_n, 2)
replace d = d + .5 if mod(_n, 7) == 0
replace d = -679350 in 1
replace d = 2936549 in 2
replace d = 0 in 3
replace d = -1 in 4
replace d = . in 5
replace d = .a in 6
local i = 0
foreach f in %td %-td %tdCCYY-NN-DD %tdNN/DD/CCYY %tdDD_Mon_CCYY %tdMonth_dd,_CCYY ///
    %tdDayname_Mon_dd_CCYY %tdDay_da_Da_day %tdJJJ_jjj %tdcc!xYY_yy %tdq!qh_WW_ww ///
    %tdCC+YY+NN+DD %td_DD_month_ %tdD_m_Y %tdDD!-!aNN {
    local ++i
    gen double d`i' = d
    format d`i' `f'
}
gen double c = floor(-58695840000000 + (253717919999999 + 58695840000000) * runiform())
replace c = floor(1e12 * runiform()) if mod(_n, 2)
replace c = c + .25 if mod(_n, 5) == 0
replace c = 0 in 1
replace c = -1 in 2
replace c = 43200000 in 3
replace c = 43199999 in 4
replace c = . in 5
replace c = .b in 6
local i = 0
foreach f in %tc %tcCCYY-NN-DD!THH:MM:SS %tcHh:MM_am %tchh:MM_AM %tchH!hmm!mss!s ///
    %tca.m._A.M. %tcDayname_Month_dd,_CCYY_hh:MM %tcJJJ_WW_q_h %tcHH:MM:SS.sss {
    local ++i
    gen double c`i' = c
    format c`i' `f'
}
foreach u in w m q h y {
    local per = cond("`u'" == "w", 52, cond("`u'" == "m", 12, cond("`u'" == "q", 4, cond("`u'" == "h", 2, 1))))
    gen double p`u' = floor(-200 * `per' + 400 * `per' * runiform())
    if "`u'" == "y" replace p`u' = floor(100 + 9900 * runiform())
    replace p`u' = p`u' + .5 if mod(_n, 9) == 0
    replace p`u' = . in 5
    gen double p`u'2 = p`u'
    format p`u' %t`u'
    format p`u'2 %t`u'CCYY!/NN
}
drop d c
benchmark_export, testname("plugin dates: every format")
benchmark_export, testname("plugin dates: quote") exportopts(quote)
benchmark_export, testname("plugin dates: tab delimiter") exportopts(delimiter(tab)) importopts(delimiters(tab))
benchmark_export, testname("plugin dates: if") ifcond(mod(id, 3) == 0)
benchmark_export, testname("plugin dates: in") incond(3/350)
benchmark_export d1 c1 pm, testname("plugin dates: variable selection")
* values outside the years 100 to 9999 are shown as numbers: Stata formats
gen double dbig = cond(_n == 10, 3000000, cond(_n == 11, -700000, 20000 + _n))
format dbig %td
benchmark_export id dbig d1, testname("plugin dates: values Stata shows as numbers")

clear
set obs 300
gen long id = _n
label define cx_full 1 "North" 2 "South, East" 3 `"say "hi""' 4 "semi;colon" 5 "é ü"
gen byte lab_full = 1 + mod(_n, 5)
label values lab_full cx_full
label define cx_part 1 "one" 3 "three" .a "refused" -5 "minus five" 100000 "big"
gen long lab_part = mod(_n, 6) - 1
replace lab_part = -5 in 20
replace lab_part = 100000 in 21
replace lab_part = .a in 22
replace lab_part = .b in 23
replace lab_part = . in 24
label values lab_part cx_part
gen float lab_float = mod(_n, 4) + cond(mod(_n, 5) == 0, .1, 0)
label values lab_float cx_part
gen double lab_double = mod(_n, 4) + cond(mod(_n, 5) == 0, 1/3, 0)
label values lab_double cx_part
label define cx_empty 1 "" 2 "two"
gen byte lab_empty = 1 + mod(_n, 3)
label values lab_empty cx_empty
gen byte lab_undef = mod(_n, 3)
label values lab_undef cx_nosuchlabel
gen long lab_date = 20000 + mod(_n, 5)
format lab_date %td
label define cx_date 20001 "day one"
label values lab_date cx_date
gen str5 s = "s" + string(mod(_n, 9))
benchmark_export, testname("plugin labels: default")
benchmark_export, testname("plugin labels: quote") exportopts(quote)
benchmark_export, testname("plugin labels: nolabel") exportopts(nolabel)
benchmark_export, testname("plugin labels: semicolon delimiter") exportopts(delimiter(";")) importopts(delimiters(";"))
benchmark_export, testname("plugin labels: if") ifcond(mod(id, 2) == 0)
benchmark_export lab_part lab_full, testname("plugin labels: variable selection")
* the plugin writes exactly what Stata's own formatting gave before it
tempfile cx_plugin cx_stata
cexport delimited id lab_full lab_part using "`cx_plugin'", replace
preserve
foreach v in lab_full lab_part {
    decode `v', gen(__dec)
    replace __dec = strtrim(string(`v', "%18.0g")) if __dec == "" & `v' != .
    order __dec, after(`v')
    drop `v'
    rename __dec `v'
}
cexport delimited id lab_full lab_part using "`cx_stata'", replace
restore
mata: st_local("cx_same", strofreal(_cexport_same_records(st_local("cx_stata"), st_local("cx_plugin"))))
if `cx_same' test_pass "plugin labels: same file as decoded strings"
else test_fail "plugin labels: same file as decoded strings" "files differ"

* Cleanup and summary

local files : dir "temp" files "*.csv"
foreach f of local files {
    capture erase "temp/`f'"
}
local files : dir "temp" files "*.tsv"
foreach f of local files {
    capture erase "temp/`f'"
}

* End of cexport validation
* Rejected options say why
do "validation/support/message_helpers.do"
sysuse auto, clear
_ct_says "version() must be 3" 198 : cexport dbase price mpg using "temp/msg_version.dbf", version(5) replace
_ct_says "vallabfile() must be xpf, sascode, both or none" 198 : cexport sasxport5 using "temp/msg_vallab.xpt", vallabfile(foo) replace
noi print_summary "cexport"
}

* Reached only after the complete component script.
global CTOOLS_COMPONENT_COMPLETE "cexport"
    global CTOOLS_CASE_COMPLETE "cexport"
    exit
}

if "`__case'" == "cexport_parquet" {
do "validation/support/validate_setup.do"

tempfile __base
local dir `"`__base'_pq"'
capture mkdir `"`dir'"'

* _pq_check <name> <condition>
capture program drop _pq_check
program define _pq_check
    gettoken name 0 : 0
    capture assert `macval(0)'
    if _rc == 0 test_pass "`name'"
    else test_fail "`name'" "condition false"
end

* _pq_rc <name> <rc> <command>: the command fails with return code rc
capture program drop _pq_rc
program define _pq_rc
    gettoken name 0 : 0
    gettoken want 0 : 0
    capture `macval(0)'
    if _rc == `want' test_pass "`name'"
    else test_fail "`name'" "rc `=_rc', expected `want'"
end

* _pq_same <name> <file> [<stata reader>]: the Parquet file read back equals
* the data in memory, value by value (extended missing values read as .),
* with the same variable names in the same order
capture program drop _pq_same
program define _pq_same
    args name file reader
    if "`reader'" == "" local reader "cimport parquet using"
    preserve
    foreach v of varlist * {
        capture confirm numeric variable `v'
        if _rc == 0 quietly replace `v' = . if missing(`v')
    }
    tempfile mem
    quietly save `"`mem'"'
    capture `reader' `"`file'"', clear
    if _rc {
        restore
        test_fail "`name'" "read rc `=_rc'"
        exit
    }
    capture cf _all using `"`mem'"'
    local rc = _rc
    restore
    if `rc' == 0 test_pass "`name'"
    else test_fail "`name'" "values differ"
end

* ---------------------------------------------------------------------------
* Types, missing values, dates and text
* ---------------------------------------------------------------------------
clear
set seed 20261127
set obs 3000
gen byte b = runiformint(-127, 100)
gen int i = runiformint(-32767, 32740)
gen long l = runiformint(-2147483647, 2147483620)
gen float f = rnormal() * 1000
gen double d = rnormal() * 1e6
gen double dmiss = cond(runiform() < .2, ., rnormal())
replace dmiss = .a in 1
replace dmiss = .z in 2
replace b = .b in 3
gen long day = mdy(1, 1, 1900) + runiformint(0, 60000)
format day %td
gen double ms = clock("1999-12-31 23:59:59.999", "YMDhms") + runiformint(-1e9, 1e9)
format ms %tc
gen str12 word = word("alpha beta gamma delta epsilon", runiformint(1, 5))
gen str30 uniq = "row " + string(_n) + " of " + string(_N)
gen str1 empty = ""
gen strL note = "x" * runiformint(0, 3000)
replace word = "caf" + uchar(233) + " " + uchar(8364) in 5
replace b = -127 in 6
replace b = 100 in 7
replace l = 2147483620 in 8
replace l = -2147483647 in 9
tempfile orig
quietly save `"`orig'"'

cexport parquet using `"`dir'/types.parquet"', replace
_pq_check "r(N)" r(N) == 3000
_pq_check "r(k)" r(k) == 12
_pq_same "cimport round trip" `"`dir'/types.parquet"'
quietly cimport parquet using `"`dir'/types.parquet"', clear
_pq_check "day stays %td" "`: format day'" == "%td"
_pq_check "ms stays %tc" "`: format ms'" == "%tc"
_pq_check "long text is strL" "`: type note'" == "strL"
_pq_check "unicode text" word[5] == "caf" + uchar(233) + " " + uchar(8364)
_pq_check "extended missing read as ." missing(dmiss[1]) & missing(dmiss[2]) & missing(b[3])

* StataNow's own reader (Apache Arrow), where it exists
use `"`orig'"', clear
capture which import_parquet
if _rc == 0 & c(stata_version) >= 19 {
    _pq_same "import parquet round trip" `"`dir'/types.parquet"' "import parquet using"
}

* Fractional %td values are written as the day they display; %tc values
* as whole milliseconds
clear
set obs 4
gen double day = 21915 + (_n - 1) / 4
format day %td
gen double ms = 1e12 + (_n - 1) * 0.25
format ms %tc
cexport parquet using `"`dir'/frac.parquet"', replace
quietly cimport parquet using `"`dir'/frac.parquet"', clear
_pq_check "fractional days" day == 21915
_pq_check "fractional ms" ms[1] == 1e12 & ms[3] == 1e12 + 1

* ---------------------------------------------------------------------------
* Selection and layout
* ---------------------------------------------------------------------------
use `"`orig'"', clear
cexport parquet word d b using `"`dir'/sub.parquet"' if b > 0 & !missing(b) in 101/2500, replace
local n = r(N)
quietly count if b > 0 & !missing(b) in 101/2500
_pq_check "if/in rows" `n' == r(N)
keep in 101/2500
keep if b > 0 & !missing(b)
keep word d b
_pq_same "if/in/varlist values" `"`dir'/sub.parquet"'

* Small row groups, every codec, and threads: identical values; files that
* do not depend on the thread count
use `"`orig'"', clear
foreach c in snappy gzip uncompressed {
    cexport parquet using `"`dir'/c_`c'.parquet"', replace compression(`c') rowgroupsize(700)
    _pq_same "compression(`c')" `"`dir'/c_`c'.parquet"'
    cexport parquet using `"`dir'/c_`c'_1.parquet"', replace compression(`c') rowgroupsize(700) threads(1)
    checksum `"`dir'/c_`c'.parquet"'
    local s1 = r(checksum)
    checksum `"`dir'/c_`c'_1.parquet"'
    _pq_check "threads(1) same file, `c'" r(checksum) == `s1'
}
checksum `"`dir'/c_gzip.parquet"'
local gz = r(filelen)
checksum `"`dir'/c_uncompressed.parquet"'
_pq_check "gzip is smaller" `gz' < r(filelen)
cexport parquet using `"`dir'/one.parquet"', replace rowgroupsize(1)
_pq_same "one row per group" `"`dir'/one.parquet"'

* A larger file: many row groups, a dictionary column, a column whose
* dictionary would pass 1 MiB, missing values in runs
clear
set obs 400000
gen long id = _n
gen str8 cat = "c" + string(mod(_n * 7, 97))
gen str40 key = "k" + string(_n * 2654435761, "%20.0f")
gen double x = cond(mod(_n, 1000) < 300, ., _n / 3)
gen byte flag = mod(_n, 3)
cexport parquet using `"`dir'/big.parquet"', replace rowgroupsize(150000)
_pq_check "big r(N)" r(N) == 400000
_pq_same "big round trip" `"`dir'/big.parquet"'
capture which import_parquet
if _rc == 0 & c(stata_version) >= 19 {
    _pq_same "big import parquet" `"`dir'/big.parquet"' "import parquet using"
}

* No observations
clear
set obs 0
gen double x = .
gen str5 s = ""
cexport parquet using `"`dir'/empty.parquet"', replace
_pq_check "empty r(N)" r(N) == 0
capture confirm file `"`dir'/empty.parquet"'
_pq_check "empty file written" _rc == 0

* ---------------------------------------------------------------------------
* File names and errors
* ---------------------------------------------------------------------------
use `"`orig'"', clear
local pwd `"`c(pwd)'"'
quietly cd `"`dir'"'
capture erase noext.parquet
cexport parquet using noext
capture confirm file noext.parquet
_pq_check ".parquet added" _rc == 0
cexport parquet noext2, replace
capture confirm file noext2.parquet
_pq_check "filename without using" _rc == 0
_pq_rc "existing file without replace" 602 cexport parquet using noext
quietly cd `"`pwd'"'
_pq_rc "bad compression" 198 cexport parquet using `"`dir'/x.parquet"', compression(zstd) replace
_pq_rc "bad rowgroupsize" 198 cexport parquet using `"`dir'/x.parquet"', rowgroupsize(0) replace
_pq_rc "missing folder" 603 cexport parquet using `"`dir'/no/such/folder/x.parquet"', replace
capture confirm file `"`dir'/no/such/folder/x.parquet.ctools-tmp"'
_pq_check "no partial file" _rc != 0
clear
_pq_rc "no variables" 102 cexport parquet using `"`dir'/x.parquet"', replace

* ---------------------------------------------------------------------------
* Stata metadata, read back by csql (parqit's keys)
* ---------------------------------------------------------------------------
local __lib : environment CSQL_DUCKDB
if `"`__lib'"' != "" global CSQL_DUCKDB `"`__lib'"'
capture quietly csql, version
if _rc == 0 {
    sysuse auto, clear
    label data "Parquet metadata"
    format price %9.0fc
    cexport parquet using `"`dir'/auto.parquet"', replace
    csql, query(`"SELECT * FROM '`dir'/auto.parquet'"') clear
    _pq_check "csql data label" `"`: data label'"' == "Parquet metadata"
    _pq_check "csql variable label" `"`: variable label price'"' == "Price"
    _pq_check "csql format" "`: format price'" == "%9.0fc"
    _pq_check "csql value label" "`: value label foreign'" == "origin"
    _pq_check "csql label text" "`: label origin 1'" == "Foreign"
    sysuse auto, clear
    cexport parquet using `"`dir'/auto2.parquet"', replace nolabel
    csql, query(`"SELECT * FROM '`dir'/auto2.parquet'"') clear
    _pq_check "nolabel" "`: value label foreign'" == ""
    _pq_check "nolabel keeps variable labels" `"`: variable label price'"' == "Price"
    sysuse auto, clear
    cexport parquet using `"`dir'/auto3.parquet"', replace nometadata
    csql, query(`"SELECT count(*) AS n FROM parquet_kv_metadata('`dir'/auto3.parquet') WHERE decode(key) LIKE 'parqit.%'"') clear
    _pq_check "nometadata" n == 0
    * statistics: DuckDB reads them as the column ranges
    sysuse auto, clear
    cexport parquet using `"`dir'/auto4.parquet"', replace
    csql, query(`"SELECT path_in_schema AS c, stats_min_value AS lo, stats_max_value AS hi, stats_null_count AS nn FROM parquet_metadata('`dir'/auto4.parquet')"') clear
    _pq_check "statistics min" lo == "3291" if c == "price"
    _pq_check "statistics max" hi == "15906" if c == "price"
    _pq_check "statistics nulls" nn == 5 if c == "rep78"
    _pq_check "statistics text" lo == "AMC Concord" & hi == "Volvo 260" if c == "make"
    quietly csql, close
}
else di as text "(metadata checks need csql's DuckDB library; skipped)"

print_summary "cexport_parquet"
global CTOOLS_COMPONENT_COMPLETE "cexport_parquet"
global CTOOLS_CASE_COMPLETE "cexport_parquet"
exit
}

di as error "Unknown cexport case: `__case'"
exit 198
