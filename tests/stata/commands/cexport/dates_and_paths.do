/* Regression contracts for the 21 SEP24_ASTRA_AUDIT findings. */
do tests/stata/lib/validate_setup.do
capture noisily {
    clear
    set obs 3
    gen double day = _n-1
    format day %td
    gen double timestamp = clock("24sep2026 12:34:56.789","DMYhms")+_n
    format timestamp %tc
    gen str10 note = "hello " + string(_n)
    foreach ext in csv xlsx {
        local path "temp/space threads(2) name.`ext'"
        if "`ext'" == "csv" cexport delimited using "`path'", replace
        else cexport excel using "`path'", firstrow(variables) sheet("A sheet") replace
        confirm file "`path'"
        if "`ext'" == "csv" {
            capture cexport delimited using "`path'"
        }
        else {
            capture cexport excel using "`path'"
        }
        assert _rc == 602
    }
    cimport excel using "temp/space threads(2) name.xlsx", firstrow clear
    assert day == _n-1
    assert note == "hello " + string(_n)
    assert abs(timestamp - (clock("24sep2026 12:34:56.789","DMYhms")+_n)) < .1
    cimport excel using "tests/data/excel_dates_1900.xlsx", firstrow clear
    assert day == td(28feb1900) in 1
    * Native Excel import maps fictitious 29feb1900 (serial 60) to 28feb1900.
    assert day == td(28feb1900) in 2
    assert day == td(01mar1900) in 3
    assert day == 0 in 4
    cimport excel using "tests/data/excel_dates_1904.xlsx", firstrow clear
    assert day == td(01jan1904) in 1
    assert day == 0 in 2
}
if _rc test_fail "A05/A06 dates, datetimes, literal export paths" "r(`=_rc')"
else test_pass "A05/A06 dates, datetimes, literal export paths"
print_summary "dates_and_paths"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
