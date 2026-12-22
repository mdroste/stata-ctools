/* cexport dates, times and paths with spaces and option-like text. */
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
* SAS datetimes have no leap seconds, so %tC goes to .sas7bdat through
* cofC(): 2020 and 1980 values used to come back 27 and 9 seconds late.
capture noisily {
    clear
    set obs 3
    generate double t = clock("01jan2020 00:00:00", "DMYhms") in 1
    replace t = clock("15jun1980 12:30:00", "DMYhms") in 2
    replace t = clock("01jan1965 08:00:00", "DMYhms") in 3
    generate double tC = Cofc(t)
    format t %tc
    format tC %tC
    cexport sas t tC using "temp/cexport_sas_leap.sas7bdat", replace
    cimport sas using "temp/cexport_sas_leap.sas7bdat", clear
    assert t == clock("01jan2020 00:00:00", "DMYhms") in 1
    assert tC == t
    erase "temp/cexport_sas_leap.sas7bdat"
}
if _rc test_fail "cexport sas writes %tC without leap seconds" "r(`=_rc')"
else test_pass "cexport sas writes %tC without leap seconds"
* STA-02: a Z shapefile without the optional M block round-trips (as native).
capture noisily {
    local f "temp/cexport_shp_znom.shp"
    tempname fh
    file open `fh' using "`f'", write binary replace
    file set `fh' byteorder hilo
    file write `fh' %4bs (9994) %4bs (0) %4bs (0) %4bs (0) %4bs (0) %4bs (0) %4bs (110)
    file set `fh' byteorder lohi
    file write `fh' %4bs (1000) %4bs (13)
    foreach v in 0 0 1 1 1 2 0 0 {
        file write `fh' %8z (`v')
    }
    file set `fh' byteorder hilo
    file write `fh' %4bs (1) %4bs (56)
    file set `fh' byteorder lohi
    file write `fh' %4bs (13) %8z (0) %8z (0) %8z (1) %8z (1) %4bs (1) %4bs (2) %4bs (0)
    file write `fh' %8z (0) %8z (0) %8z (1) %8z (1) %8z (1) %8z (2) %8z (1) %8z (2)
    file close `fh'
    cimport shp using "`f'", clear
    cexport shp using "temp/cexport_shp_znom_out.shp", replace
    checksum "`f'"
    local in = r(checksum)
    checksum "temp/cexport_shp_znom_out.shp"
    assert r(checksum) == `in'
    foreach x in "`f'" "temp/cexport_shp_znom_out.shp" "temp/cexport_shp_znom_out.shx" "temp/cexport_shp_znom_out.dbf" {
        capture erase "`x'"
    }
}
if _rc test_fail "cexport shp writes a Z record without M as imported" "r(`=_rc')"
else test_pass "cexport shp writes a Z record without M as imported"
print_summary "dates_and_paths"
    global CTOOLS_TEST_COMPLETE "checks"
