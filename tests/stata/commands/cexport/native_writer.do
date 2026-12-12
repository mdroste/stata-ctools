/* Native Excel representations, calendar-index storage and large-file dispatch. */
do tests/stata/lib/validate_setup.do
* Load the private oversized-file entry point for the last comparison.
run "build/cexport.ado"
set seed 7318
local dir "temp/cexport_native"
capture mkdir "`dir'"
tempfile base expected
set obs 3
gen long id = _n
gen str20 text = "Citroën ÉÈ ü"
gen double day = td(01mar2020) + _n
gen double stamp = dhms(day, 1, 2, 3) + 125
gen double leap = Cofc(stamp)
gen double generic = _n + .5
format day %-td
format stamp %tcHH:MM:SS.sss
format leap %tC
format generic %tg
save "`base'"

foreach ext in xls xlsx {
    capture noisily {
        foreach opt in "locale(de_DE)" "locale(ZZ_UNKNOWN)" "datestring(%td)" {
            use "`base'", clear
            local cols id text day stamp leap generic
            local options firstrow(variables) sheet("Café") replace `opt'
            export excel `cols' using "`dir'/native.`ext'" if id>=2, `options'
            cexport excel `cols' using "`dir'/output.`ext'" if id>=2, `options' compat(export)
            import excel using "`dir'/native.`ext'", sheet("Café") allstring clear
            save "`expected'", replace
            import excel using "`dir'/output.`ext'", sheet("Café") allstring clear
            cf _all using "`expected'", all
            assert _N==3 & B[2]=="Citroën ÉÈ ü"
        }
    }
    if _rc test_fail "native `ext' date representations, locale and qualifiers" "r(`=_rc')"
    else test_pass "native `ext' date representations, locale and qualifiers"
}

foreach year in 1900 1904 {
    capture noisily {
        use "`base'", clear
        copy "tests/data/excel_dates_`year'.xlsx" "`dir'/`year'.xlsx", replace
        cexport excel day stamp leap generic using "`dir'/`year'.xlsx", sheet(Sheet1, modify) cell(B2) keepcellfmt
        import excel using "`dir'/`year'.xlsx", cellrange(B2:E4) clear
        assert _N==3 & B==td(01mar2020)+_n & E==_n+.5
        assert round(C)==dhms(B,1,2,3)+125 & round(D)==round(C)
    }
    if _rc test_fail "Excel `year' workbook retains dates and fractional seconds" "r(`=_rc')"
    else test_pass "Excel `year' workbook retains dates and fractional seconds"
}

* Recode the SAV dictionary's first print and write formats from numeric
* F to numeric Z. Byte 195 is the first format type in a little-endian SAV.
do tests/stata/lib/byte_files.do
capture noisily {
    use "`base'", clear
    label var id "Code number"
    local path "`dir'/codes.sav"
    cexport spss id using "`path'", replace
    mata: sav = cio_read_file(st_local("path"))
    mata: assert(ascii(substr(sav,195,1))==5 & ascii(substr(sav,199,1))==5)
    mata: cio_write_file(st_local("path"), substr(sav,1,194)+char(15)+substr(sav,196,3)+char(15)+substr(sav,200,.))
    cimport spss using "`path'", clear case(lower)
    confirm numeric variable id
    assert id==_n & "`: format id'"=="%10.0g" & "`: variable label id'"=="Code number"
}
if _rc test_fail "SPSS Z formatting retains numeric data and labels" "r(`=_rc')"
else test_pass "SPSS Z formatting retains numeric data and labels"

capture noisily {
    tempname calendar
    file open `calendar' using "`dir'/testwork.stbcal", write text replace
    file write `calendar' "version 14" _n "dateformat dmy" _n "range 01jan2018 31dec2018" _n ///
        "centerdate 01jan2018" _n "omit dayofweek (Sa Su)" _n
    file close `calendar'
    adopath ++ "`dir'"
    foreach kind in spss sasxport8 {
        use "`base'", clear
        gen double work = bofd("testwork",mdy(1,1,2018) + 7*(_n-1))
        format work %tbtestwork
        label var work "Business day"
        cexport `kind' work using "`dir'/business", replace
        import `kind' using "`dir'/business", clear case(lower)
        confirm numeric variable work
        assert work==5*(_n-1) & "`: variable label work'"=="Business day"
    }
}
if _rc test_fail "SPSS and XPORT8 business dates keep numeric indexes on native reimport" "r(`=_rc')"
else test_pass "SPSS and XPORT8 business dates keep numeric indexes on native reimport"

* Exercise the same dispatch used above the signed SPI limit without
* allocating billions of observations. Load the private handler by name.
capture noisily {
    use "`base'", clear
    capture _cexport_large dbase id using "`dir'/out.dbf" in 2/3, replace
    assert _rc == 920
    capture _cexport_large parquet id using "`dir'/out.parquet" in 2/3, compat(export)
    assert _rc == 920
    capture _cexport_large sasxport5 id using "`dir'/out.xpt" if 0, compat(export) replace
    assert _rc == 920
    foreach kind in dbase delimited spss sasxport5 sasxport8 {
        use "`base'", clear
        _cexport_large `kind' id using "`dir'/subset" in 2/3, compat(export) replace
        assert _N == 3 & id == _n
        if "`kind'" == "sasxport5" import sasxport5 "`dir'/subset.xpt", clear novallabels
        else import `kind' using "`dir'/subset", clear
        rename *, lower
        assert c(k)==1 & _N==2 & id==_n+1
    }
}
if _rc test_fail "oversized export delegation uses the original selection" "r(`=_rc')"
else test_pass "oversized export delegation uses the original selection"
print_summary "cexport reference writer"
global CTOOLS_TEST_COMPLETE "checks"
