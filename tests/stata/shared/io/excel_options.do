/* Differential native options, workbook mutation, and error atomicity. */
do "tests/stata/lib/io_test_helpers.do"
args root
if `"`root'"' == "" local root "`c(pwd)'/temp/io_excel_options"
capture mkdir "`root'"
set obs 4
gen double v=_n/7
gen double day=mdy(6,17,2020)+_n
format day %td
gen str6 text="str"
replace text="" in 2
foreach ext in xlsx xls {
    export excel using "`root'/numbers.`ext'", replace firstrow(variables)
}
foreach ext in xls xlsx {
    foreach opt in "allstring" "allstring(%9.2f)" "allstring(%21x)" "allstring(%td)" "allstring(%9.0gc)" "allstring(%9.2e)" "allstring(%9.0g) cellrange(:C4)" "cellrange(B2)" "cellrange(:B4)" "firstrow case(l)" "firstrow case(pre)" {
        cio_import_test using "`root'/numbers.`ext'", kind(excel) name("`ext' `opt'") opts(`opt')
    }
}
cio_import_test using "`root'/numbers", kind(excel) name("Excel extensionless prefers xls")
foreach ext in xlsx xls {
    clear
    set obs 3
    gen double x=_n
    replace x=. in 2
    gen str6 text="str"
    replace text="" in 2
    foreach missing in 99 NA {
        export excel using "`root'/nm.`ext'", missing(`missing') replace
        cexport excel using "`root'/cm.`ext'", missing(`missing') replace
        preserve
        import excel using "`root'/nm.`ext'", clear
        mata: cio_ref=cio_snapshot_data()
        import excel using "`root'/cm.`ext'", clear
        mata: cio_compare(cio_ref)
        local rc=cond(`same',0,9)
        cio_record "`ext' missing(`missing')" `rc'
        restore
    }
}

clear
set obs 4
gen double x=_n
gen str8 s="old"
gen double day=mdy(1,1,2020)+_n
format day %td
foreach ext in xlsx xls {
    export excel using "`root'/base.`ext'", firstrow(variables) sheet(Original) replace
    export excel using "`root'/base.`ext'", firstrow(variables) sheet(Untouched)
}
replace x=10+_n
replace s="new"
replace x=. in 2
replace s="" in 2
foreach ext in xlsx xls {
    foreach opt in "sheet(New)" "sheet(Original)" "sheet(Original, modify)" "sheet(Original, replace)" "sheet(Other, modify)" "sheet(Other, replace)" "sheet(Original, modify) keepcellfmt" "sheet(Original) sheetmodify" "sheet(Original) sheetreplace" "sheet(Original, modify) replace" "keepcellfmt" "sheet(Original, replace) keepcellfmt" "sheet(,modify)" "sheet(Original, modify) missing(99)" "sheet(Original, modify) missing(NA)" "sheet(Original, modify) firstrow(var)" {
        copy "`root'/base.`ext'" "`root'/native.`ext'", replace
        copy "`root'/base.`ext'" "`root'/result.`ext'", replace
        capture noisily export excel using "`root'/native.`ext'", `opt' cell(B2)
        local nr=_rc
        capture noisily cexport excel using "`root'/result.`ext'", `opt' cell(B2)
        local cr=_rc
        if `nr'!=`cr' cio_record "`ext' edit error `opt'" 9
        else if `nr' cio_record "`ext' edit error `opt'" 0
        else {
            preserve
            import excel using "`root'/native.`ext'", describe
            local k=r(N_worksheet)
            forvalues i=1/`k' {
                local sh`i' `"`r(worksheet_`i')'"'
            }
            forvalues i=1/`k' {
                import excel using "`root'/native.`ext'", sheet(`"`sh`i''"') clear
                local datalabel : data label
                local sortedby : sortedby
                quietly label dir
                local labelsets `r(names)'
                mata: cio_ref=cio_snapshot_data()
                import excel using "`root'/result.`ext'", sheet(`"`sh`i''"') clear
                local datalabel : data label
                local sortedby : sortedby
                quietly label dir
                local labelsets `r(names)'
                mata: cio_compare(cio_ref)
                local rc=cond(`same',0,9)
                cio_record "`ext' edit `opt' `sh`i''" `rc'
            }
            restore
        }
    }
}
clear
set obs 2
forvalues j=1/8 {
    gen v`j'=_n
}
label var v1 "A"
label var v2 "A"
label var v3 "123"
label var v4 "if"
label var v5 "A B"
label var v6 "C"
label var v7 "ΩABC"
label var v8 "ΩABC"
foreach ext in xls xlsx {
    export excel using "`root'/headers.`ext'", firstrow(varlabels) replace
}
foreach ext in xls xlsx {
    cio_import_test using "`root'/headers.`ext'", kind(excel) name("`ext' duplicate/numeric/reserved/Unicode names") opts(firstrow)
}
* Header fallbacks can displace earlier names, including collision chains.
foreach headers in "B B C" "B C C" "B C B" "C C A" "B 123 C" "B B A" "X X X" "A A A" {
    clear
    set obs 2
    forvalues j=1/3 {
        gen double v`j'=`j'+_n/7
        local header : word `j' of `headers'
        label var v`j' "`header'"
    }
    foreach ext in xls xlsx {
        export excel using "`root'/collisions.`ext'", firstrow(varlabels) replace
    }
    foreach ext in xls xlsx {
        foreach case in preserve lower upper {
            cio_import_test using "`root'/collisions.`ext'", kind(excel) name("`ext' fallback chain `headers' `case'") opts(firstrow case(`case'))
        }
    }
}
* Native resolves raw names before case conversion; a new collision is an
* error. Our error contract also preserves the caller's original dataset.
clear
set obs 2
gen a=_n
gen b=_n+1
label var a "x"
label var b "X"
export excel using "`root'/case_collision.xlsx", firstrow(varlabels) replace
capture noisily import excel using "`root'/case_collision.xlsx", firstrow case(lower) clear
local native_rc=_rc
clear
set obs 2
gen double sentinel=99
label var sentinel "Original label"
format sentinel %12.0g
capture noisily cimport excel using "`root'/case_collision.xlsx", firstrow case(lower) clear
local cr=_rc
capture noisily {
    assert `cr'==`native_rc' & `native_rc'==110
    assert _N==2 & c(k)==1
    assert sentinel==99
    assert "`: variable label sentinel'"=="Original label"
    assert "`: format sentinel'"=="%12.0g"
}
cio_record "Excel case collision preserves original data" `=_rc'
foreach opt in "allstring allstring(%9.2f)" "allstring(%9s)" "allstring(bad)" "case(p)" "cellrange(B2:)" {
    cio_error_test, name("invalid Excel import option `opt'") cmd(excel using "`root'/numbers.xlsx", `opt' clear)
}
clear
set obs 3
gen byte x=_n
cio_export_test, kind(dbase) ext(dbf) name("DBF version(3)") opts(version(3))
foreach ver in 4 III IV iii iv {
    cio_error_test, name("DBF rejects version(`ver')") verb(export) cmd(dbase using "`root'/<side>.dbf", version(`ver') replace)
}
foreach ext in xls xlsx {
    foreach sel in "id=A note=C" "id=B note=D" "empty=D" "x=A y=A" "x y" "x y z w" {
        foreach opt in "" "allstring" "allstring(%9.2f)" {
            cio_import_test using "`root'/numbers.`ext'", kind(excel) name("`ext' selector `sel' `opt'") select(`sel') opts(`opt')
        }
    }
    foreach opt in "locale(UTF-8)" "locale(ISO-8859-1)" "locale(en_US)" "locale(tr_TR)" "locale(bogus)" {
        cio_import_test using "`root'/headers.`ext'", kind(excel) name("`ext' Unicode header `opt'") opts(firstrow `opt')
    }
    cio_error_test, name("`ext' extvarlist conflicts with firstrow") cmd(excel id=A using "`root'/numbers.`ext'", firstrow clear)
    foreach sel in "empty=Z" "id=3" "x=A x=B" {
        cio_error_test, name("`ext' invalid selector `sel'") cmd(excel `sel' using "`root'/numbers.`ext'", clear)
    }
}
* A column list counts from the first column of the imported area: the start of
* cellrange(), or of the data on the sheet. In area.*, A1:E5, a cell holds ten
* times its row plus its column (A is 0); offset.* holds such cells in B2:D4,
* and gap.* a title in A1 over a table in B3:D5, one column of it text.
clear
quietly set obs 5
forvalues j=0/4 {
    gen v`j'=10*_n+`j'
}
foreach ext in xls xlsx {
    quietly export excel using "`root'/area.`ext'", replace
    quietly export excel v1 v2 v3 using "`root'/offset.`ext'" in 2/4, replace cell(B2)
    quietly export excel v0 using "`root'/gap.`ext'" in 1, replace
}
gen str3 text="s"+string(_n)
format v1 %5.2f
foreach ext in xls xlsx {
    quietly export excel v1 text v3 using "`root'/gap.`ext'" in 3/5, cell(B3) sheet("Sheet1", modify)
}
foreach ext in xls xlsx {
    foreach sel in "a b" "a=E b" "a b=C c" "a=D b=C c d" "a b c d e" "a=E b=E c=E d=E e" {
        cio_import_test using "`root'/area.`ext'", kind(excel) name("`ext' column list `sel', cellrange(C3:E5)") select(`sel') opts(cellrange(C3:E5))
        cio_import_test using "`root'/area.`ext'", kind(excel) name("`ext' column list `sel', cellrange(C3)") select(`sel') opts(cellrange(C3))
        cio_import_test using "`root'/area.`ext'", kind(excel) name("`ext' column list `sel', whole sheet") select(`sel')
    }
    * names past the range's last column read the sheet's own next columns
    foreach sel in "a" "a b" "a b c" "a b c d" "a=D b c d" {
        foreach opt in "" "allstring" {
            cio_import_test using "`root'/area.`ext'", kind(excel) name("`ext' column list `sel', cellrange(C3:D4) `opt'") select(`sel') opts(cellrange(C3:D4) `opt')
        }
    }
    foreach sel in "a" "a b" "a=B b" "a=D b" "a b=C c" "a=E b c" "a b c d e" {
        cio_import_test using "`root'/offset.`ext'", kind(excel) name("`ext' column list `sel', data from B2") select(`sel')
    }
    foreach opt in "" "cellrange(A3:D5)" "cellrange(A3)" "cellrange(B3:C5)" "cellrange(B3:B4)" {
        foreach sel in "a" "a b" "a=C b" {
            if "`opt'"=="cellrange(B3:B4)" & "`sel'"=="a=C b" continue
            cio_import_test using "`root'/gap.`ext'", kind(excel) name("`ext' column list `sel', data below a title `opt'") select(`sel') opts(`opt')
        }
    }
    foreach sel in "a=B" "a=F" "a=A b" "a b c d e f" "a=E b c d e f" {
        cio_error_test, name("`ext' column list `sel' outside cellrange(C3:E5)") cmd(excel `sel' using "`root'/area.`ext'", clear cellrange(C3:E5)) expect(198) sentinel
    }
    foreach sel in "a=E" "a=B" "a b c d e" "a=D b c d e" {
        cio_error_test, name("`ext' column list `sel' outside cellrange(C3:D4)") cmd(excel `sel' using "`root'/area.`ext'", clear cellrange(C3:D4)) expect(198)
    }
    foreach sel in "a=A b" "a=F" "a b c d e f" {
        cio_error_test, name("`ext' column list `sel' outside data from B2") cmd(excel `sel' using "`root'/offset.`ext'", clear) expect(198)
    }
    cio_error_test, name("`ext' seven names on a five-column sheet") cmd(excel a=E b c d e f g using "`root'/area.`ext'", clear) expect(198)
}
foreach ext in xls xlsx {
    foreach opt in "firstrow" "firstrow allstring" "firstrow allstring(%9.2f)" {
        cio_import_test using "`root'/display_formats.`ext'", kind(excel) name("`ext' built-in/custom date and time formats `opt'") opts(`opt')
    }
}
do "tests/stata/lib/io_excel_formulas.do" "`root'"
foreach ext in xls xlsx {
    foreach opt in "clear" "firstrow" "allstring" "sheet(Formats)" "cellrange(A1)" "detail" {
        cio_error_test, name("`ext' describe rejects `opt'") cmd(excel using "`root'/display_formats.`ext'", describe `opt')
    }
    foreach corruption in invalid truncated {
        cio_import_state_test using "`root'/`ext'_`corruption'.`ext'", kind(excel) state(changed) opts(describe)
    }
}
* cellrange() must lie within the worksheet's data area, as in native. Column
* B has a value only below the range, so A1:B2 is still inside it.
clear
set obs 5
gen a=_n
gen b=cond(_n==5,9,.)
quietly export excel using "`root'/late_column.xls", replace
quietly export excel using "`root'/late_column.xlsx", replace
foreach ext in xls xlsx {
    cio_import_test using "`root'/late_column.`ext'", kind(excel) name("`ext' cellrange inside a later data column") opts(cellrange(A1:B2))
    foreach range in "A1:C2" "A1:B6" "C1:C2" "A6:B6" "A1:IV3" "A1:A65536" "C3" {
        cio_error_test, name("`ext' cellrange(`range') outside the data area") cmd(excel using "`root'/late_column.`ext'", clear cellrange(`range')) expect(198)
    }
}
* More columns than maxvar, and a lone value at XFD1048576 (17 billion dense
* cells), fail before the data in memory is replaced.
quietly putexcel set "`root'/wide.xlsx", replace
quietly putexcel A1 = 1
quietly putexcel XFD1 = 2
quietly putexcel save
quietly putexcel set "`root'/far.xlsx", replace
quietly putexcel A1 = 1
quietly putexcel XFD1048576 = 2
quietly putexcel save
cio_error_test, name("xlsx columns beyond maxvar keep the data") cmd(excel using "`root'/wide.xlsx", clear) expect(900) sentinel
clear
quietly set obs 2
gen long sentinel=99
capture noisily cimport excel using "`root'/far.xlsx", clear
local cr=_rc
local kept=c(k)==1 & _N==2 & sentinel[1]==99
cio_record "xlsx cell at XFD1048576 fails with r(909)" `=cond(`cr'==909 & `kept',0,9)'
* sheet(..., modify) on workbooks whose rows or cells omit their optional r
* attributes, and on one with no styles part: compare with native's edit.
foreach book in norcells norboth nostyles {
    foreach who in export cexport {
        copy "`root'/positions_`book'.xlsx" "`root'/positions_`book'_`who'.xlsx", replace
        clear
        quietly set obs 3
        gen x=9000+_n
        quietly `who' excel x using "`root'/positions_`book'_`who'.xlsx", sheet("Sheet1", modify) cell(B2)
    }
    quietly import excel using "`root'/positions_`book'_export.xlsx", clear
    tempfile edited
    quietly save `edited'
    capture noisily import excel using "`root'/positions_`book'_cexport.xlsx", clear
    local rc=_rc
    if !`rc' {
        capture cf _all using `edited', all
        local rc=_rc
    }
    cio_record "xlsx modify of positions_`book' matches native" `rc'
}
* Reject invalid UTF-8 without changing the destination. Windows Stata can
* accept the invalid byte, while native export on other platforms rejects it.
clear
quietly set obs 2
gen str10 s=cond(_n==1,"caf"+char(233),"ok")
capture noisily export excel using "`root'/invalid_utf8_native.xlsx", replace
local nr=_rc
if c(os) != "Windows" cio_record "xlsx native export rejects invalid UTF-8 with r(9901)" `=cond(`nr' == 9901, 0, 9)'
quietly export excel using "`root'/invalid_utf8.xlsx" in 2, replace
quietly checksum "`root'/invalid_utf8.xlsx"
local before=r(checksum)
foreach mode in replace modify {
    local opt replace
    if "`mode'"=="modify" local opt `"sheet("Sheet1", modify)"'
    capture noisily cexport excel using "`root'/invalid_utf8.xlsx", `opt'
    local cr=_rc
    quietly checksum "`root'/invalid_utf8.xlsx"
    cio_record "xlsx invalid UTF-8 `mode' leaves the workbook unchanged" `=cond(`cr'==9901 & r(checksum)==`before',0,9)'
}
* XLS modify of a worksheet that embeds a chart substream: the chart is kept
* and both sheets stay readable. (Native's own edit of this file empties them.)
copy "`root'/chart_in_sheet.xls" "`root'/chart_in_sheet_edit.xls", replace
clear
quietly set obs 2
gen c=_n+6
capture noisily cexport excel c using "`root'/chart_in_sheet_edit.xls", sheet("Data", modify) cell(D2)
local rc=_rc
if !`rc' {
    capture noisily import excel using "`root'/chart_in_sheet_edit.xls", sheet("Data") clear
    local rc=_rc
    if !`rc' local rc=cond(_N==4 & c(k)==4 & A[2]==11 & B[4]==32 & D[2]==7 & D[3]==8 & missing(D[1]),0,9)
}
if !`rc' {
    capture noisily import excel using "`root'/chart_in_sheet_edit.xls", sheet("Other") clear
    local rc=cond(_rc,_rc,cond(_N==3 & A[3]==102,0,9))
}
cio_record "xls modify keeps an embedded chart substream" `rc'
* A chart sheet first: cimport reads the first worksheet, rejects sheet("Chart1")
* (error 601) for import and export, and describe lists it without a range.
quietly import excel using "`root'/chart_sheet_first.xls", sheet("Data") clear
tempfile first_worksheet
quietly save `first_worksheet'
capture noisily cimport excel using "`root'/chart_sheet_first.xls", clear
local rc=_rc
if !`rc' {
    capture cf _all using `first_worksheet', all
    local rc=_rc
}
cio_record "xls default sheet skips a chart sheet" `rc'
capture noisily {
    cimport excel using "`root'/chart_sheet_first.xls", compat(import) clear
    assert c(k)==0 & _N==0
    cimport excel using "`root'/chart_sheet_first.xls", sheet("Data") compat(import) clear
    cf _all using `first_worksheet', all
}
cio_record "xls compat(import) uses first tab unless sheet() specified" `=_rc'
capture noisily cimport excel using "`root'/chart_sheet_first.xls", sheet("Chart1") clear
cio_record "xls sheet() naming a chart sheet fails" `=cond(_rc==601,0,9)'
cio_workbook_test using "`root'/chart_sheet_first.xls", name("xls describe lists a chart sheet without a range")
quietly checksum "`root'/chart_sheet_first.xls"
local before=r(checksum)
clear
quietly set obs 1
gen c=9
capture noisily cexport excel c using "`root'/chart_sheet_first.xls", sheet("Chart1", modify) cell(B2)
local cr=_rc
quietly checksum "`root'/chart_sheet_first.xls"
cio_record "xls modify of a chart sheet fails and keeps the file" `=cond(`cr'==601 & r(checksum)==`before',0,9)'
foreach book in legacy chart_only {
    capture noisily {
        local name = cond("`book'" == "legacy", "Data", "Chart1")
        local path "`root'/`book'.xls"
        quietly checksum "`path'"
        local before = r(checksum)
        foreach mode in "" "compat(export)" {
            capture cexport excel c using "`path'", sheet("`name'", modify) cell(B2) `mode'
            local rc = _rc
            assert `rc' == cond("`mode'"!="",602,cond("`book'"=="legacy",610,601))
            quietly checksum "`path'"
            assert r(checksum)==`before'
        }
    }
    cio_record "`book' refuses unsafe edits with original bytes intact" `=_rc'
}
capture noisily {
    tempfile expected
    cimport excel using "`root'/legacy.xls", clear
    assert A[1]=="Café" & A[2]=="42"
    foreach loc in de_DE ZZ_UNKNOWN {
        import excel using "`root'/legacy.xls", clear locale("`loc'")
        save "`expected'", replace
        cimport excel using "`root'/legacy.xls", clear locale("`loc'") compat(import)
        cf _all using "`expected'", all
    }
}
cio_record "BIFF5 code page and explicit locale agree with import excel" `=_rc'
* Header names as native: Unicode letters, decimal digits and underscores of
* the first 32 characters, leading digits dropped, validity judged in the
* requested case (so _cons and str10 stand under upper).
clear
quietly set obs 2
local headers `"1st_name|2019_revenue|3M|9 lives|12|٣x|a|1a|Ünïcödé_ñame|école|Straße|ǅb|µm|x²y|a€b|mad½z|ßßßßßßßßßßßßßßßß|1234567890bcdefghijklmnopqrstuvwxyzABC|€€€€€€€€€€€€€€€€€€€€€€€€€€€€€€€€€xyz"'
mata: _h = tokens(st_local("headers"), "|"); _h = select(_h, _h :!= "|")
mata: for (_j = 1; _j <= cols(_h); _j++) (void) st_addvar("double", "v" + strofreal(_j))
mata: for (_j = 1; _j <= cols(_h); _j++) st_varlabel(_j, _h[_j])
mata: mata drop _h _j
foreach v of varlist _all {
    quietly replace `v' = _n
}
foreach ext in xls xlsx {
    export excel using "`root'/unicode_headers.`ext'", firstrow(varlabels) replace
    foreach case in preserve lower upper {
        cio_import_test using "`root'/unicode_headers.`ext'", kind(excel) name("`ext' Unicode and digit header names `case'") opts(firstrow case(`case'))
    }
}
* Native creates _cons and str# headers as named (an error, r(198)), but they
* stand as _CONS and STR10 under case(upper).
foreach header in _cons str10 {
    foreach ext in xls xlsx {
        clear
        quietly set obs 2
        gen double v1 = _n
        gen double v2 = _n
        label var v1 "`header'"
        label var v2 "other"
        quietly export excel using "`root'/reserved_header.`ext'", firstrow(varlabels) replace
        cio_import_test using "`root'/reserved_header.`ext'", kind(excel) name("`ext' header `header' under case(upper)") opts(firstrow case(upper))
        foreach case in preserve lower {
            cio_error_test, name("`ext' header `header' fails as native under case(`case')") cmd(excel using "`root'/reserved_header.`ext'", firstrow case(`case') clear) expect(198) sentinel
        }
    }
}
* Long sheet names, entity-heavy names, more than 256 sheets, and cells without
* a value at the edges of the used range (excel_import_fixtures).
local cjk "東日本営業本部売上実績四半期報告書第三版改訂済み最終"
mata: st_local("amp", invtokens(tokens("A B C D E F G H I J K L M N O P"), "&"))
foreach s in `"`cjk'"' `"`amp'"' "Plain" {
    cio_import_test using "`root'/sheet_names.xlsx", kind(excel) name("xlsx sheet() with a long or entity-heavy name") opts(sheet(`"`s'"') firstrow)
}
cio_workbook_test using "`root'/sheet_names.xlsx", name("xlsx describe long and entity-heavy sheet names")
foreach s in Sheet1 Sheet256 Sheet257 Sheet300 {
    cio_import_test using "`root'/many_sheets.xlsx", kind(excel) name("xlsx sheet(`s') of 300 sheets") opts(sheet(`s'))
}
cio_workbook_test using "`root'/many_sheets.xlsx", name("xlsx describe 300 sheets")
foreach f in styled rowcells emptyv emptystr emptyis formula error errall leadcol {
    foreach opt in "" "firstrow" "allstring" {
        cio_import_test using "`root'/gap_`f'.xlsx", kind(excel) name("xlsx used range with valueless cells `f' `opt'") opts(`opt')
    }
    cio_workbook_test using "`root'/gap_`f'.xlsx", name("xlsx describe used range with valueless cells `f'")
}
* Malformed and reversed cellrange() corners fail with r(198), keeping the data.
foreach ext in xls xlsx {
    foreach range in "A1:C" "A1:D2000000" "1:10" "D10:A1" "A0:C5" "XFE1:XFF3" "A1:C5x" "B2:A3" {
        cio_error_test, name("`ext' malformed cellrange(`range') fails and keeps the data") cmd(excel using "`root'/late_column.`ext'", clear cellrange(`range')) expect(198) sentinel
    }
}
* ZIP part sizes are checked before anything is allocated: a declared size
* its deflate data cannot reach fails as native (r(603)), and a part beyond
* c(max_memory) fails with r(909). Neither replaces the data in memory.
cio_error_test, name("xlsx part declaring a false size fails as native") cmd(excel using "`root'/zip_declared.xlsx", clear) expect(603) sentinel
clear
quietly set max_memory 100m
quietly set obs 1
gen byte sentinel=7
capture noisily cimport excel using "`root'/zip_150mb.xlsx", clear
local cr=_rc
capture assert c(k)==1 & sentinel==7
local kept=!_rc
clear
quietly set max_memory .
capture noisily cimport excel using "`root'/zip_150mb.xlsx", clear
cio_record "xlsx part beyond max_memory fails with r(909)" `=cond(`cr'==909 & `kept' & !_rc & _N==3,0,9)'
* A chart embedded in an XLS worksheet keeps its cached values to itself.
foreach sheet in Data Other {
    cio_import_test using "`root'/chart_in_sheet.xls", kind(excel) name("xls worksheet with an embedded chart `sheet'") opts(sheet(`sheet'))
}
cio_workbook_test using "`root'/chart_in_sheet.xls", name("xls describe a worksheet with an embedded chart")
* Numbers in string columns read as native's %18.0g text; numeric header
* cells label their variables with that text.
foreach ext in xls xlsx {
    foreach opt in "" "allstring" "firstrow" "firstrow allstring" {
        cio_import_test using "`root'/string_numbers.`ext'", kind(excel) name("`ext' numbers in a string column `opt'") opts(`opt')
    }
}
* Value text: a non-number reads as 0 and a number prefix as that number;
* a formula text result decodes _xHHHH_ escapes.
foreach opt in "" "allstring" {
    cio_import_test using "`root'/value_text.xlsx", kind(excel) name("xlsx cell value text `opt'") opts(`opt')
}
cio_import_test using "`root'/numeric_headers.xlsx", kind(excel) name("xlsx numeric header labels") opts(firstrow)
/* cexport excel options compared with export excel: rc and every worksheet
   (name, range and contents) of the resulting workbook. */
capture program drop _g4b_book
program define _g4b_book
    args file
    mata: _g4b_state = J(1, 0, "")
    capture quietly import excel using "`file'", describe
    if _rc exit
    local n = r(N_worksheet)
    forvalues j = 1/`n' {
        local s`j' `"`r(worksheet_`j')'"'
        mata: _g4b_state = _g4b_state, st_global("r(worksheet_`j')"), st_global("r(range_`j')")
    }
    forvalues j = 1/`n' {
        capture quietly import excel using "`file'", sheet(`"`s`j''"') allstring clear
        if !_rc & _N {
            mata: _g4b_state = _g4b_state, invtokens(vec(st_sdata(., .))')
        }
    }
end
capture program drop _g4b_excel
program define _g4b_excel
    syntax, root(string) name(string) [opts(string asis) setup(string asis) ext(string) vars(string) sel(string asis)]
    if "`ext'" == "" local ext xlsx
    * cio_record displays the name in double quotes
    mata: st_local("name", subinstr(st_local("name"), char(34), char(39)))
    tempfile data
    quietly save `data'
    foreach side in native result {
        local cmd = cond("`side'" == "native", "export", "cexport")
        local f "`root'/g4b_`side'.`ext'"
        capture erase "`f'"
        if `"`setup'"' != "" {
            quietly export excel using "`f'", sheet("a") replace
            quietly export excel using "`f'", sheet("Sheet1")
            quietly keep in 1/2
            quietly replace price = -1
        }
        capture noisily `cmd' excel `vars' using "`f'" `sel', `opts'
        local rc_`side' = _rc
        _g4b_book "`f'"
        mata: _g4b_`side' = _g4b_state
        use `data', clear
    }
    mata: st_local("same", strofreal(_g4b_native == _g4b_result))
    cio_record "`name' (native rc=`rc_native', C rc=`rc_result')" `=cond(`rc_native' == `rc_result' & `same', 0, 9)'
end
sysuse auto, clear
quietly keep in 1/3
keep make price
foreach o in `"sheet("a", modify) sheetreplace"' `"sheet("a", replace) sheetmodify"' `"sheet("a", modify replace)"' `"sheet("a", replace modify)"' `"sheet("a", rep mod)"' `"sheet("a", modify modify)"' "sheetmodify" "sheetreplace" "sheetmodify sheetreplace" "sheetreplace replace" {
    _g4b_excel, root("`root'") name(`"excel `o'"') opts(`o') setup(yes)
}
foreach o in `"sheet(`"a" b"')"' `"sheet(`""a""')"' `"sheet(a b)"' `"sheet("a" b)"' `"sheet("a b")"' `"sheet(a, bogus)"' {
    _g4b_excel, root("`root'") name(`"excel `o'"') opts(`o')
}
/* A value-labeled variable with a 32-character name */
clear
quietly set obs 3
gen byte respondent_employment_status_cat = _n
label define g4b_emp 1 "employed" 2 "unemployed"
label values respondent_employment_status_cat g4b_emp
_g4b_excel, root("`root'") name("excel labeled 32-character name") opts(replace firstrow(variables))
/* Zero observations: r(2000); an empty selection: r(198) */
sysuse auto, clear
foreach ext in xlsx xls {
    _g4b_excel, root("`root'") name("`ext' empty selection") vars(price) sel(if price < 0) opts(replace) ext(`ext')
    preserve
    quietly drop in 1/l
    _g4b_excel, root("`root'") name("`ext' zero observations") vars(price) opts(replace) ext(`ext')
    _g4b_excel, root("`root'") name("`ext' zero observations firstrow") vars(price) opts(replace firstrow(variables)) ext(`ext')
    restore
}
/* An existing file that is not a workbook, without replace or with modify */
foreach ext in xlsx xls {
    foreach o in "" `"sheet("x", modify)"' {
        local what = cond(`"`o'"' == "", "", "with sheet(x, modify)")
        foreach side in native result {
            capture erase "`root'/notbook_`side'.`ext'"
            file open fh using "`root'/notbook_`side'.`ext'", write text replace
            file write fh "not a workbook" _n
            file close fh
        }
        cio_error_test, name("`ext' existing non-workbook `what'") verb(export) cmd(excel price using "`root'/notbook_<side>.`ext'", `o') rcname
    }
}
/* More than 256 columns to .xls */
clear
quietly set obs 2
forvalues i = 1/257 {
    quietly gen byte v`i' = `i'
}
_g4b_excel, root("`root'") name("xls 257 columns") opts(replace) ext(xls)
/* keepcellfmt: numbers keep the cell's format, dates get a date format */
foreach ext in xlsx xls {
    foreach side in native result {
        local cmd = cond("`side'" == "native", "export", "cexport")
        clear
        quietly set obs 5
        forvalues j = 1/4 {
            quietly gen double c`j' = _n * `j' + 0.5
        }
        quietly export excel using "`root'/keep_`side'.`ext'", replace
        clear
        quietly set obs 3
        gen double n = _n + 0.25
        gen d = td(01mar2021) + _n
        format d %td
        gen double t = clock("01jan2021 01:02:03", "DMYhms") + _n
        format t %tc
        capture noisily `cmd' excel using "`root'/keep_`side'.`ext'", sheet("Sheet1", modify) cell(B2) keepcellfmt
        local rc_`side' = _rc
        quietly import excel using "`root'/keep_`side'.`ext'", clear
        mata: _g4b_`side' = J(1, 0, "")
        foreach v of varlist _all {
            mata: _g4b_`side' = _g4b_`side', st_varformat("`v'"), invtokens(strofreal(st_data(., "`v'"), "%21x")')
        }
    }
    mata: st_local("same", strofreal(_g4b_native == _g4b_result))
    cio_record "`ext' keepcellfmt with dates (native rc=`rc_native', C rc=`rc_result')" `=cond(`rc_native' == `rc_result' & `same', 0, 9)'
}
/* %tb converts through its business calendar; %tg is written as its number.
   (Native writes %tb as empty text and %tg as a datetime.) */
file open fh using "`root'/g4bcal.stbcal", write text replace
file write fh "version 14" _n "purpose " _char(34) "Mon-Fri 2018" _char(34) _n "dateformat dmy" _n ///
    "range 01jan2018 31dec2018" _n "centerdate 01jan2018" _n "omit dayofweek (Sa Su)" _n
file close fh
adopath ++ "`root'"
foreach ext in xlsx xls {
    clear
    quietly set obs 3
    gen double day = mdy(1, 1, 2018) + 7 * (_n - 1)
    gen double bd = bofd("g4bcal", day)
    format bd %tbg4bcal
    gen double bd2 = bd
    format bd2 %tbg4bcal:CCYY-NN-DD
    gen double g = _n + 0.5
    format g %tg
    capture noisily cexport excel bd bd2 g using "`root'/tb.`ext'", replace firstrow(variables)
    local rc = _rc
    if !`rc' {
        tempfile orig
        quietly save `orig'
        quietly import excel using "`root'/tb.`ext'", firstrow clear
        quietly merge 1:1 _n using `orig', keepusing(day) nogenerate
        local fbd : format bd
        local fg : format g
        quietly count if bd != day | bd2 != day | g != _n + 0.5
        local rc = cond(r(N) == 0 & substr("`fbd'", 1, 3) == "%td" & substr("`fg'", 1, 3) != "%td" & substr("`fg'", 1, 3) != "%tc", 0, 9)
    }
    cio_record "`ext' %tb through its calendar, %tg as a number" `rc'
}
/* Cell formats as export excel assigns them, read back from every cell of
   the workbook: 0.00 for .2f, #,##0.00 for .2fc, #,##0 for gc, 0.00E+00
   for .2e, 0 for other numbers; m/d/yy for dates, m/d/yy h:mm for date and
   time, h:mm:ss AM/PM when a %tc format starts with an hour, minute or
   am/pm code; blanks keep the column's format; under missing(#) numbers
   are General; keepcellfmt keeps old formats except for dates. Formats
   with seconds as s (native writes empty text), %-td and %-tc are
   documented differences and not listed. */
capture program drop _h4b_formats
program define _h4b_formats
    syntax, root(string) name(string) ext(string) [setup(string) opts(string asis) select(string)]
    tempfile source
    quietly save `source'
    foreach side in native result {
        local cmd = cond("`side'" == "native", "export", "cexport")
        use `source', clear
        if "`setup'" != "" {
            preserve
            clear
            quietly set obs 4
            forvalues j = 1/6 {
                quietly gen double c`j' = _n * `j' + 0.5
                format c`j' %9.2fc
            }
            quietly replace c6 = td(01jan2020) + _n
            format c6 %td
            gen str3 c7 = "abc"
            quietly export excel using "`root'/h4b_`side'.`ext'", replace
            restore
        }
        else capture erase "`root'/h4b_`side'.`ext'"
        capture noisily `cmd' excel `select' using "`root'/h4b_`side'.`ext'", `opts'
        local rc_`side' = _rc
        mata: cio_excel_styles_out = J(0, 1, "")
        if !`rc_`side'' cio_excel_styles using "`root'/h4b_`side'.`ext'", scratch("`root'/h4b_unz_`side'_`ext'")
        mata: _h4b_`side' = cio_excel_styles_out
        capture mata: mata drop cio_excel_styles_out
    }
    mata: st_local("same", strofreal(rows(_h4b_native) == rows(_h4b_result) & rows(_h4b_native) > 0 ? all(_h4b_native :== _h4b_result) : 0))
    if !`same' mata: cio_wb_diff(_h4b_native, _h4b_result)
    cio_record "`ext' cell formats: `name' (native rc=`rc_native', C rc=`rc_result')" `=cond(`rc_native' == `rc_result' & !`rc_native' & `same', 0, 9)'
    use `source', clear
end
set seed 20261103
clear
quietly set obs 3
local i 0
foreach f in %9.0g %9.2f %-9.2f %09.2f %10.2fc %-10.2fc %9.0fc %9.1fc %12.0gc %9.2gc %9,0gc %9.2e %10.3e %5.1f %9,2f %9,2fc %10.4g %21x %8L %tg ///
    %td %tdCCYY-NN-DD %tdDDmonCCYY %tm %tq %tw %th %ty %d %tc %tcDDmonCCYY_HH:MM:SS %tcCCYY-NN-DD %tcSS %tc_HH:MM ///
    %tcHH:MM %tcHH:MM:SS %tchh:MM_am %tcHH %tcMM:SS %tcmm %tca.m. %tcmon %tcm %tC %tCHH:MM {
    local ++i
    quietly gen double v`i' = 1234.5678 + runiform()
    if substr("`f'", 1, 3) == "%td" | "`f'" == "%d" quietly replace v`i' = 21000 + _n
    if inlist(substr("`f'", 1, 3), "%tc", "%tC") quietly replace v`i' = 1.9e12 + _n * 3600123
    if inlist("`f'", "%tm", "%tq", "%tw", "%th") quietly replace v`i' = 700 + _n
    if "`f'" == "%ty" quietly replace v`i' = 2000 + _n
    quietly replace v`i' = . in 2
    format v`i' `f'
}
gen byte b = _n
gen long l = 100000 * _n
gen float fl = _n / 4
gen str4 s = "t" + string(_n)
foreach ext in xlsx xls {
    _h4b_formats, root("`root'") ext(`ext') name("display formats") opts(replace firstrow(variables))
    _h4b_formats, root("`root'") ext(`ext') name("display formats, missing(99)") opts(replace missing(99))
    _h4b_formats, root("`root'") ext(`ext') name("display formats, missing(NA)") opts(replace missing("NA"))
    _h4b_formats, root("`root'") ext(`ext') name("display formats, keepcellfmt") opts(keepcellfmt)
    _h4b_formats, root("`root'") ext(`ext') name("display formats, keepcellfmt replace") opts(keepcellfmt replace)
    _h4b_formats, root("`root'") ext(`ext') name("modify over formatted cells") select(v2 v5 v9 v12 v1 v21 v30 v35 s) opts(sheet("Sheet1", modify) cell(A2)) setup(yes)
    _h4b_formats, root("`root'") ext(`ext') name("modify keepcellfmt over formatted cells") select(v2 v5 v9 v12 v1 v21 v30 v35 s) opts(sheet("Sheet1", modify) cell(A2) keepcellfmt) setup(yes)
    _h4b_formats, root("`root'") ext(`ext') name("new sheet keepcellfmt") select(v2 v21 v30 s) opts(sheet("Other", modify) keepcellfmt) setup(yes)
    _h4b_formats, root("`root'") ext(`ext') name("new sheet") select(v2 v21 v30 s) opts(sheet("Other")) setup(yes)
    _h4b_formats, root("`root'") ext(`ext') name("sheet replace keepcellfmt") select(v2 v21 v30 s) opts(sheet("Sheet1", replace) keepcellfmt) setup(yes)
}
/* Date and time cells display as native's: import excel, allstring renders
   each through its cell format. */
foreach ext in xlsx xls {
    foreach side in native result {
        local cmd = cond("`side'" == "native", "export", "cexport")
        capture noisily `cmd' excel v21-v43 using "`root'/h4b_show_`side'.`ext'", replace firstrow(variables)
        local rc_`side' = _rc
        preserve
        quietly import excel using "`root'/h4b_show_`side'.`ext'", allstring firstrow clear
        mata: _h4b_`side' = st_sdata(., .)
        restore
    }
    mata: st_local("same", strofreal(rows(_h4b_native) == rows(_h4b_result) & cols(_h4b_native) == cols(_h4b_result) ? all(_h4b_native :== _h4b_result) : 0))
    cio_record "`ext' date and time cells display as native (native rc=`rc_native', C rc=`rc_result')" `=cond(`rc_native' == `rc_result' & `same', 0, 9)'
}
capture mata: mata drop _h4b_native _h4b_result
/* Worksheet names Excel refuses fail r(9901) after the range checks and
   after loading an existing workbook; with sheet(), a file that is not a
   workbook cannot be loaded (603). */
clear
quietly set obs 2
gen a = _n
quietly export excel using "`root'/h4b_valid.xlsx", replace
quietly export excel using "`root'/h4b_valid.xls", replace
local long = 32 * "x"
local e32 = 32 * "é"
foreach ext in xlsx xls {
    foreach s in "'a'" "'a" "a'" "'" "a[b" "a]b" "a:b" "a*b" "a?b" "a/b" "a\b" "`long'" "`e32'" "a'b" "History" {
        foreach o in "replace" "existing" "modify" "cell(ZZZZ1) replace" "notbook" "notbook modify" {
            local opts = cond("`o'" == "existing", "", subinstr("`o'", "notbook", "", 1))
            local opts = subinstr("`opts'", "modify", "", 1)
            foreach side in native result {
                capture erase "`root'/h4b_sheet_`side'.`ext'"
                if inlist("`o'", "existing", "modify") copy "`root'/h4b_valid.`ext'" "`root'/h4b_sheet_`side'.`ext'"
                if strpos("`o'", "notbook") {
                    file open fh using "`root'/h4b_sheet_`side'.`ext'", write text replace
                    file write fh "not a workbook" _n
                    file close fh
                }
            }
            local sheet = cond(strpos("`o'", "modify"), ", modify", "")
            cio_error_test, name("`ext' sheet name [`s'] `o'") verb(export) cmd(excel using "`root'/h4b_sheet_<side>.`ext'", sheet("`s'"`sheet') `opts') rcname
        }
    }
}
adopath - "`root'"
capture mata: mata drop _g4b_state _g4b_native _g4b_result
* Date and time cells: display formats of mixed columns (times of day and
* elapsed times, custom formats), their text in string columns (also beyond
* 9999), date-styled header labels, cells without s= (cellXfs[0] a date),
* UTF-16 parts, and long text under allstring() with a format.
foreach opt in "" "allstring" {
    cio_import_test using "`root'/format_mix.xlsx", kind(excel) name("xlsx time and custom formats `opt'") opts(`opt')
    cio_import_test using "`root'/format_text.xlsx", kind(excel) name("xlsx date text in string columns `opt'") opts(`opt')
    cio_import_test using "`root'/style_zero.xlsx", kind(excel) name("xlsx cells without a style `opt'") opts(`opt')
}
cio_import_test using "`root'/format_header.xlsx", kind(excel) name("xlsx date-styled header labels") opts(firstrow)
foreach tag in le be {
    cio_import_test using "`root'/utf16_`tag'.xlsx", kind(excel) name("xlsx UTF-16 `tag' parts") opts(firstrow)
}
cio_import_test using "`root'/long_text.xlsx", kind(excel) name("xlsx long text allstring(%9.2f)") opts(firstrow allstring("%9.2f"))
cio_import_test using "`root'/long_text.xlsx", kind(excel) name("xlsx long text allstring(%20.0g)") opts(firstrow allstring("%20.0g"))
cio_import_test using "`root'/long_text.xlsx", kind(excel) name("xlsx long text allstring") opts(firstrow allstring)
foreach fixture in entity_bad_text entity_bad_number entity_bad_attribute {
    foreach recovery in "" "snapshot" {
        clear
        set obs 2
        gen sentinel = 100 + _n
        tempfile original
        quietly save `original', replace
        capture noisily cimport excel using "`root'/`fixture'.xlsx", clear `recovery'
        local rc = _rc
        * The XLSX reader reports malformed XML as r(610).
        capture noisily {
            assert `rc' == 610
            cf _all using `original', all
        }
        cio_record "xlsx rejects `fixture' and restores data `recovery'" `=_rc'
    }
}
capture noisily {
    cimport excel using "`root'/entity_valid.xlsx", clear
    assert A == 1 & B == 100 & C == "&bogus;"
}
cio_record "xlsx valid numeric entities and literal CDATA" `=_rc'
* ISO 8601 date cells (t="d"), ordinary and strict: import excel reads the
* year as a number or leaves the cell missing, so the values are given here.
foreach fixture in iso_dates iso_strict {
    capture noisily {
        cimport excel using "`root'/`fixture'.xlsx", clear
        assert A == mdy(3,15,2024) in 1
        assert A == mdy(12,31,1999) in 2
        assert missing(A) in 3
        assert round(B) == clock("15mar2024 12:30:01","DMYhms") in 1
        assert round(B) == clock("31dec1999 00:00:00.500","DMYhms") in 2
        assert substr("`: format A'",1,3) == "%td"
        assert substr("`: format B'",1,3) == "%tc"
    }
    cio_record "xlsx ISO 8601 dates `fixture'" `=_rc'
}
* sheet(, modify) without keepcellfmt: text, value labels, missing(NA) and
* the empty string keep the format of the cell they overwrite; numbers do not
capture program drop _h5_cell_style
program define _h5_cell_style
    args book cell target
    local here `"`c(pwd)'"'
    capture mkdir "temp/io_cell_style"
    copy "`book'" "temp/io_cell_style/book.zip", replace
    quietly cd "temp/io_cell_style"
    capture noisily {
        quietly unzipfile book.zip, replace
        mata: _xml = cio_read_file("xl/worksheets/sheet1.xml")
        mata: st_local("style", regexm(_xml, `"<c [^>]*r="`cell'"[^>]*>"') ? regexs(0) : "")
        mata: st_local("style", regexm(st_local("style"), `" s="([0-9]+)""') ? regexs(1) : "none")
    }
    local rc = _rc
    quietly cd `"`here'"'
    if `rc' exit `rc'
    c_local `target' `style'
end
capture noisily {
    clear
    set obs 4
    foreach v in a b c {
        gen `v' = "old"
    }
    export excel using "`root'/styled.xlsx", replace sheet(One)
    putexcel set "`root'/styled.xlsx", modify sheet(One)
    putexcel A1:C4, italic fpattern(solid, green) nformat("0.00")
    putexcel save
    foreach cell in A1 A2 A3 B1 B2 B3 C2 {
        _h5_cell_style "`root'/styled.xlsx" `cell' old`cell'
    }
    clear
    set obs 3
    gen str4 name = "nm" + string(_n) if _n != 2
    gen z = 1.5*_n if _n != 2
    gen byte lab = 1
    label define _h5_lab 1 "one", replace
    label values lab _h5_lab
    cexport excel using "`root'/styled.xlsx", sheet(One, modify) firstrow(variables) missing(NA)
    foreach cell in A1 A2 A3 B1 B2 B3 C2 {
        _h5_cell_style "`root'/styled.xlsx" `cell' new`cell'
    }
    assert "`oldA1'" != "none"
    foreach cell in A1 A2 A3 B1 B3 C2 {
        assert "`new`cell''" == "`old`cell''"
    }
    assert "`newB2'" != "`oldB2'"
}
cio_record "xlsx sheet(, modify) keeps the format of overwritten text cells" `=_rc'
print_summary "Excel import and export options"
global CTOOLS_TEST_COMPLETE "checks"
