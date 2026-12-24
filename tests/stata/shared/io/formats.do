do "tests/stata/lib/io_test_helpers.do" `0'

clear
set obs 5
gen byte small=_n
gen double precise=1.1234567890123456+_n
replace precise=.a in 4
replace precise=.z in 5
gen str12 text="abc"
replace text="" in 2
replace text=" abc " in 3
gen int day=td(01jan2020)+_n
format day %td
gen double stamp=clock("01jan2020 12:34:56","DMYhms")+_n
format stamp %tc
label define yesno 1 "Yes" 2 "No" 3 "Other"
label values small yesno
label variable precise "Precision label"
label data "Test data label"
save "temp/io_allformats/source.dta", replace

foreach pair in "spss sav" "sasxport8 v8xpt" {
    gettoken kind ext : pair
    local ext = strtrim("`ext'")
    export `kind' * using "temp/io_allformats/native/fixture.`ext'", replace
    cio_import_test using "temp/io_allformats/native/fixture.`ext'", kind(`kind') name("`kind' reader metadata and values")
    cio_import_test using "temp/io_allformats/native/fixture.`ext'", kind(`kind') name("`kind' upper case") opts(case(upper))
    use "temp/io_allformats/source.dta", clear
    cio_export_test, kind(`kind') ext(`ext') name("`kind' writer metadata and values")
}
cio_import_test using "temp/io_allformats/native/fixture.sav", kind(spss) name("SPSS selection before case and compression") opts(case(upper)) select(small precise if small>2 in 2/5)
use "temp/io_allformats/source.dta", clear
cio_export_test, kind(spss) ext(sav) name("SPSS no value labels") opts(novallabels)
cio_export_test, kind(spss) ext(sav) name("SPSS subset including missing") select(small precise text if small>2)
preserve
clear
set obs 6
gen double day=cond(_n==1,td(01jan1960),cond(_n==2,td(01jan1973),td(01jan2020)))
gen double leftday=day
gen double clock=day*86400000+43200000+.125
gen double leftclk=clock
gen double leap=Cofc(clock)
gen double leftleap=leap
foreach v of varlist _all {
    replace `v'=. in 5
    replace `v'=.z in 6
    label var `v' "Preserved `v' label"
}
format day %td
format leftday %-td
format clock %tc
format leftclk %-tc
format leap %tC
format leftleap %-tC
cio_export_test, kind(spss) ext(sav) name("SPSS left-justified dates and leap-second clocks")
cio_export_test, kind(spss) ext(sav) name("SPSS selected leap-second clocks") select(leap leftleap if _n!=2)
* The source values and formats must survive both success and publication failure.
capture noisily {
    assert leap==Cofc(clock) if !missing(clock)
    assert "`: format leftleap'"=="%-tC"
    capture noisily cexport spss using "temp/io_allformats/result/output.sav", replace
    assert _rc==0
    capture noisily cexport spss using "temp/io_allformats/result/output.sav"
    assert _rc==602
    assert leap==Cofc(clock) if !missing(clock)
    assert leap==.z & leftleap==.z in 6
}
cio_record "SPSS export keeps the source values and formats, and refuses an existing file without replace" `=_rc'
foreach pair in "sasxport5 xpt" "sasxport8 v8xpt" {
    gettoken kind ext : pair
    local ext=strtrim("`ext'")
    cio_export_test, kind(`kind') ext(`ext') name("`kind' left date formats retain transport units") select(day leftday clock leftclk)
}
* Native export writes the legacy %d format as a plain number, not a date.
gen double legacy=day
gen double leftlegacy=day
format legacy %d
format leftlegacy %-d
foreach pair in "spss sav" "sasxport8 v8xpt" "dbase dbf" {
    gettoken kind ext : pair
    local ext=strtrim("`ext'")
    cio_export_test, kind(`kind') ext(`ext') name("`kind' legacy %d format is numeric") select(legacy leftlegacy)
}
* Native SPSS and XPORT8 writers store period dates as the first day of the
* period with a period format, and store %tC clocks without leap seconds.
gen double month=cond(missing(day),day,mofd(day)+_n)
replace month=month+.5 in 4
gen double leftmonth=month
gen double quarter=cond(missing(day),day,qofd(day)-_n)
gen double leftquarter=quarter
gen double week=cond(missing(day),day,wofd(day)+13*_n)
gen double leftweek=week
gen double half=cond(missing(day),day,hofd(day)+_n)
gen double lefthalf=half
format month %tm
format leftmonth %-tm
format quarter %tq
format leftquarter %-tqCCYY!qq
format week %tw
format leftweek %-tw
format half %th
format lefthalf %-th
foreach pair in "spss sav" "sasxport8 v8xpt" {
    gettoken kind ext : pair
    local ext=strtrim("`ext'")
    cio_export_test, kind(`kind') ext(`ext') name("`kind' period dates use first-day date formats") select(month leftmonth quarter leftquarter week leftweek half lefthalf)
}
cio_export_test, kind(sasxport8) ext(v8xpt) name("sasxport8 leap-second clocks") select(leap leftleap)
restore
replace text="café Ω" in 1
label define yesno 1 "Oui café" 2 "Non Ω" 3 "Autre", replace
label variable text "Texte Ω"
label data "Données Ω"
foreach pair in "spss sav" "sasxport8 v8xpt" {
    gettoken kind ext : pair
    local ext=strtrim("`ext'")
    cio_export_test, kind(`kind') ext(`ext') name("`kind' Unicode writer metadata and values")
    cio_import_test using "temp/io_allformats/native/output.`ext'", kind(`kind') name("`kind' Unicode reader metadata and values")
    use "temp/io_allformats/source.dta", clear
    replace text="café Ω" in 1
    label define yesno 1 "Oui café" 2 "Non Ω" 3 "Autre", replace
    label variable text "Texte Ω"
    label data "Données Ω"
}
clear
set obs 3
gen strL text=12000*"a"
replace text="short" in 2
replace text="" in 3
cio_export_test, kind(excel) ext(xls) name("XLS long string continuation writer")
cio_import_test using "temp/io_allformats/result/output.xls", kind(excel) name("XLS long string continuation reader")
clear
set obs 2
gen strL text=6000*"éΩ"
replace text="日本語" in 2
cio_export_test, kind(excel) ext(xls) name("XLS Unicode continuation writer")
cio_import_test using "temp/io_allformats/result/output.xls", kind(excel) name("XLS Unicode continuation reader")
cio_export_test, kind(excel) ext(xlsx) name("XLSX long Unicode writer")
cio_import_test using "temp/io_allformats/result/output.xlsx", kind(excel) name("XLSX long Unicode reader")
use "temp/io_allformats/source.dta", clear
clear
set obs 3
gen strL text=2100*"a"
replace text="short" in 2
replace text="" in 3
cio_export_test, kind(spss) ext(sav) name("SPSS long string writer")
cio_export_test, kind(sasxport8) ext(v8xpt) name("XPORT8 long string writer")

use "temp/io_allformats/source.dta", clear
replace text=strtrim(text)
export sasxport5 * using "temp/io_allformats/native/fixture.xpt", replace
cio_import_test using "temp/io_allformats/native/fixture.xpt", kind(sasxport5) name("XPORT5 format label companion")
cio_import_test using "temp/io_allformats/native/fixture.xpt", kind(sasxport5) name("XPORT5 ignoring labels") opts(novallabels)
use "temp/io_allformats/source.dta", clear
replace text=strtrim(text)
cio_export_test, kind(sasxport5) ext(xpt) name("XPORT5 writer format label companion")
cio_export_test, kind(sasxport5) ext(xpt) name("XPORT5 no label companion") opts(vallabfile(none)) iopts(novallabels)
rename precise mylongvariablename
rename stamp mylongvariabletwo
cio_export_test, kind(sasxport5) ext(xpt) name("XPORT5 renamed collisions") opts(rename vallabfile(both))

/* An XPORT library may contain several members. */
export sasxport5 * using "temp/io_allformats/native/first.xpt", replace rename vallabfile(none)
replace small=small+10
export sasxport5 small text using "temp/io_allformats/native/second.xpt" in 1/3, replace rename vallabfile(none)
mata: cio_write_file("temp/io_allformats/native/multiple.xpt", cio_read_file("temp/io_allformats/native/first.xpt")+substr(cio_read_file("temp/io_allformats/native/second.xpt"),241,.))
cio_import_test using "temp/io_allformats/native/multiple.xpt", kind(sasxport5) name("XPORT5 first member") opts(novallabels)
cio_import_test using "temp/io_allformats/native/multiple.xpt", kind(sasxport5) name("XPORT5 member selection") opts(member(SECOND) novallabels)
cio_import_test using "temp/io_allformats/native/multiple.xpt", kind(sasxport5) name("XPORT5 lowercase member selection") opts(member(second) novallabels)
foreach member in "" "member(second)" {
    import sasxport5 "temp/io_allformats/native/multiple.xpt", describe `member'
    local n=r(N)
    local k=r(k)
    local size=r(size)
    local members `"`r(members)'"'
    local nmembers=r(n_members)
    capture noisily cimport sasxport5 "temp/io_allformats/native/multiple.xpt", describe `member'
    local rc=_rc
    if !`rc' {
        if r(N)!=`n' | r(k)!=`k' | r(size)!=`size' local rc=9
        if "`member'"=="" & (r(n_members)!=`nmembers' | `"`r(members)'"'!=`"`members'"') local rc=9
    }
    cio_record "XPORT5 describe results `member'" `rc'
}
foreach opt in "" "case(upper)" "case(lower)" {
    cio_companion_state_test using "temp/io_allformats/native/fixture.v8xpt", companion("temp/io_allformats/native/fixture.v8xpt") opts(`opt')
}
use "temp/io_allformats/source.dta", clear
replace text="café Ω" in 1
cexport sasxport8 * using "temp/io_allformats/result/companion.v8xpt", replace
cio_companion_state_test using "temp/io_allformats/native/fixture.v8xpt", companion("temp/io_allformats/result/companion.v8xpt")

use "temp/io_allformats/source.dta", clear
cexport sas * using "temp/io_allformats/result/fixture.sas7bdat", replace
cio_import_test using "temp/io_allformats/result/fixture.sas7bdat", kind(sas) name("SAS dataset reader against native")
cio_import_test using "temp/io_allformats/result/fixture.sas7bdat", kind(sas) name("SAS selection before case and compression") opts(case(lower)) select(small precise if small>2)

cio_import_test using "temp/io_allformats/fixture.zsav", kind(spss) name("ZSAV compression and long strings; valid display format") opts(zsav) longstring
cio_import_test using "temp/io_allformats/long.sas7bdat", kind(sas) name("SAS long strings; valid display format") longstring
cio_import_test using "temp/io_allformats/long.sas7bdat", kind(sas) name("SAS catalogue definitions; valid display format") longstring opts(bcat("temp/io_allformats/labels.sas7bcat"))
cio_import_test using "temp/io_allformats/formats.sav", kind(spss) name("SPSS display formats and user-defined missing values") nativebadfmt
cio_import_test using "temp/io_allformats/widths.sav", kind(spss) name("SPSS date, time and dollar formats by width and decimals")
cio_import_test using "temp/io_allformats/formats.sas7bdat", kind(sas) name("SAS standard and custom format names")
cio_import_test using "temp/io_allformats/nonint.sav", kind(spss) name("SPSS non-integer and out-of-range value labels are skipped")

use "temp/io_allformats/source.dta", clear
drop stamp
export dbase * using "temp/io_allformats/native/fixture.dbf", replace
cio_import_test using "temp/io_allformats/native/fixture.dbf", kind(dbase) name("dBase reader exact values and fields")
cio_import_test using "temp/io_allformats/native/fixture.dbf", kind(dbase) name("dBase upper case") opts(case(upper))
use "temp/io_allformats/source.dta", clear
drop stamp
cio_export_test, kind(dbase) ext(dbf) name("dBase writer raw precision and dates")
foreach year in 1987 2000 2025 {
    // DBF metadata stores years since 1900, as native import dbase does.
    char _dta[dbf_year] `=`year'-1900'
    char _dta[dbf_month] 2
    char _dta[dbf_day] 17
    cio_export_test, kind(dbase) ext(dbf) name("dBase original header date `year'") opts(origdbfdate)
    mata: st_local("header_same",strofreal(substr(cio_read_file("temp/io_allformats/native/output.dbf"),1,4)==substr(cio_read_file("temp/io_allformats/result/output.dbf"),1,4)))
    cio_record "dBase original date bytes `year'" `=cond(`header_same',0,9)'
}

foreach fmt in %10.2f %10.2e %10.0g {
    format precise `fmt'
    cio_export_test, kind(dbase) ext(dbf) name("dBase datafmt `fmt'") opts(datafmt)
}

use "temp/io_allformats/source.dta", clear
foreach header in default variables varlabels {
    local first ""
    if "`header'"!="default" local first firstrow(`header')
    cio_export_test, kind(excel) ext(xls) name("XLS `header' writer") opts(`first')
}
export excel using "temp/io_allformats/native/fixture.xls", firstrow(variables) sheet("Data sheet") replace
export excel small text using "temp/io_allformats/native/fixture.xls", sheet("Other", modify) cell(C3)
cio_workbook_test using "temp/io_allformats/native/fixture.xls", name("XLS workbook description preserves data")
cio_import_test using "temp/io_allformats/native/fixture.xls", kind(excel) name("XLS dates and literal worksheet") opts(firstrow sheet("Data sheet"))
cio_import_test using "temp/io_allformats/native/fixture.xls", kind(excel) name("XLS cell range") opts(cellrange(B2:D4) sheet("Data sheet"))
cio_import_test using "temp/io_allformats/native/fixture.xls", kind(excel) name("XLS explicit columns") opts(sheet("Data sheet")) select(identifier=A note=C)
cio_import_test using "temp/io_allformats/native/fixture.xls", kind(excel) name("XLS implicit columns") opts(sheet("Data sheet")) select(identifier number)
cio_import_test using "temp/io_allformats/native/fixture.xls", kind(excel) name("XLS all strings") opts(allstring firstrow sheet("Data sheet"))

use "temp/io_allformats/source.dta", clear
export excel using "temp/io_allformats/native/fixture.xlsx", firstrow(variables) sheet("Data sheet") replace
export excel small text using "temp/io_allformats/native/fixture.xlsx", sheet("Other", modify) cell(C3)
cio_workbook_test using "temp/io_allformats/native/fixture.xlsx", name("XLSX workbook description preserves data")
cio_import_test using "temp/io_allformats/native/fixture.xlsx", kind(excel) name("XLSX dates and literal worksheet") opts(firstrow sheet("Data sheet"))
cio_import_test using "temp/io_allformats/native/fixture.xlsx", kind(excel) name("XLSX cell range") opts(cellrange(B2:D4) sheet("Data sheet"))
cio_import_test using "temp/io_allformats/native/fixture.xlsx", kind(excel) name("XLSX explicit columns") opts(sheet("Data sheet")) select(identifier=A note=C)
cio_import_test using "temp/io_allformats/native/fixture.xlsx", kind(excel) name("XLSX all strings") opts(allstring firstrow sheet("Data sheet"))
clear
set obs 3
gen double exactfloat=_n+0.25
gen double empty=.
gen strL text=2100*"a"
export excel using "temp/io_allformats/native/long.xlsx", firstrow(variables) replace
cio_import_test using "temp/io_allformats/native/long.xlsx", kind(excel) name("XLSX long strings and types") opts(firstrow)

foreach shape in shape0 shape1 shape3 shape5 shape8 shape11 shape13 shape15 shape18 shape21 shape23 shape25 shape28 shape31 multipart nullrecord emptyline emptypolygon {
    cio_import_test using "temp/io_allformats/`shape'.shp", kind(shp) name("SHP `shape' reader binary headers")
    import shp using "temp/io_allformats/`shape'.shp", clear
    * native's writer fails (3301) on what it reads from a file with an empty shape
    if inlist("`shape'","shape0","emptyline","emptypolygon") continue
    if inlist("`shape'","shape28","shape31") {
        cio_error_test, name("SHP `shape' native unsupported measure export") verb(export) cmd(shp "temp/io_allformats/<side>/failure.shp", replace)
    }
    else {
        cio_export_test, kind(shp) ext(shp) name("SHP `shape' writer") opts(shx)
        clonevar custom_id=_ID
        replace custom_id=custom_id+100 if !missing(custom_id)
        cio_export_test, kind(shp) ext(shp) name("SHP `shape' explicit identifier") opts(shx id(custom_id))
    }
}

/* Compare failure state with native: Excel retains data; other readers clear. */
foreach pair in "spss sav" "shp shp" "dbase dbf" "excel xls" {
    gettoken kind ext : pair
    local ext = strtrim("`ext'")
    cio_import_state_test using "temp/io_allformats/corrupt.`ext'", kind(`kind') state(changed) opts(clear)
}
foreach pair in "sas sas7bdat" "spss sav" "sasxport5 xpt" "sasxport8 v8xpt" "dbase dbf" "xls xls" "xlsx xlsx" "shp shp" {
    gettoken format ext : pair
    local ext=strtrim("`ext'")
    local kind `format'
    if inlist("`format'","xls","xlsx") local kind excel
    foreach corruption in invalid truncated {
        foreach state in changed empty {
            cio_import_state_test using "temp/io_allformats/`format'_`corruption'.`ext'", kind(`kind') state(`state') opts(clear)
        }
    }
    if inlist("`format'","sas","spss","sasxport5","sasxport8") {
        cio_import_state_test using "temp/io_allformats/`format'_longinvalid.`ext'", kind(`kind') state(changed) opts(clear)
    }
}
cio_import_state_test using "temp/io_allformats/result/fixture.sas7bdat", kind(sas) state(changed) opts(clear encoding(bogus))
cio_import_state_test using "temp/io_allformats/native/fixture.sav", kind(spss) state(changed) opts(clear encoding(bogus))
foreach corruption in invalid longinvalid {
    cio_import_state_test using "temp/io_allformats/sasxport5_`corruption'.xpt", kind(sasxport5) state(saved)
}
/* XPORT5 uniquely permits replacement of saved, unchanged data. */
foreach pair in "delimited temp/io_allformats/memory.csv" "excel temp/io_allformats/native/fixture.xlsx" "excel temp/io_allformats/native/fixture.xls" "spss temp/io_allformats/native/fixture.sav" "sas temp/io_allformats/result/fixture.sas7bdat" "sasxport5 temp/io_allformats/native/fixture.xpt" "sasxport8 temp/io_allformats/native/fixture.v8xpt" "dbase temp/io_allformats/native/fixture.dbf" "shp temp/io_allformats/shape1.shp" {
    gettoken kind path : pair
    local path=strtrim("`path'")
    foreach state in saved changed zeroobs zerovars empty {
        cio_import_state_test using "`path'", kind(`kind') state(`state')
    }
}
/* Text from a file (CSV/TSV headers, XLSX sheet names and header cells, XPORT
   labels, .dta variable labels exported as headers) is data. Each payload
   would write fio_m1.txt or fio_m2.txt if it ran as Stata code; one closes
   compound quotes, one is a macro expression, one holds $ and local
   references. The ctools command must give native's rc, variable names,
   labels, values and r() text, and create no marker. The payloads are built
   and compared in Mata only, so the test itself never expands them. */
capture mata: mata drop _fio_meta()
mata:
string rowvector _fio_meta(real scalar names)
{
    real scalar j
    string rowvector m
    m = J(1, 0, "")
    for (j = 1; j <= st_nvar(); j++) {
        m = m, (names ? st_varname(j) : ""), st_varlabel(j),
            (st_isstrvar(j) ? invtokens(st_sdata(., j)') : invtokens(strofreal(st_data(., j))'))
    }
    return(m)
}
_fio_q = char(34); _fio_b = char(96); _fio_a = char(39)
_fio_p = ("x" + _fio_q + _fio_a + "+string(filewrite(" + _fio_q + "fio_m1.txt" + _fio_q + "," + _fio_q + "x" + _fio_q + "))+" + _fio_b + _fio_q + "y",
    _fio_b + "=filewrite(" + _fio_q + "fio_m2.txt" + _fio_q + "," + _fio_q + "x" + _fio_q + ")" + _fio_a,
    "cost " + char(36) + "HOME " + _fio_b + "c(os)" + _fio_a + " " + _fio_q + "q" + _fio_q)
end
capture program drop _fio_case
program define _fio_case
    syntax, native(string asis) ctools(string asis) name(string) [rmacros(string) NONAMES]
    foreach side in native ctools {
        clear
        capture ``side''
        local rc_`side' = _rc
        mata: _fio_r_`side' = J(1, 0, "")
        foreach r of local rmacros {
            mata: _fio_r_`side' = _fio_r_`side', st_global("r(`r')")
        }
        mata: _fio_m_`side' = _fio_meta("`nonames'" == "")
    }
    local rc = 0
    if `rc_native' != `rc_ctools' local rc = 9
    mata: st_local("same", strofreal(_fio_m_native == _fio_m_ctools & _fio_r_native == _fio_r_ctools))
    if !`same' local rc = 9
    foreach marker in fio_m1.txt fio_m2.txt {
        capture confirm file "`marker'"
        if !_rc local rc = 9
        capture erase "`marker'"
    }
    if `rc' di as error "`name': rc native `rc_native' ctools `rc_ctools', same `same'"
    cio_record "`name'" `rc'
end
* A dataset whose variable labels carry the payloads, exported with them as
* the header row, then read back as text by native import excel
capture program drop _fio_export
program define _fio_export
    args command file
    clear
    quietly set obs 2
    foreach v in a b c {
        quietly gen double `v' = _n
    }
    mata: st_varlabel("a", _fio_p[1]); st_varlabel("b", _fio_p[2]); st_varlabel("c", _fio_p[3])
    `command' excel using "`file'", firstrow(varlabels) replace
    import excel using "`file'", allstring clear
end
_fio_case, native(import delimited using "temp/io_allformats/inj_header.csv", clear) ///
    ctools(cimport delimited using "temp/io_allformats/inj_header.csv", clear) ///
    name("file text: CSV header cells")
_fio_case, native(import delimited using "temp/io_allformats/inj_header.tsv", clear delimiters(tab)) ///
    ctools(cimport delimited using "temp/io_allformats/inj_header.tsv", clear delimiters(tab)) ///
    name("file text: TSV header cell")
_fio_case, native(import excel using "temp/io_allformats/inj_text.xlsx", describe) ///
    ctools(cimport excel using "temp/io_allformats/inj_text.xlsx", describe) ///
    name("file text: XLSX sheet name in describe") rmacros(worksheet_1 range_1)
_fio_case, native(import excel using "temp/io_allformats/inj_text.xlsx", firstrow clear) ///
    ctools(cimport excel using "temp/io_allformats/inj_text.xlsx", firstrow clear) ///
    name("file text: XLSX header cells")
clear
quietly set obs 2
gen double a = _n
gen double b = _n
mata: st_varlabel("a", _fio_p[2]); st_varlabel("b", _fio_p[3])
export sasxport5 a b using "temp/io_allformats/inj_label.xpt", replace
_fio_case, native(import sasxport5 "temp/io_allformats/inj_label.xpt", describe) ///
    ctools(cimport sasxport5 "temp/io_allformats/inj_label.xpt", describe) ///
    name("file text: XPORT labels in describe") rmacros(members)
_fio_case, native(import sasxport5 "temp/io_allformats/inj_label.xpt", clear) ///
    ctools(cimport sasxport5 "temp/io_allformats/inj_label.xpt", clear) ///
    name("file text: XPORT labels")
_fio_case, native(_fio_export export "temp/io_allformats/native/inj_header.xlsx") ///
    ctools(_fio_export cexport "temp/io_allformats/result/inj_header.xlsx") ///
    name("file text: variable labels as exported headers")
* A data label that label data cannot quote (an unbalanced compound quote)
* imports as native stores it. The files are written from empty datasets
* that hold such labels.
forvalues i = 0/3 {
    use "temp/io_allformats/inj_datalabel_`i'.dta", clear
    quietly set obs 2
    gen double a = _n
    quietly export sasxport5 a using "temp/io_allformats/inj_datalabel_`i'.xpt", replace
    quietly export sasxport8 a using "temp/io_allformats/inj_datalabel_`i'.v8xpt", replace
    quietly export spss a using "temp/io_allformats/inj_datalabel_`i'.sav", replace
    quietly cexport sas a using "temp/io_allformats/inj_datalabel_`i'.sas7bdat", replace
    cio_import_test using "temp/io_allformats/inj_datalabel_`i'.xpt", kind(sasxport5) name("file text: XPORT v5 data label `i'")
    cio_import_test using "temp/io_allformats/inj_datalabel_`i'.v8xpt", kind(sasxport8) name("file text: XPORT v8 data label `i'")
    cio_import_test using "temp/io_allformats/inj_datalabel_`i'.sav", kind(spss) name("file text: SPSS data label `i'")
    cio_import_test using "temp/io_allformats/inj_datalabel_`i'.sas7bdat", kind(sas) name("file text: SAS data label `i'")
}
mata: mata drop _fio_q _fio_b _fio_a _fio_p
capture mata: mata drop _fio_r_native _fio_r_ctools _fio_m_native _fio_m_ctools

* SPSS: a string variable's value labels are skipped (native notes it), and
* label sets are named labels# by their dictionary ordinal, not by use.
cio_import_test using "temp/io_allformats/strlab.sav", kind(spss) name("SPSS string variable with value labels")
cio_import_test using "temp/io_allformats/order.sav", kind(spss) name("SPSS label set names follow the dictionary")
* XPORT 5: value labels are named after the format name alone, never after
* the SAS formats native knows; a string variable with a format fails like
* native unless novallabels is given.
foreach f in fmtnum fmtuser fmtnames {
    foreach opt in "" "novallabels" {
        cio_import_test using "temp/io_allformats/`f'.xpt", kind(sasxport5) name("XPORT5 format names as value labels `f' `opt'") opts(`opt')
    }
}
cio_import_test using "temp/io_allformats/fmtchar.xpt", kind(sasxport5) name("XPORT5 string format with novallabels") opts(novallabels)
cio_error_test, name("XPORT5 string format without novallabels fails as native") cmd(sasxport5 "temp/io_allformats/fmtchar.xpt", clear) expect(610)
capture mkdir "temp/io_allformats/xpf"
copy "temp/io_allformats/fmtuser.xpt" "temp/io_allformats/xpf/fmtuser.xpt", replace
clear
quietly set obs 2
gen yesno = _n-1
gen foo = _n
label define yesno 0 "No" 1 "Yes"
label define foo 1 "one" 2 "two"
label values yesno yesno
label values foo foo
export sasxport5 "temp/io_allformats/xpf/labels.xpt", replace vallabfile(xpf)
cio_import_test using "temp/io_allformats/xpf/fmtuser.xpt", kind(sasxport5) name("XPORT5 YESNO5. takes the YESNO labels of formats.xpf")
* dBase numeric fields holding non-integers import as double, as native,
* even when float holds each value exactly.
clear
quietly set obs 3
gen float quarter = _n/4
gen double half = _n + .5
gen float tenth = 1.1*_n
export dbase using "temp/io_allformats/native/exactfloat.dbf", replace
cio_import_test using "temp/io_allformats/native/exactfloat.dbf", kind(dbase) name("dBase exact-float non-integers are double")

/* XPORT 5 value-label names that are not SAS format names as written: two
   characters, trailing digits (native writes LAB1 as LAB). */
foreach nm in yn dt _x x_ gl ab1 ab12 lab1 a2 x9y9 {
    clear
    quietly set obs 2
    gen x = _n
    label define `nm' 1 "one" 2 "two"
    label values x `nm'
    cio_export_test, kind(sasxport5) ext(xpt) name("XPORT5 value label named `nm'")
}
/* File names that are not SAS names: native names a version 5 member after
   the file (to its first period, eight bytes, as written) and a version 8
   member DATASET. */
capture mkdir "temp/io_allformats/names"
capture mkdir "temp/io_allformats/names/native"
capture mkdir "temp/io_allformats/names/result"
clear
quietly set obs 2
gen x = _n
foreach b in "a-b" "1a" "a.b" "x y" "results-2020" "_N_" "a+b" "abcdefghijk" {
    foreach pair in "sasxport5 xpt" "sasxport8 v8xpt" {
        gettoken kind ext : pair
        local ext = strtrim("`ext'")
        local clause = cond("`kind'"=="sasxport5", "", "using")
        capture noisily export `kind' x using "temp/io_allformats/names/native/`b'.`ext'", replace
        local nr = _rc
        capture noisily cexport `kind' x using "temp/io_allformats/names/result/`b'.`ext'", replace
        local cr = _rc
        local rc = cond(`nr' == `cr', 0, 9)
        if !`rc' & !`nr' {
            preserve
            quietly import `kind' `clause' "temp/io_allformats/names/native/`b'.`ext'", clear
            tempfile nimp
            quietly save `nimp'
            quietly import `kind' `clause' "temp/io_allformats/names/result/`b'.`ext'", clear
            capture cf _all using `nimp', all
            if _rc local rc = 9
            restore
            if "`kind'" == "sasxport5" {
                quietly import sasxport5 "temp/io_allformats/names/native/`b'.`ext'", describe
                local nm `"`r(members)'"'
                quietly import sasxport5 "temp/io_allformats/names/result/`b'.`ext'", describe
                if `"`r(members)'"' != `"`nm'"' local rc = 9
            }
        }
        cio_record "`kind' file name `b' (native rc=`nr', C rc=`cr')" `rc'
    }
}
/* A write-protected destination is not replaced: native's code per writer,
   and the file is unchanged. Native SPSS and XPORT 8 delete their own file
   before failing; cexport keeps it. */
local ro = cond(c(os) == "Windows", "attrib +r", "chmod 444")
local rw = cond(c(os) == "Windows", "attrib -r", "chmod 644")
sysuse auto, clear
foreach pair in "delimited csv" "excel xlsx" "excel xls" "spss sav" "sasxport5 xpt" "sasxport8 v8xpt" "dbase dbf" "shp shp" {
    gettoken kind ext : pair
    local ext = strtrim("`ext'")
    local what "`kind' `ext'"
    local first make price
    local second make
    if "`kind'" == "shp" {
        import shp using "temp/io_allformats/shape1.shp", clear
        local what shp
        local first
        local second
    }
    foreach side in native result {
        local cmd = cond("`side'" == "native", "export", "cexport")
        local f "temp/io_allformats/`side'/readonly.`ext'"
        capture shell `rw' "`f'"
        quietly `cmd' `kind' `first' using "`f'", replace
        shell `ro' "`f'"
        quietly checksum "`f'"
        local before = r(checksum)
        capture noisily `cmd' `kind' `second' using "`f'", replace
        local rc_`side' = _rc
        capture checksum "`f'"
        local same_`side' = !_rc & r(checksum) == `before'
        capture shell `rw' "`f'"
    }
    cio_record "`what' read-only destination (native rc=`rc_native', C rc=`rc_result')" `=cond(`rc_native' == `rc_result' & `rc_native' & `same_result', 0, 9)'
}
/* replace onto a symbolic link replaces the link with a regular file and
   leaves the target; sheet(..., modify) writes through the link. */
if c(os) != "Windows" {
    foreach pair in "delimited csv" "excel xlsx" "excel xls" {
        sysuse auto, clear
        gettoken kind ext : pair
        local ext = strtrim("`ext'")
        foreach side in native result {
            local cmd = cond("`side'" == "native", "export", "cexport")
            local d "temp/io_allformats/`side'"
            capture erase "`d'/link.`ext'"
            quietly `cmd' `kind' make using "`d'/target.`ext'", replace
            quietly checksum "`d'/target.`ext'"
            local target_`side' = r(checksum)
            shell ln -s target.`ext' "`d'/link.`ext'"
            capture noisily `cmd' `kind' price using "`d'/link.`ext'", replace
            local rc_`side' = _rc
            quietly checksum "`d'/target.`ext'"
            local kept_`side' = r(checksum) == `target_`side''
        }
        local rc = cond(`rc_native' == `rc_result' & `kept_native' & `kept_result', 0, 9)
        if !`rc' {
            if "`kind'" == "delimited" {
                quietly import delimited using "temp/io_allformats/native/link.`ext'", clear
                tempfile nimp
                quietly save `nimp'
                quietly import delimited using "temp/io_allformats/result/link.`ext'", clear
            }
            else {
                quietly import excel using "temp/io_allformats/native/link.`ext'", clear
                tempfile nimp
                quietly save `nimp'
                quietly import excel using "temp/io_allformats/result/link.`ext'", clear
            }
            capture cf _all using `nimp', all
            if _rc local rc = 9
        }
        cio_record "`kind' `ext' replace onto a symbolic link (native rc=`rc_native', C rc=`rc_result')" `rc'
        if "`kind'" == "excel" {
            sysuse auto, clear
            foreach side in native result {
                local cmd = cond("`side'" == "native", "export", "cexport")
                local d "temp/io_allformats/`side'"
                capture erase "`d'/mlink.`ext'"
                quietly `cmd' `kind' make using "`d'/mtarget.`ext'", replace
                shell ln -s mtarget.`ext' "`d'/mlink.`ext'"
                capture noisily `cmd' `kind' price using "`d'/mlink.`ext'", sheet("Sheet1", modify) cell(C3)
                local rc_`side' = _rc
            }
            local rc = cond(`rc_native' == `rc_result', 0, 9)
            if !`rc' {
                quietly import excel using "temp/io_allformats/native/mtarget.`ext'", clear
                tempfile nimp
                quietly save `nimp'
                quietly import excel using "temp/io_allformats/result/mtarget.`ext'", clear
                capture cf _all using `nimp', all
                if _rc local rc = 9
                quietly import excel using "temp/io_allformats/result/mlink.`ext'", clear
                capture cf _all using `nimp', all
                if _rc local rc = 9
            }
            cio_record "`ext' sheet modify through a symbolic link (native rc=`rc_native', C rc=`rc_result')" `rc'
        }
    }
}
/* dBase: the record of 200 doubles is 4001 bytes; native limits c(width)
   (1600 here) to 4000, and limits names, strings and variable counts. */
clear
quietly set obs 3
forvalues i = 1/200 {
    quietly gen double v`i' = _n + `i'
}
cio_export_test, kind(dbase) ext(dbf) name("dBase 200 doubles (record 4001 bytes)")
foreach limit in width count {
    clear
    quietly set obs 2
    if "`limit'" == "width" {
        forvalues i = 1/16 {
            quietly gen str254 s`i' = "x"
        }
    }
    else {
        forvalues i = 1/256 {
            quietly gen byte v`i' = 1
        }
    }
    cio_error_test, name("dBase `limit' limit") verb(export) cmd(dbase using "temp/io_allformats/<side>/limit.dbf", replace) nonzero rcname
}
/* SPSS display formats: width plus three, COMMA for comma formats, E for %e,
   decimals after a period or a decimal comma. */
clear
quietly set obs 2
local i 0
foreach f in %1.0f %5.1f %9.2f %12.2fc %12.0gc %10.3e %8.2gc %-9.2f %09.2f %9,2f %9,2fc %10.4g %20.0fc %7.0g %8.0g {
    local ++i
    quietly gen double v`i' = 1234.5678 * _n
    format v`i' `f'
}
cio_export_test, kind(spss) ext(sav) name("SPSS numeric display formats")
/* XPORT 5 names that must change: without rename native fails r(110)
   (variables first); with rename variables take digits (ABCDEFG2) and
   value labels letters (A-J as digits: A2, A3 -> A, AA), a SAS format name
   becomes USER, and value labels that no variable uses are not written. */
capture program drop _h4b_xport
program define _h4b_xport
    args spec
    gettoken sets vars : spec, parse("|")
    local vars = subinstr(`"`vars'"', "|", "", 1)
    clear
    quietly set obs 2
    local i 0
    foreach s of local sets {
        local ++i
        local v : word `i' of `vars'
        if "`v'" == "" local v v`i'
        gen `v' = _n
        if "`s'" != "-" {
            capture label define `s' 1 "x`i'"
            label values `v' `s'
        }
    }
    label define unused 1 "u"
    label define unused1 1 "w"
end
foreach spec in "a2 a3" "a a1 a2" "lab1 lab2 lab" "abcdefgh1 abcdefgh2" "abcdefghijk" "q1 qa q2" "p p1 p2 p3 p4" "z9 z" "comma10 dollar8 d user" ///
    "x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13" "abcdefg1x abcdefg" "c c1" "- -|abcdefghij abcdefghik" "lab1 lab2 -|abcdefghij abcdefghik x" "- - -|_abc abcdefgh ABCDEFGH" {
    _h4b_xport "`spec'"
    cio_error_test, name("XPORT5 names without rename: `spec'") verb(export) cmd(sasxport5 * using "temp/io_allformats/<side>/h4b.xpt", replace) rcname
    _h4b_xport "`spec'"
    cio_export_test, kind(sasxport5) ext(xpt) name("XPORT5 rename: `spec'") opts(rename)
}

/* XPORT 8 formats with a width, as SAS writes them, patched into the NAMESTR
   record: seconds get no clock format, as in native; days show as %td. */
clear
quietly set obs 1
gen double v = 1.8e9 + 1
export sasxport8 using "temp/io_allformats/native/width.v8xpt", replace
mata: _x8 = cio_read_file("temp/io_allformats/native/width.v8xpt")
mata: _x8at = floor((strpos(_x8, "NAMSTV8") - 1)/80)*80 + 80
foreach spec in "D 0 %15.4g" "E 0 %15.4e" "COMMA 0 %20.0gc" "COMMAX 0 %20.0gc" "BEST 0 %10.0g" "MONTH 0 %tdnn" "QTR 0 %tdq" "MONYY 0 %tdMonthCCYY" "YEAR 0 %tdCCYY" "YYMMDD 0 %tdYYNNDD" "MMDDYY 0 %tdNN/DD/YY" "JULIAN 0 %8.0f" "D 12 %10.0g" "DATETIME 20 %10.0g" "TIME 8 %10.0g" "DATEAMPM 19 %10.0g" "E8601DT 19 %10.0g" "DATETIME 0 %tc" "DATE 9 %td" "MMDDYYS 10 %td" {
    tokenize `spec'
    mata: _x8new = substr(_x8, 1, _x8at + 56) + "`1'" + (8 - strlen("`1'"))*" " + char(0) + char(`2') + substr(_x8, _x8at + 67, .)
    mata: cio_write_file("temp/io_allformats/result/width.v8xpt", _x8new)
    capture noisily {
        cimport sasxport8 using "temp/io_allformats/result/width.v8xpt", clear
        assert v == 1.8e9 + 1
        assert "`: format v'" == "`3'"
    }
    cio_record "XPORT8 format `1'`2'." `=_rc'
}
mata: mata drop _x8 _x8at _x8new

* Display formats in XPORT files: version 8 keeps the kind of a numeric format
* and the date unit, version 5 the date formats, %d included
clear
quietly set obs 2
local i 0
foreach f in %12.3f %-12.2f %012.2f %12,2f %12.3e %9.0g %12.0gc %12.2fc %12,2fc %21x %16H %d %-d %dN/D/Y %td %-tdCCYY %tm %tq %tw %th %ty %tc {
    local ++i
    gen double v`i' = 400 + _n
    format v`i' `f'
}
foreach pair in "sasxport5 xpt" "sasxport8 v8xpt" {
    gettoken kind ext : pair
    local ext = strtrim("`ext'")
    cio_export_test, kind(`kind') ext(`ext') name("`kind' display formats")
}
export sasxport8 using "temp/io_allformats/native/kinds.v8xpt", replace
cio_import_test using "temp/io_allformats/native/kinds.v8xpt", kind(sasxport8) name("XPORT8 display formats read")

print_summary "import and export formats"
global CTOOLS_TEST_COMPLETE "checks"
