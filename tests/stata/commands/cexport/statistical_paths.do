do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/byte_files.do"

tempfile base
local dir "`base'_export"
mkdir "`dir'"
global cex_item OTHER
foreach format in spss sas sasxport5 sasxport8 {
    capture noisily {
        clear
        set obs 3
        gen id = _n
        gen str12 item = cond(id==2,char(36)+"cex_item","OTHER")
        local ext sas7bdat
        if "`format'" == "spss" local ext sav
        if "`format'" == "sasxport5" local ext xpt
        if "`format'" == "sasxport8" local ext v8xpt
        local sentinel "`dir'/f_OTHER.`ext'"
        local original "`dir'/original.`ext'"
        local literal "`dir'/f_\$cex_item.`ext'"
        cexport `format' using "`sentinel'", replace
        copy "`sentinel'" "`original'", replace
        cexport `format' using "`dir'/f_\$cex_item" if item=="\$cex_item", replace
        assert r(N) == 1
        mata: assert(cio_same_file(st_local("sentinel"), st_local("original")))
        confirm file "`macval(literal)'"
        * Import via a plain path to isolate the exporter's path handling.
        copy "`macval(literal)'" "`dir'/check.`ext'", replace
        cimport `format' using "`dir'/check.`ext'", clear
        assert _N == 1 & id == 2 & item == char(36)+"cex_item"
    }
    if _rc test_fail "`format' literal dollar path and sample" "r(`=_rc')"
    else test_pass "`format' literal dollar path and sample"
}
macro drop cex_item

foreach format in sasxport5 sasxport8 {
    capture noisily {
        clear
        set obs 3
        gen x = _n
        label define lab 1 "one" 2 "two"
        label values x lab
        local option vallabfile
        if "`format'" == "sasxport5" local option vallabfile(sascode)
        local path "`dir'/`format'"
        tempfile original
        save "`original'"
        copy "`original'" "`path'.SAS"
        local insensitive = fileexists("`path'.sas")
        capture cexport `format' using "`path'.SAS", `option' replace
        local rc = _rc
        if `insensitive' {
            assert `rc' == 198
            local existing "`path'.SAS"
            mata: assert(cio_same_file(st_local("existing"),st_local("original")))
        }
        else {
            assert `rc' == 0
            assert strpos(fileread("`path'.sas"),"libname xptfile xport")
            preserve
            cimport `format' using "`path'.SAS", clear
            assert _N==3 & x == _n
            restore
            erase "`path'.sas"
        }
        erase "`path'.SAS"
        capture cexport `format' using "`path'.sas", `option' replace
        assert _rc == 198
        capture noisily cexport `format' using "`path'.SAS", `option' replace
        local rc = _rc
        local transport "`path'.SAS"
        if `insensitive' {
            assert inlist(`rc',198,602)
            assert !fileexists("`transport'")
            local transport "`path'.xpt"
            cexport `format' using "`transport'", `option' replace
        }
        else assert `rc' == 0
        assert strpos(fileread("`path'.sas"),"libname xptfile xport")
        assert strpos(fileread("`path'.sas"),"'one'")
        cimport `format' using "`transport'", clear
        assert _N==3 & x == _n
    }
    if _rc test_fail "`format' distinct transport and companion files" "r(`=_rc')"
    else test_pass "`format' distinct transport and companion files"
}
print_summary "statistical export paths"
global CTOOLS_TEST_COMPLETE "checks"
