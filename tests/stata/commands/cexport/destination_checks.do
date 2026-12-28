do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/byte_files.do"

tempfile base ref
local dir "`base'_checks"
mkdir "`dir'"

capture noisily {
    clear
    set obs 20
    gen int id = _n
    gen int g = 1 + (id > 10)
    gen int t = id + (id > 7)
    gen double x = id * 5
    tsset g t
    tempfile panel
    save "`panel'"
    foreach op in L F D L2 {
        use "`panel'", clear
        export dbase id x using "`dir'/native.dbf" if !missing(`op'.x) in 5/17, replace
        cexport dbase id x using "`dir'/actual.dbf" if !missing(`op'.x) in 5/17, replace
        local n = r(N)
        cf _all using "`panel'"
        assert "`: char _dta[_TStvar]'" == "t" & "`: char _dta[_TSpanel]'" == "g"
        import dbase using "`dir'/native.dbf", clear
        assert _N == `n'
        save "`ref'", replace
        import dbase using "`dir'/actual.dbf", clear
        cf id x using "`ref'"
    }
}
if _rc test_fail "dBase leads, lags and differences on a restricted panel" "r(`=_rc')"
else test_pass "dBase leads, lags and differences on a restricted panel"

capture noisily {
    clear
    set obs 2
    gen x = _n
    local book "`dir'/literal.xlsx"
    cexport excel using "`book'", sheet("foo_x0041_") replace
    replace x = -x
    cexport excel using "`book'", sheet("foo_x0041_", modify)
    cimport excel using "`book'", describe
    assert r(N_worksheet) == 1
    cimport excel using "`book'", sheet("foo_x0041_") clear
    assert _N == 2 & A == -_n
    cexport excel using "`book'", sheet("second_x005F_")
    cexport excel using "`book'", sheet("second_x005F_", replace)
    cimport excel using "`book'", describe
    assert r(N_worksheet) == 2
    cimport excel using "`book'", sheet("second_x005F_") clear
    assert _N == 2 & A == -_n
}
if _rc test_fail "literal Excel sheet names on creation and edit" "r(`=_rc')"
else test_pass "literal Excel sheet names on creation and edit"

local path "`dir'/existing.parquet"
capture noisily {
    clear
    set obs 3
    gen double ts = tc(01jan2025 12:00:00)
    format ts %tc
    gen byte flag = _n
    cexport parquet using "`path'", replace
    copy "`path'" "`ref'", replace
    foreach fail in -1e24 1e24 -2^63+315619200000-1024 2^63+315619200000+1024 {
        replace ts = `fail' in 1
        capture cexport parquet using "`path'", replace
        assert _rc == 459
        mata: assert(cio_same_file(st_local("path"),st_local("ref")))
    }
    replace ts = -2^63+315619200000 in 1
    replace ts = 2^63+315619200000-1024 in 2
    cexport parquet using "`path'", replace
}
if _rc test_fail "Parquet checks timestamp bounds after shifting the epoch" "r(`=_rc')"
else test_pass "Parquet checks timestamp bounds after shifting the epoch"

capture noisily {
    clear
    set obs 3
    gen x = _n
    gen y = -x
    cexport parquet using "`path'", replace
    copy "`path'" "`ref'", replace
    foreach selection in "x x y" "x-y y" "* x" {
        capture cexport parquet `selection' using "`path'", replace
        assert _rc == 198
        mata: assert(cio_same_file(st_local("path"),st_local("ref")))
    }
    cexport parquet y x using "`path'", replace
    cimport parquet using "`path'", clear
    unab names : _all
    assert "`names'" == "y x" & _N == 3 & x == _n & y == -x
}
if _rc test_fail "Parquet rejects duplicate fields before replacing a file" "r(`=_rc')"
else test_pass "Parquet rejects duplicate fields before replacing a file"
print_summary "export destination checks"
global CTOOLS_TEST_COMPLETE "checks"
