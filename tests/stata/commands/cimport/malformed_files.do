* Malformed Excel and shapefile input fails and keeps the data. Run from the
* repository root.
version 16
args fixtures
do "tests/stata/lib/validate_setup.do"
if `"`fixtures'"' == "" local fixtures "tests/data/oct22"
* Invalid metadata and indexes, and shapefiles truncated at a record boundary.
foreach bad in truncated_sst truncated_styles truncated_book truncated_rels invalid_index {
    clear
    set obs 1
    gen sentinel=99
    capture cimport excel "`fixtures'/`bad'.xlsx", clear
    local rc=_rc
    capture noisily {
        assert `rc'!=0
        assert sentinel==99 & _N==1
    }
    if _rc test_fail "xlsx `bad' fails and keeps the data" "r(`=_rc')"
    else test_pass "xlsx `bad' fails and keeps the data"
}
capture cimport shp "`fixtures'/truncated.shp", clear
local rc=_rc
capture noisily {
    assert `rc'!=0
    assert _N==0
}
if _rc test_fail "shp truncated at a record boundary fails" "r(`=_rc')"
else test_pass "shp truncated at a record boundary fails"
capture noisily {
    cimport shp "`fixtures'/good.shp", clear
    assert _N==2
}
if _rc test_fail "shp with two records imports" "r(`=_rc')"
else test_pass "shp with two records imports"
* Stata's reserved words as names in the file: v# by position for dBase and
* _v1, _v2, ... for SPSS, as import dbase and import spss name them. The names
* are patched in, since Stata writes none of them.
do "tests/stata/lib/byte_files.do"
tempfile named native
foreach kind in dbase spss {
    clear
    set obs 2
    gen double lonx = _n
    gen double ix = 10*_n
    gen double v1 = 100*_n
    capture noisily {
        export `kind' * using `named', replace
        mata: _names = cio_read_file(st_local("named"))
        if "`kind'" == "dbase" mata: _names = subinstr(subinstr(_names, "lonx", "long", 1), "ix", "if", 1)
        else mata: _names = subinstr(subinstr(_names, "=lonx", "=long", 1), "=ix", "=if", 1)
        mata: cio_write_file(st_local("named"), _names)
        import `kind' using `named', clear
        quietly ds
        local want `r(varlist)'
        save `native', replace
        cimport `kind' using `named', clear
        quietly ds
        assert "`r(varlist)'" == "`want'" & strpos(" `want' ", " long ") == 0
        cf _all using `native', all
    }
    if _rc test_fail "`kind' variables named by reserved words" "r(`=_rc')"
    else test_pass "`kind' variables named by reserved words"
}
capture mata: mata drop _names
* A dBase numeric field with more decimals than its width allows has no Stata
* format: %10.0g, as in import dbase
clear
set obs 2
gen int a = _n
capture noisily {
    export dbase using `named', replace
    mata: _dbf = cio_read_file(st_local("named"))
    mata: cio_write_file(st_local("named"), substr(_dbf, 1, 49) + substr(_dbf, 49, 1) + substr(_dbf, 51, .))
    import dbase using `named', clear
    local want : format a
    save `native', replace
    cimport dbase using `named', clear
    assert "`: format a'" == "`want'" & "`want'" == "%10.0g"
    cf _all using `native', all
}
if _rc test_fail "dbase decimals that do not fit the width" "r(`=_rc')"
else test_pass "dbase decimals that do not fit the width"
* A dBase record marked as deleted is skipped with a note (import dbase loads
* it), by the serial reader and by the parallel one
tempfile said
foreach n in 6 9000 {
    clear
    quietly set obs `n'
    gen str6 id = string(100000 + _n, "%6.0f")
    capture noisily {
        export dbase using `named', replace
        mata: _dbf = cio_read_file(st_local("named"))
        mata: cio_write_file(st_local("named"), subinstr(_dbf, " 100002", "*100002", 1))
        quietly log using `said', text replace name(deleted)
        cimport dbase using `named', clear
        quietly log close deleted
        assert _N == `n' - 1 & id[1] == "100001" & id[2] == "100003" & id[_N] == string(100000 + `n', "%6.0f")
        mata: st_local("found", strofreal(strpos(cio_read_file(st_local("said")), "note: 1 record marked as deleted skipped") > 0))
        assert `found'
    }
    if _rc test_fail "dbase deleted record, `n' records" "r(`=_rc')"
    else test_pass "dbase deleted record, `n' records"
    capture log close deleted
}
capture mata: mata drop _dbf
print_summary "cimport malformed files"
global CTOOLS_TEST_COMPLETE "checks"
