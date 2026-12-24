/* Native compatibility, precision, open row ranges and memory-bounded scans. */
do tests/stata/lib/validate_setup.do
local dir "temp/cimport_reference"
capture mkdir "`dir'"
tempfile reference
local oldtype "`c(type)'"
capture noisily {
    clear
    set obs 4608
    gen str24 x = cond(_n==700,"123.123456789","100000001")
    gen str24 y = cond(_n==700,"2147483649","0.125")
    gen str24 z = cond(_n==510,"-100000001","0.5")
    gen str10 text = cond(_n==500,"other","77")
    export delimited using "`dir'/mixed.csv", replace
    foreach setting in float double {
        set type `setting'
        foreach opts in "" "asfloat" "asdouble" "rowrange(2:1500)" {
            foreach threads in 1 4 {
                cimport delimited using "`dir'/mixed.csv", clear varnames(1) numericcols(4) `opts' threads(`threads')
                assert x[1]==100000001 & y[700]==2147483649 & z[510]==-100000001
                assert missing(text[500]) & text[1]==77
                foreach v in x y z {
                    assert "`: type `v''"=="double"
                }
            }
        }
        import delimited using "`dir'/mixed.csv", clear varnames(1) asdouble
        local types "`: type x' `: type y' `: type z'"
        save "`reference'", replace
        cimport delimited using "`dir'/mixed.csv", clear varnames(1) asdouble compat(import)
        assert "`: type x' `: type y' `: type z'"=="`types'"
        cf _all using "`reference'", all
    }
}
local rc = _rc
set type `oldtype'
if `rc' test_fail "late exact integers, forced numeric text and explicit native precision" "r(`rc')"
else test_pass "late exact integers, forced numeric text and explicit native precision"

foreach header in "if,in,byte" "key,name;state" {
    capture noisily {
        tempname stream
        file open `stream' using "`dir'/ambiguous.csv", write text replace
        file write `stream' "`header'" _n `"1,"A;B",2"' _n "2,c;d" _n
        file close `stream'
        foreach opts in "" "colrange(1:2)" `"varnames(1) delimiters(",")"' {
            import delimited "`dir'/ambiguous.csv", clear `opts'
            local sep "`r(delimiters)'"
            unab names : _all
            local n = _N
            save "`reference'", replace
            cimport delimited "`dir'/ambiguous.csv", clear `opts' compat(import)
            assert "`r(delimiters)'"=="`sep'" & _N==`n'
            unab got : _all
            assert "`names'"=="`got'"
            cf _all using "`reference'", all
        }
    }
    if _rc test_fail "native delimiter and header rules `header'" "r(`=_rc')"
    else test_pass "native delimiter and header rules `header'"
}

foreach kind in sas spss {
    capture noisily {
        clear
        set obs 12
        gen long id = _n
        gen double x = 11*id
        gen byte excluded = 1
        cexport `kind' using "`dir'/rows", replace
        local written "`r(filename)'"
        foreach range in 5/l 5/L 5/12 f/l F/L {
            cimport `kind' id x if _n==1 | _n==_N in `range' using "`written'", clear
            assert c(k)==2 & _N==2
            assert id[1]==cond(substr("`range'",1,1)=="5",5,1) & id[2]==12
            assert x==11*id
        }
    }
    if _rc test_fail "`kind' open range before positional if" "r(`=_rc')"
    else test_pass "`kind' open range before positional if"
}

foreach fixture in arrow arrow_rowgroups multi types {
    capture noisily {
        local input "tests/data/parquet/`fixture'.parquet"
        cimport parquet using "`input'", clear
        local n = r(N)
        local k = r(k)
        local j 0
        foreach v of varlist _all {
            local ++j
            local meta`j' "`v' `: type `v'' `: format `v'' `: value label `v''"
        }
        save "`reference'", replace
        foreach mode in "" "compat(import)" {
            cimport parquet using "`input'", clear favormemory `mode'
            assert r(N)==`n' & r(k)==`k'
            local j 0
            foreach v of varlist _all {
                local ++j
                assert "`v' `: type `v'' `: format `v'' `: value label `v''"=="`meta`j''"
            }
            cf _all using "`reference'", all
        }
    }
    if _rc test_fail "Parquet `fixture' column-at-a-time values and counts" "r(`=_rc')"
    else test_pass "Parquet `fixture' column-at-a-time values and counts"
}
capture noisily {
    clear
    set obs 3
    gen long original = _n
    capture cimport parquet using "tests/data/parquet/arrow.parquet", clear compat(import)
    assert _rc==198
    global CTOOLS_cimport_fault "load"
    capture cimport parquet using "tests/data/parquet/arrow.parquet", clear favormemory compat(import)
    local rc = _rc
    macro drop CTOOLS_cimport_fault
    assert `rc'==1 & _N==3
    assert original==_n
}
if _rc test_fail "Parquet favormemory load failure recovery" "r(`=_rc')"
else test_pass "Parquet favormemory load failure recovery"
capture noisily {
    foreach ext in xls xlsx {
        clear
        set obs 2
        gen double a = cond(_n==1, 2020, 1)
        gen double b = cond(_n==1, .25, 2)
        gen double c = cond(_n==1, 1e-7, 3)
        export excel using "`dir'/numeric_heading.`ext'", replace
        import excel using "`dir'/numeric_heading.`ext'", firstrow clear
        local want
        foreach v of varlist _all {
            local want `"`want' `v'=`: var label `v''"'
        }
        cimport excel using "`dir'/numeric_heading.`ext'", firstrow clear
        local got
        foreach v of varlist _all {
            local got `"`got' `v'=`: var label `v''"'
        }
        assert `"`got'"'==`"`want'"' & `"`: var label A'"'=="2020"
    }
}
if _rc test_fail "Excel numeric firstrow headings label as native in .xls and .xlsx" "r(`=_rc')"
else test_pass "Excel numeric firstrow headings label as native in .xls and .xlsx"
capture noisily {
    foreach ext in xlsx xls {
        putexcel set "`dir'/cellrange_start.`ext'", replace
        putexcel A1="Title" H1="note"
        putexcel B3=1 C3=2 D3=3 B4=4 C4=5 D4=6
        putexcel save
        foreach cr in B3 F3 C4 {
            import excel using "`dir'/cellrange_start.`ext'", cellrange(`cr') clear
            quietly ds
            local want "`c(N)' `r(varlist)'"
            save "`reference'", replace
            sysuse auto, clear
            cimport excel using "`dir'/cellrange_start.`ext'", cellrange(`cr') clear
            quietly ds
            assert "`c(N)' `r(varlist)'"=="`want'"
            cf _all using "`reference'", all
        }
    }
}
if _rc test_fail "Excel cellrange(<start>) ends at the sheet's last column in .xlsx and .xls" "r(`=_rc')"
else test_pass "Excel cellrange(<start>) ends at the sheet's last column in .xlsx and .xls"
capture noisily {
    clear
    set obs 2
    gen x = _n
    export delimited using "`dir'/locale.csv", replace
    capture import delimited using "`dir'/locale.csv", clear parselocale(xx_YY)
    local native = _rc
    capture cimport delimited using "`dir'/locale.csv", clear parselocale(xx_YY)
    assert _rc==`native' & _rc==198
}
if _rc test_fail "unknown parselocale() fails as native" "r(`=_rc')"
else test_pass "unknown parselocale() fails as native"
capture noisily {
    sysuse auto, clear
    export delimited make price using "`dir'/threads.csv", replace
    foreach n in -1 257 {
        capture cimport delimited using "`dir'/threads.csv", clear threads(`n')
        assert _rc==198
    }
}
if _rc test_fail "threads() outside 1 to 256" "r(`=_rc')"
else test_pass "threads() outside 1 to 256"
print_summary "cimport reference options"
global CTOOLS_TEST_COMPLETE "checks"
