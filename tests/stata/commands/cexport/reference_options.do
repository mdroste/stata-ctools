/* Statistical formats: output schema, positional conditions, unwritten
   empty samples, reference sample rules and exports at the variable limit. */
do tests/stata/lib/validate_setup.do
set seed 7191
local dir "temp/cexport_reference"
capture mkdir "`dir'"
set obs 12
gen long id = _n
gen double x = 11*id
replace x = . in 7
gen str6 msg = cond(id == 8, "", "hello")
tempfile base reference
save "`base'"

foreach kind in dbase sasxport5 sasxport8 sas spss {
    capture noisily {
        use "`base'", clear
        cexport `kind' "`dir'/bare" if _n<3 in 1/5, replace
        assert r(k)==3 & r(N)==2
        local written "`r(filename)'"
        if "`kind'" == "sasxport5" import sasxport5 "`written'", clear novallabels
        else import `kind' using "`written'", clear
        unab vars : _all
        assert lower("`vars'")=="id x msg" & _N==2
        rename *, lower
        assert id==_n & x==11*id
        use "`base'", clear
        cexport `kind' i* x using "`dir'/bare" if _n<3 in 1/5, replace
        assert r(k)==2 & r(N)==2
    }
    if _rc test_fail "`kind' filename and wildcard selection" "r(`=_rc')"
    else test_pass "`kind' filename and wildcard selection"
}

foreach condition in "_n<=2" "_n==_N" "id[1]==5" "id[_n-1]==." "id[_n+1]==." ///
                     "missing(x)" "id>6 & _n<4" "id[_N]==10" "id[_N-_n+1]==7" {
    capture noisily {
        use "`base'", clear
        export dbase id x using "`dir'/native.dbf" if `condition' in 5/10, replace
        cexport dbase id x using "`dir'/result.dbf" if `condition' in 5/10, replace
        local n = r(N)
        assert _N==12 & id==_n
        import dbase using "`dir'/native.dbf", clear
        assert _N==`n'
        save "`reference'", replace
        import dbase using "`dir'/result.dbf", clear
        cf _all using "`reference'", all
    }
    if _rc test_fail "dBase in before if `condition'" "r(`=_rc')"
    else test_pass "dBase in before if `condition'"
}
capture noisily {
    use "`base'", clear
    cexport dbase id using "`dir'/result.dbf" if _n==1 & _N==1 in 5, replace
    assert r(N)==1
    capture cexport dbase id using "`dir'/result.dbf" if id[runiformint(1,6)]==5 in 5/10, replace
    assert _rc==198
    gen byte id_n = 5
    cexport dbase id using "`dir'/result.dbf" if msg!="_n" & id_n==5 & _n==1 in 5/l, replace
    import dbase using "`dir'/result.dbf", clear
    assert _N==1 & id==5
    mata: (void) st_addvar("byte","v" :+ strofreal(1..254))
    cexport dbase id using "`dir'/result.dbf" if id==5, replace
    assert r(k)==1 & r(N)==1 & c(k)==255
}
if _rc test_fail "dBase literal _n, longer names, 255 source variables" "r(`=_rc')"
else test_pass "dBase literal _n, longer names, 255 source variables"

capture noisily {
    use "`base'", clear
    label define group 1 "First" 2 "Second"
    label values id group
    cexport sasxport5 id using "`dir'/sample.xpt", replace vallabfile(both)
    foreach f in sample.xpt formats.xpf sample.sas {
        checksum "`dir'/`f'"
        local hash_`=strtoname("`f'")' = r(checksum)
    }
    replace id = id + 1
    cexport sasxport5 id using "`dir'/sample.xpt" if 0, replace vallabfile(both)
    assert r(N)==0 & r(k)==1 & "`r(filename)'"==""
    capture cexport sasxport5 id using "`dir'/sample.xpt" if _n<=2 in 5/10, replace vallabfile(both) compat(export)
    assert _rc==2000
    foreach f in sample.xpt formats.xpf sample.sas {
        checksum "`dir'/`f'"
        assert r(checksum)==`hash_`=strtoname("`f'")''
    }
}
if _rc test_fail "XPORT5 empty selections leave file and both sidecars intact" "r(`=_rc')"
else test_pass "XPORT5 empty selections leave file and both sidecars intact"

foreach qualifiers in "" "in 5/10" "if inrange(id,5,10)" "if id>4 in 1/10" {
    capture noisily {
        use "`base'", clear
        foreach field in id x msg {
            cexport sasxport8 `field' using "`dir'/sample.v8xpt" `qualifiers', replace
            assert r(N)==cond("`qualifiers'"=="",12,6)
            cexport sasxport8 `field' using "`dir'/sample.v8xpt" `qualifiers', replace compat(export)
            assert r(N)==cond("`qualifiers'"=="",12,cond("`field'"=="id",6,cond("`field'"=="x",5,0)))
        }
    }
    if _rc test_fail "XPORT8 missing and string rows `qualifiers'" "r(`=_rc')"
    else test_pass "XPORT8 missing and string rows `qualifiers'"
}

capture noisily {
    use "`base'", clear
    keep id
    foreach f in tm tq tw th tC {
        gen double d`f' = cond(id==6,.a,id*80-250)
        format d`f' %`f'
    }
    replace dtC = Cofc(clock("01jan2017 00:00:00","DMYhms")) + (_n-4)*800 in 1/5
    replace dtC = -58695840000001 in 7
    replace dtC = 253717920027000 in 8
    foreach kind in spss sasxport8 sas {
        cexport `kind' id d* using "`dir'/narrow_`kind'", replace
    }
    mata: (void) st_addvar("byte","v" :+ strofreal(1..(c("maxvar") - st_nvar())))
    foreach kind in spss sasxport8 sas {
        cexport `kind' id d* using "`dir'/wide_`kind'", replace
        assert c(k)==c(maxvar)
    }
    foreach kind in spss sasxport8 sas {
        cimport `kind' using "`dir'/narrow_`kind'", clear
        foreach v of varlist _all {
            local fmt_`v' : format `v'
        }
        save "`reference'", replace
        cimport `kind' using "`dir'/wide_`kind'", clear
        cf _all using "`reference'", all
        foreach v of varlist _all {
            assert "`: format `v''"=="`fmt_`v''"
        }
    }
}
if _rc test_fail "SPSS, SAS and XPORT8 date conversions at maxvar" "r(`=_rc')"
else test_pass "SPSS, SAS and XPORT8 date conversions at maxvar"
capture noisily {
    sysuse auto, clear
    foreach n in -1 257 {
        capture cexport delimited make price using "`dir'/threads.csv", replace threads(`n')
        assert _rc==198
        capture cexport excel make price using "`dir'/threads.xlsx", replace threads(`n')
        assert _rc==198
    }
}
if _rc test_fail "threads() outside 1 to 256" "r(`=_rc')"
else test_pass "threads() outside 1 to 256"
print_summary "cexport reference options"
global CTOOLS_TEST_COMPLETE "checks"
