do tests/stata/lib/validate_setup.do
set seed 15213


capture noisily {
    clear
    set obs 2
    gen id=1
    gen j=2*_n-1
    gen x=_n
    label define spare 9 "spare label"
    creshape wide x, i(id) j(j 1 2 3)
    assert x1==1 & x3==2
    confirm new variable x2
    label list spare
    assert "`: char _dta[ReS_i]'"=="id" & "`: char _dta[ReS_j]'"=="j"
    clear
    set obs 1
    gen id=1
    gen x2147483621=12
    creshape long x, i(id) j(j)
    assert j==2147483621 & x==12
    label define loose 2 "two"
    creshape wide
    assert x2147483621==12
    label list loose
}
if _rc test_fail "wide names after a gap and a large suffix survive the fast path" "r(`=_rc')"
else test_pass "wide names after a gap and a large suffix survive the fast path"

capture noisily {
    foreach pref in speed memory {
        foreach problem in empty repeated wide in if weight {
            clear
            set obs 4
            gen id=5-_n
            gen x1=id
            gen x2=id+1
            local cmd long x
            if "`problem'"=="empty" drop if 1
            if "`problem'"=="repeated" replace id=1 in 1
            if "`problem'"=="wide" local cmd wide x
            if "`problem'"=="in" local cmd long x in 1/2
            if "`problem'"=="if" local cmd long x if id==1
            if "`problem'"=="weight" local cmd long x [fw=id]
            tempfile f
            save `f', emptyok
            local spec `cmd', i(id) j(j) favor(`pref')
            capture reshape `spec'
            local rc=_rc
            local changed=c(changed)
            local path "`c(filename)'"
            local keys "`: char _dta[ReS_i]'|`: char _dta[ReS_j]'|`: char _dta[ReS_Xij]'"
            local n=_N
            if `n' local id=id[1]
            use `f', clear
            capture creshape `spec' compat(reshape)
            assert _rc==`rc' & _N==`n'
            assert c(changed)==`changed' & "`c(filename)'"=="`path'"
            assert "`keys'"=="`: char _dta[ReS_i]'|`: char _dta[ReS_j]'|`: char _dta[ReS_Xij]'"
            if `n' assert id[1]==`id'
        }
    }
}
if _rc test_fail "reference commands reproduce errors, declaration state and order" "r(`=_rc')"
else test_pass "reference commands reproduce errors, declaration state and order"

print_summary "shape and metadata"
global CTOOLS_TEST_COMPLETE "checks"
