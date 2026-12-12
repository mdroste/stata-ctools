do tests/stata/lib/validate_setup.do
set seed 15213
local was "`c(varabbrev)'"

capture noisily {
    foreach keys in exact prefix ambiguous none {
        foreach empty in 0 1 {
            clear
            set obs 3
            gen double uid = _n
            if "`keys'"=="exact" gen a = mod(_n,2)
            if inlist("`keys'","prefix","ambiguous") gen alpha = mod(_n,2)
            if "`keys'"=="ambiguous" gen also = 2
            if `empty' drop if 1
            tempfile u
            save `u', emptyok
            foreach abbrev in on off {
                set varabbrev `abbrev'
                foreach which in none both master using {
                    clear
                    set obs 3
                    gen id = _n
                    gen a = mod(_n,2)
                    tempfile expected
                    preserve
                    set sortseed 807
                    capture joinby using `u', unmatched(`which')
                    local rc = _rc
                    if !`rc' {
                        unab vars : *
                        local n = _N
                        save `expected', emptyok
                    }
                    restore
                    set sortseed 807
                    capture cjoinby using `u', unmatched(`which') compat(joinby)
                    assert _rc==`rc'
                    if !`rc' {
                        unab got : *
                        assert "`vars'"=="`got'" & `n'==_N
                        if _N cf _all using `expected', all
                    }
                }
            }
        }
    }
}
if _rc test_fail "implicit exact, abbreviated and ambiguous keys, including empty inputs" "r(`=_rc')"
else test_pass "implicit exact, abbreviated and ambiguous keys, including empty inputs"
set varabbrev `was'

capture noisily {
    clear
    set obs 4
    gen k = cond(_n==4,3,1)
    gen uid = _n
    tempfile u
    save `u'
    clear
    set obs 8
    gen k=cond(_n==8,2,1)
    gen id = _n
    sort k id
    quietly regress id if id<7
    cjoinby k using `u', unmatched(both)
    assert _N==23
    gen byte kept=e(sample)
    assert !kept if missing(id)
    bysort id (uid): assert _N==3 & kept==(_n==1 & id<7) if id<8
    isid id uid, missok
}
if _rc test_fail "deterministic pairs retain exactly one estimation sample copy per master" "r(`=_rc')"
else test_pass "deterministic pairs retain exactly one estimation sample copy per master"

print_summary "joinby reference order"
global CTOOLS_TEST_COMPLETE "checks"
