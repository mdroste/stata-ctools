/* crangejoin output split into tiles across threads: one master row joined
   to many using rows, and by() groups with extended missing values, equal
   rangejoin's result with every tie and the master's metadata. */
do tests/stata/lib/validate_setup.do
* _crj_same file: the data in memory equal file: cf on every variable, and
* the same number of variables and observations (cf alone misses a variable
* the data in memory lack)
capture program drop _crj_same
program define _crj_same
    args file
    cf _all using `"`file'"'
    quietly describe using `"`file'"'
    if r(k) != c(k) | r(N) != _N {
        di as error "`=c(k)' variables and `=_N' observations, expected `=r(k)' and `=r(N)'"
        exit 9
    }
end
quietly {
* One master row expands across many output tiles; every row must retain ties.
clear
set obs 50001
gen long uid=_n
gen double key=mod(_n,31)
gen str16 text="using"+string(_n)
tempfile u m expected
save `u'
clear
set obs 1
gen double key=15
gen str12 master="one master"
save `m'
rangejoin key -20 20 using `u'
save `expected'
foreach threads in 1 4 12 {
    use `m', clear
    capture noisily {
        crangejoin key -20 20 using `u', threads(`threads')
        _crj_same `expected'
    }
    if _rc test_fail "one-master tiled join threads(`threads')" "r(`=_rc')"
    else test_pass "one-master tiled join threads(`threads')"
}
* Repeated restored master datasets retain metadata and stable using ties.
clear
set obs 40001
gen long mid=_n
gen double g=mod(_n,7)
replace g=.a if mod(_n,17)==0
replace g=.z if mod(_n,23)==0
gen double key=mod(_n,101)
label variable mid "Original master row"
format key %12.3f
save `u', replace
replace key=key+.5
save `m', replace
rangejoin key -1 1 using `u', by(g)
save `expected', replace
foreach threads in 1 4 12 {
    use `m', clear
    capture noisily {
        crangejoin key -1 1 using `u', by(g) threads(`threads')
        _crj_same `expected'
        assert "`: variable label mid'"=="Original master row"
        assert "`: format key'"=="%12.3f"
    }
    if _rc test_fail "indexed extended-missing groups threads(`threads')" "r(`=_rc')"
    else test_pass "indexed extended-missing groups threads(`threads')"
}
}
print_summary "crangejoin tiled threads"
global CTOOLS_TEST_COMPLETE "checks"
