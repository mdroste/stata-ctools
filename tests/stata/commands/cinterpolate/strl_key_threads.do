do "tests/stata/lib/validate_setup.do"
* cinterpolate by() a strL key with threads(2) on 250,010 rows, called twice
set seed 281101
set obs 250010
gen strL key = string(mod(_n,4))
gen double x = _n
gen double y = 2*x
gen double w = 0
capture noisily {
    forvalues repeat = 1/2 {
        cinterpolate y x, by(key) gen(yi) threads(2)
        assert yi == y
        drop yi
    }
}
if _rc test_fail "strL key with threads(2), twice: cinterpolate keeps known values" "r(`=_rc')"
else test_pass "strL key with threads(2), twice: cinterpolate keeps known values"
clear
quietly set obs 20016
gen long id = _n
gen byte g = mod(id,12)
gen double x = floor((id-1)/12)
gen double expected = 3*x+g
gen double y = expected if mod(x,4)!=2
gen strL key = "a"*2100+string(g)
sort id
foreach threads in 1 4 {
    capture noisily {
        cinterpolate y x, gen(z) by(key) threads(`threads')
        assert z==expected & id==_n & "`: sortedby'"=="id"
        assert y==cond(mod(x,4)==2,.,expected)
        drop z
    }
    if _rc test_fail "interleaved strL group gaps, `threads' threads" "r(`=_rc')"
    else test_pass "interleaved strL group gaps, `threads' threads"
}
print_summary "cinterpolate strL key threads"
global CTOOLS_TEST_COMPLETE "checks"
