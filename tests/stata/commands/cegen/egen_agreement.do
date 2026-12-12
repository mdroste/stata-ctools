do "tests/stata/lib/validate_setup.do"
* mean() of an expression by(), an int rank() and pctile() against egen and
* _pctile
clear
set obs 6
gen g = mod(_n,2)
gen price = _n
gen price2 = 1000*_n
capture noisily {
    cegen a=mean(price*2), by(g)
    egen b=mean(price*2), by(g)
    assert a == b
}
if _rc test_fail "mean(price*2), by(g) matches egen" "r(`=_rc')"
else test_pass "mean(price*2), by(g) matches egen"
capture noisily {
    cegen int cr=rank(g)
    egen int er=rank(g)
    assert cr == er
}
if _rc test_fail "int rank(g) matches egen" "r(`=_rc')"
else test_pass "int rank(g) matches egen"
clear
set obs 3000
gen double x=_n
_pctile x, p(33.3)
scalar wanted=r(r1)
capture noisily {
    cegen p=pctile(x), p(33.3)
    assert p == wanted
}
if _rc test_fail "pctile(x), p(33.3) matches _pctile" "r(`=_rc')"
else test_pass "pctile(x), p(33.3) matches _pctile"
print_summary "cegen egen agreement"
global CTOOLS_TEST_COMPLETE "checks"
