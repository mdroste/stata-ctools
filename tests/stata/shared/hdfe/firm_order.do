do tests/stata/lib/validate_setup.do
clear
set obs 160000
set seed 34203
gen int firm = ceil(_n/200)
gen int year = mod(_n-1,20)
gen int group = ceil(100*runiform())
gen int industry = ceil(500*runiform())
gen int state = ceil(50*runiform())
gen double x = rnormal()
gen double z = rnormal()
gen double off = .2*runiform()
gen byte w = mod(_n,3)+1
gen int y = rpoisson(exp(.25+.1*x-.2*z+off))

* One observation connects the two groups in the full sample. Without
* a positive outcome on that row, the two effects separate it.
gen byte half = firm>400
quietly ctools, threads(4)
capture noisily {
    quietly creghdfe y x z, absorb(firm group half)
    assert e(df_a) == 899
    quietly replace half = 0 in 159999
    quietly creghdfe y x z, absorb(firm group half)
    assert e(df_a) == 900
    quietly replace y = 0 in 159999
    quietly cppmlhdfe y x z, absorb(firm group half)
    assert e(num_separated) == 1
    assert e(sample) == (_n != 159999)
    quietly replace y = 1 in 159999
    quietly cppmlhdfe y x z, absorb(firm group half)
    assert e(N) == _N & e(num_separated) == 0
}
if _rc test_fail "one late bridge between firm groups" "r(`=_rc')"
else test_pass "one late bridge between firm groups"

* Each firm's first positive outcome can lie past the probes. Include
* the last incomplete tile of the update and a shorter last firm.
quietly replace y = 0 if mod(_n-1,200)<18
foreach opt in plain weighted {
    local weight
    local offset
    if "`opt'" == "weighted" {
        local weight [pw=w]
        local offset offset(off)
    }
    capture noisily {
        quietly ctools, threads(1)
        quietly cppmlhdfe y x z in 1/159937 `weight', absorb(firm group year industry state) `offset'
        assert e(N) == 159937
        matrix b = e(b)
        matrix V = e(V)
        scalar ll = e(ll)
        scalar dev = e(deviance)
        scalar it = e(ic)
        quietly ctools, threads(8)
        quietly cppmlhdfe y x z in 1/159937 `weight', absorb(firm group year industry state) `offset'
        assert e(sample) == (_n<=159937)
        assert e(ll) == scalar(ll) & e(deviance) == scalar(dev) & e(ic) == scalar(it)
        mata: assert(mreldif(st_matrix("b"), st_matrix("e(b)")) == 0)
        mata: assert(mreldif(st_matrix("V"), st_matrix("e(V)")) == 0)
    }
    if _rc test_fail "firm-ordered PPML, `opt'" "r(`=_rc')"
    else test_pass "firm-ordered PPML, `opt'"
}
print_summary "firm-ordered panels"
global CTOOLS_TEST_COMPLETE "checks"
