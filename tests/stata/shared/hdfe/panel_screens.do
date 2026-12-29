do tests/stata/lib/validate_setup.do
quietly ctools, threads(4)
clear
set obs 160000
set seed 98171
gen int firm = mod(_n-1,800)+1
gen int year = mod(ceil(_n/800),20)
gen int group = ceil(100*runiform())
gen int industry = ceil(300*runiform())
gen int state = ceil(50*runiform())
gen double x = rnormal()
gen double z = rnormal()
gen int y = rpoisson(exp(.25+.1*x-.2*z))

* The first run of 800 equal values suggests a regular panel. One
* exception near the end changes the singleton list.
gen int late = year
replace late = 25 in 143333
capture noisily {
    quietly creghdfe y x z, absorb(firm group year)
    assert e(df_a) == 918 & e(N) == _N
    quietly creghdfe y x z, absorb(firm group late)
    assert e(df_a) == 918 & e(num_singletons) == 1
    assert e(sample) == (_n != 143333)
}
if _rc test_fail "late singleton inside a time block" "r(`=_rc')"
else test_pass "late singleton inside a time block"

* One pair is disconnected, then one pair has just one late bridge.
gen int bay = 1000*(firm<=400)+group
gen byte link = mod(year,2)
capture noisily {
    quietly creghdfe y x z, absorb(firm group bay)
    assert e(df_a) == 999
    quietly creghdfe y x z, absorb(group year link)
    assert e(df_a) == 119
    replace link = !link in 153333
    quietly creghdfe y x z, absorb(group year link)
    assert e(df_a) == 120
}
if _rc test_fail "pairwise degrees of freedom and a late bridge" "r(`=_rc')"
else test_pass "pairwise degrees of freedom and a late bridge"

* The second fit has collinear regressors in the prefix alone.
gen double lagged = cond(_n<=25000,x,z)
foreach v in z lagged {
    capture noisily {
        quietly cppmlhdfe y x `v', absorb(firm group year industry state)
        assert e(N) == _N & e(num_separated) == 0
        matrix b = e(b)
        matrix V = e(V)
        quietly cppmlhdfe y x `v', absorb(firm group year industry state) separation(fe)
        mata: assert(mreldif(st_matrix("b"), st_matrix("e(b)")) == 0)
        mata: assert(mreldif(st_matrix("V"), st_matrix("e(V)")) == 0)
    }
    if _rc test_fail "five effects with x and `v'" "r(`=_rc')"
    else test_pass "five effects with x and `v'"
}

* Every pair is connected on the positives, but a+b+c is 1 on
* positive rows and 2 on zeros. All zeros must be separated.
gen int code = mod(_n,6)
gen byte a = inlist(code,0,3,4)
gen byte b = inlist(code,1,3,5)
gen byte c = inlist(code,2,4,5)
gen int ysep = cond(code<3,1+y,0)
capture noisily {
    quietly cppmlhdfe ysep x z, absorb(a b c)
    assert e(N) == 80000 & e(num_separated) == 80000
    assert e(sample) == (code<3)
}
if _rc test_fail "separation by three effects together" "r(`=_rc')"
else test_pass "separation by three effects together"

gen byte sep = (y==0 & mod(_n,20)==0)
capture noisily {
    quietly cppmlhdfe y x sep, absorb(firm group year)
    assert e(sample) == !sep
}
if _rc test_fail "separation by a regressor with three effects" "r(`=_rc')"
else test_pass "separation by a regressor with three effects"
print_summary "fixed effect panel screens"
global CTOOLS_TEST_COMPLETE "checks"
