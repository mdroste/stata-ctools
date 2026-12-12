do tests/stata/lib/validate_setup.do
* Positive small relative incomes must not turn into log(0).
clear
set obs 2
gen byte row=_n
foreach units in 1e-100 1 1e100 {
    gen double income=cond(_n==1,1,1e20)*`units'
    quietly cineq income, stats(ge0 gem1 ge1 a1 a2 ede1 ede2 vlog) noprint
    capture noisily {
        assert reldif(r(ge0),ln((1+1e20)/2)-ln(1e20)/2)<1e-12
        assert reldif(r(gem1),1.25e19)<1e-12
        assert reldif(r(vlog),(ln(1e20)/2)^2)<1e-12
        assert reldif(r(a1),1-2e-10)<1e-12
        assert reldif(r(ede1),1e10*`units')<1e-12
        assert reldif(r(ede2),2*`units')<1e-12
    }
    if _rc test_fail "small relative incomes, units `units'" "r(`=_rc')"
    else test_pass "small relative incomes, units `units'"
    drop income
}
* The domain distinction must not damage near-equality calculations.
gen double income=1+cond(_n==1,-1e-6,1e-6)
quietly cineq income, stats(ge0 gem1 ge2) noprint
capture noisily {
    assert abs(r(ge0)-5e-13)<1e-21
    assert abs(r(gem1)-5e-13)<1e-21
}
if _rc test_fail "near-equal incomes" "r(`=_rc')"
else test_pass "near-equal incomes"
* Source validity must not depend on the units, including float rounding.
drop income
foreach units in 1e-100 1e-8 1 1e100 {
    gen double income=_n*`units'
    gen double source=2*income
    capture cineq income, sources(source) stats(gini) noprint
    if _rc==459 test_pass "source larger than the income refused, units `units'"
    else test_fail "source larger than the income refused, units `units'" "rc=`=_rc'"
    replace source=income
    quietly cineq income, sources(source) stats(gini) noprint
    matrix s=r(sources)
    capture noisily {
        assert abs(s[1,2]-1)<1e-12
        assert abs(s[1,7]-r(gini))<1e-12
    }
    if _rc test_fail "source shares, units `units'" "r(`=_rc')"
    else test_pass "source shares, units `units'"
    drop income source
}
gen float a=_n*1e-8
gen float b=_n*3e-8
gen float income=a+b
quietly cineq income, sources(a b) noprint
matrix s=r(sources)
capture assert abs(s[1,2]+s[2,2]-1)<1e-6
if _rc test_fail "float sources sum to one" "r(`=_rc')"
else test_pass "float sources sum to one"
* lorenz(3) and shares(3) are evaluated at exactly 1/3 and 2/3 (they were
* rounded to 7 digits): L(1/3) by hand, interpolating the sorted incomes
sysuse auto, clear
quietly cineq price, lorenz(3) shares(3) noprint
local l13 = r(lorenz33_33333)
local s1 = r(share0_33_33333)
preserve
keep price
sort price
quietly summarize price
local total = r(sum)
generate double cum = sum(price) / `total'
local pos = _N / 3
local lo = floor(`pos')
local hand = cum[`lo'] + (`pos' - `lo') * price[`lo' + 1] / `total'
restore
capture noisily {
    assert reldif(`l13', `hand') < 1e-12
    assert reldif(`s1', `hand') < 1e-12
}
if _rc test_fail "lorenz(3) and shares(3) at exactly 1/3" "r(`=_rc')"
else test_pass "lorenz(3) and shares(3) at exactly 1/3"

print_summary "cineq numerics"
global CTOOLS_TEST_COMPLETE "checks"
