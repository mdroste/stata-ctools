* csample draws the same rows on one and eight threads; csample and cbsample
* with if draw within the selected rows only.
do "tests/stata/lib/validate_setup.do"

clear
set obs 512
gen long key = _n
gen byte g = floor((_n-1)/64)
gen double x = mod(_n, 10)
* med and avg as the crangestat thread check leaves them, so the data match
* what this check used when it ran after that one
gen double med = x
gen double avg = x
capture noisily {
    tempfile original selected
    save `original'
    set seed 142
    csample, count(20) by(g) threads(1)
    assert _N==160
    sort key
    save `selected'
    use `original', clear
    set seed 142
    csample, count(20) by(g) threads(8)
    sort key
    cf _all using `selected'
    use `original', clear
    csample if key<=100, count(20) threads(8)
    count if key<=100
    assert r(N)==20
    use `original', clear
    gen double freq=0
    cbsample 20 if key<=100, weight(freq) threads(8)
    quietly summarize freq, meanonly
    assert r(sum)==20
}
if _rc test_fail "sampling grouping and filtered maps" "r(`=_rc')"
else test_pass "sampling grouping and filtered maps"

print_summary "csample threads and filters"
global CTOOLS_TEST_COMPLETE "checks"
