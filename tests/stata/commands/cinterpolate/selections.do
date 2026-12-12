/* cinterpolate under if/in selections and by() groups gives ipolate's values
   and leaves the data in order; every missing x is written; a long strL
   by-key with missing x is never read. */
do "tests/stata/lib/validate_setup.do"
version 16
set seed 72391
set obs 20000
gen long id = _n
gen str8 g = "g" + string(mod(id,13))
gen double x = floor(id/13)
gen double y = 3*x + mod(id,13)
replace y = . if mod(id,5)==0
replace x = .a if mod(id,11)==0
replace g = "" if mod(id,31)==0
gen str80 text = cond(mod(id,7)==0,"", cond(mod(id,3)==0,"alpha", ///
    cond(mod(id,3)==1,"  alpha|beta  ","alpha||東京|tail")))
forvalues j=1/8 {
    gen double v`j' = rnormal()
    gen str24 s`j' = "unused payload" + string(mod(id,100))
}
foreach selection in "" "if mod(id,3)==0" "in 13/17000" ///
    "if mod(id,3)==1 in 13/17000" "if 0" "if missing(x)" {
    foreach grouping in "" "by(g)" "by(x)" "by(y)" {
        ipolate y x `selection', gen(expected) epolate `grouping'
        cinterpolate y x `selection', gen(actual) epolate `grouping'
        capture noisily {
            assert reldif(actual,expected)<1e-12 | (missing(actual)&missing(expected))
            assert id==_n
        }
        if _rc test_fail "epolate matches ipolate: [`selection'] [`grouping']" "r(`=_rc')"
        else test_pass "epolate matches ipolate: [`selection'] [`grouping']"
        drop expected actual
    }
}
* Every missing x value must be written even with an uninitialized destination.
replace x=.z
cinterpolate y x, gen(actual) epolate
capture assert actual==.
if _rc test_fail "all-missing x writes missing everywhere" "r(`=_rc')"
else test_pass "all-missing x writes missing everywhere"
drop actual

* Missing-x rows must be excluded before attempting SPI reads of long by-keys.
clear
set obs 3
gen double x=_n
gen double y=2*x
replace x=.z in 2
gen strL longkey="g"
forvalues j=1/12 {
    quietly replace longkey=longkey+longkey in 2
}
cinterpolate y x, by(longkey) gen(actual) epolate
capture noisily {
    assert actual==y if !missing(x)
    assert actual==. if missing(x)
}
if _rc test_fail "long strL by-key skipped where x is missing" "r(`=_rc')"
else test_pass "long strL by-key skipped where x is missing"
drop actual
replace x=.
cinterpolate y x, by(longkey) gen(actual)
capture assert actual==.
if _rc test_fail "long strL by-key with all x missing" "r(`=_rc')"
else test_pass "long strL by-key with all x missing"
print_summary "cinterpolate selections"
global CTOOLS_TEST_COMPLETE "checks"
