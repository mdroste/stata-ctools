do tests/stata/lib/validate_setup.do
clear
quietly set obs 2000
set seed 673
gen double x = rnormal()
gen double y = x + rnormal()
gen byte b = y > 0
gen int group = mod(_n, 40)
gen double inc = abs(y)
gen double w = .
tempfile using
quietly save `using'
matrix policy = I(2)
matrix own = (1,3,5)
matrix priorV = (1,2)
foreach cmd in csort cbsample cjoinby cregress creghdfe clogistic cprobit cineq cqreg {
    local prefix `cmd'
    if inlist("`cmd'","clogistic","cprobit") local prefix cbinary
    scalar _`prefix'_budget = 123
    scalar __`prefix'_text = "user"
    matrix _`prefix'_policy = I(2)
    matrix colnames _`prefix'_policy = x y
    matrix __`prefix'_own = (1,3,5)
    local call y x
    if "`cmd'"=="csort" local call x
    if "`cmd'"=="cbsample" local call 20, weight(w)
    if "`cmd'"=="cjoinby" local call x using `using', unmatched(both)
    if "`cmd'"=="creghdfe" local call y x, absorb(group)
    if "`prefix'"=="cbinary" local call b x
    if "`cmd'"=="cineq" local call inc, noprint
    capture noisily {
        quietly `cmd' `call'
        capture `cmd' definitely_not_a_variable
        assert _rc != 0
        assert scalar(_`prefix'_budget)==123 & scalar(__`prefix'_text)=="user"
        assert mreldif(_`prefix'_policy,policy)==0
        assert "`: colnames _`prefix'_policy'"=="x y"
        assert mreldif(__`prefix'_own,own)==0
    }
    if _rc test_fail "`cmd' leaves session objects on success and error" "r(`=_rc')"
    else test_pass "`cmd' leaves session objects on success and error"
    quietly use `using', clear
}
capture noisily {
    scalar _csort_time_total = 951
    scalar _csort_held = "caller"
    capture csort definitely_not_a_variable
    assert _rc == 111 & scalar(_csort_held)=="caller"
    matrix __cregress_V = (1,2)
    csort y, verbose
    assert scalar(_csort_time_total)==951 & r(time_total)!=951
    assert scalar(_csort_held)=="caller"
    quietly cregress y x
    assert mreldif(__cregress_V,priorV)==0 & e(N)==2000
}
if _rc test_fail "exact internal name collisions" "r(`=_rc')"
else test_pass "exact internal name collisions"
print_summary "caller-owned scalars and matrices"
global CTOOLS_TEST_COMPLETE "checks"
