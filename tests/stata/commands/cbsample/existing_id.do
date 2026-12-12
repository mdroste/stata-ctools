do tests/stata/lib/validate_setup.do
set seed 15213


capture noisily {
    clear
    set obs 6
    gen cl = ceil(_n/2)
    gen str10 old = "old"+string(_n)
    foreach invalid in "old cl" "old*" "_all" {
        capture cbsample 2, cluster(cl) idcluster(`invalid')
        assert _rc!=0 & _N==6 & old=="old"+string(_n) & cl==ceil(_n/2)
    }
    capture cbsample not_a_variable, cluster(cl) idcluster(old)
    assert _rc!=0 & _N==6 & old=="old"+string(_n)
    capture cbsample 5, cluster(cl) idcluster(old)
    assert _rc!=0 & _N==6 & old=="old"+string(_n)
    cbsample 2, cluster(cl) idcluster(old)
    confirm numeric variable old
    assert _N==4 & !missing(old) & inrange(old,1,2)
}
if _rc test_fail "an invalid size leaves an existing idcluster variable intact" "r(`=_rc')"
else test_pass "an invalid size leaves an existing idcluster variable intact"

print_summary "bootstrap id allocation"
global CTOOLS_TEST_COMPLETE "checks"
