do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do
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
* A draw that fails leaves the random-number state, as in bsample
capture noisily {
    clear
    set obs 6
    gen cl = ceil(_n/2)
    set seed 99
    local state = c(rngstate)
    foreach call in "500" "1000, cluster(cl)" {
        capture cbsample `call'
        assert _rc == 498
        assert c(rngstate) == "`state'"
    }
}
if _rc test_fail "a failed draw leaves the random-number state" "r(`=_rc')"
else test_pass "a failed draw leaves the random-number state"

* A failure after the first observation is dropped says so
capture noisily {
    global CTOOLS_cbsample_fault idpass
    _ct_output cbsample, cluster(cl) idcluster(new)
    global CTOOLS_cbsample_fault
    assert r(rc) == 920
    assert strpos(`"`r(text)'"', "incomplete bootstrap sample")
}
local rc = _rc
global CTOOLS_cbsample_fault
if `rc' test_fail "a failure during expansion reports the incomplete sample" "r(`rc')"
else test_pass "a failure during expansion reports the incomplete sample"

* More group variables than Stata's plugin argument can list
capture noisily {
    clear
    set obs 40
    mata: (void) st_addvar("byte", "v" :+ strofreal(1..1500))
    mata: st_store(., ., J(1, 1500, mod(1::40, 4)))
    gen byte g = v1
    cbsample 3, strata(v1-v1500)
    assert _N == 12
    cbsample 2, cluster(v1-v1500)
    assert _N == 6
    clear
    set obs 40
    mata: (void) st_addvar("byte", "v" :+ strofreal(1..1500))
    mata: st_store(., ., J(1, 1500, mod(1::40, 4)))
    csample 2, count by(v1-v1500)
    assert _N == 8
}
if _rc test_fail "1,500 group variables in cbsample and csample" "r(`=_rc')"
else test_pass "1,500 group variables in cbsample and csample"

print_summary "bootstrap id allocation"
global CTOOLS_TEST_COMPLETE "checks"
