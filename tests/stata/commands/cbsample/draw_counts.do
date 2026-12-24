* cbsample's draw counts with a size, strata and clusters, and cluster
* labels repeated across strata as separate sampling units.
do tests/stata/lib/validate_setup.do

set seed 922
capture noisily {
    clear
    set obs 40
    gen cl = ceil(_n/10)
    gen str3 st = cond(cl<=2,"a","b")
    gen freq = 0
    cbsample 1, cluster(cl) weight(freq)
    summarize freq, meanonly
    assert r(sum) == 10
    cbsample 2, strata(cl) weight(freq)
    summarize freq, meanonly
    assert r(sum) == 8
    cbsample, strata(cl) weight(freq)
    summarize freq, meanonly
    assert r(sum) == 40
    cbsample 1, strata(st) cluster(cl) weight(freq)
    bysort st: egen drawn = total(freq)
    assert drawn == 10
    capture cbsample 3, strata(st) cluster(cl) weight(freq)
    assert _rc == 498
    assert _N == 40
    drop drawn
    * Repeated cluster labels in different strata are separate sampling units.
    replace cl = mod(cl,2)
    cbsample 1, strata(st) cluster(cl) weight(freq)
    bysort st: egen drawn = total(freq)
    assert drawn == 10
    cbsample 2, strata(st)
    assert _N == 4
}
if _rc test_fail "S08 bootstrap draw counts" "r(`=_rc')"
else test_pass "S08 bootstrap draw counts"

* weight() marks the data changed, as bsample does, also when the plugin
* stores the counts in the variable itself; a refused draw does not
capture noisily {
    clear
    set obs 40
    gen byte st = mod(_n, 2)
    gen byte w = 0
    foreach how in "cbsample, weight(w)" "cbsample 5, weight(w)" "cbsample 5, strata(st) weight(w)" {
        mata: st_updata(0)
        `how'
        assert c(changed) == 1
    }
    mata: st_updata(0)
    capture cbsample 41, weight(w)
    assert _rc == 498
    assert c(changed) == 0
}
if _rc test_fail "cbsample, weight() marks the data changed" "r(`=_rc')"
else test_pass "cbsample, weight() marks the data changed"
print_summary "draw_counts"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
