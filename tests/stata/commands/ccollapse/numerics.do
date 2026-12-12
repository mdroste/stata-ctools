do tests/stata/lib/validate_setup.do
set seed 20261201
local processors = c(processors)
set processors 1

* A target just above a cumulative weight uses an absolute 1e-6 tolerance.
* A target just below it does not: _pctile is not the oracle for collapse.
foreach wt in aw iw pw fw {
    do tests/stata/lib/weighted_percentile_cases.do
    if "`wt'" == "fw" replace w = round(w*10000000) if w < .
    tempfile input reference
    quietly save `input'
    collapse (p1) q1=x (p25) q25=x (median) q50=x (p75) q75=x ///
        (p99) q99=x (iqr) spread=x [`wt'=w], by(g)
    quietly save `reference'
    foreach threads in 1 4 {
        use `input', clear
        capture noisily {
            ccollapse (p1) q1=x (p25) q25=x (median) q50=x (p75) q75=x ///
                (p99) q99=x (iqr) spread=x [`wt'=w], by(g) threads(`threads')
            cf _all using `reference'
        }
        if _rc test_fail "boundary percentiles [`wt'] threads(`threads') match collapse" "r(`=_rc')"
        else test_pass "boundary percentiles [`wt'] threads(`threads') match collapse"
    }
}

* The large-group parallel sort must reach the same boundary rule.
clear
set obs 1000002
generate double x = cond(_n <= _N/2, 0, 10)
generate double w = 1 + (_n==_N)*2^(-23)
tempfile large reference
quietly save `large'
collapse (median) q=x [aw=w]
capture assert q==5
if _rc test_fail "collapse's large-group [aw] median at the boundary is 5" "q = `=q[1]'"
else test_pass "collapse's large-group [aw] median at the boundary is 5"
quietly save `reference'
foreach threads in 1 4 {
    use `large', clear
    capture noisily {
        ccollapse (median) q=x [aw=w], threads(`threads')
        cf _all using `reference'
    }
    if _rc test_fail "large-group [aw] median at the boundary, threads(`threads'), matches collapse" "r(`=_rc')"
    else test_pass "large-group [aw] median at the boundary, threads(`threads'), matches collapse"
}
set processors `processors'
print_summary "ccollapse numerics"
global CTOOLS_TEST_COMPLETE "checks"
