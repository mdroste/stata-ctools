* Missing range keys around the size thresholds: rows with a key use only
* the rows with keys, with and without excludeself
do tests/stata/lib/validate_setup.do
capture noisily {
    foreach n in 999 1000 1001 2001 {
        clear
        set obs `n'
        gen double key = _n
        replace key = .a in `n'
        gen double v = 1
        replace v = 1001 in `n'
        foreach excl in "" "excludeself" {
            crangestat (mean) actual=v (sum) total=v (count) count=v, interval(key . .) `excl'
            assert actual == 1 if !missing(key)
            assert total == `n'-1-("`excl'"!="") if !missing(key)
            assert count == total if !missing(key)
            drop actual total count
        }
    }
}
if _rc test_fail "A07 missing range keys across thresholds" "r(`=_rc')"
else test_pass "A07 missing range keys across thresholds"
print_summary "missing_keys"
    global CTOOLS_TEST_COMPLETE "checks"
