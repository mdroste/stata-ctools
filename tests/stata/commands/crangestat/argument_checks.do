/* crangestat refuses thread counts out of range, takes extended missing
   values as unbounded constant bounds, and runs flexible statistics alone
   with verbose. */
do "tests/stata/lib/validate_setup.do"
set seed 612
clear
set obs 20
gen double x = _n
gen double y = x^2
gen double key = 21-_n
gen str8 payload = string(x)
foreach thread in -1 257 {
    capture crangestat (mean) x, interval(key -1 1) threads(`thread')
    if _rc == 198 test_pass "ASTRA-30 range rejects threads `thread'"
    else test_fail "ASTRA-30 range threads" "wrong status"
}
capture noisily {
    foreach miss in . .a .z {
        crangestat (mean) result=x, interval(key `miss' `miss')
        assert result == 10.5
        drop result
    }
}
if _rc test_fail "ASTRA-29 extended missing constant bounds" "r(`=_rc')"
else test_pass "ASTRA-29 extended missing constant bounds"
capture noisily {
    crangestat (cov) x y, interval(key . .) verbose
    assert !missing(cov_x)
}
if _rc test_fail "ASTRA-28 flexible-only verbose succeeds" "r(`=_rc')"
else test_pass "ASTRA-28 flexible-only verbose succeeds"
* RNG-01: an abbreviated interval() key is expanded before the result
* variables exist, so a result sharing its prefix does not make it ambiguous
capture noisily {
    preserve
    clear
    set obs 10
    gen long time = _n
    gen double price = _n^2
    crangestat (mean) time, interval(tim -2 2)
    assert time_mean == (max(1, time-2) + min(10, time+2)) / 2
    drop time_mean
    crangestat (sd) tim_sd=price, interval(tim -1 1)
    assert !missing(tim_sd)
    restore
}
if _rc test_fail "RNG-01 abbreviated interval() key" "r(`=_rc')"
else test_pass "RNG-01 abbreviated interval() key"
* RNG-02: no _crangestat_* scalars after a plain call; the documented timing
* scalars after verbose
capture noisily {
    preserve
    clear
    set obs 10
    gen double t = _n
    gen double v = _n
    scalar drop _all
    crangestat (mean) v, interval(t -2 2)
    foreach s in time_load time_sort time_groups time_compute time_store ///
        time_total nobs nstats ngroups threads_max openmp_enabled {
        capture confirm scalar _crangestat_`s'
        assert _rc
    }
    drop v_mean
    crangestat (mean) v, interval(t -2 2) verbose
    foreach s in time_load time_sort time_groups time_compute time_store ///
        time_total nobs nstats ngroups {
        confirm scalar _crangestat_`s'
    }
    assert scalar(_crangestat_nobs) == 10
    restore
}
if _rc test_fail "RNG-02 global scalars after plain and verbose calls" "r(`=_rc')"
else test_pass "RNG-02 global scalars after plain and verbose calls"
* set dp comma: fractional interval bounds
capture noisily {
    preserve
    clear
    set obs 40
    gen double t = _n / 4
    gen double v = mod(_n * 7, 11)
    local case = 0
    foreach bounds in "-1.5 1.5" "-.25 ." ". .75" "-1e-3 1e10" {
        local ++case
        rangestat (sum) r`case'=v, interval(t `bounds')
        set dp comma
        capture noisily crangestat (sum) c`case'=v, interval(t `bounds')
        local rc = _rc
        set dp period
        assert `rc' == 0
        assert reldif(c`case', r`case') < 1e-12
    }
    restore
}
if _rc test_fail "fractional interval bounds under set dp comma" "r(`=_rc')"
else test_pass "fractional interval bounds under set dp comma"
* More statistics and by() variables than Stata's plugin argument can list
capture noisily {
    clear
    set obs 30
    gen int t = _n
    mata: (void) st_addvar("byte", "v" :+ strofreal(1..1500))
    mata: st_store(., "v" :+ strofreal(1..1500), J(1, 1500, mod(1::30, 3)))
    preserve
    rangestat (mean) v1-v600, interval(t -2 0)
    keep *_mean
    tempfile expected
    save `expected'
    restore, preserve
    crangestat (mean) v1-v600, interval(t -2 0)
    keep *_mean
    cf _all using `expected'
    restore
    gen byte g = v1
    crangestat (sum) few=t, interval(t -9 0) by(g)
    crangestat (sum) many=t, interval(t -9 0) by(v1-v1500)
    assert few == many
}
if _rc test_fail "600 statistics and 1,500 by() variables" "r(`=_rc')"
else test_pass "600 statistics and 1,500 by() variables"
print_summary "crangestat argument checks"
global CTOOLS_TEST_COMPLETE "checks"
