* Exact egen comparisons for work-aware row scheduling and shared cut selection.
do "tests/stata/lib/validate_setup.do"

capture program drop _cegen_perf_cmp
program define _cegen_perf_cmp
    args expression options qualifier dtype
    foreach v in __ep __cp __ed __cd {
        capture drop `v'
    }
    capture label drop __ep
    capture label drop __cp
    capture egen `dtype' __ep = `expression' `qualifier', `options'
    local erc = _rc
    foreach th in 1 2 16 {
        foreach v in __cp __ed __cd {
            capture drop `v'
        }
        capture label drop __cp
        capture cegen `dtype' __cp = `expression' `qualifier', `options' threads(`th')
        local crc = _rc
        local why ""
        if `crc' != `erc' local why "rc egen=`erc' cegen=`crc'"
        else if !`erc' {
            capture assert __ep == __cp
            if _rc local why "values"
            if "`: type __ep'" != "`: type __cp'" local why "`why' storage type"
            if "`: format __ep'" != "`: format __cp'" local why "`why' format"
            if `"`: variable label __ep'"' != `"`: variable label __cp'"' local why "`why' variable label"
            local le : value label __ep
            local lc : value label __cp
            if ("`le'"=="") != ("`lc'"=="") local why "`why' value label"
            else if "`le'" != "" {
                decode __ep, gen(__ed)
                decode __cp, gen(__cd)
                capture assert __ed == __cd
                if _rc local why "`why' label text"
            }
        }
        if `"`why'"' == "" test_pass "cegen performance `expression' `options' `qualifier' `dtype' threads(`th')"
        else test_fail "cegen performance `expression' `options' `qualifier' `dtype' threads(`th')" "`why'"
    }
    foreach v in __ep __cp __ed __cd {
        capture drop `v'
    }
    capture label drop __ep
    capture label drop __cp
end

quietly {
    clear
    set seed 20261202
    set obs 4096
    gen byte sample = mod(_n,3) != 0
    forvalues j=1/128 {
        gen double y`j' = cond(mod(_n+`j',7)==0, round(rnormal()*4), rnormal())
        replace y`j' = .a if mod(_n+`j',17)==0
        replace y`j' = .z if mod(_n+`j',29)==0
        replace y`j' = . if mod(_n,61)==0
    }
    * The wide regular loops now run below the former 200,000-row cutoff.
    foreach dtype in float double {
        foreach fn in rowtotal rowmean rowsd rowmin rowmax rowfirst rowlast rowmiss rownonmiss rowmedian diff {
            _cegen_perf_cmp "`fn'(y1-y128)" "" "" "`dtype'"
            _cegen_perf_cmp "`fn'(y1-y128)" "" "if sample" "`dtype'"
        }
        foreach p in 1 25 33.3 50 90 99 {
            _cegen_perf_cmp "rowpctile(y1-y128)" "p(`p')" "" "`dtype'"
        }
        _cegen_perf_cmp "rowtotal(y1-y128)" "missing" "" "`dtype'"
    }
    foreach fn in anycount anymatch {
        _cegen_perf_cmp "`fn'(y1-y128)" "values(-2 -1 0 0 1 2)" "" "float"
    }
    * Around the new 128-column worker budget; sort small/large rows alike.
    foreach last in 1563 1564 2000 {
        foreach width in 4 32 33 128 {
            _cegen_perf_cmp "rowmedian(y1-y`width')" "" "in 1/`last'" "double"
        }
    }
    * Integer promotion chains must retain their operation order and types.
    foreach dtype in byte int long {
        foreach fn in rowtotal rowmin rowmax rowfirst rowlast {
            _cegen_perf_cmp "`fn'(y1-y128)" "" "if sample" "`dtype'"
        }
    }
    gen str8 s1 = cond(sample,"alpha","")
    gen str8 s2 = cond(mod(_n,5),"beta","")
    _cegen_perf_cmp "rowmiss(y1-y64 s1 s2)" "" "" "float"
    _cegen_perf_cmp "rownonmiss(y1-y64 s1 s2)" "strok" "" "float"

    clear
    set obs 2048
    gen double x = .
    gen byte sample = mod(_n,5)==0
    * Many bins, exact integer ranks and means of adjacent ranks, repeated
    * values, float working-copy rounding, and degenerate selected samples.
    foreach deftype in float double {
        set type `deftype'
        forvalues shape=1/6 {
            if `shape'==1 replace x = rnormal()
            if `shape'==2 replace x = mod(_n,11)-5
            if `shape'==3 replace x = 7
            if `shape'==4 replace x = _N-_n
            if `shape'==5 replace x = 1+(_n-1024)*2^-26
            if `shape'==6 replace x = 1e17+mod(_n,5)*32
            replace x = .a if mod(_n,19)==0
            replace x = .z if mod(_n,37)==0
            foreach q in 2 3 10 32 100 1000 2049 {
                _cegen_perf_cmp "cut(x)" "group(`q')" "" "float"
                _cegen_perf_cmp "cut(x)" "group(`q')" "if sample" "float"
            }
            _cegen_perf_cmp "cut(x)" "group(100) label" "if sample" "float"
            _cegen_perf_cmp "cut(x)" "group(1000)" "in 1/2" "float"
            _cegen_perf_cmp "cut(x)" "group(1000)" "in 1/1" "float"
            _cegen_perf_cmp "cut(x)" "group(10)" "if 0" "float"
        }
    }
    set type float
    replace x = .z
    _cegen_perf_cmp "cut(x)" "group(1000)" "" "float"
    _cegen_perf_cmp "cut(x)" "group(2050)" "" "float"
    replace x = _n/128-8
    _cegen_perf_cmp "cut(x)" "at(-8 -2 0 1 8)" "" "double"
    _cegen_perf_cmp "cut(x)" "at(-8 -2 0 1 8) icodes label" "if sample" "float"

    * Above the parallel selector threshold, including its tied-data fallback.
    clear
    set obs 300001
    gen double x = rnormal()
    gen byte sample = mod(_n,17)!=0
    foreach q in 2 10 1000 {
        _cegen_perf_cmp "cut(x)" "group(`q')" "if sample" "float"
    }
    * Large-sample scalar selection must retain the sample between the two
    * quartiles of iqr() and between the two medians of mad().
    foreach fn in median iqr mad {
        _cegen_perf_cmp "`fn'(x)" "" "if sample" "double"
    }
    _cegen_perf_cmp "pctile(x)" "p(33.3)" "" "double"
    replace x = mod(_n,3)
    _cegen_perf_cmp "cut(x)" "group(1000)" "" "float"
    replace x = 7
    _cegen_perf_cmp "cut(x)" "group(1000)" "" "float"
}
print_summary "cegen performance paths"
global CTOOLS_TEST_COMPLETE "checks"
