* cineq detailed summaries and subgroup export
do "tests/stata/lib/validate_setup.do"

capture noisily {
    clear
    set obs 40
    gen long id = _n
    gen byte g = mod(_n, 3)
    gen double y = _n - 2
    gen double w = 1 + mod(_n, 4)
    replace g = . in 4
    foreach cmd in ineqdec0 ineqdeco {
        foreach short in s su {
            tempfile expected actual
            log using `expected', text name(detailref)
            noisily `cmd' y if id != 10 in 1/35 [aw=w], `short' by(g)
            local N = r(N)
            local m = r(mean)
            log close detailref
            log using `actual', text name(detailgot)
            noisily cineq y if id != 10 in 1/35 [aw=w], `short' by(g) compat(`cmd')
            assert r(N) == `N' & reldif(r(mean),`m') < $DEFAULT_TOL
            log close detailgot
            assert id == _n
            foreach field in Smallest Largest Variance Skewness Kurtosis {
                assert strpos(fileread("`actual'"), "`field'") > 0
                assert strpos(fileread("`expected'"), "`field'") > 0
            }
        }
    }
    quietly cineq y, s sumdist(5) compat(ineqdeco)
    assert r(ngps) == 5
}
if _rc test_fail "summary abbreviations reproduce weighted detail fields and preserve estimates" "r(`=_rc')"
else test_pass "summary abbreviations reproduce weighted detail fields and preserve estimates"

capture noisily {
    if c(stata_version) >= 16 {
        clear
        set obs 24
        gen int g = mod(_n,2)
        gen str6 area = "A" + string(mod(_n,3))
        gen double x = _n
        tempfile detail
        cineq x, by(g) bygroup(area) stats(mean gini) subgroupsaving("`detail'") noprint
        assert r(N_subgroups) == 6 & r(subgroup_matrix) == 1
        tempname sub
        matrix `sub' = r(subgroups)
        assert _N == 24 & c(k) == 3
        use "`detail'", clear
        assert _N == 6 & g == floor((_n-1)/3) & area == "A" + string(mod(_n-1,3))
        assert N == 4 & mean == `sub'[_n,6] & gini == `sub'[_n,11]
        confirm variable v lambda theta lgmean
    }
}
if _rc test_fail "export preserves numeric and string keys, requested columns and pooled statistics" "r(`=_rc')"
else test_pass "export preserves numeric and string keys, requested columns and pooled statistics"

capture noisily {
    if c(stata_version) >= 16 {
        clear
        local limit = c(max_matdim)
        set obs `=`limit' + 1'
        gen long id = _n
        gen double x = _n
        * The file-only request avoids allocating a 65,534-row Stata
        * matrix, which can exhaust memory even with a single statistic.
        tempfile atlimit detail
        cineq x in 1/`limit', bygroup(id) stats(gini) subgroupsaving("`atlimit'", nomatrix) noprint
        assert r(N_subgroups)==`limit' & r(subgroup_matrix)==0 & r(mean)==(`limit'+1)/2
        quietly describe using "`atlimit'"
        assert r(N)==`limit'
        cineq x, bygroup(id) stats(gini) subgroupsaving("`detail'") noprint
        assert r(subgroup_matrix) == 0 & r(N_subgroups) == _N & r(N) == _N
        assert r(mean) == (_N+1)/2 & r(gini) > 0 & r(within_gini) == 0
        use "`detail'", clear
        assert id == _n & mean == id & gini == 0 & N == 1
    }
}
if _rc test_fail "pooled results survive when the subgroup table exceeds the matrix row limit" "r(`=_rc')"
else test_pass "pooled results survive when the subgroup table exceeds the matrix row limit"

print_summary "cineq detailed summaries and subgroup export"
global CTOOLS_TEST_COMPLETE "checks"
