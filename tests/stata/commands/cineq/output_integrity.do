do "tests/stata/lib/validate_setup.do"
clear
quietly set obs 20000
gen double income = mod(_n, 167) + 1
gen byte g = mod(_n, 10)
gen double w = g + 1
label data "Household incomes"
label variable income "Annual income"
tempfile source
quietly save `source'
capture noisily {
    foreach opts in "format(%9s)" "saving(`source'/no/result, replace)" {
        capture cineq income, stats(gini) noprint clear `opts'
        local rc = _rc
        assert `rc' == cond(substr("`opts'", 1, 6)=="format", 120, 603)
        assert c(k) == 3 & _N == 20000 & c(changed) == 0
        assert "`: data label'" == "Household incomes"
        assert "`: variable label income'" == "Annual income"
        assert c(filename) == "`source'"
        cf _all using `source'
    }
}
if _rc test_fail "failed clear preserves source and metadata" "r(`=_rc')"
else test_pass "failed clear preserves source and metadata"

if c(stata_version) >= 16 {
    tempname dest
    frame create `dest'
    frame `dest': quietly set obs 1
    frame `dest': gen original = 42
    capture noisily {
        foreach opts in "format(%9s)" "saving(`source'/no/result, replace)" {
            capture cineq income, stats(gini) frame(`dest', replace) noprint `opts'
            local rc = _rc
            assert `rc' == cond(substr("`opts'", 1, 6)=="format", 120, 603)
            frame `dest': assert original == 42 & _N == 1 & c(k) == 1
            cf _all using `source'
        }
        cineq income, stats(gini) frame(`dest', replace) noprint
        frame `dest': assert gini < . & N == 20000
    }
    if _rc test_fail "result frame is published only on success" "r(`=_rc')"
    else test_pass "result frame is published only on success"
    capture frame drop `dest'
    tempfile unique
    mata: st_local("alias", pathrmsuffix(st_local("unique")) + "_outputs")
    capture noisily {
        quietly save "`alias'.dta"
        mata: st_local("other", subinstr(st_local("alias"), "/", "/./", 1))
        foreach ext in "" ".dta" {
            capture cineq income, stats(gini) bygroup(g) noprint ///
                saving("`other'`ext'", replace) subgroupsaving("`alias'.dta", replace)
            assert _rc == 198
            cf _all using "`alias'.dta"
        }
    }
    local rc = _rc
    capture erase "`alias'.dta"
    if `rc' test_fail "pooled and subgroup files cannot alias" "r(`rc')"
    else test_pass "pooled and subgroup files cannot alias"
}

capture noisily {
    cineq income if g==9, stats(p99) noprint
    scalar p9 = r(p99)
    cineq income, stats(p99.9 p99 ge0.3 a1.2) bygroup(g) noprint
    matrix pooled = r(stats)
    assert r(p99_9) == pooled[1,1] & r(ge0_3) == pooled[1,3] & r(a1_2) == pooled[1,4]
    assert r(sg_p99_9) == scalar(p9) & r(sg_ge0_3) < . & r(sg_a1_2) < .
}
if _rc test_fail "decimal statistics retain pooled names and subgroup aliases" "r(`=_rc')"
else test_pass "decimal statistics retain pooled names and subgroup aliases"

capture noisily {
    set seed 579
    gen byte keep = runiform()<.5
    local state = c(rngstate)
    cineq income if keep [aw=w], noprint
    matrix reference = r(stats)
    local n = r(N)
    set seed 579
    cineq income if runiform()<.5 [aw=w+0], noprint
    assert r(N) == `n' & mreldif(r(stats),reference) == 0
    assert c(rngstate) == "`state'"
}
if _rc test_fail "weights respect a single evaluation of if" "r(`=_rc')"
else test_pass "weights respect a single evaluation of if"
print_summary "cineq output and sample integrity"
global CTOOLS_TEST_COMPLETE "checks"
