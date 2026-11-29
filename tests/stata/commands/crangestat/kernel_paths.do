* The same results whichever way crangestat goes: rows already in (by, key)
* order skip the sort; many by-groups of ten thousand rows or more share the
* threads group by group (one group alone takes a team of its own); min and
* max scan narrow windows and use a sparse table in wide ones.
capture do "tests/stata/lib/validate_setup.do"
if _rc do "validate_setup.do"
quietly {
    local all (count) a1=x (mean) a2=x (sum) a3=x (sd) a4=x (min) a5=x (max) a6=x
    local all `all' (median) a7=x (first) a8=x (last) a9=x (firstnm) a10=x (lastnm) a11=x
    local all `all' (obs) a12=x (missing) a13=x
    clear
    set seed 20261127
    set obs 300000
    gen long id = _n
    gen long g = floor(runiform() * 60)
    gen str4 gs = "s" + string(mod(g * 7, 60))
    gen double t = floor(runiform() * 4000)
    replace t = . if runiform() < .01
    gen double x = rnormal()
    replace x = . if runiform() < .05
    replace x = .a if runiform() < .01
    gen long firm = floor(runiform() * 20000)
    foreach cfg in "interval(t -3 3) by(g)" "interval(t -300 300) by(g) excludeself" ///
        "interval(t . .) by(g)" "interval(t -50 50) by(gs) excludeby(firm)" "interval(t -2 2)" {
        * shuffled rows go through the sort; the same rows in key order do not
        crangestat `all', `cfg'
        rename a* u*
        local by = cond(strpos("`cfg'", "by(gs)"), "gs", cond(strpos("`cfg'", "by(g)"), "g", ""))
        sort `by' t id
        crangestat `all', `cfg'
        sort id
        local bad
        forvalues j = 1/13 {
            capture assert a`j' == u`j'
            if _rc local bad `bad' `j'
        }
        if "`bad'" == "" test_pass "crangestat_paths sorted rows: `cfg'"
        else test_fail "crangestat_paths sorted rows: `cfg'" "statistics `bad' differ"
        drop a* u*
    }

    * 80 by-groups of about 12,500 rows together, then one at a time
    clear
    set obs 1000000
    gen long id = _n
    gen long g = floor(runiform() * 80)
    gen double t = floor(runiform() * 50000)
    gen double x = rnormal()
    replace x = . if runiform() < .05
    foreach cfg in "interval(t -10 10)" "interval(t -2000 2000) excludeself" {
        crangestat `all', `cfg' by(g)
        rename a* u*
        forvalues j = 1/13 {
            gen double o`j' = .
        }
        forvalues k = 0/79 {
            crangestat `all' if g == `k', `cfg'
            forvalues j = 1/13 {
                replace o`j' = a`j' if g == `k'
            }
            drop a*
        }
        local bad
        forvalues j = 1/13 {
            capture assert o`j' == u`j'
            if _rc local bad `bad' `j'
        }
        if "`bad'" == "" test_pass "crangestat_paths groups together and alone: `cfg'"
        else test_fail "crangestat_paths groups together and alone: `cfg'" "statistics `bad' differ"
        drop o* u*
    }
}
print_summary "crangestat_paths"

    global CTOOLS_TEST_COMPLETE "checks"
