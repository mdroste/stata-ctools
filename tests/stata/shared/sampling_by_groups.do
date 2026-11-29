/* Targeted regression tests for audit findings A01--A17. Run from the root. */
do tests/stata/lib/validate_setup.do
set seed 530467
program p1_groups
    foreach cmd in csample cbsample {
        foreach kind in string numeric mixed missing {
            clear
            set obs 10
            gen id = _n
            gen str1 s = cond(_n<=5,"A","B")
            gen double g = cond(_n<=5,.1,1e12)
            if "`kind'" == "missing" replace g = cond(_n<=5,.a,.b)
            local groups s
            if inlist("`kind'","numeric","missing") local groups g
            if "`kind'" == "mixed" local groups s g
            if "`cmd'" == "cbsample" & "`kind'" == "missing" {
                replace g = 1 in 1/5
                cbsample 1, strata(g)
                assert _N == 1 & g == 1
                continue
            }
            if "`cmd'" == "csample" csample, count(1) by(`groups')
            else cbsample 1, strata(`groups')
            assert _N == 2
            isid `groups', missok
        }
    }
end

capture noisily p1_groups
if _rc test_fail "P1 groups" "r(`=_rc')"
else test_pass "P1 groups"
print_summary "sampling_by_groups"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
