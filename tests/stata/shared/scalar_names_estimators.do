* A dataset column wins over a bare scalar of the same name in a Stata
* expression. Plugin results must remain identical with either setting
* of varabbrev, even when both exact names and longer names exist.
do tests/stata/lib/validate_setup.do
clear
set seed 12593
set obs 100
gen double z = rnormal()
gen double x = z + rnormal()
gen double y = 2*x + rnormal()
gen double count = 1 + rpoisson(exp(.2*x))
gen byte g = mod(_n,4)
gen byte h = mod(_n,13)
local creghdfe y x, absorb(g) vce(cluster h)
local cppmlhdfe count x, absorb(g) vce(cluster h)
local civreghdfe y (x=z), absorb(g) vce(cluster h) ffirst
local fields_creghdfe df_r ic num_singletons r2
local fields_cppmlhdfe df ic ic2 ll ll_0 deviance num_separated
local fields_civreghdfe df_r r2 F_first1 partial_r2_1
local prior `c(varabbrev)'
foreach cmd in creghdfe cppmlhdfe civreghdfe {
    quietly `cmd' ``cmd''
    local fields N df_a N_clust rss rmse `fields_`cmd''
    foreach field of local fields {
        scalar ref_`field' = e(`field')
    }
    matrix ref_b = e(b)
    matrix ref_V = e(V)
    matrix ref_dof_table = e(dof_table)
    foreach mode in on off {
        preserve
        set varabbrev `mode'
        capture noisily {
            foreach field in N N_clust N_clust_1 df_r df_a df_a_for_vce df_nested ///
                    fe_nested_1 num_levels_1 rss rmse tss ll ll_0 deviance ///
                    num_singletons num_separated irls_iterations ic2 iterations ///
                    F1_1 partial_r2_1 {
                gen double __`cmd'_`field' = 37
            }
            gen double __`cmd'_r2_long = 65
            gen double _`cmd'_time_total = 65
            quietly datasignature
            local before `r(datasignature)'
            quietly `cmd' ``cmd'' verbose
            assert e(N) == 100 & e(N_clust) == 13
            foreach field of local fields {
                assert e(`field') < . & e(`field') == scalar(ref_`field')
            }
            assert mreldif(e(b),ref_b) == 0 & mreldif(e(V),ref_V) == 0
            assert mreldif(e(dof_table),ref_dof_table) == 0
            quietly datasignature
            assert "`before'" == "`r(datasignature)'"
        }
        local rc = _rc
        restore
        if `rc' test_fail "`cmd' reads plugin scalars with varabbrev `mode'" "r(`rc')"
        else test_pass "`cmd' reads plugin scalars with varabbrev `mode'"
    }
}
set varabbrev `prior'
print_summary "scalar_names_estimators"
global CTOOLS_TEST_COMPLETE "checks"
