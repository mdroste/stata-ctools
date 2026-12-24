* cregress called from a do-file that sets an old version: the version of the
* do-file, not the ado's own, decides whether Stata accepts matrix functions
* of e() in an expression (below 16 it does not). The fits and their results
* must be those of the current version.
do "tests/stata/lib/validate_setup.do"
sysuse auto, clear
quietly generate g = mod(_n, 7)
quietly generate h = mod(_n, 11)
local spec1 price mpg weight, absorb(g) vce(cluster g h)
local spec2 price mpg weight, absorb(g) vce(cluster h)
local spec3 price mpg weight [aw=turn], absorb(g) vce(cluster h)
local spec4 price, absorb(g) vce(cluster h)
local spec5 price ibn.foreign mpg, hascons
local spec6 price mpg i.foreign, vce(cluster g h)
local nspec 6

local now = c(version)
forvalues i = 1/`nspec' {
    quietly cregress `spec`i''
    matrix ref_b`i' = e(b)
    matrix ref_V`i' = e(V)
    foreach s in N df_m df_r F r2 r2_a rmse rank rank_mb {
        scalar ref_`s'`i' = e(`s')
    }
}
version 14.1
forvalues i = 1/`nspec' {
    capture quietly cregress `spec`i''
    local rc = _rc
    if `rc' {
        test_fail `"version 14.1: `spec`i''"' "r(`rc')"
        continue
    }
    matrix got_b = e(b)
    matrix got_V = e(V)
    local bad
    if mreldif(got_b, ref_b`i') != 0 | mreldif(got_V, ref_V`i') != 0 local bad "e(b) or e(V)"
    foreach s in N df_m df_r F r2 r2_a rmse rank rank_mb {
        if e(`s') != ref_`s'`i' local bad `bad' e(`s')
    }
    if "`bad'" == "" test_pass `"version 14.1: `spec`i''"'
    else test_fail `"version 14.1: `spec`i''"' "`bad' differ from version `now'"
}
version `now'

print_summary "cregress caller version"
global CTOOLS_TEST_COMPLETE "checks"
