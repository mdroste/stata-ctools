do tests/stata/lib/validate_setup.do
clear
set seed 1199
set obs 100
generate double x = rnormal()
generate double y = 1 + 2*x + rnormal()
generate g = ceil(_n/10)
quietly creghdfe y x, absorb(g) residuals(saved_residual)
matrix replay_b = e(b)
matrix replay_V = e(V)
local replay_N = e(N)
local replay_cmdline `"`e(cmdline)'"'
generate byte replay_sample = e(sample)
tempfile replay_data
save `replay_data'
foreach options in "" ", level(90)" ", cformat(%9.3f)" {
    quietly creghdfe `options'
    assert mreldif(e(b),replay_b) == 0 & mreldif(e(V),replay_V) == 0
    assert e(N) == `replay_N' & e(sample) == replay_sample
    assert `"`e(cmdline)'"' == `"`replay_cmdline'"'
    cf _all using `replay_data', all
    test_pass "replay preserves data and estimates: `options'"
}
quietly regress y x
matrix replay_b = e(b)
capture creghdfe
assert _rc == 301
assert "`e(cmd)'" == "regress" & mreldif(e(b),replay_b) == 0
ereturn clear
capture creghdfe
assert _rc == 301
test_pass "replay rejects absent or unrelated estimates without clearing them"
* reghdfe's replay options suppress the header, the table and the absorbed
* degrees of freedom; e() is kept
quietly creghdfe y x, absorb(g)
matrix replay_b = e(b)
foreach options in ", noheader" ", notable" ", nofootnote" ", noheader notable nofootnote" {
    capture quietly creghdfe `options'
    local rc = _rc
    if `rc' == 0 & mreldif(e(b), replay_b) == 0 & "`e(cmd)'" == "creghdfe" test_pass "replay option`options'"
    else test_fail "replay option`options'" "rc=`rc'"
}
* a syntax error leaves the previous estimation results, as reghdfe
capture noisily {
    sysuse auto, clear
    foreach cmd in creghdfe cppmlhdfe civreghdfe {
        local m price weight
        if "`cmd'" == "civreghdfe" local m price (weight = length)
        foreach bad in "absorb(nosuchvar)" "absorb(rep78) badopt" {
            quietly regress price mpg
            capture `cmd' `m', `bad'
            assert _rc != 0
            assert "`e(cmd)'" == "regress"
        }
    }
}
if _rc test_fail "a syntax error leaves the previous estimation results, as reghdfe" "r(`=_rc')"
else test_pass "a syntax error leaves the previous estimation results, as reghdfe"

print_summary "creghdfe replay"
global CTOOLS_TEST_COMPLETE "checks"
