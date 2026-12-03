* sort preserves every caller r() result, including its error paths.
do tests/stata/lib/validate_setup.do
program _sort_returns, rclass
    return scalar sentinel = 17
    return local text "kept"
    tempname m
    matrix `m' = (1,2\3,4)
    return matrix matrix = `m'
end
foreach mode in "" "stable" "in 2/4" "verbose" "strL" {
    clear
    set obs 5
    gen x = 6 - _n
    if "`mode'" == "strL" gen strL s = "text"
    local opt `mode'
    local in
    if "`mode'" == "in 2/4" {
        local opt
        local in in 2/4
    }
    if "`mode'" == "strL" local opt
    _sort_returns
    csort x `in', compat(sort) `opt'
    assert r(sentinel) == 17 & "`r(text)'" == "kept"
    assert r(matrix)[2,2] == 4
    * Already-sorted exit must preserve them too.
    csort x, compat(sort)
    assert r(sentinel) == 17 & "`r(text)'" == "kept"
}
_sort_returns
capture csort x, compat(sort) algorithm(invalid)
assert _rc == 198
assert r(sentinel) == 17 & "`r(text)'" == "kept"
csort x
assert r(N) == _N
test_pass "sort return preservation and default diagnostics"
* csort at c(maxvar) with e(sample) set
capture noisily {
    clear
    set seed 20261202
    set obs 100
    generate double x = runiform()
    generate double y = x + rnormal()
    quietly regress y x
    generate byte es0 = e(sample)
    * fill every slot but the one e(sample) occupies
    local free = c(maxvar) - c(k) - 1
    forvalues k = 1/`free' {
        quietly generate byte f`k' = 0
    }
    csort x
    assert "`: sortedby'" == "x"
    assert e(sample) == es0
    clear
}
if _rc test_fail "csort at c(maxvar) with e(sample) set" "r(`=_rc')"
else test_pass "csort at c(maxvar) with e(sample) set"

print_summary "csort reference mode"
global CTOOLS_TEST_COMPLETE "checks"
