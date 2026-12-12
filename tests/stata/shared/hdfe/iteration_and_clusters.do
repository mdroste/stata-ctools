* Missing iteration limits and cluster counts on the effective sample.
do tests/stata/lib/validate_setup.do
set seed 18060
set obs 400
gen long g=mod(_n,21)
gen h=mod(_n,13)
gen double z=rnormal()
gen double w=rnormal()
gen double x=z+w+rnormal()
gen double y=1+x+rnormal()
gen p=rpoisson(exp(.2*x))
gen byte a=mod(_n,2)
gen byte one=_n==1
foreach cmd in "creghdfe y x" "civreghdfe y (x=z w)" "cppmlhdfe p x" {
    local estimator : word 1 of `cmd'
    local opts "iterate"
    if "`estimator'"=="civreghdfe" local opts iterate maxiter
    if "`estimator'"=="cppmlhdfe" local opts iterate maxiterations irlsmaxiter
    quietly `cmd', absorb(g h)
    matrix ref=e(b)
    foreach opt in `opts' {
        quietly `cmd', absorb(g h) `opt'(.)
        assert mreldif(e(b),ref)<1e-7
        foreach invalid in 0 -1 1.5 2147483647 .a {
            capture `cmd', absorb(g h) `opt'(`invalid')
            assert _rc==198
        }
    }
    if "`estimator'"=="cppmlhdfe" {
        quietly `cmd', absorb(g h, maxiterations(.)) maxiterations(.)
        assert mreldif(e(b),ref)<1e-7
    }
    test_pass "`estimator' accepts dot limits and rejects invalid bounds"

    local expected=cond("`estimator'"=="creghdfe",498,459)
    foreach cl in one "a one" {
        capture `cmd' if _n>1, absorb(g) cluster(`cl')
        assert _rc==`expected'
    }
    quietly `cmd' if _n>1, absorb(g) cluster(a)
    assert e(N_clust)==2
    test_pass "`estimator' counts retained clusters in every dimension"
}
print_summary "HDFE limits and clusters"
global CTOOLS_TEST_COMPLETE "checks"
