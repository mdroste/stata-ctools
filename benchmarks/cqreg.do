* Run in a fresh Stata session for each build. Optional arguments are
* the package directory and the number of repetitions.
* The first fit warms up the plugin and shows the solver phase times.
clear all
set more off
args package reps
if `"`package'"' == "" local package "build"
if "`reps'" == "" local reps 5
adopath ++ `"`package'"'
which cqreg
set seed 12941

foreach n in 20000 50000 100000 200000 500000 1000000 {
    clear
    quietly set obs `n'
    quietly forvalues j = 1/12 {
        generate double x`j' = rnormal()
    }
    quietly generate double y = 2 + x1 - 3*x2 + x3 + rnormal()*(1 + .2*abs(x2))
    quietly generate long group = ceil(_n/20)
    quietly generate double w = .4 + runiform()

    local cases median wide
    if inlist(`n', 100000, 200000) local cases `cases' single kernel
    if inlist(`n', 200000, 500000) local cases `cases' tail
    foreach case of local cases {
        local spec y x1 x2 x3,
        if "`case'" == "wide"   local spec y x1-x12,
        if "`case'" == "single" local spec y x1 x2 x3, threads(1)
        if "`case'" == "kernel" local spec y x1 x2 x3, denmethod(kernel)
        if "`case'" == "tail"   local spec y x1 x2 x3 [pw=w], q(.9) vce(cluster group)
        cqreg `spec' verbose
        matrix b = e(b)
        matrix V = e(V)
        scalar loss = e(sum_adev)
        forvalues rep = 1/`reps' {
            timer clear 84
            timer on 84
            quietly cqreg `spec'
            timer off 84
            quietly timer list 84
            display "TIME `case' `n' " r(t84)
            assert e(convcode) == 0 & e(N) == `n' & e(sum_adev) == loss
            assert mreldif(e(b), b) == 0 & mreldif(e(V), V) == 0
        }
    }
}
exit, clear
