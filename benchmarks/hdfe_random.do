* Independent random fixed effects. Run in a fresh Stata session per build.
* Pass a build directory and 25000000 rows to exercise the six-column split.
* Use sorted as the third argument to group the same draw by g1.
* Example: do benchmarks/hdfe_random.do build 1000000 shuffled cppmlhdfe
args package n order command
if `"`package'"' == "" local package "build"
if "`n'" == "" local n 1000000
if "`command'" == "" local command creghdfe
assert inlist("`command'", "creghdfe", "civreghdfe", "cppmlhdfe")
clear all
set more off
adopath ++ `"`package'"'
which `command'
set seed 252512
set sortseed 251212
set obs `n'
forvalues j = 1/5 {
    generate x`j' = rnormal()
}
generate g1 = ceil(runiform() * max(120000, floor(`n'/10)))
generate g2 = ceil(runiform() * 100000)
generate g3 = ceil(runiform() * 1000)
generate y = x1 + x2 + x3 + x4 + x5 + sin(g1) + cos(g2) + sin(g3) + rnormal()
generate g4 = ceil(runiform() * 100)
generate g5 = ceil(runiform() * 20)
local model y x*
if "`command'" == "civreghdfe" {
    generate z = x4 + rnormal()
    local model y x1 x2 x3 (x4 = z)
}
if "`command'" == "cppmlhdfe" {
    generate yp = rpoisson(exp(1 + .1*(x1+x2+x3+x4+x5+sin(g1)+cos(g2)+sin(g3))))
    local model yp x1 x2
}
if "`order'" == "sorted" sort g1, stable

* Warm up once and rotate the order of the three specifications.
quietly `command' `model', absorb(g1 g2 g3)
forvalues rep = 0/2 {
    forvalues j = 0/2 {
        local g = 3 + mod(`rep' + `j', 3)
        local effects g1 g2 g3
        if `g' >= 4 local effects `effects' g4
        if `g' == 5 local effects `effects' g5
        `command' `model', absorb(`effects') verbose
    }
}
exit, clear
