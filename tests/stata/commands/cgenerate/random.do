do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"
do "tests/stata/lib/cgenerate_compare.do"
* Exact mode: generate's bits (fastmath.do covers the default, fast mode).
global CTOOLS_EXACT on
set seed 731205

* Random-number functions continue Stata's mt64 stream: every value bit for
* bit and the RNG state afterwards (_cg_compare starts both from one state),
* in C (route c). The draws follow Stata's order: observation by
* observation, operands left to right, a function's arguments last to
* first, only where the expression is evaluated (if and in), and for an if
* condition every observation of in.
foreach n in 1 5000 200000 {
    clear
    quietly set obs `n'
    quietly gen double x = (runiform() - .5) * 20
    quietly gen double y = runiform() * 3
    quietly gen byte k = mod(_n, 4)
    quietly gen long g = ceil(_n / 7)
    quietly gen str8 s = "abcdefgh"
    sort g, stable
    local route = cond(`n' < 100000, "c", "")
    foreach expr in "runiform()" "rnormal()" "rnormal(5)" "rnormal(1, 2)" "rnormal(x, y)" "runiform(-3, 7.5)" "runiform(x, x + y)" "runiformint(1, 6)" "runiformint(-5, 1000000)" "runiformint(0, 2^40)" "runiformint(x, x + 10 * y)" "rexponential(2)" "rexponential(y)" "rlogistic()" "rlogistic(3)" "rlogistic(x, y)" "2 * runiform() - 1" "runiform() - 2 * runiform() + rnormal()" "cond(k, rnormal(), runiform())" "cond(k, runiform(), runiform(), runiform())" "min(runiform(), 10 + runiform(), 20 + runiform())" "max(rnormal(), runiformint(1, 3))" "inrange(runiform(), runiform(), 1)" "round(runiform(), runiform())" "mod(10 * runiform(), runiform())" "inlist(runiformint(1, 3), runiformint(1, 3), runiformint(1, 3))" "runiform()^runiform()" "sum(rnormal())" "x[runiformint(1, _N)]" "exp(rnormal()) + ln(runiform())" "(runiform() < .5) | (runiform() < .5)" {
        _cg_compare `"double v = `expr'"' "" "" `route'
    }
    foreach type in byte int long float {
        foreach expr in "runiform()" "rnormal(0, 100)" "runiformint(-200, 200)" {
            _cg_compare `"`type' v = `expr'"' "" "" `route'
        }
    }
    * Draws only where the expression is evaluated; in the if condition at
    * every observation of in, before the expression.
    if `n' > 1 {
        _cg_compare "double v = rnormal() if k" "" "" `route'
        _cg_compare "double v = runiform() in 2/l" "" "" `route'
        _cg_compare "double v = rnormal(1, 2) if k == 2 in 3/l" "" "" `route'
        _cg_compare "double v = x if runiform() < .5" "" "" `route'
        _cg_compare "double v = x if rnormal() > 0 in 2/l" "" "" `route'
        _cg_compare "double v = sum(runiform()) if k" "" "" `route'
        * draws in both interleave: generate's
        _cg_compare "double v = runiform() if runiform() < .5" "" "" ""
        _cg_compare "double v = runiform()" "by g:" "" `route'
        _cg_compare "double v = rnormal() + x[_n - 1]" "by g:" "" `route'
        _cg_compare "double v = sum(runiform())" "by g:" "" `route'
    }
    * Strings drawing positions; draws inside string functions.
    _cg_compare `"v = substr(s, runiformint(1, 8), runiformint(1, 3))"' "" "" `route'
    _cg_compare `"v = cond(runiform() < .5, "heads", "tails")"' "" "" `route'
}

* Arguments: missing codes, zero, negative and tiny scales, huge values,
* equal and reversed bounds, nonintegral and out-of-range runiformint()
* bounds. Invalid arguments give missing without drawing, a scale below the
* smallest normal double the mean (rnormal, rlogistic), and an infinite
* result missing.
clear
quietly set obs 60
quietly gen double a = .
quietly gen double b = .
local values ". .a .z -1e300 -2 -1 -.5 -0 0 2.2250738585072014e-308 1e-310 .5 1 1.5 2 2.5 1e300 8.9e307"
local i 0
foreach va of local values {
    local ++i
    quietly replace a = `va' in `i'
}
quietly replace b = a[_N - _n + 1]
quietly replace a = 1 in 40
quietly replace b = 1 + 2^-52 in 40
quietly replace a = 1 in 41
quietly replace b = 1 + 2^-51 in 41
quietly replace a = 6.5 in 42
quietly replace b = 6.7 in 42
quietly replace a = -9007199254740992 in 43
quietly replace b = 9007199254740992 in 43
quietly replace a = 0 in 44
quietly replace b = 9007199254740994 in 44
quietly replace a = -0 in 45
quietly replace b = -0 in 45
quietly replace a = 1.5 in 46
quietly replace b = 6.4 in 46
foreach expr in "rnormal(a)" "rnormal(a, b)" "rnormal(b, a)" "runiform(a, b)" "runiform(b, a)" "runiformint(a, b)" "runiformint(b, a)" "rexponential(a)" "rlogistic(a)" "rlogistic(a, b)" "rlogistic(b, a)" "rnormal(a, b) + runiform(b, a)" {
    _cg_compare `"double v = `expr'"' "" "" c
}

* Fresh seeds start at word 312 (the next draw refills the state); long runs
* cross refills mid-statement.
foreach seed in 0 1 2147483647 {
    clear
    quietly set obs 3000
    set seed `seed'
    _cg_compare "double v = rnormal()" "" "" c
    _cg_compare "double v = runiformint(1, 1000) + runiform()" "" "" c
}

* Other generators and earlier user versions run generate.
clear
quietly set obs 5000
set rng kiss32
_cg_compare "double v = runiform()" "" "" ""
set rng mt64s
_cg_compare "double v = rnormal()" "" "" ""
set rng default
_cg_compare "double v = runiform()" "version 13:" "" ""
_cg_compare "double v = rnormal(1, 2)" "" "" c

* Statements that run generate leave the RNG state to it.
_cg_compare "double v = rbeta(2, 3)" "" "" ""
_cg_compare "double v = rnormal(runiform(), 1)" "" "" ""

global CTOOLS_EXACT
print_summary "cgenerate random"
global CTOOLS_TEST_COMPLETE "checks"
