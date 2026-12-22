do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"
do "tests/stata/lib/cgenerate_compare.do"
* Exact mode: generate's bits (fastmath.do covers the default, fast mode).
global CTOOLS_EXACT on
set seed 902117

* Every function against generate over wide ranges, bit for bit: magnitudes
* from 1e-300 to 1e300, both signs, zeros of both signs, integers and
* halves, every missing code, and values at the thresholds where Stata's
* definitions change (exp() at +-709, integer powers up to 64).
clear
quietly set obs 200000
quietly gen double x = (2 * (runiform() < .5) - 1) * 10^(runiform() * 40 - 20)
quietly replace x = (runiform() - .5) * 60 if mod(_n, 4) == 1
quietly replace x = round(x) if mod(_n, 16) == 3
quietly replace x = round(x * 2) / 2 if mod(_n, 16) == 7
quietly replace x = (2 * (runiform() < .5) - 1) * 10^(runiform() * 600 - 300) if mod(_n, 13) == 11
quietly replace x = -0 if mod(_n, 89) == 0
quietly replace x = 0 if mod(_n, 97) == 0
quietly replace x = -709 - (runiform() - .5) * .01 if mod(_n, 101) == 5
quietly replace x = 709 + (runiform() - .5) * .01 if mod(_n, 101) == 6
quietly replace x = 8e307 * 2 if mod(_n, 1009) == 7
quietly replace x = -8e307 * 2 if mod(_n, 1009) == 8
quietly gen double y = (runiform() - .5) * 20
quietly replace y = round(y) if mod(_n, 3) == 0
quietly replace y = round(y * 2) / 2 if mod(_n, 5) == 1
quietly replace y = floor(runiform() * 141) - 70 if mod(_n, 11) == 4
quietly replace y = 0 if mod(_n, 103) == 0
quietly replace y = -0 if mod(_n, 107) == 0
quietly gen double p = runiform()
quietly replace p = 0 if mod(_n, 113) == 0
quietly replace p = 1 if mod(_n, 127) == 0
quietly gen double b = cond(mod(_n, 3) == 0, 10, cond(mod(_n, 3) == 1, 2, x))
_cg_missing_rows x y p
local fns "x+y x-y x*y x/y -x x^y b^y x^2 x^3 x^-2 x^64 x^65 x^-64 x^-65 abs(x) sqrt(x) floor(x) ceil(x) int(x) round(x) round(x,y) round(x,.01) mod(x,y) mod(x,3) mod(x,.1) sign(x) exp(x) ln(x) log10(x) logit(p) invlogit(x) min(x,y) max(x,y) min(y,x,-y) max(y,x,-y) missing(x,y) inrange(x,y,-y) cond(x,y,-y) cond(x,y,-y,0) x==y x<y x>=y x!=y x&y x|y !x sum(x) sum(y)/_n x[_n-1]*y"
foreach f of local fns {
    _cg_compare "double v = `f'" "" "" c
}
foreach type in byte int long float {
    foreach f in x y*1e3 y*1e9 round(x) round(y*1e3,1) exp(x) -x {
        _cg_compare "`type' v = `f'" "" "" c
    }
}

* The trigonometric and hyperbolic functions, ln1p(), ln1m(), expm1() and
* invcloglog(): the C library's values inside Stata's domains (|x| <= 1e18
* for sin() and cos(), x >= -709 for sinh() and cosh(), x > -1 for ln1p(),
* x < 1 for ln1m(), x <= 709 for invcloglog()) and missing for results that
* overflow, at the thresholds and both signs of zero.
foreach f in "sin(x)" "cos(x)" "atan(x)" "atan2(x, y)" "atan2(y, x)" "atan2(x, -0)" "sinh(x)" "cosh(x)" "sinh(y * 40)" "cosh(y * 71)" "ln1p(x)" "ln1m(x)" "log1p(p - 1)" "log1m(p)" "expm1(x)" "expm1(y * 71)" "invcloglog(x)" "invcloglog(y)" {
    _cg_compare "double v = `f'" "" "" c
}
preserve
clear
quietly set obs 40
quietly gen double x = .
local i 0
foreach v in 1e18 -1e18 2e18 -709 709 709.78 709.79 710 -1 1 -.9999999999999999 .9999999999999999 0 -0 1e-310 -1e-310 . .a {
    local ++i
    quietly replace x = `v' in `i'
}
quietly replace x = 1e18 * (1 + 2^-52) in 25
quietly replace x = -709 - 2^-43 in 26
quietly replace x = 709 + 2^-43 in 27
quietly replace x = -1 + 2^-53 in 28
quietly replace x = 1 - 2^-53 in 29
quietly gen double y = -x
foreach f in "sin(x)" "cos(x)" "atan(x)" "atan2(x, y)" "atan2(y, x)" "sinh(x)" "cosh(x)" "ln1p(x)" "ln1m(x)" "expm1(x)" "invcloglog(x)" {
    _cg_compare "double v = `f'" "" "" c
}
restore

* Decimal literals keep Stata's own conversion.
foreach lit in 0.1 .1 1. 0.10000000000000001 1.0000000000000002 1.9999999999999998 9007199254740993 1e-300 1e300 1e309 1e-400 01.250 .1e+2 {
    _cg_compare "double v = x * `lit'" "" "" c
}

* Operator precedence: every pair of binary operators, and unary minus and
* not around powers.
clear
quietly set obs 1001
quietly gen double y = (_n - 500) / 3
quietly gen double z = mod(_n, 7) - 3
quietly replace y = .a in 1
quietly replace z = .z in 2
foreach op1 in + - * / ^ == != ~= > < >= <= & | {
    foreach op2 in + - * / ^ == != ~= > < >= <= & | {
        _cg_compare "double v = y `op1' z `op2' 3" "" "" c
    }
}
foreach expr in "-y^2" "-2^2" "2^-1^2" "-2^-2" "!y^2" "-!y" "2^-y" "y^-z" "!y==z" "-y*z" "y^z^2" {
    _cg_compare "double v = `expr'" "" "" c
}

* Nested and repeated subexpressions.
clear
quietly set obs 5000
quietly gen double a = rnormal()
quietly gen double c = runiform()
quietly gen byte k = mod(_n, 5)
foreach expr in "cond(k==0, a, cond(k==1, c, cond(k==2, a*c, cond(k==3, -a, .))))" "max(min(a, .5), -.5) + abs(a - c)^2" "round(exp(a) * 100, 1) / 100" "a + a + a * a - a / a" "inlist(k, 1, 3) * a + inrange(c, .2, .8) * c" "ln(c) + log10(c) - sqrt(c)" "mod(_n, 7) + int(a * 10) / 10" "missing(a, c) | k == 4" "a[_n - k] + c[_N - _n + 1]" "sum(a * (k == 2))" {
    _cg_compare "double v = `expr'" "" "" c
    _cg_compare "v = `expr' if k" "" "" c
}

global CTOOLS_EXACT
print_summary "cgenerate numerics"
global CTOOLS_TEST_COMPLETE "checks"
