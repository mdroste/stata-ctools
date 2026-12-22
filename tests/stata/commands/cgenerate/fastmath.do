do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"
do "tests/stata/lib/cgenerate_compare.do"
set seed 440917
global CTOOLS_EXACT

* Fast mode, the default: ctools' kernels compute exp(), ln(), log10(),
* logit(), invlogit(), sin(), cos(), atan(), atan2(), sinh(), cosh(),
* ln1p(), ln1m() and expm1() within 1e-15 of generate's values (relative),
* with generate's missing values, zeros and their signs, types, formats,
* messages and RNG state. The data are numerics.do's: magnitudes from
* 1e-300 to 1e300, both signs, zeros of both signs, every missing code and
* the thresholds of exp() at +-709.
clear
quietly set obs 200000
quietly gen double x = (2 * (runiform() < .5) - 1) * 10^(runiform() * 40 - 20)
quietly replace x = (runiform() - .5) * 60 if mod(_n, 4) == 1
quietly replace x = round(x) if mod(_n, 16) == 3
quietly replace x = round(x * 2) / 2 if mod(_n, 16) == 7
quietly replace x = (2 * (runiform() < .5) - 1) * 10^(runiform() * 600 - 300) if mod(_n, 13) == 11
quietly replace x = (runiform() - .5) * 4e6 if mod(_n, 17) == 9
quietly replace x = -0 if mod(_n, 89) == 0
quietly replace x = 0 if mod(_n, 97) == 0
quietly replace x = -709 - (runiform() - .5) * 2.01 if mod(_n, 101) == 5
quietly replace x = 709 + (runiform() - .5) * .01 if mod(_n, 101) == 6
quietly replace x = 8e307 * 2 if mod(_n, 1009) == 7
quietly replace x = -8e307 * 2 if mod(_n, 1009) == 8
quietly gen double y = (runiform() - .5) * 20
quietly replace y = round(y) if mod(_n, 3) == 0
quietly replace y = 0 if mod(_n, 103) == 0
quietly replace y = -0 if mod(_n, 107) == 0
quietly gen double p = runiform()
quietly replace p = 0 if mod(_n, 113) == 0
quietly replace p = 1 if mod(_n, 127) == 0
_cg_missing_rows x y p
foreach f in "exp(x)" "exp(y * 71)" "ln(x)" "log(abs(x))" "log10(abs(x))" "logit(p)" "invlogit(x)" ///
    "invlogit(y * 71)" "sin(x)" "cos(x)" "atan(x)" "atan2(x, y)" "atan2(y, x)" "atan2(x, -0)" ///
    "sinh(x)" "cosh(x)" "sinh(y * 71)" "cosh(y * 71)" "ln1p(x)" "ln1m(x)" "log1p(p - 1)" ///
    "log1m(p)" "expm1(x)" "expm1(y * 71)" {
    _cg_close "double v = `f'" c
}
* The default float storage rounds the same values (the result of a last-bit
* difference can round to the neighboring float).
foreach f in "exp(y)" "sin(x)" "ln(p)" {
    _cg_close "v = `f'" c 1.2e-7
}

* At the thresholds: exp() at -709 and 709 (subnormal results take the C
* library), sin() and cos() beyond 1.5e6 (the C library) and 1e18
* (missing), sinh(), cosh() and expm1() beyond 708 (the C library), the
* domains of ln(), ln1p(), ln1m() and logit(), both signs of zero.
clear
quietly set obs 60
quietly gen double x = .
local i 0
foreach v in 1e18 -1e18 2e18 1.5e6 -1.5e6 1500000.5 -1500000.5 -709 709 709.78 710 -708 -708.5 ///
    -709.5 708 708.5 -1 1 -.9999999999999999 .9999999999999999 0 -0 1e-310 -1e-310 4.9e-324 ///
    3.141592653589793 1.5707963267948966 . .a .z {
    local ++i
    quietly replace x = `v' in `i'
}
quietly replace x = 1e18 * (1 + 2^-52) in 41
quietly replace x = -709 - 2^-43 in 42
quietly replace x = 709 + 2^-43 in 43
quietly replace x = -1 + 2^-53 in 44
quietly replace x = 1 - 2^-53 in 45
quietly replace x = 2^-1022 in 46
quietly replace x = 8e307 * 2 in 47
quietly gen double y = -x
foreach f in "exp(x)" "ln(x)" "log10(x)" "logit(x)" "invlogit(x)" "sin(x)" "cos(x)" "atan(x)" ///
    "atan2(x, y)" "atan2(y, x)" "atan2(x, x)" "sinh(x)" "cosh(x)" "ln1p(x)" "ln1m(x)" "expm1(x)" {
    _cg_close "double v = `f'" c
}

* Everything else is generate's, bit for bit, in fast mode too: powers
* (exp(y ln x) in Stata would magnify a last-bit difference of ln),
* invcloglog() (1 - exp(-exp(x)) cancels), and random draws, whose
* arguments and if condition stay exact, so the same rows draw the same
* values and the RNG state ends the same.
clear
quietly set obs 30000
quietly gen double x = rnormal() * 3
quietly gen double y = runiform() * 4 - 2
quietly gen double p = runiform()
quietly gen byte k = mod(_n, 4)
foreach f in "x^y" "abs(x)^y" "p^.5" "x^2" "x^-3" "2^y" "invcloglog(x)" "x + y * p" "round(x, .1)" ///
    "mod(x, 3)" "sqrt(p)" "rnormal(exp(y), 1)" "runiformint(1, exp(p) * 3)" "rexponential(ln(p + 1))" ///
    "runiform() if sin(x) > 0" "rnormal(atan(x), exp(y)) if exp(p) > 1.5" "cond(k, rnormal(), runiform())" {
    _cg_compare "double v = `f'" "" "" c
}
* A fast function of a draw: draws and state the same, values within 1e-15.
_cg_close "double v = exp(rnormal())" c
_cg_close "double v = ln(runiform()) * sin(x)" c

* exact and ctools, exact(on): generate's bits for the same functions.
local fns "exp(x) ln(p) log10(p) logit(p) invlogit(x) sin(x) cos(x) atan(x) atan2(x,y) sinh(y) cosh(y) ln1p(p) ln1m(p) expm1(y)"
global CTOOLS_cgenerate_route c
foreach f of local fns {
    quietly generate double g = `f'
    quietly cgenerate double c = `f', exact
    quietly count if c != g | (c == 0 & atan2(c, -1) != atan2(g, -1))
    if r(N) test_fail "cgenerate double c = `f', exact" "`r(N)' values differ"
    else test_pass "cgenerate double c = `f', exact"
    drop c
    quietly ctools, exact(on)
    quietly cgenerate double c = `f'
    quietly ctools, exact(off)
    quietly count if c != g | (c == 0 & atan2(c, -1) != atan2(g, -1))
    if r(N) test_fail "ctools, exact(on): cgenerate double c = `f'" "`r(N)' values differ"
    else test_pass "ctools, exact(on): cgenerate double c = `f'"
    drop c g
}
global CTOOLS_cgenerate_route
if "$CTOOLS_EXACT" != "" test_fail "ctools, exact(off) clears CTOOLS_EXACT" "$CTOOLS_EXACT"
else test_pass "ctools, exact(off) clears CTOOLS_EXACT"

* A setting other than on or off is an error before anything is written.
global CTOOLS_EXACT yes
capture cgenerate double c = exp(x)
local rc = _rc
capture confirm variable c
if `rc' == 198 & _rc test_pass "global CTOOLS_EXACT yes: error 198"
else test_fail "global CTOOLS_EXACT yes: error 198" "rc `rc'"
global CTOOLS_EXACT
capture ctools, exact(maybe)
if _rc == 198 test_pass "ctools, exact(maybe): error 198"
else test_fail "ctools, exact(maybe): error 198" "rc `=_rc'"

print_summary "cgenerate fastmath"
global CTOOLS_TEST_COMPLETE "checks"
