do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"
do "tests/stata/lib/cgenerate_compare.do"
* Exact mode: generate's bits (fastmath.do covers the default, fast mode).
global CTOOLS_EXACT on
set seed 40417

* Arithmetic, comparisons, functions, if/in and storage types, in C on small
* data (route c) and through the size crossover on large data.
foreach n in 0 1 31 2000 200000 {
    clear
    if `n' quietly set obs `n'
    quietly gen double x = _n / 7 - 3
    quietly gen double y = _n - 20
    quietly gen float z = mod(_n, 3)
    quietly gen long group = ceil(_n / 10)
    quietly gen str20 s = "row" + string(_n)
    quietly gen strL large = "long string"
    if `n' > 30 {
        quietly replace y = . in 1
        quietly replace y = .a in 2
        quietly replace y = .z in 3
        quietly replace x = 0 in 4
        quietly replace x = -0 in 5
    }
    local route = cond(`n' & `n' < 100000, "c", "")
    foreach expr in "42" "x" "y" "z" "_n" "_N" "x + 2" "y * 3 + z / 2" "(y + z) * 2" "-y" "-x" "!y" "~y" "x / z" "y == .a" "y != .z" "y < ." "y <= 0 | z > 1 & x >= 2" "y + .z" "." ".a" ".z" "0" "-0" "-17" "1.25" "1e300" "x * 1000000000" "x^2" "x^3" "y^-2" "2^x" "x^.5" "-x^2" "2^-1^2" "abs(x)" "sqrt(abs(y))" "floor(x)" "ceil(x)" "int(x)" "round(x)" "round(x, .25)" "round(y, -3)" "mod(y, 7)" "mod(x, .3)" "sign(x)" "exp(x)" "ln(x)" "log(y)" "log10(y)" "logit(z / 3)" "invlogit(x)" "min(x, y)" "max(x, y, z)" "min(y, .)" "missing(y)" "missing(y, z, x)" "inrange(x, -1, 1)" "inrange(y, ., 5)" "inlist(z, 0, 2)" "cond(z, y, x)" "cond(y, 1, 2, 3)" "_pi" "x[_n-1]" "y[_n+1]" "x[1]" "x[_N]" "x[0]" "y[_n-2] + y[_n+2]" "sum(x)" "sum(y) / _n" {
        _cg_compare `"v = `expr'"' "" "" `route'
    }
    foreach type in byte int long float double {
        foreach expr in "y" "x * 40" "y * 1000" "y * 100000000" "1e40" ".a" "-128" "100.7" "-1.7" {
            _cg_compare `"`type' v = `expr'"' "" "" `route'
        }
    }
    foreach condition in "z" "!z" "y < ." "y == .a" "z >= 1 & y != ." "y < 0 | z == 2" "mod(_n, 7) == 0" "0" "." `"s == "row3""' {
        _cg_compare `"v = y + 1 if `condition'"' "" "" `route'
        _cg_compare `"double v = sum(x) if `condition'"' "" "" `route'
    }
    if `n' > 1 {
        _cg_compare "v = 7 in 1/2" "" "" `route'
        _cg_compare "v = y + 1 if z in 2/l" "" "" `route'
        _cg_compare "v = 8 in -2/l" "" "" `route'
        _cg_compare "v = x[_n-1] in 2/l" "" "" `route'
        _cg_compare "v = sum(y) in 3/l" "" "" `route'
        _cg_compare "v = 0 in 0" "" "error" `route'
        _cg_compare "v = 0 in 2/1" "" "error" `route'
    }
    * A variable the condition and the expression share is read once, also when
    * in starts inside a block of rows.
    if `n' > 1 {
        local half = ceil(`n' / 2)
        foreach expr in "y" "x * 2 + y" "y / x - z" "y[_n-1] + y" `"cond(y > 0, s, "none")"' {
            _cg_compare `"v = `expr' if y < 5"' "" "" `route'
            _cg_compare `"v = `expr' if y != .a & x > 0 in `half'/l"' "" "" `route'
        }
    }
    * Strings: literals, variables, concatenation and the string functions.
    foreach expr in `""abc""' `""""' `"s"' `"s + "!""' `"s + s"' `""a" + "b" + s"' `"substr(s, 2, 3)"' `"substr(s, -2, .)"' `"substr(s, 0, 2)"' `"substr(s, x, 2)"' `"substr(s, 2, y)"' `"upper(s)"' `"lower("ABC" + s)"' `"strupper(s)"' `"trim("  " + s + "  ")"' `"ltrim("  a ")"' `"rtrim("  a ")"' `"cond(z, s, "zero")"' `"cond(y, "a", "b", "missing")"' `"s[_n-1]"' `"s[_N]"' `""café 東京""' `"substr("東京", 2, 2)"' `"strupper("é" + s)"' {
        _cg_compare `"v = `expr'"' "" "" `route'
        _cg_compare `"v = `expr' if z == 1"' "" "" `route'
    }
    foreach expr in `"strlen(s)"' `"length(s + "é")"' `"strpos(s, "1")"' `"strpos(s, "")"' `"s == "row5""' `"s < "row5""' `"s >= s[_n-1]"' `"missing(s)"' `"missing(substr(s, 6, 1))"' `"inlist(s, "row1", "row2")"' `"strlen(s) + y"' {
        _cg_compare `"v = `expr'"' "" "" `route'
    }
    foreach type in str str1 str3 str20 str2045 {
        _cg_compare `"`type' v = s + "-" + s"' "" "" `route'
    }
    * Numeric results of strings fill in one pass: with a numeric storage
    * type, or found numeric by the plugin's parse; a string result under a
    * numeric type is generate's error.
    foreach type in byte int long float double {
        _cg_compare `"`type' v = s == "row5" | strlen(s) > 4"' "" "" `route'
    }
    _cg_compare `"v = strpos(s, "1") * y"' "" "" `route'
    _cg_compare `"double v = cond(z, strlen(s), -1) if s != "row7""' "" "" `route'
    _cg_compare "double v = s" "" "error" `route'
    _cg_compare `"long v = "a" + s"' "" "error" `route'
    * Errors, unchanged, with generate's messages and return codes.
    _cg_compare "x = 1" "" "error" `route'
    _cg_compare "1x = 1" "" "error" `route'
    _cg_compare "v = does_not_exist" "" "error" `route'
    _cg_compare "v = 1 if does_not_exist" "" "error" `route'
    _cg_compare `"v = "a" + 1"' "" "error" `route'
    _cg_compare `"str5 v = 1"' "" "error" `route'
    _cg_compare `"byte v = "a""' "" "error" `route'
    _cg_compare `"v = s + 1"' "" "error" `route'
    _cg_compare `"v = s > 1"' "" "error" `route'
    _cg_compare "v = (y +" "" "error" `route'
    _cg_compare "v = x[" "" "error" `route'
    _cg_compare "v == 1" "" "error" `route'
    _cg_compare "v =" "" "error" `route'
    _cg_compare "v" "" "error" `route'
    _cg_compare "_n = 1" "" "error" `route'
    _cg_compare "double = 1" "" "error" `route'
    _cg_compare "v = 1, invalidoption" "" "error" `route'
    _cg_compare "v = 1, before(nosuch)" "" "error" `route'
    _cg_compare "v = 1, before(x) after(y)" "" "error" `route'
    _cg_compare "v = sqrt(y, z)" "" "error" `route'
    _cg_compare "v = abs()" "" "error" `route'
    _cg_compare "v = cond(y, 1)" "" "error" `route'
    _cg_compare "v = substr(s, 1)" "" "error" `route'
    * Outside the C grammar: generate runs.
    scalar cg_s = 5
    foreach expr in "runiform()" "rnormal()" "normal(x)" "sin(x)" "string(y)" "real(s)" "sum(sum(x))" "L.x" "large" `"large + "!""' "group" "scalar(cg_s)" "cg_s" "r(N)" {
        _cg_compare `"v = `expr'"' "" "allowerror"
    }
    _cg_compare `"strL v = s"'
    _cg_compare `"v = s + "x" * 3"' "" "allowerror"
    * Labels, before() and after().
    _cg_compare "v:newlabel = z" "" "" `route'
    label define cg_lbl 0 "zero" 1 "one" 2 "a much longer label for two"
    _cg_compare "v:cg_lbl = z" "" "" `route'
    _cg_compare "byte v:cg_lbl = z + 1" "" "" `route'
    _cg_compare `"v:cg_lbl = "text""' "" "" `route'
    label drop cg_lbl
    _cg_compare "v = y, before(x)" "" "" `route'
    _cg_compare "v = y, after(x)" "" "" `route'
    _cg_compare "v = y, after(large)" "" "" `route'
    _cg_compare "v = y, before(gr)" "" "" `route'
    _cg_compare `"v = s + "!", after(z)"' "" "" `route'
    * if and in with before() and after() (the options are parsed after if
    * and in, which must survive it)
    _cg_compare "v = y if z, before(x)" "" "" `route'
    _cg_compare "double v = sum(x) if y < ., after(z)" "" "" `route'
    _cg_compare `"v = s + "!" if z == 1, after(z)"' "" "" `route'
    _cg_compare "v:newlabel = z if y < ., after(x)" "" "" `route'
    if `n' > 1 _cg_compare "v = y in 2/l, after(x)" "" "" `route'
    if `n' > 1 {
        * by-groups: _n, _N, subscripts and running sums within groups.
        sort group
        foreach expr in "_n" "_N" "_n == 1" "_n == _N" "x[_n-1]" "x[_n+1]" "x[1]" "x[_N]" "x[_N+1]" "x[_n-1] - x" "sum(x)" "sum(y) / _N" "y" "_n / _N" {
            _cg_compare `"v = `expr'"' "by group:" "" `route'
            _cg_compare `"double v = `expr' if z"' "by group:" "" `route'
        }
        _cg_compare "double v = y - y[_n-1] if y > -15" "by group:" "" `route'
        _cg_compare `"v = s[_n-1]"' "by group:" "" `route'
        _cg_compare `"v = _n in 1/5"' "by group:" "error" `route'
        _cg_compare `"v = _n"' "bysort group z:" "" `route'
        _cg_compare `"v = _N"' "bysort s:" "" `route'
        sort x
        _cg_compare `"v = _n"' "by group:" "error" `route'
        _cg_compare `"v = sum(y)"' "bysort group (x):" "" `route'
    }
}

* cgen, the short name, passes everything on (by:, version, options).
clear
quietly set obs 2000
quietly gen double x = _n / 3
quietly gen long g = ceil(_n / 7)
sort g
global CTOOLS_cgenerate_route c
capture noisily {
    cgen double a = x * 2 if g > 3, after(x)
    generate double b = x * 2 if g > 3
    assert a == b
    by g: cgen c = _n
    by g: generate d = _n
    assert c == d
    version 13: cgen e = x
    assert "$CTOOLS_cgenerate_used" == "generate"
}
local rc = _rc
global CTOOLS_cgenerate_route
if `rc' test_fail "cgen passes its arguments on" "r(`rc')"
else test_pass "cgen passes its arguments on"

* set type double, version control and abbreviation.
clear
quietly set obs 2000
quietly gen double x = _n / 3
quietly gen double xy_long_name = _n
set type double
_cg_compare "v = x * 2" "" "" c
set type float
_cg_compare "v = x * 2" "version 13:"
_cg_compare "v = xy_long" "" "allowerror"

* Saved data: c(changed) stays 0 after a refused or failed statement.
tempfile saved
quietly save "`saved'"
global CTOOLS_cgenerate_route c
capture cgenerate v = no_such_variable
local rc = _rc
global CTOOLS_cgenerate_route
capture noisily {
    assert `rc' == 111
    assert c(changed) == 0
    confirm new variable v
}
if _rc test_fail "failed statement leaves data and c(changed) unchanged" "r(`=_rc')"
else test_pass "failed statement leaves data and c(changed) unchanged"

* compat(generate) runs Stata's generate; options are checked.
_ct_output cgenerate v = x, compat(generate)
capture noisily {
    assert r(rc) == 0
    assert v == float(x)
}
if _rc test_fail "compat(generate)" "r(`=_rc')"
else test_pass "compat(generate)"
drop v
capture cgenerate v = x, compat(replace)
if _rc == 198 test_pass "compat() other than generate is an error"
else test_fail "compat() other than generate is an error" "r(`=_rc')"
capture cgenerate v = x, threads(-1)
if _rc == 198 test_pass "threads() out of range is an error"
else test_fail "threads() out of range is an error" "r(`=_rc')"
global CTOOLS_cgenerate_route c
capture noisily cgenerate v = x * 2, threads(2) verbose
local rc = _rc
global CTOOLS_cgenerate_route
capture noisily {
    assert `rc' == 0
    assert v == float(x * 2)
}
if _rc test_fail "threads() and verbose" "r(`=_rc')"
else test_pass "threads() and verbose"

global CTOOLS_EXACT
print_summary "cgenerate parity"
global CTOOLS_TEST_COMPLETE "checks"
