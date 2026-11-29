do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/creplace_compare.do"
local candidate : environment CTOOLS_CREPLACE_ADO
if `"`candidate'"' != "" adopath ++ `"`candidate'"'
quietly ctools, threads(4)
set seed 692143
quietly set obs 1000001
quietly gen double y = (runiform() - 0.5) * 1000
quietly gen double z = (runiform() - 0.5) * 100
quietly gen double x = 0
quietly gen byte flag = mod(_n, 3)
local row 0
foreach missing in . .a .b .c .d .e .f .g .h .i .j .k .l .m .n .o .p .q .r .s .t .u .v .w .x .y .z {
    local ++row
    quietly replace y = `missing' in `row'
    quietly replace z = `missing' in `row'
}
foreach expr in "0.1" ".1" "1." "0.10000000000000001" "1.0000000000000002" "1.9999999999999998" "9007199254740993" "1e-300" "1e300" "1e309" "1e-400" "01.250" ".1e+2" "y * 1.1 + .25" "x + y / 1.5" "y < 0.1" {
    _cr_compare "x = `expr'"
}
foreach f in abs sqrt floor ceil int sign {
    _cr_compare "x = `f'(y)"
    _cr_compare "x = `f'(y / 1.1) if flag"
}
foreach expr in "missing(y)" "missing(y, z, .a)" "min(y,z)" "max(y,z)" "min(y, z, .a, -1.25)" "max(y, z, .z, 1.25)" "min(.a,.z)" "max(.a,.z)" "cond(y, z, x)" "cond(y, z, x, 17)" "cond(flag, y, -y)" "cond(missing(y), 0, y)" "inrange(y, -1.1, 2.2)" "inrange(y, .a, .z)" "inrange(y, z, .)" "inrange(y, ., z)" "min(max(y, -1.5), 2.5)" "sqrt(abs(y))" "sqrt(abs(-y * 1.1 + 0.25))" {
    _cr_compare "x = `expr'"
}
_cr_compare "x = 0.1 if inrange(y, -1.25, .25)"
_cr_compare "x = y / 1.1 if !missing(y,z) in 1/l"
_cr_compare "x = cond(y, 1, 2, 3, 4)" "" "error"
_cr_compare "x = sqrt(y,z)" "" "error"
_cr_compare "x = abs()" "" "error"
_cr_compare "x = sqrt(y) + no_such_variable" "" "error"
_cr_compare "x = floor(y) + 1e+" "" "error"
_cr_compare "x = y + .123bogus" "" "error"
quietly gen str8 text = "before"
_cr_compare `"text = "after" if inrange(y, -1.25, 2.5)"'
_cr_compare "x = missing(text)"
quietly summarize y
tempname saved_mean
scalar `saved_mean' = r(mean)
quietly creplace x = y * 1.1 + 0.1
assert r(mean) == scalar(`saved_mean')
test_pass "decimal binding preserves r()"

* Values immediately around integer/float boundaries and unusual finite overflow.
quietly replace y = (runiform() - 0.5) * 10^(floor(runiform() * 600) - 300)
quietly replace y = -8e307 * 2 in 1
quietly replace y = 8e307 * 2 in 2
quietly replace y = 1.9999999999999998 in 3
quietly replace y = 2.0000000000000004 in 4
foreach f in abs sqrt floor ceil int sign {
    _cr_compare "x = `f'(y)"
}
foreach expr in "y * 1.1 + 0.1" "x + y / 1.5" "min(y,.a)" "max(y,.z)" "inrange(y,.,.)" {
    _cr_compare "x = `expr'"
}
foreach type in byte int long float {
    drop x
    quietly gen `type' x = 0
    foreach expr in "0.1" "0.1" "1.5" "100.0" "1e3" "1e40" ".a" {
        _cr_compare "x = `expr'"
        quietly recast `type' x, force
        _cr_compare "x = `expr', nopromote"
    }
}

* Prove new grammar and exact scalar binding execute inside C on a small tile
* boundary fixture. This also tests more than one tile and a partial last tile.
clear
quietly set obs 1027
quietly gen double y = (_n - 500) / 13
quietly gen double x = 0
quietly gen double reference = 0
tempname literal
scalar `literal' = 0.1
local __cr_scalars "`literal'"
local __cr_vars "x y"
local __cr_target "1"
local __cr_type "double"
local __cr_if ""
_ctools_load
local plugin `"`__ctools_plugin'"'
if `"`candidate'"' != "" local plugin "temp/creplace/probe.plugin"
program _cr_numeric_plugin, plugin using("`plugin'")
foreach expr in "sqrt(abs(y))" "floor(y)" "ceil(y)" "int(y)" "sign(y)" "missing(y)" "min(y, 1)" "max(y, 1)" "inrange(y, 0, 1)" "cond(y, 1, 2)" "y * `literal' + `literal'" {
    quietly replace reference = `expr'
    local __cr_expr "`expr'"
    local __cr_done 0
    plugin call _cr_numeric_plugin x y, "creplace"
    assert `__cr_done' == 1
    assert x == reference
    test_pass "C numeric path: `expr'"
}
* A filtered partial final tile and target references must see pre-write values.
local __cr_if "inrange(_n, 257, 1026) & !missing(y)"
local __cr_expr "x + y / `literal'"
quietly replace reference = x + y / `literal' if inrange(_n, 257, 1026) & !missing(y)
local __cr_done 0
plugin call _cr_numeric_plugin x y, "creplace"
assert `__cr_done' == 1
assert x == reference
test_pass "C filtered partial tile with self reference"
global CTOOLS_TEST_COMPLETE "asserts"
di "CREPLACE_NUMERIC_OK passed=$TESTS_PASSED"
di "CREPLACE_NUMERIC_OK"
exit
