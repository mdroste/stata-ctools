* Exact differential tests: each statement starts with identical data and RNG.
gettoken __case 0 : 0
if "`__case'" == "" local __case "creplace"
if "`__case'" == "creplace" {
do "validation/support/validate_setup.do"
set seed 58291

do "validation/support/creplace_compare.do"

foreach n in 0 1 31 100000 500000 1000000 {
    clear
    if `n' quietly set obs `n'
    quietly gen double x = _n / 7
    quietly gen double y = _n - 20
    quietly gen double z = mod(_n, 3)
    quietly gen long group = ceil(_n / 10)
    quietly gen str20 s = "before"
    quietly gen strL large = "long string"
    if `n' > 30 {
        quietly replace y = . in 1
        quietly replace y = .a in 2
        quietly replace y = .z in 3
    }
    foreach expr in "42" "x" "y" "_n" "_N" "x + 2" "y * 3 + z / 2" "(y + z) * 2" "-y" "!y" "~y" "x / z" "y == .a" "y != .z" "y < ." "y <= 0 | z > 1 & x >= 2" "y ~= ." "y + .z" "." ".a" ".z" "0" "-17" "1.25" "1e300" "x * 1000000000" "sqrt(abs(y))" "cond(z, y, x)" "sum(y)" "runiform()" {
        _cr_compare `"x = `expr'"'
    }
    foreach condition in "z" "!z" "y < ." "y == .a" "z >= 1 & y != ." "y < 0 | z == 2" "mod(_n, 7) == 0" "s == char(98)" "0" "." {
        _cr_compare `"x = y + 1 if `condition'"'
    }
    _cr_compare `"s = "after""'
    _cr_compare `"s = "" if z == 1"'
    _cr_compare `"s = "café 東京" if y < ."'
    _cr_compare `"s = "a longer string that requires widening""'
    _cr_compare `"s = s + "!""'
    _cr_compare `"s = string(y) if z"'
    _cr_compare `"large = large + "!""'
    _cr_compare `"large = "" if z"'
    _cr_compare `"x = "bad""' "" "error"
    _cr_compare `"s = 1"' "" "error"
    _cr_compare "x = does_not_exist" "" "error"
    _cr_compare "x = 1, invalidoption" "" "error"
    _cr_compare "x == 1" "" "error"
    _cr_compare "x = (y +" "" "error"
    _cr_compare `""x" = 1"' "" "error"
    _cr_compare "x = x + 1 if x < 123"
    if `n' >= 1000000 {
        _cr_compare "x = y if z in f/l"
        _cr_compare "x = y + 1 in -1000000/l"
    }
    if `n' > 1 {
        _cr_compare "x = 7 in 1/2"
        _cr_compare "x = y + 1 if z in 2/l"
        _cr_compare "x = 8 in -2/l"
        _cr_compare "x = x[_n-1] + 1 in 2/l"
        _cr_compare "x = x[_n+1] in 1/2"
        _cr_compare `"s = "last" in -1"'
        _cr_compare "x = 0 in 0" "" "error"
        _cr_compare "x = 0 in 2/1" "" "error"
        sort group
        _cr_compare "x = _n + _N" "by group:"
        _cr_compare "x = x[_n-1] if _n > 1" "by group:"
        sort x
        _cr_compare "x = 1"
    }
}

* All storage types, automatic widening and nopromote.
foreach type in byte int long float double {
    clear
    quietly set obs 500001
    quietly gen `type' x = 0
    quietly gen double y = _n / 11
    foreach expr in "100" "101" "32740" "32741" "2147483620" "2147483621" "16777217" "-128" "0.1" "1e40" "1e300" "." ".a" ".z" "y" {
        _cr_compare "x = `expr'"
        quietly recast `type' x, force
        _cr_compare "x = `expr', nopromote"
        quietly recast `type' x, force
    }
}

* Exact arithmetic over extreme magnitudes and every extended missing code.
clear
quietly set obs 1000000
quietly gen double y = (runiform() - 0.5) * 10^(floor(runiform() * 600) - 300)
quietly gen double z = (runiform() - 0.5) * 10^(floor(runiform() * 600) - 300)
quietly gen double x = 0
foreach expr in "y + z" "y - z" "y * z" "y / z" "y / 0" "-y" "y * 0" "(y + z) - y" "y / 3" "y + z - y" "y * z / 3" "0 == 2 < 3" "y == z < 0" "y > z != 1" "y >= z <= 0" "16 / 4 / 2" "--y" {
    _cr_compare "x = `expr'"
}
foreach missing in . .a .b .c .d .e .f .g .h .i .j .k .l .m .n .o .p .q .r .s .t .u .v .w .x .y .z {
    _cr_compare "x = `missing'"
    _cr_compare "x = x + 0"
}

* str1/str2045/strL, binary strL, quotes, max width and Unicode byte widths.
foreach type in str1 str8 str2045 strL {
    clear
    quietly set obs 100001
    quietly gen `type' s = "a"
    quietly gen double x = _n
    _cr_compare `"s = "b" if x > 10"'
    _cr_compare `"s = """'
    _cr_compare `"s = "東京""'
    _cr_compare `"s = char(0) + "binary""'
    _cr_compare `"s = "a" * 2045"'
    _cr_compare `"s = "b" * 3000"'
}

* Cross-row, time-series, caller version, abbreviations, scalar and r() inputs.
clear
quietly set obs 1000001
quietly gen long time = _n
quietly gen double x = _n
quietly gen double source = _n / 3
tsset time
_cr_compare "x = L.x"
_cr_compare "x = F.source"
_cr_compare "x = sour"
scalar cr_scalar = 17
_cr_compare "x = cr_scalar"
_cr_compare "x = 1.25" "version 12:"
_cr_compare "x = .z if source >= 10"
quietly summarize source
local mean = r(mean)
creplace x = r(mean)
assert x == `mean'
assert r(mean) == `mean'
test_pass "r() expression and preservation"

* Dataset and estimation metadata are not collateral writes.
quietly replace x = source * 2 + mod(time, 7)
label variable x "Keep this label"
char x[custom] "keep this characteristic"
quietly regress x source if time > 100
local estimation_n = e(N)
quietly gen byte sample = e(sample)
creplace x = x + 2 if time > 200
assert e(N) == `estimation_n'
assert e(sample) == sample
assert "`: variable label x'" == "Keep this label"
assert "`: char x[custom]'" == "keep this characteristic"
test_pass "estimation sample, labels and characteristics retained"
drop sample
tempfile unchanged
quietly save "`unchanged'"
creplace x = x
assert c(changed) == 0
creplace x = 1 if 0
assert c(changed) == 0
test_pass "no-op does not mark data changed"

* Prove that the plugin recognizes and executes the acceleration path.
local __cr_vars "time x source"
local __cr_target "2"
local __cr_type "double"
local __cr_expr "source * 2 + 1"
local __cr_if "source < ."
local __cr_done 0
_ctools_load
program _cr_plugin, plugin using("`__ctools_plugin'")
plugin call _cr_plugin time x source, "creplace"
assert `__cr_done' == 1
assert x == source * 2 + 1
test_pass "streaming path executed"
local __cr_expr "x[_n-1]"
local __cr_done 0
plugin call _cr_plugin time x source, "creplace"
assert `__cr_done' == 0
assert x == source * 2 + 1
test_pass "unsupported grammar rejected before writes"

* Exhaustive operator-pair precedence. Direct calls deliberately exercise C
* on a small fixture instead of taking the public small-dataset fallback.
clear
quietly set obs 1001
quietly gen double y = (_n - 500) / 3
quietly gen double z = mod(_n, 7) - 3
quietly replace y = .a in 1
quietly replace z = .z in 2
quietly gen double x = 0
quietly gen double reference = 0
local __cr_vars "x y z"
local __cr_target "1"
local __cr_type "double"
local __cr_if ""
foreach op1 in + - * / == != ~= > < >= <= & | {
    foreach op2 in + - * / == != ~= > < >= <= & | {
        local __cr_expr "y `op1' z `op2' 3"
        quietly replace reference = `__cr_expr'
        local __cr_done 0
        plugin call _cr_plugin x y z, "creplace"
        assert `__cr_done' == 1
        assert x == reference
        test_pass "operator pair `op1' `op2'"
    }
}

global CTOOLS_CASE_COMPLETE "creplace"
di "CREPLACE_PARITY_OK passed=$TESTS_PASSED"
di "CREPLACE_PARITY_OK"
exit
}

if "`__case'" == "creplace_numeric" {
do "validation/support/validate_setup.do"
do "validation/support/creplace_compare.do"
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
global CTOOLS_CASE_COMPLETE "creplace_numeric"
di "CREPLACE_NUMERIC_OK passed=$TESTS_PASSED"
di "CREPLACE_NUMERIC_OK"
exit
}

if "`__case'" == "creplace_float" {
do "validation/support/validate_setup.do"
do "validation/support/creplace_compare.do"
local candidate : environment CTOOLS_CREPLACE_ADO
if `"`candidate'"' != "" adopath ++ `"`candidate'"'
quietly ctools, threads(4)
set seed 782901
foreach n in 499999 500001 1000001 {
    foreach source_type in float double {
        clear
        quietly set obs `n'
        quietly gen `source_type' y = (runiform() - .5) * 1000
        quietly gen float x = y
        quietly gen byte flag = mod(_n, 3)
        local row 0
        foreach missing in . .a .b .c .d .e .f .g .h .i .j .k .l .m .n .o .p .q .r .s .t .u .v .w .x .y .z {
            local ++row
            quietly replace y = `missing' in `row'
        }
        foreach expr in "y" "x * 1.1 + .25" "x + y / 1.5" "y * 2 + 1" "y / 3" "sqrt(abs(y))" "abs(y)" "floor(y)" "ceil(y)" "int(y)" "sign(y)" "missing(y)" "min(y,100)" "max(y,-100)" "cond(flag,y,-y)" "inrange(y,-10,10)" "y < ." {
            quietly replace x = y
            _cr_compare "x = `expr'"
        }
        _cr_compare "x = y / 1.1 if flag"
        _cr_compare "x = y / 1.1 if inrange(y,-100.25,100.25) in 2/l"
        _cr_compare "x = 0.1"
        _cr_compare "x = 0.1"
        _cr_compare "x = y + 1e40"
        _cr_compare "x = y - 1e40, nopromote"
    }
}
* Values near float rounding, range and underflow boundaries; raw double
* arithmetic also produces finite values outside the documented double range.
clear
quietly set obs 500001
quietly gen double y = (runiform() - .5) * 10^(floor(runiform() * 640) - 320)
quietly gen float x = 0
quietly gen double expected = 0
local row 0
foreach expr in "c(maxfloat)" "-c(maxfloat)" "c(maxfloat)*(1+2^-25)" "-c(maxfloat)*(1+2^-25)" "2^127" "-2^127" "2^-149" "2^-150" "-2^-150" "1+2^-24" "1+3*2^-24" "8e307*2" "-8e307*2" {
    local ++row
    quietly replace y = `expr' in `row'
}
foreach expr in "y" "y * 1.1 + .1" "x + y / 1.5" "abs(y)" "sqrt(abs(y))" "floor(y)" "cond(y,y,-y)" {
    foreach option in "" ", nopromote" {
        * Compare in memory: cf reports a mismatch for some noncanonical float
        * encodings even when comparing native output with its own saved file.
        quietly replace x = 0
        _cr_output replace x = `expr' `option'
        local native_output `"`r(text)'"'
        assert r(rc) == 0
        quietly replace expected = x
        quietly replace x = 0
        _cr_output creplace x = `expr' `option'
        assert r(rc) == 0
        assert `"`native_output'"' == `"`r(text)'"'
        assert x == expected
        assert "`: type x'" == "float"
        test_pass "float extremes: `expr' `option'"
    }
}
clear
quietly set obs 500001
quietly gen float x = 0
tempfile unchanged
quietly save "`unchanged'"
creplace x = 1e-40
assert x == 0
assert c(changed) == 0
test_pass "float underflow no-op retains changed flag"
creplace x = .1
quietly save "`unchanged'", replace
creplace x = .1
assert c(changed) == 0
test_pass "float rounding no-op retains changed flag"
global CTOOLS_CASE_COMPLETE "creplace_float"
di "CREPLACE_FLOAT_OK passed=$TESTS_PASSED"
exit
}

di as error "Unknown creplace case: `__case'"
exit 198
