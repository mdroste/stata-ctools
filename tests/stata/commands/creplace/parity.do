do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"
do "tests/stata/lib/creplace_compare.do"
set seed 58291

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

* Text typed with an escaped macro, "\$x" or "\`x'", reaches Stata as typed: it
* is not expanded a second time, in C or in replace. Nor does a literal end
* early at an apostrophe or a left quote.
foreach n in 200 500000 {
    clear
    quietly set obs `n'
    quietly gen float y = _n
    quietly gen byte g = mod(_n, 2)
    quietly gen str8 s = cond(mod(_n, 3) == 0, char(36) + "x", cond(mod(_n, 5) == 0, char(96) + "x'", ///
        cond(mod(_n, 7) == 0, "'t", "z" + char(96))))
    global x "z"
    local x "z"
    foreach c in replace creplace {
        local p = cond("`c'" == "replace", "want", "got")
        forvalues i = 1/6 {
            quietly gen str12 `p'`i' = "before"
        }
        forvalues i = 7/10 {
            quietly gen float `p'`i' = 0
        }
        quietly gen byte `p'11 = 0
        capture noisily {
            `c' `p'1 = "\$x\$ and \$US"
            `c' `p'2 = "\`x'" if y > 7
            `c' `p'3 = "'t is"
            `c' `p'4 = "z\`"
            `c' `p'5 = `"a "\$x" b"' if s == `"\$x"'
            quietly by g (y), sort: `c' `p'6 = s[_n-1] + "\$x" if s != "\`x'"
            sort y
            `c' `p'7 = y if s == "\$x"
            `c' `p'8 = y if s == "\`x'" in 7/99
            `c' `p'9 = y if s == "'t" | s == "z\`"
            `c' `p'10 = strpos("\$x", s) + strlen("\`x'")
            `c' `p'11 = s == "'t" | s == "\$x"
            if "`c'" == "creplace" {
                forvalues i = 1/11 {
                    assert got`i' == want`i'
                    assert "`: type got`i''" == "`: type want`i''"
                }
            }
        }
        local rc = _rc
        if "`c'" == "replace" {
            quietly count if want1 == char(36) + "x" + char(36) + " and " + char(36) + "US"
            local rc = `rc' | r(N) != `n'
        }
        if `rc' test_fail "n=`n' `c': escaped macros" "r(`rc')"
        else test_pass "n=`n' `c': escaped macros"
        * outside a literal the macro is an error, as in replace
        capture `c' `p'7 = \$x if y > 5
        local rc_`c' = _rc
    }
    if `rc_replace' & `rc_replace' == `rc_creplace' test_pass "n=`n': macro outside a literal"
    else test_fail "n=`n': macro outside a literal" "r(`rc_creplace'), not r(`rc_replace')"
    macro drop x
    local x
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
foreach code in "" `c(alpha)' {
    _cr_compare "x = .`code'"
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
capture noisily {
    assert x == `mean'
    assert r(mean) == `mean'
}
if _rc test_fail "r() expression and preservation" "r(`=_rc')"
else test_pass "r() expression and preservation"

* Dataset and estimation metadata are not collateral writes.
quietly replace x = source * 2 + mod(time, 7)
label variable x "Keep this label"
char x[custom] "keep this characteristic"
quietly regress x source if time > 100
local estimation_n = e(N)
quietly gen byte sample = e(sample)
creplace x = x + 2 if time > 200
capture noisily {
    assert e(N) == `estimation_n'
    assert e(sample) == sample
    assert "`: variable label x'" == "Keep this label"
    assert "`: char x[custom]'" == "keep this characteristic"
}
if _rc test_fail "estimation sample, labels and characteristics retained" "r(`=_rc')"
else test_pass "estimation sample, labels and characteristics retained"
drop sample
tempfile unchanged
quietly save "`unchanged'"
creplace x = x
capture assert c(changed) == 0
local rc = _rc
creplace x = 1 if 0
capture assert c(changed) == 0
if `rc' | _rc test_fail "no-op does not mark data changed" "data marked changed"
else test_pass "no-op does not mark data changed"

* Prove that the plugin recognizes and executes the acceleration path.
_ctools_load
program _cr_plugin, plugin using("`__ctools_plugin'")
capture noisily {
    _cr_direct _cr_plugin time x source, target(2) expr(source * 2 + 1) where(source < .)
    assert x == source * 2 + 1
}
if _rc test_fail "streaming path executed" "r(`=_rc')"
else test_pass "streaming path executed"
capture noisily {
    _cr_direct _cr_plugin time x source, target(2) expr(x[_n-1]) where(source < .) done(0)
    assert x == source * 2 + 1
}
if _rc test_fail "unsupported grammar rejected before writes" "r(`=_rc')"
else test_pass "unsupported grammar rejected before writes"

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
foreach op1 in + - * / == != ~= > < >= <= & | {
    foreach op2 in + - * / == != ~= > < >= <= & | {
        quietly replace reference = y `op1' z `op2' 3
        capture noisily {
            _cr_direct _cr_plugin x y z, target(1) expr(y `op1' z `op2' 3)
            assert x == reference
        }
        if _rc test_fail "operator pair `op1' `op2'" "r(`=_rc')"
        else test_pass "operator pair `op1' `op2'"
    }
}

* Aliases are read-only even when SPI writes report success. Exercise both
* sides of the float/integer/string and double acceleration thresholds.
if c(stata_version) >= 18 {
    foreach n in 499999 500000 999999 1000000 {
        clear
        capture frame drop _cr_alias_source
        quietly set obs `n'
        generate long id = _n
        frame copy default _cr_alias_source
        frame _cr_alias_source {
            generate double ax = 10
            generate float af = 10
            generate byte ai = 10
            generate str8 astr = "before"
        }
        quietly frlink 1:1 id, frame(_cr_alias_source)
        fralias add ax af ai astr, from(_cr_alias_source)
        capture noisily {
            foreach call in "ax=20" "af=20" "ai=20" "ax=ax+1 if id>1" "af=20 in 1/l, nopromote" {
                capture replace `call'
                local native_rc = _rc
                capture creplace `call'
                assert _rc == `native_rc' & `native_rc' == 109
            }
            capture replace astr = "after"
            local native_rc = _rc
            capture creplace astr = "after"
            assert _rc == `native_rc' & `native_rc' == 109
            assert ax==10 & af==10 & ai==10 & astr=="before"
            frame _cr_alias_source: assert ax==10 & af==10 & ai==10 & astr=="before"
            generate double writable = 0
            creplace writable = ax + af
            assert writable == 20
        }
        if _rc test_fail "frame alias targets refused; alias inputs supported at N=`n'" "r(`=_rc')"
        else test_pass "frame alias targets refused; alias inputs supported at N=`n'"
    }
    clear
    frame drop _cr_alias_source
}

* Accelerated writes mark the data changed, as replace does (float/str at 500k, double at 1M).
forvalues k = 1/4 {
    local n = cond(`k' == 4, 1000000, 600000)
    if `k' == 1 local spec "y = y * 3"
    if `k' == 2 local spec "y = 5 if y == 1"
    if `k' == 3 local spec `"s = "bcd""'
    if `k' == 4 local spec "d = d + 1"
    local kind : word `k' of float float_if str double
    clear
    quietly set obs `n'
    quietly gen y = 1
    quietly gen str3 s = "abc"
    quietly gen double d = _n
    tempfile _cr_saved
    quietly save `"`_cr_saved'"'
    assert c(changed) == 0
    capture noisily {
        creplace `spec'
        assert c(changed) == 1
        capture use `"`_cr_saved'"'
        assert _rc == 4
    }
    if _rc test_fail "c(changed) set after accelerated creplace (`kind')" "r(`=_rc')"
    else test_pass "c(changed) set after accelerated creplace (`kind')"
    quietly use `"`_cr_saved'"', clear
    capture noisily {
        creplace y = y if y == 1
        assert c(changed) == 0
    }
    if _rc test_fail "c(changed) unset when accelerated creplace changes nothing (`kind')" "r(`=_rc')"
    else test_pass "c(changed) unset when accelerated creplace changes nothing (`kind')"
}
clear
* A ~= after a != groups differently from the other chains
clear
quietly set obs 60000
quietly gen double x = mod(_n, 3)
quietly gen byte v = 9
foreach expr in "x!=1~=5" "x~=1!=5" "x!=1!=5" "x~=1~=5" {
    _cr_compare "v = `expr'"
}
_cr_compare "v = abs (x)" "" "error"
clear


print_summary "creplace parity"
global CTOOLS_TEST_COMPLETE "checks"
