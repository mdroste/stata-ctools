do "tests/stata/lib/validate_setup.do"
tempfile master
set obs 4
gen double x = _n
label variable x "x"
clonevar x_w = x
sort x_w
quietly save `master'
foreach option in "suffix(_w)" "generate(x_w)" "generate(x)" {
    foreach kind in "" "trim" {
        quietly use `master', clear
        local target = cond("`option'" == "generate(x)", "x", "x_w")
        sort `target'
        capture noisily {
            cwinsor x, `option' replace `kind' cuts(25 75)
            assert c(changed) & "`: sortedby'" == ""
            capture use `master'
            assert _rc == 4
            if "`kind'" == "" assert `target' == min(max(_n, 1.5), 3.5)
            else {
                assert `target' == cond(inlist(_n, 1, 4), ., _n)
                csort `target'
                by `target': gen size = _N
                assert size == cond(missing(`target'), 2, 1)
            }
        }
        if _rc test_fail "overwriting identical copy `option' `kind'" "r(`=_rc')"
        else test_pass "overwriting identical copy `option' `kind'"
    }
}
foreach storage in byte int long {
    clear
    set obs 4
    gen `storage' x = _n
    gen double y = x
    capture noisily {
        cwinsor x y, generate(x new) replace cuts(25 75)
        assert "`: type x'" == cond("`storage'" == "long", "double", "float")
        assert x == min(max(_n, 1.5), 3.5) & new == x & y == _n
    }
    if _rc test_fail "explicit self-target promotes `storage'" "r(`=_rc')"
    else test_pass "explicit self-target promotes `storage'"
}
if c(stata_version) >= 18 {
    clear
    set obs 4
    gen id = _n
    gen double x = id
    tempname linked
    frame copy `c(frame)' `linked'
    frame `linked': gen double z = 5 - id
    frlink 1:1 id, frame(`linked')
    fralias add z, from(`linked')
    capture noisily {
        capture cwinsor x z, generate(new z) replace cuts(25 75)
        assert _rc == 109
        confirm new variable new
        capture cwinsor x, generate(z) replace cuts(25 75)
        assert _rc == 109 & z == 5 - id & x == id
        sort z x
        cwinsor x, replace cuts(25 75)
        assert "`: sortedby'" == "" & x == min(max(id, 1.5), 3.5) & z == 5 - id
    }
    if _rc test_fail "alias target or sort marker" "r(`=_rc')"
    else test_pass "alias target or sort marker"
    clear
    frame drop `linked'
}

print_summary "cwinsor overwrite"
global CTOOLS_TEST_COMPLETE "checks"
