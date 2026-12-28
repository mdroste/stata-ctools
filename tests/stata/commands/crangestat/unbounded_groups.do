do "tests/stata/lib/validate_setup.do"

* Few large groups and many small groups take different scheduling paths.
* Retain first and last in key order, even when the input is interleaved.
foreach size in 128 4096 {
    capture noisily {
        clear
        quietly set obs 24576
        gen long id = _n
        gen int g = ceil(id / `size')
        gen double key = mod(id - 1, `size') + 1
        replace key = .z if g == 1 | (g == 2 & key > 1) | mod(id, 131) == 0
        gen double x = cond(mod(id, 13), mod(id, 17), .a)
        gen byte marked = mod(id, 11) != 0
        gen byte valid = marked & !missing(key)
        gen double masked_key = key if marked
        bysort g: egen double md = median(cond(valid, x, .))
        by g: egen double lo = min(cond(valid, key, .))
        by g: egen double hi = max(cond(valid, key, .))
        foreach order in sorted interleaved {
            if "`order'" == "sorted" sort g masked_key id
            else sort key g id
            crangestat (median) m=x (first) f=key (last) l=key if marked, ///
                interval(key . .) by(g) threads(4)
            assert m == md & f == lo & l == hi if valid
            assert m == . & f == . & l == . if !valid
            drop m f l
        }
    }
    if _rc test_fail "unbounded groups of `size'" "r(`=_rc')"
    else test_pass "unbounded groups of `size'"
}
print_summary "crangestat unbounded groups"
global CTOOLS_TEST_COMPLETE "checks"
