* cwinsor gstats label spacing and generated targets
do "tests/stata/lib/validate_setup.do"

capture noisily {
    foreach cut in "5 90" ".5 99.5" "0 90" "25 75" {
        foreach tr in "" "trim" {
            clear
            set obs 120
            gen int x = _n
            gen double y = _n + mod(_n,3)/7
            replace y=.a in 14
            gen byte g=mod(_n,2)
            format y %11.3f
            label variable x "A price"
            label variable y "Other"
            gstats winsor x y if x>10 in 1/110, by(g) `tr' cuts(`cut') label gen(ax ay)
            cwinsor x y if x>10 in 1/110, by(g) `tr' cuts(`cut') label gen(bx by2) compat(gstats)
            foreach item in "ax bx" "ay by2" {
                gettoken a b : item
                local b = strtrim("`b'")
                assert `a' == `b'
                assert "`: type `a''" == "`: type `b''"
                assert "`: format `a''" == "`: format `b''"
                assert "`: variable label `a''" == "`: variable label `b''"
            }
        }
    }
}
if _rc test_fail "generated labels and metadata agree at grouped rank boundaries with qualifiers" "r(`=_rc')"
else test_pass "generated labels and metadata agree at grouped rank boundaries with qualifiers"

capture noisily {
    clear
    set obs 60
    gen double x = (_n-12.1)*1.3
    replace x=.a in 14
    gen byte g = mod(_n,2)
    gen int a = -1
    gen int b = -1
    gen double w = 1 + mod(_n,3)
    format x %11.3f
    gstats winsor x if _n>5 [aw=w], by(g) cuts(5 90) label gen(a) replace
    cwinsor x if _n>5 [aw=w], by(g) cuts(5 90) label gen(b) replace compat(gstats)
    assert "`: type a'"=="`: type b'" & a==b
    assert "`: variable label a'"=="`: variable label b'"
    assert "`: format a'"=="`: format b'"
    gstats winsor x if _n>5, by(g) cuts(5 90) label gen(c)
    cwinsor x if _n>5, by(g) cuts(5 90) label gen(d) compat(gstats)
    assert c==d & c[14]==.a & d[14]==.a
}
if _rc test_fail "existing integer targets and new double outputs use gstats storage rules" "r(`=_rc')"
else test_pass "existing integer targets and new double outputs use gstats storage rules"

* An upper cut below 1 gets gstats' leading 0, as the lower cut does
capture noisily {
    sysuse auto, clear
    gstats winsor price, cuts(0.1 0.9) label gen(a)
    cwinsor price, cuts(0.1 0.9) label gen(b) compat(gstats)
    assert "`: variable label a'" == "`: variable label b'"
}
if _rc test_fail "SMP-04 upper cut below 1 labelled as gstats" "r(`=_rc')"
else test_pass "SMP-04 upper cut below 1 labelled as gstats"

print_summary "cwinsor gstats label spacing and generated targets"
global CTOOLS_TEST_COMPLETE "checks"
