do tests/stata/lib/validate_setup.do
clear
input byte(g x)
1 10
1 20
2 30
2 40
end
sort g x
foreach f in median pctile iqr mad {
    capture noisily {
        egen double ref = `f'(x[_n-1]), by(g)
        cegen double actual = `f'(x[_n-1]), by(g) compat(egen)
        assert ref == actual
        drop ref actual
        by g: egen ref = `f'(sum(x) + _N) if x>10
        by g: cegen actual = `f'(sum(x) + _N) if x>10, compat(egen)
        assert ref == actual
        drop ref actual
    }
    if _rc test_fail "`f' expression before grouping" "r(`=_rc')"
    else test_pass "`f' expression before grouping"
}
print_summary "reference expressions"
global CTOOLS_TEST_COMPLETE "checks"
