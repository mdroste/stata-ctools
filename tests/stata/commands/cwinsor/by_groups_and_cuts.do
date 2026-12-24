do "tests/stata/lib/validate_setup.do"
* Weighted cuts within groups, a cut at the 33.3rd percentile against _pctile,
* and a large constant within one group
clear
input byte g int x
1 1
1 2
1 10
1 20
2 3
2 4
2 30
2 41
end
gen w=1
capture noisily {
    cwinsor x [aw=w], cuts(25 75) by(g)
    assert x[1] == 1.5 & x[4] == 15 & x[5] == 3.5 & x[8] == 35.5
}
if _rc test_fail "[aw=w], cuts(25 75) by(g): values" "r(`=_rc')"
else test_pass "[aw=w], cuts(25 75) by(g): values"
clear
set obs 3000
gen double x=_n
_pctile x, p(33.3)
scalar wanted=r(r1)
capture noisily {
    cwinsor x, cuts(33.3 100)
    assert x[1] == wanted
}
if _rc test_fail "cuts(33.3 100) matches _pctile, p(33.3)" "r(`=_rc')"
else test_pass "cuts(33.3 100) matches _pctile, p(33.3)"
clear
set obs 4
gen byte g=1
gen double x=123456791
capture noisily {
    cwinsor x, by(g) gen(out)
    assert out == x
}
if _rc test_fail "by(g) gen() keeps a constant 123456791" "r(`=_rc')"
else test_pass "by(g) gen() keeps a constant 123456791"
* cuts(0 100) cuts nothing: the extremes are neither trimmed nor changed. (With
* one side at 0 or 100, winsor2 rounds that cutoff too; see rounding.do.)
capture noisily {
    forvalues seed = 1/20 {
        clear
        set seed `seed'
        quietly set obs 157
        gen double x = rt(5) * .001
        foreach trim in "" "trim" {
            capture drop out
            quietly cwinsor x, cuts(0 100) `trim' gen(out)
            assert out == x
        }
    }
}
if _rc test_fail "cuts(0 100) keeps the extremes" "r(`=_rc')"
else test_pass "cuts(0 100) keeps the extremes"
print_summary "cwinsor by groups and cuts"
global CTOOLS_TEST_COMPLETE "checks"
