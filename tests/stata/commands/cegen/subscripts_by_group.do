/* cegen with an observation subscript in the expression evaluates it within
   each by() group. */
do "tests/stata/lib/validate_setup.do"
* AGG-07: expressions with observation subscripts evaluate within group.
clear
input byte(g x)
1 10
1 20
2 30
2 40
end
cegen double result=median(x[_n-1]), by(g)
capture noisily {
    assert result==10 if g==1
    assert result==30 if g==2
}
if _rc test_fail "AGG-07 subscripts evaluate within group" "r(`=_rc')"
else test_pass "AGG-07 subscripts evaluate within group"
print_summary "cegen subscripts by group"
global CTOOLS_TEST_COMPLETE "checks"
