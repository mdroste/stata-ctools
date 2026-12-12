do "tests/stata/lib/validate_setup.do"
* j() values that are not in the data: reshape's r(2000), data unchanged
clear
input id j x
1 1 10
1 2 20
end
capture creshape wide x, i(id) j(j 3 4)
local rc = _rc
capture assert `rc'==2000 & _N==2 & x[1]==10 & x[2]==20
if _rc test_fail "j() values absent from the data: r(2000), data unchanged" "r(`rc')"
else test_pass "j() values absent from the data: r(2000), data unchanged"
print_summary "creshape j() values"
global CTOOLS_TEST_COMPLETE "checks"
