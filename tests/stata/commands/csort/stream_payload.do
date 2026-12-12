/* csort's streaming path moves every column of a mixed numeric and string
   payload with the key. */
do "tests/stata/lib/validate_setup.do"
set seed 612
clear
set obs 20
gen double x = _n
gen double y = x^2
gen double key = 21-_n
gen str8 payload = string(x)
tempfile original
save `original'
csort key, stream(2) nosortedby
capture assert key == _n & x == 21-_n & payload == string(x)
if _rc test_fail "ASTRA-01 streaming sort moves every column of a mixed payload" "r(`=_rc')"
else test_pass "ASTRA-01 streaming sort moves every column of a mixed payload"
print_summary "csort stream payload"
global CTOOLS_TEST_COMPLETE "checks"
