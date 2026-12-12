/* cdestring reads an ignore() list longer than 255 bytes in full, and its
   verbose report counts nothing converted when nothing is selected. */
do "tests/stata/lib/validate_setup.do"
clear
set obs 3
gen str8 s = "$12"
local ignore ""
forvalues j=1/255 {
    local ignore "`ignore'a"
}
local ignore "`ignore'$"
cdestring s, gen(n) ignore("`ignore'")
capture assert n==12
if _rc test_fail "ASTRA-36 complete ignore list beyond 255 bytes" "r(`=_rc')"
else test_pass "ASTRA-36 complete ignore list beyond 255 bytes"
drop n
cdestring s if 0, gen(n) verbose
capture assert missing(n) & _cdestring_n_converted==0
if _rc test_fail "ASTRA-37 empty verbose conversion" "r(`=_rc')"
else test_pass "ASTRA-37 empty verbose conversion"
print_summary "cdestring ignore and verbose"
global CTOOLS_TEST_COMPLETE "checks"
