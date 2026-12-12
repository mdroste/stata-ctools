/* cfuzzyjoin link brings the using data's value labels over unchanged
   (embedded $ and newline, an empty label); match refuses a 3,200-byte strL
   key and leaves the data alone. */
do "tests/stata/lib/validate_setup.do"
tempfile usingdata
set obs 2
gen uid=_n
gen str20 name="john smith"
gen byte q=1
mata: st_vlmodify("qlabel",1,"income in "+char(36)+"USD"+char(10)+"line two")
label define qlabel 0 "", add
label values q qlabel
quietly save `usingdata'
clear
set obs 1
gen mid=_n
gen str20 name="john smith"
quietly cfuzzyjoin link name using `usingdata', idmaster(mid) idusing(uid) gen(score)
capture noisily {
    mata: assert(st_vlmap("qlabel",1)=="income in "+char(36)+"USD"+char(10)+"line two")
    mata: st_vlload("qlabel",v=.,t=""); assert(rows(v)==2 & v[1]==0 & t[1]=="")
}
if _rc test_fail "link keeps the using value labels" "r(`=_rc')"
else test_pass "link keeps the using value labels"
clear
set obs 1
gen uid=_n
gen strL name="a"*3200
quietly save `usingdata', replace
rename uid mid
capture noisily cfuzzyjoin match mid name using `usingdata', idu(uid) txtu(name)
local rc=_rc
capture assert strlen(name)==3200 & _N==1
if `rc' & !_rc test_pass "match refuses a long strL key without changing the data"
else test_fail "match refuses a long strL key without changing the data" "rc=`rc'"
print_summary "cfuzzyjoin using labels and long keys"
global CTOOLS_TEST_COMPLETE "checks"
