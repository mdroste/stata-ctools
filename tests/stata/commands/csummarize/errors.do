do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csummarize_compare.do"
set seed 95102

* Statements that summarize refuses are refused with its message and code.
sysuse auto, clear
foreach line in "price in 0/5" "price in 1/100" "price in 5/2" "nosuch" "price if nosuch" ///
    "price, foo" "price, detail meanonly" "price, sep(a)" "price, sep()" "price, sep(1.5)" ///
    "price [xx=mpg]" "price [fw=make]" "price if make" "price, me" "price, vsq" ///
    "price [aw=nosuch]" "price if" "price [pw=mpg]" "price [iw=mpg], detail" "i.make" ///
    "i.gear_ratio" "L.mpg" "price - mpg" "price [fw=gear_ratio]" "price [aw=mpg-20]" ///
    "price [fw=mpg-20.5]" "make [aw=mpg-20]" "x" "price if (mpg > 20" {
    _csu_same "refused: `line'" text : `line'
}
* a weight outside the sample is not looked at
_csu_same "negative weights outside if" text : price [aw=mpg-20] if mpg > 20
_csu_same "fractional weights outside if" text : price [fw=cond(foreign, 1, .5)] if foreign
set varabbrev off
_csu_same "varabbrev off" text : pri mp
_csu_same "varabbrev off, in the condition" text : price if mp > 20
set varabbrev on
_csu_same "varabbrev on, in the condition" text : price if mp > 20

foreach t in -1 257 {
    capture csummarize price, threads(`t')
    if _rc == 198 test_pass "threads(`t') is r(198)"
    else test_fail "threads(`t') is r(198)" "r(`=_rc')"
}

print_summary "csummarize errors"
global CTOOLS_TEST_COMPLETE "checks"
