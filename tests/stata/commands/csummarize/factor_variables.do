do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csummarize_compare.do"
set seed 719004

* Factor variables and time-series operators: the rows, their names, value
* labels, base and empty levels are summarize's.
sysuse auto, clear
quietly gen t = _n
quietly tsset t
quietly gen byte q = mod(_n, 3)
label define q 0 "zero" 1 "a very long value label here" 2 "two"
label values q q
quietly gen averyveryverylongvariablename = q
local n 0
foreach line in "i.rep78 price" "i.rep78##c.mpg i.foreign" "i.rep78#i.foreign" ///
    "i.rep78#i.foreign, noemptycells vsquish" "i.rep78#i.foreign, baselevels" ///
    "i.rep78#i.foreign [aw=mpg], allbaselevels" "i.rep78#i.foreign [fw=mpg]" ///
    "ibn.foreign, nofvlabel" "i.foreign, detail" "i.foreign [aw=mpg], detail" ///
    "c.mpg#c.mpg" "i.rep78 price mpg weight length turn trunk headroom, sep(3)" ///
    "i(1 2 9).rep78 c.mpg##c.weight" "2.rep78 mpg" "2.rep78 3.rep78" "i2.rep78" ///
    "ib3.rep78" "ib3.rep78, baselevels" ///
    "ib3.rep78 if inlist(rep78, 1, 3, 4)" "ib3.rep78 if mpg[_n-1] > 20, baselevels" "ib3.rep78#ib1.foreign, baselevels sep(2)" ///
    "ib3.rep78, detail" "o.rep78" "o.rep78 mpg [aw=turn]" "i.rep78#c.mpg#c.weight" ///
    "i.rep78 if rep78 == 9" "i.rep78 if rep78 == 1" "i.rep78 if foreign in 40/70" ///
    "L.mpg D.price price F2.mpg" "L(0/2).mpg" "L(0/2).mpg price, detail" ///
    "i.foreign#L.mpg" "L.i.rep78" "cL.mpg#i.foreign" "c.gear_ratio#c.headroom" ///
    "c.gear_ratio#c.headroom#i.foreign, detail" "i.q" "i.q, fvwrap(2)" ///
    "i.q, fvwrap(2) fvwrapon(width)" "i.q#i.foreign" ///
    "i.averyveryverylongvariablename#i.foreign" ///
    "i.foreign#c.price i.foreign price, format" "i.rep78, meanonly" {
    local ++n
    _csu_same "`line'" text : `line'
}
foreach line in "i.rep78 mpg" "i.rep78 mpg if mpg > 20 [aw=weight]" "i.rep78, detail" {
    _csu_same "by foreign: `line'" text by(foreign) : `line'
}

* The estimates in memory, their sample and fvbase survive the display.
quietly regress price i.rep78 if mpg < 30
tempvar sample
quietly gen byte `sample' = e(sample)
tempname b
matrix `b' = e(b)
quietly log using "`c(tmpdir)'/csu_fv.log", text replace name(_csu)
noisily csummarize i.rep78#i.foreign
quietly log close _csu
capture erase "`c(tmpdir)'/csu_fv.log"
capture noisily {
    assert "`e(cmd)'" == "regress" & "`c(fvbase)'" == "on"
    assert `sample' == e(sample)
    assert mreldif(`b', e(b)) == 0
}
if _rc test_fail "estimates and fvbase survive factor variables" "r(`=_rc')"
else test_pass "estimates and fvbase survive factor variables"
set fvbase off
quietly csummarize i.rep78
if "`c(fvbase)'" == "off" test_pass "set fvbase off is kept"
else test_fail "set fvbase off is kept" "fvbase is `c(fvbase)'"
set fvbase on

print_summary "csummarize factor variables"
global CTOOLS_TEST_COMPLETE "checks"
