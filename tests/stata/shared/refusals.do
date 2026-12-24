/* Requests that a command cannot honor are refused with a message, not run
   with the option ignored or stopped with a bare return code. */
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/message_helpers.do"

sysuse auto, clear
foreach t in -1 257 {
    noisily _ct_says "threads() must be between 0 and 256" 198 : cqreg price mpg, threads(`t')
    noisily _ct_says "threads() must be between 0 and 256" 198 : civreghdfe price (mpg = weight), threads(`t')
    noisily _ct_says "threads() must be between 0 and 256" 198 : cbinscatter price mpg, threads(`t') nograph
    noisily _ct_says "threads() must be between 0 and 256" 198 : cdecode foreign, generate(origin) threads(`t')
}

* cregress, absorb(): areg's refusals
noisily _ct_says "eform() not allowed" 198 : cregress price mpg, absorb(rep78) eform(b)
noisily _ct_says "plus not allowed" 198 : cregress price mpg, absorb(rep78) plus
noisily _ct_says "compat(regress) allows one variable" 198 : cregress price mpg, absorb(rep78 turn) compat(regress)
capture cregress price mpg, absorb(rep78) compat(regress)
if !_rc & "`e(cmd)'" == "areg" test_pass "cregress, absorb(one variable) compat(regress) runs areg"
else test_fail "cregress, absorb(one variable) compat(regress) runs areg" "rc `=_rc', e(cmd) `e(cmd)'"

* a failed cqreg leaves no estimates, also where it cannot clear them early
foreach call in "cqreg price mpg weight [pw=weight*2], maxiter(1)" "by foreign: cqreg price mpg weight, maxiter(1)" {
    quietly regress price mpg
    capture `call'
    if _rc & "`e(cmd)'" == "" test_pass "no estimates after a failure: `call'"
    else test_fail "no estimates after a failure: `call'" "rc `=_rc', e(cmd) `e(cmd)'"
}

* replaying a first stage that was not stored: ivreg2's message, no summary
quietly civreghdfe price (mpg = weight)
noisily _ct_says "macro e(first) is missing" 0 : civreghdfe, first
noisily _ct_says "macro e(first) is missing" 0 : civreghdfe, ffirst

* a by-group with one observation has no fit line
generate byte one = _n == 1
noisily _ct_says "insufficient observations" 2001 : cbinscatter price mpg, by(one) method(classic) nograph

* names and formats of files
tempfile stub
mata: st_local("folder", pathrmsuffix(st_local("stub")) + "_xpt")
mkdir "`folder'"
keep foreign
quietly cexport sasxport5 using "`folder'/one.xpt"
noisily _ct_says "formats.xpf already exists" 602 : cexport sasxport5 using "`folder'/two.xpt"
generate double when = clock("23dec2026 10:00", "DMYhm")
format when %tc
noisily _ct_says "%tc is not a valid dBase date format" 120 : cexport dbase when using "`folder'/when.dbf"

clear
set obs 3
generate id = _n
generate double lat = _n
generate double lon = _n
tempfile places
quietly save "`places'"
rename id nid
noisily _ct_says "nid already defined" 110 : cgeonear nid lat lon using "`places'", neighbors(id lat lon) genstub(nid)

quietly mi set wide
noisily _ct_says "mi reshape" 119 : creshape wide lat, i(nid) j(lon)

print_summary "refusals"
global CTOOLS_TEST_COMPLETE "checks"
