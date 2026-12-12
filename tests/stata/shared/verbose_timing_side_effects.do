/* Verbose timing reports use their own clock: Stata's timers, here timer 99,
   and the caller's r() are left as they were. */
do "tests/stata/lib/validate_setup.do"
set obs 200
gen double x = mod(_n, 17)
gen double y = _n
gen int g = mod(_n, 4)
timer clear 99
timer on 99
quietly summarize y
local mean = r(mean)
quietly _ctools_clock now
capture assert r(mean) == `mean' & `now' > 0
if _rc test_fail "_ctools_clock keeps r() and returns the time" "r(`=_rc')"
else test_pass "_ctools_clock keeps r() and returns the time"
csort x, verbose
creghdfe y x, absorb(g) verbose
timer off 99
quietly timer list 99
capture assert r(nt99) == 1 & r(t99) > 0
if _rc test_fail "verbose csort and creghdfe leave a running timer alone" "r(`=_rc')"
else test_pass "verbose csort and creghdfe leave a running timer alone"
tempname prior
scalar `prior' = r(t99)
csort y, verbose
quietly timer list 99
capture assert r(nt99) == 1 & r(t99) == `prior'
if _rc test_fail "verbose csort leaves a stopped timer alone" "r(`=_rc')"
else test_pass "verbose csort leaves a stopped timer alone"
print_summary "verbose timing side effects"
global CTOOLS_TEST_COMPLETE "checks"
