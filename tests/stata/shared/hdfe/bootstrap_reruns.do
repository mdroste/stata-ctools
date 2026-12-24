/* Repeating a bootstrap: fevce()'s automatic outputs (__fese1__ and the
   others) are replaced like savefe's __hdfe1__, named ones must be new; and a
   level() that conflicts with vce(bootstrap, level()) is refused even when it
   equals c(level), which _get_diopts leaves out. */
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/message_helpers.do"

foreach cmd in creghdfe cppmlhdfe {
    sysuse auto, clear
    local fit `cmd' price mpg, absorb(foreign, savefe) fevce(bootstrap, reps(10) seed(1) ci nreps
    capture `fit')
    local first = _rc
    capture drop __hdfe*
    capture confirm variable __fese1__ __fenrep1__ __felb1__ __feub1__
    local made = !_rc
    capture generate double old = __fese1__
    capture `fit')
    local second = _rc
    capture assert reldif(old, __fese1__) < 1e-12
    if !`first' & `made' & !`second' & !_rc test_pass "`cmd': automatic fevce() outputs replaced on a rerun"
    else test_fail "`cmd': automatic fevce() outputs replaced on a rerun" "rc `first', `second'; made `made'; same `=!_rc'"

    sysuse auto, clear
    capture `fit' sestub(fe))
    local first = _rc
    capture `fit' sestub(fe))
    if !`first' & _rc == 110 test_pass "`cmd': named fevce() outputs must be new"
    else test_fail "`cmd': named fevce() outputs must be new" "rc `first', `=_rc'"

    foreach level in 80 95 {
        noisily _ct_says "conflicts with option level()" 198 : ///
            `cmd' price mpg, absorb(foreign) vce(bootstrap, reps(10) seed(1) level(90)) level(`level')
    }
    capture `cmd' price mpg, absorb(foreign) vce(bootstrap, reps(10) seed(1) level(90)) level(90)
    if !_rc test_pass "`cmd': the same level() in both places"
    else test_fail "`cmd': the same level() in both places" "rc `=_rc'"
}

print_summary "bootstrap reruns"
global CTOOLS_TEST_COMPLETE "checks"
