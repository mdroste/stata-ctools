/* cmerge, cjoinby, crangejoin and creshape take the hidden e(sample) column out
   of the plugin's way and put it back. Variables created after the estimation
   stand behind that column, so its place among the plugin's variables, and
   theirs, must be right: the data, e(sample), predictions and stored samples
   must be those the original command leaves, and those of before when the
   command fails, with e() and c(changed) as they were. */
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/esample_helpers.do"
clear
quietly set obs 9
generate int k = _n
generate double v = 10 * _n
generate str4 w = "u" + string(_n)
tempfile lookup intervals
quietly save `lookup'
rename k t
quietly save `intervals'
global CTOOLS_late_lookup `lookup'
global CTOOLS_late_intervals `intervals'

* 40 observations; k (6 to 13) joins some of them, id orders them
capture program drop _late_setup
program define _late_setup
    clear
    quietly set obs 40
    generate long id = _n
    generate int k = 6 + mod(_n, 8)
    generate double x = mod(_n * 17, 41) + _n / 100
    generate double y = x + mod(_n * 7, 5)
    generate double t = k
    generate double m1 = _n
    generate double m2 = -_n
    quietly regress y x if mod(id, 3) == 0
    estimates store m2
    quietly regress y x if mod(id, 3) & id > 5
    estimates store m1
    * (after the estimations: these stand behind the hidden column)
    generate byte late1 = mod(id, 7)
    generate str9 late2 = "row " + string(id)
    generate double late3 = -id
    if "$CTOOLS_late_strl" == "1" quietly generate strL late4 = "long " + string(id)
end

local merge_n merge m:1 k using $CTOOLS_late_lookup
local cjoinby_n joinby k using $CTOOLS_late_lookup, unmatched(both)
local rangejoin_n rangejoin t 0 0 using $CTOOLS_late_intervals
local long_n reshape long m, i(id) j(j)
foreach strl in 0 1 {
    global CTOOLS_late_strl `strl'
    _ctools_esample_case, setup(_late_setup) native(`merge_n') ctools(c`merge_n') ///
        testname("variables after the estimation: cmerge strL=`strl'") sortby(id k)
    _ctools_esample_case, setup(_late_setup) native(`cjoinby_n') ctools(c`cjoinby_n') ///
        testname("variables after the estimation: cjoinby strL=`strl'") sortby(id k)
    _ctools_esample_case, setup(_late_setup) native(`rangejoin_n') ctools(c`rangejoin_n') ///
        testname("variables after the estimation: crangejoin strL=`strl'") sortby(id)
    _ctools_esample_case, setup(_late_setup) native(`long_n') ctools(c`long_n') ///
        testname("variables after the estimation: creshape strL=`strl'") sortby(id j)
}
global CTOOLS_late_strl 0

* what a failed command must leave as it was (c(changed) is compared apart:
* looking at e(sample) here changes the data)
capture program drop _late_state
program define _late_state
    args out
    local s "N `=_N' width `c(width)' sorted `: sortedby'"
    foreach kind in scalars macros matrices functions {
        local names : e(`kind')
        local s "`s' `kind': `names'"
    }
    unab names : *
    local s "`s' variables: `names'"
    tempvar in
    quietly generate byte `in' = e(sample)
    quietly count if `in' & mod(id, 3) & id > 5
    local s "`s' sample `r(N)'"
    quietly count if `in'
    local s "`s' of `r(N)'"
    drop `in'
    quietly datasignature
    c_local `out' "`s' data `r(datasignature)'"
end
local cmerge_c c`merge_n'
local cjoinby_c c`cjoinby_n'
local crangejoin_c c`rangejoin_n'
foreach cmd in cmerge cjoinby crangejoin {
    foreach fault in schema post {
        foreach changed in 0 1 {
            _late_setup
            _late_state before
            mata: st_updata(`changed')
            global CTOOLS_`cmd'_fault `fault'
            capture ``cmd'_c'
            local rc = _rc
            global CTOOLS_`cmd'_fault
            local flag = c(changed)
            _late_state after
            local what "failed `cmd' (`fault') leaves everything, changed=`changed'"
            if `rc' == 1 & `flag' == `changed' & "`before'" == "`after'" test_pass "`what'"
            else test_fail "`what'" "rc `rc' changed `flag': `before' | `after'"
        }
    }
}
* creshape refuses data whose i() does not identify the observations
foreach changed in 0 1 {
    _late_setup
    quietly replace late1 = 1
    _late_state before
    mata: st_updata(`changed')
    capture creshape long m, i(late1) j(j)
    local rc = _rc
    local flag = c(changed)
    _late_state after
    local what "refused creshape leaves everything, changed=`changed'"
    if `rc' == 9 & `flag' == `changed' & "`before'" == "`after'" test_pass "`what'"
    else test_fail "`what'" "rc `rc' changed `flag': `before' | `after'"
}
* creshape with nothing to do: the data are long, or wide, already
foreach dir in long wide {
    foreach changed in 0 1 {
        _late_setup
        quietly reshape long m, i(id) j(j)
        if "`dir'" == "wide" quietly reshape wide
        quietly regress y x if mod(id, 3) & id > 5
        * (stored, as in _late_setup: the first hold changes the order in
        * which e() lists its results)
        estimates store m1
        _late_state before
        mata: st_updata(`changed')
        capture creshape `dir'
        local rc = _rc
        local flag = c(changed)
        _late_state after
        local what "creshape `dir' with nothing to do leaves everything, changed=`changed'"
        if `rc' == 0 & `flag' == `changed' & "`before'" == "`after'" test_pass "`what'"
        else test_fail "`what'" "rc `rc' changed `flag': `before' | `after'"
    }
}
* option fast undoes nothing: the sample stays with the first observations
_late_setup
global CTOOLS_crangejoin_fault schema
capture crangejoin t -1 1 using $CTOOLS_late_intervals, fast
local rc = _rc
global CTOOLS_crangejoin_fault
capture assert e(sample) == (mod(_n, 3) != 0 & _n > 5 & _n <= 40)
if `rc' == 1 & _N > 40 & !_rc test_pass "failed crangejoin, fast keeps the sample"
else test_fail "failed crangejoin, fast keeps the sample" "rc `rc' N `=_N' assert r(`=_rc')"

macro drop CTOOLS_late_*
clear
print_summary "e(sample) after variables were added"
global CTOOLS_TEST_COMPLETE "checks"
