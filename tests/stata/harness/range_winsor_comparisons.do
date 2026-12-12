* Mutation tests for assert_same_rangestat, assert_same_range_pctile and
* assert_same_winsor: stand-ins for crangestat and cwinsor that compute right
* values on rows they reordered, or on inputs they changed or dropped, must be
* reported, and a faithful stand-in must pass. The helpers used to rerun the
* reference on whatever data the candidate left, so each of these mutations
* passed: the reference followed the candidate's rows.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/assert_same_data.do"

* _rwmut_verdict name reject : command
* runs the command with the counters reset; records whether it reported a
* failure (or stopped) and whether that is what was expected
capture program drop _rwmut_verdict
program define _rwmut_verdict
    gettoken name 0 : 0
    gettoken reject 0 : 0
    gettoken colon 0 : 0
    reset_counters
    capture quietly `0'
    local rejected = (_rc != 0 | $TESTS_FAILED != 0)
    reset_counters
    global RWMUT_N = $RWMUT_N + 1
    global RWMUT_NAME_$RWMUT_N `"`name'"'
    global RWMUT_OK_$RWMUT_N = (`rejected' == `reject')
end
global RWMUT_N = 0

* _rwmut_disturb: applies $RWMUT to the data before (or, for "after", after)
* the faithful computation
*   reorder   rows in reverse order
*   source    the first source variable doubled
*   droprow   the last row dropped
*   after     faithful results, then the source variable doubled
capture program drop _rwmut_disturb
program define _rwmut_disturb
    args source
    if "$RWMUT" == "reorder" {
        tempvar o
        quietly gen double `o' = -_n
        sort `o'
        drop `o'
    }
    else if "$RWMUT" == "source" quietly replace `source' = 2 * `source'
    else if "$RWMUT" == "droprow" quietly drop in l
end

* crangestat stand-in for the rangestat statistics: rangestat itself, on the
* data $RWMUT leaves
capture program drop crangestat
program define crangestat
    syntax anything(name=spec equalok), INTerval(string) [BY(varlist) EXCLUDEself]
    if !ustrregexm(`"`spec'"', "\)\s*[A-Za-z_][A-Za-z0-9_]*\s*=\s*([A-Za-z_][A-Za-z0-9_]*)") {
        di as error "stand-in: (stat) newvar=source"
        exit 198
    }
    local source = ustrregexs(1)
    local opts
    if "`by'" != "" local opts by(`by')
    if "$RWMUT_PCTILE" == "1" {
        _rwmut_pctile `spec', interval(`interval') `opts' `excludeself'
        exit
    }
    if "$RWMUT" != "after" _rwmut_disturb `source'
    quietly rangestat `spec', interval(`interval') `opts' `excludeself'
    if "$RWMUT" == "after" quietly replace `source' = 2 * `source'
end

* the percentile stand-in: _pctile on each row's window, as the reference
capture program drop _rwmut_pctile
program define _rwmut_pctile
    syntax anything(name=spec equalok), INTerval(string) [BY(varlist) EXCLUDEself]
    if !ustrregexm(`"`spec'"', "\(\s*([a-z0-9]+)\s*\)\s*([A-Za-z_][A-Za-z0-9_]*)\s*=\s*([A-Za-z_][A-Za-z0-9_]*)") {
        di as error "stand-in: (stat) newvar=source"
        exit 198
    }
    local stat = ustrregexs(1)
    local out = ustrregexs(2)
    local source = ustrregexs(3)
    if "$RWMUT" != "after" _rwmut_disturb `source'
    tokenize `interval'
    local key `1'
    local lower `2'
    local upper `3'
    if "`stat'" == "median" local p 50
    else local p = substr("`stat'", 2, .)
    tempvar row
    quietly gen long `row' = _n
    quietly gen double `out' = .
    forvalues i = 1/`=_N' {
        if missing(`key'[`i']) continue
        local cond !missing(`key')
        if "`lower'" != "." local cond `cond' & `key' >= `key'[`i'] + (`lower')
        if "`upper'" != "." local cond `cond' & `key' <= `key'[`i'] + (`upper')
        foreach b of local by {
            local cond `cond' & `b' == `b'[`i']
        }
        if "`excludeself'" != "" local cond `cond' & `row' != `i'
        quietly count if `cond' & !missing(`source')
        if r(N) == 0 continue
        quietly _pctile `source' if `cond', percentiles(`p')
        quietly replace `out' = r(r1) in `i'
    }
    if "$RWMUT" == "after" quietly replace `source' = 2 * `source'
end

* cwinsor stand-in: winsor2 itself, on the data $RWMUT leaves
capture program drop cwinsor
program define cwinsor
    syntax varlist(numeric) [, Cuts(numlist min=2 max=2) P(real 1) Q(real 99) TRIM BY(varlist) ///
        SUFfix(string) PREfix(string)]
    if "`cuts'" == "" local cuts `p' `q'
    local first : word 1 of `varlist'
    if "$RWMUT" != "after" _rwmut_disturb `first'
    local opts cuts(`cuts') suffix(_rwtmp) `trim'
    if "`by'" != "" local opts `opts' by(`by')
    quietly winsor2 `varlist', `opts'
    foreach v of local varlist {
        if "`prefix'" != "" rename `v'_rwtmp `prefix'`v'
        else rename `v'_rwtmp `v'`suffix'
    }
    if "$RWMUT" == "after" quietly replace `first' = 2 * `first'
end

* Data with tied and gapped keys, missing values and two groups
clear
set seed 31337
set obs 60
gen long g = mod(_n, 2)
gen double t = floor(_n / 2) * 3
replace t = . in 7
gen double x = round(rnormal() * 10, .5)
replace x = . if mod(_n, 9) == 0
gen double y = runiform() * 100
tempfile data
save `data'

foreach m in correct reorder source droprow after {
    global RWMUT `m'
    local reject = ("`m'" != "correct")
    use `data', clear
    _rwmut_verdict "assert_same_rangestat `m': mean" `reject' : ///
        assert_same_rangestat mean x, interval(t -6 6) testname("mutation `m' mean")
    use `data', clear
    _rwmut_verdict "assert_same_rangestat `m': sd by() excludeself" `reject' : ///
        assert_same_rangestat sd x, interval(t -9 3) by(g) excludeself testname("mutation `m' sd")
}

global RWMUT_PCTILE 1
foreach m in correct reorder source droprow after {
    global RWMUT `m'
    local reject = ("`m'" != "correct")
    use `data', clear
    _rwmut_verdict "assert_same_range_pctile `m': p25" `reject' : ///
        assert_same_range_pctile p25 x, interval(t -6 6) testname("mutation `m' p25")
    use `data', clear
    _rwmut_verdict "assert_same_range_pctile `m': median by() excludeself" `reject' : ///
        assert_same_range_pctile median x, interval(t -9 3) by(g) excludeself testname("mutation `m' median")
}
global RWMUT_PCTILE

foreach m in correct reorder source droprow after {
    global RWMUT `m'
    local reject = ("`m'" != "correct")
    use `data', clear
    _rwmut_verdict "assert_same_winsor `m': cuts" `reject' : ///
        assert_same_winsor x y, cuts(5 95) testname("mutation `m' cuts")
    use `data', clear
    _rwmut_verdict "assert_same_winsor `m': trim by() prefix()" `reject' : ///
        assert_same_winsor x, p(10) q(90) trim by(g) prefix(w_) testname("mutation `m' trim")
}

program drop crangestat cwinsor _rwmut_pctile _rwmut_disturb _rwmut_verdict
macro drop RWMUT
forvalues i = 1/$RWMUT_N {
    local what "${RWMUT_NAME_`i'}"
    if strpos("`what'", " correct:") local label "accepts faithful results: `what'"
    else local label "catches results on the wrong rows: `what'"
    if ${RWMUT_OK_`i'} test_pass "`label'"
    else test_fail "`label'" "the helper's verdict was wrong"
    macro drop RWMUT_NAME_`i' RWMUT_OK_`i'
}
macro drop RWMUT_N
print_summary "range_winsor_comparisons"
global CTOOLS_TEST_COMPLETE "checks"
