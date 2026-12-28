/* _ctools_mark evaluates an if condition in C from 100,000 observations; the
   global CTOOLS_mark set to stata makes it use Stata's mark. The marker itself
   must be mark's for conditions of every kind, and so must the results of the
   commands that use it. New variables are created unfilled, so memory is made
   dirty first: a marker that is not written would otherwise pass. */
do "tests/stata/lib/validate_setup.do"
set seed 31
quietly set obs 120000
gen long id = _n
gen int g = 1 + mod(_n, 500)
gen byte b = mod(_n, 7)
gen double x = cond(runiform() < .05, .a, rnormal())
gen float y = cond(runiform() < .1, ., rnormal())
gen str8 s = cond(mod(_n, 3), "a" + char(36) + "x", "north")
gen str8 num = string(mod(_n, 1000) / 4)
gen strL big = "x"
scalar limit = .3
tempfile data
quietly save `data'

local wrong
foreach c in "if x > 0" "if x" "if missing(y) in 50/119000" `"if s == "north""' `"if s != "north" & b"' ///
    "if x > limit" "if x > r(mean)" "if x[_n-1] < x in -500/l" "if _n > 5 & _n < _N" "if inrange(y, 0, .5)" ///
    `"if big == "x""' "if y == ." "if x > 100 & x < ." "if exp(y) > 1e-1 in 7" "if nosuch > 1" "if s > 1" "if x > 0 in 0/5" {
    foreach way in stata c {
        global CTOOLS_mark = cond("`way'" == "stata", "stata", "")
        quietly use `data', clear
        quietly gen byte dirty = 7
        quietly drop dirty
        quietly summarize x
        if "`way'" == "stata" capture mark t `c'
        else capture _ctools_mark t `macval(c)'
        local rc = _rc
        local r_`way' `rc'
        if !`rc' {
            quietly datasignature
            local r_`way' "0 `r(datasignature)' `: type t' `: format t'"
        }
    }
    if "`r_stata'" != "`r_c'" local wrong `"`wrong' [`c': `r_stata' | `r_c']"'
}
if `"`wrong'"' != "" test_fail "the marker is mark's" `"`wrong'"'
else test_pass "the marker is mark's"

capture program drop _if_mean
program define _if_mean, rclass
    syntax varname [if] [in]
    quietly summarize `varlist' `if' `in'
    return scalar m = r(mean)
end
foreach command in "cegen double z = mean(x) COND, by(g)" "cegen z = rank(x) COND" "cwinsor x COND, by(g) suffix(_w)" ///
    "cdistinct g s COND" "csample 30 COND, by(b)" "csample 5000 COND, count" "cbsample COND" "cbsample 900 COND, strata(b)" ///
    "cdestring num COND, generate(z)" "csplit s COND, parse(x)" "cinterpolate y id COND, generate(z) by(b)" ///
    "cineq x COND, by(b)" "crangestat (mean) m=x (count) n=y COND, interval(id -5 5)" ///
    "cstatsby m=r(m), by(b) clear: _if_mean x COND" {
    local wrong
    local worked 0
    foreach c in "if y > 0" "if s == NORTH in 100/110000" "if b != 3 & x < ." {
        local cond : subinstr local c "NORTH" `""north""'
        local line : subinstr local command "COND" `"`cond'"'
        foreach way in stata c {
            global CTOOLS_mark = cond("`way'" == "stata", "stata", "")
            quietly use id g b x y s num using `data', clear
            quietly gen byte dirty = 7
            quietly drop dirty
            set seed 5
            capture `line'
            local rc = _rc
            local returned
            foreach r in `: r(scalars)' {
                if !strpos("`r'", "time") local returned "`returned' `r'=`=string(r(`r'), "%21x")'"
            }
            quietly datasignature
            local r_`way' "`rc' `r(datasignature)' `returned'"
        }
        if "`r_stata'" != "`r_c'" local wrong `"`wrong' [`c': `r_stata' | `r_c']"'
        * (csample refuses by() with in)
        local worked = `worked' + !`rc'
    }
    if `worked' < 2 local wrong `"`wrong' only `worked' ran"'
    if `"`wrong'"' != "" test_fail `"`command'"' `"`wrong'"'
    else test_pass `"`command'"'
}
global CTOOLS_mark
* Re-expanding a dollar sign silently changes the selected observations.
foreach n in 99999 100000 {
    clear
    quietly set obs `n'
    gen str24 tag = cond(mod(_n,2),char(36)+"ct_marker_literal","other")
    gen strL longtag = tag
    foreach var in tag longtag {
        foreach defined in 0 1 {
            global ct_marker_literal
            if `defined' global ct_marker_literal other
            capture noisily {
                _ctools_mark selected if `var'=="\$ct_marker_literal"
                assert selected == mod(_n,2)
            }
            if _rc test_fail "literal `var' at `n' defined=`defined'" "r(`=_rc')"
            else test_pass "literal `var' at `n' defined=`defined'"
            capture drop selected
        }
    }
}
global ct_marker_literal
print_summary "if conditions marked in C"
global CTOOLS_TEST_COMPLETE "checks"
