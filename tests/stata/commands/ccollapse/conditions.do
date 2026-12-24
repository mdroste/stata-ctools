/* if conditions that ccollapse evaluates while it reads the data, against the
   same request on a marker that Stata's generate made from the condition.
   60,000 observations reach the one-pass engine, 5,000 the general path. The
   keys: whole numbers in a small range, sorted, many distinct strings, none. */
do "tests/stata/lib/validate_setup.do"
set seed 20261223
quietly set obs 60000
gen long id = _n
gen int g = 1 + floor(200 * runiform())
gen str12 code = "K" + string(floor(20000 * runiform()), "%08.0f")
gen double x = cond(runiform() < .05, ., rnormal())
gen double m = cond(runiform() < .1, .b, rnormal())
gen float f = round(rnormal(), .1)
gen byte b = mod(_n, 7)
gen str9 s = cond(mod(_n, 5) == 0, "", "a" + char(36) + "x" + string(mod(_n, 4)))
scalar limit = .25
tempfile large small
quietly save `large'
quietly keep in 1/5000
quietly save `small'
local wrong
local cases 0
local ncond 0
foreach c in "x > 0" "x < ." "missing(x, m)" "!missing(x) & m < 0 | b == 3" "f == .1" "f == float(.1)" ///
    "f > 1e-1 & f < 12345678901234567890" "m > .a" "m" "inrange(x, -.5, .5)" "inlist(b, 1, 3, 5)" ///
    "mod(id, 3) == 1" "id <= _N/2" "_n > 100" "x > limit" "abs(x)^1.5 > .3" "exp(x) > 2" ///
    `"s == """' `"s > "a" & b != 2"' "x > 100" "b >= 0" "runiform() < 2" "strlen(s) > 3" {
    local ++ncond
    foreach data in large small {
        foreach by in "by(g)" "by(code)" "by(id)" "" {
            if "`by'" == "by(id)" & "`data'" == "large" & mod(`ncond', 4) continue
            local ++cases
            foreach way in direct marker {
                quietly use ``data'', clear
                if "`way'" == "marker" {
                    quietly gen byte mark = (`c') != 0
                    local cond mark
                }
                else local cond `"`c'"'
                capture ccollapse (mean) x (sd) sx=x (p50) p=x (count) n=x (first) i=id if `cond' in 5/l, `by'
                local rc = _rc
                quietly datasignature
                local r_`way' "`rc'"
                * (after an error the data are still there, marker included)
                if !`rc' local r_`way' "0 `r(datasignature)'"
            }
            if "`r_direct'" != "`r_marker'" local wrong `"`wrong' [`c', `data', `by']"'
        }
    }
}
if `"`wrong'"' != "" test_fail "`cases' requests with if give the marker's results" `"`wrong'"'
else test_pass "`cases' requests with if give the marker's results"
* a dollar sign in a string literal
quietly use `large', clear
quietly count if s == "a" + char(36) + "x1"
local want = r(N)
capture ccollapse (count) n=id if s == "a\$x1"
if !_rc & n[1] == `want' & `want' > 0 test_pass "a string literal with a dollar sign"
else test_fail "a string literal with a dollar sign" "r(`=_rc')"
print_summary "ccollapse conditions"
global CTOOLS_TEST_COMPLETE "checks"
