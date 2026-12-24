do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csummarize_compare.do"
set seed 480013

* The if condition is evaluated in C above 5,000 observations when its form
* allows, by Stata otherwise; the same observations are selected either way.
capture program drop _csu_rows
program define _csu_rows
    args n
    clear
    quietly set obs `n'
    quietly gen double x = rnormal()
    quietly gen double y = cond(runiform() < .1, ., cond(runiform() < .05, .b, rnormal()))
    quietly gen float f = round(runiform(), .1)
    quietly gen byte b = mod(_n, 4)
    quietly gen str6 s = string(mod(_n, 50))
    quietly gen strL sl = cond(mod(_n, 3), "yes", "no")
    quietly gen double w = cond(mod(_n, 5), runiform(), 0)
    quietly gen long value = _n
end
foreach n in 100 4999 5000 60000 {
    _csu_rows `n'
    quietly summarize x
    local mean = r(mean)
    foreach c in "x > 0" "y > .5" "y < ." "missing(y)" "y == .b" "f == .3" "f == float(.3)" "b" ///
        "!b" "b == 2 & x > y" "inlist(b, 1, 3) | x < -1.5" "inrange(x, -.5, 1e-1)" `"s == "7""' ///
        "strlen(s) == 1" `"s > "3" & substr(s, 1, 1) != "4""' `"sl == "yes""' "_n > 50" "_n == _N" ///
        "x[_n-1] > 0" "mod(_n, 7) == 3" "abs(x) < sqrt(2) / 2" "exp(x) > 1.5" "x^2 < .25" ///
        "x == 1e300" "0" "1" "." "round(x) == 1" "value == 4999" "runiform() < 2" ///
        "e(sample)" "x > `mean'" `"regexm(s, "^1")"' "x > 1234567890123456789" "cond(b, y, x) > 0" {
        _csu_same `"n=`n' if `c'"' : x y value if `c'
    }
    _csu_same "n=`n' if, detail" : value y if x > 0, detail
    _csu_same "n=`n' if on the variable itself" : x if x > 0
    _csu_same "n=`n' if with weights" : x y if b > 1 [aw=w], detail
    _csu_same "n=`n' if with in" : x if x > 0 in 20/80
    _csu_same "n=`n' in alone" : x in 7/-9
    * r() and e() of the command before can be named
    quietly summarize x
    quietly csummarize y if x > r(mean)
    local got = r(N)
    quietly count if x > `mean' & !missing(y)
    if `got' == r(N) test_pass "n=`n' if x > r(mean)"
    else test_fail "n=`n' if x > r(mean)" "`got' observations, not `r(N)'"
    quietly summarize x
    quietly csummarize y [aw=r(max) - x]
    scalar got = r(sum_w)
    quietly summarize x
    quietly summarize y [aw=r(max) - x]
    if got == r(sum_w) test_pass "n=`n' r() in the weight"
    else test_fail "n=`n' r() in the weight" "r(sum_w) differs"
    scalar drop got
}

* Text typed with an escaped macro, "\$x" or "\`x'", reaches Stata as typed: it is
* not expanded a second time, by the command or its short names.
foreach n in 200 20000 {
    clear
    quietly set obs `n'
    quietly gen double y = _n
    quietly gen byte g = mod(_n, 2)
    quietly gen str8 s = cond(mod(_n, 3) == 0, char(36) + "x", cond(mod(_n, 5) == 0, char(96) + "x'", "z"))
    global x "z"
    local x "z"
    foreach c in summarize csummarize csu csum csumm {
        local r_`c'
        quietly `c' y if s == "\$x"
        local r_`c' `r_`c'' `=string(r(N), "%21x")' `=string(r(mean), "%21x")'
        quietly `c' y if s == "\`x'"
        local r_`c' `r_`c'' `=string(r(N), "%21x")' `=string(r(mean), "%21x")'
        quietly `c' y if s == "\$x" in 7/99, detail
        local r_`c' `r_`c'' `=string(r(N), "%21x")' `=string(r(p50), "%21x")'
        quietly by g, sort: `c' y if s == "\$x"
        local r_`c' `r_`c'' `=string(r(N), "%21x")' `=string(r(mean), "%21x")'
        quietly `c' y [aw=cond(s == "\$x", 1, 2)]
        local r_`c' `r_`c'' `=string(r(sum_w), "%21x")' `=string(r(mean), "%21x")'
        quietly `c' i.g y if s == "\$x"
        local r_`c' `r_`c'' `=string(r(N), "%21x")' `=string(r(mean), "%21x")'
        quietly by g: `c' i.g y if s == "\$x"
        local r_`c' `r_`c'' `=string(r(N), "%21x")' `=string(r(mean), "%21x")'
        sort y
        if "`c'" == "summarize" continue
        if "`r_`c''" == "`r_summarize'" test_pass "n=`n' `c' with escaped macros"
        else test_fail "n=`n' `c' with escaped macros" "[`r_`c''], not [`r_summarize']"
    }
    macro drop x
    local x
}

* Nothing else changes: data, order, the changed flag, estimates and their
* sample, matrices, scalars and macros, s(), the random-number state.
_csu_rows 20000
quietly sort b x
quietly regress y x if f < .5
quietly gen byte sample = e(sample)
tempfile data
quietly save "`data'"
sreturn clear
quietly _datasignature
local signature `r(datasignature)'
local state = c(rngstate)
foreach line in "x y" "x y if x > 0" `"x if sl == "yes" [aw=w * 2]"' "x, detail" "i.b x" {
    quietly csummarize `line'
    capture noisily {
        assert c(changed) == 0
        assert "`: sortedby'" == "b x"
        assert "`e(cmd)'" == "regress"
        assert sample == e(sample)
        assert c(rngstate) == "`state'"
        assert c(k) == 9
        assert "`: all scalars'" == ""
        assert strpos("`: all matrices'", "__") == 0
    }
    local rc = _rc
    quietly _datasignature
    if !`rc' & "`r(datasignature)'" == "`signature'" test_pass `"nothing else changes: `line'"'
    else test_fail `"nothing else changes: `line'"' "r(`rc')"
}

* Prefix commands read the results as they read summarize's.
foreach prefix in "statsby mean=r(mean) p50=r(p50), by(foreign) clear" ///
    "rolling mean=r(mean) sd=r(sd), window(10) clear" {
    foreach c in summarize csummarize {
        sysuse auto, clear
        quietly gen t = _n
        quietly tsset t
        local options = cond(strpos("`prefix'", "statsby"), "price, detail", "price")
        quietly `prefix': `c' `options'
        tempfile r_`c'
        quietly save "`r_`c''"
    }
    use "`r_csummarize'", clear
    capture cf _all using "`r_summarize'"
    local command : word 1 of `prefix'
    if _rc test_fail "`command': csummarize" "the results differ from those of summarize"
    else test_pass "`command': csummarize"
}
if c(stata_version) >= 17 {
    sysuse auto, clear
    quietly collect create want, replace
    quietly collect: summarize price, detail
    quietly collect create got, replace
    quietly collect: csummarize price, detail
    foreach name in want got {
        quietly collect levelsof result, name(`name')
        local `name' `s(levels)'
    }
    if "`want'" == "`got'" & "`got'" != "" test_pass "collect: csummarize"
    else test_fail "collect: csummarize" "results [`got'], not [`want']"
    quietly collect clear
}

print_summary "csummarize conditions"
global CTOOLS_TEST_COMPLETE "checks"
