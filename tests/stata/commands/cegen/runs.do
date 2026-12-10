* The rows of each by-group come from a counting sort of the group numbers,
* shared by the threads on large samples: every function that needs a
* group's rows together gives what the serial sort (threads(1)) gives
capture do "tests/stata/lib/validate_setup.do"
if _rc do "validate_setup.do"
quietly {
    clear
    set seed 20261127
    set obs 400000
    gen long g = floor(runiform() * 700)
    gen long f = floor(runiform() * 5000)
    gen double y = round(rnormal() * 10, .5)
    replace y = . if runiform() < .03
    replace y = .a if runiform() < .01
    gen byte cat = floor(runiform() * 5)
    foreach by in g f "g cat" {
        foreach fn in "median(y)" "pctile(y), p(90)" "iqr(y)" "mad(y)" "rank(y)" ///
            "rank(y), unique" "mode(cat), maxmode" {
            local opt = cond(strpos("`fn'", ","), "", ",")
            cegen double s1 = `fn'`opt' by(`by') threads(1)
            cegen double s2 = `fn'`opt' by(`by')
            capture assert s1 == s2
            if _rc test_fail "cegen_runs `fn' by(`by')" "threads change the result"
            else test_pass "cegen_runs `fn' by(`by')"
            drop s1 s2
        }
    }
    * Compare unordered mixed-key runs with the independent sorted-run path.
    * Preserve the initial order within each group, including for seq() and tag().
    gen long row = _n
    gen str6 key = cond(mod(g, 13), string(g), "")
    gen double w = cond(mod(row, 7), .125 + mod(row, 9), 0)
    gen byte keep = mod(row, 8) != 0
    foreach layout in unordered sorted {
        if "`layout'" == "sorted" sort key cat row
        local i = 0
        foreach fn in mean(y) sd(y) median(y) mad(y) seq() rank(y) xtile(y) "tag(key cat)" {
            local ++i
            local opts by(key cat)
            if "`fn'" == "xtile(y)" local opts `opts' nq(10) weights(w)
            if "`fn'" == "tag(key cat)" local opts missing
            cegen double `layout'`i' = `fn' if keep, `opts'
            if "`layout'" == "sorted" {
                assert sorted`i' == unordered`i'
                test_pass "cegen mixed-key runs `fn' with sample"
            }
        }
    }

}
print_summary "cegen_runs"
    global CTOOLS_TEST_COMPLETE "checks"
