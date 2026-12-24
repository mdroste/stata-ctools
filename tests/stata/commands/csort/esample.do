/* csort carries e(sample): the hidden column is turned into a variable for the
   plugin and back. It stands before variables created after the estimation, so
   its place among the plugin's variables, and theirs, must be right; e() and
   the order of the variables must come back as they were, on every path (final
   sort, observations held in the plugin, streaming, nosortedby, sort itself
   for strL data). */
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/esample_helpers.do"

capture program drop _csort_late
program define _csort_late
    clear
    set seed 20261223
    quietly set obs $CTOOLS_late_n
    generate long id = _n
    generate double x = floor(runiform() * 97)
    generate str3 s = char(65 + mod(_n * 13, 26)) + string(mod(_n, 10))
    generate double y = x + rnormal()
    quietly regress y x if mod(id, 3) == 0
    estimates store m2
    quietly regress y x if mod(id, 3) & id > 5
    estimates store m1
    * (after the estimations: these stand behind the hidden column)
    generate byte late1 = mod(id, 7)
    generate str9 late2 = "row " + string(mod(id, 1000))
    generate double late3 = -id
    if $CTOOLS_late_strl quietly generate strL late4 = "long " + string(id)
end

* the same data, e(sample), predictions and stored samples as sort leaves;
* 100,000 observations with two keys take the held route
foreach n in 300 100000 {
    foreach strl in 0 1 {
        global CTOOLS_late_n `n'
        global CTOOLS_late_strl `strl'
        foreach spec in "x id" "late2 x" "late1 s, nosortedby" "s, stream(1)" {
            gettoken keys : spec, parse(",")
            _ctools_esample_case, setup(_csort_late) native(sort `keys', stable) ///
                ctools(csort `spec') testname("variables after the estimation: csort `spec' N=`n' strL=`strl'")
        }
    }
}

* e() keeps its results in their order, and the variables keep theirs
global CTOOLS_late_strl 0
foreach n in 300 100000 {
    global CTOOLS_late_n `n'
    _csort_late
    foreach when in before after {
        if "`when'" == "after" csort late2 x
        local `when'
        foreach kind in scalars macros matrices functions {
            local names : e(`kind')
            local `when' "``when'' `kind': `names'"
        }
        unab names : *
        local `when' "``when'' variables: `names' `c(k)' `c(width)'"
    }
    if "`before'" == "`after'" test_pass "e() and the variables keep their order N=`n'"
    else test_fail "e() and the variables keep their order N=`n'" "`before' | `after'"
}

* verbose gives the time spent on e(sample) a row, only when it is set
tempfile lf
tempname lg fh
foreach n in 300 100000 {
    foreach set in 1 0 {
        global CTOOLS_late_n `n'
        _csort_late
        if !`set' ereturn clear
        quietly log using "`lf'", text name(`lg') replace
        csort x id, verbose
        quietly log close `lg'
        local rows 0
        local negative 0
        local titles 0
        file open `fh' using "`lf'", read text
        file read `fh' line
        while r(eof) == 0 {
            if strpos(`"`macval(line)'"', "csort timing breakdown:") local ++titles
            if strpos(`"`macval(line)'"', "Hold/restore e(sample):") local ++rows
            if regexm(`"`macval(line)'"', ": +-[0-9.]*[1-9]") local ++negative
            file read `fh' line
        }
        file close `fh'
        if `titles' == 1 & `rows' == `set' & !`negative' test_pass "verbose e(sample) row N=`n' set=`set'"
        else test_fail "verbose e(sample) row N=`n' set=`set'" "titles `titles' rows `rows' negative `negative'"
    }
}
macro drop CTOOLS_late_n CTOOLS_late_strl
clear
print_summary "csort e(sample)"
global CTOOLS_TEST_COMPLETE "checks"
