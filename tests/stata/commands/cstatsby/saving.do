do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/cstatsby_helpers.do"

* every dataset below is drawn from this seed
set seed 20261220

* saving() writes the result dataset to a file and keeps the data, which
* statsby leaves sorted by its sample marker and the by() variables (and
* the sort order it found, or that order again for a command that does not
* take in and for tsset data); subsets leave the order alone.
capture program drop _csb_sdata
program define _csb_sdata
    clear
    set obs 5000
    gen long id = _n
    gen int g = ceil(25 * runiform())
    gen str2 s = char(97 + floor(3 * runiform()))
    replace s = "" if runiform() < .02
    gen byte g2 = floor(3 * runiform())
    replace g2 = . if runiform() < .05
    gen double x = rnormal()
    gen double y = x + rnormal()
    label define gl 1 "one" 2 "two"
    label values g gl
    label variable g "group"
    sort s id
end

_csb_sdata
_csb_saved "fast route" fast : , by(g) saving("@", replace) : summarize y
_csb_saved "fast route, regress" fast : _b _se, by(g g2) saving("@", replace) : regress y x
_csb_saved "fast route, double" fast : , by(s) saving("@", replace double) : summarize y, detail
_csb_saved "fast route, every()" fast : , by(g) saving("@", replace every(3)) : count
_csb_saved "fast route, if" fast : , by(g2) saving("@", replace) : summarize y if x > 0
_csb_saved "fast route, missing keys" fast : , by(g2, missing) saving("@", replace) : summarize y
_csb_saved "fast route, subsets" fast : , by(g2 s) subsets saving("@", replace) : summarize y
_csb_saved "fast route, total" fast : , by(g) total saving("@", replace) : count
_csb_saved "fast route, forcedrop" fast : , by(g) forcedrop saving("@", replace) : summarize y
_csb_saved "generic route" generic : r(mean) r(ub), by(g) saving("@", replace) : ci means y
_csb_saved "generic route, a command without in" generic : r(N), by(s) saving("@", replace) : tabulate g2
_csb_saved "generic route, total" generic : r(mean), by(g2) total saving("@", replace) : ci means y

* data without a sort order: statsby leaves tied observations in a random
* order
_csb_sdata
gen double u = runiform()
sort u
quietly replace u = .
_csb_saved "unsorted data" fast/anyorder : , by(g) saving("@", replace) : summarize y

* tsset data, sorted by panel and time as tsset leaves them
_csb_sdata
gen int t = mod(id, 50)
gen int pid = ceil(id / 50)
xtset pid t
_csb_saved "xtset data, by the panel variable" fast : , by(pid) saving("@", replace) : summarize y
_csb_saved "xtset data, by another variable" fast : , by(g) saving("@", replace) : summarize y
_csb_saved "xtset data, generic route" generic : r(mean), by(g) saving("@", replace) : ci means y
_csb_saved "xtset data, mean" fast : _b, by(g) saving("@", replace) : mean y


* the data in memory keep their file name, and e(sample) of the last group
capture program drop _csb_after
program define _csb_after
    gettoken name 0 : 0
    tempfile data out
    preserve
    quietly save `"`data'"'
    foreach cmd in statsby cstatsby {
        quietly use `"`data'"', clear
        quietly `cmd' _b, by(g) saving(`"`out'"', replace) : `0'
        local file_`cmd' `"`c(filename)'"'
        local fns_`cmd' : e(functions)
        quietly count if e(sample)
        local n_`cmd' = r(N)
        quietly summarize id if e(sample)
        local sum_`cmd' = r(sum)
        capture drop __e
        quietly save `"`data'"', replace
    }
    restore
    if `n_statsby' > 0 & `n_statsby' == `n_cstatsby' & `sum_statsby' == `sum_cstatsby' & ///
        "`fns_statsby'" == "`fns_cstatsby'" & `"`file_statsby'"' == `"`file_cstatsby'"' test_pass "`name'"
    else test_fail "`name'" `"e(sample) `n_cstatsby' instead of `n_statsby', file `file_cstatsby'"'
end
_csb_sdata
_csb_after "after saving(), regress" regress y x
_csb_after "after saving(), generic route" qreg y x if x > 0
_csb_after "after saving(), mean" mean y x
* a command without in, on data sorted otherwise
sort x
_csb_after "after saving(), a command that sorts" logit g2 y if g2 < 2
print_summary "cstatsby saving()"
global CTOOLS_TEST_COMPLETE "checks"
