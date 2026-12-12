* Compare the complete draw, including the state left for subsequent commands.
do tests/stata/lib/validate_setup.do
clear
set seed 7093
set obs 120
gen long id = _n
gen byte g = mod(_n,3)
gen byte cl = ceil(id/6)
gen long w = 0
sort g id
tempfile input expected
quietly save "`input'"
foreach spec in "sample 30" "sample 5 if id>12, count by(g) pduplicates(.01)" ///
    "sample 4, count" "by g: sample 40 if id>10" "bsample" "bsample 30, weight(w)" ///
    "bsample 10, strata(g) cluster(cl) idcluster(newid)" {
    gettoken cmd args : spec
    local sep = cond(strpos("`args'", ","), "", ",")
    local call c`spec'`sep' compat(`cmd')
    if "`spec'" == "sample 4, count" local call csample, count(4) compat(sample)
    if "`cmd'" == "by" local call by g: csample 40 if id>10, compat(sample)
    capture noisily {
        quietly use "`input'", clear
        set seed 131
        set sortseed 439
        `spec'
        local state = c(rngstate)
        local sorted : sortedby
        local next = runiform()
        local n = _N
        quietly save "`expected'", replace
        quietly use "`input'", clear
        set seed 131
        set sortseed 439
        `call'
        assert _N == `n'
        assert "`: sortedby'" == "`sorted'"
        assert c(rngstate) == "`state'"
        assert runiform() == `next' in 1
        cf _all using "`expected'", all
    }
    if _rc test_fail "`spec' full draw and RNG" "r(`=_rc')"
    else test_pass "`spec' full draw and RNG"
}
print_summary "reference draws"
global CTOOLS_TEST_COMPLETE "checks"
