/* Regression contracts for the S2 functionality gaps closed on 4 Nov 2026.
   Each check compares with the
   command ctools replaces. */
do tests/stata/lib/validate_setup.do
set seed 20261105
* -------------------------------------------------------------------------
* RSTAT-01/02/03: variable interval bounds, (cov), (corr), (reg) and a
* user-written Mata function, against rangestat
* -------------------------------------------------------------------------
capture mata: mata drop colsum_and_rows()
mata: real rowvector colsum_and_rows(real matrix X) return((colsum(X), rows(X)))
capture program drop nov04_rs
program nov04_rs
    syntax anything(equalok), opts(string) [ifin(string)]
    preserve
    rangestat `anything' `ifin', `opts' local(rvars)
    rename (`rvars') r_=
    quietly crangestat `anything' `ifin', `opts'
    foreach v of local rvars {
        assert `v' == r_`v' | (missing(`v') & missing(r_`v')) | reldif(`v', r_`v') < 1e-9
    }
    restore
end
local fails
ctools_fixture nlswork, clear
keep in 1/3000
keep idcode year ln_wage tenure hours age
gen lo = year - 2 + mod(_n, 3)
gen hi = year + cond(mod(_n, 7) == 0, ., 1)
replace lo = . if mod(_n, 11) == 0
gen hi2 = year - 5
foreach spec in ///
    `"(mean) ln_wage (count) tenure (median) hours (sd) age|interval(year lo hi) by(idcode)|"' ///
    `"(mean) ln_wage (max) hours|interval(year lo 0) by(idcode)|"' ///
    `"(sum) hours (min) age|interval(year . hi)|"' ///
    `"(mean) ln_wage|interval(year lo hi2) by(idcode)|"' ///
    `"(median) ln_wage (last) tenure (firstnm) hours|interval(year lo hi) by(idcode) excludeself|"' ///
    `"(cov) ln_wage tenure|interval(year -2 0) by(idcode)|"' ///
    `"(corr) ln_wage hours|interval(year -3 0) by(idcode) excludeself|"' ///
    `"(reg) ln_wage tenure hours|interval(year -4 0) by(idcode)|"' ///
    `"(reg) ln_wage tenure hours (mean) age|interval(year lo hi) by(idcode)|"' ///
    `"(colsum_and_rows) ln_wage hours|interval(year -2 0) by(idcode)|"' ///
    `"(colsum_and_rows) ln_wage hours|interval(year -2 0) by(idcode) casewise|"' ///
    `"(colsum_and_rows) ln_wage hours|interval(year lo hi)|if age > 25"' {
    gettoken stats spec : spec, parse("|")
    gettoken bar spec : spec, parse("|")
    gettoken opts spec : spec, parse("|")
    gettoken bar ifin : spec, parse("|")
    capture noisily nov04_rs `stats', opts(`opts') ifin(`ifin')
    if _rc local fails `"`fails' [`stats' | `opts']"'
}
if `"`fails'"' != "" test_fail "RSTAT-01/02/03 crangestat bounds and flexible statistics" `"`fails'"'
else test_pass "RSTAT-01/02/03 crangestat bounds and flexible statistics"
print_summary "bounds_and_statistics"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
