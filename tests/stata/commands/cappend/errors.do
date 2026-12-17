* cappend's errors against append's: the same return codes (and messages,
* which append prints itself through the template), and a failed cappend
* leaves the master exactly as it was, also when earlier files were already
* appended (append keeps those).
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/rollback_helpers.do"
do "tests/stata/lib/cappend_helpers.do"
set seed 20261216

tempfile m u u2 bad

quietly {
    clear
    set obs 2000
    gen x = _n
    gen str5 s = "u"
    gen y = 1
    save `u', replace
    clear
    set obs 10
    gen str3 x = "a"
    save `u2', replace
    clear
    set obs 30
    gen x = _n
    gen str2 s = "m"
    label define lm 1 "one"
    label values x lm
    note: master note
    sort x
    save `m', replace
}

* syntax and files
quietly use `m', clear
foreach pair in "cappend `u'|append `u'|using required" ///
    "cappend using|append using|no file" ///
    "cappend using nosuchfile|append using nosuchfile|file not found" ///
    "cappend using `u' nosuchfile|append using `u' nosuchfile|second file not found" ///
    "cappend using `u', gen(x)|append using `u', gen(x)|generate() names a variable" ///
    "cappend using `u', gen(1x)|append using `u', gen(1x)|generate() invalid name" ///
    "cappend using `u', nosuchoption|append using `u', nosuchoption|unknown option" ///
    "cappend using `u', keep(nosuch)|append using `u', keep(nosuch)|keep() names no variable" ///
    "cappend using `u', keep(x-)|append using `u', keep(x-)|keep() invalid" ///
    "cappend using `u', threads(-1)|append using `u', nosuchoption|threads() negative" {
    gettoken c rest : pair, parse("|")
    gettoken bar rest : rest, parse("|")
    gettoken a rest : rest, parse("|")
    gettoken bar name : rest, parse("|")
    test_error_match, stata_cmd(`a') ctools_cmd(`c') testname("`name'")
}

* a file that is not a dataset: append says it was not found
quietly {
    file open fh using `bad', write text replace
    file write fh "this is not a Stata dataset" _n
    file close fh
}
_cappend_parity, files(`bad') master(`m') rc(601) route(any) testname("not a dataset")

* string/numeric mismatch: r(106); in the second file, after the first was
* appended, cappend still leaves the master as it was
_cappend_parity, files(`u2') master(`m') rc(106) route(any) testname("mismatch (r(106))")
_cappend_parity, files(`u' `u2') master(`m') rc(106) route(any) ///
    testname("mismatch in the second file")
* with generate(), append drops the files' observations and the marker
* after the error and goes on: the next file that appends fails on the
* dropped marker, and another error fails on dropping it again (r(111));
* an error in the last file ends append without an error
_cappend_parity, files(`u' `u2') master(`m') opts(generate(src)) route(any) ///
    testname("mismatch in the last file, generate(): append's r(0)")
_cappend_parity, files(`u2' `u') master(`m') opts(generate(src)) rc(111) route(any) ///
    testname("mismatch in the first file, generate(): r(111) on the next")
_cappend_parity, files(`u2' `u2' `u') master(`m') opts(generate(src)) rc(111) route(any) ///
    testname("mismatch in two files, generate(): r(111)")
_cappend_parity, files(`u' `u2' `u2') master(`m') opts(generate(src)) rc(111) route(any) ///
    testname("mismatch in the last two files, generate(): r(111)")
_cappend_parity, files(`u' `u') master(`m') opts(keep(nosuch)) rc(111) route(any) ///
    testname("keep() fails on the first file")

* a damaged file, cut inside its observations: append's own error, and the
* master unchanged
quietly {
    use `u', clear
    save `bad', replace
    tempfile cut
    mata: _cappend_cut(st_local("bad"), st_local("cut"), 2000)
}
_cappend_parity, files(`u' `cut') master(`m') rc(-2) route(any) testname("damaged file")

* the plugin refuses malformed calls (r(198)) and changes nothing
quietly use `m', clear
quietly datasignature
local sig `"`r(datasignature)'"'
_ctools_load
capture program cappend_wire_plugin, plugin using("`__ctools_plugin'")
foreach args in "cappend" "cappend bogus" "cappend plan" "cappend plan n0=1 nobs=1 nvars=1" ///
    "cappend fill" "cappend fill obs1=0 nobs=1 gen=0" "cappend fill obs1=1 nobs=999999 gen=0" ///
    "cappend fill obs1=1 nobs=1 gen=-1" "cappend copy n=0" "cappend copy n=2" {
    capture plugin call cappend_wire_plugin x, "`args'"
    local rc = _rc
    quietly datasignature
    if `rc' == 198 & `"`r(datasignature)'"' == `"`sig'"' test_pass "plugin refuses: `args'"
    else test_fail "plugin refuses: `args'" "r(`rc')"
}
capture program drop cappend_wire_plugin

print_summary "cappend errors"
global CTOOLS_TEST_COMPLETE "checks"
