/* Parsed-number caches must preserve native values, types and quote policy. */
do tests/stata/lib/validate_setup.do
tempfile csv reference
set obs 70001
gen str24 id = string(_n)
gen str30 number = strtrim(string((_n - 35000)/128, "%24.12f"))
gen str30 exponent = strtrim(string((_n - 30000)/17, "%24.16e"))
gen str8 missing = cond(mod(_n, 3), "", ".")
gen str12 promoted = "000" + string(_n)
replace promoted = "late text" in 70000
gen str20 escaped = char(34) + "text" + char(34)
export delimited using "`csv'", replace quote
foreach opts in "" "bindquotes(strict)" "bindquotes(nobind)" "stripquotes(no)" "stripquotes(yes)" "numericcols(1 2 3)" "stringcols(1 2 3)" "rowrange(17:69999) colrange(2:5)" {
    di "Checking quoted numbers: `opts'"
    import delimited using "`csv'", clear varnames(1) `opts'
    unab names : _all
    local types
    foreach v of local names {
        local t : type `v'
        local types `types' `t'
    }
    save "`reference'", replace
    foreach threads in 1 4 {
        capture noisily {
            cimport delimited using "`csv'", clear varnames(1) `opts' threads(`threads')
            cf _all using "`reference'", all
            local actual
            foreach v of local names {
                local t : type `v'
                local actual `actual' `t'
            }
            assert "`actual'" == "`types'"
        }
        local shown = cond("`opts'" == "", "default options", "`opts'")
        local name "cimport quoted numbers, `shown', threads(`threads') match import delimited"
        if _rc test_fail "`name'" "r(`=_rc')"
        else test_pass "`name'"
    }
}
clear
set obs 2000
gen str30 a = subinstr(strtrim(string(_n*123.25,"%18.2fc")), ",", "_", .)
replace a = subinstr(a,".",",",.)
replace a = subinstr(a,"_",".",.)
export delimited using "`csv'", replace quote
import delimited using "`csv'", clear varnames(1) parselocale(de_DE)
save "`reference'", replace
capture noisily {
    cimport delimited using "`csv'", clear varnames(1) parselocale(de_DE) threads(4)
    cf _all using "`reference'", all
}
if _rc test_fail "cimport parselocale(de_DE) quoted numbers match import delimited" "r(`=_rc')"
else test_pass "cimport parselocale(de_DE) quoted numbers match import delimited"
print_summary "cimport quoted numbers"
global CTOOLS_TEST_COMPLETE "checks"
