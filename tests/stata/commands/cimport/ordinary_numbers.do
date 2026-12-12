/* Fused numeric rows must retain native values, widths and late promotion. */
do tests/stata/lib/validate_setup.do
tempfile csv reference
forvalues scenario = 0/3 {
    clear
    set obs 100003
    gen str24 integer = strtrim(string(_n-50000, "%12.0f"))
    gen str30 decimal = strtrim(string((_n-50000)/17, "%24.16e"))
    gen str30 lexical = "000" + string(_n, "%06.0f")
    gen str8 zero = "-0"
    gen str30 tiny = "1e-18"
    gen str30 huge = "1234567890123456789"
    if `scenario' == 1 replace lexical = "late text" in 99999
    if `scenario' == 2 replace decimal = ".a" in 60001
    if `scenario' == 3 {
        replace decimal = " +3 " in 60001
        replace integer = "" in 60002
    }
    export delimited using "`csv'", replace
    foreach opts in "" "asdouble" "stringcols(1 2 3)" "rowrange(2:100000)" {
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
            local name "cimport numbers, scenario `scenario', `shown', threads(`threads') match import delimited"
            if _rc test_fail "`name'" "r(`=_rc')"
            else test_pass "`name'"
        }
    }
}
print_summary "cimport ordinary numbers"
global CTOOLS_TEST_COMPLETE "checks"
