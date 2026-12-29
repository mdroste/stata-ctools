/* The partial final group overlaps a display-format sample group.
   Both the first text token and the fraction in late are outside the
   sample. Inferred text resets formats, forced or excluded text does not.
   The late text column must also retain earlier leading zeros. */
do tests/stata/lib/validate_setup.do
tempfile csv native
clear
set obs 32841
gen long id = _n
gen byte flag = mod(id,2)
gen int group = mod(id,200)
gen str8 code = string(id, "%08.0f")
replace code = "8x" in 31000
gen double measure = cond(mod(id,5), id / 8, .)
gen double large = id / 4
replace large = 3000000000 in 32840
gen double late = id
replace late = 123.6251234567 in 888
gen str70 description = "plain text repeated across reporting periods " + string(id)
replace description = "a comma, " + char(34) + "quoted" + char(34) if mod(id, 31) == 0
replace description = "" if mod(id, 17) == 0
export delimited using "`csv'", replace

foreach opt in "" "asdouble" "colrange(2:7)" "colrange(5:7)" "stringcols(4)" {
    import delimited using "`csv'", clear varnames(1) `opt'
    local expected
    foreach v of varlist _all {
        local expected "`expected' `v' `:type `v'' `:format `v''"
    }
    quietly save "`native'", replace
    foreach threads in 1 4 {
        capture noisily {
            cimport delimited using "`csv'", clear varnames(1) `opt' threads(`threads')
            cf _all using "`native'", all
            local actual
            foreach v of varlist _all {
                local actual "`actual' `v' `:type `v'' `:format `v''"
            }
            assert "`actual'" == "`expected'"
        }
        if _rc test_fail "CSV panel formats `opt' threads(`threads')" "r(`=_rc')"
        else test_pass "CSV panel formats `opt' threads(`threads')"
    }
}
print_summary "CSV panel formats"
global CTOOLS_TEST_COMPLETE "checks"
