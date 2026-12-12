/* cimport file paths and syntax forms (positional, using, compound quotes),
   and other edge cases, against the native import commands. */
do tests/stata/lib/validate_setup.do
set seed 516083
program p2_import
    clear
    set obs 2
    gen str5 name = cond(_n==1,"Alice","Bob")
    gen value = _n
    tempfile base
    local csv "`base' with spaces.csv"
    local xlsx "`base' with spaces.xlsx"
    export delimited using "`csv'", replace
    export excel using "`xlsx'", firstrow(variables) replace
    foreach syntax in positional using compound {
        if "`syntax'" == "positional" cimport delimited "`csv'", clear
        if "`syntax'" == "using" cimport delimited using "`csv'", clear
        if "`syntax'" == "compound" cimport delimited `"`csv'"', clear
        assert _N == 2 & name[1] == "Alice" & value[2] == 2
        if "`syntax'" == "positional" cimport excel "`xlsx'", firstrow clear
        if "`syntax'" == "using" cimport excel using "`xlsx'", firstrow clear
        if "`syntax'" == "compound" cimport excel `"`xlsx'"', firstrow clear
        assert _N == 2 & name[1] == "Alice" & value[2] == 2
    }
    foreach kind in delimited excel {
        capture cimport `kind' "`csv'" extra, clear
        assert _rc == 198
        assert _N == 2 & name[1] == "Alice"
    }
    foreach endian in le be {
        tempfile utf32
        tempname fh
        file open `fh' using "`utf32'", write binary replace
        if "`endian'" == "le" file write `fh' %1bu (255) %1bu (254) %1bu (0) %1bu (0)
        else file write `fh' %1bu (0) %1bu (0) %1bu (254) %1bu (255)
        foreach byte in 97 44 98 10 49 44 50 10 {
            if "`endian'" == "le" file write `fh' %1bu (`byte') %1bu (0) %1bu (0) %1bu (0)
            else file write `fh' %1bu (0) %1bu (0) %1bu (0) %1bu (`byte')
        }
        file close `fh'
        * UTF-32 is supported: verify decoded contents for automatic and
        * explicit endian selection, rather than expecting obsolete errors.
        foreach enc in auto utf-32 utf-32`endian' {
            local encopt
            if "`enc'" != "auto" local encopt encoding(`enc')
            cimport delimited using "`utf32'", clear `encopt'
            assert _N == 1 & c(k) == 2 & a == 1 & b == 2
        }
    }
    capture cimport delimited "`csv'", clear encoding(not-a-charset)
    assert _rc == 198
    assert _N == 1 & c(k) == 2 & a == 1 & b == 2
    erase "`csv'"
    erase "`xlsx'"
end

capture noisily p2_import
if _rc test_fail "A18-A29: import" "r(`=_rc')"
else test_pass "A18-A29: import"
print_summary "path_syntax"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
