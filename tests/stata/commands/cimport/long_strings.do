/* Long strings, strL and other edge cases in cimport, mostly against the
   native import commands. Run from the repository root. */
do tests/stata/lib/validate_setup.do
set seed 530467
program p1_import
    tempfile csv xlsx
    foreach encoding in ascii utf8 {
        foreach width in 2044 2045 2046 3000 {
            foreach format in csv xlsx {
                clear
                set obs 1
                gen strL text = ""
                if "`encoding'" == "ascii" {
                    mata: st_sstore(1,"text",invtokens(J(1,`width',"a"),""))
                }
                else {
                    local symbol = uchar(233)
                    local chars = floor(`width'/2)
                    mata: st_sstore(1,"text",invtokens(J(1,`chars',"`symbol'"),""))
                    if mod(`width',2) replace text = text + "a"
                }
                local expected = text[1]
                if "`format'" == "csv" export delimited using `csv', replace
                else export excel using "`xlsx'.xlsx", firstrow(variables) replace
                clear
                set obs 1
                gen sentinel = 42
                if "`format'" == "csv" {
                    capture noisily cimport delimited using `csv', varnames(1) clear
                    local rc = _rc
                }
                else {
                    capture noisily cimport excel using "`xlsx'.xlsx", firstrow clear
                    local rc = _rc
                }
                * CSV header inference is ambiguous for a single string column;
                * explicitly request its header. Both readers now support strL.
                assert `rc' == 0
                assert _N == 1
                assert strlen(text) == `width'
                assert text == "`expected'"
                if `width' > 2045 {
                    local storage : type text
                    assert "`storage'" == "strL"
                }
            }
        }
    }
    erase "`xlsx'.xlsx"
end

capture noisily p1_import
if _rc test_fail "P1 import" "r(`=_rc')"
else test_pass "P1 import"
print_summary "long_strings"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
