* XML text nodes and shared strings in Excel files, both ways. Run from the
* repository root.
version 16
args fixtures
do "tests/stata/lib/validate_setup.do"
if `"`fixtures'"' == "" local fixtures "tests/data/oct22"
* XML text nodes and OOXML strings, native interchange both ways.
foreach textcase in cdata comment shared_cdata shared_comment escaped {
    capture noisily {
        cimport excel "`fixtures'/`textcase'.xlsx", clear
        if inlist("`textcase'","cdata","shared_cdata") assert A=="customer & name"
        if inlist("`textcase'","comment","shared_comment") assert A=="beforeafter"
        if "`textcase'"=="escaped" assert A=="a_x000D_b"
    }
    if _rc test_fail "xlsx `textcase' cell text" "r(`=_rc')"
    else test_pass "xlsx `textcase' cell text"
}
clear
set obs 4
gen str80 text=cond(_n==1,"a"+char(1)+"b", cond(_n==2,"a"+char(13)+"b",cond(_n==3,"_x0041_","_x005F_x0041_")))
tempfile exported native original expected
save `original'
* Native Excel I/O may normalize a cell's carriage return to a line feed.
* Determine its convention here and preserve the literal expected cells.
export excel using "`native'.xlsx", replace
import excel using "`native'.xlsx", clear
capture assert inlist(A[2], "a"+char(13)+"b", "a"+char(10)+"b")
if _rc test_fail "native Excel keeps a carriage return or makes it a line feed" "r(`=_rc')"
else test_pass "native Excel keeps a carriage return or makes it a line feed"
local normalize = A[2] == "a"+char(10)+"b"
use `original', clear
if `normalize' quietly replace text = subinstr(text, char(13), char(10), .)
save `expected'
capture noisily {
    use `original', clear
    cexport excel using "`exported'.xlsx", replace
    import excel using "`exported'.xlsx", clear
    rename A text
    cf _all using `expected'
}
if _rc test_fail "cexport excel control characters and _x escapes read back as native's" "r(`=_rc')"
else test_pass "cexport excel control characters and _x escapes read back as native's"
capture noisily {
    cimport excel using "`native'.xlsx", clear
    rename A text
    cf _all using `expected'
}
if _rc test_fail "cimport excel reads native's control characters and _x escapes" "r(`=_rc')"
else test_pass "cimport excel reads native's control characters and _x escapes"

* The existing workbook's shared-string indices survive appends/updates.
capture noisily {
    use `original', clear
    cexport excel using "`exported'.xlsx", sheet(Sheet1, modify) cell(B1)
    import excel using "`exported'.xlsx", clear
    assert A==B
    rename A text
    drop B
    cf _all using `expected'
}
if _rc test_fail "cexport excel sheet modify keeps the shared-string indices" "r(`=_rc')"
else test_pass "cexport excel sheet modify keeps the shared-string indices"
erase "`exported'.xlsx"
erase "`native'.xlsx"
print_summary "xlsx text nodes"
global CTOOLS_TEST_COMPLETE "checks"
