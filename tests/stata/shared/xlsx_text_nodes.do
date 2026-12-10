* Regression coverage for audit A01-A29. Run from the repository root.
version 16
clear all
set more off
set seed 9854
adopath ++ build
local candidate : environment CTOOLS_TEST_PLUGIN_DIR
if `"`candidate'"' != "" adopath ++ `"`candidate'"'
args fixtures
if `"`fixtures'"' == "" local fixtures "tests/data/oct22"
* A08/A09: XML text nodes and OOXML strings, native interchange both ways.
foreach textcase in cdata comment shared_cdata shared_comment escaped {
    cimport excel "`fixtures'/`textcase'.xlsx", clear
    if inlist("`textcase'","cdata","shared_cdata") assert A=="customer & name"
    if inlist("`textcase'","comment","shared_comment") assert A=="beforeafter"
    if "`textcase'"=="escaped" assert A=="a_x000D_b"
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
assert inlist(A[2], "a"+char(13)+"b", "a"+char(10)+"b")
local normalize = A[2] == "a"+char(10)+"b"
use `original', clear
if `normalize' quietly replace text = subinstr(text, char(13), char(10), .)
save `expected'
use `original', clear
cexport excel using "`exported'.xlsx", replace
import excel using "`exported'.xlsx", clear
rename A text
cf _all using `expected'
cimport excel using "`native'.xlsx", clear
rename A text
cf _all using `expected'

* The existing workbook's shared-string indices survive appends/updates.
use `original', clear
cexport excel using "`exported'.xlsx", sheet(Sheet1, modify) cell(B1)
import excel using "`exported'.xlsx", clear
assert A==B
rename A text
drop B
cf _all using `expected'
erase "`exported'.xlsx"
erase "`native'.xlsx"
    global CTOOLS_TEST_COMPLETE "asserts"
