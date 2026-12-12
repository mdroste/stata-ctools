/* csplit under if/in selections gives split's variables, types and values
   and leaves the data in order; empty strings are refused, whitespace-only
   strings split as split does. */
do "tests/stata/lib/validate_setup.do"
local caller_version = c(version)
version 16
set seed 72391
set obs 20000
gen long id = _n
gen str8 g = "g" + string(mod(id,13))
gen double x = floor(id/13)
gen double y = 3*x + mod(id,13)
replace y = . if mod(id,5)==0
replace x = .a if mod(id,11)==0
replace g = "" if mod(id,31)==0
gen str80 text = cond(mod(id,7)==0,"", cond(mod(id,3)==0,"alpha", ///
    cond(mod(id,3)==1,"  alpha|beta  ","alpha||東京|tail")))
forvalues j=1/8 {
    gen double v`j' = rnormal()
    gen str24 s`j' = "unused payload" + string(mod(id,100))
}
foreach selection in "" "if mod(id,3)==0" "in 13/17000" ///
    "if mod(id,3)==1 in 13/17000" "if 0" "if missing(x)" {
    capture split text `selection', gen(expected) parse("|")
    local expected_rc=_rc
    capture csplit text `selection', gen(actual) parse("|")
    local actual_rc=_rc
    capture noisily {
        assert `actual_rc'==`expected_rc'
        if !`expected_rc' {
            unab expected_vars : expected*
            unab actual_vars : actual*
            local fields : word count `expected_vars'
            assert `fields'==`: word count `actual_vars''
            forvalues j=1/`fields' {
                assert actual`j'==expected`j'
                assert "`: type actual`j''"=="`: type expected`j''"
            }
        }
        assert id==_n
    }
    if _rc test_fail "split parity: [`selection']" "r(`=_rc')"
    else test_pass "split parity: [`selection']"
    capture drop actual*
    capture drop expected*
}
* Empty strings are excluded; whitespace-only strings are valid split inputs.
replace text=""
capture csplit text, gen(actual)
local rc=_rc
capture confirm variable actual1
if `rc'==2000 & _rc==111 test_pass "all-empty strings refused without output"
else test_fail "all-empty strings refused without output" "rc=`rc'"
replace text="   "
split text, gen(expected)
csplit text, gen(actual)
capture assert actual1==expected1
if _rc test_fail "whitespace-only strings split as split" "r(`=_rc')"
else test_pass "whitespace-only strings split as split"
drop expected* actual*

* No observations to split: empty strings, or none selected.
version `caller_version'
clear
set obs 2
gen str5 s=""
capture csplit s, gen(part)
if _rc==2000 test_pass "empty strings give no observations"
else test_fail "empty strings give no observations" "rc=`=_rc'"
replace s="abc"
capture csplit s if 0, gen(part)
if _rc==2000 test_pass "if 0 gives no observations"
else test_fail "if 0 gives no observations" "rc=`=_rc'"
print_summary "csplit selections"
global CTOOLS_TEST_COMPLETE "checks"
