/* cwinsor after a failed call: outputs, in-place targets, existing targets
   and storage types are as they were before the call. Every test of the
   fault hook $CTOOLS_cwinsor_fault is here. */
do tests/stata/lib/validate_setup.do
* Destinations: by() string groups, if, replace; a later invalid target leaves
* no earlier output behind.
capture noisily {
    sysuse auto, clear
    gen str8 group = cond(foreign, "foreign", "domestic")
    clonevar price_before = price
    cwinsor price, suffix(_w) by(foreign group)
    assert price == price_before
    assert !missing(price_w)
    drop price_w
    order price, last
    cwinsor price if mpg > 20, suffix(_w)
    assert missing(price_w) if mpg <= 20
    cwinsor price, replace
    assert !missing(price)
    * A later invalid target cannot leave an earlier generated variable behind.
    drop price_w
    gen mpg_w = 1
    capture cwinsor price mpg, suffix(_w)
    assert _rc == 110
    capture confirm variable price_w
    assert _rc == 111
    assert mpg_w == 1
}
if _rc test_fail "S02 winsor destinations and rollback" "r(`=_rc')"
else test_pass "S02 winsor destinations and rollback"

* Rollback of failed calls
* A failed or interrupted cwinsor leaves the data as they were without a
* snapshot of the dataset; option snapshot preserves it instead and option
* fast undoes nothing (see tests/stata/lib/rollback_helpers.do). In place, the
* plugin keeps the original values of the observations it rewrites. The
* hook $CTOOLS_cwinsor_fault fails the call:
* outputs  with r(1) after suffix()/prefix() variables were created
* store    inside the plugin after half the observations were written,
* with the memory error it simulates, r(920)
* post     with r(1) after the targets were written, relabeled and recast
do "tests/stata/lib/rollback_helpers.do"

clear
set seed 1732
set obs 3000
gen long id = _n
gen int f2 = mod(_n * 7, 23) + 1
gen double y = rnormal() * 10
gen float x1 = rnormal()
gen int x2 = round(rnormal() * 100)
replace y = .a in 5
replace x1 = . in 7
gen byte keep = mod(_n, 9) != 0
gen byte cat = mod(_n, 3)
label define rb_cat 0 "zero" 1 "one" 2 "two"
label values cat rb_cat
label variable y "outcome"
label data "cwinsor rollback data"
note: dataset note
note y: note on y
char _dta[rb_char] dataset characteristic
char x1[rb_char] x1 characteristic
sort x2 id
tempfile rb_copy rb_out
save `rb_copy'

_ctools_rb_case, cmd(cwinsor y x1, cuts(5 95)) ///
    global(CTOOLS_cwinsor_fault) fault(post) testname("[rollback] in place after plugin")
_ctools_rb_case, cmd(cwinsor y x1, cuts(5 95)) ///
    global(CTOOLS_cwinsor_fault) fault(bounds) modes(default snapshot) testname("[rollback] in place between cutoff phases")
_ctools_rb_case, cmd(cwinsor y x1, cuts(5 95) suffix(_w)) ///
    global(CTOOLS_cwinsor_fault) fault(bounds) testname("[rollback] new outputs between cutoff phases")
_ctools_rb_case, cmd(cwinsor y x1, cuts(5 95)) ///
    global(CTOOLS_cwinsor_fault) fault(store) rc(920) testname("[rollback] multiple variables, deferred store fails")
_ctools_rb_case, cmd(cwinsor y x2 if keep, cuts(10 90) by(f2)) ///
    global(CTOOLS_cwinsor_fault) fault(post) testname("[rollback] in place by() if, sort variable")
_ctools_rb_case, cmd(cwinsor y x1 if keep, cuts(10 90) by(f2) replace) ///
    global(CTOOLS_cwinsor_fault) fault(store) rc(920) testname("[rollback] in place, store fails")
_ctools_rb_case, cmd(cwinsor x2, cuts(10 90)) ///
    global(CTOOLS_cwinsor_fault) fault(store) rc(920) testname("[rollback] one variable, store fails")
_ctools_rb_case, cmd(cwinsor y x2, cuts(5 95) trim) ///
    global(CTOOLS_cwinsor_fault) fault(post) testname("[rollback] in place trim after replace")
_ctools_rb_case, cmd(cwinsor y x2, cuts(5 95) suffix(_w)) ///
    global(CTOOLS_cwinsor_fault) fault(outputs) testname("[rollback] suffix outputs created")
_ctools_rb_case, cmd(cwinsor y x1 x2, cuts(5 95) by(f2) trim prefix(w_)) ///
    global(CTOOLS_cwinsor_fault) fault(post) testname("[rollback] prefix after recast")

* Options snapshot and fast give the default's results; together they are refused
foreach spec in "cuts(5 95) by(f2)" "cuts(5 95) trim" "cuts(5 95) suffix(_w)" {
    use `rb_copy', clear
    cwinsor y x1 x2, `spec'
    save `rb_out', replace
    foreach mode in snapshot fast {
        use `rb_copy', clear
        cwinsor y x1 x2, `spec' `mode'
        capture cf _all using `rb_out', all
        local rc = _rc
        quietly describe using `rb_out'
        if !`rc' & r(k) == c(k) & r(N) == _N test_pass "[rollback] option `mode' gives the default results (`spec')"
        else test_fail "[rollback] option `mode' gives the default results (`spec')" "results differ"
    }
}
use `rb_copy', clear
capture cwinsor y, cuts(5 95) snapshot fast
local rc = _rc
capture cf _all using `rb_copy', all
if `rc' == 198 & !_rc test_pass "[rollback] snapshot and fast together refused"
else test_fail "[rollback] snapshot and fast together refused" "rc=`rc', data changed=`=_rc!=0'"

* A failure after strict grouped replacement restores excluded rows too.
clear
set obs 4
gen double x = _n
gen byte g = 1
cwinsor x, suffix(_w)
clonevar original = x
global CTOOLS_cwinsor_fault post
capture cwinsor x in 1/3, compat(winsor2) by(g) replace cuts(25 75)
local rc = _rc
global CTOOLS_cwinsor_fault
capture assert `rc' == 1 & x == original
if _rc test_fail "strict grouped replacement rolls back excluded rows on failure" "rc=`rc'"
else test_pass "strict grouped replacement rolls back excluded rows on failure"

* A failure after the promotion restores the original storage and values.
clear
set obs 200
gen int x = _n
tempfile original
quietly save `original'
global CTOOLS_cwinsor_fault "post"
capture cwinsor x, replace
local rc = _rc
global CTOOLS_cwinsor_fault
capture noisily {
    assert `rc' == 1
    assert "`: type x'" == "int"
    cf _all using `original', all
}
if _rc test_fail "failure after promotion restores storage and values" "r(`=_rc')"
else test_pass "failure after promotion restores storage and values"

* All outputs belong to the wrapper transaction: direct-store errors must
* undo them (grouped by a string, new suffix() outputs, 20,000 rows).
local caller_version = c(version)
version 16
clear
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
gen byte vb=mod(id,103)
gen int vi=mod(id*37,20000)
replace vb=.z in 7
replace vi=.a in 9
replace v1=.a in 3
replace v2=.z in 4
label variable v1 "first source"
format v1 %15.4f
foreach fault in outputs store post {
    quietly datasignature
    local before `r(datasignature)'
    global CTOOLS_cwinsor_fault `fault'
    capture cwinsor v1 v2, by(g) suffix(_failure)
    local rc=_rc
    global CTOOLS_cwinsor_fault
    quietly datasignature
    if `rc'==cond("`fault'"=="store",920,1) & "`before'"=="`r(datasignature)'" test_pass "grouped suffix outputs undone after fault `fault'"
    else test_fail "grouped suffix outputs undone after fault `fault'" "rc=`rc'"
}
version `caller_version'

* An existing target replaced in place keeps its values, storage type,
* label and characteristics after a failure at each phase.
clear
set obs 20
gen double x = _n
gen byte x_w = 99
label variable x_w "original output"
char x_w[audit] "keep me"
format x_w %8.0g
foreach phase in outputs bounds store post {
    global CTOOLS_cwinsor_fault `phase'
    capture noisily cwinsor x, suffix(_w) replace
    local rc = _rc
    capture assert x_w == 99
    local bad = _rc
    if `rc' != 0 & !`bad' & "`: type x_w'" == "byte" & "`: variable label x_w'" == "original output" & "`: char x_w[audit]'" == "keep me" test_pass "ASTRA-34 `phase' restores existing target"
    else test_fail "ASTRA-34 `phase' restores existing target" "data or metadata changed"
    drop x_w
    gen byte x_w = 99
    label variable x_w "original output"
    char x_w[audit] "keep me"
}
* Right after the plugin wrote the winsorized values
clear
set obs 100
gen double x = _n
gen byte g = mod(_n, 2)
gen double original = x
foreach by in "" "by(g)" {
    global CTOOLS_cwinsor_fault stored
    capture cwinsor x, cuts(20 80) `by' replace
    local rc = _rc
    global CTOOLS_cwinsor_fault
    capture assert `rc' == 1 & x == original
    if _rc test_fail "in place, stopped right after the plugin call `by'" "rc=`rc'"
    else test_pass "in place, stopped right after the plugin call `by'"
}
macro drop CTOOLS_cwinsor_fault
print_summary "cwinsor rollback"
global CTOOLS_TEST_COMPLETE "checks"
