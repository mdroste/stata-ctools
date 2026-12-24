do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/cstatsby_helpers.do"

* every dataset below is drawn from this seed
set seed 20261218

capture program drop _csb_edata
program define _csb_edata
    clear
    set obs 400
    gen long id = _n
    gen int g = ceil(_n / 40)
    gen str2 s = cond(mod(_n, 3), "a", "b")
    gen double x = rnormal()
    gen double y = x + rnormal()
    gen double w = runiform()
    gen str3 t = "abc"
    gen int N = 1
end

_csb_edata
quietly {
    * statsby's parsing and checks, with its messages and return codes
    noisily _csb_error "pweights" : _b, by(g) clear : regress y x [pw=w]
    noisily _csb_error "pweights given to statsby" : _b [pw=w], by(g) clear : regress y x
    noisily _csb_error "clear and saving()" : _b, by(g) clear saving(x) : regress y x
    noisily _csb_error "an unknown option" : _b, by(g) clear foo : regress y x
    noisily _csb_error "by() misspecified" : _b, by(g, mis foo) clear : regress y x
    noisily _csb_error "by() with a misspelled missing" : _b, by(g, mi) clear : regress y x
    noisily _csb_error "a by() variable that does not exist" : _b, by(nothere) clear : regress y x
    noisily _csb_error "dots(-1)" : _b, by(g) clear dots(-1) : regress y x
    noisily _csb_error "dots() and nodots" : _b, by(g) clear dots(2) nodots : regress y x
    noisily _csb_error "statsby inside" : , by(g) clear : statsby, by(s) : summarize y
    noisily _csb_error "a svy command without force" : , by(g) clear : svy: mean y
    noisily _csb_error "an invalid if of the command" : , by(g) clear : summarize y if nothere > 0
    noisily _csb_error "an in range out of the data" : , by(g) clear : summarize y in 1/5000
    noisily _csb_error "a regressor that does not exist" : _b, by(g) clear : regress y nothere
    noisily _csb_error "a string regressor" : _b, by(g) clear : regress y t
    noisily _csb_error "_b of a term not in the model" : _b[nothere], by(g) clear : regress y x
    noisily _csb_error "_b with an r-class command" : _b, by(g) clear : summarize y
    noisily _csb_error "an equation regress does not have" : [eq1]_b, by(g) clear : regress y x
    noisily _csb_error "an expression without parentheses" : r(mean)+1, by(g) clear : summarize y
    noisily _csb_error "a name used twice" : a=r(mean) a=r(sd), by(g) clear : summarize y
    noisily _csb_error "a result named as a by() variable" : , by(N) clear : summarize y
    noisily _csb_error "summarize, detail with iweights" : , by(g) clear : summarize y [iw=w], detail
    noisily _csb_error "summarize, detail and meanonly" : , by(g) clear : summarize y, detail meanonly
    noisily _csb_error "count with weights" : , by(g) clear : count [fw=g]
    noisily _csb_error "level() with summarize" : , by(g) clear level(90) : summarize y
    noisily _csb_error "a negative aweight with summarize" : , by(g) clear : summarize y [aw=x]
    noisily _csb_error "a noninteger fweight" : , by(g) clear : summarize y [fw=w]
    noisily _csb_error "time-series operators without tsset" : , by(g) clear : summarize L.y
    noisily _csb_error "a command that does not exist" : , by(g) clear : notacommand y
    * total with a string by() variable: statsby cannot post the total row
    noisily _csb_error "total with a string key, fast route" : , by(s) total clear : summarize y
    noisily _csb_error "total with a string key, generic route" : _b, by(s) total clear : mean y
}

* the data changed and neither clear nor saving()
_csb_edata
quietly replace y = y + 1 in 1
quietly noisily _csb_error "changed data without clear" : , by(g) : summarize y

* cstatsby's own options
_csb_edata
test_error_match, stata_cmd(statsby _b, by(g) clear compat(foo) : regress y x) ///
    ctools_cmd(cstatsby _b, by(g) clear compat(foo) : regress y x) testname("compat(foo)")
test_error_match, stata_cmd(statsby _b, by(g) clear threads(-1) : regress y x) ///
    ctools_cmd(cstatsby _b, by(g) clear threads(-1) : regress y x) testname("threads(-1)")

* saving() to a file that exists, and into a folder that does not
_csb_edata
tempfile there
quietly save `"`there'"'
quietly noisily _csb_error "saving() to an existing file" : , by(g) saving(`"`there'"') : summarize y
quietly noisily _csb_error "saving() into a missing folder" : , by(g) saving("temp/cstatsby_no_such_folder/x") : summarize y

* No group at all: statsby replaces the data with its empty result dataset
* and then fails, r(198), making c(changed) nonzero. The same data must be
* left.
* With a command that fails on no observations statsby's first call runs on
* the whole dataset; it then fails as it numbers the groups, r(198), and
* leaves the data.
foreach route in fast generic forcedrop {
    _csb_edata
    local cmd summarize y if 0
    local opt
    if "`route'" == "generic" local cmd mean y if 0
    if "`route'" == "forcedrop" local opt forcedrop
    preserve
    capture statsby, by(g) clear `opt' : `cmd'
    local rc_ref = _rc
    _cc_meta
    local meta_ref `"`r(sig)'"'
    restore, preserve
    capture cstatsby, by(g) clear `opt' : `cmd'
    local rc_new = _rc
    _cc_meta
    local meta_new `"`r(sig)'"'
    restore
    if `rc_ref' != `rc_new' test_fail "no groups (`route')" "return codes `rc_ref' (statsby) and `rc_new' (cstatsby)"
    else if `"`meta_ref'"' != `"`meta_new'"' test_fail "no groups (`route')" `"left `meta_new' instead of `meta_ref'"'
    else test_pass "no groups (`route'), r(`rc_ref')"
}

* no observations at all: statsby fails, r(111), on a temporary variable it
* did not make (its message names that variable, so the return codes and the
* data left are compared)
clear
set obs 0
gen int g = .
gen double y = .
test_error_match, stata_cmd(statsby, by(g) clear : summarize y) ///
    ctools_cmd(cstatsby, by(g) clear : summarize y) testname("no observations, summarize")
test_error_match, stata_cmd(statsby r(mean), by(g) clear : ci means y) ///
    ctools_cmd(cstatsby r(mean), by(g) clear : ci means y) testname("no observations, ci means")
capture cstatsby, by(g) clear : summarize y
capture assert _N == 0 & c(k) == 2
if !_rc test_pass "no observations: the data left as they were"
else test_fail "no observations: the data left as they were" "N `=_N', k `=c(k)'"

* a command that changes the data in every group: cstatsby stops with its
* own message and leaves the data as the command's first call left them
capture program drop _csb_grow
program define _csb_grow, rclass
    syntax varlist(max=1)
    global CSB_GROW = $CSB_GROW + 1
    quietly generate byte grow$CSB_GROW = 1
    return scalar k = c(k)
end
_csb_edata
global CSB_GROW 0
capture cstatsby k=r(k), by(g) clear : _csb_grow y
if _rc == 459 test_pass "a command that adds variables: r(459)"
else test_fail "a command that adds variables" "r(`=_rc') instead of r(459)"
capture confirm variable grow1
local first_call = !_rc
capture confirm variable grow2
unab left : _all
if `first_call' & _rc test_pass "a command that adds variables: the first call's variable alone"
else test_fail "a command that adds variables" "variables left: `left'"
macro drop CSB_GROW

* a command that puts variables in other places, or drops one and fails, in
* one group: the later groups' data must not reach the wrong variables, so
* cstatsby stops. After the last group there is nothing left to misplace.
capture program drop _csb_move
program define _csb_move, rclass
    syntax varlist(max=1) [if] [in], at(integer) how(string)
    marksample touse
    quietly summarize g if `touse', meanonly
    if r(min) == `at' & r(max) == `at' {
        if "`how'" == "rebuild" {
            quietly generate double new = z
            drop z
            rename new z
        }
        if "`how'" == "dropfail" {
            drop z
            exit 498
        }
        if "`how'" == "tostring" {
            quietly generate str8 new = string(last)
            drop last
            rename new last
        }
        if "`how'" == "leave" {
            quietly generate byte extra = 1
            exit 498
        }
    }
    capture drop extra
    quietly summarize z if `touse'
    return scalar mz = r(mean)
    quietly summarize w if `touse'
    return scalar mw = r(mean)
end
_csb_edata
quietly generate double z = 100 + id
quietly generate double last = id
quietly replace w = -id
foreach how in rebuild dropfail tostring {
    preserve
    capture cstatsby mz=r(mz) mw=r(mw), by(g) clear : _csb_move y, at(2) how(`how')
    local rc = _rc
    capture confirm variable z
    if `rc' == 459 & !_rc & _N == 400 test_pass "a command that moves variables (`how'): r(459), data left"
    else test_fail "a command that moves variables (`how')" "r(`rc') instead of r(459), or the data changed"
    restore
}
_csb_pair "a command that moves variables in the last group" generic : mz=r(mz) mw=r(mw), by(g) clear double : _csb_move y, at(10) how(rebuild)
_csb_pair "a command that leaves a variable behind and fails" generic : mz=r(mz) mw=r(mw), by(g) clear double : _csb_move y, at(2) how(leave)

print_summary "cstatsby errors"
global CTOOLS_TEST_COMPLETE "checks"
