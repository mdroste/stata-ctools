/* cgenerate with e(sample) set. Stata keeps e(sample) as a hidden variable, and
   cgenerate then creates the new variable another way (_cgenerate_create). The
   new variable, those created after the estimation, e() and its order must be
   what generate leaves, on every path (filled in one pass, evaluated and stored,
   generate itself, a failed statement, the last variable slot). */
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/esample_helpers.do"
set seed 20261224
global CTOOLS_EXACT on

capture program drop _cg_late
program define _cg_late
    clear
    set seed 20261224
    quietly set obs $CTOOLS_late_n
    generate long id = _n
    generate int g = ceil(_n / 7)
    generate double x = floor(runiform() * 97)
    generate str3 s = char(65 + mod(_n * 13, 26)) + string(mod(_n, 10))
    generate double y = x + rnormal()
    sort g id
    quietly regress y x if mod(id, 3) == 0
    estimates store m2
    quietly regress y x if mod(id, 3) & id > 5
    estimates store m1
    * (after the estimations: these stand behind the hidden variable)
    generate byte late1 = mod(id, 7)
    generate str9 late2 = "row " + string(mod(id, 1000))
    generate double late3 = -id
end

* the same data, e(sample), predictions and stored samples as generate leaves
foreach n in 300 150000 {
    global CTOOLS_late_n `n'
    if `n' < 100000 global CTOOLS_cgenerate_route c
    foreach spec in "double v = x * 2 + late3" "v = late1 if late3 < -20" "byte v = e(sample)" ///
        "v = late2 + s" "str4 v = late2" "double v = x - late3[_n-1]" "double v = sum(late1)" ///
        "double v = rnormal()" "v = 1" "double v = x + late1, before(late1)" "v = chi2(1, x)" {
        _ctools_esample_case, setup(_cg_late) native(generate `spec') ///
            ctools(cgenerate `spec') testname("variables after the estimation: `spec' N=`n'")
    }
    _ctools_esample_case, setup(_cg_late) native(by g: generate double v = late3 - x[1]) ///
        ctools(by g: cgenerate double v = late3 - x[1]) ///
        testname("variables after the estimation: by g N=`n'")
    global CTOOLS_cgenerate_route
}

* e() keeps its results in their order, the variables keep theirs, and
* several new variables in a row leave e(sample) as it was
capture program drop _cg_state
program define _cg_state
    args target
    foreach kind in scalars macros matrices functions {
        local names : e(`kind')
        local state "`state' `kind': `names'"
    }
    quietly count if e(sample)
    local state "`state' sample: `r(N)'"
    quietly count if e(sample) != (mod(id, 3) & id > 5)
    c_local `target' "`state' wrong: `r(N)' sorted: `: sortedby'"
end
global CTOOLS_late_n 5000
_cg_late
_cg_state before
global CTOOLS_cgenerate_route c
global CTOOLS_cgenerate_used
cgenerate double a = x + 1
cgenerate b = late2 + "!"
cgenerate byte c = late1 > 3
local used $CTOOLS_cgenerate_used
_cg_state after
unab names : *
if "`before'" == "`after'" & "`used'" == "c" & ///
    "`names'" == "id g x s y _est_m2 _est_m1 late1 late2 late3 a b c" test_pass "e() keeps its order over three statements"
else test_fail "e() keeps its order over three statements" "`used' `names': `before' | `after'"

* a statement that fails, or Break, after the variable is created
foreach fault in write break {
    foreach spec in "double v = x + 1" "v = late2 + s" {
        _cg_late
        _cg_state before
        local width = c(width)
        mata: st_updata(0)
        global CTOOLS_cgenerate_fault `fault'
        capture cgenerate `spec'
        local rc = _rc
        global CTOOLS_cgenerate_fault
        _cg_state after
        capture confirm new variable v
        if `rc' & !_rc & "`before'" == "`after'" & c(width) == `width' & !c(changed) ///
            test_pass "e(sample) after `fault': `spec'"
        else test_fail "e(sample) after `fault': `spec'" "r(`rc') changed `c(changed)' `before' | `after'"
    }
}

* The last variable slot can be used, and with none left the statement is an
* error (the hidden e(sample) takes a slot). generate needs a
* second slot for a string result without a type; cgenerate does not.
global CTOOLS_late_n 100
foreach left in 1 0 {
    foreach spec in "double v = x + 1" "v = late2 + s" {
        _cg_late
        local more = c(maxvar) - 1 - c(k) - `left'
        mata: (void) st_addvar(J(1, `more', "byte"), "m" :+ strofreal(1..`more'))
        _cg_state before
        mata: st_updata(0)
        capture cgenerate `spec'
        local rc = _rc
        local changed = c(changed)
        _cg_state after
        capture confirm variable v
        if `rc' == cond(`left', 0, 900) & (_rc == 0) == `left' & `changed' == `left' & "`before'" == "`after'" ///
            test_pass "`left' variable slots left: `spec'"
        else test_fail "`left' variable slots left: `spec'" "r(`rc'), changed `changed': `before' | `after'"
    }
}

macro drop CTOOLS_late_n
global CTOOLS_EXACT
clear
print_summary "cgenerate e(sample)"
global CTOOLS_TEST_COMPLETE "checks"
