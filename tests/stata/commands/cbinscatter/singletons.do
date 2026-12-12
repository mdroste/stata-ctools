* Singleton fit requirements differ from retaining singleton scatter points.
do "tests/stata/lib/validate_setup.do"
version 16
local reference : environment CTOOLS_TEST_REFERENCE_DIR
if `"`reference'"' != "" adopath ++ `"`reference'"'
clear
set obs 8
gen x=mod(_n,2)
gen y=_n
gen g=(_n==8)
* Without a fit both keep the singleton group's point (binscatter's saved
* bins, x and y by group, equal e(bindata)); a fit line needs two points in
* every group, so with lfit and qfit both stop with r(2001)
foreach line in none lfit qfit {
    local want = cond("`line'" == "none", 0, 2001)
    capture erase _cbs_sg.csv
    capture quietly binscatter y x, by(g) discrete linetype(`line') nodraw savedata(_cbs_sg) replace
    local expected_rc=_rc
    local bad
    if `expected_rc' != `want' local bad binscatter r(`expected_rc'), expected r(`want')
    if !`expected_rc' {
        preserve
        quietly import delimited _cbs_sg.csv, clear asdouble
        * (columns x_by1 x_by2 y_by1 y_by2: group, x, y rows, by group then x)
        quietly expand 2
        bysort x_by1 x_by2 y_by1 y_by2: gen byte _grp = _n
        gen double _x = cond(_grp == 1, x_by1, x_by2)
        gen double _y = cond(_grp == 1, y_by1, y_by2)
        quietly drop if missing(_x)
        sort _grp _x
        mkmat _grp _x _y, matrix(sg_ref)
        restore
    }
    capture erase _cbs_sg.csv
    capture erase _cbs_sg.do
    capture quietly cbinscatter y x, by(g) discrete linetype(`line') nograph
    if _rc != `expected_rc' local bad `bad' cbinscatter r(`=_rc') vs binscatter r(`expected_rc')
    else if !_rc {
        mata: _sg = st_matrix("e(bindata)"); _sg = _sg[selectindex(_sg[., 2] :!= .), (1, 3, 4)]
        mata: _sg = sort(_sg, (1, 2)); st_local("sgd", strofreal(rows(_sg) == rows(st_matrix("sg_ref")) ? mreldif(_sg, st_matrix("sg_ref")) : .))
        mata: mata drop _sg
        if !(`sgd' < 1e-12) local bad `bad' bins differ from binscatter's (`sgd')
    }
    if "`bad'" == "" test_pass "cbinscatter singleton by() group, linetype(`line'): binscatter's r(`want')"
    else test_fail "cbinscatter singleton by() group, linetype(`line'): binscatter's r(`want')" "`bad'"
}
capture matrix drop sg_ref
print_summary "cbinscatter_singletons"
    global CTOOLS_TEST_COMPLETE "checks"
