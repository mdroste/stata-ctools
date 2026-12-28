* Comprehensive validation tests for cbinscatter
* Tests all options: nquantiles, discrete, controls, absorb, by, method(binsreg),
* linetype, weights, savedata
* VERIFICATION: Tests compare e() results and check consistency with binscatter
* and binsreg where applicable

* Load setup (works from project root or tests dir)
do "tests/stata/lib/validate_setup.do"

* _cbin_csvcmp(): binscatter's saved CSV against e(bindata), for _cbin_check
capture mata: mata drop _cbin_csvcmp()
mata:
string scalar _cbin_csvcmp(string scalar f, string scalar xn, string scalar yn)
{
    string colvector L
    string rowvector h, r
    string matrix B
    real matrix C, K
    real scalar i, g, G, xi, yi, nb
    string scalar bad, cx, cy
    L = cat(f)
    h = ustrsplit(L[1], ",")
    if (anyof(h, xn)) G = 0
    else {
        G = 0
        while (anyof(h, xn + "_by" + strofreal(G + 1))) G++
        if (G == 0) return("no column " + xn + " in the CSV")
    }
    B = J(0, 3, "")
    for (g = 1; g <= max((G, 1)); g++) {
        xi = selectindex(h :== (G ? xn + "_by" + strofreal(g) : xn))
        yi = selectindex(h :== (G ? yn + "_by" + strofreal(g) : yn))
        if (length(xi) != 1 | length(yi) != 1) return("columns of group " + strofreal(g))
        for (i = 2; i <= rows(L); i++) {
            if (strtrim(L[i]) == "") continue
            r = ustrsplit(L[i], ",")
            if (r[xi] == "." | r[xi] == "") continue
            B = B \ (strofreal(g), r[xi], r[yi])
        }
    }
    C = st_matrix("e(bindata)")
    C = C[selectindex(C[., 2] :!= .), (1, 3, 4)]
    if (rows(C) != rows(B)) return("rows binscatter " + strofreal(rows(B)) + ", cbinscatter " + strofreal(rows(C)))
    K = strtoreal(B[., 1..2])
    B = B[order(K, (1, 2)), .]
    C = sort(C, (1, 2))
    bad = ""
    nb = 0
    for (i = 1; i <= rows(C); i++) {
        cx = strtrim(strofreal(C[i, 2], "%10.0g"))
        cy = strtrim(strofreal(C[i, 3], "%10.0g"))
        if (strtoreal(B[i, 1]) != C[i, 1] | cx != B[i, 2] | cy != B[i, 3]) {
            nb++
            if (nb <= 3) bad = bad + " [g" + B[i, 1] + " " + B[i, 2] + "," + B[i, 3] + " vs g" + strofreal(C[i, 1]) + " " + cx + "," + cy + "]"
        }
    }
    if (nb) bad = strofreal(nb) + " bins differ:" + bad
    return(bad)
}
end

quietly {

noi di as text "Running validation tests for cbinscatter..."

* Plugin check
sysuse auto, clear
capture cbinscatter price mpg, nograph
if _rc != 0 {
    test_fail "cbinscatter plugin load" "returned error `=_rc'"
    exit 1
}
test_pass "cbinscatter plugin loads and runs"

* Helper: compare_binscatter_bins
*   Runs binscatter and cbinscatter, compares bin X and Y values.
*   Arguments:
*     bs_cmd   - full binscatter command (must include savedata(_bs_test) replace)
*     cb_cmd   - full cbinscatter command (must include nograph)
*     nbins    - number of bins requested
*     yvar     - y variable name (for renaming CSV columns)
*     xvar     - x variable name (for renaming CSV columns)
*     testname - test label
*     minsf    - minimum significant figures (default $DEFAULT_SIGFIGS)
capture program drop compare_binscatter_bins
program define compare_binscatter_bins
    syntax, bs_cmd(string asis) cb_cmd(string asis) nbins(integer) yvar(string) xvar(string) testname(string) [minsf(real $DEFAULT_SIGFIGS)]

    local min_sigfigs = `minsf'

    * Run binscatter and extract bin data from CSV
    preserve
    quietly `bs_cmd'
    import delimited _bs_test.csv, clear asdouble
    rename `xvar' bs_x
    rename `yvar' bs_y
    sort bs_x
    mkmat bs_x bs_y, mat(_bs_data)
    local bs_nbins = _N
    restore

    * Run cbinscatter
    `cb_cmd'
    mat _cb_data = e(bindata)

    * Count non-missing cbinscatter bins
    local cb_nbins = 0
    local nrows = rowsof(_cb_data)
    forval r = 1/`nrows' {
        if _cb_data[`r', 2] != . {
            local cb_nbins = `cb_nbins' + 1
        }
    }

    * Check bin counts match before comparing values
    if `bs_nbins' != `cb_nbins' {
        test_fail "binscatter X: `testname'" "bin count mismatch: binscatter=`bs_nbins' cbinscatter=`cb_nbins'"
        test_fail "binscatter Y: `testname'" "bin count mismatch"
        cap erase _bs_test.csv
        cap erase _bs_test.do
        mat drop _bs_data _cb_data
        exit
    }

    * Direct comparison
    local min_sf_x = 15
    forval i = 1/`bs_nbins' {
        local val1 = _bs_data[`i', 1]
        local val2 = _cb_data[`i', 3]
        sigfigs `val1' `val2'
        local sf = r(sigfigs)
        if `sf' < `min_sf_x' {
            local min_sf_x = `sf'
        }
    }

    if `min_sf_x' >= `min_sigfigs' {
        test_pass "binscatter X: `testname'"
    }
    else {
        local sf_fmt : display %4.1f `min_sf_x'
        test_fail "binscatter X: `testname'" "sigfigs=`sf_fmt', need `min_sigfigs'"
    }

    * Compare Y values
    local min_sf_y = 15
    forval i = 1/`bs_nbins' {
        local val1 = _bs_data[`i', 2]
        local val2 = _cb_data[`i', 4]
        sigfigs `val1' `val2'
        local sf = r(sigfigs)
        if `sf' < `min_sf_y' {
            local min_sf_y = `sf'
        }
    }

    if `min_sf_y' >= `min_sigfigs' {
        test_pass "binscatter Y: `testname'"
    }
    else {
        local sf_fmt : display %4.1f `min_sf_y'
        test_fail "binscatter Y: `testname'" "sigfigs=`sf_fmt', need `min_sigfigs'"
    }

    cap erase _bs_test.csv
    cap erase _bs_test.do
    mat drop _bs_data _cb_data
end

* One row of the binscatter comparison table: "y x [weight] [if]", the
* options both commands take, the number of bins and the test label
capture program drop _cbin_bs
program define _cbin_bs
    args spec opts nbins testname
    local y : word 1 of `spec'
    local x : word 2 of `spec'
    compare_binscatter_bins, bs_cmd(binscatter `spec', `opts' savedata(_bs_test) replace) ///
        cb_cmd(cbinscatter `spec', `opts' nograph) nbins(`nbins') yvar(`y') xvar(`x') ///
        testname(`"`testname'"')
end

* One check against binscatter: "y x [weight] [if]" with the options both
* commands take; cond() (evaluated after cbinscatter) must hold too.
* binscatter's saved CSV holds its bins (columns <x> <y>, or <x>_by<g>
* <y>_by<g> for each by-group) as file write prints them, %10.0g. Every
* bin of e(bindata), printed the same way, must be that text exactly (the
* group, then x, in order), and e(N) must be binscatter's. bsopts() go to
* binscatter only, ctopts() to cbinscatter only, bsspec() replaces spec()
* for binscatter. binscatter runs under set type double: its residuals
* (predict) are then doubles, not floats.
capture program drop _cbin_check
program define _cbin_check
    syntax, spec(string asis) name(string) [opts(string asis) bsopts(string asis) ctopts(string asis) ///
        bsspec(string asis) cond(string asis)]
    local y : word 1 of `spec'
    local x : word 2 of `spec'
    if `"`bsspec'"' == "" local bsspec `spec'
    capture erase _bs_test.csv
    capture erase _bs_test.do
    preserve
    local type0 = c(type)
    set type double
    capture quietly binscatter `bsspec', `opts' `bsopts' savedata(_bs_test) replace nodraw
    local rcb = _rc
    set type `type0'
    local bsN = e(N)
    restore
    if `rcb' {
        test_fail "`name'" "binscatter rc=`rcb'"
        exit
    }
    capture quietly cbinscatter `spec', `opts' `ctopts' nograph
    if _rc {
        test_fail "`name'" "cbinscatter rc=`=_rc'"
        capture erase _bs_test.csv
        capture erase _bs_test.do
        exit
    }
    local diffs
    if e(N) != `bsN' local diffs "N `=e(N)' vs binscatter `bsN'"
    if `"`cond'"' != "" {
        if !(`cond') local diffs `"`diffs' cond `cond' false"'
    }
    mata: st_local("bins", _cbin_csvcmp("_bs_test.csv", "`x'", "`y'"))
    if `"`bins'"' != "" local diffs `"`diffs' `bins'"'
    capture erase _bs_test.csv
    capture erase _bs_test.do
    if `"`diffs'"' == "" test_pass "`name'"
    else test_fail "`name'" `"`=strtrim(`"`diffs'"')'"'
end

* The fit line's coefficients, e(coefs) (constant first, then rising
* powers, missing past the degree) against binscatter's e(y1_coefs)
* (falling powers, constant last) with linetype(lfit) or (qfit), or against
* regress on the cubic polynomial (ref(cubic)); lt() is cbinscatter's
* linetype() (none: the default)
capture program drop _cbin_coefs
program define _cbin_coefs
    syntax, spec(string asis) ref(string) name(string) [lt(string) opts(string asis)]
    local y : word 1 of `spec'
    local x : word 2 of `spec'
    if "`ref'" == "cubic" {
        capture quietly regress `y' c.`x'##c.`x'##c.`x'
        local rcr = _rc
        if !`rcr' mata: _bc = st_matrix("e(b)"); _bc = (_bc[4], _bc[1..3])
    }
    else {
        gettoken bcmd blt : ref
        * (double residuals in binscatter's fit)
        local type0 = c(type)
        set type double
        capture quietly binscatter `spec', linetype(`=strtrim("`blt'")') nodraw `opts'
        local rcr = _rc
        set type `type0'
        if !`rcr' mata: _bc = st_matrix("e(y1_coefs)"); _bc = _bc[cols(_bc)..1]
    }
    if `rcr' {
        test_fail "`name'" "reference rc=`rcr'"
        exit
    }
    local ltopt = cond("`lt'" == "", "", "linetype(`lt')")
    capture quietly cbinscatter `spec', `ltopt' nograph `opts'
    if _rc {
        test_fail "`name'" "cbinscatter rc=`=_rc'"
        mata: mata drop _bc
        exit
    }
    capture confirm matrix e(coefs)
    if _rc {
        test_fail "`name'" "e(coefs) not found"
        mata: mata drop _bc
        exit
    }
    mata: _cc = st_matrix("e(coefs)"); st_local("cdiff", strofreal(cols(_cc) >= cols(_bc) ? ///
        mreldif(_cc[1..cols(_bc)], _bc) + (cols(_cc) > cols(_bc) ? sum(_cc[(cols(_bc) + 1)..cols(_cc)] :!= .) : 0) : .))
    mata: mata drop _bc _cc
    if `cdiff' < 1e-10 test_pass "`name'"
    else test_fail "`name'" "reldif from the reference's coefficients `cdiff' (tolerance 1e-10)"
end

* SECTION 2: Basic functionality

* Simple two-variable scatter
sysuse auto, clear
_cbin_check, spec(price mpg) cond(e(N) == 74 & e(nquantiles) == 20) name("basic scatter (default 20 bins)")

* e(bindata) holds binscatter's bins; e(coefs) the linear fit, binscatter's
* e(y1_coefs) (its intercept and slope)
sysuse auto, clear
_cbin_check, spec(price mpg) name("e(bindata) matrix populated")
_cbin_coefs, spec(price mpg) ref(binscatter lfit) name("e(coefs) matrix populated (linear fit)")

* Compare actual bin X/Y values against binscatter
_cbin_bs "price mpg" "nquantiles(20)" 20 "basic 20 bins"

* SECTION 3: nquantiles option

foreach q in 10 50 5 {
    sysuse auto, clear
    _cbin_check, spec(price mpg) opts(nquantiles(`q')) cond(e(nquantiles) == `q') name("nquantiles(`q')")
}

* Compare actual bin X/Y values for different nquantiles
_cbin_bs "price mpg" "nquantiles(5)" 5 "nquantiles(5)"
_cbin_bs "price mpg" "nquantiles(10)" 10 "nquantiles(10)"

* nquantiles(50) on larger dataset (auto has only 21 unique mpg values)
clear
set seed 12345
set obs 2000
gen x = rnormal()
gen y = 2*x + rnormal()
* CSV serialization in binscatter uses a limited-width numeric format.
* Near-zero means lose significant digits there. Use its actual bin IDs
* and double-precision Stata means to test the numerical result instead.
tempvar reference_bin xtile_bin
tempname reference_x reference_y candidate_x candidate_y
binscatter y x, nquantiles(50) genxq(`reference_bin')
xtile `xtile_bin' = x, nq(50)
assert `reference_bin' == `xtile_bin'
test_pass "binscatter nquantiles(50): assignments match xtile"
preserve
recast double x y
collapse (mean) x y, by(`reference_bin')
mkmat x, matrix(`reference_x')
mkmat y, matrix(`reference_y')
restore
cbinscatter y x, nquantiles(50) nograph
matrix `candidate_x' = e(bindata)[1...,3]
matrix `candidate_y' = e(bindata)[1...,4]
assert_matrix_equal `reference_x' `candidate_x' $DEFAULT_SIGFIGS "binscatter X: nquantiles(50)"
assert_matrix_equal `reference_y' `candidate_y' $DEFAULT_SIGFIGS "binscatter Y: nquantiles(50)"

* Test invalid nquantiles (should error)
sysuse auto, clear
test_error_match, stata_cmd(binscatter price mpg, nquantiles(1) nodraw) ///
    ctools_cmd(cbinscatter price mpg, nquantiles(1) nograph) testname("nquantiles(1) rejected")

* SECTION 4: discrete option

* Create discrete x variable
sysuse auto, clear
count if !missing(price, rep78)
local expected_N = r(N)
_cbin_check, spec(price rep78) opts(discrete) cond(e(N) == `expected_N') ///
    name("discrete with rep78 (5 values)")

* Discrete with few unique values
clear
set seed 12345
set obs 1000
gen x = runiformint(1, 10)
gen y = 2*x + rnormal()
cbinscatter y x, discrete nograph

* Should have ~10 bins (one per unique x value)
tempname binmat
matrix `binmat' = e(bindata)
local num_bins = 0
local nrows = rowsof(`binmat')
forval r = 1/`nrows' {
    if `binmat'[`r', 2] != . {
        local num_bins = `num_bins' + 1
    }
}
if `num_bins' == 10 test_pass "discrete creates one bin per unique value"
else test_fail "discrete creates one bin per unique value" "got `num_bins' bins, expected 10"

* Compare discrete bin X/Y values against binscatter (the data above)
_cbin_bs "y x" "discrete" 10 "discrete 10 values"

sysuse auto, clear
_cbin_bs "price rep78" "discrete" 5 "discrete rep78"

* Without option discrete, binscatter bins an x with at most nquantiles
* distinct values one bin per value (pooled count; each by-group's own
* values), weighted or not. rep78 has 5 values with uneven frequencies.

* Bins of every by-group, from binscatter's saved CSV (columns
* <x>_by<g>, <y>_by<g>) and from e(bindata), compared row by row
capture program drop _cbin_by_compare
program define _cbin_by_compare
    syntax, bs_cmd(string asis) cb_cmd(string asis) yvar(name) xvar(name) ///
        ngroups(integer) testname(string)
    preserve
    quietly `bs_cmd'
    quietly import delimited _bs_test.csv, clear asdouble
    tempfile wide long
    quietly save `wide'
    forvalues g = 1/`ngroups' {
        quietly use `wide', clear
        keep `xvar'_by`g' `yvar'_by`g'
        rename (`xvar'_by`g' `yvar'_by`g') (bs_x bs_y)
        quietly drop if missing(bs_x)
        gen int bs_g = `g'
        if `g' > 1 quietly append using `long'
        quietly save `long', replace
    }
    sort bs_g bs_x
    mkmat bs_g bs_x bs_y, mat(_bs_data)
    restore
    `cb_cmd'
    mata: _cb = st_matrix("e(bindata)"); _cb = _cb[selectindex(_cb[., 2] :!= .), (1, 3, 4)]
    mata: _cb = sort(_cb, (1, 2)); st_matrix("_cb_data", _cb)
    mata: mata drop _cb
    local ok = rowsof(_bs_data) == rowsof(_cb_data)
    local min_sf = 15
    if `ok' {
        forvalues r = 1/`=rowsof(_bs_data)' {
            if _bs_data[`r', 1] != _cb_data[`r', 1] local ok 0
            forvalues c = 2/3 {
                sigfigs `=_bs_data[`r', `c']' `=_cb_data[`r', `c']'
                local min_sf = min(`min_sf', r(sigfigs))
            }
        }
    }
    if `ok' & `min_sf' >= $DEFAULT_SIGFIGS test_pass "`testname'"
    else test_fail "`testname'" "rows binscatter=`=rowsof(_bs_data)' cbinscatter=`=rowsof(_cb_data)', min sigfigs=`min_sf'"
    capture erase _bs_test.csv
    capture erase _bs_test.do
    matrix drop _bs_data _cb_data
end

sysuse auto, clear
gen int fw = 1 + mod(_n, 4)
_cbin_bs "price rep78" "" 5 "automatic discrete rep78"
_cbin_bs "price rep78 [aw=weight]" "" 5 "automatic discrete rep78, aweights"
_cbin_bs "price rep78 [fw=fw]" "" 5 "automatic discrete rep78, fweights"
_cbin_bs "price rep78" "nquantiles(5)" 5 "automatic discrete rep78, nquantiles(5)"
_cbin_by_compare, bs_cmd(binscatter price rep78, by(foreign) savedata(_bs_test) replace) ///
    cb_cmd(cbinscatter price rep78, by(foreign) nograph) ///
    yvar(price) xvar(rep78) ngroups(2) testname("automatic discrete rep78, by(foreign)")
_cbin_by_compare, bs_cmd(binscatter price rep78 [aw=weight], by(foreign) savedata(_bs_test) replace) ///
    cb_cmd(cbinscatter price rep78 [aw=weight], by(foreign) nograph) ///
    yvar(price) xvar(rep78) ngroups(2) testname("automatic discrete rep78, by(foreign) aweights")
* Ten values: discrete with nquantiles(10), quantile bins with nquantiles(9)
clear
set seed 4021
set obs 600
gen double x = cond(runiform() < .4, 1, runiformint(2, 10))
gen double y = x + rnormal()
gen byte g = runiform() < .5
_cbin_bs "y x" "nquantiles(10)" 10 "automatic discrete at nquantiles = distinct values"
_cbin_bs "y x" "nquantiles(9)" 9 "quantile bins at nquantiles < distinct values"
_cbin_by_compare, bs_cmd(binscatter y x, by(g) savedata(_bs_test) replace) ///
    cb_cmd(cbinscatter y x, by(g) nograph) ///
    yvar(y) xvar(x) ngroups(2) testname("automatic discrete 10 values, by()")

* SECTION 5: controls option

sysuse auto, clear
_cbin_check, spec(price mpg) opts(controls(weight)) cond(e(controls) == "weight") name("controls(weight)")

sysuse auto, clear
_cbin_check, spec(price mpg) opts(controls(weight length)) cond(e(controls) == "weight length") ///
    name("controls(weight length)")

* Many controls
sysuse auto, clear
_cbin_check, spec(price mpg) opts(controls(weight length turn displacement)) cond(e(N) == 74) ///
    name("controls (4 variables)")

* Compare bin X/Y values with controls against binscatter
_cbin_bs "price mpg" "controls(weight) nquantiles(10)" 10 "controls(weight) values"
_cbin_bs "price mpg" "controls(weight length) nquantiles(10)" 10 "controls(weight length) values"
_cbin_bs "price mpg" "controls(weight length turn displacement) nquantiles(10)" 10 "controls(4 vars) values"

* SECTION 6: absorb option

sysuse auto, clear
_cbin_check, spec(price mpg) opts(absorb(foreign)) cond(e(absorb) == "foreign") name("absorb(foreign)")

* Two effects (binscatter takes one): binscatter's method by hand, the
* residuals of reghdfe on both effects plus the sample mean, binned at
* xtile's quantiles of the residualized x
sysuse auto, clear
preserve
quietly keep if !missing(price, mpg, foreign, rep78)
foreach v in price mpg {
    quietly reghdfe `v', absorb(foreign rep78) residuals(_r_`v') keepsingletons
    quietly summarize `v', meanonly
    quietly replace _r_`v' = _r_`v' + r(mean)
}
xtile _r_q = _r_mpg, nquantiles(20)
collapse (mean) _r_mpg _r_price, by(_r_q)
mkmat _r_mpg _r_price, matrix(_ab2_ref)
restore
capture quietly cbinscatter price mpg, absorb(foreign rep78) nograph
if _rc test_fail "absorb(foreign rep78)" "rc=`=_rc'"
else {
    mata: _cb = st_matrix("e(bindata)"); _cb = _cb[selectindex(_cb[., 2] :!= .), (3, 4)]
    mata: _rf = st_matrix("_ab2_ref"); st_local("abd", strofreal(rows(_cb) == rows(_rf) ? mreldif(_cb, _rf) : .))
    mata: mata drop _cb _rf
    if "`e(absorb)'" == "foreign rep78" & `abd' < 1e-7 test_pass "absorb(foreign rep78)"
    else test_fail "absorb(foreign rep78)" "e(absorb)=`e(absorb)', bins reldif from the residualized reference `abd'"
}
capture matrix drop _ab2_ref

* Absorb with controls
sysuse auto, clear
_cbin_check, spec(price mpg) opts(controls(weight) absorb(foreign)) ///
    cond(e(controls) == "weight" & e(absorb) == "foreign") name("controls + absorb")

* Compare bin X/Y values with absorb against binscatter
* Note: binscatter only supports single absorb variable
_cbin_bs "price mpg" "absorb(foreign) nquantiles(10)" 10 "absorb(foreign) values"
_cbin_bs "price mpg" "controls(weight) absorb(foreign) nquantiles(10)" 10 "controls + absorb values"

* SECTION 7: by() option

sysuse auto, clear
_cbin_check, spec(price mpg) opts(by(foreign)) cond(e(num_groups) == 2) name("by(foreign) creates 2 groups")

* by with more groups (rep78 has five values; its missing rows are left out)
sysuse auto, clear
_cbin_check, spec(price mpg) opts(by(rep78)) cond(e(num_groups) == 5) name("by(rep78) creates multiple groups")

* by with controls
sysuse auto, clear
_cbin_check, spec(price mpg) opts(controls(weight) by(foreign)) ///
    cond(e(num_groups) == 2 & e(controls) == "weight") name("by + controls")

* by with absorb
sysuse auto, clear
_cbin_check, spec(price mpg) opts(absorb(rep78) by(foreign)) ///
    cond(e(num_groups) == 2 & e(absorb) == "rep78") name("by + absorb")

* SECTION 8: method(binsreg) option
* Compares actual bin X and Y coordinates between cbinscatter method(binsreg)
* and binsreg.ado. Uses price as X (continuous, 73 unique values in auto).
* Compare at the standard significant-figure threshold on identical bins.
* The reference adapter below uses explicit knots between xtile groups to
* avoid binsreg's cutpoint-to-macro rounding, double storage for saved dots,
* and keepsingletons to match cbinscatter's estimation and centering sample.

* Check if binsreg is installed
capture which binsreg
local binsreg_installed = (_rc == 0)

if `binsreg_installed' {

    * Compare the same partition at full precision using binsreg's public options.
    * Its default helper rounds cutpoints through local macros; mid-gap knots
    * preserve xtile's partition. Assert that equality before fitting anything.
    * For degree-zero dots, moving knots inside empty gaps also preserves the
    * fitted model. This adapter is deliberately restricted to dots(0 0).
    * cbinscatter keeps FE singletons and centers over the full eligible sample;
    * reghdfe's default drops them and can shift every adjusted bin vertically.
    capture program drop ctools_binsreg_reference
    program define ctools_binsreg_reference
        syntax varlist(min=2 numeric) [if] [in] [aw fw pw], ///
            NBINS(integer) DOTS(numlist integer min=2 max=2) [ABSorb(varlist) *]
        assert "`dots'" == "0 0"
        marksample touse
        if "`absorb'" != "" markout `touse' `absorb'
        local x : word 2 of `varlist'
        local wt ""
        if "`weight'" != "" local wt "[`weight'`exp']"
        tempvar q refq
        tempname bounds knots
        quietly xtile `q' = `x' if `touse' `wt', nq(`nbins')
        preserve
        quietly keep if `touse'
        quietly collapse (min) lo=`x' (max) hi=`x', by(`q')
        assert _N == `nbins'
        mkmat lo hi, matrix(`bounds')
        restore
        matrix `knots' = J(`nbins'+1, 1, .)
        matrix `knots'[1,1] = `bounds'[1,1]
        matrix `knots'[`nbins'+1,1] = `bounds'[`nbins',2]
        local positions ""
        forvalues b = 2/`nbins' {
            matrix `knots'[`b',1] = `bounds'[`b'-1,2]/2 + `bounds'[`b',1]/2
            local cut : display %24.17g `knots'[`b',1]
            local positions "`positions' `cut'"
        }
        quietly gen long `refq' = .
        quietly binsreg_irecode `x' if `touse', knotmat(`knots') binid(`refq')
        assert `refq' == `q' if `touse'
        local absopt ""
        if "`absorb'" != "" local absopt "absorb(`absorb') reghdfeopt(keepsingletons tolerance(1e-12))"
        * binsreg creates its saved dot variables using Stata's default type.
        * Restore the caller's setting even when the reference command fails.
        local oldtype "`c(type)'"
        set type double
        capture noisily binsreg `varlist' if `touse' `wt', ///
            dots(`dots') binspos(`positions') `absopt' `options'
        local rc = _rc
        set type `oldtype'
        exit `rc'
    end

    * Helper: compare_binsreg_bins
    *   Runs binsreg and cbinscatter, compares bin X and Y values.
    *   Arguments:
    *     binsreg_cmd  - full binsreg command (must include savedata(_binsreg_test) replace)
    *     cbins_cmd    - full cbinscatter command (must include method(binsreg) nograph)
    *     nbins        - number of bins requested
    *     testname     - test label
    capture program drop compare_binsreg_bins
    program define compare_binsreg_bins
        syntax, binsreg_cmd(string asis) cbins_cmd(string asis) nbins(integer) testname(string) [minsf(real $DEFAULT_SIGFIGS)]

        local min_sigfigs = `minsf'

        * Run binsreg and extract bin coordinates
        preserve
        gettoken refcommand refargs : binsreg_cmd
        assert "`refcommand'" == "binsreg"
        capture erase _binsreg_test.dta
        quietly ctools_binsreg_reference `refargs'
        use _binsreg_test, clear
        mkmat dots_fit, mat(_br_y)
        mkmat dots_x, mat(_br_x)
        local br_nbins = _N
        restore

        * Run cbinscatter
        `cbins_cmd'
        mat _cb = e(bindata)

        * Count non-missing cbinscatter bins
        local cb_nbins = 0
        local nrows = rowsof(_cb)
        forval r = 1/`nrows' {
            if _cb[`r', 2] != . {
                local cb_nbins = `cb_nbins' + 1
            }
        }

        * Check bin counts match before comparing values
        if `br_nbins' != `cb_nbins' {
            test_fail "binsreg X: `testname'" "bin count mismatch: binsreg=`br_nbins' cbinscatter=`cb_nbins'"
            test_fail "binsreg Y: `testname'" "bin count mismatch: binsreg=`br_nbins' cbinscatter=`cb_nbins'"
            cap erase _binsreg_test.dta
            mat drop _br_y _br_x _cb
            exit
        }

        * Compare X values (bin centers)
        local min_sf_x = 15
        forval i = 1/`br_nbins' {
            local val1 = _br_x[`i', 1]
            local val2 = _cb[`i', 3]
            sigfigs `val1' `val2'
            local sf = r(sigfigs)
            if `sf' < `min_sf_x' {
                local min_sf_x = `sf'
            }
        }

        if `min_sf_x' >= `min_sigfigs' {
            test_pass "binsreg X: `testname'"
        }
        else {
            local sf_fmt : display %4.1f `min_sf_x'
            test_fail "binsreg X: `testname'" "sigfigs=`sf_fmt', need `min_sigfigs'"
        }

        * Compare Y values (conditional means)
        local min_sf_y = 15
        forval i = 1/`br_nbins' {
            local val1 = _br_y[`i', 1]
            local val2 = _cb[`i', 4]
            sigfigs `val1' `val2'
            local sf = r(sigfigs)
            if `sf' < `min_sf_y' {
                local min_sf_y = `sf'
            }
        }

        if `min_sf_y' >= `min_sigfigs' {
            test_pass "binsreg Y: `testname'"
        }
        else {
            local sf_fmt : display %4.1f `min_sf_y'
            test_fail "binsreg Y: `testname'" "sigfigs=`sf_fmt', need `min_sigfigs'"
        }

        cap erase _binsreg_test.dta
        mat drop _br_y _br_x _cb
    end

    * One row of the binsreg comparison table: "y x", controls (binsreg's
    * varlist, cbinscatter's controls()), weight or if, absorb(), label
    capture program drop _cbin_br
    program define _cbin_br
        args yx controls qual absorb testname nb
        if "`nb'" == "" local nb 20
        local babs
        local cctl
        if "`absorb'" != "" local babs absorb(`absorb')
        if "`controls'" != "" local cctl controls(`controls')
        compare_binsreg_bins, ///
            binsreg_cmd(binsreg `yx' `controls' `qual', `babs' nbins(`nb') dots(0 0) savedata(_binsreg_test) replace) ///
            cbins_cmd(cbinscatter `yx' `qual', `cctl' `babs' nquantiles(`nb') method(binsreg) nograph) ///
            nbins(`nb') testname(`"`testname'"')
    end

    _cbin_br "weight price" "" "" "" "basic"
}
else {
    test_fail "method(binsreg) comparison" "binsreg not installed - cannot validate"
}

* SECTION 9: Comparison with binscatter.ado
* Compares actual bin X and Y coordinates between cbinscatter and binscatter.
* binscatter saves bin means as CSV via savedata().
* cbinscatter stores bin means in e(bindata)[,3] (x) and e(bindata)[,4] (y).
* MEAN OFFSET: binscatter adds sample means back to residuals after
* partialling out controls/absorb; cbinscatter stores raw residuals. The
* helper computes the mean difference between the two outputs and shifts
* cbinscatter values to match. For the basic case (no controls/absorb),
* the offset is ~0.

_cbin_bs "weight displacement" "nquantiles(10)" 10 "weight~displacement"
_cbin_bs "weight displacement" "controls(length) absorb(foreign) nquantiles(10)" 10 "weight~displ ctrl+absorb"

* SECTION 10: method(binsreg) comparison with binsreg.ado
* Compares actual bin X and Y coordinates between cbinscatter method(binsreg)
* and the binsreg package (Cattaneo, Crump, Farrell, Feng).
* binsreg with dots(0 0) produces degree-0 (constant) fits = conditional means,
* which matches what cbinscatter method(binsreg) computes.
* binsreg savedata() creates a .dta with dots_x (bin center) and dots_fit (y).
* cbinscatter stores bin centers in e(bindata)[,3] and y means in e(bindata)[,4].
* IMPORTANT: Use continuous X variables. binsreg with integer/discrete X
* (e.g. mpg with 21 unique values) creates one bin per unique value regardless
* of nbins(), making comparison impossible. Use price, weight, ln_wage, etc.
* Compare at the standard significant-figure threshold on identical bins.
* The reference adapter below uses explicit knots between xtile groups to
* avoid binsreg's cutpoint-to-macro rounding, double storage for saved dots,
* and keepsingletons to match cbinscatter's estimation and centering sample.

* Check if binsreg is installed
capture which binsreg
local binsreg_installed = (_rc == 0)

if `binsreg_installed' {

    * AUTO DATASET - use price as X (73 unique values among 74 obs)
    _cbin_br "weight price" "length" "" "" "auto: ctrl(length)"
    _cbin_br "weight price" "length mpg" "" "" "auto: ctrl(length mpg)"
    _cbin_br "weight price" "" "" "foreign" "auto: absorb(foreign)"
    _cbin_br "weight price" "length" "" "foreign" "auto: ctrl + absorb"
    _cbin_br "displacement price" "length" "" "" "auto: displ~price ctrl(length)"
    _cbin_br "weight price" "length" "if price > 4000" "" "auto: if price>4000 + ctrl"
    _cbin_br "weight price" "mpg" "[aw=length]" "" "auto: aw + ctrl"
    _cbin_br "weight price" "" "[aw=length]" "foreign" "auto: aw + absorb"
    _cbin_br "weight price" "mpg" "[aw=length]" "foreign" "auto: aw + ctrl + absorb"

    * NLSWORK DATASET - pre-drop missing values for consistent samples
    * Use ln_wage as X (continuous with many unique values)

    * nlswork: with control (tenure)
    ctools_fixture nlswork, clear
    keep in 1/5000
    drop if missing(hours) | missing(ln_wage) | missing(tenure)
    _cbin_br "hours ln_wage" "tenure" "" "" "nlswork: ctrl(tenure)"

    * nlswork: absorb(idcode) individual FE
    ctools_fixture nlswork, clear
    keep in 1/5000
    drop if missing(hours) | missing(ln_wage)
    _cbin_br "hours ln_wage" "" "" "idcode" "nlswork: absorb(idcode)"

    * nlswork: controls + absorb
    ctools_fixture nlswork, clear
    keep in 1/5000
    drop if missing(hours) | missing(ln_wage) | missing(tenure)
    _cbin_br "hours ln_wage" "tenure" "" "idcode" "nlswork: ctrl + absorb(idcode)"

    * nlswork: two-way FE
    ctools_fixture nlswork, clear
    keep in 1/5000
    drop if missing(hours) | missing(ln_wage)
    _cbin_br "hours ln_wage" "" "" "idcode year" "nlswork: two-way FE"

    * nlswork: controls + two-way FE
    ctools_fixture nlswork, clear
    keep in 1/5000
    drop if missing(hours) | missing(ln_wage) | missing(tenure)
    _cbin_br "hours ln_wage" "tenure" "" "idcode year" "nlswork: ctrl + two-way FE"

    * SYNTHETIC DATA (controlled DGP, continuous X, no missing values)

    * synthetic: controls only
    clear
    set seed 12345
    set obs 2000
    gen x = rnormal()
    gen w = 0.5 * x + rnormal()
    gen y = 2 * x + 0.8 * w + rnormal()

    _cbin_br "y x" "w" "" "" "synthetic: controls only"

    * synthetic: absorb only
    clear
    set seed 23456
    set obs 2000
    gen id = ceil(_n/200)
    gen x = rnormal()
    gen y = 2 * x + id * 0.5 + rnormal()

    _cbin_br "y x" "" "" "id" "synthetic: absorb only"

    * synthetic: controls + absorb
    clear
    set seed 34567
    set obs 2000
    gen id = ceil(_n/200)
    gen x = rnormal()
    gen w = 0.5 * x + rnormal()
    gen y = 2 * x + 0.8 * w + id * 0.5 + rnormal()

    _cbin_br "y x" "w" "" "id" "synthetic: controls + absorb"

    * synthetic: multiple controls
    clear
    set seed 45678
    set obs 2000
    gen x = rnormal()
    gen w1 = 0.3 * x + rnormal()
    gen w2 = -0.2 * x + 0.5 * w1 + rnormal()
    gen w3 = rnormal()
    gen y = 2 * x + 0.8 * w1 - 0.5 * w2 + 0.3 * w3 + rnormal()

    _cbin_br "y x" "w1 w2 w3" "" "" "synthetic: 3 controls"

    * synthetic: many FE levels (200)
    clear
    set seed 56789
    set obs 5000
    gen id = ceil(_n/25)
    gen x = rnormal()
    gen y = 2 * x + id * 0.1 + rnormal()

    _cbin_br "y x" "" "" "id" "synthetic: 200 FE levels"

    * synthetic: two-way FE
    clear
    set seed 98765
    set obs 2000
    gen id1 = ceil(_n/200)
    gen id2 = mod(_n - 1, 20) + 1
    gen x = rnormal()
    gen w = 0.5 * x + rnormal()
    gen y = 2 * x + 0.7 * w + id1 * 0.3 + id2 * 0.1 + rnormal()

    _cbin_br "y x" "w" "" "id1 id2" "synthetic: ctrl + two-way FE"

    * synthetic: aweights
    clear
    set seed 67890
    set obs 2000
    gen x = rnormal()
    gen w = 0.5 * x + rnormal()
    gen y = 2 * x + 0.8 * w + rnormal()
    gen wt = abs(rnormal()) + 0.1

    _cbin_br "y x" "w" "[aw=wt]" "" "synthetic: aw + ctrl"

    * synthetic: fweights + absorb
    clear
    set seed 89012
    set obs 1000
    gen id = ceil(_n/100)
    gen x = rnormal()
    gen y = 2 * x + id * 0.5 + rnormal()
    gen fw = ceil(abs(rnormal()) * 3) + 1

    _cbin_br "y x" "" "[fw=fw]" "id" "synthetic: fw + absorb"

    * synthetic: if condition
    clear
    set seed 90123
    set obs 2000
    gen x = rnormal()
    gen w = 0.5 * x + rnormal()
    gen y = 2 * x + 0.8 * w + rnormal()

    _cbin_br "y x" "w" "if x > 0" "" "synthetic: if condition"

    * synthetic: aweights + absorb
    clear
    set seed 13579
    set obs 2000
    gen id = ceil(_n/200)
    gen x = rnormal()
    gen y = 2 * x + id * 0.5 + rnormal()
    gen wt = abs(rnormal()) + 0.1

    _cbin_br "y x" "" "[aw=wt]" "id" "synthetic: aw + absorb"

    * synthetic: aweights + controls + absorb
    clear
    set seed 24680
    set obs 2000
    gen id = ceil(_n/200)
    gen x = rnormal()
    gen w = 0.5 * x + rnormal()
    gen y = 2 * x + 0.8 * w + id * 0.5 + rnormal()
    gen wt = abs(rnormal()) + 0.1

    _cbin_br "y x" "w" "[aw=wt]" "id" "synthetic: aw + ctrl + absorb"

    * (the helpers are dropped at the end: the stress tests below use them)
}
else {
    test_fail "binsreg comparison" "binsreg not installed - cannot validate"
}

* SECTION 10: linetype option

* (linetype(none): binscatter's bins and no fit, as binscatter posts none)
sysuse auto, clear
_cbin_check, spec(price mpg) opts(linetype(none)) cond(e(N) == 74) name("linetype(none)")
capture confirm matrix e(coefs)
if _rc test_pass "linetype(none) posts no e(coefs)"
else test_fail "linetype(none) posts no e(coefs)" "e(coefs) posted"

sysuse auto, clear
_cbin_coefs, spec(price mpg) lt(linear) ref(binscatter lfit) name("linetype(linear)")
_cbin_coefs, spec(price mpg) lt(qfit) ref(binscatter qfit) name("linetype(qfit)")
_cbin_coefs, spec(price mpg) lt(cubic) ref(cubic) name("linetype(cubic)")

* SECTION 11: Weights

sysuse auto, clear
_cbin_check, spec(price mpg [aw=weight]) cond(e(N) == 74) name("aweight")

sysuse auto, clear
gen fw = ceil(mpg/5)
_cbin_check, spec(price mpg [fw=fw]) cond(e(N) == 74) name("fweight")

* (binscatter takes no pweights; the bins are the aweighted means)
sysuse auto, clear
_cbin_check, spec(price mpg [pw=weight]) bsspec(price mpg [aw=weight]) cond(e(N) == 74) name("pweight")

* Weights with controls
sysuse auto, clear
_cbin_check, spec(price mpg [aw=weight]) opts(controls(length)) cond(e(controls) == "length" & e(N) == 74) ///
    name("aweight + controls")

* Weights with absorb
sysuse auto, clear
_cbin_check, spec(price mpg [aw=weight]) opts(absorb(foreign)) cond(e(absorb) == "foreign" & e(N) == 74) ///
    name("aweight + absorb")

* SECTION 11b: Weighted bin comparison vs binscatter.ado
* Compares weighted cbinscatter bins against binscatter [aw=weight].
* binscatter uses xtile [aw=weight] for weighted quantile binning;
* cbinscatter now uses the same cutpoint-based algorithm.

_cbin_bs "price mpg [aw=weight]" "nquantiles(10)" 10 "aweight basic"
_cbin_bs "price mpg [aw=weight]" "controls(length) nquantiles(10)" 10 "aweight + controls"
_cbin_bs "price mpg [aw=weight]" "absorb(foreign) nquantiles(10)" 10 "aweight + absorb"
_cbin_bs "price mpg [fw=rep78]" "nquantiles(10)" 10 "fweight basic"
_cbin_bs "price mpg [aw=weight]" "controls(length) absorb(foreign) nquantiles(10)" 10 "aweight ctrl + absorb"

* SECTION 12: savedata option

sysuse auto, clear
capture erase _cbins_test.dta
capture erase _cbins_test.csv
capture erase _cbins_test.do
* binscatter's saved bins, the reference: its .csv read back (mpg, price)
capture erase _bs_test.csv
quietly binscatter price mpg, savedata(_bs_test) replace nodraw
preserve
quietly import delimited _bs_test.csv, clear asdouble
sort mpg
mkmat mpg price, matrix(_sd_ref)
restore
capture erase _bs_test.csv
capture erase _bs_test.do
cbinscatter price mpg, savedata(_cbins_test) nograph

capture confirm file "_cbins_test.dta"
if _rc == 0 {
    test_pass "savedata creates file"

    * the .dta: one row per bin (x_mean, y_mean), binscatter's bins (its
    * .csv prints them %10.0g: within 1e-7)
    preserve
    use _cbins_test, clear
    capture confirm numeric variable x_mean y_mean
    local sd_rc = _rc
    if !`sd_rc' {
        sort x_mean
        mkmat x_mean y_mean, matrix(_sd_ct)
    }
    restore
    local sd_msg
    if `sd_rc' local sd_msg no numeric x_mean and y_mean in the file
    else if rowsof(_sd_ct) != rowsof(_sd_ref) local sd_msg `=rowsof(_sd_ct)' rows, binscatter `=rowsof(_sd_ref)'
    else if mreldif(_sd_ct, _sd_ref) >= 1e-7 local sd_msg bins reldif from binscatter's `=mreldif(_sd_ct, _sd_ref)'
    if "`sd_msg'" == "" test_pass "savedata file has data"
    else test_fail "savedata file has data" "`sd_msg'"
    cap erase _cbins_test.dta
    * binscatter's .csv and .do, written besides the .dta: the .csv with
    * binscatter's bins
    capture confirm file "_cbins_test.do"
    local do_rc = _rc
    capture confirm file "_cbins_test.csv"
    if !_rc {
        preserve
        quietly import delimited _cbins_test.csv, clear asdouble
        capture confirm numeric variable mpg price
        local csv_rc = _rc
        if !_rc {
            sort mpg
            mkmat mpg price, matrix(_sd_csv)
        }
        restore
    }
    else local csv_rc = _rc
    * The native CSV retains double precision. Check the unrounded file
    * against the dataset and its %10.0g projection against binscatter.
    if !`csv_rc' & !`sd_rc' {
        if mreldif(_sd_csv, _sd_ct) != 0 local csv_rc 9
        mata: st_matrix("_sd_csv", strtoreal(strofreal(st_matrix("_sd_csv"), "%10.0g")))
    }
    local csv_msg
    if `csv_rc' | `do_rc' local csv_msg csv rc `csv_rc', do rc `do_rc'
    else if rowsof(_sd_csv) != rowsof(_sd_ref) local csv_msg csv rows `=rowsof(_sd_csv)' vs `=rowsof(_sd_ref)'
    else if mreldif(_sd_csv, _sd_ref) != 0 local csv_msg csv reldif `=mreldif(_sd_csv, _sd_ref)'
    if "`csv_msg'" == "" test_pass "savedata also writes binscatter's .csv and .do"
    else test_fail "savedata also writes binscatter's .csv and .do" "`csv_msg'"
    cap erase _cbins_test.csv
    cap erase _cbins_test.do
}
else {
    test_fail "savedata creates file" "file not created"
}
capture matrix drop _sd_ref _sd_ct _sd_csv

* SECTION 13: if/in conditions

sysuse auto, clear
count if price > 5000
local expected_N = r(N)
_cbin_check, spec(price mpg if price > 5000) cond(e(N) == `expected_N') name("if condition: N matches")

sysuse auto, clear
_cbin_check, spec(price mpg in 1/50) cond(e(N) == 50) name("in condition: N=50 matches")

* Combined if and in
sysuse auto, clear
count if foreign == 0 in 1/60
local expected_N = r(N)
_cbin_check, spec(price mpg in 1/60 if foreign == 0) cond(e(N) == `expected_N') name("if + in combined: N matches")

* Compare bin X/Y values with if condition against binscatter
_cbin_bs "price mpg if price > 5000" "nquantiles(10)" 10 "if condition values"
_cbin_bs "price mpg if foreign == 0" "nquantiles(10)" 10 "if foreign==0 values"

* SECTION 14: Missing values

* Missing in y
clear
set seed 99
set obs 500
gen x = runiform()
gen y = 2*x + rnormal()
replace y = . if _n <= 50

_cbin_check, spec(y x) cond(e(N) == 450 & e(N_dropped) == 50) name("missing in y: handled correctly")

* Missing in x
clear
set seed 100
set obs 500
gen x = runiform()
replace x = . if _n <= 50
gen y = 2*x + rnormal()

_cbin_check, spec(y x) cond(e(N) == 450 & e(N_dropped) == 50) name("missing in x: handled correctly")

* Missing in controls
clear
set seed 101
set obs 500
gen x = runiform()
gen w = runiform()
replace w = . if _n <= 50
gen y = 2*x + w + rnormal()

_cbin_check, spec(y x) opts(controls(w)) cond(e(N) == 450 & e(N_dropped) == 50) name("missing in controls: handled correctly")

* SECTION 15: Large datasets

* 50K observations
clear
set seed 200
set obs 50000
gen x = runiform()
gen y = 2*x + rnormal()

_cbin_check, spec(y x) cond(e(N) == 50000) name("50K observations")

* 50K with controls
clear
set seed 201
set obs 50000
gen x = runiform()
gen w1 = runiform()
gen w2 = rnormal()
gen y = 2*x + w1 + w2 + rnormal()

_cbin_check, spec(y x) opts(controls(w1 w2)) cond(e(N) == 50000) name("50K with controls")

* 50K with absorb
clear
set seed 202
set obs 50000
gen id = runiformint(1, 500)
gen x = runiform()
gen y = 2*x + id*0.01 + rnormal()

_cbin_check, spec(y x) opts(absorb(id)) cond(e(N) == 50000) name("50K with absorb (500 FE)")

* SECTION 16: Panel data (nlswork)

* (N: the rows with every variable used, counted here)
ctools_fixture nlswork, clear
keep in 1/10000
quietly count if !missing(ln_wage, age)
_cbin_check, spec(ln_wage age) cond(e(N) == `r(N)') name("nlswork basic")

ctools_fixture nlswork, clear
keep in 1/10000
quietly count if !missing(ln_wage, age, tenure)
_cbin_check, spec(ln_wage age) opts(controls(tenure)) cond(e(N) == `r(N)') name("nlswork with controls")

* One effect on age: within a person age moves with the year, so the
* demeaned ages of many people are equal in exact arithmetic, and binscatter
* (areg's residuals) splits these ties at the quantile cuts by roundoff
* (bins 3 on differ from xtile's on the exactly demeaned values, by up to
* 1e-3). The reference is binscatter's method on the exact demeaning:
* x and y minus their person means plus the sample means, binned at
* xtile's quantiles; the bins and counts must be these.
ctools_fixture nlswork, clear
keep in 1/10000
quietly keep if !missing(ln_wage, age, idcode)
local nw_N = _N
preserve
foreach v in ln_wage age {
    bysort idcode: egen double _m_`v' = mean(`v')
    quietly summarize `v', meanonly
    gen double _r_`v' = `v' - _m_`v' + r(mean)
}
xtile _r_q = _r_age, nquantiles(20)
collapse (mean) _r_age _r_ln_wage (count) _r_n = _r_age, by(_r_q)
mkmat _r_q _r_age _r_ln_wage _r_n, matrix(_nw1_ref)
restore
capture quietly cbinscatter ln_wage age, absorb(idcode) nograph
if _rc test_fail "nlswork with individual FE" "rc=`=_rc'"
else {
    mata: _cb = st_matrix("e(bindata)"); _cb = _cb[selectindex(_cb[., 2] :!= .), (2, 3, 4, 5)]
    mata: _rf = st_matrix("_nw1_ref"); st_local("nwd", strofreal(rows(_cb) == rows(_rf) ? mreldif(_cb, _rf) : .))
    mata: mata drop _cb _rf
    if e(N) == `nw_N' & `nwd' < 1e-9 test_pass "nlswork with individual FE"
    else test_fail "nlswork with individual FE" "N `=e(N)' vs `nw_N', bins and counts reldif from the exact reference `nwd'"
}
capture matrix drop _nw1_ref
* and binscatter itself where x has no such ties (total experience)
ctools_fixture nlswork, clear
keep in 1/10000
quietly count if !missing(ln_wage, ttl_exp, idcode)
_cbin_check, spec(ln_wage ttl_exp) opts(absorb(idcode)) cond(e(N) == `r(N)') ///
    name("nlswork with individual FE, continuous x")

* Two effects (binscatter takes one): its method by hand, the residuals of
* reghdfe on both effects (singletons kept, as cbinscatter keeps them; a
* tight tolerance) plus the sample mean, binned at xtile's quantiles of the
* residualized x. x is total experience: age is nearly collinear with the
* person and year effects, which leaves its residuals near-ties that
* roundoff orders (reghdfe's bins then differ by 7e-5).
ctools_fixture nlswork, clear
keep in 1/10000
quietly keep if !missing(ln_wage, ttl_exp, idcode, year)
local nw_N = _N
preserve
foreach v in ln_wage ttl_exp {
    quietly reghdfe `v', absorb(idcode year) residuals(_r_`v') keepsingletons tolerance(1e-14)
    quietly summarize `v', meanonly
    quietly replace _r_`v' = _r_`v' + r(mean)
}
xtile _r_q = _r_ttl_exp, nquantiles(20)
collapse (mean) _r_ttl_exp _r_ln_wage, by(_r_q)
mkmat _r_ttl_exp _r_ln_wage, matrix(_nw2_ref)
restore
capture quietly cbinscatter ln_wage ttl_exp, absorb(idcode year) nograph
if _rc test_fail "nlswork with two-way FE" "rc=`=_rc'"
else {
    mata: _cb = st_matrix("e(bindata)"); _cb = _cb[selectindex(_cb[., 2] :!= .), (3, 4)]
    mata: _rf = st_matrix("_nw2_ref"); st_local("nwd", strofreal(rows(_cb) == rows(_rf) ? mreldif(_cb, _rf) : .))
    mata: mata drop _cb _rf
    if e(N) == `nw_N' & `nwd' < 1e-9 test_pass "nlswork with two-way FE"
    else test_fail "nlswork with two-way FE" "N `=e(N)' vs `nw_N', bins reldif from the residualized reference `nwd'"
}
capture matrix drop _nw2_ref

* SECTION 17: Stress tests - method(binsreg)

* Multiple controls + absorb
clear
set seed 54321
set obs 2000
gen id1 = ceil(_n/200)
gen x = rnormal()
gen w1 = 0.3 * x + rnormal()
gen w2 = -0.2 * x + 0.5 * w1 + rnormal()
gen y = 2 * x + 0.8 * w1 - 0.5 * w2 + id1 * 0.3 + rnormal()

capture cbinscatter y x, controls(w1 w2) absorb(id1) nquantiles(15) method(binsreg) nograph
if _rc == 0 {
    mat _bd = e(bindata)
    local nrows = rowsof(_bd)
    if `nrows' == 15 & e(N) == 2000 & e(nquantiles) == 15 test_pass "binsreg: multiple controls + absorb (15 bins, N=2000)"
    else test_fail "binsreg: multiple controls + absorb (15 bins, N=2000)" "bins=`nrows' expected 15, N=`=e(N)' expected 2000"
}
else {
    test_fail "binsreg: multiple controls + absorb (15 bins, N=2000)" "rc=`=_rc'"
}
* the bins against binsreg's
if `binsreg_installed' _cbin_br "y x" "w1 w2" "" "id1" "stress: multiple controls + absorb" 15

* Multiple FE dimensions
clear
set seed 98765
set obs 2000
gen id1 = ceil(_n/200)
gen id2 = mod(_n - 1, 20) + 1
gen x = rnormal()
gen w = 0.5 * x + rnormal()
gen y = 2 * x + 0.7 * w + id1 * 0.3 + id2 * 0.1 + rnormal()

capture cbinscatter y x, controls(w) absorb(id1 id2) nquantiles(12) method(binsreg) nograph
if _rc == 0 {
    mat _bd = e(bindata)
    local nrows = rowsof(_bd)
    if `nrows' == 12 & e(N) == 2000 & e(nquantiles) == 12 test_pass "binsreg: multiple FE dimensions (12 bins, N=2000)"
    else test_fail "binsreg: multiple FE dimensions (12 bins, N=2000)" "bins=`nrows' expected 12, N=`=e(N)' expected 2000"
}
else {
    test_fail "binsreg: multiple FE dimensions (12 bins, N=2000)" "rc=`=_rc'"
}
if `binsreg_installed' _cbin_br "y x" "w" "" "id1 id2" "stress: multiple FE dimensions" 12

* Unbalanced FE groups
clear
set seed 11111
set obs 1500
gen id = 1 if _n <= 500
replace id = 2 if _n > 500 & _n <= 700
replace id = 3 if _n > 700 & _n <= 800
replace id = 4 if _n > 800 & _n <= 1200
replace id = 5 if _n > 1200
gen x = rnormal()
gen w = 0.4 * x + rnormal()
gen y = 1.5 * x + 0.6 * w + id * 0.4 + rnormal()

capture cbinscatter y x, controls(w) absorb(id) nquantiles(10) method(binsreg) nograph
if _rc == 0 {
    mat _bd = e(bindata)
    local nrows = rowsof(_bd)
    if `nrows' == 10 & e(N) == 1500 & e(nquantiles) == 10 test_pass "binsreg: unbalanced FE groups (10 bins, N=1500)"
    else test_fail "binsreg: unbalanced FE groups (10 bins, N=1500)" "bins=`nrows' expected 10, N=`=e(N)' expected 1500"
}
else {
    test_fail "binsreg: unbalanced FE groups (10 bins, N=1500)" "rc=`=_rc'"
}
if `binsreg_installed' _cbin_br "y x" "w" "" "id" "stress: unbalanced FE groups" 10

* SECTION 18: Combination tests

* discrete + by
sysuse auto, clear
* (rep78's values by foreign: 1-5 domestic, 3-5 foreign, eight bins)
_cbin_check, spec(price rep78) opts(discrete by(foreign)) cond(e(num_groups) == 2) name("discrete + by")

* by + controls + absorb
clear
set seed 300
set obs 2000
gen group = runiformint(1, 2)
gen id = runiformint(1, 50)
gen x = runiform()
gen w = runiform()
gen y = 2*x + w + id*0.1 + group + rnormal()

_cbin_check, spec(y x) opts(controls(w) absorb(id) by(group)) cond(e(num_groups) == 2) name("by + controls + absorb")

* method(binsreg) + by
clear
set seed 301
set obs 2000
gen group = runiformint(1, 2)
gen id = runiformint(1, 50)
gen x = rnormal()
gen w = 0.5 * x + rnormal()
gen y = 2 * x + 0.8 * w + id * 0.1 + group + rnormal()

capture cbinscatter y x, controls(w) absorb(id) by(group) method(binsreg) nograph
if _rc == 0 & e(num_groups) == 2 test_pass "method(binsreg) + by + controls + absorb"
else test_fail "method(binsreg) + by" "rc=`=_rc'"

* weights + by
sysuse auto, clear
_cbin_check, spec(price mpg [aw=weight]) opts(by(foreign)) cond(e(num_groups) == 2 & e(N) == 74) name("aweight + by")

* discrete + controls: the residualized x has more distinct values than
* half the sample, which binscatter refuses (r(134))
test_error_match, stata_cmd(binscatter price rep78, discrete controls(weight) nodraw) ///
    ctools_cmd(cbinscatter price rep78, discrete controls(weight) nograph) ///
    testname("discrete + controls")

* linetype + controls + absorb
sysuse auto, clear
_cbin_coefs, spec(price mpg) lt(qfit) ref(binscatter qfit) opts(controls(weight) absorb(foreign)) ///
    name("qfit + controls + absorb")

* SECTION 19: Edge cases

* Very few observations
clear
set obs 20
gen x = runiform()
gen y = 2*x + rnormal()

_cbin_check, spec(y x) opts(nquantiles(5)) cond(e(N) == 20 & e(nquantiles) == 5 & rowsof(e(bindata)) == 5) ///
    name("very few observations (20 obs, 5 bins)")

* Many bins relative to observations
clear
set obs 100
gen x = runiform()
gen y = 2*x + rnormal()

_cbin_check, spec(y x) opts(nquantiles(50)) cond(e(N) == 100 & e(nquantiles) == 50 & rowsof(e(bindata)) == 50) ///
    name("many bins (50 bins, 100 obs)")

* Collinear control
clear
set seed 400
set obs 1000
gen x = runiform()
gen w1 = runiform()
gen w2 = 2 * w1  // Collinear
gen y = 2*x + w1 + rnormal()

* (the collinear control is dropped, as regress in binscatter drops it)
_cbin_check, spec(y x) opts(controls(w1 w2)) cond(e(N) == 1000) name("collinear control (handled)")

* Single FE group (absorb with 1 level)
clear
set obs 100
gen id = 1  // Single group
gen x = runiform()
gen y = 2*x + rnormal()

* (one level: the effect is the constant; binscatter's areg fits it)
_cbin_check, spec(y x) opts(absorb(id)) cond(e(N) == 100) name("single FE group")

* Empty by-group after filtering (regression test for segfault fix)
* This used to crash when by() was used but filtering left only one group
sysuse auto, clear
_cbin_check, spec(price mpg if foreign == 0) opts(by(foreign)) cond(e(num_groups) == 1) name("empty by-group after filtering")

* SECTION 20: verbose option

sysuse auto, clear
* (verbose only adds output: binscatter's bins, which has no such option)
_cbin_check, spec(price mpg) ctopts(verbose) cond(e(N) == 74) name("verbose option")

* SECTION: Intentional Error Tests
* These tests verify that cbinscatter returns the same error codes as binscatter
* when given invalid inputs or error conditions.
* Note: binscatter is a user-written command (ssc install binscatter).

test_error_match, stata_cmd(binscatter price nonexistent_var, nodraw) ctools_cmd(cbinscatter price nonexistent_var, nograph) testname("nonexistent variable")
test_error_match, stata_cmd(binscatter make mpg, nodraw) ctools_cmd(cbinscatter make mpg, nograph) testname("string y variable")
test_error_match, stata_cmd(binscatter price make, nodraw) ctools_cmd(cbinscatter price make, nograph) testname("string x variable")
test_error_match, stata_cmd(binscatter price mpg, nquantiles(0) nodraw) ctools_cmd(cbinscatter price mpg, nquantiles(0) nograph) testname("nquantiles(0)")
test_error_match, stata_cmd(binscatter price mpg, nquantiles(-5) nodraw) ctools_cmd(cbinscatter price mpg, nquantiles(-5) nograph) testname("negative nquantiles")
test_error_match, stata_cmd(binscatter price mpg if price > 100000, nodraw) ctools_cmd(cbinscatter price mpg if price > 100000, nograph) testname("no observations after if")

* An already-residualized outcome must not stop demeaning the bin indicators.
* Check bin contrasts against an independent regression on explicit FE dummies.
foreach weighted in 0 1 {
    clear
    set obs 48
    gen int obsid = _n - 1
    gen int fe1 = 1 + floor(obsid / 16)
    gen int fe2 = 1 + floor(obsid / 12)
    gen byte x = 1 + mod(mod(obsid, 7), 3)
    gen double raw_y = sin(.7 * obsid) + .05 * obsid
    gen double w = 1 + mod(obsid, 5)
    local wt ""
    if `weighted' local wt "[aw=w]"
    regress raw_y i.fe1 i.fe2 `wt'
    predict double y, residuals
    regress y i.x i.fe1 i.fe2 `wt'
    scalar expected2 = _b[2.x]
    scalar expected3 = _b[3.x]
    cbinscatter y x `wt', discrete absorb(fe1 fe2) method(binsreg) nograph
    matrix batch_bins = e(bindata)
    if abs(batch_bins[2,4] - batch_bins[1,4] - expected2) < 1e-9 & ///
       abs(batch_bins[3,4] - batch_bins[1,4] - expected3) < 1e-9 {
        test_pass "batch FE convergence with residualized y (weighted=`weighted')"
    }
    else {
        test_fail "batch FE convergence with residualized y (weighted=`weighted')" "bin contrasts differ from dummy OLS"
    }

}

* savedata() leaves the data in memory alone
* The bins are built and saved in a frame of their own (Stata 16 or later):
* the data are neither copied nor cleared, and a failed save changes nothing.
capture confirm file "tests/stata/lib/rollback_helpers.do"
if !_rc do "tests/stata/lib/rollback_helpers.do"
else do "rollback_helpers.do"

sysuse auto, clear
label data "cbinscatter savedata data"
note: dataset note
char _dta[rb_char] dataset characteristic
sort foreign make
tempfile rb_copy rb_bins
tempname saved_bins
save `rb_copy'
_ctools_rb_state
local before `"`r(state)'"'
local frames ""
if c(stata_version) >= 16 {
    quietly frames dir
    local frames `"`r(frames)'"'
}
foreach target in "`rb_bins'" "`c(tmpdir)'/rb_no_such_dir/bins.dta" {
    capture cbinscatter price mpg, nquantiles(5) nograph savedata("`target'")
    local rc = _rc
    if "`target'" == "`rb_bins'" & !`rc' matrix `saved_bins' = e(bindata)
    _ctools_rb_state
    local after `"`r(state)'"'
    local frames_now ""
    if c(stata_version) >= 16 {
        quietly frames dir
        local frames_now `"`r(frames)'"'
    }
    local name = cond("`target'" == "`rb_bins'", "[savedata] data unchanged", "[savedata] failed save changes nothing")
    local ok = cond("`target'" == "`rb_bins'", `rc' == 0, `rc' != 0)
    if `ok' & `"`macval(after)'"' == `"`macval(before)'"' & `"`frames_now'"' == `"`frames'"' {
        test_pass "`name'"
    }
    else test_fail "`name'" "rc=`rc', state or frames changed"
}
use `rb_bins', clear
capture {
    if _N != 5 | c(k) != 5 | rowsof(`saved_bins') != 5 error 9
    local j = 0
    foreach v in by_group bin_id x_mean y_mean n_obs {
        local ++j
        assert "`: type `v''"=="double"
        assert `v' == `saved_bins'[_n, `j']
    }
}
if !_rc test_pass "[savedata] exact bin coordinates and counts saved"
else test_fail "[savedata] bins saved" "dimensions or values differ from e(bindata)"

* binscatter's own options are accepted with and without a graph and
* leave the data unchanged (options_binscatter.do compares their results); with
* method(binsreg), to which they do not apply, they are refused
clear
set seed 4101
quietly set obs 400
gen double x = rnormal()
gen double z = rnormal() + .5*x
gen double y = 1 + x + z + rnormal()
gen q = ceil(_n/20)
gen t = _n
gen double u = runiform()
tempfile before
quietly save `before'
foreach o in "medians" "noaddmean controls(z)" "rd(0)" "xq(q)" "mcolors(red)" ///
    "lcolors(red)" "randvar(u)" "randcut(.5)" "randn(100)" {
    foreach g in nograph nodraw {
        capture cbinscatter y x, `o' `g'
        local rc = _rc
        capture cf _all using `before'
        if `rc' == 0 & _rc == 0 test_pass "binscatter option `o' accepted (`g')"
        else test_fail "binscatter option `o' accepted (`g')" "rc=`rc'"
    }
    if !inlist("`o'", "mcolors(red)", "lcolors(red)") {
        capture cbinscatter y x, `o' method(binsreg) nograph
        local rc = _rc
        capture cf _all using `before'
        if `rc' == 198 & _rc == 0 test_pass "binscatter option `o' refused with method(binsreg)"
        else test_fail "binscatter option `o' refused with method(binsreg)" "rc=`rc'"
    }
}
capture erase _cb_unused.gph
capture cbinscatter y x, savegraph(_cb_unused.gph) nograph
local rc = _rc
capture confirm file _cb_unused.gph
if `rc' == 198 & _rc test_pass "savegraph() with nograph refused, writes nothing"
else test_fail "savegraph() with nograph refused, writes nothing" "rc=`rc'"
* Typos are errors without a graph too, as twoway makes them in binscatter
foreach o in "bogusoption" "bogus(1)" "xlabel(1, bogus)" {
    test_error_match, stata_cmd(binscatter y x, `o' nodraw) ///
        ctools_cmd(cbinscatter y x, `o' nograph) testname("nograph option `o'")
}
* replace and nofastxtile change nothing in cbinscatter; valid graph
* options are accepted without a graph
quietly cbinscatter y x, nograph
matrix _cb_base = e(bindata)
foreach o in "replace" "nofastxtile" "xlabel(-2(1)2) title(T) ytitle(Y) legend(off)" "name(_cb_unused) saving(_cb_unused)" {
    capture quietly cbinscatter y x, `o' nograph
    local rc = _rc
    if `rc' == 0 & mreldif(e(bindata), _cb_base) == 0 test_pass "option `o' accepted, bins unchanged"
    else test_fail "option `o' accepted, bins unchanged" "rc=`rc'"
}
capture confirm file _cb_unused.gph
if _rc test_pass "saving() without a graph writes nothing"
else test_fail "saving() without a graph writes nothing" "file written"
capture graph describe _cb_unused
if _rc test_pass "name() without a graph stores nothing"
else test_fail "name() without a graph stores nothing" "graph stored"
matrix drop _cb_base

* Title and legend options reach twoway as binscatter passes them:
* suboptions, several lines, empty titles, legend() with one series.
* Compared on the graph objects (built with nodraw, never displayed).
capture program drop _cb_graph_props
program define _cb_graph_props, rclass
    local p
    foreach item in title.text.arrnels title.style.size.setting ///
        yaxis1.title.text.arrnels xaxis1.title.text.arrnels legend.draw_view.setting {
        local v ""
        capture local v `"`.Graph.`item''"'
        local p `"`p'|`v'"'
    }
    forvalues i = 1/2 {
        foreach item in title yaxis1.title xaxis1.title {
            local v ""
            capture local v `"`.Graph.`item'.text[`i']'"'
            local p `"`p'|`v'"'
        }
    }
    return local props `"`p'"'
end
gen bv = mod(_n, 2)
foreach o in `"title("Line one" "Line two")"' `"title("My title", size(vsmall))"' ///
    `"ytitle("Why", size(large)) xtitle("")"' `"ytitle("")"' `"ytitle("A" "B") xtitle("C" "D")"' ///
    `"title(My plain title)"' `"legend(on)"' `"by(bv) legend(off)"' `"by(bv) legend(rows(2))"' {
    quietly binscatter y x, `o' nodraw
    _cb_graph_props
    local ref `"`r(props)'"'
    capture quietly cbinscatter y x, `o' nodraw
    local rc = _rc
    _cb_graph_props
    local same = `rc' == 0 & `"`r(props)'"' == `"`ref'"'
    * Test names and messages carry no quotation marks
    local label : subinstr local o `"""' "", all
    local got `"`r(props)'"'
    local got : subinstr local got `"""' "", all
    local ref : subinstr local ref `"""' "", all
    if `same' test_pass "graph titles and legend: `label'"
    else test_fail "graph titles and legend: `label'" "rc=`rc' binscatter `ref' cbinscatter `got'"
}
capture graph drop Graph
program drop _cb_graph_props

* Time-series operators in controls(). binscatter's savedata() CSV
* holds about 9 significant digits of a value near 1 but fewer of one
* near 0, so x and y are shifted away from 0 (the same bins, shifted).
tsset t
gen double xs = x + 10
gen double ys = y + 10
capture cbinscatter ys xs, controls(L.z) nograph
if _rc test_fail "controls(L.z)" "rc=`=_rc'"
else _cbin_bs "ys xs" "controls(L.z)" 20 "controls(L.z)"
tsset, clear
drop xs ys

* discrete: binscatter's (sample size)/2 rule on the residualized x, an
* exact result size for many values and many by-groups, and the
* capacity check before the per-bin buffers
test_error_match, stata_cmd(binscatter y x, discrete controls(z) nodraw) ///
    ctools_cmd(cbinscatter y x, discrete controls(z) nograph) testname("discrete controls(z): too many values")
test_error_match, stata_cmd(binscatter y x, discrete nodraw) ///
    ctools_cmd(cbinscatter y x, discrete nograph) testname("discrete continuous x: too many values")
clear
set seed 4102
quietly set obs 10000
gen x = mod(_n, 600)
gen double y = 10 + x/100 + rnormal()
capture cbinscatter y x, discrete nograph
if _rc test_fail "discrete with 600 values" "rc=`=_rc'"
else _cbin_bs "y x" "discrete" 600 "discrete with 600 values"
clear
quietly set obs 200000
gen double x = mod(_n, 70000)
gen double y = mod(_n, 7)
tempfile before
quietly save `before'
capture cbinscatter y x, discrete nograph
local rc = _rc
capture cf _all using `before'
if `rc' == 503 & _rc == 0 test_pass "discrete beyond c(max_matdim) bins refused, data unchanged"
else test_fail "discrete beyond c(max_matdim) bins refused, data unchanged" "rc=`rc'"
clear
set seed 4103
quietly set obs 70000
gen x = mod(_n, 5)
gen state = mod(floor(_n/5), 140)
gen double y = x + state/10 + rnormal()
capture quietly cbinscatter y x, discrete by(state) nograph
local rc = _rc
if `rc' == 0 {
    mata: _cb = st_matrix("e(bindata)"); _cb = _cb[selectindex(_cb[., 2] :!= .), (1, 3, 4, 5)]
    mata: st_matrix("_cb_data", sort(_cb, (1, 2)))
    mata: mata drop _cb
    preserve
    collapse (mean) y (count) n=y, by(state x)
    sort state x
    mkmat x y n, mat(_ref)
    restore
    local ok = rowsof(_cb_data) == 700
    local min_sf = 15
    if `ok' {
        forvalues r = 1/700 {
            if _cb_data[`r', 2] != _ref[`r', 1] | _cb_data[`r', 4] != _ref[`r', 3] local ok 0
            sigfigs `=_cb_data[`r', 3]' `=_ref[`r', 2]'
            local min_sf = min(`min_sf', r(sigfigs))
        }
    }
    if `ok' & `min_sf' >= $DEFAULT_SIGFIGS test_pass "discrete by() with 140 groups"
    else test_fail "discrete by() with 140 groups" "rows=`=rowsof(_cb_data)' min sigfigs=`min_sf'"
    matrix drop _cb_data _ref
}
else test_fail "discrete by() with 140 groups" "rc=`rc'"

* reportreg: the fit regressions use cbinscatter's sample, and pweights
* and iweights work; a failure leaves no scratch results
sysuse auto, clear
gen w = 1 + mod(_n, 3)
capture quietly cbinscatter price rep78, controls(weight) reportreg nograph
local rc = _rc
if `rc' == 0 capture confirm matrix e(reportreg_b)
if `rc' == 0 & _rc local rc = "no e(reportreg_b)"
if "`rc'" == "0" {
    sigfigs `=e(reportreg_b)[1, colnumb(e(reportreg_b), "_cons")]' `=e(coefs)[1, 1]'
    local sf_cons = r(sigfigs)
    sigfigs `=e(reportreg_b)[1, colnumb(e(reportreg_b), "rep78")]' `=e(coefs)[1, 2]'
    if min(`sf_cons', r(sigfigs)) >= $DEFAULT_SIGFIGS test_pass "reportreg fit on the plugin's sample"
    else test_fail "reportreg fit on the plugin's sample" "sigfigs _cons=`sf_cons' slope=`r(sigfigs)'"
}
else test_fail "reportreg fit on the plugin's sample" "rc=`rc'"
foreach spec in "price mpg [pw=w], controls(weight)" "price mpg [iw=w], absorb(foreign)" ///
    "price mpg [pw=w], absorb(foreign) method(binsreg)" "price mpg [iw=w], absorb(foreign) controls(weight) method(binsreg)" {
    capture quietly cbinscatter `spec' reportreg nograph
    local rc = _rc
    local scratch : all scalars "__cbinscatter*"
    local scratch_m : all matrices "__cbinscatter*"
    if `rc' == 0 & "`scratch'`scratch_m'" == "" test_pass "reportreg with `spec'"
    else test_fail "reportreg with `spec'" "rc=`rc' scratch=`scratch' `scratch_m'"
}

* linetype(qfit) with two distinct x values: binscatter's regress keeps
* x^2 and omits x (e(y1_coefs): x^2, x, _cons; e(coefs): _cons, x, x^2)
clear
set seed 4104
quietly set obs 400
gen x = runiform() < .4
gen double y = 2*x + rnormal()
gen g = mod(_n, 2)
foreach shift in 0 1 -.5 {
    quietly replace x = x + `shift'
    foreach byopt in "" "by(g)" {
        quietly binscatter y x, linetype(qfit) `byopt' nodraw
        matrix _ref = e(y1_coefs)
        quietly cbinscatter y x, linetype(qfit) `byopt' nograph
        local min_sf = 15
        local ok = rowsof(_ref) == rowsof(e(coefs))
        forvalues gr = 1/`=rowsof(_ref)' {
            forvalues c = 1/3 {
                local a = _ref[`gr', 4 - `c']
                local b = e(coefs)[`gr', `c']
                if `a' == 0 & `b' == 0 continue
                sigfigs `a' `b'
                local min_sf = min(`min_sf', r(sigfigs))
            }
        }
        if `ok' & `min_sf' >= $DEFAULT_SIGFIGS test_pass "qfit with two x values, shift `shift' `byopt'"
        else test_fail "qfit with two x values, shift `shift' `byopt'" "min sigfigs=`min_sf'"
        matrix drop _ref
    }
}

* P3-11: by() legend keys are binscatter's byvarname=byvalname: a numeric
* value as a macro expression evaluates it, or its value label; a string's
* text. Compared on the graph objects (built with nodraw, never displayed).
clear
set seed 305
set obs 600
gen double x = rnormal()
gen double y = 1 + x + rnormal()
gen bv = mod(_n, 2)
gen float bf = cond(mod(_n, 3) == 0, .1, cond(mod(_n, 3) == 1, -1.5, 2.25))
gen double bd = cond(mod(_n, 3) == 0, .1, cond(mod(_n, 3) == 1, 1e-7, 123456789))
gen bl = mod(_n, 3)
label define _cb_bll 0 "zero" 1 "one and more"
label values bl _cb_bll
gen str12 bs = cond(mod(_n, 3) == 0, "alpha", cond(mod(_n, 3) == 1, "b c", "z"))
gen long bbig = cond(mod(_n, 2), 2147483000, -5)
foreach b in bv bf bd bl bs bbig {
    local keys_ref
    local keys_ct
    foreach cmd in binscatter cbinscatter {
        local n = 0
        capture quietly `cmd' y x, by(`b') nodraw
        local rc_`cmd' = _rc
        capture local n : di `.Graph.legend.labels.arrnels'
        local keys
        forvalues i = 1/`n' {
            local keys `"`keys'[`.Graph.legend.labels[`i']']"'
        }
        if "`cmd'" == "binscatter" local keys_ref `"`keys'"'
        else local keys_ct `"`keys'"'
    }
    if !`rc_binscatter' & !`rc_cbinscatter' & `"`keys_ref'"' == `"`keys_ct'"' & `"`keys_ref'"' != "" ///
        test_pass "P3-11 by(`b') legend keys `keys_ref'"
    else test_fail "P3-11 by(`b') legend keys" "binscatter `keys_ref' cbinscatter `keys_ct'"
}
capture graph drop Graph
label drop _cb_bll

* P3-12: binscatter switches to discrete bins when the x it stores (predict's
* float residual plus the mean, stored as float) has at most nquantiles
* values; a residual that is exactly constant within absorb() groups, or
* collinear with controls(), carries ~1e-16 noise in double. binscatter's
* float storage of the residualized x and y holds about 7 digits of each
* value, so y and the quantile-binned x4 are shifted away from 0 (the same
* bins, shifted), as for controls(L.z) above.
clear
set seed 412
set obs 600
gen g = ceil(_n / 3)
gen k = mod(_n, 3)
gen double z = rnormal()
gen double x1 = g * .1 + k
gen double x2 = g * .37
gen double x3 = 3 * z + .1
gen double x4 = 1.7 * z + k + 10
gen double y = rnormal() + k + 10
gen w = 1 + mod(_n, 4)
foreach spec in "x1, absorb(g)" "x2, absorb(g)" "x3, controls(z)" "x4, controls(z)" ///
    "x1 [aw=w], absorb(g)" "x1, absorb(g) discrete" "x1, absorb(g) controls(z)" {
    gettoken xv rest : spec, parse(" ,[")
    preserve
    quietly binscatter y `spec' nodraw savedata(_bs_count) replace
    quietly import delimited _bs_count.csv, clear
    local nb = _N
    restore
    capture erase _bs_count.csv
    capture erase _bs_count.do
    compare_binscatter_bins, bs_cmd(binscatter y `spec' savedata(_bs_test) replace) ///
        cb_cmd(cbinscatter y `spec' nograph) nbins(`nb') yvar(y) xvar(`xv') ///
        testname("P3-12 discrete switch: `spec' (`nb' bins)")
}
* by(): the switch counts the pooled x; each group's values are its bins
preserve
quietly binscatter y x1, absorb(g) by(k) nodraw savedata(_bs_count) replace
quietly import delimited _bs_count.csv, clear
local nb = _N
restore
capture erase _bs_count.csv
capture erase _bs_count.do
capture quietly cbinscatter y x1, absorb(g) by(k) nograph
local nc = 0
if !_rc {
    matrix _cb_b = e(bindata)
    forvalues r = 1/`=rowsof(_cb_b)' {
        if _cb_b[`r', 2] < . local ++nc
    }
    matrix drop _cb_b
}
if `nc' == `nb' test_pass "P3-12 discrete switch: by(k) (`nb' bins)"
else test_fail "P3-12 discrete switch: by(k)" "binscatter `nb' bins, cbinscatter `nc'"

* Clean up helpers
capture program drop ctools_binsreg_reference
capture program drop compare_binscatter_bins _cbin_bs
capture program drop compare_binsreg_bins _cbin_br _cbin_check _cbin_coefs
capture mata: mata drop _cbin_csvcmp()

* End of cbinscatter validation
* weighted quantile bins follow _pctile's tie rule, as binscatter
capture noisily {
    clear
    set obs 10
    generate x = _n
    generate y = x^2
    generate w = cond(_n <= 5, 1, 1 + 2e-7)
    quietly binscatter y x [aw=w], nq(2) genxq(qb)
    quietly cbinscatter y x [aw=w], nq(2) genxq(qc) nograph
    assert qb == qc
}
if _rc test_fail "weighted quantile bins follow _pctile's tie rule, as binscatter" "r(`=_rc')"
else test_pass "weighted quantile bins follow _pctile's tie rule, as binscatter"

* savedata() writes nothing when the graph fails
capture noisily {
    sysuse auto, clear
    tempfile anchor
    local stem = substr("`anchor'", 1, strrpos("`anchor'", ".") - 1) + "_h03"
    capture cbinscatter price mpg, savedata("`stem'") replace xtitel("a")
    assert _rc != 0
    capture confirm file "`stem'.dta"
    assert _rc == 601
    capture confirm file "`stem'.do"
    assert _rc == 601
}
if _rc test_fail "savedata() writes nothing when the graph fails" "r(`=_rc')"
else test_pass "savedata() writes nothing when the graph fails"

noi print_summary "cbinscatter"
}

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
