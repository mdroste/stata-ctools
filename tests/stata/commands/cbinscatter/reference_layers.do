* cbinscatter selection, inference and classic draws
do "tests/stata/lib/validate_setup.do"

capture noisily {
    clear
    set obs 750
    gen byte x = mod(_n,53)
    gen int y = _n
    gen byte w = mod(_n,7)+1
    set seed 7432
    set sortseed 2138
    quietly binscatter y x [aw=w], n(6) randcut(.4) genxq(expected) nodraw
    local state = c(rngstate)
    set seed 7432
    set sortseed 2138
    quietly cbinscatter y x [aw=w], n(6) randcut(.4) genxq(actual) nodraw compat(binscatter7)
    assert c(rngstate)=="`state'"
    assert expected==actual
    capture binscatter y x, n(6) randcut(.4) nofastxtile nodraw
    local bad=_rc
    capture cbinscatter y x, n(6) randcut(.4) nofastxtile nodraw compat(binscatter7)
    * The pin prints a diagnostic and exits without an explicit failure code.
    assert _rc==`bad' & `bad'==0
}
if _rc test_fail "weighted classic draws reproduce the reference RNG and bin indicators" "r(`=_rc')"
else test_pass "weighted classic draws reproduce the reference RNG and bin indicators"

capture noisily {
    clear
    set seed 731820
    set obs 600
    gen double x = runiform()
    gen double y = x^2+rnormal()
    gen byte g=mod(_n,2)
    foreach spec in "nbins(4) binspos(es) by(g) samebinsby" "binspos(0.15 0.33 0.54)" "binsmethod(rot) pselect(1) sselect(1)" "binsmethod(dpi) dfcheck(10 20)" "nbins(5) dots(1 1) line(2 2) deriv(1) ci(2 2) cb(2 2) nsims(40) simsgrid(10) simsseed(231) vce(robust) polyreg(3) polyregcigrid(3)" {
        tempfile ref out
        tempname nb counts crit rot dpi
        set seed 331990
        preserve
        quietly binsreg y x, `spec' savedata(`ref') replace nodraw
        matrix `nb' = e(nbins_by)
        matrix `counts' = e(N_by)
        matrix `crit' = e(cval_by)
        matrix `rot' = e(imse_var_rot)
        matrix `dpi' = e(imse_bsq_dpi)
        local p = e(dots_p)
        local smooth = e(dots_s)
        restore
        set seed 331990
        quietly cbinscatter y x, `spec' savedata(`out') replace nodraw compat(binsreg)
        assert mreldif(e(nbins_by),`nb')==0 & mreldif(e(N_by),`counts')==0
        assert mreldif(e(cval_by),`crit')==0 & mreldif(e(imse_var_rot),`rot')==0
        assert mreldif(e(imse_bsq_dpi),`dpi')==0
        assert e(dots_p)==`p' & e(dots_s)==`smooth'
        preserve
        use `out', clear
        cf _all using `ref', all
        restore
    }
}
if _rc test_fail "partitions, selection constants, saved grids and simulated intervals agree with binsreg" "r(`=_rc')"
else test_pass "partitions, selection constants, saved grids and simulated intervals agree with binsreg"

capture noisily {
    tempfile plotted expected disabled entry
    tempname graphname refgraph
    local controls nbins(6) by(g) samebinsby bycolors(navy green) bysymbols(O D) bylpatterns(solid dash) plotxrange(.2 .8)
    preserve
    quietly binsreg y x, `controls' savedata(`expected') replace name(`refgraph') nodraw
    quietly graph describe `refgraph'
    graph drop `refgraph'
    * Older binsreg versions disallow savedata() together with noplot.
    * Test the installed rule independently of the positive graph case.
    quietly binsreg y x, `controls' savedata(`disabled') replace noplot
    capture confirm file `disabled'
    local disabled_rc = _rc
    restore
    quietly cbinscatter y x, `controls' savedata(`entry') replace noplot compat(binsreg)
    capture confirm file `entry'
    assert _rc == `disabled_rc'
    quietly cbinscatter y x, `controls' savedata(`plotted') replace name(`graphname') nodraw compat(binsreg)
    quietly graph describe `graphname'
    graph drop `graphname'
    use `plotted', clear
    cf _all using `expected'
    if !`disabled_rc' {
        cf _all using `disabled'
        cf _all using `entry'
    }
}
if _rc test_fail "graph styling and range filters preserve the binsreg result grid" "r(`=_rc')"
else test_pass "graph styling and range filters preserve the binsreg result grid"

* method(binsreg) evaluates factor-variable terms at 0 and the other controls
* at their means, for the points and the polyreg() line
capture noisily {
    clear
    set obs 1200
    set seed 42
    gen double x = rnormal()
    gen byte g = 1 + mod(_n, 4)
    gen byte h = runiform() < .3
    gen double z = x + rnormal()
    gen double y = x + .7*g + 2*h + z + rnormal()
    gen byte fe = 1 + mod(_n, 25)
    tempfile points
    foreach spec in "z" "i.g" "z i.g" "z i.g i.h" "c.z#i.g" "z i.g, absorb(fe)" {
        gettoken controls rest : spec, parse(",")
        local absorb = subinstr("`rest'", ",", "", 1)
        preserve
        quietly binsreg y x `controls', `absorb' nbins(8) polyreg(1) savedata(`points') replace nodraw
        use `points', clear
        quietly regress poly_fit poly_x
        scalar slope = _b[poly_x]
        scalar constant = _b[_cons]
        quietly keep if !missing(dots_fit)
        sort dots_x
        mkmat dots_fit, matrix(expected)
        restore
        quietly cbinscatter y x, controls(`controls') `absorb' method(binsreg) nquantiles(8) nograph
        matrix actual = e(bindata)
        matrix actual = actual[1..., 4]
        matrix fit = e(coefs)
        di "`spec': dots " mreldif(actual, expected) " cons " reldif(fit[1, 1], constant) " slope " reldif(fit[1, 2], slope)
        assert mreldif(actual, expected) < 1e-6
        assert reldif(fit[1, 1], constant) < 1e-5 & reldif(fit[1, 2], slope) < 1e-5
    }
}
if _rc test_fail "method(binsreg) with factor-variable controls: points and line as binsreg's" "r(`=_rc')"
else test_pass "method(binsreg) with factor-variable controls: points and line as binsreg's"
print_summary "cbinscatter selection, inference and classic draws"
global CTOOLS_TEST_COMPLETE "checks"
