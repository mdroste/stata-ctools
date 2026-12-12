/* cbinscatter's saved bins equal the computed bins, its graph options change
   the rendered graph as binscatter's do, reportreg reports the fit of the
   plotted line, and nograph draws nothing. */
do tests/stata/lib/validate_setup.do
do tests/stata/lib/coverage_helpers.do
quietly {
/* Diagnostic output must be meaningful, and saved bins must equal the
   computed bins including their counts, not merely exist on disk. */
forvalues variant=1/3 {
    coverage_fixture `variant'
    tempfile bins
    cbinscatter y x, by(group) nquantiles(10) savedata("`bins'") nograph
    matrix computed=e(bindata)
    preserve
    use `bins', clear
    mkmat by_group bin_id x_mean y_mean n_obs, matrix(saved)
    mata: expected=st_matrix("computed"); expected=select(expected,expected[,2]:<.); st_matrix("computed",expected)
    matrix_min_sigfigs computed saved
    assert r(min_sigfigs)>=$DEFAULT_SIGFIGS
    restore
    test_pass "savedata all bin values and counts variant `variant'"
}

/* Check actual rendered marker shapes/colors/text, not acceptance of options. */
forvalues variant=1/3 {
    coverage_fixture `variant'
    coverage_graph, reference(binscatter y x, nquantiles(10) title(COVERAGE_TITLE) xtitle(COVERAGE_X) ytitle(COVERAGE_Y) colors(red blue)) ///
        candidate(cbinscatter y x, nquantiles(10) title(COVERAGE_TITLE) xtitle(COVERAGE_X) ytitle(COVERAGE_Y) colors(red blue)) ///
        name("graph titles colors `variant'") text("COVERAGE_TITLE COVERAGE_X COVERAGE_Y #FF0000 #0000FF")
    coverage_graph, reference(binscatter y x, nquantiles(10) msymbols(D)) ///
        candidate(cbinscatter y x, nquantiles(10) msymbols(D)) name("graph marker symbols `variant'")
    coverage_graph, reference(binscatter y x, nquantiles(10) by(group) legend(label(1 COVERAGE_LEGEND))) ///
        candidate(cbinscatter y x, nquantiles(10) by(group) legend(label(1 COVERAGE_LEGEND))) ///
        name("graph legend `variant'") text("COVERAGE_LEGEND")
    tempfile label_svg
    cbinscatter y x, nquantiles(10) mlabels(COVERAGE_MARKER_LABEL)
    graph export "`label_svg'.svg", as(svg) replace
    mata: fh=fopen(st_local("label_svg")+".svg","r"); svg=fread(fh,10000000); fclose(fh)
    mata: st_local("label_present",strofreal(strpos(svg,"COVERAGE_MARKER_LABEL")>0))
    if !`label_present' test_fail "mlabels rendered text `variant'" "requested marker label absent from SVG"
    else test_pass "mlabels rendered text `variant'"
    erase "`label_svg'.svg"
    foreach line in lfit qfit {
        local regressors x
        if "`line'"=="qfit" local regressors c.x##c.x
        regress y `regressors'
        local intercept=_b[_cons]
        local slope=_b[x]
        local fit_n=e(N)
        local fit_r2=e(r2)
        if "`line'"=="qfit" local quadratic=_b[c.x#c.x]
        cbinscatter y x, linetype(`line') reportreg nograph
        matrix fit=e(coefs)
        matrix stats=e(fit_stats)
        sigfigs `intercept' `=fit[1,1]'
        assert r(sigfigs)>=$DEFAULT_SIGFIGS
        sigfigs `slope' `=fit[1,2]'
        assert r(sigfigs)>=$DEFAULT_SIGFIGS
        if "`line'"=="qfit" {
            sigfigs `quadratic' `=fit[1,3]'
            assert r(sigfigs)>=$DEFAULT_SIGFIGS
        }
        assert stats[1,2]==`fit_n'
        sigfigs `fit_r2' `=stats[1,1]'
        assert r(sigfigs)>=$DEFAULT_SIGFIGS
        test_pass "`line' reportreg coefficients and fit `variant'"
    }
}
}

* nograph, on the data the civreghdfe factor-display checks use
* (commands/civreghdfe/display_options.do)
forvalues variant=1/3 {
    coverage_fixture `variant'
    gen double duplicate_x=x
    replace h=floor(15*runiform())
    drop if group==2 & h==1
    graph drop _all
    cbinscatter y x, nograph
    capture graph describe
    if !_rc test_fail "nograph `variant'" "nograph unexpectedly creates a graph"
    else test_pass "nograph `variant'"
}
print_summary "cbinscatter graph options and savedata"
global CTOOLS_TEST_COMPLETE "checks"
