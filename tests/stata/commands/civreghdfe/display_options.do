/* civreghdfe's display options change what is displayed as ivreghdfe's do;
   sw is refused; noreturn leaves the previous estimation results in place. */
do tests/stata/lib/validate_setup.do
do tests/stata/lib/coverage_helpers.do
quietly {
/* These parsed options explicitly reject unsupported interfaces. Such a test
   proves rejection, not output equivalence or feature implementation. */
coverage_fixture 1
foreach command in "civreghdfe y x (endog=z z2), sw" {
    tempfile before
    save `before', replace
    capture `command'
    local rc=_rc
    capture cf _all using `before'
    if `rc'==198 & !_rc test_pass "unsupported interface rejected: `command'"
    else test_fail "unsupported interface rejected: `command'" "rc=`rc' (198), data unchanged=`=!_rc'"
}
}

/* Presentation controls must change the actual displayed output. */
forvalues variant=1/3 {
    coverage_fixture `variant'
    foreach opt in "level(90)" "eform(Effect)" "title(COVERAGE_TITLE)" "subtitle(COVERAGE_SUBTITLE)" "depname(OUTCOME)" {
        local expected "90%"
        if strpos("`opt'","eform") local expected "Effect"
        if strpos("`opt'","title(") local expected "COVERAGE_TITLE"
        if strpos("`opt'","subtitle(") local expected "COVERAGE_SUBTITLE"
        if strpos("`opt'","depname") local expected "OUTCOME"
        local display_check has("`expected'")
        if strpos("`opt'","eform") | strpos("`opt'","depname") local display_check table
        local reference ivreghdfe y x (endog=z z2), absorb(g) `opt'
        if strpos("`opt'","eform") local reference coverage_iv_replay, estimate(ivreghdfe y x (endog=z z2), absorb(g)) display(`opt')
        coverage_display, reference(`reference') ///
            candidate(civreghdfe y x (endog=z z2), absorb(g) `opt') name("IV display `opt' `variant'") `display_check'
    }
    foreach opt in noheader nofooter nooutput noid {
        local absent "number of obs"
        if "`opt'"=="nofooter" local absent "instrumented:"
        if "`opt'"=="nooutput" local absent "conf. interval"
        if "`opt'"=="noid" local absent "underidentification test"
        coverage_display, reference(ivreghdfe y x (endog=z z2), absorb(g) `opt') ///
            candidate(civreghdfe y x (endog=z z2), absorb(g) `opt') name("IV display `opt' `variant'") absent("`absent'")
    }
    coverage_display, reference(ivreghdfe y x (endog=z z2), absorb(g) first) ///
        candidate(civreghdfe y x (endog=z z2), absorb(g) first) name("IV first-stage display `variant'") has("first.stage regression")
    coverage_display, reference(ivreghdfe y x (endog=z z2), absorb(g) rf) ///
        candidate(civreghdfe y x (endog=z z2), absorb(g) rf) name("IV reduced-form display `variant'") has("reduced.form regression")
    // Factor interactions, a collinear regressor, and an empty cell make these
    // formatting switches observable, instead of testing irrelevant OLS data.
    // h is drawn independently of the absorbed g: with the fixture's h, group
    // is a function of (g,h), and ivreghdfe 1.1.4 then misreports the
    // interaction coefficients (zeros with standard errors, missing standard
    // errors) where ivreg2 with partialled g dummies agrees with civreghdfe.
    gen double duplicate_x=x
    replace h=floor(15*runiform())
    drop if group==2 & h==1
    foreach opt in "plus" "noomitted" "omitted" "vsquish" "noemptycells" "baselevels" "allbaselevels" {
        coverage_display, reference(coverage_iv_replay, estimate(ivreghdfe y x duplicate_x i.group##i.h (endog=z z2), absorb(g)) display(`opt')) ///
            candidate(civreghdfe y x duplicate_x i.group##i.h (endog=z z2), absorb(g) `opt') ///
            name("IV factor display `opt' `variant'") table
    }
}

quietly {
/* No-return is a timing extension: it must not publish a new estimation result. */
coverage_fixture 1
regress y z
matrix before_b=e(b)
matrix before_V=e(V)
local before_cmd "`e(cmd)'"
local before_N=e(N)
civreghdfe y x (endog=z z2), absorb(g) noreturn
local rc=_rc
capture noisily {
    assert `rc'==0
    assert "`e(cmd)'"=="`before_cmd'" & e(N)==`before_N'
    assert mreldif(before_b,e(b))==0 & mreldif(before_V,e(V))==0
    assert "`: colfullnames e(b)'"=="`: colfullnames before_b'"
}
if _rc test_fail "IV noreturn preserves previous results" "r(`=_rc')"
else test_pass "IV noreturn preserves previous results"
}
print_summary "civreghdfe display options"
global CTOOLS_TEST_COMPLETE "checks"
