* The wild bootstrap's weights (build/_ctools_hdfe_boot.ado
* wilddraw): for the same seed they are
* boottest's. Gate: a replicate-by-replicate WCR computed in Mata from the
* drawn weights reproduces boottest's bootstrap statistics (svmat, in
* replicate order) and its p-value, for every weight type, for enumeration
* and for the observation-level bootstrap.

do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/bootstrap_reference.do"

quietly {

noi di as text "Running wild bootstrap draw checks..."

capture which boottest
if _rc {
    test_skip "wild draws against boottest" "boottest is not installed"
}
else {
    print_section "Weights against boottest's statistics"

    * Oracle ratios t*_b / t against boottest's (its small-sample factor
    * multiplies both); p by boottest's rule, ties within rounding not counted
    capture program drop _wild_vs_boottest
    program define _wild_vs_boottest, rclass
        syntax, k(integer) cl(varname)
        tempname dist
        matrix `dist' = r(dist)
        local t_bt = r(t)
        local p_bt = r(p)
        local reps_bt = r(reps)
        mata: _wv_X = st_data(., "tenure ttl_exp"), J(st_nobs(), 1, 1)
        mata: _wv_t = _bsref_wild_t(_wv_X, st_data(., "ln_wage"), st_data(., "`cl'"), `k', _wv_V)
        mata: _wv_d = st_matrix("`dist'")
        mata: st_local("maxdiff", strofreal(max(abs(_wv_t[|2 \ .|] :/ _wv_t[1] - _wv_d :/ `t_bt')), "%21.0g"))
        mata: st_local("p", strofreal(sum(abs(_wv_t[|2 \ .|]) :> abs(_wv_t[1]) * (1 + 1e-10)) / (rows(_wv_t) - 1), "%21.0g"))
        mata: mata drop _wv_X _wv_t _wv_d
        return scalar maxdiff = `maxdiff'
        return scalar p = `p'
        return scalar p_bt = `p_bt'
        return scalar reps_bt = `reps_bt'
    end

    webuse nlswork, clear
    keep if inrange(idcode, 1, 40) & !missing(ln_wage, tenure, ttl_exp)
    sort idcode year
    egen long cl = group(idcode)
    summarize cl, meanonly
    local C = r(max)
    regress ln_wage tenure ttl_exp, vce(cluster idcode)
    foreach type in rademacher mammen webb normal gamma {
        set seed 8
        boottest tenure, reps(19) seed(8) weighttype(`type') svmat nograph noci
        local state_bt = c(rngstate)
        set seed 8
        _ctools_hdfe_boot wilddraw, clusters(`C') reps(19) type(`type')
        local state_wd = c(rngstate)
        local enum = r(enumerate)
        mata: _wv_V = _ctools_wild_v
        boottest tenure, reps(19) seed(8) weighttype(`type') svmat nograph noci
        _wild_vs_boottest, k(1) cl(cl)
        if `enum' == 0 & r(maxdiff) < 1e-8 & abs(r(p) - r(p_bt)) < 1e-12 & "`state_wd'" == "`state_bt'" ///
            test_pass "`type': each replicate's statistic and the p-value equal boottest's (`C' clusters)"
        else test_fail "`type' weights" "max diff `r(maxdiff)'; p `r(p)' vs `r(p_bt)'; same state `=("`state_wd'" == "`state_bt'")'"
    }

    * Enumeration: no draws, boottest's order of the 2^C sign vectors
    keep if cl <= 8
    regress ln_wage tenure ttl_exp, vce(cluster idcode)
    set seed 9
    local state0 = c(rngstate)
    _ctools_hdfe_boot wilddraw, clusters(8) reps(999) type(rademacher)
    local enum = r(enumerate)
    local reps = r(reps)
    local same = (c(rngstate) == "`state0'")
    mata: _wv_V = _bsref_wild_enum(8)
    boottest ttl_exp, reps(999) seed(9) svmat nograph noci
    _wild_vs_boottest, k(2) cl(cl)
    if `enum' == 1 & `reps' == 256 & r(reps_bt) == 256 & `same' & r(maxdiff) < 1e-8 & abs(r(p) - r(p_bt)) < 1e-12 ///
        test_pass "enumeration: 256 sign vectors in boottest's order, no draw, same p-value"
    else test_fail "enumeration" "enum `enum' reps `reps'/`r(reps_bt)' same state `same' diff `r(maxdiff)' p `r(p)' vs `r(p_bt)'"

    * noenumerate draws instead
    set seed 9
    _ctools_hdfe_boot wilddraw, clusters(8) reps(999) type(rademacher) noenumerate
    local enum = r(enumerate)
    local reps = r(reps)
    mata: st_local("cols", strofreal(cols(_ctools_wild_v)))
    if `enum' == 0 & `reps' == 999 & `cols' == 999 & c(rngstate) != "`state0'" ///
        test_pass "noenumerate draws 999 replicates"
    else test_fail "noenumerate" "enumerate `enum' reps `reps' cols `cols'"

    * Observation-level bootstrap (vce(robust)): one weight per row, in data order
    webuse nlswork, clear
    keep if inrange(idcode, 1, 12) & !missing(ln_wage, tenure, ttl_exp)
    sort idcode year
    gen long row = _n
    regress ln_wage tenure ttl_exp, vce(robust)
    set seed 10
    _ctools_hdfe_boot wilddraw, clusters(`=_N') reps(29) type(webb)
    mata: _wv_V = _ctools_wild_v
    boottest tenure, reps(29) seed(10) weighttype(webb) svmat nograph noci
    _wild_vs_boottest, k(1) cl(row)
    if r(maxdiff) < 1e-8 & abs(r(p) - r(p_bt)) < 1e-12 ///
        test_pass "robust: one weight per observation, in data order"
    else test_fail "robust" "max diff `r(maxdiff)'; p `r(p)' vs `r(p_bt)'"
    mata: mata drop _wv_V
}

print_section "Helper subcommands"

clear
set obs 10
set seed 11
_ctools_hdfe_boot wilddraw, clusters(7) reps(12) type(normal)
_ctools_hdfe_boot wildweights, first(4) count(3) generate(wv)
local wvars `r(varlist)'
* packed replicate after replicate: 21 values in 3 variables of 10
* observations, replicate 5 spanning wv1 and wv2
mata: st_local("ok", strofreal(_bsref_packed("wv", 0, 21) == vec(_ctools_wild_v[., 4..6])))
capture confirm variable wv4
if `ok' == 1 & "`wvars'" == "wv1 wv2 wv3" & _rc ///
    test_pass "wildweights: replicates 4-6 packed in order into wv1-wv3"
else test_fail "wildweights" "ok `ok' vars `wvars'"

* Five standard errors, derived from sample size and each distribution's
* fourth central moment, replace a fixed 1% allowance. For Rademacher the
* variance is determined by the mean and the exact {-1, 1} support.
foreach type in mammen webb gamma rademacher normal {
    set seed 13
    _ctools_hdfe_boot wilddraw, clusters(5000) reps(400) type(`type') noenumerate
    mata: st_local("m", strofreal(mean(vec(_ctools_wild_v)), "%24.17g"))
    mata: st_local("v", strofreal(variance(vec(_ctools_wild_v)), "%24.17g"))
    mata: st_local("n", strofreal(length(_ctools_wild_v)))
    local mu4 = cond("`type'" == "mammen", 2, cond("`type'" == "webb", 7/6, cond("`type'" == "gamma", 4.5, 3)))
    local var_se = sqrt((`mu4' - (`n'-3)/(`n'-1))/`n')
    local var_ok = abs(`v'-1) <= 5*`var_se'
    local support_ok = 1
    if "`type'" == "mammen" {
        local roundoff = 16*c(epsdouble)
        mata: st_local("support_ok", strofreal(all(abs(_ctools_wild_v :- (1-sqrt(5))/2) :< `roundoff' :| abs(_ctools_wild_v :- (1+sqrt(5))/2) :< `roundoff')))
    }
    if "`type'" == "rademacher" {
        mata: st_local("support_ok", strofreal(all(abs(_ctools_wild_v) :== 1)))
        * |mean| <= 5/sqrt(n) implies |s^2-1| <= (1+5^2)/(n-1).
        local var_ok = abs(`v'-1) <= 26/(`n'-1)
    }
    if `n' == 5000*400 & abs(`m') <= 5/sqrt(`n') & `var_ok' & `support_ok' ///
        test_pass "`type': support and sampling-error bounds for moments"
    else test_fail "`type' moments" "mean `m' variance `v'"
}

_ctools_hdfe_boot wildclear
capture mata: mata describe _ctools_wild_v
local cleared = _rc
capture _ctools_hdfe_boot wildweights, first(1) count(1) generate(zz)
if `cleared' & _rc == 198 test_pass "wildclear drops the draws; wildweights then refuses"
else test_fail "wildclear" "describe rc `cleared'; wildweights rc `=_rc'"

capture _ctools_hdfe_boot wilddraw, clusters(5) reps(10) type(uniform)
local rc1 = _rc
set seed 14
_ctools_hdfe_boot wilddraw, clusters(5) reps(10) type(normal)
capture _ctools_hdfe_boot wildweights, first(9) count(3) generate(zz)
if `rc1' == 198 & _rc == 198 test_pass "wilddraw and wildweights refuse bad input"
else test_fail "wild input errors" "type rc `rc1'; range rc `=_rc'"
_ctools_hdfe_boot wildclear

noi print_summary "wild_draws"
}

    global CTOOLS_TEST_COMPLETE "checks"
