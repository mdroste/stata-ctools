do tests/stata/lib/validate_setup.do
set seed 15213
do tests/stata/lib/logged_output.do

capture noisily {
    sysuse auto, clear
    version 12: quietly qreg price mpg [aw=weight]
    matrix b = e(b)
    matrix V = e(V)
    predict double p
    version 12: quietly cqreg price mpg [aw=weight]
    assert mreldif(e(b), b) == 0 & mreldif(e(V), V) == 0
    predict double p2
    assert p == p2
    version 12: quietly cqreg
    capture version 13: cqreg price mpg [aw=weight]
    assert _rc == 101
}
if _rc test_fail "legacy analytic weights, standard errors, fitted values and replay" "r(`=_rc')"
else test_pass "legacy analytic weights, standard errors, fitted values and replay"

capture noisily {
    sysuse auto, clear
    tempfile out
    run_logged `out' : qreg price mpg weight, wlsiter(3) trace log
    matrix b = e(b)
    log_lines `out' "Sum of abs. weighted deviations"
    local n = r(n)
    run_logged `out' : cqreg price mpg weight, wlsiter(3) trace log compat(qreg)
    assert mreldif(b, e(b)) == 0 & "`e(cmd)'" == "qreg"
    log_lines `out' "WLS sum of weighted deviations"
    assert r(n)==3
    log_lines `out' "Sum of abs. weighted deviations"
    assert r(n) == `n' & `n' > 1
    quietly cqreg, level(90) compat(qreg)
    run_logged `out' : cqreg price mpg weight, wlsiter(2) nolog compat(qreg)
    log_lines `out' "Sum of abs. weighted deviations"
    assert r(n) == 0
}
if _rc test_fail "original WLS starts and trace produce the same iteration log" "r(`=_rc')"
else test_pass "original WLS starts and trace produce the same iteration log"

capture noisily {
    sysuse auto, clear
    generate double tiny = mpg * 1e-8
    generate g = mod(_n, 9)
    foreach scale in 1 1e-7 1e-10 {
        generate double y = `scale' * price
        set sortseed 8231
        quietly qreg y tiny weight, vce(excluster g)
        matrix V = e(V)
        local rank = e(rank)
        local df = e(df_r)
        predict double std, stdp
        set sortseed 8231
        quietly cqreg y tiny weight, vce(excluster g) compat(qreg)
        assert mreldif(V,e(V)) == 0 & e(rank)==`rank' & e(df_r)==`df'
        predict double actual, stdp
        assert actual == std
        drop std actual y
    }
}
if _rc test_fail "scaled dependent variables and small regressors use qreg cluster scores on request" "r(`=_rc')"
else test_pass "scaled dependent variables and small regressors use qreg cluster scores on request"

capture noisily {
    sysuse auto, clear
    if c(stata_version)>=17 {
        quietly bayes, mcmcsize(50) burnin(10) rseed(34) dryrun: qreg price mpg
        capture quietly bayes, mcmcsize(50) burnin(10) rseed(34) dryrun: cqreg price mpg
        assert _rc==198
        quietly collect: cqreg price mpg
        assert e(N)==74
    }
    quietly mfp: qreg price mpg
    capture quietly mfp: cqreg price mpg
    assert _rc==198
    gen t = _n
    tsset t
    tempfile roll
    quietly rolling _b, window(65) saving(`roll'): cqreg price mpg
    assert _N==74
    use `roll', clear
    assert _N==10 & !missing(_b_mpg)
}
if _rc test_fail "prefix dispatch on command names, collection and rolling estimates" "r(`=_rc')"
else test_pass "prefix dispatch on command names, collection and rolling estimates"

capture noisily {
    sysuse auto, clear
    sort foreign
    quietly by foreign: qreg price mpg if weight>2000 [fw=rep78], quantile(.25)
    matrix b = e(b)
    local n = e(N)
    gen byte expected = e(sample)
    quietly by foreign: cqreg price mpg if weight>2000 [fw=rep78], quantile(.25) compat(qreg)
    assert mreldif(b,e(b))==0 & e(N)==`n' & e(sample)==expected
    version 12: quietly by foreign: qreg price mpg [aw=weight]
    matrix b = e(b)
    version 12: quietly by foreign: cqreg price mpg [aw=weight]
    assert mreldif(b,e(b))==0 & e(sample)==foreign
}
if _rc test_fail "grouped qreg retains qualifiers, quantiles, weights and sample" "r(`=_rc')"
else test_pass "grouped qreg retains qualifiers, quantiles, weights and sample"

print_summary "qreg reference solver"
global CTOOLS_TEST_COMPLETE "checks"
