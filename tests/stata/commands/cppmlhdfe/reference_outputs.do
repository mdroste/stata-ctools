* Omission stripes, analytically identified means and pruning.
do tests/stata/lib/validate_setup.do
set seed 12487
set obs 400
gen g=ceil(_n/20)
gen x=mod(floor((_n-1)/2),2)
gen a=mod(_n,3)
gen double y=5
foreach opts in "" "absorb(g)" {
    quietly ppmlhdfe y x i.a, `opts'
    local names : colfullnames e(b)
    matrix V=e(V)
    quietly cppmlhdfe y x i.a, `opts'
    assert "`: colfullnames e(b)'"=="`names'" & "`: colfullnames e(V)'"=="`names'"
    assert "`: rowfullnames e(V)'"=="`names'"
    assert mreldif(e(V),V)<1e-7
}
test_pass "constant outcomes retain the same omitted and base stripes as ppmlhdfe"

* In each g,x cell the two offsets receive shares proportional to exp(off).
* The exact within-group log rate ratio is ln(3). Neither the working
* response nor the sandwich residual alone resolves eta at the mean floor.
replace y = 2*3^x*(1+mod(g,3))
gen double off = cond(mod(_n,2),30,-30)
gen double ex = exp(off)
gen double shift = off+10
gen double truth = ln(2*y)-ln(exp(30)+exp(-30))+off
gen double l = y*truth - exp(truth) - lngamma(y+1)
gen double dv = 2*(exp(truth)-y+y*(ln(y)-truth))
quietly summarize l, meanonly
scalar true_ll = r(sum)
quietly summarize dv, meanonly
scalar true_dev = r(sum)
foreach arg in "offset(off)" "offset(shift)" "exposure(ex)" {
    quietly cppmlhdfe y x, absorb(g) `arg' d(sum_fe) tolerance(1e-12)
    assert e(sample) & e(num_separated)==0
    assert reldif(_b[x],ln(3))<1e-7
    assert reldif(e(ll),true_ll)<1e-7 & reldif(e(deviance),true_dev)<1e-7
    quietly predict double fitted, eta
    quietly predict double score, response
    assert reldif(fitted,truth)<1e-7
    quietly summarize score if x, meanonly
    assert abs(r(mean))<1e-7
    drop sum_fe fitted score
}
test_pass "log means, slope, score, likelihood and deviance with extreme offsets and exposures"

clear
set obs 500
gen g=mod(_n,17)
gen h=mod(_n,13)
gen double x=rnormal()
gen y=1+rpoisson(exp(x/4))
foreach leaf in 0 1 {
    if `leaf' replace g=99 in 1
    quietly ppmlhdfe y x, absorb(g h) d(before) keepsingletons prune
    gen byte used=e(sample)
    predict double res_before, response
    scalar nsep=e(num_separated)
    quietly cppmlhdfe y x, absorb(g h) d(after) keepsingletons prune compat(ppmlhdfe)
    assert e(pruned)==1 & e(num_pruned)==`leaf'
    assert e(sample)==used & e(num_separated)==nsep
    predict double res_after, response
    assert before==after & res_before==res_after
    drop before after res_before res_after used
}
test_pass "installed PPML leaf removal, sample, fitted effects and pruning counts"

* Normalizations in disconnected components need not agree separately.
replace g=g+100 if _n>250
replace h=h+100 if _n>250
quietly cppmlhdfe y x, absorb(g_fe=g h_fe=h) d(total) tolerance(1e-12)
quietly predict double eta, eta
assert reldif(g_fe+h_fe,total)<1e-7 if e(sample)
assert reldif(eta,_b[_cons]+_b[x]*x+total)<1e-7 if e(sample)
test_pass "reconstructed effects and predictors across two disconnected components"
print_summary "PPML reference outputs"
global CTOOLS_TEST_COMPLETE "checks"
