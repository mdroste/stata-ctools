* cqreg releases the previous estimation results before it marks its sample
* (a new e(sample) posted while the old one is held costs a pass over the
* data), but only where qreg could not still refuse the model: every refusal
* qreg makes before it estimates keeps them, in both commands, with the same
* return code. A fit that fails leaves none, in both.
do tests/stata/lib/validate_setup.do
clear
set seed 5
quietly set obs 200
generate double y = rnormal()
generate double x = rnormal()
generate double w = runiform() + 0.5
generate double w15 = 1.5
generate double wneg = cond(_n == 5, -1, 1)
generate double wz = 0
generate long gneg = cond(_n == 3, -1, mod(_n, 3))
generate double gfrac = cond(_n == 3, 1.5, mod(_n, 3))
generate double ycon = 1
generate byte gfac = mod(_n, 3)
generate double xmis = .
generate double wmis = .
generate double w2 = cond(_n <= 2, 1, .)

* options, the if, in and weight expressions, marksample's weight rules
* (noninteger fweight, negative weights, zero weights), factor-variable
* values, no or too few observations, syntax; then fits that fail
foreach spec in "y x, quantile(150)" "y x, wlsiter(0)" "y x, nosuch" "y x, vce(bogus)" ///
    "y x, vce(robust, residual)" "y x [pw=w], vce(iid)" "y x [pw=w], vce(, residual)" ///
    "y x if nosuch > 0" "y x in 5/3" "y x in 300/400" "y x [fw=nosuch]" "y x [fw=w15]" ///
    "y x [fw=wneg]" "y x [pw=wneg]" "y x [fw=wz]" "y i.gneg" "y i.gfrac" "y x i.gneg [fw=w15]" ///
    "y x if x > 100" "y xmis" "y x in 1" "y x in 1/2" "y x if e(N) > 1e9" ///
    "y x [aw=w]" "y L.x" "y nosuchvar" "y x, iterate(1)" "ycon x" "y x in 1/3" ///
    "i.gfac x" "2.gfac x" "c.y#c.w x" "c.y x" {
    quietly regress y x
    capture quietly qreg `spec'
    local qrc = _rc
    local qkeep = ("`e(cmd)'" == "regress")
    quietly regress y x
    capture quietly cqreg `spec'
    local crc = _rc
    local ckeep = ("`e(cmd)'" == "regress")
    if (`qrc' | "`spec'" == "c.y x") & `crc' == `qrc' & `ckeep' == `qkeep' {
        test_pass `"previous results after: `spec' (r(`qrc'), kept `qkeep')"'
    }
    else test_fail `"previous results after: `spec'"' "qreg r(`qrc') keeps `qkeep', cqreg r(`crc') keeps `ckeep'"
}

* missing weights are outside the sample in the early check as in marksample:
* all missing (r(2000)) or two left (r(2001)) keeps them, as qreg; two
* observations of a constant-only model (r(2001), kept) and as many
* observations as parameters (qreg's perfect fit, r(498), not kept)
foreach spec in "y x [fw=wmis]" "y x [pw=wmis]" "y x [iw=wmis]" "y x [fw=w2]" ///
    "y x [pw=w2]" "y x [iw=w2]" "y in 1/2" "y x w in 1/3" {
    quietly regress y x
    capture quietly qreg `spec'
    local qrc = _rc
    local qkeep = ("`e(cmd)'" == "regress")
    quietly regress y x
    capture quietly cqreg `spec'
    local crc = _rc
    local ckeep = ("`e(cmd)'" == "regress")
    if `qrc' & `crc' == `qrc' & `ckeep' == `qkeep' {
        test_pass `"previous results after: `spec' (r(`qrc'), kept `qkeep')"'
    }
    else test_fail `"previous results after: `spec'"' "qreg r(`qrc') keeps `qkeep', cqreg r(`crc') keeps `ckeep'"
}

* cqreg's own refusals keep them too: a cluster variable that is not there
* (qreg r(198)), a negative iweight (qreg fits it)
foreach spec in "y x, vce(cluster nosuch)" "y x [iw=wneg]" "y x [iw=wneg], vce(robust)" {
    quietly regress y x
    capture quietly cqreg `spec'
    local crc = _rc
    if `crc' & "`e(cmd)'" == "regress" test_pass `"previous results after: `spec' (r(`crc'))"'
    else test_fail `"previous results after: `spec'"' "cqreg r(`crc') e(cmd) `e(cmd)'"
}

* the if and weight expressions read r() as the caller left it, also with
* options whose parsing replaces r()
quietly summarize x
scalar xmean = r(mean)
quietly cqreg y x if x > scalar(xmean), vce(robust, hsheather)
local n_value = e(N)
matrix b_value = e(b)
quietly summarize x
quietly cqreg y x if x > r(mean), vce(robust, hsheather)
if e(N) == `n_value' & mreldif(e(b), b_value) == 0 test_pass "if reads the caller's r()"
else test_fail "if reads the caller's r()" "e(N) `=e(N)' against `n_value'"

capture noisily {
    quietly cqreg y x [pw=cond(x<scalar(xmean),1,3)], vce(robust, hsheather)
    matrix b_value = e(b)
    matrix V_value = e(V)
    local total = e(sum_w)
    gen byte sample = e(sample)
    quietly summarize x
    quietly cqreg y x [pw=cond(x<r(mean),1,3)], vce(robust, hsheather)
    assert e(sum_w) == `total' & `total' > _N & `total' < .
    assert sample == e(sample)
    assert mreldif(e(b),b_value) == 0 & mreldif(e(V),V_value) == 0
    assert strpos("`e(wexp)'", "r(mean)")
}
if _rc test_fail "cqreg weight reads the caller's r()" "r(`=_rc')"
else test_pass "cqreg weight reads the caller's r()"

* a fit after a fit: the new results, all of them
quietly regress y x
quietly cqreg y x
matrix first_b = e(b)
quietly cqreg y x w
quietly cqreg y x
if mreldif(e(b), first_b) == 0 & "`e(cmd)'" == "cqreg" & e(N) == 200 {
    test_pass "results replace the previous ones"
}
else test_fail "results replace the previous ones" "e(cmd) `e(cmd)'"
print_summary "cqreg previous results"
global CTOOLS_TEST_COMPLETE "checks"
