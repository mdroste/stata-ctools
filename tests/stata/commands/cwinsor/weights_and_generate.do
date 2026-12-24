* cwinsor's weights, generate(), replace, nomissing and r() against gstats
* winsor, and its variable labels against winsor2's.
do tests/stata/lib/validate_setup.do
clear
set seed 2604
quietly set obs 3000
gen double x = rnormal()
replace x = round(x, .1) in 1/800
replace x = . in 1/25
gen float xf = rnormal()*10
gen g = mod(_n, 7)
replace g = . in 30/45
gen double aw = runiform()*3
replace aw = 0 in 50/60
gen fw = 1 + mod(_n, 4)
gen double iw = runiform()
gen double pw = runiform() + .1
* tied cumulative weights at the cut: 0.1 aweights
gen double tie = .1
local fails
local n = 0
foreach w in "aw=aw" "fw=fw" "iw=iw" "pw=pw" "aw=tie" {
    foreach c in "1 99" "5 95" "10 90" "25 75" "50 50" "0.5 99.5" "20 80" {
        foreach t in "" "trim" {
            foreach b in "" "by(g)" "by(g) nomissing" {
                foreach v in x xf {
                    capture drop `v'_g `v'_c
                    quietly gstats winsor `v' [`w'], cuts(`c') `t' `b' gen(`v'_g)
                    local J = r(J)
                    local minJ = r(minJ)
                    local maxJ = r(maxJ)
                    capture quietly cwinsor `v' [`w'], cuts(`c') `t' `b' generate(`v'_c)
                    if _rc {
                        local fails `"`fails' [`w' `c' `t' `b' `v': r(`=_rc')]"'
                        continue
                    }
                    local ok = r(J) == `J' & r(minJ) == `minJ' & r(maxJ) == `maxJ'
                    * AGG-08: generate() preserves double source precision.
                    if "`b'" == "" | "`t'" == "trim" | "`: type `v''" == "double" quietly count if `v'_g != `v'_c & !(missing(`v'_g) & missing(`v'_c))
                    else quietly count if float(`v'_g) != `v'_c & !(missing(`v'_g) & missing(`v'_c))
                    if r(N) | !`ok' local fails `"`fails' [`w' `c' `t' `b' `v': `r(N)' differ, J `ok']"'
                    local ++n
                }
            }
        }
    }
}
if `"`fails'"' != "" test_fail "WINS-04 weighted cutoffs equal gstats winsor's" `"`fails'"'
else test_pass "WINS-04 weighted cutoffs equal gstats winsor's (`n' cases)"

* In place (cwinsor's default) with weights gives the generated values;
* zero-weight observations are left unchanged; errors as gstats
capture noisily {
    gen double x1 = x
    quietly cwinsor x1 [aw=aw], cuts(5 95) by(g)
    capture drop x_g
    quietly gstats winsor x [aw=aw], cuts(5 95) by(g) gen(x_g)
    assert x1 == x_g | (missing(x_g) & x1 == x) | (missing(x1) & missing(x_g))
    assert x1 == x in 50/60
    gen double wn = -aw
    capture gstats winsor x [aw=wn], gen(neg)
    local grc = _rc
    capture cwinsor x [aw=wn], generate(neg)
    assert _rc == `grc' & `grc' == 402
    capture cwinsor x [iw=wn], generate(neg)
    assert _rc == 402
    gen double fwx = 1.5
    capture gstats winsor x [fw=fwx], gen(neg)
    local grc = _rc
    capture cwinsor x [fw=fwx], generate(neg)
    assert _rc == `grc' & `grc' == 401
}
if _rc test_fail "WINS-04 in place and weight errors" "r(`=_rc')"
else test_pass "WINS-04 in place and weight errors"

* WINS-05 generate(), WINS-06 replace with targets, WINS-07 nomissing,
* WINS-08 r(): against gstats winsor
capture noisily {
    sysuse auto, clear
    replace rep78 = . in 1/5
    gen double pr = price
    gen double mp = mpg
    quietly gstats winsor pr mp, gen(gp gm) by(rep78) nomissing cuts(5 95)
    foreach r in J minJ maxJ cutlow cuthigh {
        local g_`r' = r(`r')
    }
    quietly cwinsor pr mp, generate(cp cm) by(rep78) nomissing cuts(5 95)
    foreach r in J minJ maxJ cutlow cuthigh {
        assert r(`r') == `g_`r''
    }
    assert (float(gp) == cp | missing(gp) & missing(cp)) & (float(gm) == cm | missing(gm) & missing(cm))
    assert missing(cp) if missing(rep78)
    quietly gstats winsor price, gen(gp0)
    local gJ = r(J)
    local gmin = r(minJ)
    quietly cwinsor price, generate(cp0)
    assert r(J) == `gJ' & r(minJ) == `gmin' & r(maxJ) == _N
    * replace overwrites existing targets (keeping their place); without
    * replace an existing one is r(110)
    gen byte price_w = 1
    gen byte p_mpg = 1
    order price_w, first
    quietly gstats winsor price if foreign, suffix(_g) cuts(10 90)
    quietly cwinsor price if foreign, suffix(_w) replace cuts(10 90)
    assert reldif(price_w, price_g) < 1e-12 | (missing(price_w) & missing(price_g))
    confirm int variable price_w
    unab all : _all
    assert "`: word 1 of `all''" == "price_w"
    * (the errors gstats winsor gives: an existing target r(110), one
    * generate() name for two variables or generate() with suffix() r(198))
    capture gstats winsor price, suffix(_w)
    assert _rc == 110
    capture cwinsor price, suffix(_w)
    assert _rc == 110
    quietly cwinsor mpg, prefix(p_) replace
    capture gstats winsor price mpg, gen(one)
    assert _rc == 198
    capture cwinsor price mpg, generate(one)
    assert _rc == 198
    capture gstats winsor price, gen(one) suffix(_x)
    assert _rc == 198
    capture cwinsor price, generate(one) suffix(_x)
    assert _rc == 198
    capture cwinsor price mpg, generate(mpg two) replace
    assert _rc == 198
}
if _rc test_fail "WINS-05..08 generate(), replace, nomissing, r() as gstats winsor" "r(`=_rc')"
else test_pass "WINS-05..08 generate(), replace, nomissing, r() as gstats winsor"

* WINS-01: label, as winsor2 writes it
capture noisily {
    sysuse auto, clear
    label variable mpg ""
    * winsor2 adds another 0 before a lower percentile below 1 for each
    * further variable (a bug cwinsor does not copy): one variable at a time
    foreach o in "cuts(0.5 99)" "cuts(5 95) trim" "cuts(0 90)" "cuts(1 99) by(foreign)" {
        foreach v in price mpg {
            quietly winsor2 `v', `o' label suffix(_v)
            quietly cwinsor `v', `o' label suffix(_c)
            assert `"`: variable label `v'_v'"' == `"`: variable label `v'_c'"'
        }
        drop *_v *_c
    }
    quietly winsor2 price, cuts(5 95) label replace
    local wl : variable label price
    sysuse auto, clear
    quietly cwinsor price, cuts(5 95) label
    assert `"`: variable label price'"' == `"`wl'"'
}
if _rc test_fail "WINS-01 label as winsor2's" "r(`=_rc')"
else test_pass "WINS-01 label as winsor2's"
* replace with a by-variable as the target: the groups are its old values
capture noisily {
    clear
    set obs 20
    set seed 11
    gen double v = rnormal()
    gen byte grp = 1 + mod(_n, 2)
    gen str1 s = cond(_n <= 10, "a", "b")
    gen byte grp0 = grp
    foreach by in "grp" "s grp" {
        quietly replace grp = grp0
        local by0 : subinstr local by "grp" "grp0", word
        capture drop expected
        quietly gstats winsor v, by(`by0') cuts(20 80) gen(expected)
        local groups = r(J)
        quietly cwinsor v, by(`by') cuts(20 80) gen(grp) replace
        assert r(J) == `groups'
        assert reldif(grp, expected) < 1e-12
        quietly recast byte grp, force
    }
}
if _rc test_fail "by() variable as the replaced target" "r(`=_rc')"
else test_pass "by() variable as the replaced target"
print_summary "cwinsor_weights_and_generate"
    global CTOOLS_TEST_COMPLETE "checks"
