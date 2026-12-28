* cregress prints what regress (and areg) print: the header, the coefficient
* table, notes and the Beta table, compared line for line from a log.
do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do
set seed 20261216

* _cr_display "<args>" ["<cregress-only options>"]: the same output from
* regress <args> and cregress <args>
capture program drop _cr_display
program define _cr_display
    args spec extra ref
    if "`ref'" == "" local ref regress
    noisily _ct_output `ref' `spec'
    local want `"`r(text)'"'
    local want_rc = r(rc)
    noisily _ct_output cregress `spec' `extra'
    local got `"`r(text)'"'
    if `"`macval(want)'"' == `"`macval(got)'"' & `want_rc' == r(rc) {
        test_pass `"output: `ref' `spec'"'
    }
    else {
        noisily di as error `"regress:  [`macval(want)']"'
        noisily di as error `"cregress: [`macval(got)']"'
        test_fail `"output: `ref' `spec'"' "the printed results differ"
    }
end

sysuse auto, clear
generate mpg2 = 2 * mpg
generate byte one = 1
foreach spec in "price mpg weight foreign" "price mpg weight foreign, robust" ///
    "price mpg weight foreign, vce(cluster rep78)" "price mpg weight foreign, hc2" ///
    "price mpg weight foreign, vce(hc3)" "price mpg weight foreign [aw=trunk]" ///
    "price mpg weight foreign [aw=trunk], robust" "price mpg weight foreign [pw=gear_ratio]" ///
    "price mpg weight foreign [fw=rep78]" "price mpg weight foreign [iw=gear_ratio]" ///
    "price mpg weight foreign [iw=gear_ratio], robust" "price mpg weight, noconstant" ///
    "price mpg weight one, hascons" "price mpg weight, hascons" ///
    "price mpg weight one, noconstant tsscons" "price" "price, robust" ///
    "price mpg weight mpg2 i.rep78 foreign" "price i.rep78##c.mpg" ///
    "price mpg weight foreign, beta" "price mpg weight mpg2 i.rep78 foreign, beta" ///
    "price mpg weight foreign, robust beta" "price mpg weight foreign, hc3 beta" ///
    "price mpg weight foreign, level(90)" "price mpg weight foreign, noheader" ///
    "price mpg weight foreign, notable" "price mpg weight foreign, eform(exp(b))" ///
    "price mpg weight foreign, plus" "price mpg weight foreign, mse1" ///
    "price mpg weight foreign, cformat(%9.3f) pformat(%5.2f) sformat(%7.3f)" ///
    "price mpg weight foreign, noci" "price mpg weight foreign, nopvalues" ///
    "price mpg i.rep78, baselevels" "price mpg i.rep78, noomitted vsquish" ///
    "price mpg weight foreign, coeflegend" "price mpg weight foreign, depname(cost)" {
    _cr_display "`spec'"
}
* factor variables with every observation in the sample, also empty cells
generate byte grp = cond(foreign, 1 + (mpg > 25), 3)
foreach spec in "price mpg i.foreign" "price i.foreign##c.mpg" ///
    "price mpg i.foreign, baselevels" "price mpg i.foreign#i.grp" {
    _cr_display "`spec'"
}
* margins prints what it prints after regress: no warning that it cannot
* check estimability, and "(not estimable)" where regress's results say so
* (not with a continuous regressor omitted, a documented difference)
foreach pair in "price mpg weight i.rep78 foreign|rep78" ///
    "price mpg i.foreign#i.grp|foreign" "price i.rep78##c.mpg|, dydx(mpg)" ///
    "price mpg i.foreign i.grp|grp" "price mpg i.foreign i.grp|, at(foreign=1)" {
    gettoken model spec : pair, parse("|")
    local spec : subinstr local spec "|" ""
    quietly regress `model'
    noisily _ct_output margins `spec'
    local want `"`r(text)'"'
    quietly cregress `model'
    noisily _ct_output margins `spec'
    if `"`macval(want)'"' == `"`r(text)'"' test_pass "margins output: `model' | `spec'"
    else {
        noisily di as error `"regress:  [`macval(want)']"'
        noisily di as error `"cregress: [`r(text)']"'
        test_fail "margins output: `model' | `spec'" "the printed results differ"
    }
}
* replay
quietly regress price mpg weight foreign, robust
noisily _ct_output regress, level(80)
local want `"`r(text)'"'
quietly cregress price mpg weight foreign, robust
noisily _ct_output cregress, level(80)
if `"`macval(want)'"' == `"`r(text)'"' test_pass "replay with level()"
else test_fail "replay with level()" "the printed results differ"

* areg's display with absorb()
foreach spec in "price mpg weight, absorb(rep78)" "price mpg weight, absorb(rep78) robust" ///
    "price mpg weight, absorb(rep78) vce(cluster rep78)" ///
    "price mpg weight [aw=trunk], absorb(rep78) vce(cluster foreign)" {
    _cr_display "`spec'" "" areg
}

* several cluster variables: the header with the clusters per combination,
* the table of the combinations, the notes and the footnote
foreach spec in "price mpg weight foreign, vce(cluster rep78 turn)" ///
    "price mpg weight foreign, vce(cluster rep78 turn) clustertable" ///
    "price mpg weight, vce(cluster rep78 turn foreign) clustertable" ///
    "price mpg weight, vce(cluster rep78 turn trunk headroom) clustertable" ///
    "price mpg weight [aw=trunk], vce(cluster rep78 turn)" ///
    "price mpg weight [pw=trunk], vce(cluster rep78 turn)" ///
    "price mpg weight foreign [iw=trunk], vce(cluster rep78 turn) notable" ///
    "price mpg weight, vce(cluster rep78 turn) noconstant" ///
    "price mpg weight, vce(cluster rep78 turn) hascons" "price, vce(cluster rep78 turn)" ///
    "price mpg weight mpg2 i.foreign, vce(cluster turn trunk) baselevels" ///
    "price mpg weight, vce(cluster rep78 one)" "price mpg weight, vce(cluster rep78 turn) dfci" ///
    "price mpg weight, vce(cluster rep78 turn) dfpvalues" ///
    "price mpg weight, vce(cluster rep78 turn) level(90) noheader" ///
    "price mpg weight, vce(cluster rep78 turn) notable" ///
    "price mpg weight, vce(cluster rep78 turn) eform(exp(b)) cformat(%9.3f)" {
    _cr_display "`spec'"
}
foreach spec in "price mpg weight, absorb(rep78) vce(cluster rep78 turn)" ///
    "price mpg weight, absorb(rep78) vce(cluster foreign turn) clustertable" ///
    "price mpg weight [aw=trunk], absorb(rep78) vce(cluster turn headroom) dfci" ///
    "price mpg weight, absorb(rep78) vce(cluster rep78 one)" {
    _cr_display "`spec'" "" areg
}

* The RMSE uses a narrower format than either header's numeric field.
foreach scale in .0000123456 .1234567 123456.78 {
    quietly regress price mpg
    generate double scaled = price*`scale'/e(rmse)
    _cr_display "scaled mpg"
    _cr_display "scaled mpg, robust"
    drop scaled
}

* large samples: thousands separators and wide statistics
clear
set obs 2000000
generate double x = rnormal()
generate double z = rnormal()
generate double y = 1e6 + 1e5 * x - 3e4 * z + 1e5 * rnormal()
_cr_display "y x z"
_cr_display "y x z, robust"

print_summary "cregress display"
global CTOOLS_TEST_COMPLETE "checks"
