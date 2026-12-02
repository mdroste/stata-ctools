/* Regression contracts for the S2 functionality gaps closed on 4 Nov 2026.
   Each check compares with the
   command ctools replaces. */
do tests/stata/lib/validate_setup.do
set seed 20261105
* -------------------------------------------------------------------------
* BIN-01: several y variables, as binscatter y1 y2 x: each y's bins equal
* binscatter's on the common sample, and the series share one graph
* -------------------------------------------------------------------------
local fails
tempfile anchor
mata: st_local("stem", pathrmsuffix(st_local("anchor")))
local bsbase "`stem'_bs"
foreach o in "" "controls(length)" "absorb(rep78)" "linetype(qfit)" {
    capture noisily {
        sysuse auto, clear
        replace weight = . in 3
        quietly cbinscatter price weight mpg, nograph nquantiles(10) `o'
        assert e(num_depvars) == 2 & "`e(depvar)'" == "price weight"
        forvalues k = 1/2 {
            tempname cb`k'
            matrix `cb`k'' = e(bindata_y`k')
        }
        forvalues k = 1/2 {
            local y : word `k' of price weight
            quietly binscatter `y' mpg if !missing(price, weight), nquantiles(10) `o' ///
                savedata(`"`bsbase'"') replace
            preserve
            quietly import delimited using `"`bsbase'.csv"', clear
            * binscatter's columns: x, then y
            quietly ds
            local bsx : word 1 of `r(varlist)'
            local bsy : word 2 of `r(varlist)'
            local nbins = _N
            local same = (_N == rowsof(`cb`k''))
            forvalues r = 1/`nbins' {
                if `same' local same = reldif(`cb`k''[`r', 3], `bsx'[`r']) < 1e-6 & ///
                    reldif(`cb`k''[`r', 4], `bsy'[`r']) < 1e-6
            }
            restore
            assert `same'
        }
    }
    if _rc local fails `"`fails' [`o']"'
}
capture erase `"`bsbase'.csv"'
capture erase `"`bsbase'.do"'
capture noisily {
    sysuse auto, clear
    quietly cbinscatter price weight mpg, nquantiles(10) by(foreign)
    assert strpos(`"`e(graphcmd)'"', "label(1 price: foreign=Domestic)")
    assert strpos(`"`e(graphcmd)'"', "label(4 weight: foreign=Foreign)")
    assert strpos(`"`e(graphcmd)'"', "ytitle(price and weight)")
    local cbbase "`stem'_cb"
    capture erase `"`cbbase'.dta"'
    quietly cbinscatter price weight mpg, nograph nquantiles(5) savedata(`"`cbbase'"')
    capture cbinscatter price weight mpg, nograph nquantiles(5) savedata(`"`cbbase'"')
    assert _rc == 602
    preserve
    use `"`cbbase'"', clear
    assert _N == 10
    confirm variable y_index depvar by_group bin_id x_mean y_mean n_obs
    restore
    erase `"`cbbase'.dta"'
    erase `"`cbbase'.csv"'
    erase `"`cbbase'.do"'
}
if _rc local fails `"`fails' [graph/savedata r(`=_rc')]"'
if `"`fails'"' != "" test_fail "BIN-01 cbinscatter several y" `"`fails'"'
else test_pass "BIN-01 cbinscatter several y"
print_summary "several_outcomes"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
