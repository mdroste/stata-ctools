do tests/stata/lib/validate_setup.do
do tests/stata/lib/weighted_percentile_cases.do
rename x y
generate double y2=2*y+3
generate double x=g
* Each discrete bin is one fixture, including the case where two adjacent
* cumulative weights both lie within the weighted percentile tolerance.
foreach wt in aw pw iw {
    capture noisily {
        quietly cbinscatter y y2 x [`wt'=w], discrete medians linetype(none) nograph
        matrix bins=e(bindata_y1)
        matrix bins2=e(bindata_y2)
        forvalues g=1/12 {
            quietly _pctile y [aw=w] if g==`g' & !missing(y2,x,w) & w>0, p(50)
            if reldif(bins[`g',4],r(r1))>=1e-12 | reldif(bins2[`g',4],2*r(r1)+3)>=1e-12 {
                di "median fixture `g' weight `wt': " bins[`g',4] " " bins2[`g',4] " reference " r(r1)
            }
            assert reldif(bins[`g',4],r(r1))<1e-12
            assert reldif(bins2[`g',4],2*r(r1)+3)<1e-12
        }
    }
    if _rc test_fail "cbinscatter [`wt'] discrete medians of each fixture are _pctile's" "r(`=_rc')"
    else test_pass "cbinscatter [`wt'] discrete medians of each fixture are _pctile's"
}

clear
input double x double y double w byte group
1 0 10000000 1
1 10 10000001 1
2 0 10000000 1
2 10 10000001 1
1 0 10000000 2
1 10 10000001 2
2 0 10000000 2
2 10 10000001 2
end
foreach wt in aw fw pw iw {
    capture noisily {
        quietly cbinscatter y x [`wt'=w], discrete medians by(group) linetype(none) nograph
        matrix bins=e(bindata)
        forvalues j=1/4 {
            assert bins[`j',4]==5
        }
    }
    if _rc test_fail "cbinscatter [`wt'] medians of two nearly equal weights by(): 5" "r(`=_rc')"
    else test_pass "cbinscatter [`wt'] medians of two nearly equal weights by(): 5"
}
replace w=w*1e-20
capture noisily {
    quietly cbinscatter y x [aw=w], discrete medians linetype(none) nograph
    matrix bins=e(bindata)
    assert bins[1,4]==5 & bins[2,4]==5
}
if _rc test_fail "cbinscatter medians with tiny aweights (w times 1e-20): 5" "r(`=_rc')"
else test_pass "cbinscatter medians with tiny aweights (w times 1e-20): 5"

* xq() permits an independent median check of both coordinates, without
* changing the method that assigns observations to quantile bins.
generate byte bin=group
replace x=y/10
tempfile medians
capture noisily {
    quietly cbinscatter y x [aw=w], xq(bin) medians linetype(none) nograph savedata(`medians')
    matrix bins=e(bindata)
    assert bins[1,3]==.5 & bins[1,4]==5
    assert bins[2,3]==.5 & bins[2,4]==5
    preserve
    use `medians', clear
    assert _N==2 & x_mean==.5 & y_mean==5
    restore
}
if _rc test_fail "cbinscatter xq() medians of x and y in e(bindata) and savedata()" "r(`=_rc')"
else test_pass "cbinscatter xq() medians of x and y in e(bindata) and savedata()"
print_summary "cbinscatter_medians"
global CTOOLS_TEST_COMPLETE "checks"
