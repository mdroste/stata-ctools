do tests/stata/lib/validate_setup.do
set seed 20261201

* Near-boundary weighted windows follow _pctile, including when BOTH sides
* of the crossing are near and when exclusions change the window's total.
foreach wt in aw iw pw fw {
    foreach excluded in none group self {
        do tests/stata/lib/weighted_percentile_cases.do
        if "`wt'" == "fw" replace w = round(w*10000000) if w < .
        local opts
        if "`excluded'" == "group" local opts excludeby(ex)
        if "`excluded'" == "self" local opts excludeself
        foreach threads in 1 4 {
            crangestat (p1) q1=x (p25) q25=x (median) q50=x (p75) q75=x ///
                (p99) q99=x (iqr) spread=x [`wt'=w], interval(k 0 0) by(g) `opts' threads(`threads')
            forvalues row=1/`=_N' {
                local filter "g==g[`row']"
                if "`excluded'" == "group" local filter "`filter' & ex!=ex[`row']"
                if "`excluded'" == "self" local filter "`filter' & id!=id[`row']"
                capture _pctile x [`wt'=w] if `filter', p(1 25 50 75 99)
                if _rc {
                    assert _rc == 2000
                    assert missing(q1,q25,q50,q75,q99,spread) in `row'
                }
                else {
                    assert q1==r(r1) & q25==r(r2) & q50==r(r3) & q75==r(r4) & q99==r(r5) in `row'
                    assert spread==r(r4)-r(r2) in `row'
                }
            }
            drop q1 q25 q50 q75 q99 spread
        }
    }
}
global CTOOLS_TEST_COMPLETE "asserts"
