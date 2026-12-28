do tests/stata/lib/validate_setup.do
set seed 777
foreach n in 4000 60000 {
    clear
    quietly set obs `n'
    gen long id=_n
    gen int g=mod(_n,4)
    gen byte w=1
    capture noisily {
        foreach weight in "sum(1)" "1+runiform()" {
            set seed 777
            summarize id if id>2 & mod(id,3) [aw=`weight'], meanonly
            local state = c(rngstate)
            scalar sw = r(sum_w)
            scalar m = r(mean)
            local nref = r(N)
            set seed 777
            csummarize id if id>2 & mod(id,3) [aw=`weight'], meanonly
            assert r(N)==`nref' & reldif(r(mean),m)<1e-12 & reldif(r(sum_w),sw)<1e-12
            assert c(rngstate)=="`state'"
        }
    }
    if _rc test_fail "weights only on selected rows, `n'" "r(`=_rc')"
    else test_pass "weights only on selected rows, `n'"
    tempfile base ref
    quietly save `base'
    foreach weight in w (w) 1 {
        capture noisily {
            set seed 42
            collapse (count) n=id (sum) s=id if runiform()<.5 [fw=`weight'], by(g)
            local state = c(rngstate)
            quietly save `ref', replace
            quietly use `base', clear
            set seed 42
            ccollapse (count) n=id (sum) s=id if runiform()<.5 [fw=`weight'], by(g)
            assert c(rngstate)=="`state'"
            cf _all using `ref'
        }
        if _rc test_fail "weighted random collapse, `weight' at `n'" "r(`=_rc')"
        else test_pass "weighted random collapse, `weight' at `n'"
        quietly use `base', clear
    }
}
capture noisily {
    gen double 价格 = 10*g
    global CTOOLS_cstatsby_report 1
    cstatsby a=价格[1], by(g) clear: summarize id
    assert a==0 & "$CTOOLS_cstatsby_route"=="statsby"
}
if _rc test_fail "Unicode positional expression uses sorted rows" "r(`=_rc')"
else test_pass "Unicode positional expression uses sorted rows"
macro drop CTOOLS_cstatsby_report CTOOLS_cstatsby_route
clear
quietly set obs 160000
gen byte flag = mod(_n,4)==1
gen double y = 0
capture noisily {
    foreach op in ! ~ {
        foreach space in "" " " "`=char(9)'" {
            capture cgenerate bad = `op'`space'-flag
            assert _rc==198
            confirm new variable bad
            capture creplace y = `op'`space'-flag
            assert _rc==198 & y==0
        }
    }
    cgenerate ok = !(-flag)
    assert ok==!flag
}
if _rc test_fail "logical negation and unary minus" "r(`=_rc')"
else test_pass "logical negation and unary minus"
print_summary "selection and evaluation order"
global CTOOLS_TEST_COMPLETE "checks"
