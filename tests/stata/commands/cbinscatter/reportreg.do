* Grouped effects and reported polynomial fits must follow the plotted model.
do "tests/stata/lib/validate_setup.do"
* Load the reporting routine as well, to inspect its regression e() before
* cbinscatter replaces it with the public estimation results.
run "build/cbinscatter.ado"
set seed 82716
set obs 4000
generate double x=rnormal()
generate double z=rnormal()
generate byte g=mod(_n,25)
generate byte mode=mod(_n,2)
generate byte c=mod(_n,4)
generate str1 label=string(c)
generate double y=x+(c==2)+5*(c==3)+z
tempname reported plotted basis stats r2 se
foreach levels in disjoint unequal {
    if "`levels'"=="unequal" quietly replace c=1 if c==3
    capture noisily {
        quietly cbinscatter y x, method(binsreg) absorb(g c) by(mode) nograph reportreg
        matrix `reported'=e(reportreg_b)
        assert rowsof(`reported')==2
        forvalues j=0/1 {
            quietly areg y x i.c if mode==`j', absorb(g)
            foreach term in x _cons {
                assert reldif(`reported'[`j'+1,colnumb(`reported',"`term'")],_b[`term'])<$DEFAULT_TOL
            }
            if !`j' | "`levels'"=="disjoint" {
                local level=`j'+2
                local column=colnumb(`reported',"`level'.c")
                assert !missing(`column')
                assert reldif(`reported'[`j'+1,`column'],_b[`level'.c])<$DEFAULT_TOL
                assert missing(`reported'[2-`j',`column'])
            }
        }
    }
    if _rc test_fail "reportreg aligns `levels' fixed effect levels by name" "r(`=_rc')"
    else test_pass "reportreg aligns `levels' fixed effect levels by name"
}
* Here level 1 is a base in the first group and estimated in the second.
capture noisily {
    quietly replace c=cond(mode==0,1+(mod(_n,4)==0),mod(_n,4)==1)
    quietly cbinscatter y x, method(binsreg) absorb(g c) by(mode) nograph reportreg
    matrix `reported'=e(reportreg_b)
    quietly areg y x i.c if mode==1, absorb(g)
    local column=colnumb(`reported',"1.c")
    assert `reported'[1,`column']==0
    assert reldif(`reported'[2,`column'],_b[1.c])<$DEFAULT_TOL
}
if _rc test_fail "reportreg aligns a reference level with an estimated level" "r(`=_rc')"
else test_pass "reportreg aligns a reference level with an estimated level"
capture noisily {
    quietly cbinscatter y x, method(binsreg) absorb(g label) by(mode) nograph reportreg
    matrix `reported'=e(reportreg_b)
    generate byte rank=real(label)+1
    forvalues j=0/1 {
        quietly areg y x i.rank if mode==`j', absorb(g)
        local level=`j'+3
        local column=colnumb(`reported',"`level'.label")
        assert !missing(`column')
        assert reldif(`reported'[`j'+1,`column'],_b[`level'.rank])<$DEFAULT_TOL
        assert missing(`reported'[2-`j',`column'])
    }
}
if _rc test_fail "reportreg retains a common rank mapping for string levels" "r(`=_rc')"
else test_pass "reportreg retains a common rank mapping for string levels"

* A direct fit in powers of (huge - 1e9) avoids cancellation. Compare its
* predictions and R-squared to the plotted polynomial, then check that the
* displayed estimates, covariance and R-squared describe this same model.
generate double huge=1e9+x
generate double x1=huge-1e9
generate double x2=x1^2
generate double x3=x1^3
generate byte used=1
local degree=0
foreach line in lfit qfit cubic {
    local ++degree
    local terms x`degree' `terms'
    capture noisily {
        quietly replace y=2*x1+0.3*z+(`degree'>=2)*x2+(`degree'==3)*x3
        quietly regress y `terms'
        scalar `r2'=e(r2)
        scalar `se'=_se[x`degree']
        quietly predict double reference, xb
        quietly cbinscatter y huge, linetype(`line') nograph reportreg
        matrix `reported'=e(reportreg_b)
        matrix `plotted'=e(coefs)
        matrix `basis'=e(fit_basis)
        matrix `stats'=e(fit_stats)
        assert reldif(`r2',`stats'[1,1])<$DEFAULT_TOL
        quietly generate double u=(huge-`basis'[1,5])/`basis'[1,6]
        quietly generate double curve=`basis'[1,1]+u*(`basis'[1,2]+u*(`basis'[1,3]+u*`basis'[1,4]))
        assert reldif(reference,curve)<$DEFAULT_TOL
        forvalues k=0/`degree' {
            assert reldif(`reported'[1,`degree'+1-`k'],`plotted'[1,1+`k'])<$DEFAULT_TOL
        }
        matrix __cbinscatter_fit_basis=`basis'
        quietly _cbinscatter_reportreg, depvar(y) xvar(huge) touse(used) ///
            method(0) linetype(`degree') groups(1)
        assert reldif(`r2',e(r2))<$DEFAULT_TOL
        assert reldif(`se',sqrt(e(V)[1,1]))<$DEFAULT_TOL
    }
    if _rc test_fail "reportreg `line' on a translated x" "r(`=_rc')"
    else test_pass "reportreg `line' on a translated x"
    capture drop reference
    capture drop curve
    capture drop u
    capture matrix drop __cbinscatter_fit_basis
    capture matrix drop __cbinscatter_reportreg_b
}
capture noisily {
    local name abcdefghijklmnopqrstuvwxyzabcdef
    rename huge `name'
    quietly cbinscatter y `name', linetype(cubic) nograph reportreg
    matrix `reported'=e(reportreg_b)
    assert colnumb(`reported',"c.`name'#c.`name'#c.`name'")==1
    assert reldif(`reported'[1,1],e(coefs)[1,4])<$DEFAULT_TOL
}
if _rc test_fail "reportreg accepts a 32-character x variable name" "r(`=_rc')"
else test_pass "reportreg accepts a 32-character x variable name"
print_summary "cbinscatter_reportreg"
global CTOOLS_TEST_COMPLETE "checks"
