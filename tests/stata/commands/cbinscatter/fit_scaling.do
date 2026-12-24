do tests/stata/lib/validate_setup.do
set seed 71201
capture program drop _cbs_curve_check
program define _cbs_curve_check
    args command xvar yvar ny
    local count=0
    while regexm(`"`command'"', "\(function ([^,]+), range") {
        local matched=regexs(0)
        local expression=regexs(1)
        local command=subinstr(`"`command'"',`"`matched'"',"",1)
        local expression=subinstr(`"`expression'"',"x","`xvar'",.)
        local ++count
        local multiple=cond(`ny'==2 & mod(`count',2)==0,2,1)
        tempvar fitted
        quietly gen double `fitted'=`expression'
        assert abs(`fitted'-`multiple'*`yvar')<1e-7*max(1,abs(`multiple'*`yvar'))
        drop `fitted'
    }
    assert `count'>0
end
clear
set obs 120
gen double x=mod(_n-1,20)
gen double xx=x+1e8
gen byte group=ceil(_n/60)
gen double control=rnormal()
foreach degree in 1 2 3 {
    gen double y=1+2*x
    if `degree'>=2 replace y=y+3*x^2
    if `degree'==3 replace y=y-.4*x^3
    gen double y2=2*y
    local line=cond(`degree'==1,"lfit",cond(`degree'==2,"qfit","cubic"))
    foreach opts in "" "by(group)" "rd(100000009.5)" "by(group) rd(100000009.5)" "method(binsreg) controls(control)" "method(binsreg) absorb(group)" {
        di "FIT_CASE degree=`degree' options=`opts'"
        local label = cond(`"`opts'"' == "", "default", `"`opts'"')
        capture noisily {
            quietly cbinscatter y xx, linetype(`line') `opts' name(fit_scale, replace)
            _cbs_curve_check `"`e(graphcmd)'"' xx y 1
        }
        if _rc test_fail "cbinscatter `line' fit at x+1e8 evaluates to the curve (`label')" "r(`=_rc')"
        else test_pass "cbinscatter `line' fit at x+1e8 evaluates to the curve (`label')"
    }
    capture noisily {
        quietly cbinscatter y y2 xx, linetype(`line') by(group) name(fit_scale, replace)
        _cbs_curve_check `"`e(graphcmd)'"' xx y 2
    }
    if _rc test_fail "cbinscatter `line' fits of two y by(group) at x+1e8 evaluate to the curves" "r(`=_rc')"
    else test_pass "cbinscatter `line' fits of two y by(group) at x+1e8 evaluate to the curves"
    drop y y2
}
* The saved .do must use the same stable evaluation, including multiple y's.
gen double y=1+2*x+3*x*x-.4*x*x*x
gen double y2=2*y
tempfile anchor
mata: st_local("path", pathrmsuffix(st_local("anchor")) + "_fit")
capture noisily {
    quietly cbinscatter y y2 xx, linetype(cubic) method(classic) by(group) savedata(`"`path'"') nograph
    file open input using `"`path'.do"', read text
    file read input line
    local script
    while r(eof)==0 {
        local script `"`script' `line'"'
        file read input line
    }
    file close input
    _cbs_curve_check `"`script'"' xx y 2
    foreach extension in do csv dta {
        erase `"`path'.`extension'"'
    }
}
if _rc test_fail "cbinscatter savedata() .do evaluates the cubic fits of two y stably" "r(`=_rc')"
else test_pass "cbinscatter savedata() .do evaluates the cubic fits of two y stably"
* set dp comma: the same curves, and the same saved do-file
capture noisily {
    foreach dp in period comma {
        set dp `dp'
        foreach opts in "linetype(lfit)" "linetype(qfit)" "linetype(cubic) by(group)" "linetype(lfit) rd(100000009.5)" {
            quietly cbinscatter y xx, `opts' name(fit_scale, replace)
        }
        quietly cbinscatter y xx, linetype(cubic) savedata(`"`path'_`dp'"') nograph
        set dp period
    }
    foreach dp in period comma {
        mata: st_local("text_`dp'", subinstr(invtokens(cat(st_local("path") + "_`dp'.do")'), "_`dp'", ""))
    }
    assert strpos(`"`macval(text_period)'"', "function")
    assert `"`macval(text_period)'"' == `"`macval(text_comma)'"'
}
local rc = _rc
set dp period
foreach dp in period comma {
    foreach extension in do csv dta {
        capture erase `"`path'_`dp'.`extension'"'
    }
}
if `rc' test_fail "cbinscatter fit lines and savedata() under set dp comma" "r(`rc')"
else test_pass "cbinscatter fit lines and savedata() under set dp comma"
capture file close input
capture graph drop fit_scale
print_summary "cbinscatter_fit_scaling"
global CTOOLS_TEST_COMPLETE "checks"
