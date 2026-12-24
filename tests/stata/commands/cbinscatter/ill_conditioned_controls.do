* Controls that nearly repeat each other, such as year, year^2 and year^3. The
* slope must be the one of regress (areg or reghdfe with absorb()), which omits
* some of these controls: by order, by variance and by what is left of them.
do "tests/stata/lib/validate_setup.do"

capture program drop same_slope
program same_slope
    syntax, controls(string) testname(string) [absorb(string) weight(string) default]
    local command regress
    if "`absorb'" != "" {
        local options absorb(`absorb')
        local command = cond(`: word count `absorb'' == 1, "areg", "reghdfe")
        if "`command'" == "reghdfe" & "`default'" == "" local precise tolerance(1e-12)
    }
    * As binscatter does it: the slope of the residuals of y on those of x
    tempvar ry rx
    foreach v in y x {
        if "`command'" != "reghdfe" {
            quietly `command' `v' `controls' `weight', `options'
            quietly predict double `r`v'', residuals
        }
        else quietly reghdfe `v' `controls' `weight', `options' `precise' residuals(`r`v'')
    }
    quietly regress `ry' `rx' `weight'
    local truth = _b[`rx']
    capture quietly cbinscatter y x `weight', controls(`controls') nograph `options'
    if _rc {
        test_fail "`testname'" "r(`=_rc')"
        exit
    }
    tempname b
    matrix `b' = e(coefs)
    local err = reldif(`b'[1,2], `truth')
    if `err' < 1e-7 test_pass "`testname'"
    else test_fail "`testname'" "relative difference `err'"
end

foreach span in "1990 2020" "2010 2019" "1900 2020" {
    gettoken lo hi : span
    clear
    set seed 7
    set obs 1500
    gen year = `lo' + floor((`hi' - `lo' + 1)*runiform())
    gen double year2 = year^2
    gen double year3 = year^3
    gen double year3s = year3/1e9
    gen g = mod(_n, 17)
    gen h = mod(_n, 13)
    gen w = 1 + mod(_n, 3)
    gen x = rnormal() + (year - `lo')/(`hi' - `lo')
    gen y = x + 3*((year - `lo')/(`hi' - `lo') - .4)^3 + rnormal()
    foreach order in "year year2 year3" "year3 year2 year" "year2 year year3s" {
        same_slope, controls(`order') testname("`order', `span'")
        same_slope, controls(`order') weight([aw=w]) testname("`order' with weights, `span'")
        same_slope, controls(`order') absorb(g) testname("`order' with one absorbed variable, `span'")
        same_slope, controls(`order') absorb(g h) testname("`order' with two absorbed variables, `span'")
        same_slope, controls(i.g `order') testname("`order' with factor variables, `span'")
    }
}

clear
set seed 3
set obs 1500
gen float kg = 50 + 20*runiform()
gen float lb = kg*2.2046226
gen float share1 = runiform()
gen float share2 = 1 - share1
gen g = mod(_n, 20)
gen h = mod(_n, 13)
gen float ofgroup = g/7
gen double a = rnormal()
gen double e = rnormal()
gen x = rnormal() + kg/50 + share1 + ofgroup
gen y = x + kg/10 + share2 + ofgroup^2 + rnormal()
same_slope, controls(kg lb) testname("one weight in two units")
same_slope, controls(lb kg) absorb(g) testname("one weight in two units, absorb()")
same_slope, controls(share1 share2) testname("shares that sum to one")
same_slope, controls(ofgroup kg lb) absorb(g) testname("a control that absorb() takes out")
* Either side of the cutoffs: 1e-8 of the variance left for areg and factor
* variables, 1e-9 for regress
foreach power in 7.7 8.3 8.7 9.3 {
    capture drop near
    gen double near = a + 10^(-`power'/2)*e
    replace y = x + e + rnormal()
    replace x = rnormal() + e/2
    same_slope, controls(a near) testname("1e-`power' of the variance left")
    same_slope, controls(a near) absorb(g) testname("1e-`power' of the variance left, absorb()")
    same_slope, controls(i.g a near) testname("1e-`power' of the variance left, factor variables")
}

* Three controls of which each leaves enough of the next in the order given, but
* the first and the last leave 3e-10 of the second. regress starts with the
* controls that have the most variance left, so there the order does not matter.
gen double near2 = a + sqrt(2e-5)*kg/6 + sqrt(3e-10)*e
gen double spread = kg/6
foreach order in "a near2 spread" "a spread near2" "near2 a spread" {
    same_slope, controls(`order') testname("shares left by the order, `order'")
    same_slope, controls(`order') absorb(g) testname("shares left by the order, `order', absorb()")
    same_slope, controls(`order') absorb(g h) testname("shares left by the order, `order', two absorbed")
}

* reghdfe takes a control for absorbed when the effects leave less than 1e-9 of
* its uncentered sum of squares; areg does not. All omit a sum of squares
* below 1e-19.
gen double level = 1e5 + e
gen double tiny = 1e-13*e
same_slope, controls(level a) absorb(g h) default testname("a level of 1e5, two absorbed")
same_slope, controls(level a) absorb(g) testname("a level of 1e5, one absorbed")
same_slope, controls(tiny a) testname("a tiny control")
same_slope, controls(tiny a) absorb(g) testname("a tiny control, absorb()")

print_summary "cbinscatter ill-conditioned controls"
global CTOOLS_TEST_COMPLETE "checks"
