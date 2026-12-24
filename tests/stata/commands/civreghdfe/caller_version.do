* civreghdfe called from a do-file whose version is below 16: Stata then
* refuses matrix functions of e() matrices in expressions, r(509). The results
* must be those under the current version. The version statements are at the top
* level of this do-file, because one inside a program or a loop does not change
* c(userversion), on which that refusal depends.
do "tests/stata/lib/validate_setup.do"

sysuse auto, clear
gen g = mod(_n, 9)
gen wt = turn / 40
gen t = _n
quietly tsset t

global cv_1 (mpg = weight length) trunk
global cv_2 (mpg = weight length) trunk [aw=wt], robust noconstant
global cv_3 (mpg = weight length) trunk, absorb(foreign) cluster(g)
global cv_4 (mpg = weight length) trunk, absorb(foreign, savefe) cluster(g)
global cv_5 (mpg = weight length) trunk turn, absorb(fe=foreign) partial(turn)
global cv_6 (mpg = weight length) trunk, gmm2s robust orthog(length) endogtest(mpg) redundant(length) ffirst
global cv_7 (mpg = weight length) trunk, liml cluster(g) first savefirst saverf
global cv_8 (mpg = weight length) trunk, vce(bootstrap, reps(20) seed(5))
global cv_9 (mpg = weight length) trunk, absorb(foreign) vce(bootstrap, reps(20) seed(5) cluster(g))
global cv_10 (mpg = weight length) trunk, bw(2) robust

* cv_run <keep>: runs the lines under the caller's version; with keep their
* results are stored, otherwise compared with the stored ones
capture program drop cv_run
program define cv_run
    args keep
    forvalues i = 1/10 {
        local name "version `c(userversion)': civreghdfe price ${cv_`i'}"
        capture drop __hdfe*
        capture drop fe
        capture quietly civreghdfe price ${cv_`i'}
        if _rc {
            test_fail "`name'" "r(`=_rc')"
            continue
        }
        tempname b V
        matrix `b' = e(b)
        matrix `V' = e(V)
        local rest `e(rankV)' `e(k_eexp)' `e(N)'
        foreach f in __hdfe1__ fe {
            capture confirm variable `f'
            if _rc continue
            quietly summarize `f'
            local rest `rest' `=string(r(sum), "%21x")'
        }
        if "`keep'" != "" {
            matrix cv_b`i' = `b'
            matrix cv_V`i' = `V'
            global cv_rest`i' `rest'
        }
        else if mreldif(`b', cv_b`i') < 1e-12 & mreldif(`V', cv_V`i') < 1e-12 & "`rest'" == "${cv_rest`i'}" ///
            test_pass "`name'"
        else test_fail "`name'" "`rest' vs ${cv_rest`i'}"
    }
end

cv_run keep
version 14.1
if c(userversion) == 14.1 test_pass "the caller's version is 14.1"
else test_fail "the caller's version is 14.1" "`c(userversion)'"
cv_run
version 15.1
cv_run

print_summary "civreghdfe_caller_version"
global CTOOLS_TEST_COMPLETE "checks"
