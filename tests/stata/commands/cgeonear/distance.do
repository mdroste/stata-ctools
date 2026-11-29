* cgeonear's distance form (four coordinates) against SSC geodist 1.1.0.
do "tests/stata/lib/validate_setup.do"
which geodist
which cgeonear
quietly {

* Variables: geodist and cgeonear into g and c. Distances agree to the last
* digit except where Stata's atan2 and the runtime's differ in the last bit
* (a few distances in 10,000, by at most a few units in the last place).
capture program drop _cgd_vars
program define _cgd_vars
    syntax anything, name(string) [opts(string) copts(string) ifin(string asis)]
    capture drop __g
    capture drop __c
    capture geodist `anything' `ifin', gen(__g) `opts'
    local rc_ref = _rc
    capture cgeonear `anything' `ifin', gen(__c) `opts' `copts'
    local rc = _rc
    if `rc' != `rc_ref' {
        test_fail "`name'" "r(`rc'), geodist r(`rc_ref')"
        exit
    }
    if `rc' {
        test_pass "`name'"
        exit
    }
    quietly count if __g != __c
    local ndiff = r(N)
    capture assert reldif(__g, __c) < 1e-14 | __g == __c
    local close = !_rc
    quietly count if __g == .a
    local na_ref = r(N)
    quietly count if __c == .a
    if !`close' | r(N) != `na_ref' | `ndiff' > ceil(_N / 1000) {
        test_fail "`name'" "`ndiff' distances differ (.a: `r(N)' vs `na_ref')"
    }
    else test_pass "`name'"
end

* The same return code as geodist and, when there is none, the same r()
capture program drop _cgd_scalar
program define _cgd_scalar
    syntax anything, name(string) [opts(string)]
    tempname d_ref
    capture geodist `anything', `opts'
    local rc_ref = _rc
    scalar `d_ref' = r(distance)
    local i_ref "`r(iterations)'"
    local r_ref : r(scalars)
    capture cgeonear `anything', `opts'
    local rc = _rc
    local same = (r(distance) == scalar(`d_ref')) | (missing(r(distance)) & ///
        missing(scalar(`d_ref')) & string(r(distance)) == string(scalar(`d_ref')))
    if `rc' != `rc_ref' test_fail "`name'" "r(`rc'), geodist r(`rc_ref')"
    else if !`rc' & (!`same' | "`r(iterations)'" != "`i_ref'" | "`: r(scalars)'" != "`r_ref'") {
        test_fail "`name'" "r(distance) `=r(distance)' vs `=scalar(`d_ref')', r(iterations) `r(iterations)' vs `i_ref'"
    }
    else test_pass "`name'"
end

clear
set seed 4321
set obs 30000
gen double lat1 = asin(2 * runiform() - 1) * 180 / _pi
gen double lon1 = 360 * runiform() - 180
gen double lat2 = lat1 + (runiform() - .5) * 30
replace lat2 = 90 * sign(lat2) if abs(lat2) > 90
gen double lon2 = lon1 + (runiform() - .5) * 60
replace lon2 = lon2 - 360 if lon2 > 180
replace lon2 = lon2 + 360 if lon2 < -180
replace lat1 = . in 1/10
replace lon2 = .b in 11/20
* antipodal points (Vincenty fails), coincident points, the equator, poles
replace lat2 = -lat1 in 21/60
replace lon2 = cond(lon1 > 0, lon1 - 180, lon1 + 180) in 21/60
replace lat2 = lat1 in 61/70
replace lon2 = lon1 in 61/70
replace lat1 = 0 in 71/80
replace lat2 = 0 in 71/80
replace lat1 = 90 in 81/85
replace lat2 = -90 in 86/90
gen float flat = lat1
gen float flon = lon1
foreach opts in "" "miles" "sphere" "sphere miles" "radius(6000)" "radius(6000) miles" ///
    "ellipsoid(6378249.145, 293.465)" "ellipsoid(6377563.396,299.3249646) miles" ///
    "maxiter(4)" "maxiter(2)" "maxiter(1)" {
    _cgd_vars lat1 lon1 lat2 lon2, opts(`opts') name("variables: `opts'")
}
_cgd_vars flat flon lat2 lon2, name("float variables")
_cgd_vars 42.265837 -83.748696 lat2 lon2, name("constants and variables")
_cgd_vars lat1 lon1 -33.9 151.2, opts(sphere) name("variables and constants, sphere")
scalar __s1 = 51.47803
scalar __s2 = -0.00145
_cgd_vars __s1 __s2 lat2 lon2, name("scalars and variables")
_cgd_vars lat1 lon1 lat2 lon2, ifin(if lon1 > 0 in 50/20000) name("if and in")
_cgd_vars lat1 lon1 lat2 lon2, ifin(in 100/200) name("in")
_cgd_vars lat1 lon1 lat2 lon2, ifin(if 0) name("empty sample")
_cgd_vars lat1 lon1 . lon2, name("a missing constant")
_cgd_vars lat1 lon1 lat2 lon2, opts(sphere) ifin(if lat1 < 0) name("if, sphere")
_cgd_vars lat1 lon1 lat2 lon2, copts(threads(1)) name("threads(1)")
_cgd_vars lat1 lon1 lat2 lon2, opts(sphere) copts(threads(3) verbose) name("threads(3) verbose")

* geodist's range checks: each variable on the observations whose
* variables before it are nonmissing
preserve
replace lat2 = 95 in 1
_cgd_vars lat1 lon1 lat2 lon2, name("out of range where lat1 is missing: no error")
replace lat2 = 95 in 30000
_cgd_vars lat1 lon1 lat2 lon2, name("lat2 out of range: error")
restore
preserve
replace lat1 = 100 in 11
_cgd_vars lat1 lon1 lat2 lon2, name("lat1 out of range where lon2 is missing: error")
restore
preserve
replace lon1 = 200 in 5
_cgd_vars lat1 lon1 lat2 lon2, name("lon1 out of range where lat1 is missing: no error")
replace lon2 = -181 in 22
replace lat1 = -91 in 23
_cgd_vars lat1 lon1 lat2 lon2, name("first failing coordinate reported")
restore
gen str3 s = "1"
scalar __str = "a"
foreach call in "lat1 lon1 lat2 s" "lat1 lon1 lat2 __str" "lat1 lon1 lat2 abc" "lat1 lon1 lat2 200" ///
    "lat1 lon1 95 lon2" "lat1 lon1 lat2" "lat1 lon1 lat2 lon2 lon1" "s lon1 lat2 lon2" {
    _cgd_vars `call', name("error: `call'")
}
_cgd_vars lat1 lon1 lat2 lon2, opts(sphere ellipsoid(1,2)) name("error: sphere and ellipsoid")
_cgd_vars lat1 lon1 lat2 lon2, opts(ellipsoid(a,b)) name("error: ellipsoid() not numbers")
capture cgeonear lat1 lon1 lat2 lon2
if _rc == 198 test_pass "error: no generate()"
else test_fail "error: no generate()" "r(`=_rc')"
capture cgeonear lat1 lon1 lat2 lon2, gen(lat1)
if _rc == 110 test_pass "error: generate() exists"
else test_fail "error: generate() exists" "r(`=_rc')"
capture cgeonear lat1 lon1 lat2 lon2, gen(new) threads(-1)
if _rc == 198 test_pass "error: threads()"
else test_fail "error: threads()" "r(`=_rc')"

* Scalars and numbers: displayed and returned in r()
_cgd_scalar 42.265837 -83.748696 42.207667 -83.356022, name("scalar: ellipsoid")
_cgd_scalar 42.265837 -83.748696 42.207667 -83.356022, opts(miles) name("scalar: miles")
_cgd_scalar 42.265837 -83.748696 42.207667 -83.356022, opts(sphere) name("scalar: sphere")
_cgd_scalar 42.265837 -83.748696 42.207667 -83.356022, opts(radius(6000) miles) name("scalar: radius()")
_cgd_scalar 51.47803 -0.00145 51.47803 0, name("scalar: Greenwich")
_cgd_scalar __s1 __s2 51.47803 0, opts(ellipsoid(6378249.145,293.465)) name("scalar: scalars, Clarke 1880")
_cgd_scalar 10 20 10 20, name("scalar: coincident points")
_cgd_scalar 0 10 0 50, name("scalar: equator")
_cgd_scalar 10 20 -10 -160, name("scalar: antipodal (no convergence)")
_cgd_scalar 10 20 -10 -159.5, name("scalar: nearly antipodal")
forvalues m = 2/6 {
    _cgd_scalar 42.265837 -83.748696 -12.5 100, opts(maxiter(`m')) name("scalar: maxiter(`m')")
}
_cgd_scalar 10 20 . 30, name("scalar: a missing coordinate")
_cgd_scalar 10 20 95 30, name("scalar: latitude out of range")
_cgd_scalar 10 200 5 30, name("scalar: longitude out of range")
_cgd_scalar 10 20 5 abc, name("scalar: not a number")
capture cgeonear 10 20 30 40 in 1/5
if _rc == 198 test_pass "scalar: in not allowed"
else test_fail "scalar: in not allowed" "r(`=_rc')"
capture cgeonear 10 20 30 40, gen(x)
if _rc == 198 test_pass "scalar: nothing to generate"
else test_fail "scalar: nothing to generate" "r(`=_rc')"
}
print_summary "cgeonear_dist"
    global CTOOLS_TEST_COMPLETE "checks"
