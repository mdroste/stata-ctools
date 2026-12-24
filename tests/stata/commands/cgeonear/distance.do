* cgeonear's distance form (four coordinates) against SSC geodist 1.1.0.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/cgeonear_helpers.do"
which geodist
which cgeonear
quietly {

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

* a dataset without observations: no distance, and the new variable exists
preserve
drop if 1
_cgd_vars lat1 lon1 lat2 lon2, name("no observations: variables") runs
_cgd_vars lat1 lon1 40 -71, name("no observations: variables and constants") runs
_cgd_vars lat1 lon1 lat2 lon2, opts(sphere) copts(verbose) ifin(if lat1 > 0) ///
    name("no observations: sphere, if, verbose") runs
restore

* geodist's range checks: each variable on the observations whose
* variables before it are nonmissing
preserve
replace lat2 = 95 in 1
_cgd_vars lat1 lon1 lat2 lon2, name("out of range where lat1 is missing: no error") runs
replace lat2 = 95 in 30000
_cgd_vars lat1 lon1 lat2 lon2, name("lat2 out of range: error") stops
restore
preserve
replace lat1 = 100 in 11
_cgd_vars lat1 lon1 lat2 lon2, name("lat1 out of range where lon2 is missing: error") stops
restore
preserve
replace lon1 = 200 in 5
_cgd_vars lat1 lon1 lat2 lon2, name("lon1 out of range where lat1 is missing: no error") runs
replace lon2 = -181 in 22
replace lat1 = -91 in 23
_cgd_vars lat1 lon1 lat2 lon2, name("first failing coordinate reported") stops
restore
gen str3 s = "1"
scalar __str = "a"
foreach call in "lat1 lon1 lat2 s" "lat1 lon1 lat2 __str" "lat1 lon1 lat2 abc" "lat1 lon1 lat2 200" ///
    "lat1 lon1 95 lon2" "lat1 lon1 lat2" "lat1 lon1 lat2 lon2 lon1" "s lon1 lat2 lon2" {
    _cgd_vars `call', name("error: `call'") stops
}
_cgd_vars lat1 lon1 lat2 lon2, opts(sphere ellipsoid(1,2)) name("error: sphere and ellipsoid") stops
_cgd_vars lat1 lon1 lat2 lon2, opts(ellipsoid(a,b)) name("error: ellipsoid() not numbers") stops
capture geodist lat1 lon1 lat2 lon2
local rc_ref = _rc
capture cgeonear lat1 lon1 lat2 lon2
if _rc == 198 & `rc_ref' == 198 test_pass "error: no generate()"
else test_fail "error: no generate()" "r(`=_rc'), geodist r(`rc_ref')"
capture geodist lat1 lon1 lat2 lon2, gen(lat1)
local rc_ref = _rc
capture cgeonear lat1 lon1 lat2 lon2, gen(lat1)
if _rc == 110 & `rc_ref' == 110 test_pass "error: generate() exists"
else test_fail "error: generate() exists" "r(`=_rc'), geodist r(`rc_ref')"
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
