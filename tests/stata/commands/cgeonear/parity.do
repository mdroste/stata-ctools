* Reference tests require SSC geonear 2.0.3.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/esample_helpers.do"
do "tests/stata/lib/cgeonear_helpers.do"
do "tests/stata/lib/logged_output.do"
which geonear
which cgeonear
tempfile bg cell glob_b glob_n dup panel sbase snbor ref tmp
quietly {

* ---------------------------------------------------------------------------
* Data: geonear's help example (block groups, cell towers) with co-located
* towers, and a global set including the poles and the date line
* ---------------------------------------------------------------------------
clear
set seed 123456
set obs 3278
gen bgid = _n
gen double bglat = 37 + (41 - 37) * runiform()
gen double bglon = -109 + (109 - 102) * runiform()
save `bg'
clear
set obs 1000
gen ctid = _n
gen double ctlat = 37 + (41 - 37) * runiform()
gen double ctlon = -109 + (109 - 102) * runiform()
* three towers at one place, two more at another
replace ctlat = ctlat[10] in 11/12
replace ctlon = ctlon[10] in 11/12
replace ctlat = ctlat[500] in 900
replace ctlon = ctlon[500] in 900
label variable ctid "cell tower"
save `cell'

clear
set seed 2468
set obs 4000
gen long bid = _n
gen double blat = asin(2 * runiform() - 1) * 180 / _pi
gen double blon = 360 * runiform() - 180
replace blat = 90 in 1
replace blat = -90 in 2
replace blon = 180 in 3
replace blon = -180 in 4
replace blat = 0 in 5/6
save `glob_b'
clear
set obs 25000
gen long nid0 = 100000 + _n
gen double nlat = asin(2 * runiform() - 1) * 180 / _pi
gen double nlon = 360 * runiform() - 180
replace nlat = 89.9 in 1
replace nlat = -89.95 in 2
replace nlon = 179.99 in 3
replace nlon = -179.99 in 4
replace nlat = 0 in 5/9
save `glob_n'

* ---------------------------------------------------------------------------
* Wide form
* ---------------------------------------------------------------------------
_cgn_wide, master(`bg') using(`cell') vars(bgid bglat bglon) n(ctid ctlat ctlon) ///
    name("wide: nearest neighbor")
foreach k in 2 3 5 {
    _cgn_wide, master(`bg') using(`cell') vars(bgid bglat bglon) n(ctid ctlat ctlon) ///
        opts(near(`k')) name("wide: near(`k')")
}
_cgn_wide, master(`bg') using(`cell') vars(bgid bglat bglon) n(ctid ctlat ctlon) ///
    opts(near(3) miles genstub(tower)) name("wide: miles genstub()")
_cgn_wide, master(`bg') using(`cell') vars(bgid bglat bglon) n(ctid ctlat ctlon) ///
    opts(radius(6378.137) near(2)) name("wide: radius()")
_cgn_wide, master(`cell') using(`cell') vars(ctid ctlat ctlon) n(ctid ctlat ctlon) ///
    opts(ignoreself) name("wide: ignoreself, co-located towers")
_cgn_wide, master(`cell') using(`cell') vars(ctid ctlat ctlon) n(ctid ctlat ctlon) ///
    opts(ignoreself near(4)) name("wide: ignoreself near(4)")
_cgn_wide, master(`cell') using(`cell') vars(ctid ctlat ctlon) n(ctid ctlat ctlon) ///
    opts(near(3)) name("wide: self included, ties at distance 0")
_cgn_wide, master(`bg') using(`cell') vars(bgid bglat bglon) n(ctid ctlat ctlon) ///
    opts(ellipsoid) tol(1e-12) name("wide: ellipsoid")
_cgn_wide, master(`bg') using(`cell') vars(bgid bglat bglon) n(ctid ctlat ctlon) ///
    opts(near(3) a(6377397.155) f(299.1528128) miles) tol(1e-12) name("wide: custom ellipsoid")
_cgn_wide, master(`glob_b') using(`glob_n') vars(bid blat blon) n(nid0 nlat nlon) ///
    opts(near(5)) name("wide: global, poles and date line")
_cgn_wide, master(`glob_b') using(`glob_n') vars(bid blat blon) n(nid0 nlat nlon) ///
    opts(near(2) ellipsoid) tol(1e-12) name("wide: global ellipsoid")
* compatibility options are accepted
_cgn_wide, master(`bg') using(`cell') vars(bgid bglat bglon) n(ctid ctlat ctlon) ///
    opts(ops(500) report(1) maxbases(10)) name("wide: ops() report() maxbases()")

* ---------------------------------------------------------------------------
* Long form
* ---------------------------------------------------------------------------
use `cell', clear
rename ctid ctid0
label variable ctid0 "base tower"
save `tmp'
foreach opts in "" "ignoreself" "near(3)" "near(0) within(50) ignoreself" "within(20) near(2)" ///
    "within(20) near(2) limit(3)" "within(30) near(0) limit(5)" "within(25) miles" ///
    "near(4) ellipsoid" "within(30) ellipsoid miles" "radius(6000) within(40)" {
    _cgn_long, master(`tmp') using(`cell') vars(ctid0 ctlat ctlon) n(ctid ctlat ctlon) ///
        opts(`opts') name("long: `opts'")
}
_cgn_long, master(`bg') using(`cell') vars(bgid bglat bglon) n(ctid ctlat ctlon) ///
    opts(within(5)) name("long: nearest and all within 5 km")
_cgn_long, master(`glob_b') using(`glob_n') vars(bid blat blon) n(nid0 nlat nlon) ///
    opts(within(250) near(2)) name("long: global within(250)")
* every pair: a within() larger than any distance
use `cell' in 1/40, clear
rename ctid ctid0
save `ref', replace
use `cell' in 1/60, clear
save `dup', replace
_cgn_long, master(`ref') using(`dup') vars(ctid0 ctlat ctlon) n(ctid ctlat ctlon) ///
    opts(within(25000) near(0)) name("long: all pairs")

* ---------------------------------------------------------------------------
* Identifiers: repeated, missing, string, labelled; coordinates as float
* ---------------------------------------------------------------------------
clear
set seed 77
set obs 900
gen int pid = ceil(_n / 3)
gen float plat = 37 + 4 * runiform()
gen float plon = -109 + 7 * runiform()
bysort pid: replace plat = plat[1]
bysort pid: replace plon = plon[1]
gen year = 2000 + mod(_n, 3)
replace plat = . in 4
replace plon = . in 7/9
replace pid = . in 10/11
replace pid = .a in 12
gsort -year pid
label define pidlab 1 "first" 2 "second"
label values pid pidlab
label variable pid "panel id"
notes pid: a note
notes: base note
label data "panel"
char _dta[origin] base
save `panel'
_cgn_wide, master(`panel') using(`cell') vars(pid plat plon) n(ctid ctlat ctlon) ///
    opts(near(2)) name("wide: repeated, missing and labelled ids")
_cgn_long, master(`panel') using(`cell') vars(pid plat plon) n(ctid ctlat ctlon) ///
    opts(near(2) within(3)) name("long: repeated, missing and labelled ids")

use `cell', clear
gen str8 sid = "t" + string(ctid, "%04.0f")
replace sid = "" in 5
label variable sid "string tower id"
notes: nbor note
notes: base note
char _dta[origin] nbor
char _dta[extra] nbor-only
save `snbor'
use `bg', clear
gen str6 sbg = "b" + string(bgid)
save `sbase'
_cgn_wide, master(`sbase') using(`snbor') vars(sbg bglat bglon) n(sid ctlat ctlon) ///
    opts(near(2)) name("wide: string ids")
_cgn_wide, master(`bg') using(`snbor') vars(bgid bglat bglon) n(sid ctlat ctlon) ///
    name("wide: numeric base, string neighbor ids")
_cgn_long, master(`sbase') using(`snbor') vars(sbg bglat bglon) n(sid ctlat ctlon) ///
    opts(within(4)) name("long: string ids")
_cgn_long, master(`panel') using(`snbor') vars(pid plat plon) n(sid ctlat ctlon) ///
    opts(within(4) near(1)) name("long: notes and characteristics of both files")
use `snbor', clear
rename sid sid0
save `tmp', replace
_cgn_long, master(`tmp') using(`snbor') vars(sid0 ctlat ctlon) n(sid ctlat ctlon) ///
    opts(ignoreself within(2)) name("long: string ids, ignoreself")
* abbreviated neighbor variables, file name with spaces
use `cell', clear
local spaced "`c(tmpdir)'/cgeonear test cell.dta"
save "`spaced'", replace
_cgn_wide, master(`bg') using(`spaced') vars(bgid bglat bglon) n(ctid ctla ctlo) ///
    name("wide: abbreviations and a file name with spaces")
use `bg', clear
rename bgid ctidx
save `tmp', replace
_cgn_long, master(`tmp') using(`spaced') vars(ctidx bglat bglon) n(cti ctla ctlo) ///
    opts(within(3)) name("long: abbreviations")
erase "`spaced'"

* ---------------------------------------------------------------------------
* Errors: geonear's return codes, data unchanged
* ---------------------------------------------------------------------------
local errs `""bgid bglat bglon using `cell', n(ctid ctlat ctlon) near(2000)""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon) wide long""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon) within(5)""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon) limit(5)""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon) long genstub(x)""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon) long near(3) limit(2)""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon) near(0)""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon) long near(-1)""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon) radius(6000) ellipsoid""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon) a(6378137)""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon) a(-1) f(298)""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon) a(6378137) f(-3)""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon) radius(abc)""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon) radius(-1)""'
local errs `"`errs' "bgid bglat bglon using `cell', n(bgid ctlat ctlon) long""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon ctid)""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctidx ctlat ctlon)""'
local errs `"`errs' "bgid bglat bglon using `cell'_nofile, n(ctid ctlat ctlon)""'
local errs `"`errs' "bgid bglat bglon using `snbor', n(sid ctlat ctlon) ignoreself""'
local errs `"`errs' "bgid bglat bglon using `cell', n(ctid ctlat ctlon) ignoreself near(1000)""'
local i 0
foreach e of local errs {
    local ++i
    _cgn_error, master(`bg') cmd(`e') name("error `i': `e'")
}
foreach change in "replace bglat = 95 in 5" "replace bglon = -181 in 9" ///
    "replace bglat = ." "replace bgid = 2 in 3" "drop if _n" "tostring bglon, replace force" {
    use `bg', clear
    `change'
    save `tmp', replace
    _cgn_error, master(`tmp') cmd(bgid bglat bglon using `cell', n(ctid ctlat ctlon)) ///
        name("base data: `change'")
}
foreach change in "replace ctlat = -91 in 5" "replace ctlon = 181 in 9" ///
    "replace ctlat = ." "replace ctid = 2 in 3" "replace ctid = ." {
    use `cell', clear
    `change'
    save `tmp', replace
    _cgn_error, master(`bg') cmd(bgid bglat bglon using `tmp', n(ctid ctlat ctlon)) ///
        name("neighbor data: `change'")
}
use `cell', clear
tostring ctlat, replace force
save `tmp', replace
_cgn_error, master(`bg') cmd(bgid bglat bglon using `tmp', n(ctid ctlat ctlon)) ///
    name("neighbor data: string latitude")

* ---------------------------------------------------------------------------
* Messages
* ---------------------------------------------------------------------------
* the message and code are geonear's
use `bg', clear
replace bglat = 95 in 5
noisily _ct_same_output "message: latitude range" `"geonear bgid bglat bglon using `cell', n(ctid ctlat ctlon)"' ///
    `"cgeonear bgid bglat bglon using `cell', n(ctid ctlat ctlon)"' nodata

* ---------------------------------------------------------------------------
* Where cgeonear differs (documented)
* ---------------------------------------------------------------------------
use `bg', clear
gen nid = -1
tempfile before
preserve
geonear bgid bglat bglon using `cell', n(ctid ctlat ctlon)
save `before'
restore
capture cgeonear bgid bglat bglon using `cell', n(ctid ctlat ctlon)
local rc = _rc
capture cf _all using `before', all
if `rc' == 0 & !_rc test_pass "existing wide result variable equals geonear's master merge"
else test_fail "existing wide result variable equals geonear's master merge" "r(`rc')"
use `bg', clear
gen _merge = 1
set seed 5
gen double __u = runiform()
sort __u
drop __u
capture cgeonear bgid bglat bglon using `cell', n(ctid ctlat ctlon)
if !_rc & "`: sortedby'" == "bgid" test_pass "difference: _merge allowed, reordered data sorted by baseid"
else test_fail "difference: _merge allowed, reordered data sorted by baseid" "r(`=_rc') sortedby `: sortedby'"
* neighbors() without a using file is the nearest-neighbor form: geonear's error
use `bg', clear
capture geonear bgid bglat bglon, n(ctid ctlat ctlon)
local rc_ref = _rc
capture cgeonear bgid bglat bglon, n(ctid ctlat ctlon)
if _rc == `rc_ref' & _rc test_pass "form: neighbors() without using"
else test_fail "form: neighbors() without using" "r(`=_rc'), geonear r(`rc_ref')"
* data already in baseid order are not reordered, and keep their sort marker
use `bg', clear
sort bgid bglat
capture cgeonear bgid bglat bglon using `cell', n(ctid ctlat ctlon)
local ok = !_rc & "`: sortedby'" == "bgid bglat"
capture assert bgid == _n
if `ok' & !_rc test_pass "data in baseid order stay as they are"
else test_fail "data in baseid order stay as they are" "sortedby `: sortedby'"
use `cell', clear
generate strL sl = string(ctid)
save `tmp', replace
use `bg', clear
capture cgeonear bgid bglat bglon using `tmp', n(sl ctlat ctlon)
if _rc == 109 test_pass "difference: strL identifiers are r(109)"
else test_fail "difference: strL identifiers are r(109)" "r(`=_rc')"

* ---------------------------------------------------------------------------
* Threads and verbose: the same results at any thread count
* ---------------------------------------------------------------------------
foreach form in "" "long within(30)" {
    use `glob_b', clear
    cgeonear bid blat blon using `glob_n', n(nid0 nlat nlon) near(3) `form' threads(1)
    save `ref', replace
    use `glob_b', clear
    noisily cgeonear bid blat blon using `glob_n', n(nid0 nlat nlon) near(3) `form' threads(4) verbose
    capture cf _all using `ref', all
    if _rc test_fail "threads(1) and threads(4): `form'" "results differ"
    else test_pass "threads(1) and threads(4): `form'"
}
use `bg', clear
capture cgeonear bgid bglat bglon using `cell', n(ctid ctlat ctlon) threads(300)
if _rc == 198 test_pass "threads() range"
else test_fail "threads() range" "r(`=_rc')"

* ---------------------------------------------------------------------------
* e(sample) as geonear leaves it
* ---------------------------------------------------------------------------
global CTOOLS_cgn_master `bg'
global CTOOLS_cgn_using `cell'
capture program drop _cgn_es_setup
program define _cgn_es_setup
    use "$CTOOLS_cgn_master", clear
    gen long __obs = _n
    quietly regress bglat bglon if mod(bgid, 3)
    estimates store m2
    quietly regress bglat bglon if mod(bgid, 2)
    estimates store m1
end
_ctools_esample_case, setup(_cgn_es_setup) ///
    native(geonear bgid bglat bglon using "$CTOOLS_cgn_using", n(ctid ctlat ctlon)) ///
    ctools(cgeonear bgid bglat bglon using "$CTOOLS_cgn_using", n(ctid ctlat ctlon)) ///
    sortby(bgid __obs) testname("e(sample) after cgeonear (wide)")
* the same with data that must be reordered by baseid
capture program drop _cgn_es_shuffled
program define _cgn_es_shuffled
    _cgn_es_setup
    set seed 11
    gen double __u = runiform()
    sort __u
    drop __u
end
_ctools_esample_case, setup(_cgn_es_shuffled) ///
    native(geonear bgid bglat bglon using "$CTOOLS_cgn_using", n(ctid ctlat ctlon) near(2)) ///
    ctools(cgeonear bgid bglat bglon using "$CTOOLS_cgn_using", n(ctid ctlat ctlon) near(2)) ///
    sortby(bgid __obs) testname("e(sample) after cgeonear (wide, reordered)")
global CTOOLS_cgn_master
global CTOOLS_cgn_using

* ---------------------------------------------------------------------------
* Break and failures leave the data as they were; the plugin keeps nothing
* ---------------------------------------------------------------------------
use `bg', clear
capture geonear bgid bglat bglon using `cell', n(ctid ctlat ctlon) near(3) genstub(1x)
local rc_ref = _rc
quietly datasignature
local sig `r(datasignature)'
capture cgeonear bgid bglat bglon using `cell', n(ctid ctlat ctlon) near(3) genstub(1x)
local rc = _rc
quietly datasignature
if `rc' == `rc_ref' & `rc' & "`r(datasignature)'" == "`sig'" test_pass "invalid genstub() refused"
else test_fail "invalid genstub() refused" "r(`rc'), geonear r(`rc_ref'), or the data changed"
* the next call gives geonear's result
preserve
geonear bgid bglat bglon using `cell', n(ctid ctlat ctlon)
save `before', replace
restore
capture cgeonear bgid bglat bglon using `cell', n(ctid ctlat ctlon)
local rc = _rc
local k = c(k)
capture cf _all using `before', all
local same = !_rc
quietly describe using `before'
if !`rc' & `same' & `k' == r(k) test_pass "a call after a failure"
else test_fail "a call after a failure" "r(`rc'), same as geonear `same', k=`k' vs `=r(k)'"
}
print_summary "cgeonear"
global CTOOLS_TEST_COMPLETE "checks"
