* Extra edge cases for both forms: against SSC geonear 2.0.3 and geodist 1.1.0.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/cgeonear_helpers.do"
which geonear
which geodist
which cgeonear
tempfile pb pn b n ref tmp tmp2 dupn dupb big_b big_n
quietly {

* ---------------------------------------------------------------------------
* Helpers (the other cases' helpers are not defined when this case runs alone)
* ---------------------------------------------------------------------------
* Wide form against geonear: identical results, metadata, observations of
* one baseid in their original order; distances to tol (relative) if given
capture program drop _cgx_wide
program define _cgx_wide
    syntax, master(string) using(string) vars(string) n(string) name(string) ///
        [opts(string) tol(real 0)]
    tempfile ref
    use `"`master'"', clear
    unab vars : `vars'
    gettoken baseid : vars
    gen long __obs = _n
    capture geonear `vars' using `"`using'"', n(`n') `opts'
    if _rc {
        test_fail "`name'" "geonear r(`=_rc')"
        exit
    }
    mata: st_local("sig_ref", _cgn_sig(0))
    sort `baseid' __obs
    save `ref'
    use `"`master'"', clear
    gen long __obs = _n
    capture cgeonear `vars' using `"`using'"', n(`n') `opts'
    if _rc {
        test_fail "`name'" "cgeonear r(`=_rc')"
        exit
    }
    mata: st_local("sig", _cgn_sig(0))
    tempvar pos
    gen long `pos' = _n
    sort `baseid' __obs
    capture assert `pos' == _n
    local order_ok = !_rc
    drop `pos'
    if `"`sig'"' != `"`sig_ref'"' {
        test_fail "`name'" "metadata differ: `sig' vs `sig_ref'"
        exit
    }
    if !`order_ok' {
        test_fail "`name'" "observations of one `baseid' not in their order"
        exit
    }
    if `tol' == 0 {
        capture cf _all using `ref', all
        if _rc test_fail "`name'" "results differ from geonear"
        else test_pass "`name'"
        exit
    }
    local dvars
    foreach stub in km_to_* mi_to_* {
        capture unab more : `stub'
        if !_rc local dvars `dvars' `more'
    }
    local ok 1
    foreach v of local dvars {
        rename `v' __c_`v'
    }
    merge 1:1 `baseid' __obs using `ref', nogenerate
    foreach v of local dvars {
        capture assert reldif(__c_`v', `v') <= `tol' | (missing(__c_`v') & missing(`v'))
        if _rc local ok 0
        drop `v' __c_`v'
    }
    capture cf _all using `ref'
    if _rc local ok 0
    if `ok' test_pass "`name'"
    else test_fail "`name'" "results differ from geonear beyond `tol'"
end

* Long form against geonear: same observations, order, metadata, sort marker
capture program drop _cgx_long
program define _cgx_long
    syntax, master(string) using(string) vars(string) n(string) name(string) [opts(string)]
    tempfile ref
    use `"`master'"', clear
    capture geonear `vars' using `"`using'"', n(`n') long `opts'
    if _rc {
        test_fail "`name'" "geonear r(`=_rc')"
        exit
    }
    mata: st_local("sig_ref", _cgn_sig(1))
    local N_ref = _N
    save `ref'
    use `"`master'"', clear
    capture cgeonear `vars' using `"`using'"', n(`n') long `opts'
    if _rc {
        test_fail "`name'" "cgeonear r(`=_rc')"
        exit
    }
    mata: st_local("sig", _cgn_sig(1))
    if `"`sig'"' != `"`sig_ref'"' {
        test_fail "`name'" "metadata differ: `sig' vs `sig_ref'"
        exit
    }
    if _N != `N_ref' {
        test_fail "`name'" "`=_N' observations, geonear `N_ref'"
        exit
    }
    capture cf _all using `ref', all
    if _rc test_fail "`name'" "results differ from geonear"
    else test_pass "`name'"
end

* The same error code as geonear, and the data left as they were
capture program drop _cgx_error
program define _cgx_error
    syntax, master(string) cmd(string asis) name(string)
    use `"`master'"', clear
    capture geonear `cmd'
    local rc_ref = _rc
    use `"`master'"', clear
    tempfile before
    save `before'
    capture cgeonear `cmd'
    local rc = _rc
    if `rc' != `rc_ref' test_fail "`name'" "r(`rc'), geonear r(`rc_ref')"
    else if `rc' == 0 test_fail "`name'" "no error"
    else {
        capture cf _all using `before', all
        if _rc test_fail "`name'" "data changed after the error"
        else test_pass "`name'"
    }
end

* Distance form, variables: as geodist (a few last-digit atan2 differences)
capture program drop _cgx_vars
program define _cgx_vars
    syntax anything, name(string) [opts(string) copts(string) ifin(string asis)]
    capture drop __g
    capture drop __c
    local k0 = c(k)
    capture geodist `anything' `ifin', gen(__g) `opts'
    local rc_ref = _rc
    capture cgeonear `anything' `ifin', gen(__c) `opts' `copts'
    local rc = _rc
    if `rc' != `rc_ref' {
        test_fail "`name'" "r(`rc'), geodist r(`rc_ref')"
        exit
    }
    if `rc' {
        capture confirm variable __c
        if !_rc test_fail "`name'" "generate() variable left after the error"
        else test_pass "`name'"
        exit
    }
    quietly count if __g != __c
    local ndiff = r(N)
    capture assert reldif(__g, __c) < 1e-14 | __g == __c
    local close = !_rc
    quietly count if __g == .a
    local na_ref = r(N)
    quietly count if __c == .a
    local na = r(N)
    if "`: type __c'" != "`: type __g'" | "`: format __c'" != "`: format __g'" {
        test_fail "`name'" "type/format `: type __c' `: format __c' vs `: type __g' `: format __g'"
    }
    else if !`close' | `na' != `na_ref' | `ndiff' > ceil(_N / 1000) {
        test_fail "`name'" "`ndiff' distances differ (.a: `na' vs `na_ref')"
    }
    else test_pass "`name'"
end

* Distance form, numbers: the same return code, r(distance), r(iterations)
* under each of several option sets
capture program drop _cgx_scalar
program define _cgx_scalar
    syntax anything, name(string) [optsets(string asis)]
    if `"`optsets'"' == "" local optsets maxiter(25)
    local ok 1
    local why
    foreach o of local optsets {
        tempname d_ref
        capture geodist `anything', `o'
        local rc_ref = _rc
        scalar `d_ref' = r(distance)
        local i_ref "`r(iterations)'"
        local r_ref : r(scalars)
        capture cgeonear `anything', `o'
        local rc = _rc
        local same = (r(distance) == scalar(`d_ref')) | (missing(r(distance)) & ///
            missing(scalar(`d_ref')) & string(r(distance)) == string(scalar(`d_ref')))
        if `rc' != `rc_ref' {
            local ok 0
            local why `why' [`o': r(`rc') vs r(`rc_ref')]
        }
        else if !`rc' & (!`same' | "`r(iterations)'" != "`i_ref'" | "`: r(scalars)'" != "`r_ref'") {
            local ok 0
            local why `why' [`o': `=r(distance)' vs `=scalar(`d_ref')', iter `r(iterations)' vs `i_ref']
        }
    }
    if `ok' test_pass "`name'"
    else test_fail "`name'" "`why'"
end

* ---------------------------------------------------------------------------
* Poles and the date line: one place with several coordinates
* ---------------------------------------------------------------------------
clear
input long nid double(nlat nlon)
1 90 0
2 90 100
3 90 -170
4 0 180
5 0 -180
6 0 179.9999
7 -90 10
8 -90 -10
9 45 45
10 -45 -135
end
save `pn'
clear
input long bid double(blat blon)
101 90 50
102 0 -180
103 -90 0
104 45 45
105 -45 45
end
save `pb'
_cgx_wide, master(`pb') using(`pn') vars(bid blat blon) n(nid nlat nlon) ///
    name("extra wide: poles and date line, nearest")
_cgx_wide, master(`pb') using(`pn') vars(bid blat blon) n(nid nlat nlon) ///
    opts(ellipsoid) tol(1e-12) name("extra wide: poles and date line, ellipsoid")
use `pn', clear
rename nid bid
save `tmp', replace
_cgx_wide, master(`pb') using(`tmp') vars(bid blat blon) n(bid nlat nlon) ///
    opts(ignoreself) name("extra wide: poles, ignoreself with no shared id")
foreach o in "near(10)" "near(10) ellipsoid" "near(0)" "near(0) within(1)" ///
    "near(0) within(20000) ellipsoid" "near(3) miles" "near(2) within(6000) limit(4)" {
    _cgx_long, master(`pb') using(`pn') vars(bid blat blon) n(nid nlat nlon) ///
        opts(`o') name("extra long: poles and date line, `o'")
}
* no pair at all: an empty result with the three variables
use `pn', clear
replace nlat = nlat / 2 + 1
save `tmp', replace
_cgx_long, master(`pb') using(`tmp') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(0)) name("extra long: near(0) and no coincident location")

* one base, one neighbor; nearcount() equal to the number of neighbors
use `pb' in 3, clear
save `tmp', replace
use `pn' in 9, clear
save `tmp2', replace
_cgx_wide, master(`tmp') using(`tmp2') vars(bid blat blon) n(nid nlat nlon) ///
    name("extra wide: one base, one neighbor")
_cgx_long, master(`tmp') using(`tmp2') vars(bid blat blon) n(nid nlat nlon) ///
    opts(within(1)) name("extra long: one base, one neighbor")
clear
set seed 2718
set obs 7
gen long nid = _n
gen double nlat = 180 * runiform() - 90
gen double nlon = 360 * runiform() - 180
save `tmp2', replace
clear
set obs 50
gen long bid = _n
gen double blat = 180 * runiform() - 90
gen double blon = 360 * runiform() - 180
save `tmp', replace
_cgx_wide, master(`tmp') using(`tmp2') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(7)) name("extra wide: nearcount() = every neighbor")
use `tmp2', clear
rename nid bid
save `tmp2', replace
_cgx_wide, master(`tmp') using(`tmp2') vars(bid blat blon) n(bid nlat nlon) ///
    opts(near(6) ignoreself) name("extra wide: nearcount() + ignoreself = every neighbor")

* ---------------------------------------------------------------------------
* Ties: equal distances at different places, string identifiers in byte order
* ---------------------------------------------------------------------------
clear
input long nid double(nlat nlon)
40 0 1
30 0 -1
20 1 0
10 -1 0
end
save `tmp2', replace
clear
input long bid double(blat blon)
1 0 0
2 0 0
end
save `tmp', replace
_cgx_wide, master(`tmp') using(`tmp2') vars(bid blat blon) n(nid nlat nlon) ///
    name("extra wide: four equidistant neighbors, nearest by nborid")
_cgx_wide, master(`tmp') using(`tmp2') vars(bid blat blon) n(nid nlat nlon) ///
    opts(ellipsoid miles) name("extra wide: equidistant neighbors, ellipsoid miles")
_cgx_long, master(`tmp') using(`tmp2') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(4)) name("extra long: four equidistant neighbors")
_cgx_long, master(`tmp') using(`tmp2') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(1) limit(2) within(200)) name("extra long: limit() cuts a tie")
clear
input str5 sid double(nlat nlon)
"b" 0 1
"B" 0 -1
"10" 1 0
"9" -1 0
"" -1 0
end
replace sid = ustrunescape("é") in 5
save `tmp2', replace
_cgx_long, master(`tmp') using(`tmp2') vars(bid blat blon) n(sid nlat nlon) ///
    opts(near(5)) name("extra long: string ties in byte order")
_cgx_wide, master(`tmp') using(`tmp2') vars(bid blat blon) n(sid nlat nlon) ///
    name("extra wide: string ties in byte order")
clear
input double nid double(nlat nlon)
-5 0 1
-2.5 0 -1
1e-10 1 0
-1e300 -1 0
end
save `tmp2', replace
_cgx_long, master(`tmp') using(`tmp2') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(4)) name("extra long: negative and fractional nborid ties")
_cgx_wide, master(`tmp') using(`tmp2') vars(bid blat blon) n(nid nlat nlon) ///
    name("extra wide: negative and fractional nborid ties")

* ---------------------------------------------------------------------------
* Many duplicate locations, degenerate layouts for the k-d tree
* ---------------------------------------------------------------------------
clear
set seed 31337
set obs 6000
gen long nid = _n
gen double nlat = cond(mod(_n, 3) == 0, 10, cond(mod(_n, 3) == 1, 10.5, 11))
gen double nlon = 20
save `dupn'
clear
set obs 500
gen long bid = _n
gen double blat = 10 + runiform()
gen double blon = 20 + runiform() - .5
replace blat = 10.25 in 1/200
replace blon = 20 in 1/200
save `dupb'
_cgx_wide, master(`dupb') using(`dupn') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(5)) name("extra wide: 6000 neighbors at 3 places, near(5)")
_cgx_long, master(`dupb') using(`dupn') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(5)) name("extra long: 6000 neighbors at 3 places, near(5)")
_cgx_long, master(`dupb') using(`dupn') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(0) within(40) limit(7)) name("extra long: duplicates, within() limit()")
* every neighbor at one place
use `dupn' in 1/300, clear
replace nlat = 10.4
save `tmp', replace
_cgx_wide, master(`dupb') using(`tmp') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(4)) name("extra wide: all neighbors co-located")
_cgx_long, master(`dupb') using(`tmp') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(3) ellipsoid) name("extra long: all neighbors co-located, ellipsoid")
* neighbors on the equator, and on one meridian
clear
set seed 4242
set obs 3000
gen long nid = _n
gen double nlat = 0
gen double nlon = 360 * runiform() - 180
save `tmp', replace
replace nlat = 180 * runiform() - 90
replace nlon = 30
save `tmp2', replace
clear
set obs 800
gen long bid = _n
gen double blat = 40 * runiform() - 20
gen double blon = 360 * runiform() - 180
save `b'
_cgx_wide, master(`b') using(`tmp') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(3)) name("extra wide: neighbors on the equator")
_cgx_wide, master(`b') using(`tmp2') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(3)) name("extra wide: neighbors on one meridian")
_cgx_long, master(`b') using(`tmp2') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(2) within(300) ellipsoid) name("extra long: one meridian, ellipsoid")

* ---------------------------------------------------------------------------
* Large N: the k-d tree over 50,000 neighbors for 1,000,000 bases; each
* base's neighbors do not depend on the other bases, so a subset of the
* bases is checked against geonear
* ---------------------------------------------------------------------------
clear
set seed 8080
set obs 50000
gen long nid = _n
gen double nlat = asin(2 * runiform() - 1) * 180 / _pi
gen double nlon = 360 * runiform() - 180
* clusters of identical places
replace nlat = nlat[_n - 1] if mod(_n, 10) == 0
replace nlon = nlon[_n - 1] if mod(_n, 10) == 0
save `big_n'
clear
set obs 1000000
gen long bid = _n
gen double blat = asin(2 * runiform() - 1) * 180 / _pi
gen double blon = 360 * runiform() - 180
replace blat = 90 in 1/5
replace blon = 180 in 6/10
save `big_b'
use `big_b', clear
cgeonear bid blat blon using `big_n', n(nid nlat nlon) near(3)
keep if mod(bid, 500) == 1
save `ref', replace
use `big_b' if mod(bid, 500) == 1, clear
save `tmp', replace
geonear bid blat blon using `big_n', n(nid nlat nlon) near(3)
sort bid
capture cf _all using `ref', all
if _rc test_fail "extra large: 1M bases, near(3), subset against geonear" "results differ"
else test_pass "extra large: 1M bases, near(3), subset against geonear"
use `big_b', clear
cgeonear bid blat blon using `big_n', n(nid nlat nlon) near(3) threads(1)
keep if mod(bid, 500) == 1
capture cf _all using `ref', all
if _rc test_fail "extra large: threads(1) and the default" "results differ"
else test_pass "extra large: threads(1) and the default"
* neighbors file in another order: the same results
use `big_n', clear
set seed 8081
gen double __u = runiform()
sort __u
drop __u
save `tmp2', replace
use `big_b', clear
cgeonear bid blat blon using `tmp2', n(nid nlat nlon) near(3)
keep if mod(bid, 500) == 1
capture cf _all using `ref', all
if _rc test_fail "extra large: neighbor file order does not matter" "results differ"
else test_pass "extra large: neighbor file order does not matter"
* long form with within()
use `big_b', clear
cgeonear bid blat blon using `big_n', n(nid nlat nlon) long within(60) near(1)
keep if mod(bid, 500) == 1
save `ref', replace
use `tmp', clear
geonear bid blat blon using `big_n', n(nid nlat nlon) long within(60) near(1)
capture cf _all using `ref', all
if _rc test_fail "extra large: 1M bases, long within(60), subset against geonear" "results differ"
else test_pass "extra large: 1M bases, long within(60), subset against geonear"
* long form, ellipsoid, master in another order
use `big_b' in 1/200000, clear
set seed 8082
gen double __u = runiform()
sort __u
drop __u
cgeonear bid blat blon using `big_n', n(nid nlat nlon) long near(2) ellipsoid
keep if mod(bid, 500) == 1
save `ref', replace
use `tmp' if bid <= 200000, clear
geonear bid blat blon using `big_n', n(nid nlat nlon) long near(2) ellipsoid
capture cf _all using `ref', all
if _rc test_fail "extra large: shuffled master, long ellipsoid, subset against geonear" "results differ"
else test_pass "extra large: shuffled master, long ellipsoid, subset against geonear"

* ---------------------------------------------------------------------------
* Missing values of every kind; storage types; metadata
* ---------------------------------------------------------------------------
clear
set seed 5150
set obs 400
gen long nid = _n
gen double nlat = 37 + 4 * runiform()
gen double nlon = -109 + 7 * runiform()
replace nlat = .a in 1
replace nlon = .z in 2
replace nid = .b in 3
replace nid = .z in 4
replace nlat = . in 5
save `n', replace
clear
set obs 900
gen int bid = ceil(_n / 2)
gen float blat = 37 + 4 * runiform()
gen float blon = -109 + 7 * runiform()
bysort bid: replace blat = blat[1]
bysort bid: replace blon = blon[1]
replace blat = .c in 1
replace blon = .y in 4
replace bid = .q in 10/12
replace blat = .k in 21/22
gen strL note = "row " + string(_n)
save `b', replace
_cgx_wide, master(`b') using(`n') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(2)) name("extra wide: extended missing values, strL in master")
_cgx_long, master(`b') using(`n') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(1) within(10)) name("extra long: extended missing values")

* neighbor identifier with a value label, format, notes and characteristics
use `n', clear
recast int nid
format nid %8.3f
label define nidlab 7 "seven" 8 "eight"
label values nid nidlab
label variable nid "neighbor id"
notes nid: about nid
char nid[source] towers
save `tmp', replace
_cgx_wide, master(`b') using(`tmp') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(2)) name("extra wide: labelled and formatted nborid")
_cgx_long, master(`b') using(`tmp') vars(bid blat blon) n(nid nlat nlon) ///
    opts(within(8)) name("extra long: labelled and formatted nborid")
* value labels on the coordinates: geonear's long result has none of them
* (its saved intermediate files drop labels no variable uses any more)
use `tmp', clear
label define latlab 40 "forty"
label values nlat latlab
save `tmp', replace
use `b', clear
label define blonlab -105 "west"
label values blon blonlab
save `tmp2', replace
_cgx_wide, master(`tmp2') using(`tmp') vars(bid blat blon) n(nid nlat nlon) ///
    name("extra wide: labelled coordinates")
_cgx_long, master(`tmp2') using(`tmp') vars(bid blat blon) n(nid nlat nlon) ///
    opts(within(8)) name("extra long: labelled coordinates")

* byte identifiers, float coordinates on both sides
use `n' in 1/100, clear
recast byte nid
gen float fl = nlat
gen float fo = nlon
save `tmp', replace
use `b' in 1/150, clear
recast byte bid
save `tmp2', replace
_cgx_wide, master(`tmp2') using(`tmp') vars(bid blat blon) n(nid fl fo) ///
    opts(near(3) ignoreself) name("extra wide: byte ids, float coordinates, ignoreself")
use `tmp2', clear
rename bid bid0
save `tmp2', replace
_cgx_long, master(`tmp2') using(`tmp') vars(bid0 blat blon) n(nid fl fo) ///
    opts(within(15)) name("extra long: byte ids, float coordinates")

* float base ids against double neighbor ids under ignoreself
clear
input double nid double(nlat nlon)
0.1 0 1
0.2 0 2
1 0 3
end
save `tmp', replace
clear
input float bid double(blat blon)
0.1 0 1
1 0 3
end
save `tmp2', replace
_cgx_wide, master(`tmp2') using(`tmp') vars(bid blat blon) n(nid nlat nlon) ///
    opts(ignoreself) name("extra wide: float and double ids under ignoreself")
use `tmp2', clear
rename bid bid0
save `tmp2', replace
_cgx_long, master(`tmp2') using(`tmp') vars(bid0 blat blon) n(nid nlat nlon) ///
    opts(ignoreself near(2)) name("extra long: float and double ids under ignoreself")

* long str2045 identifiers with unicode text and spaces
use `n' in 1/60, clear
gen str2045 sid = "tower " + string(nid) + " " + ustrunescape("é中") + 2000 * "x"
replace sid = "" in 6
drop nid
save `tmp', replace
use `b' in 1/80, clear
gen str2045 sbid = cond(missing(bid), "", ustrunescape("ü") + string(bid) + 2030 * " ")
drop bid
save `tmp2', replace
_cgx_wide, master(`tmp2') using(`tmp') vars(sbid blat blon) n(sid nlat nlon) ///
    opts(near(2)) name("extra wide: str2045 unicode ids")
_cgx_long, master(`tmp2') using(`tmp') vars(sbid blat blon) n(sid nlat nlon) ///
    opts(within(20)) name("extra long: str2045 unicode ids")

* master variables with geonear's internal names and the names of
* cgeonear's scalars; a base varlist given by a wildcard; abbreviated options
use `b', clear
foreach v in idb latb lonb d cd1 idc1 nobs hold_id swap merge_id __cgeonear_nbase ///
    __cgeonear_R __cgeonear_within __cgeonear_inorder {
    gen byte `v' = 1
}
save `tmp2', replace
_cgx_wide, master(`tmp2') using(`n') vars(bid blat blon) n(nid nlat nlon) ///
    opts(near(2)) name("extra wide: master variables named like internals")
use `b', clear
drop note
save `tmp2', replace
_cgx_wide, master(`tmp2') using(`n') vars(b*) n(nid nlat nlon) ///
    opts(nea(2) ig mi) name("extra wide: wildcard varlist, abbreviated options")
use `tmp2', clear
rename bid bid0
save `tmp2', replace
_cgx_long, master(`tmp2') using(`n') vars(bid0 blat blon) n(nid nlat nlon) ///
    opts(wit(12) li(2) ra(6000) mi) name("extra long: abbreviated options")

* within() at exactly a neighbor's distance, in km and in miles
use `tmp2', clear
geonear bid0 blat blon using `n', n(nid nlat nlon) long near(3)
local wkm = trim(strofreal(km_to_nid[2], "%21.17g"))
local wmi = trim(strofreal(km_to_nid[3] / 1.609344, "%21.17g"))
_cgx_long, master(`tmp2') using(`n') vars(bid0 blat blon) n(nid nlat nlon) ///
    opts(near(0) within(`wkm')) name("extra long: within() at a neighbor's distance")
_cgx_long, master(`tmp2') using(`n') vars(bid0 blat blon) n(nid nlat nlon) ///
    opts(near(0) within(`wmi') miles) name("extra long: within() miles at a neighbor's distance")

* a using file named without .dta
use `n', clear
local plain "`c(tmpdir)'/cgeonear_extra_nbor"
save "`plain'.dta", replace
_cgx_wide, master(`tmp2') using(`plain') vars(bid0 blat blon) n(nid nlat nlon) ///
    name("extra wide: using file without .dta")
erase "`plain'.dta"

* ---------------------------------------------------------------------------
* Errors: geonear's return codes, data unchanged
* ---------------------------------------------------------------------------
local errs `""bid blat blon using `pn', n(nid nlat nlon) genstub(bid)""'
local errs `"`errs' "bid blat blon if bid > 1 using `pn', n(nid nlat nlon)""'
local errs `"`errs' "bid blat blon blat using `pn', n(nid nlat nlon)""'
local errs `"`errs' "bid blat blon using `pn', n(nid nlat)""'
local errs `"`errs' "bid blat blon using `pn', n(nid nlat nlon) near(1.5)""'
local errs `"`errs' "bid blat blon using `pn', n(nid nlat nlon) long limit(0)""'
local errs `"`errs' "bid blat blon using `pn', n(nid nlat nlon) long limit(2.5)""'
local errs `"`errs' "bid blat blon using `pn', n(nid nlat nlon) long within(0)""'
local errs `"`errs' "bid blat blon using `pn', n(nid nlat nlon) ops(0)""'
local errs `"`errs' "bid blat blon using `pn', n(nid nlat nlon) report(-1)""'
local errs `"`errs' "bid blat blon using `pn', n(nid nlat nlon) radius(0)""'
local errs `"`errs' "bid blat blon using `pn', n(nid nlat nlon) radius(.)""'
local errs `"`errs' "bid blat blon using `pn', n(nid nlat nlon) a(.) f(298)""'
local errs `"`errs' "bid blat blon using `pn', n(nid nlat nlon) near(11)""'
local errs `"`errs' "bid blat blon using `pn', n(nid nlat nlon) near(10) ignoreself""'
local errs `"`errs' "bid blat blon using `pn', n(nid nlat nlon) genstub(abcdefghijklmnopqrstuvwxyz1234)""'
local i 0
foreach e of local errs {
    local ++i
    _cgx_error, master(`pb') cmd(`e') name("extra error `i': `e'")
}
use `pb', clear
rename bid km_to_nid
save `tmp', replace
_cgx_error, master(`tmp') cmd(km_to_nid blat blon using `pn', n(nid nlat nlon) long) ///
    name("extra error: long distance variable named like baseid")
use `pn', clear
rename nid abcdefghijklmnopqrstuvwxyz12
save `tmp', replace
foreach u in "" "miles" {
    _cgx_error, master(`pb') cmd(bid blat blon using `tmp', n(abcdefghijklmnopqrstuvwxyz12 nlat nlon) long `u') ///
        name("extra error: long distance name too long `u'")
}
use `pn', clear
drop in 1/l
save `tmp', replace
_cgx_error, master(`pb') cmd(bid blat blon using `tmp', n(nid nlat nlon)) ///
    name("extra error: empty neighbor file")
foreach change in "replace blat = 90 + 1e-12 in 2" "replace blon = -180 - 1e-12 in 3" ///
    "replace blat = .a" "replace bid = .z" {
    use `pb', clear
    `change'
    save `tmp', replace
    _cgx_error, master(`tmp') cmd(bid blat blon using `pn', n(nid nlat nlon)) ///
        name("extra error, base: `change'")
}
use `pb', clear
expand 2 in 2
replace blat = blat + 1e-12 in l
save `tmp', replace
_cgx_error, master(`tmp') cmd(bid blat blon using `pn', n(nid nlat nlon)) ///
    name("extra error: base coordinates differ by 1e-12 within an id")
use `pn', clear
replace nlat = -90 - 1e-12 in 4
save `tmp', replace
_cgx_error, master(`pb') cmd(bid blat blon using `tmp', n(nid nlat nlon)) ///
    name("extra error: neighbor latitude just below -90")
use `pn', clear
expand 2 in 9
replace nlon = nlon + 1e-12 in l
save `tmp', replace
_cgx_error, master(`pb') cmd(bid blat blon using `tmp', n(nid nlat nlon)) ///
    name("extra error: neighbor coordinates differ by 1e-12 within an id")
* float coordinates exactly at the limits are accepted
use `pb', clear
recast float blat blon
replace blat = -90 in 1
replace blon = 180 in 2
save `tmp', replace
_cgx_wide, master(`tmp') using(`pn') vars(bid blat blon) n(nid nlat nlon) ///
    name("extra wide: float coordinates at -90 and 180")

* ---------------------------------------------------------------------------
* Documented: a Vincenty distance that does not converge ranks last
* ---------------------------------------------------------------------------
clear
input long nid double(nlat nlon)
1 0 179.7
2 0 179.8
3 0.5 -179.6
4 10 10
5 0 179.5
end
save `tmp', replace
clear
input long bid double(blat blon)
1 0 0
2 0.1 0.2
end
save `tmp2', replace
cgeonear bid blat blon using `tmp', n(nid nlat nlon) ellipsoid near(5)
capture assert nid1 == 4 & !missing(km_to_nid1) & nid2 == 1 & nid3 == 2 & nid4 == 3 & nid5 == 5
local ok = !_rc
capture assert missing(km_to_nid2, km_to_nid3, km_to_nid4, km_to_nid5)
if `ok' & !_rc test_pass "extra documented: unconverged distances rank last (wide)"
else test_fail "extra documented: unconverged distances rank last (wide)" "order or distances wrong"
use `tmp2', clear
rename bid bid0
cgeonear bid0 blat blon using `tmp', n(nid nlat nlon) ellipsoid near(3) long
capture assert nid == cond(mod(_n, 3) == 1, 4, cond(mod(_n, 3) == 2, 1, 2)) & _N == 6
local ok = !_rc
capture assert missing(km_to_nid) == (mod(_n, 3) != 1)
if `ok' & !_rc test_pass "extra documented: unconverged distances rank last (long)"
else test_fail "extra documented: unconverged distances rank last (long)" "order or distances wrong"

* ---------------------------------------------------------------------------
* Distance form
* ---------------------------------------------------------------------------
clear
set seed 1066
set obs 1000000
gen double lat1 = asin(2 * runiform() - 1) * 180 / _pi
gen double lon1 = 360 * runiform() - 180
gen double lat2 = asin(2 * runiform() - 1) * 180 / _pi
gen double lon2 = 360 * runiform() - 180
_cgx_vars lat1 lon1 lat2 lon2, name("extra dist: 1M random pairs, ellipsoid")
_cgx_vars lat1 lon1 lat2 lon2, opts(sphere miles) name("extra dist: 1M random pairs, sphere miles")
cgeonear lat1 lon1 lat2 lon2, gen(__t1) threads(1)
cgeonear lat1 lon1 lat2 lon2, gen(__t8) threads(8)
capture assert __t1 == __t8
if _rc test_fail "extra dist: threads(1) and threads(8)" "distances differ"
else test_pass "extra dist: threads(1) and threads(8)"
drop __t1 __t8

* near the poles and the date line
clear
set seed 1067
set obs 20000
gen double lat1 = 89.9 + .1 * runiform()
replace lat1 = -lat1 if mod(_n, 2)
gen double lon1 = 179.9 + .1 * runiform()
replace lon1 = -lon1 if mod(_n, 3) == 0
gen double lat2 = 89.9 + .1 * runiform()
replace lat2 = -lat2 if mod(_n, 5) == 0
gen double lon2 = 180 - .2 * runiform()
replace lon2 = -lon2 if mod(_n, 7) == 0
replace lat1 = 90 in 1/20
replace lon2 = -180 in 21/40
replace lon1 = 180 in 30/60
_cgx_vars lat1 lon1 lat2 lon2, name("extra dist: near the poles and the date line")
_cgx_vars lat1 lon1 lat2 lon2, opts(sphere) name("extra dist: poles and date line, sphere")
_cgx_vars lat1 lon1 lat1 lon1, name("extra dist: a point with itself")
* data, sort order and other variables unchanged
sort lat2
datasignature
local sig0 `r(datasignature)'
cgeonear lat1 lon1 lat2 lon2, gen(__d)
local sorted : sortedby
drop __d
datasignature
if "`r(datasignature)'" == "`sig0'" & "`sorted'" == "lat2" test_pass "extra dist: data and sort order unchanged"
else test_fail "extra dist: data and sort order unchanged" "sortedby `sorted'"

* storage types, abbreviations, extended missing values
clear
set seed 1068
set obs 3000
gen byte b1 = mod(_n, 91)
gen int i1 = mod(_n * 7, 361) - 180
gen long l1 = -mod(_n * 3, 91)
gen float f1 = 179.99 - mod(_n, 360)
replace b1 = .a in 1/5
replace f1 = .z in 6/9
_cgx_vars b1 i1 l1 f1, name("extra dist: byte, int, long and float variables")
_cgx_vars b i l f, opts(sphere) name("extra dist: abbreviated variable names")
gen double allm = .z
replace l1 = 95 in 3000
_cgx_vars allm i1 l1 f1, name("extra dist: an all-missing variable skips later range checks")
_cgx_vars b1 i1 l1 f1, ifin(in 1/2999) name("extra dist: out-of-range row outside in")
_cgx_vars b1 i1 l1 f1, ifin(if l1 < 90) name("extra dist: out-of-range row outside if")
_cgx_vars b1 i1 l1 f1, name("extra dist: out-of-range row in the sample")
replace l1 = -1 in 3000
* an if naming r(): each command sees the r() of the same summarize
capture drop __c __g
summarize i1
cgeonear b1 i1 l1 f1 if i1 > r(mean), gen(__c)
summarize i1
geodist b1 i1 l1 f1 if i1 > r(mean), gen(__g)
quietly count if !missing(__c)
local nc = r(N)
capture assert reldif(__g, __c) < 1e-14 | __g == __c
if !_rc & `nc' > 0 & `nc' < _N test_pass "extra dist: if naming r()"
else test_fail "extra dist: if naming r()" "distances differ (`nc' nonmissing)"

* errors: order of the checks, generate() left as it was
capture drop __c __g
replace i1 = 200 in 7
gen str2 s = "a"
_cgx_vars b1 i1 s f1, name("extra dist error: string after an out-of-range variable")
_cgx_vars s i1 l1 f1, name("extra dist error: string first")
replace i1 = 0 in 7
capture cgeonear allm i1 l1 f1, gen(b1)
local rc1 = _rc
capture cgeonear allm i1 l1 f1
if `rc1' == 110 & _rc == 198 test_pass "extra dist error: all missing, generate() exists or absent"
else test_fail "extra dist error: all missing, generate() exists or absent" "r(`rc1') r(`=_rc')"
foreach o in "maxiter(0)" "maxiter(-3)" "radius(-5)" "radius(0)" "radius(abc)" "radius(.)" ///
    "ellipsoid(6378137,0)" "ellipsoid(0,298)" "ellipsoid(-6378137,298)" ///
    "ellipsoid(6378137,-298)" "ellipsoid(6378137 298.257223563)" "ellipsoid(6378137,298,3)" ///
    "ellipsoid(6378137)" "n(x)" "gen(double z)" "e(6378137,298.257223563) mi" "ra(6371) mi" {
    _cgx_vars b1 i1 l1 f1, opts(`o') name("extra dist option: `o'")
}

* numbers: displayed distance and r()
local three maxiter(25) sphere miles
foreach p in "90 0 -90 0" "90 0 90 100" "0 0 0 180" "0 0 0 179.9" "10 179.9 10 -179.9" ///
    "-90 0 90 180" "0 -180 0 180" "45 0 -45 180" "0 0 .5 179.7" "1e-300 0 0 0" ///
    "-0 0 0 0" "+10 20 10 20" ".a 0 0 0" "1e1 2e1 -1e1 3e1" {
    _cgx_scalar `p', optsets(`three') name("extra scalar: `p'")
}
foreach o in "maxiter(0)" "maxiter(-3)" "radius(-5)" "radius(0)" "radius(abc)" "radius(.)" ///
    "ellipsoid(6378137,0)" "ellipsoid(0,298)" "ellipsoid(6378137,1)" "ellipsoid(6378137)" "n(x)" {
    _cgx_scalar 10 20 -10 30, optsets(`o') name("extra scalar option: `o'")
}
}
print_summary "cgeonear_extra"
    global CTOOLS_TEST_COMPLETE "checks"
