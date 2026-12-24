/* cgeonear long keeps what geonear keeps of the master's value labels, data
   label, notes and characteristics. */
do "tests/stata/lib/validate_setup.do"
tempfile usingdata
* Long geonear metadata: native deliberately drops unrelated value labels.
clear
set obs 2
gen uid=_n
gen double lat=0
gen double lon=_n
label define neighbor_label 1 "near one" 2 "near two"
label values uid neighbor_label
quietly save `usingdata', replace
rename uid mid
label define base_label 1 "base one" 2 "base two"
label values mid base_label
gen byte payload=1
label define other_label 1 "unretained payload"
label values payload other_label
label define orphan_label 1 "unattached"
label data "geo master label"
char _dta[source] "geo master source"
notes: geo master note
preserve
quietly geonear mid lat lon using `usingdata', neighbors(uid lat lon) long nearcount(1)
quietly label dir
local expected_labels `r(names)'
local expected_data : data label
local expected_note : char _dta[note1]
local expected_char : char _dta[source]
restore
quietly cgeonear mid lat lon using `usingdata', neighbors(uid lat lon) long nearcount(1)
quietly label dir
capture noisily {
    assert "`r(names)'"=="`expected_labels'"
    assert `"`: data label'"'==`"`expected_data'"'
    assert `"`: char _dta[note1]'"'==`"`expected_note'"'
    assert `"`: char _dta[source]'"'==`"`expected_char'"'
}
if _rc test_fail "long keeps geonear's labels, data label, notes and characteristics" "r(`=_rc')"
else test_pass "long keeps geonear's labels, data label, notes and characteristics"
* Long form in miles: km distances one ulp apart can round to one miles
* value; geonear then orders them by identifier, as the sort marker says
capture noisily {
    clear
    set seed 1001
    set obs 4000
    generate double d = 0.01 + round(runiform()*0.5, 1e-6) if mod(_n,2)
    replace d = d[_n-1] * (1 + c(epsdouble)) if !mod(_n,2)
    * the farther point of each pair takes the lower identifier
    generate long nid = cond(mod(_n,2), _n + 1, _n - 1)
    generate double nlat = d
    generate double nlon = 0
    drop d
    tempfile ulp_nb
    save `ulp_nb'
    clear
    set obs 1
    generate long id = 1
    generate double lat = 0
    generate double lon = 0
    cgeonear id lat lon using `ulp_nb', n(nid nlat nlon) long nearcount(4000) miles
    assert "`: sortedby'" == "id mi_to_nid nid"
    generate long o = _n
    sort id mi_to_nid nid
    assert o == _n
}
if _rc test_fail "PNL-01 long miles ties follow the sort marker" "r(`=_rc')"
else test_pass "PNL-01 long miles ties follow the sort marker"
* a $ in the data label is not expanded
global CGEO_LITERAL EXPANDED
capture noisily {
    clear
    set obs 1
    generate long id = 1
    generate double lat = 0
    generate double lon = 0
    mata: stata("label data " + char(34) + "cost " + char(92) + char(36) + "CGEO_LITERAL" + char(34))
    cgeonear id lat lon using `ulp_nb', n(nid nlat nlon) long nearcount(1)
    local after : data label
    mata: assert(st_local("after") == "cost " + char(36) + "CGEO_LITERAL")
}
if _rc test_fail "long keeps a $ in the data label" "r(`=_rc')"
else test_pass "long keeps a $ in the data label"
global CGEO_LITERAL
print_summary "cgeonear long metadata"
global CTOOLS_TEST_COMPLETE "checks"
