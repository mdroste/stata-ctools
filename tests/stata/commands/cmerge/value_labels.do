do "tests/stata/lib/validate_setup.do"
* The using data's value labels reach the merged data intact: text with $ and
* a newline, an empty text, and the definitions of labels attached to
* variables that keepusing() leaves out; each result is also merge's
tempfile usingdata
set obs 2
gen id=_n
gen byte q=1
mata: st_vlmodify("qlabel",1,"income in "+char(36)+"USD"+char(10)+"line two")
label define qlabel 0 "", add
label values q qlabel
quietly save `usingdata'
clear
set obs 2
gen id=_n
capture noisily {
    merge_vs_cmerge 1:1 id using `usingdata', nogenerate
    mata: assert(st_vlmap("qlabel",1)=="income in "+char(36)+"USD"+char(10)+"line two")
    mata: st_vlload("qlabel",v=.,t=""); assert(rows(v)==2 & v[1]==0 & t[1]=="")
}
if _rc test_fail "using value-label texts with $, a newline and an empty text" "r(`=_rc')"
else test_pass "using value-label texts with $, a newline and an empty text"

clear
set obs 1
gen id=1
gen x=2
gen z=3
label define omitted 3 "omitted-variable label"
label values z omitted
tempfile omitted_using
save `omitted_using'
foreach noframes in 0 1 {
    clear
    set obs 1
    gen id=1
    global CTOOLS_cmerge_noframes `noframes'
    capture noisily merge_vs_cmerge 1:1 id using `omitted_using', keepusing(x)
    local rc = _rc
    global CTOOLS_cmerge_noframes
    if !`rc' capture assert "`: label omitted 3'"=="omitted-variable label"
    if `rc' | _rc test_fail "ASTRA-05 keepusing label definitions noframes=`noframes'" "r(`rc')"
    else test_pass "ASTRA-05 keepusing label definitions noframes=`noframes'"
}
* nolabel leaves out the definitions; update still attaches the using
* variable's value-label name, as in merge
clear
set obs 2
gen byte id = _n
gen byte x = _n
tempfile names_m names_u
save `names_m'
label define names_only 1 "one"
label values x names_only
save `names_u'
label drop _all
foreach opts in "nolabel" "update nolabel" "update replace nolabel" {
    foreach noframes in 0 1 {
        foreach cmd in merge cmerge {
            use `names_m', clear
            if "`cmd'" == "cmerge" global CTOOLS_cmerge_noframes `noframes'
            capture noisily `cmd' 1:1 id using `names_u', `opts' nogenerate
            local rc = _rc
            global CTOOLS_cmerge_noframes
            quietly label dir
            local seen_`cmd' "`rc' [`: value label x'] [`r(names)']"
        }
        if "`seen_merge'" == "`seen_cmerge'" test_pass "value-label name, `opts', noframes=`noframes'"
        else test_fail "value-label name, `opts', noframes=`noframes'" "`seen_cmerge' instead of `seen_merge'"
    }
}
print_summary "cmerge value labels"
global CTOOLS_TEST_COMPLETE "checks"
