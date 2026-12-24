/* cmerge keeps merge's metadata (update: labels, notes, characteristics and
   the master's data label), merges on 33 keys, and on its native fallback
   paths (empty using data, sorted, assert(), mismatched key types) gives
   merge's results and errors without an unused _merge label. */
do "tests/stata/lib/validate_setup.do"
tempfile usingdata master expected
set obs 3
gen byte id=_n
gen byte x=_n
char id[source] "using key characteristic"
char x[source] "using shared characteristic"
notes id: using key note
notes x: using shared note
label variable x "using variable label"
label define xl 1 "one" 2 "two" 3 "three"
label values x xl
quietly save `usingdata'
clear
set obs 3
gen byte id=_n
gen byte x=.
label variable x "master label"
quietly save `master'
quietly merge 1:1 id using `usingdata', update nogenerate
local vlabel : variable label x
local value : value label x
local keychar : char id[source]
local sharedchar : char x[source]
local keynote : char id[note1]
local sharednote : char x[note1]
quietly use `master', clear
quietly cmerge 1:1 id using `usingdata', update nogenerate
capture noisily {
    assert `"`: variable label x'"'==`"`vlabel'"'
    assert `"`: value label x'"'==`"`value'"'
    assert `"`: char id[source]'"'==`"`keychar'"'
    assert `"`: char x[source]'"'==`"`sharedchar'"'
    assert `"`: char id[note1]'"'==`"`keynote'"'
    assert `"`: char x[note1]'"'==`"`sharednote'"'
}
if _rc test_fail "update keeps merge's labels, notes and characteristics" "r(`=_rc')"
else test_pass "update keeps merge's labels, notes and characteristics"
clear
set obs 2
forvalues j=1/33 {
    gen k`j'=_n
}
quietly save `usingdata', replace
quietly cmerge 1:1 k1-k33 using `usingdata'
capture assert _merge==3
if _rc test_fail "merge on 33 key variables" "r(`=_rc')"
else test_pass "merge on 33 key variables"
* Native fallback must not create an unused _merge value label.
clear
set obs 0
gen byte id=.
quietly save `usingdata', replace
clear
set obs 2
gen byte id=3-_n
quietly cmerge 1:1 id using `usingdata', nogenerate
capture noisily {
    assert r(N_1)==2 & r(N_2)==0 & r(N_3)==0
    mata: assert(!st_vlexists("_merge"))
}
if _rc test_fail "empty using: counts and no unused _merge label" "r(`=_rc')"
else test_pass "empty using: counts and no unused _merge label"
clear
set obs 0
gen byte id=.
preserve
capture merge 1:1 id using `usingdata', sorted nogenerate
local expectedrc=_rc
restore
capture cmerge 1:1 id using `usingdata', sorted nogenerate
if _rc==`expectedrc' test_pass "empty master and using with sorted: merge's status"
else test_fail "empty master and using with sorted: merge's status" "rc=`=_rc' expected `expectedrc'"
* Empty using assert() leaves the same sorted master as native merge.
set obs 2
replace id=3-_n
capture cmerge 1:1 id using `usingdata', assert(match)
local rc=_rc
capture assert `rc'==9 & id==_n
if _rc test_fail "empty using with assert() fails and leaves the master sorted" "rc=`rc'"
else test_pass "empty using with assert() fails and leaves the master sorted"
clear
set obs 2
gen str1 id=char(64+_n)
capture cmerge 1:1 id using `usingdata'
if _rc==106 test_pass "string key against numeric using key refused"
else test_fail "string key against numeric using key refused" "rc=`=_rc'"
* update fills missing labels, while existing master labels take precedence.
clear
set obs 2
gen byte id=_n
gen byte x=_n
label var x "using variable label"
label define xl 1 "one" 2 "two"
label values x xl
mata: st_local("dlabel","income "+char(36)+"USD")
label data `"`macval(dlabel)'"'
quietly save `usingdata', replace
clear
set obs 2
gen byte id=_n
gen byte x=.
mata: st_local("dlabel","master "+char(36)+"USD")
label data `"`macval(dlabel)'"'
quietly cmerge 1:1 id using `usingdata', update tempdta nogenerate
capture noisily {
    assert "`: variable label x'"=="using variable label"
    assert "`: value label x'"=="xl"
    local dlabel : data label
    mata: assert(st_local("dlabel")=="master "+char(36)+"USD")
}
if _rc test_fail "update fills missing labels and keeps the master's data label" "r(`=_rc')"
else test_pass "update fills missing labels and keeps the master's data label"
* characteristics of a shared variable whose names only begin with "note"
* are copied like any other; the notes themselves are appended once
capture noisily {
    tempfile u4 m4
    clear
    set obs 3
    gen byte id = _n
    gen byte x = _n
    char x[notesrc] "from using"
    char x[notebook] "nb"
    notes x: using shared note
    quietly save `u4'
    clear
    set obs 3
    gen byte id = _n
    gen byte x = .
    quietly save `m4'
    quietly merge 1:1 id using `u4', nogenerate
    local want_src : char x[notesrc]
    local want_nb : char x[notebook]
    local want_n0 : char x[note0]
    local want_n1 : char x[note1]
    quietly use `m4', clear
    quietly cmerge 1:1 id using `u4', nogenerate
    assert `"`want_src'"' == "from using"
    assert `"`: char x[notesrc]'"' == `"`want_src'"'
    assert `"`: char x[notebook]'"' == `"`want_nb'"'
    assert `"`: char x[note0]'"' == `"`want_n0'"'
    assert `"`: char x[note1]'"' == `"`want_n1'"'
}
if _rc test_fail "characteristics named note* other than note slots are copied" "r(`=_rc')"
else test_pass "characteristics named note* other than note slots are copied"
/* Notes deleted in the using data leave gaps in their numbers. merge skips
   them, numbers the others on from the master's and counts what is there. */
capture mata: mata drop _cm_notes()
mata:
string scalar _cm_notes(string scalar v)
{
    string colvector names
    string scalar s
    real scalar i

    names = sort(st_dir("char", v, "note*"), 1)
    s = ""
    for (i = 1; i <= rows(names); i++) s = s + names[i] + "=" + st_global(v + "[" + names[i] + "]") + ";"
    return(s)
}
end
clear
quietly set obs 3
gen byte id = _n
gen byte x = _n
tempfile bare
quietly save `bare'
local wrong
foreach dropped in 1 2 3 1/3 {
    quietly use `bare', clear
    foreach text in one two three {
        notes x: `text'
    }
    quietly notes drop x in `dropped'
    quietly save `usingdata', replace
    foreach own in "" "own" "own one" {
        foreach cmd in merge cmerge {
            quietly use `bare', clear
            foreach text of local own {
                notes x: `text'
            }
            quietly `cmd' 1:1 id using `usingdata', nogenerate noreport
            mata: st_local("`cmd'", _cm_notes("x"))
        }
        if "`merge'" != "`cmerge'" local wrong "`wrong' `dropped' (`own'): `cmerge' not `merge'"
    }
}
if "`wrong'" != "" test_fail "notes deleted in the using data are skipped, as in merge" "`wrong'"
else test_pass "notes deleted in the using data are skipped, as in merge"
* force: a shared variable that is a string in one file and a number in the
* other still takes the using notes and characteristics (and, under update,
* the variable label), as in merge
tempfile force_u force_m
foreach using_type in str3 byte {
    clear
    quietly set obs 3
    gen byte id = _n
    if "`using_type'" == "str3" gen str3 x = "a"
    else gen byte x = _n
    char x[source] "using shared characteristic"
    char x[other] "second"
    notes x: using shared note
    label variable x "using variable label"
    quietly save `force_u', replace
    drop x
    if "`using_type'" == "str3" gen double x = _n
    else gen str5 x = "m"
    quietly save `force_m', replace
    foreach opts in "force" "force update" {
        foreach noframes in 0 1 {
            foreach cmd in merge cmerge {
                use `force_m', clear
                if "`cmd'" == "cmerge" global CTOOLS_cmerge_noframes `noframes'
                capture `cmd' 1:1 id using `force_u', `opts' nogenerate
                local seen_`cmd' = _rc
                global CTOOLS_cmerge_noframes
                local names : char x[]
                local seen_`cmd' `"`seen_`cmd'' `: type x' [`: variable label x']"'
                foreach name of local names {
                    local seen_`cmd' `"`seen_`cmd'' `name'=[`: char x[`name']']"'
                }
            }
            local case "`opts', using `using_type', noframes=`noframes'"
            if `"`seen_merge'"' == `"`seen_cmerge'"' & strpos(`"`seen_merge'"', "using shared note") {
                test_pass "metadata of a mismatched variable: `case'"
            }
            else test_fail "metadata of a mismatched variable: `case'" `"`seen_cmerge'"'
        }
    }
}

* Labels of shared variables with quotes that would end a quoted string
forvalues k = 1/2 {
    clear
    quietly set obs 3
    gen byte id = _n
    gen byte x = _n
    if `k' == 1 mata: st_varlabel("x", "The " + char(34) + "firm" + char(34) + char(39) + "s " + char(36) + "size")
    else mata: st_varlabel("x", "open " + char(96) + char(34) + " quote")
    mata: quoted_label = st_varlabel("x")
    quietly save `force_u', replace
    foreach opts in "" "update" "tempdta" {
        foreach noframes in 0 1 {
            use `force_u', clear
            global CTOOLS_cmerge_noframes `noframes'
            capture noisily {
                cmerge 1:1 id using `force_u', `opts' nogenerate
                mata: assert(st_varlabel("x") == quoted_label)
            }
            local rc = _rc
            global CTOOLS_cmerge_noframes
            if `rc' test_fail "label `k' with quotes, options `opts', noframes=`noframes'" "r(`rc')"
            else test_pass "label `k' with quotes, options `opts', noframes=`noframes'"
        }
    }
}
print_summary "cmerge update metadata and fallback"
global CTOOLS_TEST_COMPLETE "checks"
