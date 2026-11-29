    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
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
    assert `"`: variable label x'"'==`"`vlabel'"'
    assert `"`: value label x'"'==`"`value'"'
    assert `"`: char id[source]'"'==`"`keychar'"'
    assert `"`: char x[source]'"'==`"`sharedchar'"'
    assert `"`: char id[note1]'"'==`"`keynote'"'
    assert `"`: char x[note1]'"'==`"`sharednote'"'
    clear
    set obs 2
    gen byte id=_n
    gen double t=_n
    char id[source] "range using key"
    notes id: range using note
    quietly save `usingdata', replace
    clear
    set obs 2
    gen byte id=_n
    gen double t=_n
    quietly crangejoin t 0 0 using `usingdata', by(id)
    assert `"`: char id[source]'"'=="range using key"
    assert strpos(`"`: char id[note1]'"',"range using note")>0
    clear
    set obs 2
    forvalues j=1/33 {
        gen k`j'=_n
    }
    quietly save `usingdata', replace
    quietly cmerge 1:1 k1-k33 using `usingdata'
    assert _merge==3
    * Native fallback must not create an unused _merge value label.
    clear
    set obs 0
    gen byte id=.
    quietly save `usingdata', replace
    clear
    set obs 2
    gen byte id=3-_n
    quietly cmerge 1:1 id using `usingdata', nogenerate
    assert r(N_1)==2 & r(N_2)==0 & r(N_3)==0
    mata: assert(!st_vlexists("_merge"))
    clear
    set obs 0
    gen byte id=.
    preserve
    capture merge 1:1 id using `usingdata', sorted nogenerate
    local expectedrc=_rc
    restore
    capture cmerge 1:1 id using `usingdata', sorted nogenerate
    assert _rc==`expectedrc' 
    * Empty using assert() leaves the same sorted master as native merge.
    set obs 2
    replace id=3-_n
    capture cmerge 1:1 id using `usingdata', assert(match)
    assert _rc==9
    assert id==_n
    clear
    set obs 2
    gen str1 id=char(64+_n)
    capture cmerge 1:1 id using `usingdata'
    assert _rc==106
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
    assert "`: variable label x'"=="using variable label"
    assert "`: value label x'"=="xl"
    local dlabel : data label
    mata: assert(st_local("dlabel")=="master "+char(36)+"USD")
    global CTOOLS_TEST_COMPLETE "asserts"
