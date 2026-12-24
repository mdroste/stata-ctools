* keepusing() with an expanded using varlist, a 1:1 _n merge into data with no
* observations, and assert() checked before keep() drops observations; each
* result is also merge's (rows, variables and their metadata)
do "tests/stata/lib/validate_setup.do"
version 16
clear
set obs 3
gen id=_n
gen a1=10*_n
gen a2=20*_n
gen extra=99
tempfile usingfile
save `usingfile'
foreach keepvars in "a*" "a1-a2" {
    capture noisily {
        clear
        set obs 3
        gen id=_n
        merge_vs_cmerge 1:1 id using `usingfile', keepusing(`keepvars')
        assert a1==10*id & a2==20*id
        capture confirm variable extra
        assert _rc==111
    }
    if _rc test_fail "keepusing(`keepvars') takes exactly the using variables it names" "r(`=_rc')"
    else test_pass "keepusing(`keepvars') takes exactly the using variables it names"
}
capture noisily {
    clear
    gen master=.
    merge_vs_cmerge 1:1 _n using `usingfile', keepusing(a1)
    assert _N==3
    capture confirm variable extra
    assert _rc==111
    capture confirm variable id
    assert _rc==111
}
if _rc test_fail "1:1 _n merge into data with no observations keeps only keepusing()" "r(`=_rc')"
else test_pass "1:1 _n merge into data with no observations keeps only keepusing()"
capture noisily {
    clear
    set obs 0
    gen id=.
    merge_vs_cmerge 1:1 id using `usingfile', assert(match) keep(match)
    assert `cm_rc'==9
    assert _N==3 & _merge==2
}
if _rc test_fail "assert(match) fails before keep(match) drops observations" "r(`=_rc')"
else test_pass "assert(match) fails before keep(match) drops observations"
* keepusing() may name the keys, alone or through _all, wildcards, ranges and
* abbreviations, with any number of keys
clear
set seed 71402
set obs 24
gen str4 firm = "f" + string(ceil(_n/4))
gen byte half = mod(_n, 2)
bysort firm half: gen int q = _n
gen double alpha = _n*1.5
gen beta = -_n
label variable alpha "A"
tempfile keys3
save `keys3'
keep if half
drop half
tempfile keys2
save `keys2'
rename (firm q) (firmid qtr)
keep firmid qtr
tempfile longer novars
save `longer'
clear
save `novars', emptyok
foreach noframes in "" 1 {
    global CTOOLS_cmerge_noframes `noframes'
    foreach nkeys in 2 3 {
        local keys firm q
        if `nkeys' == 3 local keys firm half q
        foreach keepvars in "_all" "*" "`keys' alpha" "`keys'" "firm-beta" "f* al be alpha" "_all alpha _all" {
            foreach type in 1:1 m:1 1:m m:m {
                capture noisily {
                    use `keys`nkeys'', clear
                    drop alpha beta
                    gen w = _n
                    replace q = 9 in 3
                    merge_vs_cmerge `type' `keys' using `keys`nkeys'', keepusing(`keepvars')
                    assert `cm_rc' == 0
                }
                local name "`type' on `nkeys' keys, keepusing(`keepvars')`=cond("`noframes'" == "", "", ", no frames")'"
                if _rc test_fail "`name'" "r(`=_rc')"
                else test_pass "`name'"
            }
        }
    }
    * names the using data do not have leave the master as it was
    foreach keepvars in "firm q nosuch" "nosuch*" {
        capture noisily {
            use `keys2', clear
            merge_vs_cmerge 1:1 firm q using `keys2', keepusing(`keepvars')
            assert `cm_rc' == 111
        }
        if _rc test_fail "keepusing(`keepvars') stops as merge does" "r(`=_rc')"
        else test_pass "keepusing(`keepvars') stops as merge does"
    }
    * keys the using data lack: not taken as abbreviations of firmid and qtr,
    * nor looked for in a file without variables
    foreach file in longer novars {
        foreach keepvars in "_all" "alpha" {
            capture noisily {
                use `keys2', clear
                merge_vs_cmerge 1:1 firm q using ``file'', keepusing(`keepvars')
                assert `cm_rc' == 111
            }
            local name "keys missing from the using data (`file'), keepusing(`keepvars')`=cond("`noframes'" == "", "", ", no frames")'"
            if _rc test_fail "`name'" "r(`=_rc')"
            else test_pass "`name'"
        }
    }
}
global CTOOLS_cmerge_noframes
print_summary "cmerge expanded using lists"
global CTOOLS_TEST_COMPLETE "checks"
