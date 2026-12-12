/* cwinsor under if/in selections: grouped results equal winsor2's with its
   storage, format and label; ungrouped cutoffs equal the order statistics;
   an empty selection is refused. */
do "tests/stata/lib/validate_setup.do"
local caller_version = c(version)
version 16
set seed 72391
set obs 20000
gen long id = _n
gen str8 g = "g" + string(mod(id,13))
gen double x = floor(id/13)
gen double y = 3*x + mod(id,13)
replace y = . if mod(id,5)==0
replace x = .a if mod(id,11)==0
replace g = "" if mod(id,31)==0
gen str80 text = cond(mod(id,7)==0,"", cond(mod(id,3)==0,"alpha", ///
    cond(mod(id,3)==1,"  alpha|beta  ","alpha||東京|tail")))
forvalues j=1/8 {
    gen double v`j' = rnormal()
    gen str24 s`j' = "unused payload" + string(mod(id,100))
}

* Grouped winsor output precision, metadata and missing values match winsor2.
* No-group comparisons use the explicit order-statistic formula, since native
* winsor2 rounds its percentile through a macro (a pre-existing difference).
gen byte vb=mod(id,103)
gen int vi=mod(id*37,20000)
replace vb=.z in 7
replace vi=.a in 9
foreach storage in float double {
    set type `storage'
    foreach selection in "" "if mod(id,3)==0" "in 13/17000" "if id>50 in 13/17000" {
        replace v1=.a in 3
        replace v2=.z in 4
        label variable v1 "first source"
        format v1 %15.4f
        cwinsor v1 v2 vb vi `selection', by(g) suffix(_actual)
        winsor2 v1 v2 vb vi `selection', by(g) suffix(_expected)
        capture noisily {
            foreach v in v1 v2 vb vi {
                assert `v'_actual==`v'_expected
                assert "`: type `v'_actual'"=="`: type `v'_expected'"
                assert "`: format `v'_actual'"=="`: format `v'_expected'"
                assert `"`: variable label `v'_actual'"'==`"`: variable label `v'_expected'"'
            }
        }
        if _rc test_fail "grouped selection matches winsor2: `storage' [`selection']" "r(`=_rc')"
        else test_pass "grouped selection matches winsor2: `storage' [`selection']"
        drop v1_actual v2_actual vb_actual vi_actual v1_expected v2_expected vb_expected vi_expected
    }
}
set type float
gen float vf=v2
foreach selection in "" "if mod(id,3)==0" "in 13/17000" {
    gen byte selected=0
    replace selected=1 `selection'
    foreach source in v1 vf {
        _pctile `source' if selected, p(5 95)
        * winsor2 expands numeric locals, rounding the ungrouped cutoffs.
        local lower=r(r1)
        local upper=r(r2)
        local storage : type `source'
        gen `storage' expected=min(max(`source',`lower'),`upper') ///
            if selected & !missing(`source')
        cwinsor `source' `selection', cuts(5 95) suffix(_direct)
        capture assert `source'_direct==expected
        if _rc test_fail "ungrouped cutoffs are the order statistics: `source' [`selection']" "r(`=_rc')"
        else test_pass "ungrouped cutoffs are the order statistics: `source' [`selection']"
        drop `source'_direct expected
    }
    drop selected
}

* if conditions that use r() select the same observations in every mode; an
* empty selection is refused.
version `caller_version'
clear
set obs 20
gen double x = _n
sort x
foreach mode in "" snapshot fast {
    foreach op in < > <= == {
        summarize x, meanonly
        gen byte expected = x `op' r(mean)
        summarize x, meanonly
        capture noisily cwinsor x if x `op' r(mean), gen(got) `mode'
        local rc = _rc
        quietly count if expected
        if r(N) == 0 {
            if `rc' == 2000 test_pass "ASTRA-17 empty selection `op' `mode'"
            else test_fail "ASTRA-17 empty selection `op' `mode'" "wrong status"
        }
        else {
            capture assert !missing(got) == expected
            if !`rc' & !_rc test_pass "ASTRA-17 winsor selection `op' `mode'"
            else test_fail "ASTRA-17 winsor selection `op' `mode'" "wrong sample"
        }
        capture drop got
        drop expected
    }
}
print_summary "cwinsor selections"
global CTOOLS_TEST_COMPLETE "checks"
