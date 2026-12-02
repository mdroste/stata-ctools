* Exact winsor2 cutoff expansion, output storage, selection, and phase cleanup.
version 16
clear all
set more off
adopath ++ build
local candidate : environment CTOOLS_TEST_PLUGIN_DIR
if `"`candidate'"' != "" adopath ++ `"`candidate'"'
local cases=0
foreach storage in float double {
    foreach sign in -1 1 {
        foreach scale in 1 1e-20 1e20 {
            clear
            set obs 204
            gen `storage' x=0
            replace x=-3 in 1
            replace x=-2.3206636905670166 in 2
            replace x=-2.3202905654907227 in 3
            replace x=`sign'*`scale'*x
            replace x=. in 201
            replace x=.a in 202
            replace x=.z in 203
            replace x=.b in 204
            gen double y=1.2345678901234567*x
            gen long id=_n
            foreach sample in "" "if id<=200 in 1/203" {
                foreach trim in "" "trim" {
                    foreach cuts in "1 99" "0 99" "1 100" {
                        quietly winsor2 x y `sample', cuts(`cuts') `trim' suffix(_expected)
                        foreach threads in 1 8 {
                            quietly cwinsor x y `sample', cuts(`cuts') `trim' suffix(_actual) threads(`threads')
                            assert x_actual==x_expected & y_actual==y_expected
                            assert "`: type x_actual'"=="`: type x_expected'"
                            drop x_actual y_actual
                            local ++cases
                        }
                        drop x_expected y_expected
                        preserve
                        quietly winsor2 x y `sample', cuts(`cuts') `trim' replace
                        rename x x_expected
                        rename y y_expected
                        tempfile expected
                        quietly save `expected', replace
                        restore
                        preserve
                        quietly cwinsor x y `sample', cuts(`cuts') `trim' replace
                        quietly merge 1:1 id using `expected', nogen
                        assert x==x_expected & y==y_expected
                        restore
                        local ++cases
                    }
                }
            }
        }
    }
}
* A single by-group must use grouped semantics, without numeric macro rounding.
clear
set obs 200
gen float x=0
replace x=-3 in 1
replace x=-2.3206636905670166 in 2
replace x=-2.3202905654907227 in 3
gen g=1
winsor2 x, by(g) suffix(_expected)
cwinsor x, by(g) suffix(_actual)
assert x_actual==x_expected
local ++cases
* Integer sources whose cutoff is a midpoint: in place, winsor2's replace
* promotes the storage; with by(), its cutoffs take the source's type.
foreach storage in byte int long float double {
    foreach cuts in "1 99" "10 90" {
        foreach trim in "" "trim" {
            foreach by in "" "by(g)" {
                clear
                set obs 200
                gen `storage' x = cond("`storage'" == "byte", mod(_n, 100), _n)
                if "`storage'" == "long" replace x = 3 * x
                if inlist("`storage'", "float", "double") replace x = x - .3
                gen g = _n > 100
                gen long id = _n
                quietly winsor2 x, cuts(`cuts') `trim' `by' suffix(_expected)
                quietly cwinsor x, cuts(`cuts') `trim' `by' suffix(_actual)
                assert x_actual == x_expected
                assert "`: type x_actual'" == "`: type x_expected'"
                drop x_actual x_expected
                local ++cases
                preserve
                quietly winsor2 x, cuts(`cuts') `trim' `by' replace
                local expected_type : type x
                rename x x_expected
                tempfile expected
                quietly save `expected', replace
                restore
                quietly cwinsor x, cuts(`cuts') `trim' `by' replace
                assert "`: type x'" == "`expected_type'"
                quietly merge 1:1 id using `expected', nogen
                assert x == x_expected
                local ++cases
            }
        }
    }
}
clear
set obs 200
gen byte x = mod(_n, 100)
gen byte h = mod(_n, 2)
gen long id = _n
preserve
quietly winsor2 x if h, replace
local expected_type : type x
rename x x_expected
tempfile expected
quietly save `expected', replace
restore
quietly cwinsor x if h, replace
assert "`: type x'" == "`expected_type'"
quietly merge 1:1 id using `expected', nogen
assert x == x_expected
local ++cases
* A failure after the promotion restores the original storage and values.
clear
set obs 200
gen int x = _n
tempfile original
quietly save `original'
global CTOOLS_cwinsor_fault "post"
capture cwinsor x, replace
local rc = _rc
global CTOOLS_cwinsor_fault
assert `rc' == 1
assert "`: type x'" == "int"
cf _all using `original', all
local ++cases
* Egen's grouped percentile uses an exact boundary test, unlike _pctile.
* A single by group must still use the grouped rule. The same boundary
* exercises clipping and the strict inequality used for trimming.
foreach groups in 1 2 {
    foreach storage in float double {
        foreach trim in "" "trim" {
            clear
            set obs `=3000*`groups''
            gen byte g = ceil(_n/3000)
            gen `storage' x = cond(mod(_n-1,3000)<999,0,1000)
            winsor2 x, by(g) cuts(33.3 99) suffix(_ref) `trim'
            cwinsor x, by(g) cuts(33.3 99) suffix(_ct) `trim'
            assert x_ref == x_ct
            drop x_ref x_ct
            winsor2 x, cuts(33.3 99) suffix(_ref) `trim'
            cwinsor x, cuts(33.3 99) suffix(_ct) `trim'
            assert x_ref == x_ct
            local ++cases
        }
    }
}
noi di "WINSOR_ROUNDING_CASES=`cases'"
noi di "WINSOR_ROUNDING_COMPLETE"
    global CTOOLS_TEST_COMPLETE "asserts"
