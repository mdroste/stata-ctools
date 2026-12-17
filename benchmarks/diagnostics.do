* Manual diagnostics; sizes and settings are deliberately unchanged.
if "`__workload'" == "" {
    gettoken __workload 0 : 0
    macro shift
}

if "`__workload'" == "cppml_pathology_debug" {
do tests/stata/lib/validate_setup.do

capture program drop cmp_case
program define cmp_case
    syntax, name(string)

    matrix pV = e(V)
    matrix pB = e(b)

    capture noisily cppmlhdfe `name'
    matrix cV = e(V)
    matrix cB = e(b)

    local pcols = colsof(pB)
    local ccols = colsof(cB)
    local K = min(`pcols', `ccols')

    local min_sf_b = 15
    forvalues j = 1/`K' {
        sigfigs pB[1,`j'] cB[1,`j']
        if r(sigfigs) < `min_sf_b' local min_sf_b = r(sigfigs)
    }

    local min_sf_v = 15
    forvalues i = 1/`K' {
        forvalues j = 1/`K' {
            sigfigs pV[`i',`j'] cV[`i',`j']
            if r(sigfigs) < `min_sf_v' local min_sf_v = r(sigfigs)
        }
    }

    di as txt "case=`name' min_sf_b=" as res %6.3f `min_sf_b' as txt " min_sf_v=" as res %6.3f `min_sf_v'
end

* Case 1: zero-inflated Y
clear
set seed 222
set obs 2000
gen fe1 = mod(_n-1, 20) + 1
gen x = rnormal()
gen mu = exp(-2 + 0.3 * x)
gen y = rpoisson(mu)
quietly ppmlhdfe y x, absorb(fe1) vce(robust)

cmp_case, name("y x, absorb(fe1) vce(robust)")
cmp_case, name("y x, absorb(fe1) vce(robust) irlstolerance(1e-14) tolerance(1e-12)")
cmp_case, name("y x, absorb(fe1) vce(robust) irlstolerance(1e-16) tolerance(1e-14)")

* Case 2: mixed covariate scales
clear
set seed 223
set obs 2000
gen fe1 = mod(_n-1, 50) + 1
gen x_tiny = rnormal() / 1e6
gen x_huge = rnormal() * 1e6
gen mu = exp(1e6 * x_tiny + 1e-6 * x_huge)
gen y = rpoisson(mu)
quietly ppmlhdfe y x_tiny x_huge, absorb(fe1) vce(robust)

cmp_case, name("y x_tiny x_huge, absorb(fe1) vce(robust)")
cmp_case, name("y x_tiny x_huge, absorb(fe1) vce(robust) irlstolerance(1e-14) tolerance(1e-12)")
cmp_case, name("y x_tiny x_huge, absorb(fe1) vce(robust) irlstolerance(1e-16) tolerance(1e-14)")
exit
}

if "`__workload'" == "cppml_pathology_minchange" {
do tests/stata/lib/validate_setup.do

capture program drop cmp_case2
program define cmp_case2
    syntax, cmd(string)
    matrix pV = e(V)
    matrix pB = e(b)
    capture noisily cppmlhdfe `cmd'
    matrix cV = e(V)
    matrix cB = e(b)
    local K = min(colsof(pB), colsof(cB))
    local min_sf_v = 15
    forvalues i=1/`K' {
        forvalues j=1/`K' {
            sigfigs pV[`i',`j'] cV[`i',`j']
            if r(sigfigs) < `min_sf_v' local min_sf_v = r(sigfigs)
        }
    }
    di as txt "cmd=" as txt "`cmd'" as txt " min_sf_v=" as res %6.3f `min_sf_v'
end

* zero-inflated
clear
set seed 222
set obs 2000
gen fe1 = mod(_n-1, 20) + 1
gen x = rnormal()
gen mu = exp(-2 + 0.3 * x)
gen y = rpoisson(mu)
qui ppmlhdfe y x, absorb(fe1) vce(robust)
cmp_case2, cmd("y x, absorb(fe1) vce(robust)")
cmp_case2, cmd("y x, absorb(fe1) vce(robust) tolerance(1e-12)")
cmp_case2, cmd("y x, absorb(fe1) vce(robust) irlstolerance(1e-14)")
cmp_case2, cmd("y x, absorb(fe1) vce(robust) tolerance(1e-12) irlstolerance(1e-14)")

* mixed scale
clear
set seed 223
set obs 2000
gen fe1 = mod(_n-1, 50) + 1
gen x_tiny = rnormal() / 1e6
gen x_huge = rnormal() * 1e6
gen mu = exp(1e6 * x_tiny + 1e-6 * x_huge)
gen y = rpoisson(mu)
qui ppmlhdfe y x_tiny x_huge, absorb(fe1) vce(robust)
cmp_case2, cmd("y x_tiny x_huge, absorb(fe1) vce(robust)")
cmp_case2, cmd("y x_tiny x_huge, absorb(fe1) vce(robust) tolerance(1e-12)")
cmp_case2, cmd("y x_tiny x_huge, absorb(fe1) vce(robust) irlstolerance(1e-14)")
cmp_case2, cmd("y x_tiny x_huge, absorb(fe1) vce(robust) tolerance(1e-12) irlstolerance(1e-14)")
exit
}

if "`__workload'" == "cwinsor_macro_rounding" {
* Regression for the former one-float-ULP cutoff rounding difference.
clear all
set more off
adopath ++ build
local candidate : environment CTOOLS_TEST_PLUGIN_DIR
if `"`candidate'"' != "" adopath ++ `"`candidate'"'
set obs 200
gen float x=0
replace x=-3 in 1
replace x=-2.3206636905670166 in 2
replace x=-2.3202905654907227 in 3
_pctile x, p(1 99)
scalar exact = r(r1)
local through_macro = scalar(exact)
di "exact cutoff: " %24.17g scalar(exact)
di "macro cutoff: " %24.17g `through_macro'
cwinsor x, suffix(_c)
winsor2 x, suffix(_ref)
format x x_c x_ref %24.17g
list in 1/3
assert x_c==x_ref
di "CWINSOR_MACRO_ROUNDING_FIXED"
exit
}

if "`__workload'" == "merge" {
* single variable merge key

* the NOBATCH key is important!
* global ctools_nobatch 1
clear all
set seed 161907
set obs 25000000
gen long i = _n
forval i=1/10 {
	gen x`i' = rnormal()
}
sort x1
tempfile t1
save `t1'

clear all
set obs 25000000
gen long i = _n
forval i=1/10 {
	gen y`i' = rnormal()
}
sort y1
tempfile t2
save `t2'

use `t1', clear
merge 1:1 i using `t2'


use `t1', clear
cmerge 1:1 i using `t2', verbose
exit
}

if "`__workload'" == "nobatch" {
clear all
set seed 190357
set obs 25000000
forval i=1/10 {
	gen x`i' = rnormal()
}

sort x1
csort x2, verbose
csort x3, verbose
global ctools_nobatch 1
csort x4, verbose
exit
}

if "`__workload'" == "which_cppml" {
do tests/stata/lib/validate_setup.do
which cppmlhdfe
type "build/cppmlhdfe.ado", lines(35)
exit
}

if "`__workload'" == "cappend_thresholds" {
* The size rules of build/cappend.ado. Small files: ten files of n
* observations of 20 variables onto masters of 3,000 to 300,000
* observations, files that change no variable and files with a note (which
* need the template), through append, through cappend (its rules) and
* through the plugin (the validation hook that keeps small files on it).
* Widening: variables that widen are copied with the rest of the dataset
* after them when that tail has at most 16 variables for each one that
* widens (Stata converts each widened variable separately). Medians of nine
* runs, in milliseconds; the commands of one comparison run in turn in each
* run, so that other work on the machine weighs on each alike.
clear all
set more off
set linesize 255
adopath ++ "src/ado"
adopath ++ "build"
set seed 41213
tempfile base master part promoted
* _ct_time setup "cmd1" "cmd2" ...: r(t1), r(t2), ... the median times of
* the commands, each run on the data in setup; "plugin:" before a command
* runs it with the hook that keeps small files on the plugin
program define _ct_time, rclass
    gettoken setup 0 : 0
    local k 0
    while `"`0'"' != "" {
        gettoken cmd 0 : 0
        local ++k
        local cmd`k' `"`cmd'"'
        local ts`k'
    }
    forvalues r = 1/9 {
        forvalues j = 1/`k' {
            local cmd `"`cmd`j''"'
            global CTOOLS_cappend_route
            if substr(`"`cmd'"', 1, 7) == "plugin:" {
                global CTOOLS_cappend_route any
                local cmd = substr(`"`cmd'"', 8, .)
            }
            quietly use `setup', clear
            _ctools_clock t0
            quietly `cmd'
            _ctools_clock t1
            global CTOOLS_cappend_route
            local ts`j' `ts`j'' `=(`t1' - `t0') * 1000'
        }
    }
    forvalues j = 1/`k' {
        mata: st_numscalar("r(t`j')", sort(strtoreal(tokens(st_local("ts`j'")))', 1)[5])
        return scalar t`j' = r(t`j')
    }
end
quietly {
    set obs 1000000
    gen long id = _n
    forvalues j = 1/8 {
        gen double d`j' = rnormal()
    }
    forvalues j = 1/4 {
        gen float f`j' = rnormal()
        gen int i`j' = mod(_n * `j', 30000)
    }
    gen byte b1 = mod(_n, 100)
    gen str8 s1 = "s" + string(mod(_n, 9999))
    gen str12 s2 = "t" + string(mod(_n, 99999))
    save `base'
}
foreach N0 in 3000 10000 100000 300000 {
    quietly {
        use `base', clear
        keep in 1/`N0'
        save `master', replace
    }
    foreach kind in same note {
        foreach n in 100 1000 2000 4000 {
            quietly {
                use `base', clear
                keep in 1/`n'
                if "`kind'" == "note" note: a note
                save `part', replace
            }
            local files
            forvalues j = 1/10 {
                local files `files' `part'
            }
            _ct_time `master' "append using `files'" "cappend using `files'" ///
                "plugin:cappend using `files'"
            di "CAPPEND_SMALL N0=`N0' `kind' n=`n' values=`=`n' * 20' append=" ///
                %6.2f r(t1) " cappend=" %6.2f r(t2) " plugin=" %6.2f r(t3)
        }
    }
}
* widening: k of the 20 variables wider in the file, at 1M observations,
* through the tail copy and through the template's append (recast)
foreach k in 1 3 9 {
    quietly use `base', clear
    local wvars : word 1 of b1 i1 i2 i3 i4 f1 f2 f3 f4
    if `k' == 3 local wvars b1 i1 f1
    if `k' == 9 local wvars b1 i1 i2 i3 i4 f1 f2 f3 f4
    quietly recast double `wvars'
    quietly save `promoted', replace
    _ct_time `base' "append using `promoted'" "cappend using `promoted'"
    di "CAPPEND_WIDEN k=`k' append=" %6.1f r(t1) " cappend=" %6.1f r(t2)
}
exit
}

if "`__workload'" == "settings" {
clear all
adopath + build
set seed 213749
set obs 10000000
forval i=1/10 {
	gen x`i' = rnormal()
}

sort x1
csort x2, verbose
csort x3, verbose
exit
}

exit 198
