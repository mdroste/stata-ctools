* cppmlhdfe against ppmlhdfe
* Tests: basic Poisson, multi-way FE, weights, cluster VCE, separation,
* offset, exposure, factor variables, if/in, missing data,
* collinearity, large datasets, pathological values, error handling
* VERIFICATION: All tests compare e() scalars, e(b), and e(V) between
* ppmlhdfe and cppmlhdfe using the assert_same_ppmlhdfe helper

do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do
set seed 50

di as text ""
di as text "===== Validation: cppmlhdfe vs ppmlhdfe ====="
di as text ""

* Check ppmlhdfe is installed
capture which ppmlhdfe
if _rc != 0 {
    di as error "ppmlhdfe not installed. Install with: ssc install ppmlhdfe"
    di as error "Also need: ssc install ftools; ssc install reghdfe"
    exit 601
}

* Use the pinned official ships fixture on every run.
capture program drop load_ships_data
program define load_ships_data
    ctools_fixture ships, clear
end

* Synthetic Poisson data: fe1, fe2, ... cycling through levels() values,
* then vars() in order (rnormal() unless written name=expression), then
* mu = exp(index()) and y ~ Poisson(mu)
capture program drop ppml_synth
program define ppml_synth
    syntax, seed(integer) obs(integer) [levels(numlist) vars(string) index(string)]
    if `"`vars'"' == "" local vars x
    if `"`index'"' == "" local index 0.3 * x
    clear
    set obs `obs'
    set seed `seed'
    local k 0
    foreach l of local levels {
        local ++k
        gen fe`k' = mod(_n-1, `l') + 1
    }
    foreach v of local vars {
        if strpos("`v'", "=") gen `v'
        else gen `v' = rnormal()
    }
    gen mu = exp(`index')
    gen y = rpoisson(mu)
end

quietly {

* Plugin check
noi di as text "--- Plugin check ---"
load_ships_data
capture cppmlhdfe accident op_75_79, absorb(ship) vce(robust)
if _rc != 0 {
    test_fail "cppmlhdfe plugin load" "returned error `=_rc'"
    exit 1
}
test_pass "cppmlhdfe plugin loads and runs"

* SECTION 1: Basic FE (ships data)
noi di as text "--- Section 1: Basic Fixed Effects (ships) ---"

load_ships_data

assert_same_ppmlhdfe accident op_75_79 co_65_69 co_70_74 co_75_79, ///
    absorb(ship) vce(robust) testname("ships: single FE robust")

assert_same_ppmlhdfe accident op_75_79 co_65_69 co_70_74 co_75_79, ///
    absorb(ship) testname("ships: single FE unadjusted")

assert_same_ppmlhdfe accident op_75_79, ///
    absorb(ship) vce(robust) testname("ships: single covariate")

assert_same_ppmlhdfe accident co_65_69 co_70_74 co_75_79, ///
    absorb(ship) vce(robust) testname("ships: three covariates")

* SECTION 2: Exposure and offset
noi di as text "--- Section 2: Exposure and Offset ---"

assert_same_ppmlhdfe accident op_75_79 co_65_69 co_70_74 co_75_79, ///
    absorb(ship) exposure(service) vce(robust) testname("ships: exposure")

* Offset with synthetic data
ppml_synth, seed(50) obs(1000) levels(20) vars(x offset_var=rnormal()*0.5) ///
    index(0.3 * x + offset_var + 0.05 * fe1)

assert_same_ppmlhdfe y x, ///
    absorb(fe1) offset(offset_var) vce(robust) testname("synth: offset")

* Exposure with synthetic data
clear
set obs 1000
set seed 51
gen fe1 = mod(_n-1, 20) + 1
gen x = rnormal()
gen exposure_var = 1 + runiform() * 10
gen mu = exp(0.3 * x + 0.05 * fe1) * exposure_var
gen y = rpoisson(mu)

assert_same_ppmlhdfe y x, ///
    absorb(fe1) exposure(exposure_var) vce(robust) testname("synth: exposure")

* SECTION 3: Two-way FE
noi di as text "--- Section 3: Two-way Fixed Effects ---"

ppml_synth, seed(99) obs(2000) levels(20 10) index(0.3 * x + 0.05 * fe1 + 0.1 * fe2)

assert_same_ppmlhdfe y x, ///
    absorb(fe1 fe2) vce(robust) testname("synth: two-way FE robust")

assert_same_ppmlhdfe y x, ///
    absorb(fe1 fe2) testname("synth: two-way FE unadjusted")

assert_same_ppmlhdfe y x, ///
    absorb(fe1 fe2) vce(cluster fe1) testname("synth: two-way FE cluster")

* SECTION 4: Three-way FE
noi di as text "--- Section 4: Three-way Fixed Effects ---"

ppml_synth, seed(100) obs(5000) levels(20 10 5) index(0.3 * x + 0.05 * fe1 + 0.1 * fe2 + 0.15 * fe3)

assert_same_ppmlhdfe y x, ///
    absorb(fe1 fe2 fe3) vce(robust) testname("synth: three-way FE robust")

assert_same_ppmlhdfe y x, ///
    absorb(fe1 fe2 fe3) vce(cluster fe1) testname("synth: three-way FE cluster")

* SECTION 5: VCE options
noi di as text "--- Section 5: VCE Options ---"

load_ships_data

assert_same_ppmlhdfe accident op_75_79 co_65_69 co_70_74 co_75_79, ///
    absorb(ship) vce(cluster ship) testname("ships: vce(cluster ship)")

* Cluster variable different from FE
ppml_synth, seed(101) obs(2000) levels(20) index(0.3 * x + 0.05 * fe1)
gen cluster_id = mod(_n-1, 50) + 1

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(cluster cluster_id) testname("synth: cluster != FE")

* Many small clusters
ppml_synth, seed(102) obs(3000) levels(30)
gen cluster_id = mod(_n-1, 300) + 1

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(cluster cluster_id) testname("synth: many small clusters (300)")

* Few large clusters
ppml_synth, seed(103) obs(2000) levels(20)
gen cluster_id = mod(_n-1, 5) + 1

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(cluster cluster_id) testname("synth: few large clusters (5)")

* SECTION 6: Frequency weights
noi di as text "--- Section 6: Frequency Weights ---"

ppml_synth, seed(123) obs(500) levels(20) vars(x1 x2) index(0.3 * x1 - 0.2 * x2)
gen fw = 1 + int(runiform()*3)

assert_same_ppmlhdfe y x1 x2 [fw=fw], ///
    absorb(fe1) vce(robust) testname("synth: fweight robust")

assert_same_ppmlhdfe y x1 x2 [fw=fw], ///
    absorb(fe1) testname("synth: fweight unadjusted")

assert_same_ppmlhdfe y x1 x2 [fw=fw], ///
    absorb(fe1) vce(cluster fe1) testname("synth: fweight cluster")

* Large frequency weights
ppml_synth, seed(124) obs(200) levels(10)
gen fw = 10 + int(runiform()*90)

assert_same_ppmlhdfe y x [fw=fw], ///
    absorb(fe1) vce(robust) testname("synth: large fweights")

* SECTION 7: Analytic weights
* ppmlhdfe refuses aweights (r(101)). The pseudo-likelihood weighs each row
* by its weight either way, and the robust and cluster covariances do not
* depend on the weights' scale, so the reference is ppmlhdfe with the same
* weights as pweights (glm, family(poisson) [aw=] gives the same estimates
* and standard errors to its tolerance).
noi di as text "--- Section 7: Analytic Weights ---"

capture program drop _ppml_aw_pw
program define _ppml_aw_pw
    syntax varlist, weight(varname) vce(string) name(string)
    quietly ppmlhdfe `varlist' [pw=`weight'], absorb(fe1) vce(`vce')
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local N = e(N)
    capture quietly cppmlhdfe `varlist' [aw=`weight'], absorb(fe1) vce(`vce')
    if _rc test_fail "`name'" "cppmlhdfe rc=`=_rc'"
    else if e(N) == `N' & mreldif(`b', e(b)) < 1e-12 & mreldif(`V', e(V)) < 1e-12 ///
        & "`e(wtype)'" == "aweight" test_pass "`name'"
    else test_fail "`name'" "N `=e(N)'/`N' b `=mreldif(`b', e(b))' V `=mreldif(`V', e(V))' wtype `e(wtype)'"
end

ppml_synth, seed(130) obs(1000) levels(20)
gen aw_var = 1 + runiform() * 5

_ppml_aw_pw y x, weight(aw_var) vce(robust) name("synth: aweight robust (as ppmlhdfe with pweights)")
_ppml_aw_pw y x, weight(aw_var) vce(cluster fe1) name("synth: aweight cluster (as ppmlhdfe with pweights)")

* SECTION 8: Probability weights
noi di as text "--- Section 8: Probability Weights ---"

ppml_synth, seed(135) obs(1000) levels(20)
gen pw_var = 1 + runiform() * 5

assert_same_ppmlhdfe y x [pw=pw_var], ///
    absorb(fe1) vce(robust) testname("synth: pweight robust")

assert_same_ppmlhdfe y x [pw=pw_var], ///
    absorb(fe1) vce(cluster fe1) testname("synth: pweight cluster")

* SECTION 9: Weight + VCE combinations
noi di as text "--- Section 9: Weight + VCE Combinations ---"

ppml_synth, seed(140) obs(1000) levels(20)
gen cluster_id = mod(_n-1, 50) + 1
gen fw = 1 + int(runiform()*3)
gen aw_var = 1 + runiform() * 5
gen pw_var = 1 + runiform() * 5

assert_same_ppmlhdfe y x [fw=fw], ///
    absorb(fe1) vce(cluster cluster_id) testname("synth: fweight + cluster")

* aweight + cluster: as ppmlhdfe with the weights as pweights (Section 7)
_ppml_aw_pw y x, weight(aw_var) vce(cluster cluster_id) name("synth: aweight + cluster (as ppmlhdfe with pweights)")

assert_same_ppmlhdfe y x [pw=pw_var], ///
    absorb(fe1) vce(cluster cluster_id) testname("synth: pweight + cluster")

* Weights + two-way FE + robust
ppml_synth, seed(141) obs(1000) levels(20 10)
gen fw = 1 + int(runiform()*3)

assert_same_ppmlhdfe y x [fw=fw], ///
    absorb(fe1 fe2) vce(robust) testname("synth: fweight + two-way + robust")

* SECTION 10: Factor variables
noi di as text "--- Section 10: Factor Variables ---"

* Auto dataset (mpg as count-like)
sysuse auto, clear
replace mpg = int(mpg)

assert_same_ppmlhdfe mpg i.foreign price weight, ///
    absorb(rep78) vce(robust) testname("auto: i.foreign")

* Synthetic data with multi-level factor
ppml_synth, seed(150) obs(1000) levels(10) vars(cat1=mod(_n-1,4)+1 x) ///
    index(0.3 * x + 0.2 * (cat1==2) + 0.4 * (cat1==3) + 0.6 * (cat1==4))

assert_same_ppmlhdfe y i.cat1 x, ///
    absorb(fe1) vce(robust) testname("synth: i.cat1 (4 levels)")

* Factor with continuous interaction
sysuse auto, clear
replace mpg = int(mpg)

assert_same_ppmlhdfe mpg i.foreign##c.weight, ///
    absorb(rep78) vce(robust) testname("auto: i.foreign##c.weight")

* SECTION 11: Multiple covariates
noi di as text "--- Section 11: Multiple Covariates ---"

ppml_synth, seed(160) obs(2000) levels(50) vars(x1 x2 x3 x4 x5) index(0.3*x1 - 0.2*x2 + 0.1*x3)

assert_same_ppmlhdfe y x1, ///
    absorb(fe1) vce(robust) testname("synth: 1 covariate")

assert_same_ppmlhdfe y x1 x2, ///
    absorb(fe1) vce(robust) testname("synth: 2 covariates")

assert_same_ppmlhdfe y x1 x2 x3, ///
    absorb(fe1) vce(robust) testname("synth: 3 covariates")

assert_same_ppmlhdfe y x1 x2 x3 x4 x5, ///
    absorb(fe1) vce(robust) testname("synth: 5 covariates")

* Covariates with different scales
ppml_synth, seed(161) obs(2000) levels(50) ///
    vars(x_small=rnormal()/1000 x_medium=rnormal()*10 x_large=rnormal()*100000) ///
    index(100 * x_small + 0.01 * x_medium + 0.000001 * x_large)

assert_same_ppmlhdfe y x_small x_medium x_large, ///
    absorb(fe1) vce(robust) testname("synth: different covariate scales")

* SECTION 12: if/in conditions
noi di as text "--- Section 12: if/in Conditions ---"

ppml_synth, seed(170) obs(2000) levels(20) vars(group=mod(_n-1,3) x) index(0.3 * x + 0.05 * fe1)

assert_same_ppmlhdfe y x if group != 0, ///
    absorb(fe1) vce(robust) testname("synth: if condition")

assert_same_ppmlhdfe y x in 1/1000, ///
    absorb(fe1) vce(robust) testname("synth: in condition")

assert_same_ppmlhdfe y x if y > 0, ///
    absorb(fe1) vce(robust) testname("synth: if y > 0")

* if + weights
gen fw = 1 + int(runiform()*3)
assert_same_ppmlhdfe y x [fw=fw] if group == 1, ///
    absorb(fe1) vce(robust) testname("synth: if + fweight")

* in + cluster
assert_same_ppmlhdfe y x in 1/1500, ///
    absorb(fe1) vce(cluster fe1) testname("synth: in + cluster")

* SECTION 13: Separation detection
noi di as text "--- Section 13: Separation Detection ---"

* One FE group all zeros
ppml_synth, seed(42) obs(1000) levels(10) index(0.5 * x + 0.1 * fe1)
replace y = 0 if fe1 == 10

assert_same_ppmlhdfe y x, absorb(fe1) vce(robust) tolerance(1e-12) ///
    testname("separation: single group, full results and sample")
* The helper restores the input data, which invalidates e(sample). Refit to
* test the exact retained observations as well as the reference comparison.
cppmlhdfe y x, absorb(fe1) vce(robust) tolerance(1e-12)
assert e(N) == 900
assert e(sample) == (fe1 != 10)

* Multiple FE groups all zeros
ppml_synth, seed(43) obs(1000) levels(10) index(0.5 * x + 0.1 * fe1)
replace y = 0 if fe1 >= 9

assert_same_ppmlhdfe y x, absorb(fe1) vce(robust) tolerance(1e-12) ///
    testname("separation: two groups, full results and sample")
cppmlhdfe y x, absorb(fe1) vce(robust) tolerance(1e-12)
assert e(N) == 800
assert e(sample) == (fe1 < 9)

* SECTION 14: Missing values
noi di as text "--- Section 14: Missing Values ---"

* Missing in dependent variable
ppml_synth, seed(180) obs(1000) levels(20)
replace y = . in 1/50

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(robust) testname("missing: in depvar (5%)")

* Missing in independent variable
ppml_synth, seed(181) obs(1000) levels(20) vars(x1 x2) index(0.3 * x1)
replace x2 = . in 51/100

assert_same_ppmlhdfe y x1 x2, ///
    absorb(fe1) vce(robust) testname("missing: in indepvar (5%)")

* Missing in FE variable
ppml_synth, seed(182) obs(1000) levels(20)
replace fe1 = . in 901/950

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(robust) testname("missing: in FE var (5%)")

* Heavy missingness (50%)
ppml_synth, seed(183) obs(2000) levels(20)
replace y = . in 1/1000

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(robust) testname("missing: 50% of depvar")

* SECTION 15: Collinearity
noi di as text "--- Section 15: Collinearity ---"

* Perfectly collinear regressors
ppml_synth, seed(190) obs(1000) levels(20) vars(x1 x2=2*x1 x3) index(0.3 * x1 + 0.1 * x3)

capture ppmlhdfe y x1 x2 x3, absorb(fe1) vce(robust)
local ppml_rc = _rc
capture cppmlhdfe y x1 x2 x3, absorb(fe1) vce(robust)
local cppml_rc = _rc

* ppmlhdfe omits the collinear regressor and fits: both must succeed
if `ppml_rc' == 0 & `cppml_rc' == 0 {
    assert_same_ppmlhdfe y x1 x2 x3, absorb(fe1) vce(robust) tolerance(1e-12) ///
        testname("collinearity: perfect, full results")
}
else {
    test_fail "collinearity: perfect, full results" "ppml rc=`ppml_rc', cppml rc=`cppml_rc'"
}

* Near-collinear regressors
ppml_synth, seed(191) obs(2000) levels(20) vars(x1 x2=x1+rnormal()*1e-6 x3) index(0.3 * x1 + 0.1 * x3)

capture ppmlhdfe y x1 x2 x3, absorb(fe1) vce(robust)
local ppml_rc = _rc
capture cppmlhdfe y x1 x2 x3, absorb(fe1) vce(robust)
local cppml_rc = _rc

* ppmlhdfe fits near-collinear regressors: both must succeed
if `ppml_rc' == 0 & `cppml_rc' == 0 {
    assert_same_ppmlhdfe y x1 x2 x3, absorb(fe1) vce(robust) tolerance(1e-12) ///
        testname("collinearity: near-collinear, full results")
}
else {
    test_fail "collinearity: near-collinear, full results" "ppml rc=`ppml_rc', cppml rc=`cppml_rc'"
}

* SECTION 16: Large synthetic datasets
noi di as text "--- Section 16: Large Datasets ---"

* 10K observations
ppml_synth, seed(200) obs(10000) levels(100) vars(x1 x2) index(0.3*x1 - 0.2*x2 + 0.02*fe1)

assert_same_ppmlhdfe y x1 x2, ///
    absorb(fe1) vce(robust) testname("10K obs: single FE robust")

assert_same_ppmlhdfe y x1 x2, ///
    absorb(fe1) vce(cluster fe1) testname("10K obs: single FE cluster")

* 10K with two-way FE
ppml_synth, seed(201) obs(10000) levels(100 50)

assert_same_ppmlhdfe y x, ///
    absorb(fe1 fe2) vce(robust) testname("10K obs: two-way FE")

* 50K observations
ppml_synth, seed(202) obs(50000) levels(500)

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(robust) testname("50K obs: single FE")

* SECTION 17: High-dimensional FE
noi di as text "--- Section 17: High-Dimensional FE ---"

* 1000 FE levels
ppml_synth, seed(210) obs(10000) levels(1000)

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(robust) testname("1000 FE levels (10K obs)")

* 500 x 200 two-way
ppml_synth, seed(211) obs(10000) levels(500 200)

assert_same_ppmlhdfe y x, ///
    absorb(fe1 fe2) vce(robust) testname("500x200 two-way FE (10K obs)")

* 100 x 50 x 20 three-way
ppml_synth, seed(212) obs(10000) levels(100 50 20)

assert_same_ppmlhdfe y x, ///
    absorb(fe1 fe2 fe3) vce(robust) testname("100x50x20 three-way FE (10K obs)")

* SECTION 18: Pathological numeric values
noi di as text "--- Section 18: Pathological Numeric Values ---"

* Small coefficients (weak effect)
ppml_synth, seed(220) obs(2000) levels(20) vars(x=rnormal()*100) index(0.001 * x)

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(robust) testname("small coefficients")

* Large Y values (high mean)
ppml_synth, seed(221) obs(1000) levels(20) index(3 + 0.3 * x)

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(robust) testname("large Y values (mean ~20)")

* Zero-inflated Y (many zeros)
ppml_synth, seed(222) obs(2000) levels(20) index(-2 + 0.3 * x)

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(robust) testname("zero-inflated Y")

* Mixed covariate scales
ppml_synth, seed(223) obs(2000) levels(50) vars(x_tiny=rnormal()/1e6 x_huge=rnormal()*1e6) ///
    index(1e6 * x_tiny + 1e-6 * x_huge)

assert_same_ppmlhdfe y x_tiny x_huge, ///
    absorb(fe1) vce(robust) testname("mixed scale covariates")

* Constant Y (all same positive value)
clear
set seed 224
set obs 1000
gen fe1 = mod(_n-1, 20) + 1
gen x = rnormal()
gen y = 5

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(robust) testname("constant Y = 5")

* All Y = 0 (degenerate case — all obs separated)
* All observations are separated: the return code must match ppmlhdfe.
clear
set seed 225
set obs 500
gen fe1 = mod(_n-1, 10) + 1
gen x = rnormal()
gen y = 0

capture ppmlhdfe y x, absorb(fe1) vce(robust)
local ppml_rc = _rc
capture cppmlhdfe y x, absorb(fe1) vce(robust)
local cppml_rc = _rc

* ppmlhdfe drops every row as separated and stops with r(2001)
if `ppml_rc' == 2001 & `cppml_rc' == 2001 {
    test_pass "all Y=0: both error (ppml rc=`ppml_rc', cppml rc=`cppml_rc')"
}
else {
    test_fail "all Y=0: both error (ppml rc=2001, cppml rc=2001)" "ppml rc=`ppml_rc', cppml rc=`cppml_rc'"
}

* SECTION 19: Sparse FE / Unbalanced groups
noi di as text "--- Section 19: Sparse FE and Unbalanced Groups ---"

* Very unbalanced group sizes
clear
set obs 2000
set seed 230
gen fe1 = 1 in 1/1000
replace fe1 = 2 in 1001/1500
replace fe1 = runiformint(3, 50) in 1501/2000
gen x = rnormal()
gen mu = exp(0.3 * x + 0.05 * fe1)
gen y = rpoisson(mu)

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(robust) testname("unbalanced groups (50% in group 1)")

* Sparse two-way FE
ppml_synth, seed(231) obs(1000) vars(fe1=runiformint(1,200) fe2=runiformint(1,100) x)

assert_same_ppmlhdfe y x, ///
    absorb(fe1 fe2) vce(robust) testname("sparse two-way (200x100, 1K obs)")

* Extreme unbalance (one huge group, many tiny)
clear
set obs 3000
set seed 232
gen fe1 = 1 in 1/2500
replace fe1 = _n - 2499 in 2501/3000
gen x = rnormal()
gen mu = exp(0.3 * x)
gen y = rpoisson(mu)

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(robust) testname("extreme unbalance")

* SECTION 20: Singleton patterns
noi di as text "--- Section 20: Singleton Patterns ---"

* Mixed singletons and groups
clear
set obs 500
set seed 240
gen fe1 = _n in 1/100
replace fe1 = runiformint(101, 120) in 101/500
gen x = rnormal()
gen mu = exp(0.3 * x)
gen y = rpoisson(mu)

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(robust) testname("mixed singletons (100 of 500)")

* All singletons
ppml_synth, seed(241) obs(100) vars(fe1=_n x)

capture ppmlhdfe y x, absorb(fe1) vce(robust)
local ppml_rc = _rc
capture cppmlhdfe y x, absorb(fe1) vce(robust)
local cppml_rc = _rc

if `ppml_rc' == 0 & `cppml_rc' == 0 {
    assert_same_ppmlhdfe y x, absorb(fe1) vce(robust) testname("all singletons: full results")
}
else if `ppml_rc' == `cppml_rc' {
    test_pass "all singletons: matching error r(`ppml_rc')"
}
else {
    test_fail "all singletons" "ppml rc=`ppml_rc', cppml rc=`cppml_rc'"
}

* Two-way FE with singletons
clear
set obs 1000
set seed 242
gen fe1 = mod(_n-1, 50) + 1
gen fe2 = _n in 1/200
replace fe2 = runiformint(201, 220) in 201/1000
gen x = rnormal()
gen mu = exp(0.3 * x)
gen y = rpoisson(mu)

assert_same_ppmlhdfe y x, ///
    absorb(fe1 fe2) vce(robust) testname("two-way FE with singletons")

* SECTION 21: Convergence and solver options
noi di as text "--- Section 21: Convergence Options ---"

ppml_synth, seed(250) obs(1000) levels(20)

* Tight IRLS tolerance
ppmlhdfe y x, absorb(fe1) vce(robust) tolerance(1e-12)
local ppml_ll = e(ll)
tempname ppml_b_tol
matrix `ppml_b_tol' = e(b)

cppmlhdfe y x, absorb(fe1) vce(robust) irlstolerance(1e-12) tolerance(1e-12)
local cppml_ll = e(ll)
tempname cppml_b_tol
matrix `cppml_b_tol' = e(b)

* at tolerance 1e-12 both are converged far below the 7 default digits
assert_matrix_equal `ppml_b_tol' `cppml_b_tol' 12 "tight tolerance: full b"
assert_scalar_equal `cppml_ll' `ppml_ll' 12 "tight tolerance: log likelihood"

* This fixture cannot converge within two IRLS iterations: r(430), as
* ppmlhdfe's maxiterations(2)
capture ppmlhdfe y x, absorb(fe1) vce(robust) maxiterations(2)
local ref_rc = _rc
capture cppmlhdfe y x, absorb(fe1) vce(robust) irlsmaxiter(2)
if _rc == 430 & `ref_rc' == 430 test_pass "irlsmaxiter(2): reports non-convergence"
else test_fail "irlsmaxiter(2): reports non-convergence" "cppmlhdfe r(`=_rc'), ppmlhdfe r(`ref_rc'); expected r(430)"

* Tight CG tolerance
assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(robust) testname("default tolerance")

* SECTION 22: Verbose option
noi di as text "--- Section 22: Verbose Option ---"

* verbose only reports: the estimates are ppmlhdfe's and the same as
* without it
load_ships_data
quietly ppmlhdfe accident op_75_79 co_65_69, absorb(ship) vce(robust)
tempname vb vV
matrix `vb' = e(b)
matrix `vV' = e(V)
quietly cppmlhdfe accident op_75_79 co_65_69, absorb(ship) vce(robust)
tempname qb qV
matrix `qb' = e(b)
matrix `qV' = e(V)
capture cppmlhdfe accident op_75_79 co_65_69, absorb(ship) vce(robust) verbose
if _rc test_fail "verbose option accepted" "returned rc=`=_rc'"
else if mreldif(e(b), `qb') == 0 & mreldif(e(V), `qV') == 0 & mreldif(e(b), `vb') < 1e-12 & ///
    mreldif(e(V), `vV') < 1e-12 test_pass "verbose option accepted"
else test_fail "verbose option accepted" "b `=mreldif(e(b), `qb')' V `=mreldif(e(V), `qV')' vs quiet fit; ppmlhdfe b `=mreldif(e(b), `vb')' V `=mreldif(e(V), `vV')'"

* verbose reports the plugin's time by step, as creghdfe's does
tempfile verbose_log
capture noisily run_logged `"`verbose_log'"' : cppmlhdfe accident op_75_79 co_65_69, absorb(ship) vce(robust) verbose
local verbose_rc = _rc
local verbose_found = 0
foreach step in "Data load (SPI):" "Separation (ReLU):" "HDFE partial out:" "WLS solve:" ///
    "VCE computation:" "C plugin total:" "Stata overhead total:" {
    log_lines `"`verbose_log'"' "`step'"
    local verbose_found = `verbose_found' + r(n)
}
if `verbose_rc' == 0 & `verbose_found' == 7 test_pass "verbose shows the plugin's time by step"
else test_fail "verbose shows the plugin's time by step" "rc=`verbose_rc' lines found=`verbose_found' of 7"

* SECTION 23: Error handling
noi di as text "--- Section 23: Error Handling ---"

* Negative dependent variable
clear
set obs 100
set seed 260
gen fe1 = mod(_n-1, 5) + 1
gen x = rnormal()
gen y = rnormal()

capture ppmlhdfe y x, absorb(fe1) vce(robust)
local ref_rc = _rc
capture cppmlhdfe y x, absorb(fe1) vce(robust)
if _rc == 459 & `ref_rc' == 459 test_pass "error: negative Y rejected with ppmlhdfe's r(459)"
else test_fail "error: negative Y rejected with ppmlhdfe's r(459)" "cppmlhdfe rc=`=_rc', ppmlhdfe rc=`ref_rc'"

* No absorbed effects: the C engine fits the constant directly.
clear
set obs 100
set seed 2611
gen x = rnormal()
gen y = rpoisson(exp(0.3*x))
capture noisily {
    quietly ppmlhdfe y x
    matrix noabs_b=e(b)
    matrix noabs_V=e(V)
    quietly cppmlhdfe y x
    assert mreldif(e(b),noabs_b)<1e-12
    assert mreldif(e(V),noabs_V)<1e-12
}
if _rc test_fail "no absorb(): reference parity" "r(`=_rc')"
else test_pass "no absorb(): reference parity"

* No observations after if condition
clear
set obs 100
set seed 261
gen fe1 = mod(_n-1, 5) + 1
gen x = rnormal()
gen y = rpoisson(exp(0.3 * x))

capture ppmlhdfe y x if y > 9999, absorb(fe1) vce(robust)
local ref_rc = _rc
capture cppmlhdfe y x if y > 9999, absorb(fe1) vce(robust)
if _rc == 2001 & `ref_rc' == 2001 test_pass "error: no observations, ppmlhdfe's r(2001)"
else test_fail "error: no observations, ppmlhdfe's r(2001)" "cppmlhdfe rc=`=_rc', ppmlhdfe rc=`ref_rc'"

* Negative exposure variable
clear
set obs 100
set seed 262
gen fe1 = mod(_n-1, 5) + 1
gen x = rnormal()
gen y = rpoisson(exp(0.3 * x))
gen bad_exp = rnormal()

capture ppmlhdfe y x, absorb(fe1) exposure(bad_exp)
local ref_rc = _rc
capture cppmlhdfe y x, absorb(fe1) exposure(bad_exp)
if _rc == 459 & _rc == `ref_rc' test_pass "error: negative exposure rejected with ppmlhdfe's r(459)"
else test_fail "error: negative exposure" "cppmlhdfe rc=`=_rc', ppmlhdfe rc=`ref_rc' (expected 459)"

* SECTION 24: Additional real datasets
noi di as text "--- Section 24: Additional Datasets ---"

* Auto dataset variants
sysuse auto, clear
replace mpg = int(mpg)

assert_same_ppmlhdfe mpg weight length, ///
    absorb(foreign) vce(robust) testname("auto: basic")

assert_same_ppmlhdfe mpg weight length, ///
    absorb(foreign rep78) vce(robust) testname("auto: two-way FE")

assert_same_ppmlhdfe mpg weight length, ///
    absorb(foreign) vce(cluster foreign) testname("auto: cluster")

assert_same_ppmlhdfe mpg weight length turn displacement, ///
    absorb(foreign) vce(robust) testname("auto: many covariates")

* Ships dataset variants
load_ships_data

assert_same_ppmlhdfe accident op_75_79 co_65_69 co_70_74 co_75_79, ///
    absorb(ship) exposure(service) vce(cluster ship) testname("ships: exposure + cluster")

* SECTION 25: Stress tests
noi di as text "--- Section 25: Stress Tests ---"

* Many covariates (8)
ppml_synth, seed(300) obs(5000) levels(50) vars(x1 x2 x3 x4 x5 x6 x7 x8) ///
    index(0.3*x1 - 0.2*x2 + 0.1*x3 + 0.05*x4)

assert_same_ppmlhdfe y x1 x2 x3 x4 x5 x6 x7 x8, ///
    absorb(fe1) vce(robust) testname("stress: 8 covariates")

* Imbalanced clusters
clear
set seed 301
set obs 5000
gen cluster_id = 1 in 1/4500
replace cluster_id = 2 in 4501/4750
replace cluster_id = runiformint(3, 50) in 4751/5000
gen fe1 = mod(_n-1, 50) + 1
gen x = rnormal()
gen mu = exp(0.3 * x)
gen y = rpoisson(mu)

assert_same_ppmlhdfe y x, ///
    absorb(fe1) vce(cluster cluster_id) testname("stress: imbalanced clusters (90% in one)")

* High-dim FE + many covariates
ppml_synth, seed(302) obs(20000) levels(2000) vars(x1 x2 x3) index(0.3*x1 - 0.2*x2 + 0.1*x3)

assert_same_ppmlhdfe y x1 x2 x3, ///
    absorb(fe1) vce(robust) testname("stress: 2000 FE levels (20K obs)")

* Weights + two-way FE + cluster + exposure
clear
set seed 303
set obs 3000
gen fe1 = mod(_n-1, 30) + 1
gen fe2 = mod(_n-1, 15) + 1
gen cluster_id = mod(_n-1, 100) + 1
gen x = rnormal()
gen exp_var = 1 + runiform() * 10
gen mu = exp(0.3 * x) * exp_var
gen y = rpoisson(mu)
gen fw = 1 + int(runiform()*3)

assert_same_ppmlhdfe y x [fw=fw], ///
    absorb(fe1 fe2) exposure(exp_var) vce(cluster cluster_id) ///
    testname("stress: fw + two-way + exposure + cluster")

* Wide offsets: rows whose fitted means fall far below ppmlhdfe's 2^-46 mean
* floor (in units of sd(y)). ppmlhdfe's own e(ll)/e(deviance) lose most digits
* there (rounding of the huge IRLS working variable and the floored means),
* and its b at +/-400, so the references are well-conditioned equivalents.
* (a) Offsets +/-s alternating within each absorbed group: raising s by D
* moves the negative-offset means by exp(-2D) and leaves the other rows and b
* unchanged up to exp(-2s), so well-conditioned ppmlhdfe fits give the
* references: ll(s) = ll(10) - 2(s-10)S and dev(s) = dev(10) + 4(s-10)S, with
* S the sum of y over the negative-offset rows, and e(b) from s = 20 (where
* ppmlhdfe's b is still exact; _cons, the weighted mean of the absorbed
* effects, moves by -(s-20), and at s = 10 it is not yet settled to 7 sf).
clear
set seed 504
set obs 1000
gen i = ceil(_n/20)
gen x = rnormal()
gen z = runiform()
gen y = rpoisson(exp(.3 + .5*x - .3*z))
gen double ov = cond(mod(_n, 2), 10, -10)
quietly ppmlhdfe y x z, absorb(i) offset(ov)
local wide_ll10 = e(ll)
local wide_dev10 = e(deviance)
quietly summarize y if ov < 0 & e(sample), meanonly
local wide_S = r(sum)
replace ov = cond(mod(_n, 2), 20, -20)
quietly ppmlhdfe y x z, absorb(i) offset(ov)
matrix wide_b20 = e(b)
foreach s in 20 50 100 400 {
    replace ov = cond(mod(_n, 2), `s', -`s')
    capture cppmlhdfe y x z, absorb(i) offset(ov)
    if _rc {
        test_fail "wide offset +/-`s'" "rc=`=_rc'"
        continue
    }
    matrix wide_b = e(b)
    matrix wide_bs = wide_b20
    matrix wide_bs[1, 3] = wide_b20[1, 3] - (`s' - 20)
    assert_matrix_equal wide_b wide_bs $DEFAULT_SIGFIGS "wide offset +/-`s': e(b)"
    assert_scalar_equal `=e(ll)' `=`wide_ll10' - 2*(`s'-10)*`wide_S'' $DEFAULT_SIGFIGS "wide offset +/-`s': e(ll)"
    assert_scalar_equal `=e(deviance)' `=`wide_dev10' + 4*(`s'-10)*`wide_S'' $DEFAULT_SIGFIGS "wide offset +/-`s': e(deviance)"
}
* (b) Normal offsets without absorb(), where ppmlhdfe's b also drifts (4 sf at
* SD 30): the references are Stata's poisson at tight tolerances for y unrelated
* to the offset, and glm's IRLS for y generated with it (where poisson does not
* converge at tight tolerances); the deviance is 2*(saturated ll - ll), with the
* saturated part by Stirling's series for y >= 10.
foreach design in "unrelated 7" "unrelated 30" "fitted 8" {
    gettoken kind sd : design
    clear
    set seed 504
    set obs 1000
    gen x = rnormal()
    gen z = runiform()
    gen y = rpoisson(exp(.3 + .5*x - .3*z))
    set seed 505
    gen double ov = rnormal()*`sd'
    if "`kind'" == "fitted" replace y = rpoisson(exp(.3 + .5*x - .3*z + ov))
    quietly generate double wide_sat = cond(y == 0, 0, cond(y < 10, ///
        y*ln(y) - y - lngamma(y + 1), ///
        -0.5*ln(2*_pi*y) - 1/(12*y) + 1/(360*y^3) - 1/(1260*y^5) + 1/(1680*y^7)))
    quietly summarize wide_sat if !missing(y), meanonly
    local wide_satsum = r(sum)
    if "`kind'" == "unrelated" {
        quietly poisson y x z, offset(ov) tolerance(1e-13) ltolerance(1e-15) nrtolerance(1e-13)
        local wide_llref = e(ll)
        local wide_devref = 2*(`wide_satsum' - e(ll))
    }
    else {
        quietly glm y x z, family(poisson) offset(ov) irls
        local wide_devref = e(deviance)
        local wide_llref = `wide_satsum' - e(deviance)/2
    }
    matrix wide_bref = e(b)
    capture cppmlhdfe y x z, offset(ov)
    if _rc {
        test_fail "normal offset `design'" "rc=`=_rc'"
        continue
    }
    matrix wide_b = e(b)
    assert_matrix_equal wide_b wide_bref $DEFAULT_SIGFIGS "normal offset `design': e(b)"
    assert_scalar_equal `=e(ll)' `wide_llref' $DEFAULT_SIGFIGS "normal offset `design': e(ll)"
    assert_scalar_equal `=e(deviance)' `wide_devref' $DEFAULT_SIGFIGS "normal offset `design': e(deviance)"
}

* Low-mobility worker-firm panels: six periods, a few percent of moves.
* Some zero outcomes are separated by the worker and the firm between them
* and head to a large negative eta; cppmlhdfe drops them, and where they are
* kept (separation(fe simplex)) the IRLS must still converge (it stalled in a
* deviance cycle when each iteration re-projected the whole working
* response). Saved individual effects must be recovered.
capture program drop ppml_mobility_panel
program define ppml_mobility_panel
    args seed workers firms moves
    clear
    set seed `seed'
    quietly set obs `workers'
    gen w = _n
    quietly expand 6
    bysort w: gen t = _n
    gen long f = 1 + mod(w, `firms')
    bysort w (t): gen byte mv = runiform() < `moves'
    bysort w (t): replace f = cond(mv, 1 + floor(runiform()*`firms'), f[_n-1]) if _n > 1
    bysort w (t): gen wa = rnormal() if _n == 1
    bysort w (t): replace wa = wa[_n-1] if _n > 1
    gen x = rnormal()
    gen y = rpoisson(exp(1 + .3*x + .2*wa + mod(f,7)/7))
end
* The zero outcomes heading to a large negative eta are separated: the fit
* is the fit without them. ppmlhdfe's ReLU check does not find them, keeps
* them and stops short in that direction (its _cons differs from the limit
* by 6e-8 to 1.2e-7 and its e(ll) by 4e-8 to 7e-8, at tolerance 1e-8 and
* 1e-12 alike), so the reference is ppmlhdfe at a tight tolerance on the
* sample without those rows: a y = 0 row whose fitted mean is below 1e-2,
* where every other fitted mean is at least 100 times larger. cppmlhdfe
* finds the rows (separation.do checks their certificate) and must give that
* sample and fit: e(N), its coefficients at the default tolerance and at
* tolerance(1e-12), e(V), e(ll) and e(r2_p). With separation(fe simplex)
* the rows stay, as in ppmlhdfe, and the fit must reach the same limit on
* the full sample.
foreach design in "2 1000 100 .01" "3 2000 200 .01" "77 400 40 .02" {
    quietly ppml_mobility_panel `design'
    capture cppmlhdfe y x, absorb(w f)
    if _rc {
        test_fail "low-mobility panel `design'" "rc=`=_rc'"
        continue
    }
    matrix mobility_default_b = e(b)
    capture cppmlhdfe y x, absorb(w f) tolerance(1e-12)
    if _rc {
        test_fail "low-mobility panel `design', tolerance(1e-12)" "rc=`=_rc'"
        continue
    }
    matrix mobility_b = e(b)
    matrix mobility_V = e(V)
    local mobility_N = e(N)
    local mobility_ll = e(ll)
    local mobility_r2_p = e(r2_p)
    capture cppmlhdfe y x, absorb(w f) tolerance(1e-12) separation(fe simplex)
    if _rc {
        test_fail "low-mobility panel `design', separation(fe simplex)" "rc=`=_rc'"
        continue
    }
    matrix mobility_kept_b = e(b)
    local mobility_kept_N = e(N)
    local mobility_kept_ll = e(ll)
    local mobility_kept_r2_p = e(r2_p)
    quietly ppmlhdfe y x, absorb(w f) d(mobility_d) tolerance(1e-12)
    local mobility_ref_N = e(N)
    local mobility_ll_0 = e(ll_0)
    quietly predict double mobility_mu, mu
    quietly summarize mobility_mu if mobility_mu >= 1e-2, meanonly
    local mobility_gap = r(min)
    quietly count if mobility_mu < 1e-2 & y != 0
    local mobility_positive = r(N)
    quietly count if mobility_mu < 1e-2
    local mobility_limit = r(N)
    quietly summarize mobility_mu if mobility_mu < 1e-2, meanonly
    if `mobility_limit' == 0 | `mobility_positive' | r(max) * 100 > `mobility_gap' {
        test_fail "low-mobility panel `design'" "reference limit rows not identified"
        drop mobility_d mobility_mu
        continue
    }
    quietly ppmlhdfe y x if mobility_mu >= 1e-2, absorb(w f) tolerance(1e-12)
    matrix mobility_ref_b = e(b)
    matrix mobility_ref_V = e(V)
    local mobility_ref_r2_p = e(r2_p)
    local mobility_ref_ll = e(ll)
    assert_matrix_equal mobility_default_b mobility_ref_b $DEFAULT_SIGFIGS "low-mobility panel `design': e(b) at the default tolerance"
    assert_matrix_equal mobility_b mobility_ref_b $DEFAULT_SIGFIGS "low-mobility panel `design': e(b)"
    assert_matrix_equal mobility_V mobility_ref_V $DEFAULT_SIGFIGS "low-mobility panel `design': e(V)"
    * separation(mu), ppmlhdfe's method for such rows, drops them once their
    * means fall below mu_tol(), and gives the same sample.
    capture cppmlhdfe y x, absorb(w f) tolerance(1e-12) separation(fe simplex relu mu)
    if _rc test_fail "low-mobility panel `design', separation(mu)" "rc=`=_rc'"
    else {
        matrix mobility_mu_V = e(V)
        matrix mobility_mu_b = e(b)
        assert_scalar_equal `=e(ll)' `mobility_ref_ll' $DEFAULT_SIGFIGS "low-mobility panel `design', separation(mu): e(ll)"
        assert_matrix_equal mobility_mu_b mobility_ref_b $DEFAULT_SIGFIGS "low-mobility panel `design', separation(mu): e(b)"
        assert_matrix_equal mobility_mu_V mobility_ref_V $DEFAULT_SIGFIGS "low-mobility panel `design', separation(mu): e(V)"
        if e(N) == `mobility_ref_N' - `mobility_limit' test_pass "low-mobility panel `design', separation(mu): e(N)"
        else test_fail "low-mobility panel `design', separation(mu): e(N)" "`=e(N)'"
    }
    assert_scalar_equal `mobility_ll' `mobility_ref_ll' $DEFAULT_SIGFIGS "low-mobility panel `design': e(ll)"
    assert_scalar_equal `mobility_r2_p' `mobility_ref_r2_p' $DEFAULT_SIGFIGS "low-mobility panel `design': e(r2_p)"
    if `mobility_N' == `mobility_ref_N' - `mobility_limit' test_pass "low-mobility panel `design': e(N)"
    else test_fail "low-mobility panel `design': e(N)" "`mobility_N' vs `=`mobility_ref_N' - `mobility_limit''"
    assert_matrix_equal mobility_kept_b mobility_ref_b $DEFAULT_SIGFIGS "low-mobility panel `design', separation(fe simplex): e(b)"
    assert_scalar_equal `mobility_kept_ll' `mobility_ref_ll' $DEFAULT_SIGFIGS "low-mobility panel `design', separation(fe simplex): e(ll)"
    assert_scalar_equal `mobility_kept_r2_p' `=1 - `mobility_ref_ll'/`mobility_ll_0'' $DEFAULT_SIGFIGS "low-mobility panel `design', separation(fe simplex): e(r2_p)"
    if `mobility_kept_N' == `mobility_ref_N' test_pass "low-mobility panel `design', separation(fe simplex): e(N)"
    else test_fail "low-mobility panel `design', separation(fe simplex): e(N)" "`mobility_kept_N' vs `mobility_ref_N'"
    drop mobility_d mobility_mu
}
* Saved individual effects on such a panel: recovered (they stopped with
* r(430)), and they reconstruct the saved sum d(). The effects are
* identified through the IRLS weights (the fitted means), so the check is the
* weighted norm of fe1 + fe2 - d() relative to that of d(), at a tight
* tolerance. (Per row, the sum in the rows heading to the separated limit is
* only as accurate as the IRLS projection there.) ppmlhdfe's own saved
* effects differ from its own d() by up to 3e-5 relative per row even at
* tolerance(1e-12), so they are not the reference.
foreach design in "1 1000 100 .02" "2 1000 100 .01" {
    quietly ppml_mobility_panel `design'
    capture cppmlhdfe y x, absorb(fe1=w fe2=f)
    if _rc test_fail "saved effects, low-mobility panel `design'" "rc=`=_rc'"
    else test_pass "saved effects, low-mobility panel `design'"
    capture drop fe1 fe2
    capture cppmlhdfe y x, absorb(fe1=w fe2=f) d(saved_sum) tolerance(1e-12)
    if _rc {
        test_fail "saved effects reconstruct d(), panel `design'" "rc=`=_rc'"
        continue
    }
    quietly predict double saved_mu, mu
    quietly generate double saved_error = saved_mu * (fe1 + fe2 - saved_sum)^2 if e(sample)
    quietly generate double saved_norm = saved_mu * saved_sum^2 if e(sample)
    quietly count if e(sample)
    local expected = r(N)
    quietly count if e(sample) & (missing(saved_mu,fe1,fe2,saved_sum) | saved_mu<=0)
    local complete = (`expected'>0 & r(N)==0)
    quietly summarize saved_error, meanonly
    local complete = (`complete' & r(N)==`expected' & r(sum)<.)
    local saved_error = r(sum)
    quietly summarize saved_norm, meanonly
    local complete = (`complete' & r(N)==`expected' & r(sum)<.)
    local saved_sf = -log10(sqrt(`saved_error' / r(sum)))
    if `complete' & (`saved_error'==0 | (r(sum)>0 & `saved_sf'<. & `saved_sf'>=$DEFAULT_SIGFIGS)) ///
        test_pass "saved effects reconstruct d(), panel `design'"
    else test_fail "saved effects reconstruct d(), panel `design'" "weighted sigfigs=`saved_sf'"
}

* Automatic outputs must not replace a variable the model uses
clear
set seed 2411
set obs 200
generate double x = rnormal()
generate g = ceil(_n/10)
generate double y = rpoisson(exp(.4 + .3*x + .02*g))
generate double _ppmlhdfe_d = rnormal()
generate double __hdfe1__ = g
generate double automatic_copy = _ppmlhdfe_d
foreach model in "y x _ppmlhdfe_d, absorb(g) d2" "y x [pw=exp(_ppmlhdfe_d)], absorb(g) d2" ///
    "y x, absorb(g) vce(cluster _ppmlhdfe_d) d2" "y x, absorb(__hdfe1__, savefe)" {
    capture cppmlhdfe `model'
    local automatic_rc = _rc
    capture assert _ppmlhdfe_d == automatic_copy & __hdfe1__ == g
    if `automatic_rc' == 198 & !_rc test_pass "automatic output used in the model: `model'"
    else test_fail "automatic output used in the model: `model'" "rc=`automatic_rc'"
}
drop _ppmlhdfe_d __hdfe1__ automatic_copy

* e(title) and e(marginsnotok) as ppmlhdfe posts them; ppmlhdfe's HDFE title
* links "PPML" to its own help, so the comparison is on the displayed text
foreach model in "absorb(g)" "noabsorb" {
    quietly ppmlhdfe y x, `model'
    local ref_title = ustrregexra(`"`e(title)'"', "\{help [^:}]*:([^}]*)\}", "\$1")
    local ref_marginsnotok "`e(marginsnotok)'"
    quietly cppmlhdfe y x, `model'
    if "`e(title)'" == "`ref_title'" & "`e(marginsnotok)'" == "`ref_marginsnotok'" ///
        test_pass "e(title) and e(marginsnotok): `model'"
    else test_fail "e(title) and e(marginsnotok): `model'" "[`e(title)'] [`e(marginsnotok)']"
}

* Normal offsets with absorb(), SD 6 to 100, stored as float and as double.
* The IRLS must converge (it stopped with r(430): the deviance cycled from
* the rounding of the working values of positive outcomes with means below
* the floor, X'WX was numerically singular far from the optimum, or a full
* step overflowed a mean). ppmlhdfe's b drifts to 3-5 sf at SD 30-100 and its
* e(ll) keeps 4-6 sf, so the reference is Stata's poisson with explicit group
* dummies at tight tolerances, started at ppmlhdfe's b with the group effects
* concentrated out, a_g = ln(Y_g) - ln(sum over g of exp(ov + xb)); it agrees
* with an independent Newton solution of the concentrated likelihood to at
* least 13 sf. The deviance is 2*(saturated ll - ll), as above.
foreach type in float double {
    clear
    set seed 504
    set obs 1000
    gen i = ceil(_n/20)
    gen x = rnormal()
    gen z = runiform()
    gen y = rpoisson(exp(.3 + .5*x - .3*z))
    gen `type' ov = .
    quietly generate double wide_sat = cond(y == 0, 0, cond(y < 10, ///
        y*ln(y) - y - lngamma(y + 1), ///
        -0.5*ln(2*_pi*y) - 1/(12*y) + 1/(360*y^3) - 1/(1260*y^5) + 1/(1680*y^7)))
    quietly summarize wide_sat, meanonly
    local wide_satsum = r(sum)
    sort i, stable
    quietly by i: egen double wide_Y = total(y)
    foreach sd in 6 7 8 10 30 60 100 {
        quietly replace ov = rnormal()*`sd'
        capture ppmlhdfe y x z, absorb(i) offset(ov)
        if _rc {
            test_fail "normal offset SD `sd' (`type'), absorb(): reference" "ppmlhdfe rc=`=_rc'"
            continue
        }
        matrix wide_from = e(b)
        matrix wide_from = wide_from[1, 1..2]
        capture drop wide_v wide_vmax wide_sv wide_a
        quietly generate double wide_v = ov + wide_from[1, 1]*x + wide_from[1, 2]*z
        quietly by i: egen double wide_vmax = max(wide_v)
        quietly by i: egen double wide_sv = total(exp(wide_v - wide_vmax))
        quietly generate double wide_a = ln(wide_Y) - wide_vmax - ln(wide_sv)
        forvalues g = 1/50 {
            quietly summarize wide_a if i == `g', meanonly
            matrix wide_from = wide_from, r(mean)
        }
        capture poisson y x z ibn.i, noconstant offset(ov) from(wide_from, copy) ///
            tolerance(1e-13) ltolerance(1e-15) nrtolerance(1e-13) iterate(100)
        if _rc | e(converged) != 1 {
            test_fail "normal offset SD `sd' (`type'), absorb(): reference" "poisson rc=`=_rc'"
            continue
        }
        matrix wide_bref = (_b[x], _b[z])
        local wide_llref = e(ll)
        capture cppmlhdfe y x z, absorb(i) offset(ov)
        if _rc {
            test_fail "normal offset SD `sd' (`type'), absorb()" "rc=`=_rc'"
            continue
        }
        matrix wide_b = (_b[x], _b[z])
        assert_matrix_equal wide_b wide_bref $DEFAULT_SIGFIGS "normal offset SD `sd' (`type'), absorb(): e(b)"
        assert_scalar_equal `=e(ll)' `wide_llref' $DEFAULT_SIGFIGS "normal offset SD `sd' (`type'), absorb(): e(ll)"
        assert_scalar_equal `=e(deviance)' `=2*(`wide_satsum' - `wide_llref')' $DEFAULT_SIGFIGS "normal offset SD `sd' (`type'), absorb(): e(deviance)"
    }
}

* e(rss), e(rmse), e(ic2), e(title2) and estat ic as after ppmlhdfe; e(footnote)
* and e(estat_cmd) name cppmlhdfe's own programs (ppmlhdfe's are reghdfe's,
* which refuse other commands). e(ic2) counts the partialling subiterations,
* which only one-way demeaning (one per IRLS iteration) shares with ppmlhdfe.
sysuse auto, clear
generate w = round(turn/5)
foreach model in "|absorb(rep78)" "|noabsorb" "|absorb(rep78 foreign)" "|absorb(rep78##c.mpg)" ///
    "|absorb(rep78) vce(cluster foreign)" "[fw=w]|absorb(foreign)" "[pw=turn]|absorb(rep78) vce(robust)" {
    local wgt = substr("`model'", 1, strpos("`model'", "|") - 1)
    local opts = substr("`model'", strpos("`model'", "|") + 1, .)
    quietly ppmlhdfe price weight `wgt', `opts'
    local ref_rss = e(rss)
    local ref_rmse = e(rmse)
    local ref_ic2 = e(ic2)
    local ref_title2 "`e(title2)'"
    quietly estat ic
    matrix ref_ic = r(S)
    quietly cppmlhdfe price weight `wgt', `opts'
    assert_scalar_equal `=e(rss)' `ref_rss' $DEFAULT_SIGFIGS "e(rss): `model'"
    assert_scalar_equal `=e(rmse)' `ref_rmse' $DEFAULT_SIGFIGS "e(rmse): `model'"
    if "`e(title2)'" == "`ref_title2'" test_pass "e(title2): `model'"
    else test_fail "e(title2): `model'" "[`e(title2)'] vs [`ref_title2']"
    if strpos("`model'", "rep78 foreign") | strpos("`model'", "c.mpg") {
        if e(ic2) >= e(ic) & e(ic2) < . test_pass "e(ic2): `model'"
        else test_fail "e(ic2): `model'" "`=e(ic2)'"
    }
    else assert_scalar_equal `=e(ic2)' `ref_ic2' $DEFAULT_SIGFIGS "e(ic2): `model'"
    capture estat ic
    if _rc test_fail "estat ic: `model'" "rc=`=_rc'"
    else {
        matrix cand_ic = r(S)
        assert_matrix_equal cand_ic ref_ic $DEFAULT_SIGFIGS "estat ic: `model'"
    }
    capture `e(footnote)'
    local foot_rc = _rc
    capture estat summarize
    if "`e(footnote)'" != "" & "`e(estat_cmd)'" != "" & !`foot_rc' & !_rc test_pass "e(footnote), e(estat_cmd): `model'"
    else test_fail "e(footnote), e(estat_cmd): `model'" "[`e(footnote)'] [`e(estat_cmd)'] rc=`foot_rc'/`=_rc'"
}

} // end quietly

* (outside quietly: these compare the displayed lines, captured in logs)
* ---------------------------------------------------------------------
* PPML-03..17: replay and its
* options, the header and footnote, messages, e() results, absorb()
* suboptions, partialling and GLM options, tagsep's r2, version/reload and
* predict, each against ppmlhdfe 2.3.3
* ---------------------------------------------------------------------

* The lines a command displays (between markers, in a text log)
capture program drop _pq_lines
program define _pq_lines, rclass
    _ct_loud _pq_lines
    args file cmd
    capture log close _pqlog
    quietly log using `"`file'"', text replace name(_pqlog)
    noisily di "@@BEGIN"
    capture noisily `cmd'
    local rc = _rc
    noisily di "@@END"
    quietly log close _pqlog
    return scalar rc = `rc'
end

* The next line between the markers of an open log that begins with one of
* the words in keep (any line when keep is empty): r(line), r(eof)
capture program drop _pq_next
program define _pq_next, rclass
    args h keep
    while 1 {
        file read `h' line
        if r(eof) | `"`macval(line)'"' == "@@END" {
            return scalar eof = 1
            exit
        }
        local ok = (`"`keep'"' == "")
        local trimmed = strtrim(`"`macval(line)'"')
        foreach p of local keep {
            if strpos(`"`macval(trimmed)'"', `"`p'"') == 1 local ok 1
        }
        if `ok' {
            return local line = strrtrim(`"`macval(line)'"')
            return scalar eof = 0
            exit
        }
    }
end

* Skip an open log to its first marker
capture program drop _pq_start
program define _pq_start
    args h
    while 1 {
        file read `h' line
        if r(eof) | `"`macval(line)'"' == "@@BEGIN" exit
    }
end

* Whether the lines between the markers of two logs are the same (only
* those beginning with a word of keep, when given): r(same), r(n) lines
capture program drop _pq_same
program define _pq_same, rclass
    args f1 f2 keep
    tempname h1 h2
    file open `h1' using `"`f1'"', read text
    file open `h2' using `"`f2'"', read text
    _pq_start `h1'
    _pq_start `h2'
    local same 1
    local n 0
    while 1 {
        _pq_next `h1' `"`keep'"'
        local e1 = r(eof)
        local l1 `"`r(line)'"'
        _pq_next `h2' `"`keep'"'
        local e2 = r(eof)
        local l2 `"`r(line)'"'
        if `e1' & `e2' continue, break
        if `e1' != `e2' | `"`macval(l1)'"' != `"`macval(l2)'"' {
            noisily di as text `"REF: `macval(l1)'"'
            noisily di as text `"CT:  `macval(l2)'"'
            local same 0
            continue, break
        }
        local ++n
    }
    file close `h1'
    file close `h2'
    return scalar same = `same'
    return scalar n = `n'
end

* The number of lines between the markers of a log that contain text
capture program drop _pq_count
program define _pq_count, rclass
    args file text
    tempname h
    file open `h' using `"`file'"', read text
    _pq_start `h'
    local n 0
    while 1 {
        _pq_next `h' ""
        if r(eof) continue, break
        if strpos(`"`r(line)'"', `"`text'"') local ++n
    }
    file close `h'
    return scalar n = `n'
end

* The replays of ppmlhdfe and cppmlhdfe after the same model, with the
* same replay options, show the same lines
capture program drop _pq_replay
program define _pq_replay
    syntax, MODEL(string) NAME(string) [ROPTions(string)]
    tempfile f1 f2
    capture noisily {
        quietly ppmlhdfe `model'
        _pq_lines `"`f1'"' "ppmlhdfe, `roptions'"
        local rc1 = r(rc)
        quietly cppmlhdfe `model'
        _pq_lines `"`f2'"' "cppmlhdfe, `roptions'"
        local rc2 = r(rc)
        _pq_same `"`f1'"' `"`f2'"' ""
        local same = r(same) & r(n) > 0
    }
    if _rc test_fail "`name'" "r(`=_rc')"
    else if `rc1' | `rc2' | !`same' test_fail "`name'" "rc `rc1'/`rc2', same `same'"
    else test_pass "`name'"
end

* The notes and warnings ppmlhdfe and cppmlhdfe print while fitting a model
capture program drop _pq_notes
program define _pq_notes
    syntax, MODEL(string) NAME(string) [NONE]
    tempfile f1 f2
    local keep "(dropped (ReLU (simplex (IRLS warning: (identifying"
    capture noisily {
        _pq_lines `"`f1'"' "ppmlhdfe `model'"
        local rc1 = r(rc)
        _pq_lines `"`f2'"' "cppmlhdfe `model'"
        local rc2 = r(rc)
        _pq_same `"`f1'"' `"`f2'"' `"`keep'"'
        local same = r(same) & (r(n) > 0) == ("`none'" == "")
    }
    if _rc test_fail "`name'" "r(`=_rc')"
    else if `rc1' | `rc2' | !`same' test_fail "`name'" "rc `rc1'/`rc2', same `same'"
    else test_pass "`name'"
end

clear
set seed 12345
set obs 2000
generate id1 = ceil(_n/40)
generate id2 = mod(_n, 20) + 1
generate double x1 = rnormal()
generate double x2 = rnormal()
generate double y = rpoisson(exp(0.3*x1 - 0.2*x2 + 0.1*mod(id1,5)))
replace y = 0 if id1 == 3
generate double yl = y * 1e-8
replace yl = 50 in 1
generate double rrev = x1
generate byte sepx = (id1 == 7 & y == 0)

* PPML-03, PPML-11, PPML-12: replay with header and footnote, and its
* eform, noheader, notable and display options
foreach model in "y x1 x2, absorb(id1 id2)" "y x1 x2, absorb(id1) vce(cluster id2)" ///
    "y x1 x2, absorb(id1) vce(cluster id1 id2)" "y x1 x2" "y x1 x2, absorb(id1##c.x2 id2)" ///
    "y x1 x2 [fw=id2], absorb(id1)" {
    _pq_replay, model(`model') name("PPML-03/11/12 replay: `model'")
}
foreach ropt in eform noheader notable "level(90)" "eform level(80) noheader" {
    _pq_replay, model(y x1 x2, absorb(id1 id2)) roptions(`ropt') name("PPML-03 replay, `ropt'")
}
* irr at estimation shows exp(b), as ppmlhdfe's
_pq_replay, model(y x1 x2, absorb(id1 id2) irr) name("PPML-03 irr shows exp(b)")
capture noisily {
    quietly cppmlhdfe y x1 x2, absorb(id1 id2)
    cppmlhdfe, eform
    confirm matrix r(table)
    assert colsof(r(table)) == 3
}
if _rc test_fail "PPML-03 replay returns r(table)" "r(`=_rc')"
else test_pass "PPML-03 replay returns r(table)"

* PPML-13, PPML-14, PPML-15: e(title2), e(title3), e(N_hdfe) (absorb()
* terms), e(N_hdfe_extended) and e(indepvars) (with _cons), as ppmlhdfe
foreach model in "y x1 x2, absorb(id1 id2)" "y x1 x2, absorb(id1) vce(cluster id2)" ///
    "y x1 x2, absorb(i.id1#i.id2 id1)" "y x1 x2, absorb(id1 id1#c.x2)" "y x1 x2, absorb(id1##c.x2 id2)" ///
    "y x1, absorb(id2##c.(x2) id1)" "y x1 x2" "y i.id2 x1, absorb(id1)" "y x1, absorb(id1 id2)" {
    quietly ppmlhdfe `model'
    local r_title2 `"`e(title2)'"'
    local r_title3 `"`e(title3)'"'
    local r_indep `"`e(indepvars)'"'
    local r_N_hdfe = e(N_hdfe)
    local r_ext = e(N_hdfe_extended)
    quietly cppmlhdfe `model'
    if `"`r_title2'"' == `"`e(title2)'"' & `"`r_title3'"' == `"`e(title3)'"' & ///
        `"`r_indep'"' == `"`e(indepvars)'"' & `r_N_hdfe' == e(N_hdfe) & `r_ext' == e(N_hdfe_extended) ///
        test_pass "PPML-13/14/15 e() names: `model'"
    else test_fail "PPML-13/14/15 e() names: `model'" ///
        `"[`e(title2)'|`e(title3)'|`e(indepvars)'|`=e(N_hdfe)'] vs [`r_title2'|`r_title3'|`r_indep'|`r_N_hdfe']"'
}

* PPML-17 and the notes: dropped singletons, keepsingletons, a low
* standardized outcome, ReLU, simplex and IRLS separation, as ppmlhdfe
foreach model in "y x1 x2, absorb(id1 id2)" "y x1 x2, absorb(id1 id2, keepsingletons)" ///
    "yl x1 x2, absorb(id1 id2)" "y x1 sepx, absorb(id2) separation(mu)" ///
    "y x1 x2, absorb(id1 id2) separation(relu)" "y x1 sepx, absorb(id2) separation(simplex)" ///
    "y x1 sepx, absorb(id2) separation(relu)" ///
    "y x1 x2, absorb(id1 id2) separation(relu) keepsingletons" {
    _pq_notes, model(`model') name("PPML-17 notes: `model'")
}

* verbose(-1), and the HDFE object's verbose(-1), hide them
foreach model in "y x1 x2, absorb(id1 id2, verbose(-1))" "y x1 x2, absorb(id1 id2) verbose(-1)" {
    _pq_notes, model(`model') name("PPML-17 notes: `model'") none
}

* PPML-05: absorb(, maxiterations() verbose()) as ppmlhdfe accepts them;
* PPML-06: prune, condition, rre(), algorithm(), slopemethod() leave the
* estimates as they are; condition posts ppmlhdfe's e(finite_condition)
quietly cppmlhdfe y x1 x2, absorb(id1 id2)
matrix pq_b0 = e(b)
foreach opts in "absorb(id1 id2, maxiterations(500) verbose(0))" "absorb(id1 id2, maxit(500))" ///
    "absorb(id1 id2) condition" "absorb(id1 id2, condition)" "absorb(id1 id2) rre(rrev)" ///
    "absorb(id1 id2) algorithm(cg)" "absorb(id1 id2) slopemethod(foo)" "absorb(id1 id2, algorithm(map))" {
    capture quietly ppmlhdfe y x1 x2, `opts'
    local rc1 = _rc
    local r_fc = e(finite_condition)
    capture quietly cppmlhdfe y x1 x2, `opts'
    local rc2 = _rc
    if !`rc1' & !`rc2' & mreldif(e(b), pq_b0) < 1e-7 & ///
        (e(finite_condition) == `r_fc' | (missing(e(finite_condition)) & missing(`r_fc'))) ///
        test_pass "PPML-05/06 `opts'"
    else test_fail "PPML-05/06 `opts'" "rc `rc1'/`rc2'"
}
* prune is accepted (ppmlhdfe's needs moremata, not installed here)
capture quietly cppmlhdfe y x1 x2, absorb(id1 id2) prune
if !_rc & mreldif(e(b), pq_b0) < 1e-7 test_pass "PPML-06 prune"
else test_fail "PPML-06 prune" "r(`=_rc')"
* condition requires two absorbed effects; precondition and residuals()
* are refused, as by ppmlhdfe (whose codes come from Mata: 3598, 3498)
foreach opts in "absorb(id1) condition" "noabsorb condition" "absorb(id1 id2) precondition" ///
    "absorb(id1 id2) residuals(rr)" "absorb(id1 id2, verbose(6))" "absorb(id1 id2) rre(nosuchvar)" {
    capture quietly ppmlhdfe y x1 x2, `opts'
    local rc1 = _rc
    capture quietly cppmlhdfe y x1 x2, `opts'
    local rc2 = _rc
    if `rc1' & `rc2' & (`rc2' == `rc1' | inlist(`rc1', 3010, 3498, 3598)) test_pass "PPML-06 refused: `opts'"
    else test_fail "PPML-06 refused: `opts'" "rc `rc1'/`rc2'"
}

* PPML-07: acceleration() and transform() values as reghdfe reads them
foreach a in off CG Conj sd stee ai none lsmr steepest_descent {
    capture quietly ppmlhdfe y x1 x2, absorb(id1 id2) acceleration(`a')
    local rc1 = _rc
    capture quietly cppmlhdfe y x1 x2, absorb(id1 id2) acceleration(`a')
    local rc2 = _rc
    if !`rc1' & !`rc2' & mreldif(e(b), pq_b0) < 1e-6 test_pass "PPML-07 acceleration(`a')"
    else test_fail "PPML-07 acceleration(`a')" "rc `rc1'/`rc2'"
}
foreach t in CIM kac sym Symmetric_Kaczmarz cimmino {
    capture quietly ppmlhdfe y x1 x2, absorb(id1 id2) transform(`t')
    local rc1 = _rc
    capture quietly cppmlhdfe y x1 x2, absorb(id1 id2) transform(`t')
    local rc2 = _rc
    if !`rc1' & !`rc2' & mreldif(e(b), pq_b0) < 1e-6 test_pass "PPML-07 transform(`t')"
    else test_fail "PPML-07 transform(`t')" "rc `rc1'/`rc2'"
}
foreach o in "acceleration(bogus)" "transform(bogus)" "transform(rand)" {
    capture quietly ppmlhdfe y x1 x2, absorb(id1 id2) `o'
    local rc1 = _rc
    capture quietly cppmlhdfe y x1 x2, absorb(id1 id2) `o'
    local rc2 = _rc
    if `rc1' & `rc2' & (`rc2' == `rc1' | inlist(`rc1', 3010, 3498, 3598)) test_pass "PPML-07 refused: `o'"
    else test_fail "PPML-07 refused: `o'" "rc `rc1'/`rc2'"
}

* PPML-09: ppmlhdfe's GLM properties, at the top level and in absorb()
foreach prop in "target_inner_tol(1e-10)" "relu_debug(0)" "relu_report_r2(0)" "min_ok(2)" ///
    "standardize_data(1)" "use_exact_partial(1)" "simplex_tol(1e-11)" "mu_tol(1e-7)" {
    capture quietly ppmlhdfe y x1 x2, absorb(id1 id2) `prop'
    local rc1 = _rc
    matrix pq_r = e(b)
    capture quietly cppmlhdfe y x1 x2, absorb(id1 id2) `prop'
    local rc2 = _rc
    matrix pq_c = e(b)
    capture quietly cppmlhdfe y x1 x2, absorb(id1 id2, `prop')
    local rc3 = _rc
    if !`rc1' & !`rc2' & !`rc3' & mreldif(pq_c, pq_r) < 1e-5 & mreldif(e(b), pq_c) == 0 ///
        test_pass "PPML-09 `prop'"
    else test_fail "PPML-09 `prop'" "rc `rc1'/`rc2'/`rc3'"
}
* target_inner_tol() is itolerance()
quietly cppmlhdfe y x1 x2, absorb(id1 id2) itolerance(1e-11)
matrix pq_c = e(b)
quietly cppmlhdfe y x1 x2, absorb(id1 id2) target_inner_tol(1e-11)
if mreldif(e(b), pq_c) == 0 & e(ic2) < . test_pass "PPML-09 target_inner_tol() is itolerance()"
else test_fail "PPML-09 target_inner_tol() is itolerance()" "b differs"
foreach o in "absorb(id1 id2, bogus_prop(1))" "absorb(id1 id2, min_o(2))" "absorb(id1 id2) bogus_prop(1)" {
    capture quietly ppmlhdfe y x1 x2, `o'
    local rc1 = _rc
    capture quietly cppmlhdfe y x1 x2, `o'
    local rc2 = _rc
    if `rc1' & `rc2' == `rc1' test_pass "PPML-09 refused: `o'"
    else test_fail "PPML-09 refused: `o'" "rc `rc1'/`rc2'"
}

* PPML-08: r2 with tagsep() and zvarname() regresses the certificate on the
* model (creghdfe here, reghdfe in ppmlhdfe): R-squared 1
tempfile pq_f1 pq_f2
capture drop pq_sep pq_z
_pq_lines `"`pq_f1'"' "ppmlhdfe y x1 x2, absorb(id1 id2) tagsep(pq_sep) zvarname(pq_z) r2"
local rc1 = r(rc)
local r_r2 = e(r2)
quietly count if pq_sep == 1
local r_nsep = r(N)
capture drop pq_sep pq_z
_pq_lines `"`pq_f2'"' "cppmlhdfe y x1 x2, absorb(id1 id2) tagsep(pq_sep) zvarname(pq_z) r2"
local rc2 = r(rc)
local c_r2 = e(r2)
quietly count if pq_sep == 1
local c_nsep = r(N)
_pq_same `"`pq_f1'"' `"`pq_f2'"' "(identifying (ReLU Verifying"
if !`rc1' & !`rc2' & r(same) & r(n) == 3 & `r_nsep' == `c_nsep' & `c_nsep' > 0 & abs(`c_r2' - 1) < 1e-8 & ///
    abs(`r_r2' - 1) < 1e-8 & "`e(cmd)'" == "creghdfe" test_pass "PPML-08 r2 with tagsep()"
else test_fail "PPML-08 r2 with tagsep()" "rc `rc1'/`rc2' sep `r_nsep'/`c_nsep' r2 `r_r2'/`c_r2'"
capture drop pq_sep pq_z
* relu_report_r2(1) is r2; without zvarname() nothing is regressed
capture drop pq_sep pq_z
capture noisily quietly cppmlhdfe y x1 x2, absorb(id1 id2) tagsep(pq_sep) zvarname(pq_z) relu_report_r2(1)
if !_rc & "`e(cmd)'" == "creghdfe" test_pass "PPML-08 relu_report_r2(1)"
else test_fail "PPML-08 relu_report_r2(1)" "r(`=_rc') `e(cmd)'"
capture drop pq_sep pq_z
ereturn clear
capture quietly cppmlhdfe y x1 x2, absorb(id1 id2) tagsep(pq_sep) r2
if !_rc & "`e(cmd)'" == "" test_pass "PPML-08 r2 without zvarname()"
else test_fail "PPML-08 r2 without zvarname()" "r(`=_rc') `e(cmd)'"
capture drop pq_sep pq_z

* PPML-10: cppmlhdfe, version and cppmlhdfe, reload (standalone)
ereturn clear
_pq_lines `"`pq_f2'"' "cppmlhdfe, version"
local rc_v = r(rc)
_pq_count `"`pq_f2'"' "Required packages installed?"
local pq_which = r(n)
capture quietly cppmlhdfe, reload
local rc_r = _rc
capture quietly cppmlhdfe, version level(90)
local rc_bad = _rc
if !`rc_v' & `pq_which' == 1 & !`rc_r' & `rc_bad' == 301 test_pass "PPML-10 version and reload"
else test_fail "PPML-10 version and reload" "rc `rc_v'/`rc_r'/`rc_bad' which `pq_which'"

* PPML-16: predict's statistics, labels and the default's note, as
* ppmlhdfe_p
local pq_stats "default mu eta xbd xb d response pearson deviance anscombe working scores stdp"
foreach model in "y x1 x2, absorb(id1 id2) d" "y x1 x2" "y x1 x2 if id2 > 3, absorb(id1 id2) d" {
    quietly ppmlhdfe `model'
    local i 0
    foreach stat of local pq_stats {
        local ++i
        local o = cond("`stat'" == "default", "", ", `stat'")
        capture drop pq_r`i'
        * (ppmlhdfe_p's d fails without absorbed effects; cppmlhdfe_p gives 0)
        capture quietly predict pq_r`i' `o'
        local r_rc`i' = _rc
        if !_rc local r_lab`i' : variable label pq_r`i'
    }
    quietly cppmlhdfe `model'
    local fails
    local i 0
    foreach stat of local pq_stats {
        local ++i
        local o = cond("`stat'" == "default", "", ", `stat'")
        capture drop pq_c
        quietly predict pq_c `o'
        if `r_rc`i'' {
            drop pq_c
            continue
        }
        local c_lab : variable label pq_c
        capture assert reldif(pq_r`i', pq_c) < 1e-6 | (missing(pq_r`i') & missing(pq_c))
        if _rc | `"`r_lab`i''"' != `"`c_lab'"' local fails `fails' `stat'
        drop pq_r`i' pq_c
    }
    if "`fails'" == "" test_pass "PPML-16 predict labels and values: `model'"
    else test_fail "PPML-16 predict labels and values: `model'" "`fails'"
    capture drop _ppmlhdfe_d
}
quietly ppmlhdfe y x1 x2, absorb(id1 id2) d(pq_d1)
_pq_lines `"`pq_f1'"' "predict pq_m1"
quietly cppmlhdfe y x1 x2, absorb(id1 id2) d(pq_d2)
_pq_lines `"`pq_f2'"' "predict pq_m2"
_pq_same `"`pq_f1'"' `"`pq_f2'"' ""
if r(same) & r(n) == 1 test_pass "PPML-16 predict's default note"
else test_fail "PPML-16 predict's default note" "lines differ"
capture drop pq_d1 pq_d2 pq_m1 pq_m2

* itolerance() is bounded as ppmlhdfe bounds it
capture noisily {
    ctools_fixture nlswork, clear
    keep in 1/4000
    generate long wage = round(exp(ln_wage) * 10)
    quietly cppmlhdfe wage tenure, absorb(idcode year)
    matrix b0 = e(b)
    quietly cppmlhdfe wage tenure, absorb(idcode year) itolerance(1e-5)
    assert mreldif(e(b), b0) == 0
}
if _rc test_fail "itolerance() is bounded as ppmlhdfe bounds it" "r(`=_rc')"
else test_pass "itolerance() is bounded as ppmlhdfe bounds it"

print_summary "cppmlhdfe"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
