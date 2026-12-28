* creghdfe against reghdfe (ssc install reghdfe): absorb(), vce(), weights,
* the solver and dofadjustments() options, resid, savefe and groupvar. Most
* checks compare the e() scalars, e(b) and e(V) through assert_same_reghdfe.
do "tests/stata/lib/validate_setup.do"

quietly {

noi di as text "Running validation tests for creghdfe..."

* Plugin check
sysuse auto, clear
capture creghdfe price mpg weight, absorb(foreign)
if _rc != 0 {
    test_fail "creghdfe plugin load" "returned error `=_rc'"
    exit 1
}
test_pass "creghdfe plugin loads and runs"

* clear, then seed() and obs(); each name=K in ids() is runiformint(1, K), in
* that order, then x = runiform() and y = x + rnormal()
capture program drop _crh_panel
program define _crh_panel
    syntax, seed(integer) obs(integer) ids(string)
    clear
    set seed `seed'
    set obs `obs'
    foreach spec of local ids {
        gettoken name k : spec, parse("=")
        local k : subinstr local k "=" ""
        gen `name' = runiformint(1, `k')
    }
    gen x = runiform()
    gen y = x + rnormal()
end

* reghdfe's outcome is the answer: the same error code when reghdfe fails,
* otherwise the same estimates (the comparison of assert_same_reghdfe, here
* also for time-series operators)
capture program drop _crh_outcome
program define _crh_outcome
    syntax varlist(min=2 fv ts) [aw fw pw] [if] [in], testname(string) [Absorb(string)]
    local wt
    if "`weight'" != "" local wt [`weight'`exp']
    local aopt
    if `"`absorb'"' != "" local aopt absorb(`absorb')
    capture quietly reghdfe `varlist' `wt' `if' `in', `aopt'
    local rc_ref = _rc
    if `rc_ref' == 0 {
        local ints df_r df_m rank N_clust N_hdfe
        local reals r2 r2_a r2_within rss tss mss F rmse
        global ASE_DIFFS
        preserve
        _ase_fit reghdfe "N `ints' `reals'" `"`testname'"' : ///
            reghdfe `varlist' `wt' `if' `in', `aopt'
        if `failed' exit
        ereturn clear
        _ase_fit creghdfe "N `ints' `reals'" `"`testname'"' : ///
            creghdfe `varlist' `wt' `if' `in', `aopt'
        if `failed' exit
        restore
        _ase_scalars reghdfe creghdfe, minsf($DEFAULT_SIGFIGS) strict exact(N)
        _ase_scalars reghdfe creghdfe, minsf($DEFAULT_SIGFIGS) exact(`ints') sigfigs(`reals')
        _ase_matrix reghdfe_b creghdfe_b $DEFAULT_SIGFIGS b
        _ase_matrix reghdfe_V creghdfe_V $DEFAULT_SIGFIGS V
        _ase_report `"`testname'"' `"`testname'"'
        exit
    }
    capture quietly creghdfe `varlist' `wt' `if' `in', `aopt'
    if _rc == `rc_ref' test_pass "`testname'"
    else test_fail "`testname'" "reghdfe r(`rc_ref'), creghdfe r(`=_rc')"
end

* SECTION 2: Auto dataset - basic FE tests

sysuse auto, clear
assert_same_reghdfe price mpg weight, absorb(foreign) testname("single FE")
assert_same_reghdfe price mpg weight, absorb(foreign rep78) testname("two-way FE")
assert_same_reghdfe price mpg, absorb(foreign) testname("single covariate")
assert_same_reghdfe price mpg weight length, absorb(foreign) testname("three covariates")
assert_same_reghdfe price mpg weight length turn displacement, absorb(foreign) testname("many covariates")

* SECTION 3: VCE options

assert_same_reghdfe price mpg weight, absorb(foreign) vce(robust) testname("vce(robust)")
assert_same_reghdfe price mpg weight, absorb(foreign) vce(cluster foreign) testname("vce(cluster)")
assert_same_reghdfe price mpg weight, absorb(foreign rep78) vce(robust) testname("two-way + robust")
assert_same_reghdfe price mpg weight, absorb(foreign rep78) vce(cluster foreign) testname("two-way + cluster")

* SECTION 4: Weight tests

assert_same_reghdfe price mpg weight [aw=weight], absorb(foreign) testname("aweight")

gen int fw = ceil(mpg/5)
assert_same_reghdfe price mpg weight [fw=fw], absorb(foreign) testname("fweight")

sysuse auto, clear
assert_same_reghdfe price mpg weight [pw=weight], absorb(foreign) testname("pweight")

* SECTION 5: Census dataset

sysuse census, clear
assert_same_reghdfe pop medage, absorb(region) testname("single FE")
assert_same_reghdfe pop medage death, absorb(region) testname("two covariates")
assert_same_reghdfe pop medage death marriage divorce, absorb(region) testname("many covariates")
assert_same_reghdfe pop medage, absorb(region) vce(robust) testname("robust")

* SECTION 6: nlswork panel data

ctools_fixture nlswork, clear
keep in 1/10000
assert_same_reghdfe ln_wage age tenure, absorb(idcode) testname("individual FE")
assert_same_reghdfe ln_wage age tenure, absorb(idcode year) testname("two-way FE")
assert_same_reghdfe ln_wage age tenure ttl_exp, absorb(idcode) testname("three covariates")
assert_same_reghdfe ln_wage age tenure, absorb(idcode) vce(robust) testname("robust")
assert_same_reghdfe ln_wage age tenure, absorb(idcode) vce(cluster idcode) testname("cluster idcode")

* SECTION 7: Large dataset

clear
set seed 12345
set obs 50000
gen id = runiformint(1, 500)
gen year = 2000 + runiformint(0, 10)
gen x1 = runiform()
gen x2 = rnormal()
gen x3 = runiformint(1, 100)
gen y = 2*x1 + 3*x2 - 0.5*x3 + rnormal()

assert_same_reghdfe y x1 x2 x3, absorb(id) testname("50K single FE")

assert_same_reghdfe y x1 x2 x3, absorb(id year) testname("50K two-way FE")

assert_same_reghdfe y x1 x2 x3, absorb(id) vce(robust) testname("50K robust")

* SECTION 8: tolerance/maxiter options

sysuse auto, clear
assert_same_reghdfe price mpg weight, absorb(foreign) copts(tolerance(1e-10)) strict testname("[syntax] tolerance(1e-10)")
assert_same_reghdfe price mpg weight, absorb(foreign) copts(iterate(1000)) strict testname("[syntax] iterate(1000)")

* SECTION 9: resid option

* Compare resid values against reghdfe
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign) resid(reghdfe_resid)
tempvar reghdfe_r
gen double `reghdfe_r' = reghdfe_resid

* Discard a residual left by the reference fit before creating this output.
capture drop _reghdfe_resid
creghdfe price mpg weight, absorb(foreign) resid
assert_var_equal _reghdfe_resid `reghdfe_r' $DEFAULT_SIGFIGS "resid: default name"

* Compare resid2(name) values against reghdfe
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign) resid(reghdfe_resid)
tempvar reghdfe_r
gen double `reghdfe_r' = reghdfe_resid

creghdfe price mpg weight, absorb(foreign) resid2(myresid)
assert_var_equal myresid `reghdfe_r' $DEFAULT_SIGFIGS "resid2(name): custom name"

* SECTION 10: verbose option

sysuse auto, clear
assert_same_reghdfe price mpg weight, absorb(foreign) copts(verbose) testname("verbose option accepted")

* SECTION 11: if/in conditions

* if condition - use assert_same_reghdfe for full comparison (N, coefficients, VCE)
sysuse auto, clear
assert_same_reghdfe price mpg weight if price > 5000, absorb(foreign) testname("if condition")

* in condition - use assert_same_reghdfe for full comparison
assert_same_reghdfe price mpg weight in 1/50, absorb(foreign) testname("in condition")

* SECTION 13: Edge cases - Singletons

* Single observation per FE group (all singletons)
clear
set seed 99
set obs 100
gen id = _n
gen x = runiform()
gen y = x + rnormal()

* With 100 obs and 100 unique IDs, all are singletons: reghdfe stops with r(2001)
_crh_outcome y x, absorb(id) testname("singleton FE handling: as reghdfe")

* Many singletons mixed with valid groups
clear
set seed 101
set obs 1000
gen id = _n
replace id = ceil(_n / 10) in 1/500  // First 500 obs have 50 groups of 10
gen x = runiform()
gen y = x + rnormal()

_crh_outcome y x, absorb(id) testname("mixed singletons/groups: as reghdfe")

* Partial singletons in two-way FE
ctools_fixture nlswork, clear
keep in 1/5000
gen year_singleton = year
replace year_singleton = 1900 + _n if _n <= 100  // Create some singletons

_crh_outcome ln_wage age tenure, absorb(idcode year_singleton) testname("two-way FE with singletons: as reghdfe")

* SECTION 14: Edge cases - High-dimensional FE

* Many FE levels (1000 groups)
clear
set seed 123
set obs 10000
gen id = runiformint(1, 1000)
gen x1 = runiform()
gen x2 = rnormal()
gen y = x1 + x2 + rnormal()

assert_same_reghdfe y x1 x2, absorb(id) testname("many FE levels (1000)")

* Very high-dimensional two-way FE
_crh_panel, seed(124) obs(20000) ids(id1=500 id2=400)

assert_same_reghdfe y x, absorb(id1 id2) testname("high-dim two-way (500x400)")

* Three-way FE
_crh_panel, seed(125) obs(10000) ids(id1=100 id2=50 id3=20)

assert_same_reghdfe y x, absorb(id1 id2 id3) testname("three-way FE (100x50x20)")

* SECTION 15: Edge cases - Unbalanced panels

* Highly unbalanced panel (varying group sizes)
clear
set seed 130
set obs 5000
gen id = .
local obs = 1
forvalues i = 1/100 {
    local group_size = runiformint(5, 100)
    forvalues j = 1/`group_size' {
        if `obs' <= 5000 {
            qui replace id = `i' in `obs'
            local obs = `obs' + 1
        }
    }
}
replace id = runiformint(1, 100) if missing(id)
gen year = runiformint(2000, 2020)
gen x = runiform()
gen y = x + rnormal()

assert_same_reghdfe y x, absorb(id) testname("unbalanced panel (varying group sizes)")

assert_same_reghdfe y x, absorb(id year) testname("unbalanced two-way FE")

* Extreme unbalance: one huge group, many small groups
clear
set seed 131
set obs 10000
gen id = 1 in 1/5000  // First 5000 obs in group 1
replace id = _n - 4999 in 5001/10000  // Each remaining obs in its own group

gen x = runiform()
gen y = x + rnormal()

_crh_outcome y x, absorb(id) testname("extreme unbalance (one huge, many tiny): as reghdfe")

* SECTION 16: Edge cases - Missing values

* Missing values in dependent variable
_crh_panel, seed(140) obs(1000) ids(id=50)
replace y = . if runiform() < 0.1  // 10% missing

assert_same_reghdfe y x, absorb(id) testname("missing in depvar")

* Missing values in independent variable
clear
set seed 141
set obs 1000
gen id = runiformint(1, 50)
gen x = runiform()
replace x = . if runiform() < 0.1
gen y = x + rnormal()

assert_same_reghdfe y x, absorb(id) testname("missing in indepvar")

* Missing values in FE variable
clear
set seed 142
set obs 1000
gen id = runiformint(1, 50)
replace id = . if runiform() < 0.05
gen x = runiform()
gen y = x + rnormal()

assert_same_reghdfe y x, absorb(id) testname("missing in FE var")

* Many missing values (50% missing)
_crh_panel, seed(143) obs(2000) ids(id=100)
replace y = . if runiform() < 0.5

assert_same_reghdfe y x, absorb(id) testname("50% missing")

* SECTION 17: Edge cases - Perfect collinearity

* Collinear regressors - compare against reghdfe
clear
set seed 150
set obs 1000
gen id = runiformint(1, 50)
gen x1 = runiform()
gen x2 = 2 * x1  // Perfectly collinear with x1
gen y = x1 + rnormal()

assert_same_reghdfe y x1 x2, absorb(id) testname("collinear regressors handled (dropped)") ///
    failname("collinear regressors")

* Variable collinear with FE
clear
set seed 151
set obs 1000
gen id = runiformint(1, 50)
gen x = runiform()
gen fe_indicator = id  // This is collinear with the FE
gen y = x + rnormal()

assert_same_reghdfe y x fe_indicator, absorb(id) testname("regressor collinear with FE handled") ///
    failname("regressor collinear with FE")

* SECTION 18: VCE options - comprehensive

* Large clusters
ctools_fixture nlswork, clear
keep in 1/15000
assert_same_reghdfe ln_wage age tenure, absorb(idcode) vce(cluster idcode) testname("large clusters (many)")

* Small clusters
sysuse auto, clear
gen cluster_var = ceil(_n / 10)  // ~7-8 clusters
assert_same_reghdfe price mpg weight, absorb(foreign) vce(cluster cluster_var) testname("small clusters (few)")

* A one-cluster covariance is undefined: reject it explicitly.
sysuse auto, clear
gen single_cluster = 1
capture creghdfe price mpg weight, absorb(foreign) vce(cluster single_cluster)
if _rc == 498 test_pass "single cluster rejected (undefined covariance)"
else test_fail "single cluster rejection" "expected 498, got `=_rc'"

* Robust with weights
sysuse auto, clear
assert_same_reghdfe price mpg weight [aw=weight], absorb(foreign) vce(robust) testname("robust + aweight")

gen fw = ceil(mpg/5)
assert_same_reghdfe price mpg weight [fw=fw], absorb(foreign) vce(robust) testname("robust + fweight")

* Cluster with weights
sysuse auto, clear
assert_same_reghdfe price mpg weight [aw=weight], absorb(foreign) vce(cluster foreign) testname("cluster + aweight")

* SECTION 19: Weight tests - comprehensive

* aweight with panel data
ctools_fixture nlswork, clear
keep in 1/5000
gen aw_var = hours if !missing(hours)
replace aw_var = 40 if missing(aw_var)
assert_same_reghdfe ln_wage age tenure [aw=aw_var], absorb(idcode) testname("aweight panel")

* fweight with various values
sysuse auto, clear
gen fw_varied = ceil(price/1000)
assert_same_reghdfe price mpg weight [fw=fw_varied], absorb(foreign) testname("fweight varied")

* pweight (survey weights)
sysuse auto, clear
gen pw_var = runiform() * 10 + 1
assert_same_reghdfe price mpg weight [pw=pw_var], absorb(foreign) testname("pweight random")

* Large fweights
_crh_panel, seed(160) obs(1000) ids(id=50)
gen fw = runiformint(1, 100)

assert_same_reghdfe y x [fw=fw], absorb(id) testname("large fweights")

* SECTION 20: Covariate variations

* Many covariates
sysuse auto, clear
assert_same_reghdfe price mpg weight length turn displacement headroom trunk, absorb(foreign) testname("8 covariates")

* Covariates with different scales
clear
set seed 170
set obs 2000
gen id = runiformint(1, 100)
gen x_small = runiform() / 1000
gen x_medium = runiform() * 100
gen x_large = runiform() * 1000000
gen y = x_small + x_medium + x_large + rnormal()

assert_same_reghdfe y x_small x_medium x_large, absorb(id) testname("covariates different scales")

* SECTION 21: Additional sysuse/webuse datasets

* Grunfeld panel data
capture ctools_fixture grunfeld, clear
if _rc == 0 {
    assert_same_reghdfe invest mvalue kstock, absorb(company) testname("grunfeld: company FE")
    assert_same_reghdfe invest mvalue kstock, absorb(company year) testname("grunfeld: two-way FE")
    assert_same_reghdfe invest mvalue kstock, absorb(company) vce(robust) testname("grunfeld: robust")
    assert_same_reghdfe invest mvalue kstock, absorb(company) vce(cluster company) testname("grunfeld: cluster company")
}
else {
    test_fail "grunfeld dataset fixture" "required validation fixture could not be loaded"
}

* Pig dataset
capture ctools_fixture pig, clear
if _rc == 0 {
    assert_same_reghdfe weight week, absorb(id) testname("pig: individual FE")
    assert_same_reghdfe weight week, absorb(id) vce(robust) testname("pig: robust")
}
else {
    test_fail "pig dataset fixture" "required validation fixture could not be loaded"
}

* bplong - blood pressure data
capture ctools_fixture bplong, clear
if _rc == 0 {
    assert_same_reghdfe bp when, absorb(patient) testname("bplong: patient FE")
    assert_same_reghdfe bp when sex, absorb(patient) testname("bplong: with sex covariate")
}
else {
    test_fail "bplong dataset fixture" "required validation fixture could not be loaded"
}

* cancer - survival data
capture ctools_fixture cancer, clear
if _rc == 0 {
    gen age_group = ceil(age / 10)
    assert_same_reghdfe studytime age, absorb(drug) testname("cancer: drug FE")
}
else {
    test_fail "cancer dataset fixture" "required validation fixture could not be loaded"
}

* lifeexp - life expectancy
capture ctools_fixture lifeexp, clear
if _rc == 0 {
    assert_same_reghdfe lexp gnppc, absorb(region) testname("lifeexp: region FE")
    assert_same_reghdfe lexp gnppc safewater, absorb(region) testname("lifeexp: two covariates")
}
else {
    test_fail "lifeexp dataset fixture" "required validation fixture could not be loaded"
}

* SECTION 22: Large datasets (50K, 100K)

* 50K observations
clear
set seed 200
set obs 50000
gen id = runiformint(1, 1000)
gen year = runiformint(2000, 2020)
gen x1 = runiform()
gen x2 = rnormal()
gen x3 = runiform() * 100
gen y = 2*x1 + 3*x2 - 0.5*x3 + rnormal()

assert_same_reghdfe y x1 x2 x3, absorb(id) testname("50K obs, single FE")

assert_same_reghdfe y x1 x2 x3, absorb(id year) testname("50K obs, two-way FE")

assert_same_reghdfe y x1 x2 x3, absorb(id) vce(robust) testname("50K obs, robust")

assert_same_reghdfe y x1 x2 x3, absorb(id) vce(cluster id) testname("50K obs, clustered")

* 100K observations
clear
set seed 201
set obs 100000
gen id = runiformint(1, 2000)
gen year = runiformint(2000, 2020)
gen x1 = runiform()
gen x2 = rnormal()
gen y = x1 + x2 + rnormal()

assert_same_reghdfe y x1 x2, absorb(id) testname("100K obs, single FE")

assert_same_reghdfe y x1 x2, absorb(id year) testname("100K obs, two-way FE")

* SECTION 23: Pathological numeric values

* Very small values - compare against reghdfe
clear
set seed 210
set obs 1000
gen id = runiformint(1, 50)
gen x = runiform() / 1e6
gen y = x * 1e6 + rnormal() / 1e6

assert_same_reghdfe y x, absorb(id) testname("very small values")

* Very large values - compare against reghdfe
clear
set seed 211
set obs 1000
gen id = runiformint(1, 50)
gen x = runiform() * 1e9
gen y = x / 1e6 + rnormal() * 1e3

assert_same_reghdfe y x, absorb(id) testname("very large values")

* Mixed scale - compare against reghdfe
clear
set seed 212
set obs 1000
gen id = runiformint(1, 50)
gen x_tiny = runiform() / 1e9
gen x_huge = runiform() * 1e9
gen y = x_tiny * 1e9 + x_huge / 1e9 + rnormal()

assert_same_reghdfe y x_tiny x_huge, absorb(id) testname("mixed scale (tiny and huge)")

* All zeros in X - compare against reghdfe, which omits the regressor and
* reports the constant
clear
set seed 213
set obs 1000
gen id = runiformint(1, 50)
gen x = 0
gen y = rnormal()

assert_same_reghdfe y x, absorb(id) testname("all zeros in X")

* Constant Y - compare against reghdfe
clear
set seed 214
set obs 1000
gen id = runiformint(1, 50)
gen x = runiform()
gen y = 100  // Constant

assert_same_reghdfe y x, absorb(id) testname("constant Y")

* SECTION 24: Sparse FE patterns

* Very sparse two-way FE (many possible cells, few filled)
_crh_panel, seed(220) obs(1000) ids(id1=500 id2=200)

assert_same_reghdfe y x, absorb(id1 id2) testname("sparse two-way (500x200, 1K obs)")

* Nested FE (id2 perfectly nested within id1)
clear
set seed 221
set obs 2000
gen id1 = ceil(_n / 20)  // 100 groups of 20
gen id2 = _n  // Each observation unique
gen x = runiform()
gen y = x + rnormal()

_crh_outcome y x, absorb(id1 id2) testname("nested FE (id2 within id1): as reghdfe")

* SECTION 25: Three-way FE comprehensive

* Three-way FE tests
_crh_panel, seed(230) obs(5000) ids(id1=50 id2=30 id3=20)

assert_same_reghdfe y x, absorb(id1 id2 id3) testname("three-way FE basic")
assert_same_reghdfe y x, absorb(id1 id2 id3) vce(robust) testname("three-way FE robust")
assert_same_reghdfe y x, absorb(id1 id2 id3) vce(cluster id1) testname("three-way FE clustered")

* SECTION 26: Panel data variations from nlswork

* Full nlswork dataset
ctools_fixture nlswork, clear
assert_same_reghdfe ln_wage age tenure ttl_exp, absorb(idcode) testname("nlswork full: individual FE")
assert_same_reghdfe ln_wage age tenure ttl_exp, absorb(idcode year) testname("nlswork full: two-way FE")
assert_same_reghdfe ln_wage age tenure ttl_exp, absorb(idcode) vce(robust) testname("nlswork full: robust")
assert_same_reghdfe ln_wage age tenure ttl_exp, absorb(idcode) vce(cluster idcode) testname("nlswork full: cluster idcode")

* nlswork with industry FE
keep if !missing(ind_code)
assert_same_reghdfe ln_wage age tenure, absorb(ind_code) testname("nlswork: industry FE")
assert_same_reghdfe ln_wage age tenure, absorb(idcode ind_code) testname("nlswork: individual + industry FE")

* SECTION 27: Combinations of options

* Two-way FE + robust + weights
sysuse auto, clear
assert_same_reghdfe price mpg weight [aw=weight], absorb(foreign rep78) vce(robust) testname("two-way + robust + aweight")

* Two-way FE + cluster + weights
ctools_fixture nlswork, clear
keep in 1/5000
gen aw_var = hours if !missing(hours)
replace aw_var = 40 if missing(aw_var)
assert_same_reghdfe ln_wage age tenure [aw=aw_var], absorb(idcode year) vce(cluster idcode) testname("two-way + cluster + aweight")

* if condition + weights
sysuse auto, clear
assert_same_reghdfe price mpg weight [aw=weight] if price > 5000, absorb(foreign) testname("if + aweight")

* in condition + robust
assert_same_reghdfe price mpg weight in 1/50, absorb(foreign) vce(robust) testname("in + robust")

* SECTION 28: Stress tests - extreme cases

* Maximum FE levels that fit in memory
_crh_panel, seed(300) obs(50000) ids(id=10000)

assert_same_reghdfe y x, absorb(id) testname("10K FE levels (50K obs)")

* Many covariates (10)
clear
set seed 301
set obs 5000
gen id = runiformint(1, 100)
forvalues i = 1/10 {
    gen x`i' = runiform()
}
gen y = x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9 + x10 + rnormal()

assert_same_reghdfe y x1 x2 x3 x4 x5 x6 x7 x8 x9 x10, absorb(id) testname("10 covariates")

* Highly imbalanced clusters
clear
set seed 302
set obs 10000
gen cluster_id = 1 in 1/9000  // 90% in cluster 1
replace cluster_id = 2 in 9001/9500  // 5% in cluster 2
replace cluster_id = runiformint(3, 100) in 9501/10000  // 5% spread across 98 clusters
gen id = runiformint(1, 200)
gen x = runiform()
gen y = x + rnormal()

assert_same_reghdfe y x, absorb(id) vce(cluster cluster_id) testname("highly imbalanced clusters")

* SECTION 29: Factor variables (i.varname)

* Basic factor variable tests (auto dataset)
sysuse auto, clear
assert_same_reghdfe price mpg weight i.foreign, absorb(rep78) testname("i.foreign (2 levels)")
assert_same_reghdfe price mpg weight i.rep78, absorb(foreign) testname("i.rep78 (5 levels)")
assert_same_reghdfe price mpg weight i.foreign, absorb(rep78) vce(robust) testname("i.foreign + robust")
assert_same_reghdfe price mpg weight i.rep78, absorb(foreign) vce(cluster foreign) testname("i.rep78 + cluster")
assert_same_reghdfe price c.mpg#i.foreign weight, absorb(rep78) testname("c.mpg#i.foreign interaction")

* Factor variable with panel data
ctools_fixture nlswork, clear
keep in 1/5000
assert_same_reghdfe ln_wage age tenure i.race, absorb(idcode) testname("i.race panel")
assert_same_reghdfe ln_wage age tenure i.race, absorb(idcode year) testname("i.race two-way FE")

* Factor-by-factor interaction (i.var#i.var)
sysuse nlsw88, clear
assert_same_reghdfe wage i.race#i.married age, absorb(industry) testname("i.race#i.married interaction")

* Base level specification and full factorial (auto dataset)
sysuse auto, clear
assert_same_reghdfe price mpg ib3.rep78, absorb(foreign) testname("ib3.rep78 (custom base level)")
assert_same_reghdfe price i.foreign##c.mpg weight, absorb(rep78) testname("i.foreign##c.mpg full factorial")

* Multiple separate factor variables
ctools_fixture nlswork, clear
keep in 1/5000
assert_same_reghdfe ln_wage age i.race i.union, absorb(idcode) testname("i.race i.union (multiple factors)")

* SECTION 30: Time series operators (L., D., F.)
* NOTE: creghdfe does not currently support direct time series operators
* (L., D., F.) in the varlist - these require pre-generation of lagged/
* differenced variables. This section tests the workaround approach.
* Tests verify that creghdfe matches reghdfe when using manually generated
* lag/difference variables instead of time series operators.

* Test with manually created lag variable (workaround for L.)
ctools_fixture grunfeld, clear
xtset company year
gen L_mvalue = L.mvalue
gen L2_mvalue = L2.mvalue
assert_same_reghdfe invest L_mvalue kstock, absorb(company) testname("manual lag (L.mvalue equivalent)")

* Test with multiple manually created lags
assert_same_reghdfe invest L_mvalue L2_mvalue kstock, absorb(company) testname("manual multiple lags (L. L2. equivalent)")

* Test with manually created difference variable (workaround for D.)
ctools_fixture grunfeld, clear
xtset company year
gen D_mvalue = D.mvalue
assert_same_reghdfe invest D_mvalue kstock, absorb(company) testname("manual difference (D.mvalue equivalent)")

* Test with manually created lead variable (workaround for F.)
ctools_fixture grunfeld, clear
xtset company year
gen F_mvalue = F.mvalue
assert_same_reghdfe invest F_mvalue kstock, absorb(company) testname("manual lead (F.mvalue equivalent)")

* Test with manually created lag + two-way FE
ctools_fixture grunfeld, clear
xtset company year
gen L_mvalue = L.mvalue
assert_same_reghdfe invest L_mvalue kstock, absorb(company year) testname("manual lag + two-way FE")

* Test with manually created lag + robust SE
assert_same_reghdfe invest L_mvalue kstock, absorb(company) vce(robust) testname("manual lag + robust")

* Test with manually created lag + clustering
assert_same_reghdfe invest L_mvalue kstock, absorb(company) vce(cluster company) testname("manual lag + cluster")

* nlswork panel with manually created lag
ctools_fixture nlswork, clear
keep in 1/10000
xtset idcode year
gen L_tenure = L.tenure
assert_same_reghdfe ln_wage L_tenure age, absorb(idcode) testname("nlswork manual lag")

* nlswork panel with manually created difference
ctools_fixture nlswork, clear
keep in 1/10000
xtset idcode year
gen D_tenure = D.tenure
assert_same_reghdfe ln_wage D_tenure age, absorb(idcode) testname("nlswork manual difference")

* Direct L. operator error handling - verify behavior matches reghdfe
ctools_fixture grunfeld, clear
xtset company year
_crh_outcome invest L.mvalue kstock, absorb(company) testname("direct L.var: as reghdfe")

* Direct D. operator error handling - verify behavior matches reghdfe
ctools_fixture grunfeld, clear
xtset company year
_crh_outcome invest D.mvalue kstock, absorb(company) testname("direct D.var: as reghdfe")

* Direct F. operator error handling - verify behavior matches reghdfe
ctools_fixture grunfeld, clear
xtset company year
_crh_outcome invest F.mvalue kstock, absorb(company) testname("direct F.var: as reghdfe")

* Lead and lag together
ctools_fixture grunfeld, clear
xtset company year
gen L_mvalue = L.mvalue
gen F_mvalue = F.mvalue
assert_same_reghdfe invest L_mvalue F_mvalue kstock, absorb(company) testname("lead and lag together")

* Time series with factor variables
ctools_fixture grunfeld, clear
xtset company year
gen L_mvalue = L.mvalue
assert_same_reghdfe invest L_mvalue kstock i.company, absorb(year) testname("manual lag + i.company factor")

* SECTION 31: reghdfe-compatible options (groupvar, savefe, dofadjustments)

* Test 1: groupvar() - compare values against reghdfe
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign rep78) groupvar(reghdfe_gvar)
tempvar reghdfe_g
gen double `reghdfe_g' = reghdfe_gvar

creghdfe price mpg weight, absorb(foreign rep78) groupvar(creghdfe_gvar)
assert_var_equal creghdfe_gvar `reghdfe_g' $DEFAULT_SIGFIGS "groupvar: auto two-way FE"

* Test 2: savefe - compare FE values against a precise reference.
* Default reghdfe FE recovery is not accurate to seven significant figures
* on this panel; tighten the reference solver, keeping the comparison threshold.
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign rep78, savefe) resid tolerance(1e-12)
rename __hdfe1__ reghdfe_fe1
rename __hdfe2__ reghdfe_fe2

creghdfe price mpg weight, absorb(foreign rep78, savefe)
assert_var_equal __hdfe1__ reghdfe_fe1 $DEFAULT_SIGFIGS "savefe: FE1 values"
assert_var_equal __hdfe2__ reghdfe_fe2 $DEFAULT_SIGFIGS "savefe: FE2 values"

* Tests 3-5: dofadjustments(), which reghdfe is given as dof()
sysuse auto, clear
foreach dof in none all firstpair {
    assert_same_reghdfe price mpg weight, absorb(foreign rep78) ropts(dof(`dof')) ///
        copts(dofadjustments(`dof')) exact(df_a) ///
        testname("dofadjustments(`dof'): df_a, df_r, b, V match") failname("dofadjustments(`dof')")
}

* Test 6: savefe with panel data - compare values
ctools_fixture nlswork, clear
keep in 1/5000
reghdfe ln_wage age tenure, absorb(idcode year, savefe) resid tolerance(1e-12)
rename __hdfe1__ reghdfe_fe1
rename __hdfe2__ reghdfe_fe2

creghdfe ln_wage age tenure, absorb(idcode year, savefe)
assert_var_equal __hdfe1__ reghdfe_fe1 $DEFAULT_SIGFIGS "savefe: nlswork FE1"
assert_var_equal __hdfe2__ reghdfe_fe2 $DEFAULT_SIGFIGS "savefe: nlswork FE2"

* Test 7: groupvar with panel data
ctools_fixture nlswork, clear
keep in 1/5000
reghdfe ln_wage age tenure, absorb(idcode year) groupvar(reghdfe_gvar)
tempvar reghdfe_g
gen double `reghdfe_g' = reghdfe_gvar

creghdfe ln_wage age tenure, absorb(idcode year) groupvar(creghdfe_gvar)
assert_var_equal creghdfe_gvar `reghdfe_g' $DEFAULT_SIGFIGS "groupvar: nlswork panel"

* SECTION 32: Residual value comparison
* Compare actual residual VALUES between reghdfe and creghdfe, not just
* check that the variable is created.

* Compare residual values on auto dataset
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign) resid(reghdfe_resid)
tempvar reghdfe_r
gen double `reghdfe_r' = reghdfe_resid
local reghdfe_N = e(N)

creghdfe price mpg weight, absorb(foreign) resid2(creghdfe_resid)
local creghdfe_N = e(N)

if `reghdfe_N' == `creghdfe_N' {
    assert_var_equal creghdfe_resid `reghdfe_r' $DEFAULT_SIGFIGS "resid values: auto single FE"
}
else {
    test_fail "resid values: auto single FE" "N differs"
}

* Residual values with two-way FE
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign rep78) resid(reghdfe_resid)
tempvar reghdfe_r
gen double `reghdfe_r' = reghdfe_resid

creghdfe price mpg weight, absorb(foreign rep78) resid2(creghdfe_resid)
assert_var_equal creghdfe_resid `reghdfe_r' $DEFAULT_SIGFIGS "resid values: auto two-way FE"

* Residual values with robust SE
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign) resid(reghdfe_resid) vce(robust)
tempvar reghdfe_r
gen double `reghdfe_r' = reghdfe_resid

creghdfe price mpg weight, absorb(foreign) resid2(creghdfe_resid) vce(robust)
assert_var_equal creghdfe_resid `reghdfe_r' $DEFAULT_SIGFIGS "resid values: robust"

* Residual values with weights
sysuse auto, clear
reghdfe price mpg weight [aw=weight], absorb(foreign) resid(reghdfe_resid)
tempvar reghdfe_r
gen double `reghdfe_r' = reghdfe_resid

creghdfe price mpg weight [aw=weight], absorb(foreign) resid2(creghdfe_resid)
assert_var_equal creghdfe_resid `reghdfe_r' $DEFAULT_SIGFIGS "resid values: aweight"

* Residual values with panel data
ctools_fixture nlswork, clear
keep in 1/5000
reghdfe ln_wage age tenure, absorb(idcode) resid(reghdfe_resid)
tempvar reghdfe_r
gen double `reghdfe_r' = reghdfe_resid

creghdfe ln_wage age tenure, absorb(idcode) resid2(creghdfe_resid)
assert_var_equal creghdfe_resid `reghdfe_r' $DEFAULT_SIGFIGS "resid values: nlswork panel"

* Residuals with residuals() alias (reghdfe compatibility)
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign) resid(reghdfe_resid)
tempvar reghdfe_r
gen double `reghdfe_r' = reghdfe_resid

creghdfe price mpg weight, absorb(foreign) residuals(creghdfe_resid)
assert_var_equal creghdfe_resid `reghdfe_r' $DEFAULT_SIGFIGS "resid values: residuals() alias"

* SECTION 33: String cluster variables
* Test clustering on string variables - creghdfe should auto-convert
* string cluster variables to numeric internally.

* Basic string cluster variable
sysuse auto, clear
decode foreign, gen(foreign_str)
assert_same_reghdfe price mpg weight, absorb(rep78) ropts(vce(cluster foreign)) ///
    copts(vce(cluster foreign_str)) testname("string cluster variable")

* String cluster with panel data
sysuse nlsw88, clear
assert_same_reghdfe wage tenure hours age, absorb(industry) vce(cluster occupation) testname("nlsw88: cluster on occupation")

* SECTION 34: Quad precision option
* Test that the quad option produces correct results (should still match
* reghdfe to 7 sigfigs, but with potentially better internal precision).

sysuse auto, clear
assert_same_reghdfe price mpg weight, absorb(foreign) copts(quad) testname("quad precision: auto basic")

* Quad with two-way FE
assert_same_reghdfe price mpg weight, absorb(foreign rep78) copts(quad) testname("quad precision: two-way FE")

* Quad with large dataset (where precision matters most)
clear
set seed 340
set obs 50000
gen id = runiformint(1, 1000)
gen x1 = runiform() * 1e6
gen x2 = rnormal() * 1e-3
gen y = x1 / 1e6 + x2 * 1e3 + rnormal()
assert_same_reghdfe y x1 x2, absorb(id) copts(quad) testname("quad precision: 50K mixed scales")

* SECTION 35: Threads option
* Test that specifying different thread counts produces correct results.

clear
set seed 350
set obs 10000
gen id = runiformint(1, 200)
gen x1 = runiform()
gen x2 = rnormal()
gen y = x1 + x2 + rnormal()

foreach n in 1 2 {
    assert_same_reghdfe y x1 x2, absorb(id) copts(threads(`n')) testname("threads(`n') vs reghdfe")
}

* SECTION 36: Postestimation - predict
* Test predict command after creghdfe estimation.

* predict xb - compare against reghdfe
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign)
predict double reghdfe_xb, xb
tempvar reghdfe_xbt
gen double `reghdfe_xbt' = reghdfe_xb

creghdfe price mpg weight, absorb(foreign)
predict double creghdfe_xb, xb
assert_var_equal creghdfe_xb `reghdfe_xbt' $DEFAULT_SIGFIGS "predict xb"

* predict residuals - compare against reghdfe
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign) resid
predict double reghdfe_resid_hat, residuals
tempvar reghdfe_rh
gen double `reghdfe_rh' = reghdfe_resid_hat

* Discard a residual left by the reference fit before creating this output.
capture drop _reghdfe_resid
creghdfe price mpg weight, absorb(foreign) resid
predict double creghdfe_resid_hat, residuals
assert_var_equal creghdfe_resid_hat `reghdfe_rh' $DEFAULT_SIGFIGS "predict residuals"

* predict xbd (xb + FE) - compare against reghdfe
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign) resid
predict double reghdfe_xbd_hat, xbd
tempvar reghdfe_xbd
gen double `reghdfe_xbd' = reghdfe_xbd_hat

* Discard a residual left by the reference fit before creating this output.
capture drop _reghdfe_resid
creghdfe price mpg weight, absorb(foreign) resid
predict double creghdfe_xbd_hat, xbd
assert_var_equal creghdfe_xbd_hat `reghdfe_xbd' $DEFAULT_SIGFIGS "predict xbd"

* predict xb after two-way FE - compare against reghdfe
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign rep78)
predict double reghdfe_xb2, xb
tempvar reghdfe_xb2t
gen double `reghdfe_xb2t' = reghdfe_xb2

creghdfe price mpg weight, absorb(foreign rep78)
predict double creghdfe_xb2, xb
assert_var_equal creghdfe_xb2 `reghdfe_xb2t' $DEFAULT_SIGFIGS "predict xb: two-way FE"

* predict xb after robust - compare against reghdfe
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign) vce(robust)
predict double reghdfe_xb_rob, xb
tempvar reghdfe_xb_robt
gen double `reghdfe_xb_robt' = reghdfe_xb_rob

creghdfe price mpg weight, absorb(foreign) vce(robust)
predict double creghdfe_xb_rob, xb
assert_var_equal creghdfe_xb_rob `reghdfe_xb_robt' $DEFAULT_SIGFIGS "predict xb: robust"

* SECTION 37: e(sample) validation
* Verify that e(sample) correctly marks the estimation sample.

* e(sample) should match reghdfe
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign)
gen byte reghdfe_sample = e(sample)

creghdfe price mpg weight, absorb(foreign)
gen byte creghdfe_sample = e(sample)

quietly count if reghdfe_sample != creghdfe_sample
local n_diff = r(N)
if `n_diff' == 0 test_pass "e(sample): matches reghdfe (auto)"
else test_fail "e(sample)" "`n_diff' observations differ"

* e(sample) with missing values
_crh_panel, seed(370) obs(1000) ids(id=50)
replace y = . if runiform() < 0.1
replace x = . if runiform() < 0.05

reghdfe y x, absorb(id)
gen byte reghdfe_sample = e(sample)

creghdfe y x, absorb(id)
gen byte creghdfe_sample = e(sample)

quietly count if reghdfe_sample != creghdfe_sample
local n_diff = r(N)
if `n_diff' == 0 test_pass "e(sample): matches with missing values"
else test_fail "e(sample) with missings" "`n_diff' observations differ"

* e(sample) with if condition
sysuse auto, clear
reghdfe price mpg weight if foreign == 0, absorb(rep78)
gen byte reghdfe_sample = e(sample)

creghdfe price mpg weight if foreign == 0, absorb(rep78)
gen byte creghdfe_sample = e(sample)

quietly count if reghdfe_sample != creghdfe_sample
local n_diff = r(N)
if `n_diff' == 0 test_pass "e(sample): matches with if condition"
else test_fail "e(sample) with if" "`n_diff' observations differ"

* e(sample) with singletons dropped
* One effect, with exactly the first 50 observations singletons.
clear
set seed 371
set obs 2000
gen id = runiformint(1, 100)
* Create some singletons
replace id = 1000 + _n if _n <= 50
gen x = runiform()
gen y = x + rnormal()

reghdfe y x, absorb(id)
local reghdfe_N = e(N)
local reghdfe_singletons = e(num_singletons)
gen byte ref_sample = e(sample)

creghdfe y x, absorb(id)
local creghdfe_N = e(N)
local creghdfe_singletons = e(num_singletons)

capture program drop _hdfe_singleton_mask
program define _hdfe_singleton_mask
    args mask
    assert `mask' == ref_sample & ref_sample == (_n>50)
end
capture _hdfe_singleton_mask e(sample)
if !_rc & `reghdfe_N' == `creghdfe_N' & `reghdfe_singletons' == `creghdfe_singletons' test_pass "e(sample) with singletons: N=`reghdfe_N' singletons=`reghdfe_singletons'"
else test_fail "e(sample) with singletons" "N: `reghdfe_N'/`creghdfe_N' singletons: `reghdfe_singletons'/`creghdfe_singletons'"
gen byte swapped = cond(inlist(_n,1,100), !ref_sample, ref_sample)
capture _hdfe_singleton_mask swapped
if _rc == 9 test_pass "singleton check rejects a row swap preserving N"
else test_fail "singleton check" "missed rows 1 and 100"

* SECTION 38: Singleton count comparison
* Compare e(num_singletons) between reghdfe and creghdfe.

* Known singleton scenario
clear
set seed 380
set obs 2000
gen id = _n
replace id = ceil(_n / 10) in 1/1000  // First 1000 obs: 100 groups of 10
* Remaining 1000 obs: each is a singleton
gen x = runiform()
gen y = x + rnormal()

capture reghdfe y x, absorb(id)
if _rc == 0 {
    local reghdfe_singletons = e(num_singletons)
    local reghdfe_N = e(N)

    capture creghdfe y x, absorb(id)
    if _rc == 0 {
        local creghdfe_singletons = e(num_singletons)
        local creghdfe_N = e(N)

        if `reghdfe_singletons' == `creghdfe_singletons' test_pass "singleton count: `reghdfe_singletons' singletons"
        else test_fail "singleton count" "reghdfe=`reghdfe_singletons' vs creghdfe=`creghdfe_singletons'"

        if `reghdfe_N' == `creghdfe_N' test_pass "N after singleton removal: `reghdfe_N'"
        else test_fail "N after singletons" "reghdfe=`reghdfe_N' vs creghdfe=`creghdfe_N'"
    }
    else {
        test_fail "singleton count: creghdfe" "unexpected estimation failure (rc=`=_rc')"
    }
}
else {
    test_fail "singleton count: reference" "unexpected estimation failure (rc=`=_rc')"
}

* Two-way FE singleton detection
clear
set seed 381
set obs 5000
gen id1 = runiformint(1, 100)
gen id2 = runiformint(1, 50)
* Add some guaranteed singletons in the id1 dimension
replace id1 = 10000 + _n if _n <= 100
gen x = runiform()
gen y = x + rnormal()

capture reghdfe y x, absorb(id1 id2)
if _rc == 0 {
    local reghdfe_singletons = e(num_singletons)

    capture creghdfe y x, absorb(id1 id2)
    if _rc == 0 {
        local creghdfe_singletons = e(num_singletons)
        if `reghdfe_singletons' == `creghdfe_singletons' test_pass "two-way FE singleton count: `reghdfe_singletons'"
        else test_fail "two-way FE singleton count" "reghdfe=`reghdfe_singletons' vs creghdfe=`creghdfe_singletons'"
    }
    else {
        test_fail "two-way singleton: creghdfe" "unexpected estimation failure (rc=`=_rc')"
    }
}
else {
    test_fail "two-way singleton: reference" "unexpected estimation failure (rc=`=_rc')"
}

* No singletons - compare singleton count AND all regression output
_crh_panel, seed(382) obs(5000) ids(id=100)

assert_same_reghdfe y x, absorb(id) testname("no singletons: full comparison")

* SECTION 39: DOF adjustments comparison vs reghdfe
* Compare degrees of freedom calculations across different dof settings.

* Two-way FE on grunfeld under three settings. The pass names carry e(df_r).
foreach dof in none pairwise firstpair {
    ctools_fixture grunfeld, clear
    _ase_fit reghdfe "df_r" "dof(`dof')" : ///
        reghdfe invest mvalue kstock, absorb(company year) dofadjustments(`dof')
    if `failed' continue
    _ase_fit creghdfe "df_r" "dof(`dof')" : ///
        creghdfe invest mvalue kstock, absorb(company year) dofadjustments(`dof')
    if `failed' continue
    local r $ASE_reghdfe_df_r
    _ase_scalars reghdfe creghdfe, minsf($DEFAULT_SIGFIGS) strict exact(df_r)
    local name "dof(`dof'): df_r, b, V match (`r')"
    _ase_matrix reghdfe_b creghdfe_b $DEFAULT_SIGFIGS b
    _ase_matrix reghdfe_V creghdfe_V $DEFAULT_SIGFIGS V
    _ase_report "`name'" "dof(`dof')"
}

* DOF adjustments with larger synthetic data
_crh_panel, seed(390) obs(10000) ids(id1=200 id2=100)
assert_same_reghdfe y x, absorb(id1 id2) opts(dofadjustments(all)) exact(df_a) ///
    testname("dof(all) synthetic: df_r, df_a, b, V match") failname("dof(all) synthetic")

* DOF with nlswork panel
ctools_fixture nlswork, clear
keep in 1/10000
assert_same_reghdfe ln_wage age tenure, absorb(idcode year) opts(dofadjustments(pairwise)) ///
    testname("dof(pairwise) nlswork: df_r, b, V match") failname("dof(pairwise) nlswork")

* SECTION 40: No absorb option (OLS with constant absorbed)
* Test that creghdfe works without absorb(), matching reghdfe behavior.
* Without absorb, creghdfe should absorb only the constant (df_a=1).

sysuse auto, clear
assert_same_reghdfe price mpg weight, testname("no absorb: basic OLS")
assert_same_reghdfe price mpg weight, vce(robust) testname("no absorb: robust")
assert_same_reghdfe price mpg weight, vce(cluster foreign) testname("no absorb: cluster")
assert_same_reghdfe price mpg weight [aw=weight], testname("no absorb: aweight")
assert_same_reghdfe price mpg weight length turn displacement headroom trunk, ///
    testname("no absorb: many covariates")

* SECTION 41: Cluster variable same as FE variable
* Common econometric pattern: absorb individual FE, cluster at individual level.

* Two-way FE, cluster on one of the FE vars (absorb(idcode) with
* vce(cluster idcode) is "cluster idcode" in section 6)
ctools_fixture nlswork, clear
keep in 1/10000
assert_same_reghdfe ln_wage age tenure, absorb(idcode year) vce(cluster idcode) testname("two-way FE, cluster on idcode")

assert_same_reghdfe ln_wage age tenure, absorb(idcode year) vce(cluster year) testname("two-way FE, cluster on year")

* Grunfeld: two-way FE, cluster on year
ctools_fixture grunfeld, clear
assert_same_reghdfe invest mvalue kstock, absorb(company year) vce(cluster year) testname("grunfeld: two-way cluster=year")

* SECTION 42: Weight + VCE comprehensive combinations
* Test all combinations of weight types with VCE options.

* pweight + cluster (pweight implies robust, clustering overrides)
sysuse auto, clear
gen pw_var = weight / 100
assert_same_reghdfe price mpg length [pw=pw_var], absorb(foreign) vce(cluster foreign) testname("pweight + cluster")

* fweight + cluster
sysuse auto, clear
gen int fw = ceil(mpg / 5)
assert_same_reghdfe price mpg weight [fw=fw], absorb(foreign) vce(cluster foreign) testname("fweight + cluster")

* aweight + robust + two-way FE
ctools_fixture grunfeld, clear
gen aw_var = abs(mvalue) / 100
assert_same_reghdfe invest mvalue kstock [aw=aw_var], absorb(company year) vce(robust) testname("aweight + robust + two-way")

* pweight + two-way FE (pweight implies robust)
ctools_fixture grunfeld, clear
gen pw_var = abs(mvalue) / 100 + 1
assert_same_reghdfe invest mvalue kstock [pw=pw_var], absorb(company year) testname("pweight + two-way FE")

* fweight + robust + panel (synthetic to avoid singleton differences)
clear
set seed 4750
set obs 5000
gen id = runiformint(1, 100)
gen x1 = runiform()
gen x2 = rnormal()
gen y = x1 + x2 + rnormal()
gen int fw = runiformint(1, 5)

assert_same_reghdfe y x1 x2 [fw=fw], absorb(id) vce(robust) testname("fweight + robust + panel")

* aweight + cluster + panel
ctools_fixture nlswork, clear
keep in 1/5000
gen aw_var = hours if !missing(hours)
replace aw_var = 40 if missing(aw_var)
assert_same_reghdfe ln_wage age tenure [aw=aw_var], absorb(idcode) vce(cluster idcode) testname("aweight + cluster + panel")

* SECTION 43: Factor variables with weights

* i.foreign with aweight
sysuse auto, clear
assert_same_reghdfe price mpg i.foreign [aw=weight], absorb(rep78) testname("i.foreign + aweight")

* i.rep78 with fweight
gen int fw = ceil(mpg / 5)
assert_same_reghdfe price mpg i.rep78 [fw=fw], absorb(foreign) testname("i.rep78 + fweight")

* Interaction + pweight + robust
sysuse auto, clear
gen pw_var = weight / 100
assert_same_reghdfe price c.mpg#i.foreign weight [pw=pw_var], absorb(rep78) vce(robust) testname("interaction + pweight + robust")

* SECTION 44: Factor variables with if/in

* i.foreign with if condition
sysuse auto, clear
assert_same_reghdfe price mpg weight i.foreign if price > 5000, absorb(rep78) testname("i.foreign + if condition")

* i.rep78 with in condition
assert_same_reghdfe price mpg i.rep78 in 1/50, absorb(foreign) testname("i.rep78 + in condition")

* Factor + if + cluster
assert_same_reghdfe price mpg i.rep78 if foreign == 0, absorb(turn) vce(cluster turn) testname("factor + if + cluster")

* SECTION 45: Complex factor variable specifications

* i.var1##i.var2 full factorial of two factors
sysuse nlsw88, clear
assert_same_reghdfe wage i.race##i.married, absorb(industry) testname("i.race##i.married full factorial")

* c.var##i.var (continuous x factor full factorial)
sysuse auto, clear
assert_same_reghdfe price c.weight##i.foreign, absorb(rep78) testname("c.weight##i.foreign")

* ibn.var (no base level)
assert_same_reghdfe price mpg ibn.foreign, absorb(rep78) testname("ibn.foreign (no base)")

* Multiple continuous-by-factor interactions
assert_same_reghdfe price c.mpg#i.foreign c.weight#i.foreign, absorb(rep78) testname("multiple c.var#i.var interactions")

* Factor with panel data and two-way FE
ctools_fixture nlswork, clear
keep in 1/5000
keep if !missing(union)
assert_same_reghdfe ln_wage age i.union c.tenure#i.union, absorb(idcode year) testname("factor + interaction + two-way FE panel")

* SECTION 46: Convergence edge cases
* Test behavior under different tolerance and iteration settings.

* Very tight tolerance
sysuse auto, clear
assert_same_reghdfe price mpg weight, absorb(foreign rep78) copts(tolerance(1e-14)) testname("tolerance(1e-14)")

* Loose tolerance
assert_same_reghdfe price mpg weight, absorb(foreign rep78) copts(tolerance(1e-4)) minsf(4) ///
    testname("tolerance(1e-4) (relaxed comparison)") failname("tolerance(1e-4)")

* Very tight tolerance with large data
_crh_panel, seed(460) obs(20000) ids(id1=200 id2=100)
assert_same_reghdfe y x, absorb(id1 id2) opts(tolerance(1e-12)) ///
    testname("tight tolerance(1e-12) large data") failname("tight tolerance large data")

* iterate(1) - force early termination
sysuse auto, clear
capture creghdfe price mpg weight, absorb(foreign rep78) iterate(1)
if _rc == 430 test_pass "iterate(1): reports non-convergence"
else test_fail "iterate(1)" "expected non-convergence r(430), got r(`=_rc')"

* iterate(5) - very few iterations
_crh_panel, seed(461) obs(5000) ids(id1=100 id2=50)
assert_same_reghdfe y x, absorb(id1 id2) copts(iterate(5)) strict ///
    testname("iterate(5): converged estimates match reference")

* Nostandardize with tight tolerance
sysuse auto, clear
assert_same_reghdfe price mpg weight, absorb(foreign rep78) copts(nostandardize) ///
    testname("nostandardize: matches reghdfe") failname("nostandardize")

* SECTION 47: Four-way and higher-dimensional FE
* Test models with 4+ absorbed fixed effects.

* Four-way FE
_crh_panel, seed(470) obs(20000) ids(id1=50 id2=30 id3=20 id4=10)

assert_same_reghdfe y x, absorb(id1 id2 id3 id4) testname("four-way FE")

* Four-way FE with robust
_crh_panel, seed(471) obs(20000) ids(id1=50 id2=30 id3=20 id4=10)

assert_same_reghdfe y x, absorb(id1 id2 id3 id4) vce(robust) testname("four-way FE + robust")

* Four-way FE with clustering
_crh_panel, seed(472) obs(20000) ids(id1=50 id2=30 id3=20 id4=10)

assert_same_reghdfe y x, absorb(id1 id2 id3 id4) vce(cluster id1) testname("four-way FE + cluster")

* SECTION 48: Sequential runs (ensure clean state)
* Test that running creghdfe multiple times doesn't contaminate results.

* Run on auto, then census, verify results don't leak
sysuse auto, clear
creghdfe price mpg weight, absorb(foreign)
local auto_N = e(N)
local auto_r2 = e(r2)
matrix auto_b = e(b)

sysuse census, clear
creghdfe pop medage, absorb(region)
local census_N = e(N)
local census_r2 = e(r2)

* Verify census results don't have auto values
if `census_N' != `auto_N' test_pass "sequential runs: N differs correctly"
else test_fail "sequential runs" "N same across different datasets (suspicious)"

* Run same regression twice, verify identical results
sysuse auto, clear
creghdfe price mpg weight, absorb(foreign)
local r2_run1 = e(r2)
matrix b_run1 = e(b)
matrix V_run1 = e(V)

sysuse auto, clear
creghdfe price mpg weight, absorb(foreign)
local r2_run2 = e(r2)
matrix b_run2 = e(b)
matrix V_run2 = e(V)

sigfigs `r2_run1' `r2_run2'
local sf = r(sigfigs)
matrix_min_sigfigs b_run1 b_run2
local sf_b = r(min_sigfigs)
matrix_min_sigfigs V_run1 V_run2
local sf_V = r(min_sigfigs)
if `sf' >= 14 & `sf_b' >= 14 & `sf_V' >= 14 {
    test_pass "identical results on repeated runs"
}
else {
    local sf_fmt : display %4.1f `sf'
    local sf_b_fmt : display %4.1f `sf_b'
    local sf_V_fmt : display %4.1f `sf_V'
    test_fail "repeated runs" "r2 sigfigs=`sf_fmt', b sigfigs=`sf_b_fmt', V sigfigs=`sf_V_fmt'"
}

* SECTION 49: R-squared and fit statistics validation
* Detailed comparison of all R-squared variants and fit statistics.

sysuse auto, clear
assert_same_reghdfe price mpg weight length, absorb(foreign rep78) testname("fit statistics: all R² and F")

gen cluster_var = ceil(_n / 5)
assert_same_reghdfe price mpg weight, absorb(foreign) vce(cluster cluster_var) testname("F-statistic (cluster)")

* SECTION 51: Additional dataset patterns
* Test on more varied synthetic data patterns.

* Binary dependent variable
clear
set seed 510
set obs 5000
gen id = runiformint(1, 100)
gen x1 = runiform()
gen x2 = rnormal()
gen y = (x1 + x2 + rnormal() > 0)

assert_same_reghdfe y x1 x2, absorb(id) testname("binary depvar")
assert_same_reghdfe y x1 x2, absorb(id) vce(robust) testname("binary depvar + robust")

* Count-like dependent variable
clear
set seed 511
set obs 5000
gen id = runiformint(1, 100)
gen x = runiform()
gen y = ceil(exp(x + rnormal()))

assert_same_reghdfe y x, absorb(id) testname("count depvar")

* Negative dependent variable values
clear
set seed 512
set obs 5000
gen id = runiformint(1, 100)
gen x = rnormal()
gen y = -100 + 5*x + rnormal() * 50

assert_same_reghdfe y x, absorb(id) testname("negative depvar")

* Highly correlated regressors (near multicollinearity)
clear
set seed 513
set obs 5000
gen id = runiformint(1, 100)
gen x1 = runiform()
gen x2 = x1 + rnormal() * 0.01  // Very highly correlated with x1
gen y = x1 + x2 + rnormal()

assert_same_reghdfe y x1 x2, absorb(id) testname("near multicollinearity")

* Balanced panel
clear
set seed 514
set obs 5000
gen id = ceil(_n / 50)  // 100 units, 50 periods each
gen time = mod(_n - 1, 50) + 1
gen x = runiform()
gen y = x + rnormal()

assert_same_reghdfe y x, absorb(id) testname("balanced panel single FE")
assert_same_reghdfe y x, absorb(id time) testname("balanced panel two-way FE")

* Unbalanced panel with gaps
clear
set seed 515
set obs 5000
gen id = runiformint(1, 200)
gen time = runiformint(1, 30)
* Create gaps by dropping observations
gen keep = runiform() > 0.3
keep if keep
drop keep
gen x = runiform()
gen y = x + rnormal()

assert_same_reghdfe y x, absorb(id time) testname("unbalanced panel with gaps")

* Very few observations
sysuse auto, clear
keep in 1/20
assert_same_reghdfe price mpg weight, absorb(foreign) testname("small sample (N=20)")

* Large number of regressors relative to observations
clear
set seed 516
set obs 500
gen id = runiformint(1, 20)
forvalues i = 1/15 {
    gen x`i' = runiform()
}
gen y = x1 + x2 + x3 + rnormal()

assert_same_reghdfe y x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15, absorb(id) testname("15 covariates (K=15)")

* SECTION 52: nlsw88 dataset tests
* Additional tests using the nlsw88 dataset (different from nlswork).

sysuse nlsw88, clear
assert_same_reghdfe wage tenure hours age, absorb(industry) testname("nlsw88: industry FE")

assert_same_reghdfe wage tenure hours age, absorb(occupation) testname("nlsw88: occupation FE")

assert_same_reghdfe wage tenure hours age, absorb(industry occupation) testname("nlsw88: two-way FE")

assert_same_reghdfe wage tenure hours age, absorb(industry) vce(robust) testname("nlsw88: robust")

assert_same_reghdfe wage tenure hours, absorb(industry occupation) vce(cluster industry) testname("nlsw88: two-way + cluster")

assert_same_reghdfe wage tenure hours age grade, absorb(industry) testname("nlsw88: many covariates")

assert_same_reghdfe wage tenure hours if married == 1, absorb(industry) testname("nlsw88: if married")

assert_same_reghdfe wage tenure hours if race == 1, absorb(industry occupation) testname("nlsw88: if race==1 two-way")

* SECTION 53: Cluster with multi-way FE and weights
* Comprehensive tests of the most complex option combinations.

* Three-way FE + robust + aweight
_crh_panel, seed(530) obs(10000) ids(id1=50 id2=30 id3=20)
gen aw_var = runiform() * 10 + 1

assert_same_reghdfe y x [aw=aw_var], absorb(id1 id2 id3) vce(robust) testname("three-way + robust + aweight")

* Two-way FE + cluster + fweight
_crh_panel, seed(531) obs(5000) ids(id1=100 id2=50 cluster_var=30)
gen int fw = runiformint(1, 5)

assert_same_reghdfe y x [fw=fw], absorb(id1 id2) vce(cluster cluster_var) testname("two-way + cluster + fweight")

* if + in combined with FE and VCE
sysuse auto, clear
assert_same_reghdfe price mpg weight in 10/60 if mpg > 15, absorb(foreign) vce(robust) testname("if + in + robust")

* Factor + weight + cluster + two-way FE
sysuse nlsw88, clear
gen pw_var = wage / 10 + 1
assert_same_reghdfe wage tenure i.race age [pw=pw_var], absorb(industry occupation) vce(cluster industry) testname("factor + pweight + cluster + two-way FE")

* SECTION 54: e() macro validation
* Verify stored macros in e() match between reghdfe and creghdfe.

* Each macro and count against reghdfe's on the same model (e(cmd) is the
* command's own name)
capture program drop _crh_emacro
program define _crh_emacro
    syntax, model(string asis) item(string) want(string) testname(string) [Scalar]
    quietly reghdfe `model'
    if "`scalar'" != "" local ref = e(`item')
    else local ref `"`e(`item')'"'
    quietly creghdfe `model'
    if "`scalar'" != "" local got = e(`item')
    else local got `"`e(`item')'"'
    if `"`got'"' == `"`ref'"' & `"`ref'"' == `"`want'"' test_pass "`testname'"
    else test_fail "`testname'" `"creghdfe '`got'', reghdfe '`ref''"'
end
sysuse auto, clear
creghdfe price mpg weight, absorb(foreign)
local cmd = "`e(cmd)'"
if "`cmd'" == "creghdfe" test_pass "e(cmd) = creghdfe"
else test_fail "e(cmd)" "expected 'creghdfe', got '`cmd''"
_crh_emacro, model(price mpg weight, absorb(foreign)) item(depvar) want(price) testname("e(depvar) = price")
_crh_emacro, model(price mpg weight, absorb(foreign)) item(vce) want(ols) testname("e(vce) = ols (default)")
_crh_emacro, model(price mpg weight, absorb(foreign) vce(robust)) item(vce) want(robust) testname("e(vce) = robust")
_crh_emacro, model(price mpg weight, absorb(foreign) vce(cluster foreign)) item(vce) want(cluster) testname("e(vce) = cluster")
_crh_emacro, model(price mpg weight, absorb(foreign) vce(cluster foreign)) item(clustvar) want(foreign) testname("e(clustvar) = foreign")
_crh_emacro, model(price mpg weight, absorb(foreign rep78)) item(N_hdfe) want(2) scalar testname("e(N_hdfe) = 2 for two-way FE")
_crh_emacro, model(price mpg weight, absorb(foreign)) item(N_hdfe) want(1) scalar testname("e(N_hdfe) = 1 for single FE")

* SECTION 55: Extended missing value handling
* Test with Stata's extended missing values (.a, .b, ... .z)

* Extended missing in depvar
_crh_panel, seed(550) obs(1000) ids(id=50)
replace y = .a if _n <= 20
replace y = .b if _n > 980
assert_same_reghdfe y x, absorb(id) testname("extended missing (.a .b) in depvar")

* Extended missing in indepvar
clear
set seed 551
set obs 1000
gen id = runiformint(1, 50)
gen x = runiform()
replace x = .c if _n <= 30
gen y = x + rnormal()
assert_same_reghdfe y x, absorb(id) testname("extended missing (.c) in indepvar")

* Extended missing in FE variable
clear
set seed 552
set obs 1000
gen id = runiformint(1, 50)
replace id = .z if _n <= 10
gen x = runiform()
gen y = x + rnormal()
assert_same_reghdfe y x, absorb(id) testname("extended missing (.z) in FE var")

* SECTION 56: Stress test - many FE levels with various options
* Push the limits with large numbers of FE levels combined with options.

* 5K FE levels with robust
_crh_panel, seed(560) obs(50000) ids(id=5000)

assert_same_reghdfe y x, absorb(id) vce(robust) testname("5K FE levels + robust")

* 5K FE levels with cluster
_crh_panel, seed(561) obs(50000) ids(id=5000 cluster_var=100)

assert_same_reghdfe y x, absorb(id) vce(cluster cluster_var) testname("5K FE levels + cluster")

* 5K FE levels with aweight
_crh_panel, seed(562) obs(50000) ids(id=5000)
gen aw_var = runiform() * 10 + 1

assert_same_reghdfe y x [aw=aw_var], absorb(id) testname("5K FE levels + aweight")

* Two-way: 500x100 with multiple covariates
clear
set seed 563
set obs 50000
gen id1 = runiformint(1, 500)
gen id2 = runiformint(1, 100)
gen x1 = runiform()
gen x2 = rnormal()
gen x3 = runiform() * 100
gen x4 = rnormal() * 10
gen y = x1 + 2*x2 - 0.5*x3 + x4 + rnormal()

assert_same_reghdfe y x1 x2 x3 x4, absorb(id1 id2) testname("50K two-way + 4 covariates")

assert_same_reghdfe y x1 x2 x3 x4, absorb(id1 id2) vce(robust) testname("50K two-way + 4 covariates + robust")

* SECTION 57: Additional error conditions
* More comprehensive error handling tests.

* String variable as dependent variable
sysuse auto, clear
_crh_outcome make mpg, absorb(foreign) testname("string depvar: same error as reghdfe")

* String variable as independent variable
sysuse auto, clear
_crh_outcome price make, absorb(foreign) testname("string indepvar: same error as reghdfe")

* Empty dataset
clear
set obs 0
gen y = .
gen x = .
gen id = .
_crh_outcome y x, absorb(id) testname("empty dataset: same error as reghdfe")

* Single observation
clear
set obs 1
gen y = 1
gen x = 2
gen id = 1
_crh_outcome y x, absorb(id) testname("single observation: as reghdfe")

* All missing dependent variable
clear
set seed 570
set obs 100
gen id = runiformint(1, 10)
gen x = runiform()
gen y = .
_crh_outcome y x, absorb(id) testname("all missing depvar: same error as reghdfe")

* All missing independent variable
clear
set seed 571
set obs 100
gen id = runiformint(1, 10)
gen x = .
gen y = runiform()
_crh_outcome y x, absorb(id) testname("all missing indepvar: same error as reghdfe")

* Invalid weight (negative)
sysuse auto, clear
gen neg_wt = -weight
_crh_outcome price mpg [aw=neg_wt], absorb(foreign) testname("negative weight: same error as reghdfe")

* Zero weight
sysuse auto, clear
gen zero_wt = 0
_crh_outcome price mpg [aw=zero_wt], absorb(foreign) testname("zero weight: same error as reghdfe")

* Non-integer fweight
sysuse auto, clear
gen float_fw = 1.5
test_error_match, stata_cmd(reghdfe price mpg [fw=float_fw], absorb(foreign)) ctools_cmd(creghdfe price mpg [fw=float_fw], absorb(foreign)) testname("non-integer fweight")

* vce(bootstrap): reghdfe refuses it; creghdfe bootstraps (a ctools
* extension, checked against Stata's bootstrap prefix in the
* creghdfe_bootstrap case of tests/stata/bootstrap_reference.do)
sysuse auto, clear
capture reghdfe price mpg, absorb(foreign) vce(bootstrap)
local rc_ref = _rc
capture creghdfe price mpg, absorb(foreign) vce(bootstrap, reps(10) seed(1) nodots)
if `rc_ref' != 0 & _rc == 0 & "`e(vce)'" == "bootstrap" test_pass "vce(bootstrap): reghdfe refuses it, creghdfe bootstraps"
else test_fail "vce(bootstrap)" "reghdfe rc=`rc_ref', creghdfe rc=`=_rc'"

* Absorb with continuous variable
* reghdfe accepts it: one effect per distinct weight
sysuse auto, clear
assert_same_reghdfe price mpg, absorb(weight) testname("absorb continuous var: estimates as reghdfe")

* SECTION 58: e(b) and e(V) coefficient name matching
* Verify that coefficient names in e(b) and e(V) match between
* reghdfe and creghdfe for standard (non-factor) variables.

* Check coefficient names match
sysuse auto, clear
reghdfe price mpg weight length, absorb(foreign)
matrix reghdfe_b = e(b)
local reghdfe_names : colnames reghdfe_b

creghdfe price mpg weight length, absorb(foreign)
matrix creghdfe_b = e(b)
local creghdfe_names : colnames creghdfe_b

if "`reghdfe_names'" == "`creghdfe_names'" test_pass "coefficient names match (3 vars)"
else test_fail "coefficient names" "reghdfe='`reghdfe_names'' vs creghdfe='`creghdfe_names''"

* Check row/col names of V match
sysuse auto, clear
reghdfe price mpg weight, absorb(foreign) vce(robust)
matrix reghdfe_V = e(V)
local reghdfe_Vnames : colnames reghdfe_V

creghdfe price mpg weight, absorb(foreign) vce(robust)
matrix creghdfe_V = e(V)
local creghdfe_Vnames : colnames creghdfe_V

if "`reghdfe_Vnames'" == "`creghdfe_Vnames'" test_pass "V matrix column names match"
else test_fail "V matrix names" "reghdfe='`reghdfe_Vnames'' vs creghdfe='`creghdfe_Vnames''"

* SECTION: Intentional Error Tests
* These tests verify that creghdfe returns the same error codes as reghdfe
* when given invalid inputs or error conditions.

* Variable doesn't exist
sysuse auto, clear
test_error_match, stata_cmd(reghdfe price nonexistent_var, absorb(foreign)) ctools_cmd(creghdfe price nonexistent_var, absorb(foreign)) testname("nonexistent variable")

* Without absorb() reghdfe absorbs the constant only
sysuse auto, clear
assert_same_reghdfe price mpg, testname("no absorb(): estimates as reghdfe")

* No observations after if condition: reghdfe's r(2001)
sysuse auto, clear
_crh_outcome price mpg if price > 100000, absorb(foreign) testname("no observations after if: same error as reghdfe")

* Constant dependent variable (singleton groups)
clear
set obs 10
gen y = 1
gen x = runiform()
gen group = 1
assert_same_reghdfe y x, absorb(group) testname("constant dependent variable: estimates as reghdfe")

* Collinear variables
sysuse auto, clear
gen mpg2 = mpg * 2
assert_same_reghdfe price mpg mpg2, absorb(foreign) testname("collinear variables: mpg2 omitted as reghdfe")

* SECTION: Absorbed degrees of freedom on disconnected graphs
* reghdfe sets effects nested within the clusters aside before it counts
* mobility groups, and counts the redundant coefficients of a third or later
* effect from its mobility groups with each earlier effect. Neither rule shows
* on a connected graph. Ten blocks give id1 and id2 ten mobility groups; id3
* links the blocks in pairs; coarse is nested within id2.

clear
set seed 20261004
set obs 3000
gen block = ceil(_n / 300)
gen id1 = 100 * block + ceil(12 * runiform())
gen id2 = 100 * block + ceil(8 * runiform())
gen id3 = 10 * ceil(block / 2) + ceil(3 * runiform())
gen coarse = floor(id2 / 4)
gen x1 = rnormal()
gen x2 = rnormal() + 0.3 * x1
gen y = x1 - x2 + id1 / 100 + id2 / 200 + rnormal()

* Clustering on an absorbed effect, or on a variable an effect is nested in
assert_same_reghdfe_dof y x1 x2, absorb(id1 id2)
assert_same_reghdfe_dof y x1 x2, absorb(id1 id2) vce(cluster id1)
assert_same_reghdfe_dof y x1 x2, absorb(id1 id2) vce(cluster id2)
assert_same_reghdfe_dof y x1 x2, absorb(id1 id2) vce(cluster block)
assert_same_reghdfe_dof y x1 x2, absorb(id1 id3) vce(cluster block)

* Third and fourth effects
assert_same_reghdfe_dof y x1 x2, absorb(id1 id2 id3)
assert_same_reghdfe_dof y x1 x2, absorb(id1 id2 coarse)
assert_same_reghdfe_dof y x1 x2, absorb(id1 coarse id2)
assert_same_reghdfe_dof y x1 x2, absorb(id1 id2 id3 coarse)
assert_same_reghdfe_dof y x1 x2, absorb(id1 id2 id3) vce(robust)
assert_same_reghdfe_dof y x1 x2, absorb(id1 id2 id3) vce(cluster id1)
assert_same_reghdfe_dof y x1 x2, absorb(id1 id2 id3) vce(cluster id3)
* Six figures here: the covariance of x1 and the constant is 4.6e-7, a
* correlation of 0.08, and reghdfe's own value moves by 1.4e-13 (its seventh
* figure) between tolerance(1e-8) and tolerance(1e-13). Seven figures hold
* only for a solver that repeats reghdfe's iterations step for step, which
* technique(map) does and the default, a direct solve, does not.
assert_same_reghdfe_dof y x1 x2, absorb(id1 id2 coarse) vce(cluster coarse) minsf(6)
assert_same_reghdfe_dof y x1 x2, absorb(id1 id2 coarse) vce(cluster coarse) extra(technique(map))

* Each dofadjustments() setting, with and without nesting
foreach dof in all none firstpair pairwise clusters "pairwise clusters" "firstpair clusters" {
    assert_same_reghdfe_dof y x1 x2, absorb(id1 id2 id3) dofadjustments(`dof')
    assert_same_reghdfe_dof y x1 x2, absorb(id1 id2 id3) vce(cluster id1) dofadjustments(`dof')
}

* Settings reghdfe rejects
test_error_match, stata_cmd(reghdfe y x1 x2, absorb(id1 id2) dofadjustments(all none)) ctools_cmd(creghdfe y x1 x2, absorb(id1 id2) dofadjustments(all none)) testname("dofadjustments(all none)")
test_error_match, stata_cmd(reghdfe y x1 x2, absorb(id1 id2) dofadjustments(firstpair pairwise)) ctools_cmd(creghdfe y x1 x2, absorb(id1 id2) dofadjustments(firstpair pairwise)) testname("dofadjustments(firstpair pairwise)")
test_error_match, stata_cmd(reghdfe y x1 x2, absorb(id1 id2) dofadjustments(mobility)) ctools_cmd(creghdfe y x1 x2, absorb(id1 id2) dofadjustments(mobility)) testname("dofadjustments(mobility)")

* Rollback of failed regressions
* A failed or interrupted creghdfe leaves the data as they were without a
* snapshot of the dataset; option snapshot preserves it instead and option
* fast undoes nothing (see tests/stata/lib/rollback_helpers.do). The hook
* $CTOOLS_creghdfe_fault fails the call with r(1), as Break would:
* outputs  after resid(), groupvar() and the savefe variables were created
* post     after the plugin filled them and e() was posted
do "tests/stata/lib/rollback_helpers.do"

clear
set seed 2718
set obs 3000
gen long id = _n
gen int f1 = mod(_n, 61) + 1
gen int f2 = mod(_n * 7, 23) + 1
gen str6 scl = "c" + string(mod(_n, 40))
gen byte cat = mod(_n, 4)
label define rb_cat 0 "zero" 1 "one" 2 "two" 3 "three"
label values cat rb_cat
gen double x1 = rnormal()
gen float x2 = rnormal()
gen double y = x1 + .5 * x2 + .1 * f1 + rnormal()
gen byte keep = mod(_n, 9) != 0
label variable y "outcome"
label data "creghdfe rollback data"
note: dataset note
note y: note on y
char _dta[rb_char] dataset characteristic
char x1[rb_char] x1 characteristic
sort f1 id
tempfile rb_copy rb_out
save `rb_copy'

_ctools_rb_case, cmd(creghdfe y x1 x2, absorb(f1 f2) resid(rb_resid) groupvar(rb_group)) ///
    modes("default snapshot") global(CTOOLS_creghdfe_fault) fault(outputs) testname("[rollback] outputs created")
_ctools_rb_case, cmd(creghdfe y x1 x2, absorb(f1 f2, savefe) resid(rb_resid) groupvar(rb_group)) ///
    modes("default snapshot") global(CTOOLS_creghdfe_fault) fault(post) testname("[rollback] after plugin and e()")
_ctools_rb_case, cmd(creghdfe y x1 i.cat if keep [aw=1+abs(x2)], absorb(f1) vce(cluster scl) resid) ///
    modes("default snapshot") global(CTOOLS_creghdfe_fault) fault(post) testname("[rollback] factors, weights, if, string cluster")

* Options snapshot and fast give the default's results; together they are refused
use `rb_copy', clear
creghdfe y x1 x2, absorb(f1 f2) resid(rb_resid)
matrix rb_b = e(b)
matrix rb_V = e(V)
save `rb_out', replace
foreach mode in snapshot fast {
    use `rb_copy', clear
    creghdfe y x1 x2, absorb(f1 f2) resid(rb_resid) `mode'
    capture cf _all using `rb_out', all
    if !_rc & mreldif(e(b), rb_b) == 0 & mreldif(e(V), rb_V) == 0 {
        test_pass "[rollback] option `mode' gives the default results"
    }
    else test_fail "[rollback] option `mode' gives the default results" "data or e(b)/e(V) differ"
}
use `rb_copy', clear
capture creghdfe y x1 x2, absorb(f1) resid(rb_resid) snapshot fast
local rc = _rc
capture cf _all using `rb_copy', all
if `rc' == 198 & !_rc test_pass "[rollback] snapshot and fast together refused"
else test_fail "[rollback] snapshot and fast together refused" "rc=`rc', data changed=`=_rc!=0'"
matrix drop rb_b rb_V

* Factor variables are expanded on the singleton-free sample, as reghdfe: a
* base level or a level that occurs only on singleton rows changes the e(b)
* columns and the parameterization.
clear
set seed 12345
input id grp
1 2
1 3
2 2
2 3
3 2
3 3
4 1
end
gen x = rnormal()
gen y = x + rnormal()
foreach extra in "" "resid(fv_resid) groupvar(fv_group)" {
    quietly reghdfe y x i.grp, absorb(id)
    local ref_names : colfullnames e(b)
    local ref_N = e(N)
    local ref_singletons = e(num_singletons)
    quietly creghdfe y x i.grp, absorb(id) `extra'
    local ct_names : colfullnames e(b)
    if "`ct_names'" == "`ref_names'" & e(N) == `ref_N' & e(num_singletons) == `ref_singletons' ///
        test_pass "FV after singletons, base level on a singleton row: names `extra'"
    else test_fail "FV after singletons, base level on a singleton row: names `extra'" ///
        "`ct_names' (N=`=e(N)', singletons=`=e(num_singletons)') vs `ref_names'"
    capture drop fv_resid fv_group
}
assert_same_reghdfe y x i.grp, absorb(id) testname("FV after singletons, base level on a singleton row")
clear
set seed 12345
set obs 2000
gen id = ceil(_n/4)
gen x = rnormal()
gen grp = mod(_n, 3) + 1
gen y = x + 0.5*grp + rnormal()
set obs 2010
replace id = 10000 + _n if id == .
replace grp = 9 if grp == .
replace x = rnormal() if x == .
replace y = rnormal() if y == .
quietly reghdfe y x i.grp, absorb(id)
local ref_names : colfullnames e(b)
quietly creghdfe y x i.grp, absorb(id)
local ct_names : colfullnames e(b)
if "`ct_names'" == "`ref_names'" test_pass "FV after singletons, level only on singleton rows: names"
else test_fail "FV after singletons, level only on singleton rows: names" "`ct_names' vs `ref_names'"
assert_same_reghdfe y x i.grp, absorb(id) vce(robust) testname("FV after singletons, level only on singleton rows")

* creghdfe against reghdfe on the cases below: the e(b) column names, e(b)
* and e(V) (unless skip() lists V), and the e() scalars reghdfe posts (equal
* when integer, to minsf significant figures otherwise, missing where
* reghdfe's are; the R-squared family as 1 - ratio, at the scale of 1)
capture program drop _creghdfe_cmp
program define _creghdfe_cmp
    syntax, ref(string) ct(string) testname(string) [skip(string) minsf(real 7)]
    local ints N df_r df_m rank N_clust df_a
    local reals r2 r2_a r2_within rss tss F rmse ll ll_0 r2_a_within sumweights
    local ints : list ints - skip
    local reals : list reals - skip
    capture quietly `ref'
    if _rc {
        test_fail "`testname'" "reference failed rc=`=_rc'"
        exit
    }
    local ref_names : colfullnames e(b)
    tempname rb rV cb cV
    matrix `rb' = e(b)
    matrix `rV' = e(V)
    foreach s in `ints' `reals' {
        local r_`s' = e(`s')
    }
    ereturn clear
    capture quietly `ct'
    if _rc {
        test_fail "`testname'" "creghdfe failed rc=`=_rc'"
        exit
    }
    local diffs
    local ct_names : colfullnames e(b)
    if "`ct_names'" != "`ref_names'" local diffs "`diffs' names: `ct_names' vs `ref_names'"
    else {
        matrix `cb' = e(b)
        matrix `cV' = e(V)
        matrix_min_sigfigs `rb' `cb'
        if r(min_sigfigs) < `minsf' local diffs "`diffs' e(b):sf=`=r(min_sigfigs)'"
        if !`: list posof "V" in skip' {
            matrix_min_sigfigs `rV' `cV'
            if r(min_sigfigs) < `minsf' local diffs "`diffs' e(V):sf=`=r(min_sigfigs)'"
        }
    }
    foreach s of local ints {
        if `r_`s'' != e(`s') & !(missing(`r_`s'') & missing(e(`s'))) local diffs "`diffs' e(`s'):`r_`s''!=`=e(`s')'"
    }
    foreach s of local reals {
        if missing(`r_`s'') & missing(e(`s')) continue
        if substr("`s'", 1, 2) == "r2" sigfigs_cancellation `r_`s'' `=e(`s')' 1
        else sigfigs `r_`s'' `=e(`s')'
        if r(sigfigs) < `minsf' local diffs "`diffs' e(`s'):`r_`s'' vs `=e(`s')'"
    }
    if !(e(ic) > 0 & e(ic) < .) local diffs "`diffs' e(ic)=`=e(ic)'"
    if "`diffs'" == "" test_pass "`testname'"
    else test_fail "`testname'" "`=trim("`diffs'")'"
end

* Ill-conditioned regressors under robust and cluster VCEs: the sandwich is
* made exactly symmetric, as reghdfe does, instead of failing r(505). On
* x2 = x + 1e-4*noise reghdfe's own cluster V is all zeros (its V is missing),
* so the reference is reghdfe on the equivalent well-conditioned model in x
* and dx = x2 - x, mapped back: b(x) = theta(x) - theta(dx), b(x2) = theta(dx).
* creghdfe's robust meat is accumulated in twice working precision, as
* reghdfe's quadcross(); on the direct model reghdfe agrees with that
* reference to 7.2 significant figures (robust) and 0 (cluster).
clear
set seed 1
set obs 2000
gen int id = ceil(_n/20)
gen double x = rnormal()
gen double dx = 1e-4*rnormal()
gen double x2 = x + dx
gen double y = x + rnormal()
matrix ill_M = (1, -1, 0 \ 0, 1, 0 \ 0, 0, 1)
foreach v in robust "cluster id" {
    quietly reghdfe y x dx, absorb(id) vce(`v')
    matrix ill_rb = e(b) * ill_M'
    matrix ill_rV = ill_M * e(V) * ill_M'
    capture quietly creghdfe y x x2, absorb(id) vce(`v')
    if _rc {
        test_fail "near-collinear regressors, vce(`v')" "rc=`=_rc'"
        continue
    }
    matrix ill_cb = e(b)
    matrix ill_cV = e(V)
    matrix_min_sigfigs ill_rb ill_cb
    local sf_b = r(min_sigfigs)
    matrix_min_sigfigs ill_rV ill_cV
    local sf_V = r(min_sigfigs)
    if `sf_b' >= $DEFAULT_SIGFIGS & `sf_V' >= $DEFAULT_SIGFIGS & issymmetric(e(V)) ///
        test_pass "near-collinear regressors, vce(`v')"
    else test_fail "near-collinear regressors, vce(`v')" "b sf=`sf_b' V sf=`sf_V' symmetric=`=issymmetric(e(V))'"
}
matrix drop ill_M ill_rb ill_rV ill_cb ill_cV

* A saturated model (no residual degrees of freedom), with more regressors
* than the effects leave room for: reghdfe posts b, df_r = 0, zeros for V and
* missing F and r2_a (rss and rmse are rounding noise and not compared)
clear
set seed 3
set obs 12
gen int a = ceil(_n/2)
gen int cl = ceil(_n/4)
gen double y = rnormal()
forvalues i = 1/7 {
    gen double v`i' = rnormal()
}
foreach v in "" "vce(robust)" "vce(cluster cl)" {
    foreach k in 6 7 {
        * With clusters the residual degrees of freedom are G - 1 and V is
        * built from rounding-noise residuals, so it is not compared
        local skip rss rmse ll
        if "`v'" == "vce(cluster cl)" local skip `skip' V
        _creghdfe_cmp, ref(reghdfe y v1-v`k', absorb(a) `v') ct(creghdfe y v1-v`k', absorb(a) `v') ///
            skip(`skip') testname("saturated model, `k' regressors `v'")
    }
}
capture quietly creghdfe y v1-v6, absorb(a)
if _rc test_fail "saturated model: df_r 0, zero V, missing F and r2_a" "rc=`=_rc'"
else {
    matrix sat_V = e(V)
    matrix sat_zero = J(7, 7, 0)
    if e(df_r) == 0 & missing(e(F)) & missing(e(r2_a)) & mreldif(sat_V, sat_zero) == 0 ///
        test_pass "saturated model: df_r 0, zero V, missing F and r2_a"
    else test_fail "saturated model: df_r 0, zero V, missing F and r2_a" "df_r=`=e(df_r)' F=`=e(F)'"
    matrix drop sat_V sat_zero
}

* Collinearity with the fixed effects by reghdfe's rule (partialled sum of
* squares at most min(1e-6, tolerance/10) of the uncentered one) and among
* the regressors by invsym() in their order, at the default and a tight
* tolerance, with and without standardization
clear
set seed 12345
set obs 3000
gen long id = ceil(runiform()*150)
gen int t = ceil(runiform()*12)
gen double x1 = rnormal() + id/100
gen double y = 1 + x1 + id/20 + t/3 + rnormal()
duplicates drop id t, force
gen double year = 1990 + t + runiform()
foreach r in 1e-2 1e-3 1e-4 1e-6 1e-7 {
    capture drop nf
    gen double nf = 1000*id + `r'*1000*rnormal()
    foreach o in "" "tolerance(1e-12)" {
        _creghdfe_cmp, ref(reghdfe y x1 nf, absorb(id) `o') ct(creghdfe y x1 nf, absorb(id) `o') ///
            testname("regressor near the fixed effects (`r') `o'")
    }
    * Two effects, where the projection is iterative. The unadjusted VCE: when
    * reghdfe keeps nf, its robust V is all zeros (missing),
    * so the robust sandwich is checked above instead
    foreach o in "" "tolerance(1e-12)" {
        _creghdfe_cmp, ref(reghdfe y x1 nf, absorb(id t) `o') ct(creghdfe y x1 nf, absorb(id t) `o') ///
            testname("regressor near the fixed effects (`r'), two effects `o'")
    }
}
_creghdfe_cmp, ref(reghdfe y c.year##c.year##c.year x1, absorb(id)) ///
    ct(creghdfe y c.year##c.year##c.year x1, absorb(id)) testname("cubic in calendar years")
_creghdfe_cmp, ref(reghdfe y c.year##c.year##c.year x1, noabsorb) ///
    ct(creghdfe y c.year##c.year##c.year x1) testname("cubic in calendar years, no absorb")
clear
set seed 777
set obs 100000
gen firm = ceil(_n/20)
gen year = mod(_n-1, 20) + 1
gen x = rnormal()
gen zf = runiform() if mod(_n-1,20)==0
bysort firm (year): replace zf = zf[1]
gen double z = 1e6 * (1 + zf)
gen y = x + rnormal() + firm/1000
drop if runiform() < 0.1
foreach a in "year firm" "firm year" {
    _creghdfe_cmp, ref(reghdfe y x z, absorb(`a')) ct(creghdfe y x z, absorb(`a') nostandardize) ///
        testname("large-unit firm-level regressor, nostandardize, absorb(`a')")
}
clear
set seed 778
set obs 1000
gen id = ceil(_n/10)
gen double w = 1e-9 * rnormal()
gen y = 1e8 * w + rnormal()
_creghdfe_cmp, ref(reghdfe y w, absorb(id)) ct(creghdfe y w, absorb(id) nostandardize) ///
    testname("tiny-unit regressor, nostandardize")

* A dependent variable explained by the fixed effects is zeroed as in
* reghdfe: b, rss and tss_within are 0, F and r2_within missing
clear
set seed 7
set obs 3000
gen int firm = ceil(runiform()*100)
gen int t = ceil(runiform()*10)
bys firm: gen double fsize = runiform() if _n==1
bys firm: replace fsize = fsize[1]
gen double fy = fsize + t/10
gen double x = rnormal()
_creghdfe_cmp, ref(reghdfe fsize x, absorb(firm)) ct(creghdfe fsize x, absorb(firm)) ///
    skip(ll ll_0) testname("depvar constant within the effect")
_creghdfe_cmp, ref(reghdfe fy x, absorb(firm t) vce(robust)) ct(creghdfe fy x, absorb(firm t) vce(robust)) ///
    skip(ll ll_0) testname("depvar sum of two effects, robust")
capture quietly creghdfe fsize x, absorb(firm)
if _rc test_fail "depvar explained by the effects: exact zeros" "rc=`=_rc'"
else if _b[x] == 0 & e(rss) == 0 & e(tss_within) == 0 & missing(e(F)) & missing(e(r2_within)) ///
    test_pass "depvar explained by the effects: exact zeros"
else test_fail "depvar explained by the effects: exact zeros" "b=`=_b[x]' rss=`=e(rss)'"

* A perfect fit with regressors: F missing, as in reghdfe
clear
set obs 50
gen int g = ceil(_n/5)
gen double x = rnormal()
gen double x2 = rnormal()
gen double y = 2*x + 3*x2 + g
capture quietly creghdfe y x x2, absorb(g)
if _rc test_fail "perfect fit: missing F" "rc=`=_rc'"
else if missing(e(F)) test_pass "perfect fit: missing F"
else test_fail "perfect fit: missing F" "F=`=e(F)'"

* reghdfe syntax: no regressors, noabsorb, noconstant, cluster(), vce(conventional),
* verbose(#), keepsingletons and the display options
sysuse auto, clear
gen int sid = ceil(_n/4)
replace sid = 100 + _n in 1/6
foreach spec in "price, absorb(rep78)" "price, absorb(rep78) vce(robust)" "price" ///
    "price weight, noabsorb" "price weight, absorb(rep78) noconstant" "price weight, noabsorb noconstant" ///
    "price weight, absorb(rep78) cluster(foreign)" "price weight, absorb(rep78) vce(conventional)" ///
    "price weight, absorb(rep78) level(90) verbose(0)" "price weight i.foreign, absorb(rep78) baselevels noomitted vsquish cformat(%9.3f) coeflegend" ///
    "price weight, absorb(rep78 sid) keepsingletons" "price weight [aw=mpg], absorb(rep78 sid) keepsingletons vce(cluster foreign)" {
    local ctspec "`spec'"
    if "`spec'" == "price" local spec "price, noabsorb"
    _creghdfe_cmp, ref(reghdfe `spec') ct(creghdfe `ctspec') testname("reghdfe syntax: `ctspec'")
}
assert_same_reghdfe price weight, absorb(rep78) copts(noheader notable nofootnote) testname("noheader notable nofootnote accepted")

* Likelihood and solver results reghdfe posts, and estat ic
sysuse auto, clear
foreach w in "" "[aw=mpg]" "[fw=rep78]" {
    _creghdfe_cmp, ref(reghdfe price weight length `w', absorb(foreign rep78)) ///
        ct(creghdfe price weight length `w', absorb(foreign rep78)) testname("ll, ll_0, r2_a_within, sumweights `w'")
    if "`e(model)'" == "ols" & "`e(marginsnotok)'" == "Residuals SCore" & e(converged) == 1 & e(report_constant) == 1 ///
        test_pass "model, marginsnotok, converged, report_constant `w'"
    else test_fail "model, marginsnotok, converged, report_constant `w'" "`e(model)' `e(marginsnotok)'"
    * estat ic's table (N, ll(null), ll(model), df, AIC, BIC) as after reghdfe
    capture estat ic
    local rc_ct = _rc
    if !`rc_ct' matrix S_ct = r(S)
    quietly reghdfe price weight length `w', absorb(foreign rep78)
    capture estat ic
    if !`rc_ct' & !_rc & mreldif(S_ct, r(S)) < 1e-9 test_pass "estat ic `w'"
    else test_fail "estat ic `w'" "rc `rc_ct'/`=_rc'"
}

* groupvar() exists only where reghdfe creates it: not when an effect is
* nested in the clusters or without mobility-group adjustments
clear
set seed 9
set obs 2000
gen int firm = ceil(runiform()*50)
gen int year = ceil(runiform()*10)
gen double x = rnormal()
gen double y = x + rnormal()
foreach o in "vce(cluster firm)" "dofadjustments(none)" "dofadjustments(clusters) vce(cluster year)" "vce(cluster year)" {
    capture drop mg_ref mg_ct
    quietly reghdfe y x, absorb(firm year) `o' groupvar(mg_ref)
    capture quietly creghdfe y x, absorb(firm year) `o' groupvar(mg_ct)
    capture confirm variable mg_ref
    local has_ref = !_rc
    capture confirm variable mg_ct
    local has_ct = !_rc
    if `has_ref' != `has_ct' test_fail "groupvar() created as reghdfe: `o'" "reghdfe `has_ref', creghdfe `has_ct'"
    else if `has_ref' assert_var_equal mg_ct mg_ref $DEFAULT_SIGFIGS "groupvar() created as reghdfe: `o'"
    else test_pass "groupvar() created as reghdfe: `o'"
}

* savefe on a low-mobility worker-firm panel: the effects are recovered by the
* accelerated solver (plain backfitting stopped at iterate() with r(430)). An
* individual effect on such a graph is poorly determined in both commands, so
* the effects are compared through what reghdfe defines them by, their sum
* plus the constant (y - xb - residual), with y at a level that keeps every
* value away from zero
clear
set seed 6
set obs 160000
gen long worker = ceil(_n/8)
gen int t = mod(_n-1, 8) + 1
gen long firm0 = ceil(runiform()*1000) if t == 1
bysort worker (t): replace firm0 = firm0[1]
gen byte move = runiform() < .02
bysort worker (t): gen long firm = firm0
bysort worker (t): replace firm = cond(move, ceil(runiform()*1000), firm[_n-1]) if _n > 1
gen double x = rnormal()
gen double y = 100 + x + worker/20000 + firm/1000 + rnormal()
quietly reghdfe y x, absorb(worker firm, savefe) tolerance(1e-12)
gen double fe_ref = __hdfe1__ + __hdfe2__ + _b[_cons]
drop __hdfe*
capture quietly creghdfe y x, absorb(worker firm, savefe)
if _rc test_fail "savefe, low-mobility worker-firm panel" "rc=`=_rc'"
else {
    gen double fe_ct = __hdfe1__ + __hdfe2__ + _b[_cons]
    assert_var_equal fe_ct fe_ref $DEFAULT_SIGFIGS "savefe, low-mobility worker-firm panel"
}

* Analytical numerical regressions (not agreement with another estimator).
noi do "tests/stata/lib/creghdfe_numerics.do"

* End of creghdfe validation
noi print_summary "creghdfe"
}

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
