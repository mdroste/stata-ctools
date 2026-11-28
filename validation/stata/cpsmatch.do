* cpsmatch: named cases share this file, each do-call has its own local scope.
gettoken __case 0 : 0
macro shift
if "`__case'" == "" local __case "cpsmatch"

if "`__case'" == "cpsmatch" {
* validate_cpsmatch.do
* Validation tests for cpsmatch propensity score matching
* Compares cpsmatch results with psmatch2 for all matching methods

* Load setup (works from project root or validation dir)
do "validation/support/validate_setup.do"

quietly {

noi di as text "Running validation tests for cpsmatch..."

* SECTION 1: Plugin functionality check
print_section "Plugin Check"

* Check psmatch2 is installed
capture which psmatch2
if _rc != 0 {
    noi di as error "psmatch2 not installed - skipping comparison tests"
    noi di as error "Install with: ssc install psmatch2"
    test_fail "psmatch2 availability" "not installed"
    noi print_summary "cpsmatch"
    exit 1
}
test_pass "psmatch2 available"

* Plugin test
clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.5 + 0.3*x1 + 0.2*x2 + rnormal() > 0.5)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

capture noisily cpsmatch treat x1 x2
if _rc != 0 {
    local errc = _rc
    test_fail "cpsmatch plugin load" "plugin returned error `errc'"
    noi print_summary "cpsmatch"
    exit 1
}
test_pass "cpsmatch plugin loads and runs"

* SECTION 2: Basic functionality and return values
print_section "Basic Functionality & Return Values"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.5 + 0.3*x1 + 0.2*x2 + rnormal() > 0.5)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

* Run psmatch2 first to get ground-truth values for comparison
psmatch2 treat x1 x2, outcome(y)
local psm2_att = r(att)
local psm2_att_se = r(seatt)
quietly count if _treated == 1 & _support == 1
local psm2_n_treated = r(N)
quietly count if _treated == 0 & _support == 1
local psm2_n_controls = r(N)
quietly count if _weight != . & _weight > 0 & _treated == 1
local psm2_n_matched = r(N)

* Clean up psmatch2 variables before running cpsmatch
capture drop _pscore _weight _treated _support _nn _id _n1 _pdif

cpsmatch treat x1 x2, outcome(y)

* Store ALL r() values before they get overwritten
local cps_N = r(N)
local cps_n_treated = r(n_treated)
local cps_n_controls = r(n_controls)
local cps_n_matched = r(n_matched)
local cps_n_off_support = r(n_off_support)
local cps_common_min = r(common_min)
local cps_common_max = r(common_max)
local cps_att = r(att)
local cps_att_se = r(att_se)
local cps_att_t = r(att_t)
local cps_method = "`r(method)'"
local cps_treatvar = "`r(treatvar)'"
local cps_outcome = "`r(outcome)'"

* Test variable creation
capture confirm numeric variable _pscore
if _rc == 0 test_pass "creates _pscore variable"
else test_fail "creates _pscore" "variable not created"

capture confirm numeric variable _weight
if _rc == 0 test_pass "creates _weight variable"
else test_fail "creates _weight" "variable not created"

capture confirm numeric variable _support
if _rc == 0 test_pass "creates _support variable"
else test_fail "creates _support" "variable not created"

sum _pscore, meanonly
local pmin = r(min)
local pmax = r(max)
if `pmin' >= 0 & `pmax' <= 1 test_pass "pscores in [0,1] range"
else test_fail "pscores range" "min=`pmin', max=`pmax'"

* Test ALL scalar return values
local all_scalars_ok = 1

* r(N) - should equal number of observations
if `cps_N' != 500 {
    local all_scalars_ok = 0
}

* r(n_treated) + r(n_controls) should equal N (approximately, excluding missings)
if `cps_n_treated' <= 0 | `cps_n_controls' <= 0 {
    local all_scalars_ok = 0
}

* r(n_matched) should be positive
if `cps_n_matched' <= 0 {
    local all_scalars_ok = 0
}

* r(n_off_support) should be non-negative
if `cps_n_off_support' < 0 | `cps_n_off_support' == . {
    local all_scalars_ok = 0
}

* r(common_min) and r(common_max) should be valid pscores
if `cps_common_min' < 0 | `cps_common_min' > 1 | `cps_common_max' < 0 | `cps_common_max' > 1 {
    local all_scalars_ok = 0
}

* r(att) should be defined (we specified outcome)
if `cps_att' == . {
    local all_scalars_ok = 0
}

* r(att_se) should be positive
if `cps_att_se' <= 0 | `cps_att_se' == . {
    local all_scalars_ok = 0
}

* r(att_t) should be defined
if `cps_att_t' == . {
    local all_scalars_ok = 0
}

if `all_scalars_ok' test_pass "returns all scalar values (N, n_treated, n_controls, n_matched, n_off_support, common_min, common_max, att, att_se, att_t)"
else test_fail "scalar returns" "N=`cps_N' n_treated=`cps_n_treated' n_controls=`cps_n_controls' n_matched=`cps_n_matched' n_off=`cps_n_off_support' att=`cps_att'"

* Compare scalar return values against psmatch2 ground truth
assert_scalar_equal `cps_n_treated' `psm2_n_treated' $DEFAULT_SIGFIGS "r(n_treated) matches psmatch2"
assert_scalar_equal `cps_n_controls' `psm2_n_controls' $DEFAULT_SIGFIGS "r(n_controls) matches psmatch2"
assert_scalar_equal `cps_n_matched' `psm2_n_matched' $DEFAULT_SIGFIGS "r(n_matched) matches psmatch2"
assert_scalar_equal `cps_att' `psm2_att' $DEFAULT_SIGFIGS "r(att) matches psmatch2"

* Test local return values
local all_locals_ok = 1

* r(method) should be "nearest" (default)
if "`cps_method'" != "nearest" {
    local all_locals_ok = 0
}

* r(treatvar) should be "treat"
if "`cps_treatvar'" != "treat" {
    local all_locals_ok = 0
}

* r(outcome) should be "y"
if "`cps_outcome'" != "y" {
    local all_locals_ok = 0
}

if `all_locals_ok' test_pass "returns all local values (method, treatvar, outcome)"
else test_fail "local returns" "method=`cps_method' treatvar=`cps_treatvar' outcome=`cps_outcome'"

* SECTION 3: psmatch2 comparison - Nearest Neighbor
print_section "Nearest Neighbor (vs psmatch2)"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) testname("NN: vs psmatch2")

* SECTION 4: psmatch2 comparison - Multiple Neighbors
print_section "Multiple Neighbors (vs psmatch2)"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) neighbor(3) testname("NN(3): vs psmatch2")

* SECTION 5: psmatch2 comparison - Kernel Matching
print_section "Kernel Matching (vs psmatch2)"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) kernel testname("Kernel: vs psmatch2")

* SECTION 6: psmatch2 comparison - Radius Matching
print_section "Radius Matching (vs psmatch2)"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) radius caliper(0.1) testname("Radius: vs psmatch2")

* SECTION 7: psmatch2 comparison - Common Support
print_section "Common Support (vs psmatch2)"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) common testname("Common support: vs psmatch2")

* SECTION 8: psmatch2 comparison - Without Replacement
print_section "Without Replacement (vs psmatch2)"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) noreplacement testname("Noreplacement: vs psmatch2")

* SECTION 9: psmatch2 comparison - Logit
print_section "Logit Estimation (vs psmatch2)"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) logit testname("Logit: vs psmatch2")

* SECTION 10: Large datasets
print_section "Large Datasets"

clear
set obs 10000
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) testname("10K obs: vs psmatch2")

* SECTION 11: if/in Conditions
print_section "if/in Conditions"

clear
set obs 1000
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()
gen group = mod(_n, 2)

benchmark_psmatch2 treat x1 x2 if group == 1, outcome(y) testname("if condition: vs psmatch2")
benchmark_psmatch2 treat x1 x2 in 1/400, outcome(y) testname("in condition: vs psmatch2")
benchmark_psmatch2 treat x1 x2 if group == 1 in 1/600, outcome(y) testname("if/in combined: vs psmatch2")

* SECTION 13: Pre-estimated Propensity Score
print_section "Pre-estimated Propensity Score"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

* Estimate propensity score externally
probit treat x1 x2
predict double pscore_ext, pr

benchmark_psmatch2 treat, pscore(pscore_ext) outcome(y) testname("pscore(): vs psmatch2")

* SECTION 14: Kernel Types
print_section "Kernel Types"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) kernel kerneltype(normal) testname("kernel(normal): vs psmatch2")
benchmark_psmatch2 treat x1 x2, outcome(y) kernel kerneltype(biweight) testname("kernel(biweight): vs psmatch2")
benchmark_psmatch2 treat x1 x2, outcome(y) kernel kerneltype(uniform) testname("kernel(uniform): vs psmatch2")
benchmark_psmatch2 treat x1 x2, outcome(y) kernel kerneltype(tricube) testname("kernel(tricube): vs psmatch2")

* SECTION 15: Bandwidth
print_section "Bandwidth"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) kernel bwidth(0.08) testname("bwidth(0.08): vs psmatch2")
benchmark_psmatch2 treat x1 x2, outcome(y) kernel bwidth(0.03) testname("bwidth(0.03): vs psmatch2")

* SECTION 16: Ties
print_section "Ties"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) ties testname("ties: vs psmatch2")

* SECTION 17: Descending
print_section "Descending"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) noreplacement descending testname("descending: vs psmatch2")

* SECTION 18: Combined Options
print_section "Combined Options"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) neighbor(3) common logit testname("neighbor(3) common logit: vs psmatch2")
benchmark_psmatch2 treat x1 x2, outcome(y) kernel common testname("kernel common: vs psmatch2")
benchmark_psmatch2 treat x1 x2, outcome(y) radius caliper(0.05) common testname("radius caliper(0.05) common: vs psmatch2")

* SECTION 19: cpsmatch-only Features
print_section "cpsmatch-only Features"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen treat = (0.3*x1 + rnormal() > 0)

capture cpsmatch treat x1, verbose
if _rc == 0 test_pass "verbose option"
else test_fail "verbose option" "rc=`=_rc'"

capture drop _pscore _weight _treated _support _nn _id

capture cpsmatch treat x1, threads(2)
if _rc == 0 test_pass "threads(2) option"
else test_fail "threads option" "rc=`=_rc'"

* SECTION 20: Default Epanechnikov Kernel (vs psmatch2)
print_section "Epanechnikov Kernel (vs psmatch2)"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) kernel kerneltype(epan) testname("kernel(epan): vs psmatch2")

* SECTION 21: NN with Caliper (vs psmatch2)
print_section "NN with Caliper (vs psmatch2)"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) caliper(0.1) testname("NN caliper(0.1): vs psmatch2")
benchmark_psmatch2 treat x1 x2, outcome(y) caliper(0.01) testname("NN caliper(0.01): vs psmatch2")

* SECTION 22: Multiple Covariates (vs psmatch2)
print_section "Multiple Covariates (vs psmatch2)"

clear
set obs 1000
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen x3 = rnormal()
gen x4 = runiform()
gen x5 = rnormal() * 2
gen treat = (0.2*x1 + 0.15*x2 + 0.1*x3 - 0.1*x4 + 0.05*x5 + rnormal() > 0)
gen y = 3*treat + x1 + 0.5*x2 - 0.3*x3 + x4 + rnormal()

benchmark_psmatch2 treat x1 x2 x3 x4 x5, outcome(y) testname("5 covariates: vs psmatch2")
benchmark_psmatch2 treat x1 x2 x3 x4 x5, outcome(y) kernel testname("5 covariates kernel: vs psmatch2")

* SECTION 23: Many Neighbors (vs psmatch2)
print_section "Many Neighbors (vs psmatch2)"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) neighbor(5) testname("NN(5): vs psmatch2")
benchmark_psmatch2 treat x1 x2, outcome(y) neighbor(10) testname("NN(10): vs psmatch2")

* SECTION 24: Unbalanced Treatment Groups (vs psmatch2)
print_section "Unbalanced Treatment (vs psmatch2)"

* Many treated, few controls
clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > -0.5)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) testname("unbalanced (many treated): vs psmatch2")

* Few treated, many controls
clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 1.0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) testname("unbalanced (few treated): vs psmatch2")

* SECTION 25: Weight Variable Comparison (vs psmatch2)
print_section "Weight Variable Comparison (vs psmatch2)"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

* Comprehensive comparison via benchmark helper (checks _weight for controls too)
benchmark_psmatch2 treat x1 x2, outcome(y) testname("NN: weight comparison via benchmark")

* SECTION 26: pscore() with Different Methods (vs psmatch2)
print_section "pscore() with Methods (vs psmatch2)"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

* Estimate propensity score externally
logit treat x1 x2
predict double pscore_ext, pr

benchmark_psmatch2 treat, pscore(pscore_ext) outcome(y) kernel testname("pscore() kernel: vs psmatch2")
benchmark_psmatch2 treat, pscore(pscore_ext) outcome(y) radius caliper(0.1) testname("pscore() radius: vs psmatch2")

* SECTION 27: Larger Dataset (vs psmatch2)
print_section "Larger Dataset (vs psmatch2)"

clear
set obs 25000
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen x3 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + 0.1*x3 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 - 0.3*x3 + rnormal()

benchmark_psmatch2 treat x1 x2 x3, outcome(y) testname("25K obs: vs psmatch2")
benchmark_psmatch2 treat x1 x2 x3, outcome(y) kernel testname("25K kernel: vs psmatch2")

* SECTION 28: benchmark_psmatch2 Helper Tests
print_section "benchmark_psmatch2 Helper"

* Use the benchmark_psmatch2 helper for comprehensive comparison

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) testname("benchmark: NN default")

preserve
benchmark_psmatch2 treat x1 x2, outcome(y) neighbor(3) testname("benchmark: NN(3)")
restore
capture drop _pscore _weight _treated _support _nn _id _n1 _pdif

preserve
benchmark_psmatch2 treat x1 x2, outcome(y) kernel testname("benchmark: kernel default")
restore
capture drop _pscore _weight _treated _support _nn _id _n1 _pdif

preserve
benchmark_psmatch2 treat x1 x2, outcome(y) radius caliper(0.1) testname("benchmark: radius 0.1")
restore
capture drop _pscore _weight _treated _support _nn _id _n1 _pdif

preserve
benchmark_psmatch2 treat x1 x2, outcome(y) logit testname("benchmark: logit")
restore
capture drop _pscore _weight _treated _support _nn _id _n1 _pdif

* SECTION 29: Small Sample Edge Cases
print_section "Small Sample Edge Cases"

* Minimal sample
clear
set obs 30
set seed 12345
gen x1 = rnormal()
gen treat = (_n > 15)
gen y = 2*treat + x1 + rnormal()

benchmark_psmatch2 treat x1, outcome(y) testname("small sample (N=30): vs psmatch2")

* Single covariate
clear
set obs 200
set seed 12345
gen x1 = rnormal()
gen treat = (0.5*x1 + rnormal() > 0)
gen y = 2*treat + x1 + rnormal()

benchmark_psmatch2 treat x1, outcome(y) testname("single covariate: vs psmatch2")

* SECTION 30: Combined Options with benchmark_psmatch2
print_section "Additional Combined Options"

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()

benchmark_psmatch2 treat x1 x2, outcome(y) noreplacement ties testname("noreplacement ties: vs psmatch2")
benchmark_psmatch2 treat x1 x2, outcome(y) kernel bwidth(0.2) testname("kernel bwidth(0.2): vs psmatch2")
benchmark_psmatch2 treat x1 x2, outcome(y) radius caliper(0.1) common logit testname("radius common logit: vs psmatch2")
benchmark_psmatch2 treat x1 x2, outcome(y) noreplacement descending common ties testname("descending common ties: vs psmatch2")

* SECTION: Intentional Error Tests
* These tests verify that cpsmatch returns the same error codes as psmatch2
* when given invalid inputs or error conditions.
* Note: psmatch2 is a user-written command (ssc install psmatch2).
* If psmatch2 is not installed, tests compare against expected behavior.
print_section "Intentional Error Tests"

* Check if psmatch2 is installed
capture which psmatch2
local psmatch2_installed = (_rc == 0)

* Variable doesn't exist (expected rc=111: variable not found)
clear
set obs 100
gen treat = runiform() > 0.5
gen x = rnormal()
if `psmatch2_installed' {
    test_error_match, stata_cmd(psmatch2 treat nonexistent_var) ctools_cmd(cpsmatch treat nonexistent_var) testname("nonexistent variable")
}
else {
    capture cpsmatch treat nonexistent_var
    local ctools_rc = _rc
    if `ctools_rc' == 111 {
        test_pass "[error] nonexistent variable (rc=`ctools_rc') [psmatch2 not installed]"
    }
    else if `ctools_rc' != 0 {
        test_fail "[error] nonexistent variable" "expected rc=111, got rc=`ctools_rc' [psmatch2 not installed]"
    }
    else {
        test_fail "[error] nonexistent variable" "should have errored [psmatch2 not installed]"
    }
}

* Treatment variable doesn't exist (expected rc=111: variable not found)
clear
set obs 100
gen x = rnormal()
if `psmatch2_installed' {
    test_error_match, stata_cmd(psmatch2 nonexistent_treat x) ctools_cmd(cpsmatch nonexistent_treat x) testname("nonexistent treatment variable")
}
else {
    capture cpsmatch nonexistent_treat x
    local ctools_rc = _rc
    if `ctools_rc' == 111 {
        test_pass "[error] nonexistent treatment variable (rc=`ctools_rc') [psmatch2 not installed]"
    }
    else if `ctools_rc' != 0 {
        test_fail "[error] nonexistent treatment variable" "expected rc=111, got rc=`ctools_rc' [psmatch2 not installed]"
    }
    else {
        test_fail "[error] nonexistent treatment variable" "should have errored [psmatch2 not installed]"
    }
}

* String treatment variable (expected rc=109: type mismatch, or rc=198: syntax)
clear
set obs 100
gen str10 treat = cond(runiform() > 0.5, "yes", "no")
gen x = rnormal()
if `psmatch2_installed' {
    test_error_match, stata_cmd(psmatch2 treat x) ctools_cmd(cpsmatch treat x) testname("string treatment variable")
}
else {
    capture cpsmatch treat x
    local ctools_rc = _rc
    if `ctools_rc' == 109 | `ctools_rc' == 198 {
        test_pass "[error] string treatment variable (rc=`ctools_rc') [psmatch2 not installed]"
    }
    else if `ctools_rc' != 0 {
        test_fail "[error] string treatment variable" "expected rc=109 or 198, got rc=`ctools_rc' [psmatch2 not installed]"
    }
    else {
        test_fail "[error] string treatment variable" "should have errored [psmatch2 not installed]"
    }
}

* No covariates specified (expected rc=198: syntax error, or rc=100)
clear
set obs 100
gen treat = runiform() > 0.5
if `psmatch2_installed' {
    test_error_match, stata_cmd(psmatch2 treat) ctools_cmd(cpsmatch treat) testname("no covariates specified")
}
else {
    capture cpsmatch treat
    local ctools_rc = _rc
    if `ctools_rc' == 198 | `ctools_rc' == 100 {
        test_pass "[error] no covariates specified (rc=`ctools_rc') [psmatch2 not installed]"
    }
    else if `ctools_rc' != 0 {
        test_fail "[error] no covariates specified" "expected rc=198 or 100, got rc=`ctools_rc' [psmatch2 not installed]"
    }
    else {
        test_fail "[error] no covariates specified" "should have errored [psmatch2 not installed]"
    }
}

* All treated or all control (expected rc=459: no observations, or rc=198, or rc=2000+)
clear
set obs 100
gen treat = 1
gen x = rnormal()
if `psmatch2_installed' {
    test_error_match, stata_cmd(psmatch2 treat x) ctools_cmd(cpsmatch treat x) testname("all treated observations")
}
else {
    capture cpsmatch treat x
    local ctools_rc = _rc
    if `ctools_rc' == 459 | `ctools_rc' == 198 | `ctools_rc' == 2000 | `ctools_rc' == 2001 | `ctools_rc' == 480 {
        test_pass "[error] all treated observations (rc=`ctools_rc') [psmatch2 not installed]"
    }
    else if `ctools_rc' != 0 {
        test_fail "[error] all treated observations" "expected rc=459/198/2000/2001/480, got rc=`ctools_rc' [psmatch2 not installed]"
    }
    else {
        test_fail "[error] all treated observations" "should have errored [psmatch2 not installed]"
    }
}

/* Reused control: s1^2=4, n1=3, sum(w0^2)=5. As in psmatch2 4.1.0, s0^2 is
   the variance of every control on support, the unused third one (y=1000)
   included: 990052/3 (4.0.12 took the two used controls, 18), so
   SE^2=4/3+(990052/3)*5/9=4950296/27.
   Direct inference fixtures cover reused controls, constant outcomes, and an
   undefined SE when only one treated observation remains. */
clear
input byte treat double(ps y)
0 .1 2
0 .8 8
1 .11 1
1 .12 3
1 .79 5
0 .99 1000
end
capture noisily {
    cpsmatch treat, pscore(ps) outcome(y)
    assert reldif(r(att_se),sqrt(4950296/27)) < 1e-12
    assert reldif(r(att_t),-1/sqrt(4950296/27)) < 1e-12
    assert r(seatt) == r(att_se)
    assert _weight[1] == 2 & _weight[2] == 1 & missing(_weight[6])
}
if _rc test_fail "inference with reused control" "r(`=_rc')"
else test_pass "inference with reused control"
foreach scale in 1e-12 1e12 {
    gen double scaled_y = y*`scale'
    benchmark_psmatch2 treat, pscore(ps) outcome(scaled_y) ///
        testname("inference outcome scale `scale'")
    drop scaled_y
}
replace y = 4
capture noisily {
    cpsmatch treat, pscore(ps) outcome(y)
    assert r(att) == 0 & r(att_se) == 0 & missing(r(att_t))
}
if _rc test_fail "inference with constant outcomes" "r(`=_rc')"
else test_pass "inference with constant outcomes"
drop in 4/5
capture noisily {
    cpsmatch treat, pscore(ps) outcome(y)
    assert r(att) == 0 & missing(r(att_se)) & missing(r(att_t))
}
if _rc test_fail "inference with singleton match" "r(`=_rc')"
else test_pass "inference with singleton match"

/* Two neighbors produce control weights (1, 1.5, .5), so
   s0^2=84 and sum(w0^2)=3.5. SE^2=4/3+84*3.5/9=34. */
clear
input byte treat double(ps y)
0 .1 2
0 .5 8
0 .9 20
1 .11 1
1 .12 3
1 .8 5
end
capture noisily {
    cpsmatch treat, pscore(ps) outcome(y) neighbor(2)
    assert reldif(r(att_se),sqrt(34)) < 1e-12
    assert reldif(r(att_t),-5/sqrt(34)) < 1e-12
    assert r(seatt) == r(att_se)
    assert _weight[1] == 1 & _weight[2] == 1.5 & _weight[3] == .5
}
if _rc test_fail "inference with fractional control weights" "r(`=_rc')"
else test_pass "inference with fractional control weights"
benchmark_psmatch2 treat, pscore(ps) outcome(y) neighbor(2) ///
    testname("fractional-weight inference vs psmatch2")

/* psmatch2's Unmatched row uses regress, including for unequal group sizes
   and singleton groups. Check the actual displayed SE and t-statistic.
   The table is wider than 80 columns, so widen the line to keep each row on
   one logged line regardless of the caller's linesize. */
local caller_linesize = c(linesize)
set linesize 255
foreach sample in unequal singleton_treated singleton_control {
    clear
    set obs 5
    gen byte treat = _n > 2
    gen double ps = cond(_n==1,.1,cond(_n==2,.8,cond(_n==3,.11,cond(_n==4,.12,.79))))
    gen double y = cond(_n==1,2,cond(_n==2,8,2*_n-5))
    if "`sample'" == "singleton_treated" drop in 4/5
    if "`sample'" == "singleton_control" drop in 2
    regress y treat
    local expected_se : display %12.6g _se[treat]
    local expected_t : display %9.2f _b[treat]/_se[treat]
    tempfile output_log
    tempname output_name output_handle
    log using "`output_log'", text replace name(`output_name')
    capture noisily cpsmatch treat, pscore(ps) outcome(y)
    local match_rc = _rc
    log close `output_name'
    local found = 0
    local displayed_se = .
    local displayed_t = .
    file open `output_handle' using "`output_log'", read text
    file read `output_handle' line
    while r(eof) == 0 {
        if strpos(`"`line'"', "Unmatched |") {
            local row = substr(`"`line'"', strpos(`"`line'"', "|")+1, .)
            local displayed_se : word 4 of `row'
            local displayed_t : word 5 of `row'
            local found = 1
        }
        file read `output_handle' line
    }
    file close `output_handle'
    if `match_rc' == 0 & `found' & ///
        `displayed_se' == `expected_se' & `displayed_t' == `expected_t' {
        test_pass "unmatched inference `sample'"
    }
    else test_fail "unmatched inference `sample'" "displayed SE/t differ from regress"
}
set linesize `caller_linesize'

* _weight is missing for unused controls and rows off support, as psmatch2
* leaves it, so "if _weight<." selects the matched sample.
print_section "_weight missing pattern"
clear
set obs 600
set seed 4242
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()
gen byte half = mod(_n, 2)
foreach opts in "" "neighbor(3)" "caliper(0.01)" "radius caliper(0.1)" "kernel" ///
    "kernel kerneltype(biweight)" "kernel kerneltype(uniform)" "kernel kerneltype(tricube)" ///
    "common" "logit" "neighbor(3) common logit" "kernel common" "radius caliper(0.05) common" {
    foreach sample in "" "if half" {
        capture drop _pscore _weight _treated _support _nn _id _n1 _n2 _n3 _pdif _y
        capture drop ref_weight
        quietly psmatch2 treat x1 x2 `sample', outcome(y) `opts'
        quietly gen double ref_weight = _weight
        capture drop _pscore _weight _treated _support _nn _id _n1 _n2 _n3 _pdif _y
        quietly cpsmatch treat x1 x2 `sample', outcome(y) `opts'
        assert_var_equal _weight ref_weight $DEFAULT_SIGFIGS "_weight equals psmatch2: `opts' `sample'"
    }
}
capture drop _pscore _weight _treated _support _nn _id _n1 _n2 _n3 _pdif _y ref_weight
* SECTION: psmatch2's matching rules, match by match
* _cpsm_parity runs psmatch2 and cpsmatch with the same options and compares
* r(att) and its standard error, _support, the control weights (psmatch2's
* missing as 0), and for nearest-neighbor matching each treated row's first
* match and number of matches. psmatch2 itself is the reference: without
* replacement its greedy forward scan (match_pscore), the first control of a
* tied run, a strict caliper, and kernel weights over every control with
* caliper() ignored.
capture program drop _cpsm_parity
program define _cpsm_parity
    syntax varlist(numeric fv), testname(string) [OUTcome(varname) OPTions(string)]
    gettoken treat covars : varlist
    tempvar obs ref_w ref_s ref_nn ref_m byid
    quietly gen long `obs' = _n
    local outopt = cond("`outcome'" != "", "outcome(`outcome')", "")
    capture quietly psmatch2 `treat' `covars', `outopt' `options'
    local rc_ref = _rc
    local att_ref = r(att)
    local se_ref = r(seatt)
    local has_nn = 0
    if !`rc_ref' {
        quietly gen double `ref_w' = cond(missing(_weight), 0, _weight)
        quietly gen byte `ref_s' = _support
        capture confirm variable _n1
        if !_rc {
            local has_nn = 1
            quietly gen double `ref_nn' = cond(missing(_nn), 0, _nn)
            sort _id
            quietly gen long `byid' = `obs'
            quietly gen long `ref_m' = `byid'[_n1] if _n1 < .
            sort `obs'
        }
    }
    capture drop _pscore _weight _treated _support _nn _id _pdif
    capture drop _n*
    if "`outcome'" != "" capture drop _`outcome'
    capture quietly cpsmatch `treat' `covars', `outopt' `options'
    local rc_ct = _rc
    if `rc_ref' | `rc_ct' {
        if `rc_ref' == `rc_ct' test_pass "`testname': same error"
        else test_fail "`testname'" "rc psmatch2=`rc_ref' cpsmatch=`rc_ct'"
        exit
    }
    local att_ct = r(att)
    local se_ct = r(att_se)
    local bad
    foreach stat in att se {
        if missing(``stat'_ref') | missing(``stat'_ct') {
            if missing(``stat'_ref') != missing(``stat'_ct') local bad `bad' `stat':`=``stat'_ref''!=`=``stat'_ct''
        }
        else {
            sigfigs ``stat'_ref' ``stat'_ct'
            if r(sigfigs) < $DEFAULT_SIGFIGS local bad `bad' `stat':`=``stat'_ref''!=`=``stat'_ct''
        }
    }
    quietly count if _support != `ref_s'
    if r(N) local bad `bad' _support:`r(N)'
    tempvar wsf
    quietly gen double `wsf' = cond(missing(_weight), 0, _weight)
    quietly count if _treated == 0 & reldif(`wsf', `ref_w') > 10^-$DEFAULT_SIGFIGS
    if r(N) local bad `bad' _weight:`r(N)'
    if `has_nn' {
        * Each row's first match as an observation number, from _id and _n1
        * as both commands define them
        tempvar ct_m
        sort _id
        quietly replace `byid' = `obs'
        quietly gen long `ct_m' = `byid'[_n1] if _n1 < .
        sort `obs'
        quietly count if _treated == 1 & cond(missing(_nn), 0, _nn) != `ref_nn'
        if r(N) local bad `bad' _nn:`r(N)'
        quietly count if _treated == 1 & `ref_m' < . & `ct_m' != `ref_m'
        if r(N) local bad `bad' match:`r(N)'
        quietly count if _treated == 1 & `ref_m' >= . & `ct_m' < .
        if r(N) local bad `bad' unmatched:`r(N)'
    }
    if "`bad'" == "" test_pass "`testname'"
    else test_fail "`testname'" "`bad'"
    capture drop _pscore _weight _treated _support _nn _id
end

* Without replacement: the 5-row case where the forward scan passes over a
* closer control on the left
clear
input t ps y
0 .25 10
0 .30 20
0 .50 40
1 .29 100
1 .31 200
end
_cpsm_parity t, outcome(y) options(pscore(ps) noreplacement) testname("norepl: forward scan")
_cpsm_parity t, outcome(y) options(pscore(ps) noreplacement descending) testname("norepl: forward scan, descending")
* Ordinary continuous data, many seeds
forvalues s = 1/20 {
    clear
    quietly set obs 500
    set seed `s'
    gen x1 = rnormal()
    gen x2 = rnormal()
    gen treat = (0.8*x1 + 0.5*x2 + rnormal() > 0.3)
    gen y = 2*treat + x1 + 0.5*x2 + rnormal()
    _cpsm_parity treat x1 x2, outcome(y) options(noreplacement) testname("norepl: seed `s'")
    if mod(`s', 4) == 0 {
        _cpsm_parity treat x1 x2, outcome(y) options(noreplacement descending) testname("norepl descending: seed `s'")
        _cpsm_parity treat x1 x2, outcome(y) options(noreplacement caliper(.01)) testname("norepl caliper: seed `s'")
    }
}
* Tied scores: noreplacement with and without ties, default and neighbor(k)
foreach s in 12345 2 3 {
    clear
    set seed `s'
    quietly set obs 2000
    gen t = runiform() < .3
    gen ps = round(runiform()*.6 + .2*t, .01)
    gen y = rnormal() + 2*t + 10*ps
    foreach o in "" "ties" "noreplacement" "noreplacement ties" "neighbor(3)" "caliper(.005)" "noreplacement caliper(.005)" {
        _cpsm_parity t, outcome(y) options(pscore(ps) `o') testname("tied scores `s': `o'")
    }
}
* Tied runs and the caliper boundary
clear
input t ps y
0 .2 10
0 .2 20
1 .3 50
end
foreach o in "" "noreplacement" "ties" {
    _cpsm_parity t, outcome(y) options(pscore(ps) `o') testname("tied run below: `o'")
}
clear
input t ps y
0 .2 10
0 .2 20
0 .2 40
1 .3 50
end
_cpsm_parity t, outcome(y) options(pscore(ps) neighbor(2)) testname("tied run below: neighbor(2)")
clear
input t ps y
0 .25 10
1 .5 50
end
foreach o in "" "noreplacement" {
    _cpsm_parity t, outcome(y) options(pscore(ps) caliper(.25) `o') testname("caliper boundary: `o'")
}
* Kernel matching: the normal kernel over every control, caliper() ignored
clear
input t ps y
0 .1 0
0 .2 10
1 .7 5
end
_cpsm_parity t, outcome(y) options(pscore(ps) kernel kerneltype(normal)) testname("normal kernel: far control")
clear
quietly set obs 102
gen t = _n == 102
gen ps = cond(_n == 1, .5 - 5.9*.06, cond(_n <= 101, .5 - 6.5*.06, .5))
gen y = cond(_n == 1, 0, cond(_n <= 101, 100, 1000))
_cpsm_parity t, outcome(y) options(pscore(ps) kernel kerneltype(normal)) testname("normal kernel: weight beyond 6 bandwidths")
clear
set seed 1
quietly set obs 400
gen t = runiform() < .4
gen ps = runiform()*.5 + .2*t
gen y = rnormal() + ps*5 + t
_cpsm_parity t, outcome(y) options(pscore(ps) kernel caliper(.02)) testname("kernel ignores caliper")
_cpsm_parity t, outcome(y) options(pscore(ps) kernel kerneltype(normal)) testname("normal kernel: dense")
_cpsm_parity t, outcome(y) options(pscore(ps) kernel kerneltype(normal) caliper(.02)) testname("normal kernel ignores caliper")

* psmatch2's option checks and domains: errors, caliper sign, method precedence
clear
set seed 31
quietly set obs 200
gen x = rnormal()
gen t = runiform() < invlogit(x)
gen y = 1 + t + x + rnormal()
gen ps = invlogit(x)
gen dx = floor(3*runiform())
replace x = . in 1/20
_cpsm_parity t x, outcome(y) options(pscore(ps)) testname("pscore() with covariates rejected")
_cpsm_parity t, outcome(y) options(pscore(ps) descending) testname("descending without noreplacement rejected")
_cpsm_parity t, outcome(y) options(pscore(ps) descending ties) testname("descending ties without noreplacement rejected")
foreach o in "" "noreplacement" "radius" "ties" "neighbor(2)" {
    _cpsm_parity t, outcome(y) options(pscore(ps) caliper(-.1) `o') testname("negative caliper: `o'")
}
foreach k in normal epan uniform {
    _cpsm_parity t, outcome(y) options(pscore(ps) kernel kerneltype(`k') bwidth(-.06)) testname("negative bwidth: `k'")
}
_cpsm_parity t, outcome(y) options(pscore(ps) kernel radius caliper(.1)) testname("kernel radius is radius")
_cpsm_parity t, outcome(y) options(pscore(ps) radius kernel kerneltype(normal) caliper(.1)) testname("radius kernel kerneltype(normal) is radius")
* Factor-variable covariates and psmatch2's per-outcome returns
_cpsm_parity t i.dx, outcome(y) testname("factor-variable covariates")
_cpsm_parity t i.dx c.ps#c.ps, outcome(y) options(logit) testname("factor-variable interactions, logit")
capture drop _*
capture quietly cpsmatch t, pscore(ps) outcome(y)
if _rc == 0 & r(att_y) == r(att) & r(seatt_y) == r(seatt) & !missing(r(att_y)) test_pass "r(att_y) and r(seatt_y)"
else test_fail "r(att_y) and r(seatt_y)" "rc=`=_rc' att_y=`=r(att_y)' att=`=r(att)' seatt_y=`=r(seatt_y)'"
* No treated observations (treatment coded 0/2), in a fresh scalar state
clear
set seed 32
quietly set obs 50
gen p = runiform()
gen t = 2*(_n > 25)
gen y = rnormal()
_cpsm_parity t, outcome(y) options(pscore(p)) testname("no treated observations")
capture drop _*
scalar drop _all
capture quietly cpsmatch t, pscore(p) outcome(y)
local rc = _rc
local nt = r(n_treated)
local cmin = r(common_min)
local cmax = r(common_max)
* r(common_min) and r(common_max) are the control score range
quietly summarize p if t == 0
local pmin = r(min)
local pmax = r(max)
if `rc' == 0 & `nt' == 0 & "`cmin'" == "`pmin'" & "`cmax'" == "`pmax'" test_pass "no treated observations: fresh session"
else test_fail "no treated observations: fresh session" "rc=`rc' common_min=`cmin' (`pmin') common_max=`cmax' (`pmax')"

* P3-9/P3-10: psmatch2's treatment coding. psmatch2 runs on any coding:
* _treated == 1 is matched to _treated == 0 (gen byte _treated, so 1.5 is
* treated and .5 a control); other codes stay in the sample, on support, with
* _weight = _treated; an all-zero or all-one treatment runs with a missing
* ATT. Every generated variable is compared on every row, with the results.
capture program drop _cpsm_codes
program define _cpsm_codes
    syntax varname, testname(string) [OPTions(string) REFerence(string) ROWS(string)]
    if `"`rows'"' == "" local rows 1
    local treat `varlist'
    tempvar obs ref_tr ref_s ref_w ref_ps ref_nn ref_m byid
    quietly gen long `obs' = _n
    if "`reference'" == "" local reference `treat'
    capture quietly psmatch2 `reference', outcome(y) `options'
    local rc_ref = _rc
    foreach r in att seatt att_y seatt_y {
        local `r'_ref = r(`r')
    }
    if !`rc_ref' {
        quietly gen double `ref_tr' = _treated
        quietly gen double `ref_s' = _support
        quietly gen double `ref_w' = _weight
        quietly gen double `ref_ps' = _pscore
        * _nn and _n1 exist for nearest-neighbor matching
        capture confirm variable _n1
        local has_nn = !_rc
        if `has_nn' {
            quietly gen double `ref_nn' = cond(missing(_nn), 0, _nn)
            sort _id
            quietly gen long `byid' = `obs'
            quietly gen long `ref_m' = `byid'[_n1] if _n1 < .
            sort `obs'
        }
    }
    capture drop _pscore _weight _treated _support _nn _id _n* _pdif _y
    capture quietly cpsmatch `treat', outcome(y) `options'
    local rc_ct = _rc
    if `rc_ref' | `rc_ct' {
        if `rc_ref' == `rc_ct' test_pass "`testname': same error"
        else test_fail "`testname'" "rc psmatch2=`rc_ref' cpsmatch=`rc_ct'"
        capture drop _pscore _weight _treated _support _nn _id
        exit
    }
    local bad
    foreach r in att seatt att_y seatt_y {
        local `r'_ct = r(`r')
    }
    foreach r in att seatt att_y seatt_y {
        local ct ``r'_ct'
        if missing(``r'_ref') | missing(`ct') {
            if "``r'_ref'" != "`ct'" local bad `bad' `r':``r'_ref'/`ct'
        }
        else {
            sigfigs ``r'_ref' `ct'
            if r(sigfigs) < $DEFAULT_SIGFIGS local bad `bad' `r':``r'_ref'/`ct'
        }
    }
    foreach v in _treated _support _weight _pscore {
        local ref = cond("`v'" == "_treated", "`ref_tr'", cond("`v'" == "_support", "`ref_s'", ///
            cond("`v'" == "_weight", "`ref_w'", "`ref_ps'")))
        quietly count if !(`v' == `ref' | reldif(`v', `ref') <= 10^-$DEFAULT_SIGFIGS) & (`rows')
        if r(N) local bad `bad' `v':`r(N)'
    }
    if `has_nn' {
        * Each row's first match as an observation number, from _id and _n1
        * as both commands define them
        tempvar ct_m
        sort _id
        quietly replace `byid' = `obs'
        quietly gen long `ct_m' = `byid'[_n1] if _n1 < .
        sort `obs'
        quietly count if _treated == 1 & cond(missing(_nn), 0, _nn) != `ref_nn'
        if r(N) local bad `bad' _nn:`r(N)'
        quietly count if _treated == 1 & `ref_m' < . & `ct_m' != `ref_m'
        if r(N) local bad `bad' match:`r(N)'
        quietly count if _treated == 1 & `ref_m' >= . & `ct_m' < .
        if r(N) local bad `bad' unmatched:`r(N)'
    }
    if "`bad'" == "" test_pass "`testname'"
    else test_fail "`testname'" "`bad'"
    capture drop _pscore _weight _treated _support _nn _id
end
foreach coding in "0 2" "0 1 2" "0" "1" "1 2" "0 1 300" "0 1 1.5" "0 .5 1" {
    foreach method in "" "kernel" "radius caliper(.2)" "neighbor(2)" "common" "noreplacement" ///
        "ties" "kernel kerneltype(normal)" "common radius caliper(.1)" {
        clear
        set seed 7
        quietly set obs 40
        gen ps = runiform()
        gen y = rnormal()
        local nc : word count `coding'
        gen double t = real(word("`coding'", 1 + mod(_n, `nc')))
        replace ps = . in 40
        _cpsm_codes t, options(pscore(ps) `method') testname("P3-9/10 coding `coding': `method'")
    }
}
* An all-zero treatment with covariates fails in the score model, as in psmatch2
clear
set seed 8
quietly set obs 40
gen x = rnormal()
gen y = rnormal()
gen t = 0
_cpsm_codes t, options(x) testname("P3-9 all-zero treatment, estimated score")
* psmatch2 assumes every other code sorts after the controls: a code below
* zero enters its positional control and treated ranges (rows coded -1 are
* matched as controls and high-score controls as treated), so its results are
* not psmatch2's coding rule. cpsmatch keeps such rows out of matching, on
* support with _weight = _treated; the reference is psmatch2 on the 0/1 rows,
* with those rows' own values.
clear
set seed 9
quietly set obs 40
gen ps = runiform()
gen y = rnormal()
gen double t = real(word("0 1 -1", 1 + mod(_n, 3)))
gen double t01 = cond(t >= 0, t, .)
foreach method in "" "kernel" "radius caliper(.2)" "noreplacement" {
    _cpsm_codes t, options(pscore(ps) `method') reference(t01) rows(t >= 0) ///
        testname("P3-10 negative code: `method'")
}
capture drop _*
cpsmatch t, pscore(ps) outcome(y)
capture assert _support == 1 & _weight == -1 & _nn == 0 & missing(_n1) if t == -1
if _rc test_fail "P3-10 negative code: generated variables" "rows coded -1"
else test_pass "P3-10 negative code: generated variables"

* SUMMARY
do "validation/support/audit_four_regressions.do" cpsmatch
noi print_summary "cpsmatch"
}

* Reached only after the complete component script.
global CTOOLS_COMPONENT_COMPLETE "cpsmatch"
    global CTOOLS_CASE_COMPLETE "cpsmatch"
    exit
}

if "`__case'" == "cpsmatch_statistics" {
/* Compare the new sufficient statistics to Stata on the actual matching
   outputs. Matching weights are held fixed, so dynamic kernel reductions
   cannot disguise a statistics discrepancy. Existing precision policy applies. */
capture do "validation/support/validate_setup.do"
if _rc do "validate_setup.do"

program define statistics_equal
    args actual expected name
    if `actual'==`expected' test_pass "`name'"
    else assert_scalar_equal `actual' `expected' $DEFAULT_SIGFIGS "`name'"
end

program define check_cpsmatch_statistics
    args name
    quietly summarize y if _treated==1 & _support==1
    local expected_mean=r(mean)
    local expected_n=r(N)
    local expected_var=r(Var)
    statistics_equal `=scalar(_cpsmatch_y1)' `expected_mean' "`name': supported treated mean"
    statistics_equal `=scalar(_cpsmatch_n1)' `expected_n' "`name': supported treated N"
    statistics_equal `=scalar(_cpsmatch_var1)' `expected_var' "`name': supported treated variance"
    quietly summarize y if _treated==0 & _support==1 [aw=_weight]
    local expected_mean=r(mean)
    local expected_n=r(N)
    local expected_var=r(Var)
    statistics_equal `=scalar(_cpsmatch_y0)' `expected_mean' "`name': weighted control mean"
    statistics_equal `=scalar(_cpsmatch_n0)' `expected_n' "`name': weighted control N"
    quietly summarize y if _treated==0 & _weight>0 & _weight<.
    statistics_equal `=scalar(_cpsmatch_var0)' `=r(Var)' "`name': unweighted used-control variance"
    tempvar w2
    quietly generate double `w2' = _weight^2 if _treated==0
    quietly summarize `w2', meanonly
    statistics_equal `=scalar(_cpsmatch_w2)' `=r(sum)' "`name': squared reuse weights"
    forvalues arm=0/1 {
        quietly summarize y if _treated==`arm'
        local expected_mean=r(mean)
        local expected_n=r(N)
        local expected_var=r(Var)
        statistics_equal `=scalar(_cpsmatch_y`arm'_u)' `expected_mean' "`name': unmatched mean `arm'"
        statistics_equal `=scalar(_cpsmatch_n`arm'_u)' `expected_n' "`name': unmatched N `arm'"
        statistics_equal `=scalar(_cpsmatch_var`arm'_u)' `expected_var' "`name': unmatched variance `arm'"
        quietly count if _treated==`arm' & _support==1
        statistics_equal `=scalar(_cpsmatch_n`arm'_on)' `=r(N)' "`name': support on `arm'"
        quietly count if _treated==`arm' & _support==0
        statistics_equal `=scalar(_cpsmatch_n`arm'_off)' `=r(N)' "`name': support off `arm'"
    }
end

foreach sample in ordinary shifted tiny large constant missing restricted ties noreplace common empty fractional_codes {
    clear
    set seed 881823
    quietly set obs 2000
    quietly gen long id = _n
    quietly gen double ps = runiform()
    quietly gen double treatment = mod(_n,2)
    quietly gen double y = rnormal()+2*treatment
    local options "neighbor(5)"
    local restriction ""
    if "`sample'"=="shifted" quietly replace y = 1e12 + y/1000
    if "`sample'"=="tiny" quietly replace y = y*1e-140
    if "`sample'"=="large" quietly replace y = y*1e140
    if "`sample'"=="constant" quietly replace y = 3
    if "`sample'"=="missing" {
        quietly replace y = .a if mod(id,17)==0
        quietly replace ps = . if mod(id,19)==0
    }
    if "`sample'"=="restricted" local restriction "if mod(id,3)!=0 in 11/1900"
    if "`sample'"=="ties" {
        quietly replace ps = round(ps,.05)
        local options "ties neighbor(3)"
    }
    if "`sample'"=="noreplace" local options "noreplacement descending"
    if "`sample'"=="common" {
        quietly replace ps = ps/2 if treatment==0
        local options "common caliper(.01)"
    }
    if "`sample'"=="empty" {
        quietly replace ps = treatment
        local options "caliper(.01)"
    }
    if "`sample'"=="fractional_codes" quietly replace treatment = .4 if treatment==1
    foreach team in 1 4 {
        quietly cpsmatch treatment `restriction', pscore(ps) outcome(y) `options' threads(`team')
        check_cpsmatch_statistics "`sample'-`team'"
    }
}

foreach kernel in epan normal biweight uniform tricube {
    clear
    set seed 18731
    quietly set obs 1000
    quietly gen double ps=runiform()
    quietly gen byte treatment=mod(_n,2)
    quietly gen double y=rnormal()+treatment
    quietly cpsmatch treatment, pscore(ps) outcome(y) kernel kerneltype(`kernel') threads(4)
    check_cpsmatch_statistics "kernel-`kernel'"
}
quietly cpsmatch treatment, pscore(ps) outcome(y) radius caliper(.1) threads(4)
check_cpsmatch_statistics "radius"

/* Kernel weights from the direct pass (normal kernel) are the same bits for
   any number of threads and on every run: 20,000 targets take the threaded
   pass, and each donor's weight is summed in target order. */
clear
set seed 4421
quietly set obs 40000
quietly gen double ps = runiform()
quietly gen byte treatment = mod(_n, 2)
quietly gen double y = rnormal() + treatment
foreach effect in "" "ate" {
    quietly cpsmatch treatment, pscore(ps) outcome(y) kernel kerneltype(normal) bwidth(.01) `effect' threads(1)
    quietly gen double w_ref = _weight
    local same 1
    foreach run in 1 2 {
        quietly cpsmatch treatment, pscore(ps) outcome(y) kernel kerneltype(normal) bwidth(.01) `effect' threads(4)
        quietly count if _weight != w_ref & !(missing(_weight) & missing(w_ref))
        if r(N) local same 0
    }
    drop w_ref
    if `same' test_pass "normal-kernel weights identical across threads and runs `effect'"
    else test_fail "normal-kernel weights identical across threads and runs `effect'" "_weight differs"
}

/* A call without outcome must refresh support counts and clear moment results. */
quietly cpsmatch treatment, pscore(ps) common threads(4)
assert missing(scalar(_cpsmatch_y1)) & missing(scalar(_cpsmatch_y0))
assert scalar(_cpsmatch_n1)==0 & scalar(_cpsmatch_n0)==0
forvalues arm=0/1 {
    quietly count if _treated==`arm' & _support==1
    assert scalar(_cpsmatch_n`arm'_on)==r(N)
}
test_pass "no-outcome statistics reset"
print_summary "cpsmatch_statistics"
di "CPSMATCH_STATISTICS_COMPLETE"
    global CTOOLS_CASE_COMPLETE "cpsmatch_statistics"
    exit
}

di as error "Unknown cpsmatch case: `__case'"
exit 198
