* cpsmatch against psmatch2 (ssc install psmatch2), all matching methods
do "tests/stata/lib/validate_setup.do"
set seed 12345

quietly {

noi di as text "Running validation tests for cpsmatch..."

* psmatch2 is the reference: without it the file stops here
capture which psmatch2
if _rc != 0 {
    noi di as error "psmatch2 not installed - skipping comparison tests"
    noi di as error "Install with: ssc install psmatch2"
    test_fail "psmatch2 availability" "not installed"
    noi print_summary "cpsmatch"
}
test_pass "psmatch2 available"

* The common design: obs() rows from seed(), treatment where treat() holds
capture program drop _cpsm_data
program define _cpsm_data
    syntax [, obs(integer 500) seed(integer 12345) treat(string)]
    if `"`treat'"' == "" local treat "0.3*x1 + 0.2*x2 + rnormal() > 0"
    clear
    set obs `obs'
    set seed `seed'
    gen x1 = rnormal()
    gen x2 = rnormal()
    gen treat = (`treat')
    gen y = 2*treat + x1 + 0.5*x2 + rnormal()
end

* Plugin test: it runs and gives psmatch2's score, weights and support
_cpsm_data, treat(0.5 + 0.3*x1 + 0.2*x2 + rnormal() > 0.5)
quietly psmatch2 treat x1 x2
foreach v in _pscore _weight _support {
    quietly gen double ref`v' = `v'
}
capture drop _pscore _weight _treated _support _nn _id _n1 _pdif
capture noisily cpsmatch treat x1 x2
if _rc != 0 {
    local errc = _rc
    test_fail "cpsmatch plugin load" "plugin returned error `errc'"
    noi print_summary "cpsmatch"
}
local bad
foreach v in _pscore _weight _support {
    quietly count if !(`v' == ref`v' | reldif(`v', ref`v') <= 10^-$DEFAULT_SIGFIGS)
    if r(N) local bad `bad' `v':`r(N)'
}
if "`bad'" == "" test_pass "cpsmatch plugin loads and runs"
else test_fail "cpsmatch plugin loads and runs" "differs from psmatch2: `bad'"

* Basic functionality and return values

_cpsm_data, treat(0.5 + 0.3*x1 + 0.2*x2 + rnormal() > 0.5)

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
* The other returns, from psmatch2's outputs: the rows used, each arm, the
* treated rows on and off support, the control score range
quietly count if _treated < .
local psm2_N = r(N)
quietly count if _treated == 1
local psm2_treated_all = r(N)
quietly count if _treated == 0
local psm2_controls_all = r(N)
quietly count if _treated == 1 & _support == 0
local psm2_off = r(N)
quietly summarize _pscore if _treated == 0, meanonly
local psm2_cmin = r(min)
local psm2_cmax = r(max)
foreach v in _pscore _weight _support {
    quietly gen double psm2`v' = `v'
}

* Clean up psmatch2 variables before running cpsmatch
capture drop _pscore _weight _treated _support _nn _id _n1 _pdif _y

capture noisily cpsmatch treat x1 x2, outcome(y)
local cps_rc = _rc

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

* The variables it creates are psmatch2's
foreach v in _pscore _weight _support {
    capture confirm numeric variable `v'
    if !_rc {
        quietly count if !(`v' == psm2`v' | reldif(`v', psm2`v') <= 10^-$DEFAULT_SIGFIGS)
        if r(N) local nbad = r(N)
        else local nbad 0
    }
    else local nbad "absent"
    if "`nbad'" == "0" test_pass "creates `v' variable"
    else test_fail "creates `v'" "`nbad' rows differ from psmatch2's"
}

capture {
    sum _pscore, meanonly
    assert r(min) >= 0 & r(max) <= 1
    sum psm2_pscore, meanonly
    local pmin = r(min)
    local pmax = r(max)
    sum _pscore, meanonly
    assert reldif(r(min), `pmin') <= 10^-$DEFAULT_SIGFIGS & reldif(r(max), `pmax') <= 10^-$DEFAULT_SIGFIGS
}
if !_rc test_pass "pscores in [0,1] range"
else test_fail "pscores range" "outside [0,1] or not psmatch2's range"

* Every scalar return against psmatch2's results: the counts exactly, the
* score range, ATT, its standard error and t to DEFAULT_SIGFIGS
local all_scalars_ok = `cps_rc' == 0
local psm2_att_t = `psm2_att' / `psm2_att_se'
foreach pair in "N N" "n_treated treated_all" "n_controls controls_all" "n_matched n_treated" ///
    "n_off_support off" {
    gettoken c r : pair
    local r = strtrim("`r'")
    if `cps_`c'' != `psm2_`r'' local all_scalars_ok = 0
}
foreach pair in "common_min cmin" "common_max cmax" "att att" "att_se att_se" "att_t att_t" {
    gettoken c r : pair
    local r = strtrim("`r'")
    if missing(`cps_`c'') | missing(`psm2_`r'') local all_scalars_ok = 0
    else if reldif(`cps_`c'', `psm2_`r'') > 10^-$DEFAULT_SIGFIGS local all_scalars_ok = 0
}

if `all_scalars_ok' test_pass "returns all scalar values (N, n_treated, n_controls, n_matched, n_off_support, common_min, common_max, att, att_se, att_t)"
else test_fail "scalar returns" "rc=`cps_rc' N=`cps_N'/`psm2_N' n_treated=`cps_n_treated'/`psm2_treated_all' n_controls=`cps_n_controls'/`psm2_controls_all' n_matched=`cps_n_matched'/`psm2_n_treated' n_off=`cps_n_off_support'/`psm2_off' common=`cps_common_min',`cps_common_max'/`psm2_cmin',`psm2_cmax' att=`cps_att'/`psm2_att' se=`cps_att_se'/`psm2_att_se' t=`cps_att_t'/`psm2_att_t'"
capture drop psm2_*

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

* One method each, on data drawn afresh
_cpsm_data
assert_same_psmatch2 treat x1 x2, outcome(y) testname("NN: vs psmatch2")
_cpsm_data
assert_same_psmatch2 treat x1 x2, outcome(y) neighbor(3) testname("NN(3): vs psmatch2")
_cpsm_data
assert_same_psmatch2 treat x1 x2, outcome(y) kernel testname("Kernel: vs psmatch2")
_cpsm_data
assert_same_psmatch2 treat x1 x2, outcome(y) radius caliper(0.1) testname("Radius: vs psmatch2")
_cpsm_data
assert_same_psmatch2 treat x1 x2, outcome(y) common testname("Common support: vs psmatch2")
_cpsm_data
assert_same_psmatch2 treat x1 x2, outcome(y) noreplacement testname("Noreplacement: vs psmatch2")
_cpsm_data
assert_same_psmatch2 treat x1 x2, outcome(y) logit testname("Logit: vs psmatch2")

* Large datasets

_cpsm_data, obs(10000)

assert_same_psmatch2 treat x1 x2, outcome(y) testname("10K obs: vs psmatch2")

* if/in Conditions

_cpsm_data, obs(1000)
gen group = mod(_n, 2)

assert_same_psmatch2 treat x1 x2 if group == 1, outcome(y) testname("if condition: vs psmatch2")
assert_same_psmatch2 treat x1 x2 in 1/400, outcome(y) testname("in condition: vs psmatch2")
assert_same_psmatch2 treat x1 x2 if group == 1 in 1/600, outcome(y) testname("if/in combined: vs psmatch2")

* Pre-estimated Propensity Score

_cpsm_data

* Estimate propensity score externally
probit treat x1 x2
predict double pscore_ext, pr

assert_same_psmatch2 treat, pscore(pscore_ext) outcome(y) testname("pscore(): vs psmatch2")

* Kernel Types

_cpsm_data

assert_same_psmatch2 treat x1 x2, outcome(y) kernel kerneltype(normal) testname("kernel(normal): vs psmatch2")
assert_same_psmatch2 treat x1 x2, outcome(y) kernel kerneltype(biweight) testname("kernel(biweight): vs psmatch2")
assert_same_psmatch2 treat x1 x2, outcome(y) kernel kerneltype(uniform) testname("kernel(uniform): vs psmatch2")
assert_same_psmatch2 treat x1 x2, outcome(y) kernel kerneltype(tricube) testname("kernel(tricube): vs psmatch2")

* Bandwidth

_cpsm_data

assert_same_psmatch2 treat x1 x2, outcome(y) kernel bwidth(0.08) testname("bwidth(0.08): vs psmatch2")
assert_same_psmatch2 treat x1 x2, outcome(y) kernel bwidth(0.03) testname("bwidth(0.03): vs psmatch2")

* Ties

_cpsm_data

assert_same_psmatch2 treat x1 x2, outcome(y) ties testname("ties: vs psmatch2")

* Descending

_cpsm_data

assert_same_psmatch2 treat x1 x2, outcome(y) noreplacement descending testname("descending: vs psmatch2")

* Combined Options

_cpsm_data

assert_same_psmatch2 treat x1 x2, outcome(y) neighbor(3) common logit testname("neighbor(3) common logit: vs psmatch2")
assert_same_psmatch2 treat x1 x2, outcome(y) kernel common testname("kernel common: vs psmatch2")
assert_same_psmatch2 treat x1 x2, outcome(y) radius caliper(0.05) common testname("radius caliper(0.05) common: vs psmatch2")

* cpsmatch-only Features

clear
set obs 500
set seed 12345
gen x1 = rnormal()
gen treat = (0.3*x1 + rnormal() > 0)

gen y = 2*treat + x1 + rnormal()
* verbose and threads(2) change nothing: psmatch2's outputs and ATT, and the
* same bits as cpsmatch without the option
quietly psmatch2 treat x1, outcome(y)
local ref_att = r(att)
foreach v in _pscore _weight _support _nn _n1 _y {
    quietly gen double psm2`v' = `v'
}
capture drop _pscore _weight _treated _support _nn _id _n1 _pdif _y
quietly cpsmatch treat x1, outcome(y)
local plain_att = r(att)
foreach v in _pscore _weight _support _nn _n1 _y {
    quietly gen double plain`v' = `v'
}
foreach opt in verbose threads(2) {
    capture drop _pscore _weight _treated _support _nn _id _n1 _pdif _y
    capture noisily cpsmatch treat x1, outcome(y) `opt'
    local rc = _rc
    local bad
    if `rc' local bad rc=`rc'
    else {
        if reldif(r(att), `ref_att') > 10^-$DEFAULT_SIGFIGS local bad `bad' att:`=r(att)'/`ref_att'
        if r(att) != `plain_att' local bad `bad' att_plain
        foreach v in _pscore _weight _support _nn _n1 _y {
            quietly count if !(`v' == psm2`v' | reldif(`v', psm2`v') <= 10^-$DEFAULT_SIGFIGS)
            if r(N) local bad `bad' `v':`r(N)'
            quietly count if !(`v' == plain`v')
            if r(N) local bad `bad' `v'_plain:`r(N)'
        }
    }
    local label = cond("`opt'" == "verbose", "verbose option", "threads(2) option")
    if "`bad'" == "" test_pass "`label'"
    else test_fail "`label'" "`bad'"
}
capture drop psm2_* plain_* _pscore _weight _treated _support _nn _id _n1 _pdif _y

* Default Epanechnikov Kernel (vs psmatch2)

_cpsm_data

assert_same_psmatch2 treat x1 x2, outcome(y) kernel kerneltype(epan) testname("kernel(epan): vs psmatch2")

* NN with Caliper (vs psmatch2)

_cpsm_data

assert_same_psmatch2 treat x1 x2, outcome(y) caliper(0.1) testname("NN caliper(0.1): vs psmatch2")
assert_same_psmatch2 treat x1 x2, outcome(y) caliper(0.01) testname("NN caliper(0.01): vs psmatch2")

* Multiple Covariates (vs psmatch2)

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

assert_same_psmatch2 treat x1 x2 x3 x4 x5, outcome(y) testname("5 covariates: vs psmatch2")
assert_same_psmatch2 treat x1 x2 x3 x4 x5, outcome(y) kernel testname("5 covariates kernel: vs psmatch2")

* Many Neighbors (vs psmatch2)

_cpsm_data

assert_same_psmatch2 treat x1 x2, outcome(y) neighbor(5) testname("NN(5): vs psmatch2")
assert_same_psmatch2 treat x1 x2, outcome(y) neighbor(10) testname("NN(10): vs psmatch2")

* Unbalanced Treatment Groups (vs psmatch2)

* Many treated, few controls
_cpsm_data, treat(0.3*x1 + 0.2*x2 + rnormal() > -0.5)

assert_same_psmatch2 treat x1 x2, outcome(y) testname("unbalanced (many treated): vs psmatch2")

* Few treated, many controls
_cpsm_data, treat(0.3*x1 + 0.2*x2 + rnormal() > 1.0)

assert_same_psmatch2 treat x1 x2, outcome(y) testname("unbalanced (few treated): vs psmatch2")

* pscore() with Different Methods (vs psmatch2)

_cpsm_data

* Estimate propensity score externally
logit treat x1 x2
predict double pscore_ext, pr

assert_same_psmatch2 treat, pscore(pscore_ext) outcome(y) kernel testname("pscore() kernel: vs psmatch2")
assert_same_psmatch2 treat, pscore(pscore_ext) outcome(y) radius caliper(0.1) testname("pscore() radius: vs psmatch2")

* Larger Dataset (vs psmatch2)

clear
set obs 25000
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen x3 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + 0.1*x3 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 - 0.3*x3 + rnormal()

assert_same_psmatch2 treat x1 x2 x3, outcome(y) testname("25K obs: vs psmatch2")
assert_same_psmatch2 treat x1 x2 x3, outcome(y) kernel testname("25K kernel: vs psmatch2")

* Small Sample Edge Cases

* Minimal sample
clear
set obs 30
set seed 12345
gen x1 = rnormal()
gen treat = (_n > 15)
gen y = 2*treat + x1 + rnormal()

assert_same_psmatch2 treat x1, outcome(y) testname("small sample (N=30): vs psmatch2")

* Single covariate
clear
set obs 200
set seed 12345
gen x1 = rnormal()
gen treat = (0.5*x1 + rnormal() > 0)
gen y = 2*treat + x1 + rnormal()

assert_same_psmatch2 treat x1, outcome(y) testname("single covariate: vs psmatch2")

* Combined Options with assert_same_psmatch2

_cpsm_data

assert_same_psmatch2 treat x1 x2, outcome(y) noreplacement ties testname("noreplacement ties: vs psmatch2")
assert_same_psmatch2 treat x1 x2, outcome(y) kernel bwidth(0.2) testname("kernel bwidth(0.2): vs psmatch2")
assert_same_psmatch2 treat x1 x2, outcome(y) radius caliper(0.1) common logit testname("radius common logit: vs psmatch2")
assert_same_psmatch2 treat x1 x2, outcome(y) noreplacement descending common ties testname("descending common ties: vs psmatch2")

* Error tests: cpsmatch returns the same error codes as psmatch2 on invalid input
* Variable doesn't exist (expected rc=111: variable not found)
clear
set obs 100
gen treat = runiform() > 0.5
gen x = rnormal()
test_error_match, stata_cmd(psmatch2 treat nonexistent_var) ctools_cmd(cpsmatch treat nonexistent_var) testname("nonexistent variable")

* Treatment variable doesn't exist (expected rc=111: variable not found)
clear
set obs 100
gen x = rnormal()
test_error_match, stata_cmd(psmatch2 nonexistent_treat x) ctools_cmd(cpsmatch nonexistent_treat x) testname("nonexistent treatment variable")

* String treatment variable (expected rc=109: type mismatch, or rc=198: syntax)
clear
set obs 100
gen str10 treat = cond(runiform() > 0.5, "yes", "no")
gen x = rnormal()
test_error_match, stata_cmd(psmatch2 treat x) ctools_cmd(cpsmatch treat x) testname("string treatment variable")

* No covariates specified (expected rc=198: syntax error, or rc=100)
clear
set obs 100
gen treat = runiform() > 0.5
test_error_match, stata_cmd(psmatch2 treat) ctools_cmd(cpsmatch treat) testname("no covariates specified")

* All treated or all control (expected rc=459: no observations, or rc=198, or rc=2000+)
clear
set obs 100
gen treat = 1
gen x = rnormal()
test_error_match, stata_cmd(psmatch2 treat x) ctools_cmd(cpsmatch treat x) testname("all treated observations")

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
    assert_same_psmatch2 treat, pscore(ps) outcome(scaled_y) ///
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
assert_same_psmatch2 treat, pscore(ps) outcome(y) neighbor(2) ///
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
_cpsm_data, obs(600) seed(4242)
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
* psmatch2's matching rules, match by match
* _cpsm_parity runs psmatch2 and cpsmatch with the same options and compares
* r(att) and its standard error, _support, the control weights (psmatch2's
* missing as 0), and for nearest-neighbor matching each treated row's first
* match and number of matches. psmatch2 itself is the reference: without
* replacement its greedy forward scan (match_pscore), the first control of a
* tied run, a strict caliper, and kernel weights over every control with
* caliper() ignored.
capture program drop _cpsm_parity
program define _cpsm_parity
    syntax varlist(numeric fv), testname(string) [OUTcome(varname) OPTions(string) RC(integer 0)]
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
    * rc() is psmatch2's documented outcome: a call meant to succeed is
    * compared on its values, one meant to fail on the code alone
    if `rc_ref' != `rc' {
        test_fail "`testname'" "psmatch2 r(`rc_ref'), expected r(`rc'); cpsmatch r(`rc_ct')"
        capture drop _pscore _weight _treated _support _nn _id
        exit
    }
    if `rc_ref' | `rc_ct' {
        if `rc_ref' == `rc_ct' test_pass "`testname': same error"
        else test_fail "`testname'" "rc psmatch2=`rc_ref' cpsmatch=`rc_ct'"
        capture drop _pscore _weight _treated _support _nn _id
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
_cpsm_parity t x, outcome(y) options(pscore(ps)) rc(198) testname("pscore() with covariates rejected")
_cpsm_parity t, outcome(y) options(pscore(ps) descending) rc(198) testname("descending without noreplacement rejected")
_cpsm_parity t, outcome(y) options(pscore(ps) descending ties) rc(198) testname("descending ties without noreplacement rejected")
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
quietly psmatch2 t, pscore(ps) outcome(y)
local ref_att_y = r(att_y)
local ref_seatt_y = r(seatt_y)
capture drop _*
capture quietly cpsmatch t, pscore(ps) outcome(y)
if _rc == 0 & !missing(r(att_y), r(seatt_y), `ref_att_y', `ref_seatt_y') & ///
    reldif(r(att_y), `ref_att_y') <= 10^-$DEFAULT_SIGFIGS & reldif(r(seatt_y), `ref_seatt_y') <= 10^-$DEFAULT_SIGFIGS & ///
    r(att_y) == r(att) & r(seatt_y) == r(seatt) test_pass "r(att_y) and r(seatt_y)"
else test_fail "r(att_y) and r(seatt_y)" "rc=`=_rc' att_y=`=r(att_y)' (psmatch2 `ref_att_y') seatt_y=`=r(seatt_y)' (psmatch2 `ref_seatt_y')"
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
    syntax varname, testname(string) [OPTions(string) REFerence(string) ROWS(string) RC(integer 0) ///
        COVariates(varlist numeric)]
    if `"`rows'"' == "" local rows 1
    local treat `varlist'
    tempvar obs ref_tr ref_s ref_w ref_ps ref_nn ref_m byid
    quietly gen long `obs' = _n
    if "`reference'" == "" local reference `treat'
    capture quietly psmatch2 `reference' `covariates', outcome(y) `options'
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
    capture quietly cpsmatch `treat' `covariates', outcome(y) `options'
    local rc_ct = _rc
    if `rc_ref' != `rc' {
        test_fail "`testname'" "psmatch2 r(`rc_ref'), expected r(`rc'); cpsmatch r(`rc_ct')"
        capture drop _pscore _weight _treated _support _nn _id
        exit
    }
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
_cpsm_codes t, covariates(x) rc(2000) testname("P3-9 all-zero treatment, estimated score")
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
capture noisily {
    cpsmatch t, pscore(ps) outcome(y)
    assert _support == 1 & _weight == -1 & _nn == 0 & missing(_n1) if t == -1
}
if _rc test_fail "P3-10 negative code: generated variables" "rows coded -1, r(`=_rc')"
else test_pass "P3-10 negative code: generated variables"

* Analytic checks that need no psmatch2: inputs named like the generated
* variables are refused and left alone, tied donors count once, and
* Mahalanobis matching does not change when the covariate is translated
clear
input double(t ps y _y)
0 .1 10 100
0 .8 20 200
1 .2 30 300
1 .7 40 400
end
capture noisily {
    capture cpsmatch t, pscore(ps) outcome(y _y)
    assert _rc==111
    assert _y==100*_n
    rename ps _n1
    capture cpsmatch t, pscore(_n1) outcome(y)
    assert _rc==111
    assert _n1==cond(_n==1,.1,cond(_n==2,.8,cond(_n==3,.2,.7)))
    rename _n1 ps
    generate double _weight=ps
    capture cpsmatch t c._weight, outcome(y)
    assert _rc==111
    assert _weight==ps
    generate double _s_y=y+7
    capture cpsmatch t, pscore(ps) outcome(y _s_y) llr kerneltype(epan)
    assert _rc==111
    assert _s_y==y+7
    generate double _self_y=y+9
    capture cpsmatch t, mahal(ps) outcome(y _self_y) ai(1)
    assert _rc==111
    assert _self_y==y+9
}
if _rc test_fail "cpsmatch preserves aliased outcome, score, FV, smooth and AI inputs" "r(`=_rc')"
else test_pass "cpsmatch preserves aliased outcome, score, FV, smooth and AI inputs"

clear
input double(t ps y)
0 .1 10
0 .1 100
0 .1 1000
1 .2 2000
end
foreach k in 1 2 3 {
    capture noisily {
        quietly cpsmatch t, pscore(ps) outcome(y) ties neighbor(`k')
        assert _nn==3 if t==1
        assert abs(_weight-1/3)<1e-12 if t==0
        assert _y==370 if t==1
        assert r(att)==1630
    }
    if _rc test_fail "cpsmatch unique tied donors neighbor(`k')" "r(`=_rc')"
    else test_pass "cpsmatch unique tied donors neighbor(`k')"
}
replace ps=.2 in 2/3
replace ps=.1 in 4
capture noisily {
    quietly cpsmatch t, pscore(ps) outcome(y) ties neighbor(2)
    assert _nn==3 if t==1
    assert _y==370 if t==1
}
if _rc test_fail "cpsmatch includes kth boundary ties" "r(`=_rc')"
else test_pass "cpsmatch includes kth boundary ties"

clear
input double(t x y)
0 0 10
0 2 20
0 5 50
1 .1 100
1 1.9 200
1 4.9 500
end
generate double original=x
matrix metric=(2)
foreach opt in "" "w(metric)" "kernel kerneltype(normal) bwidth(2)" "llr kerneltype(normal) bwidth(2)" {
    replace x=original
    capture drop base_y
    capture noisily {
        quietly cpsmatch t, mahal(x) outcome(y) `opt'
        scalar base_att=r(att)
        generate double base_y=_y
    }
    local base_rc=_rc
    foreach shift in 1e6 1e8 {
        capture noisily {
            assert !`base_rc'
            quietly replace x=original+`shift'
            quietly cpsmatch t, mahal(x) outcome(y) `opt'
            assert reldif(r(att), base_att)<1e-7
            assert reldif(_y,base_y)<1e-7 if t==1
        }
        if _rc test_fail "cpsmatch translated Mahalanobis `shift' `opt'" "r(`=_rc')"
        else test_pass "cpsmatch translated Mahalanobis `shift' `opt'"
    }
}
* odds and common: scores of 0 or 1 still bound the support, as psmatch2
capture noisily {
    clear
    set seed 1
    set obs 300
    generate t = runiform() < .5
    generate ps = runiform()*0.9
    replace ps = 1 in 1
    replace t = 0 in 1
    replace ps = .999 in 2
    replace t = 1 in 2
    generate y = rnormal()
    quietly psmatch2 t, pscore(ps) outcome(y) odds common
    local ratt = r(att)
    capture drop _treated _support _weight _pscore _y _id _n1 _nn _pdif
    quietly cpsmatch t, pscore(ps) outcome(y) odds common
    assert reldif(r(att), `ratt') < 1e-7
}
if _rc test_fail "odds and common: scores of 0 or 1 still bound the support, as psmatch2" "r(`=_rc')"
else test_pass "odds and common: scores of 0 or 1 still bound the support, as psmatch2"

* odds with kernel, radius and llr other than the Epanechnikov kernel:
* psmatch2 matches these on the score before odds (only _pscore holds the
* log odds), so the effect, weights and support equal psmatch2's
foreach o in "kernel odds" "radius caliper(.1) odds" "llr kerneltype(normal) odds" ///
    "pscore(ps) kernel odds" "pscore(ps) kernel odds ate" "pscore(ps) kernel odds common" {
    capture noisily {
        sysuse auto, clear
        quietly probit foreign mpg weight
        quietly predict double ps
        local rhs = cond(strpos("`o'", "pscore("), "", "mpg weight")
        quietly psmatch2 foreign `rhs', outcome(price) `o'
        local ratt = r(att)
        quietly gen double ref_w = _weight
        quietly gen double ref_s = _support
        quietly gen double ref_p = _pscore
        drop _treated _support _weight _pscore _price
        capture drop _id _n1 _nn _pdif
        quietly cpsmatch foreign `rhs', outcome(price) `o'
        assert reldif(r(att), `ratt') < 1e-7
        assert reldif(_weight, ref_w) < 1e-7 | (missing(_weight) & missing(ref_w))
        assert _support == ref_s
        assert reldif(_pscore, ref_p) < 1e-7 | (missing(_pscore) & missing(ref_p))
    }
    if _rc test_fail "odds ignored by `o' matching, as psmatch2" "r(`=_rc')"
    else test_pass "odds ignored by `o' matching, as psmatch2"
}

* mahalanobis() with pscore(): psmatch2 neither makes _pscore nor drops rows
* without a score (the score serves common support alone)
foreach o in "" "common" "kernel" {
    capture noisily {
        sysuse auto, clear
        set seed 1
        gen double ps = runiform() if _n > 15
        quietly psmatch2 foreign, mahalanobis(mpg weight) pscore(ps) outcome(price) `o'
        local ratt = r(att)
        quietly gen double ref_w = _weight
        quietly gen double ref_s = _support
        drop _treated _support _weight _price
        capture drop _id _n1 _nn _pdif
        quietly cpsmatch foreign, mahalanobis(mpg weight) pscore(ps) outcome(price) `o'
        assert reldif(r(att), `ratt') < 1e-7
        assert reldif(_weight, ref_w) < 1e-7 | (missing(_weight) & missing(ref_w))
        assert _support == ref_s
        capture confirm variable _pscore
        assert _rc == 111
    }
    if _rc test_fail "mahalanobis() pscore() `o': rows without a score stay, as psmatch2" "r(`=_rc')"
    else test_pass "mahalanobis() pscore() `o': rows without a score stay, as psmatch2"
}

* psmatch2 clears e(): no score model's or earlier results remain
capture noisily {
    sysuse auto, clear
    quietly cpsmatch foreign mpg weight
    assert "`e(cmd)'" == ""
    quietly probit foreign mpg weight
    quietly predict double ps
    quietly regress price mpg
    drop _treated _support _weight _pscore
    quietly cpsmatch foreign, pscore(ps) outcome(price)
    assert "`e(cmd)'" == ""
}
if _rc test_fail "e() cleared after matching, as psmatch2" "r(`=_rc')"
else test_pass "e() cleared after matching, as psmatch2"

* radius ate without caliper(): rows with other treatment codes are no
* targets and keep _weight = _treated as the base (psmatch2)
foreach o in "radius ate" "radius ate common" "radius" {
    capture noisily {
        clear
        set obs 30
        gen byte t = mod(_n, 3)
        gen double ps = _n/31
        gen y = _n
        quietly psmatch2 t, pscore(ps) outcome(y) `o'
        local rse = r(seate)
        local rsu = r(seatu)
        local ratt = r(att)
        quietly gen double ref_w = _weight
        drop _treated _support _weight _pscore _y
        quietly cpsmatch t, pscore(ps) outcome(y) `o'
        local catt = r(att)
        local cse = r(seate)
        local csu = r(seatu)
        assert reldif(_weight, ref_w) < 1e-7 | (missing(_weight) & missing(ref_w))
        assert reldif(`catt', `ratt') < 1e-7
        assert reldif(`cse', `rse') < 1e-7 | (`cse' >= . & `rse' >= .)
        assert reldif(`csu', `rsu') < 1e-7 | (`csu' >= . & `rsu' >= .)
    }
    if _rc test_fail "`o' with a third treatment code: weights as psmatch2" "r(`=_rc')"
    else test_pass "`o' with a third treatment code: weights as psmatch2"
}

noi print_summary "cpsmatch"
}

    global CTOOLS_TEST_COMPLETE "checks"
