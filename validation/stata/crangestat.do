* crangestat: named cases share this file, each do-call has its own local scope.
gettoken __case 0 : 0
macro shift
if "`__case'" == "" local __case "crangestat"

if "`__case'" == "crangestat" {
* validate_crangestat.do
* Comprehensive validation tests for crangestat
* Tests all statistics, options, and edge cases
* crangestat: C-accelerated range statistics
* Syntax: crangestat (stat) [newvar=]varname [...], interval(keyvar low high) [by(varlist) excludeself verbose threads(#)]

* Load setup (works from project root or validation dir)
do "validation/support/validate_setup.do"

quietly {

noi di as text "Running validation tests for crangestat..."

* SECTION 1: Plugin functionality check
print_section "Plugin Check"

set seed 260413
clear
set obs 100
gen obs = _n
gen x = runiform()
capture noisily crangestat (mean) x, interval(obs -5 5)
if _rc != 0 {
    test_fail "crangestat plugin load" "plugin returned error `=_rc'"
    print_summary "crangestat"
    exit 1
}
test_pass "crangestat plugin loads and runs"

* SECTION 2: Basic statistics (20 tests)
print_section "Basic Statistics"

* Test 2.1: Count statistic
clear
set obs 100
gen obs = _n
gen x = 1
crangestat (count) n=x, interval(obs -2 2)
* Each obs should count 5 (self + 2 before + 2 after), except edges
if n[50] == 5 test_pass "count statistic"
else test_fail "count statistic" "expected 5, got `=n[50]'"

* Test 2.2: Mean statistic
clear
set obs 100
gen obs = _n
gen x = obs
crangestat (mean) x_mean=x, interval(obs -2 2)
* Mean of 48,49,50,51,52 = 50
sigfigs `=x_mean[50]' 50
if r(sigfigs) >= $DEFAULT_SIGFIGS {
    test_pass "mean statistic"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "mean statistic" "sigfigs=`sf'"
}

* Test 2.3: Sum statistic
clear
set obs 100
gen obs = _n
gen x = 1
crangestat (sum) x_sum=x, interval(obs -2 2)
if x_sum[50] == 5 test_pass "sum statistic"
else test_fail "sum statistic" "expected 5, got `=x_sum[50]'"

* Test 2.4: Min statistic
clear
set obs 100
gen obs = _n
gen x = obs
crangestat (min) x_min=x, interval(obs -2 2)
* Min of 48,49,50,51,52 = 48
if x_min[50] == 48 test_pass "min statistic"
else test_fail "min statistic" "expected 48, got `=x_min[50]'"

* Test 2.5: Max statistic
clear
set obs 100
gen obs = _n
gen x = obs
crangestat (max) x_max=x, interval(obs -2 2)
* Max of 48,49,50,51,52 = 52
if x_max[50] == 52 test_pass "max statistic"
else test_fail "max statistic" "expected 52, got `=x_max[50]'"

* Test 2.6: SD statistic
clear
set obs 100
gen obs = _n
gen x = obs
crangestat (sd) x_sd=x, interval(obs -2 2)
* SD of 48,49,50,51,52 with N-1 denominator = sqrt(10/4) = sqrt(2.5)
local expected_sd = sqrt(2.5)
sigfigs `=x_sd[50]' `expected_sd'
if r(sigfigs) >= $DEFAULT_SIGFIGS {
    test_pass "sd statistic"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "sd statistic" "sigfigs=`sf'"
}

* Test 2.7: Variance statistic
clear
set obs 100
gen obs = _n
gen x = obs
crangestat (variance) x_var=x, interval(obs -2 2)
sigfigs `=x_var[50]' 2.5
if r(sigfigs) >= $DEFAULT_SIGFIGS {
    test_pass "variance statistic"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "variance statistic" "sigfigs=`sf'"
}

* Test 2.8: Median statistic
clear
set obs 100
gen obs = _n
gen x = obs
crangestat (median) x_med=x, interval(obs -2 2)
if x_med[50] == 50 test_pass "median statistic"
else test_fail "median statistic" "expected 50, got `=x_med[50]'"

* Test 2.9: IQR statistic
clear
set obs 100
gen obs = _n
gen x = obs
benchmark_range_pctile iqr x, interval(obs -4 4) testname("iqr statistic")

* Test 2.10: First statistic
clear
set obs 100
gen obs = _n
gen x = obs * 10
crangestat (first) x_first=x, interval(obs -2 2)
* First should be the value at the lowest key in range
if x_first[50] == 480 test_pass "first statistic"
else test_fail "first statistic" "expected 480, got `=x_first[50]'"

* Test 2.11: Last statistic
clear
set obs 100
gen obs = _n
gen x = obs * 10
crangestat (last) x_last=x, interval(obs -2 2)
if x_last[50] == 520 test_pass "last statistic"
else test_fail "last statistic" "expected 520, got `=x_last[50]'"

* Test 2.12: P25 statistic
clear
set obs 100
gen obs = _n
gen x = obs
benchmark_range_pctile p25 x, interval(obs -4 4) testname("p25 statistic")

* Test 2.13: P75 statistic
clear
set obs 100
gen obs = _n
gen x = obs
benchmark_range_pctile p75 x, interval(obs -4 4) testname("p75 statistic")

* Test 2.14: Multiple statistics
clear
set obs 100
gen obs = _n
gen x = obs
crangestat (mean) x_mean=x (sum) x_sum=x (count) x_n=x, interval(obs -2 2)
sigfigs `=x_mean[50]' 50
if r(sigfigs) >= $DEFAULT_SIGFIGS & x_n[50] == 5 {
    test_pass "multiple statistics"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "multiple statistics" "mean sigfigs=`sf', n=`=x_n[50]'"
}

* Test 2.15: Verbose option
clear
set obs 100
gen obs = _n
gen x = runiform()
capture crangestat (mean) x, interval(obs -5 5) verbose
if _rc == 0 test_pass "verbose option"
else test_fail "verbose option" "rc=`=_rc'"

* Test 2.16: Threads option
clear
set obs 100
gen obs = _n
gen x = runiform()
capture crangestat (mean) x, interval(obs -5 5) threads(2)
if _rc == 0 test_pass "threads(2) option"
else test_fail "threads option" "rc=`=_rc'"

* Test 2.17: Skewness statistic
clear
set obs 100
gen obs = _n
gen x = obs
benchmark_rangestat skewness x, interval(obs -4 4) testname("skewness statistic")

* Test 2.18: Kurtosis statistic
clear
set obs 100
gen obs = _n
gen x = obs
benchmark_rangestat kurtosis x, interval(obs -4 4) testname("kurtosis statistic")

* Test 2.19: P1 statistic
clear
set obs 100
gen obs = _n
gen x = obs
benchmark_range_pctile p1 x, interval(obs -10 10) testname("p1 statistic")

* Test 2.20: P99 statistic
clear
set obs 100
gen obs = _n
gen x = obs
benchmark_range_pctile p99 x, interval(obs -10 10) testname("p99 statistic")

* Fixed unequal-spacing fixture: guard the percentile definition as well
* as the moving-window checks above. Values are calculated independently with
* Stata's _pctile rule (h = n*p/100; mean of x(h) and x(h+1) when h is an
* integer, else x(ceil(h))), here with n = 4.
clear
input double x
2
5
8
20
end
gen obs = _n
local stats "p1 p5 p10 p25 p75 p90 p95 p99 iqr"
local expected "2 2 2 3.5 14 20 20 20 10.5"
forvalues j = 1/9 {
    local stat : word `j' of `stats'
    local value : word `j' of `expected'
    crangestat (`stat') got=x, interval(obs . .)
    gen double reference = `value'
    assert_var_equal got reference $DEFAULT_SIGFIGS "known _pctile `stat'"
    drop got reference
}

* SECTION 3: Interval options (10 tests)
print_section "Interval Options"

* Test 3.1: Symmetric interval
clear
set obs 100
gen t = _n
gen x = t
crangestat (count) n=x, interval(t -5 5)
if n[50] == 11 test_pass "symmetric interval"
else test_fail "symmetric interval" "expected 11, got `=n[50]'"

* Test 3.2: Backward-looking interval
clear
set obs 100
gen t = _n
gen x = t
crangestat (count) n=x, interval(t -5 0)
if n[50] == 6 test_pass "backward-looking interval"
else test_fail "backward-looking" "expected 6, got `=n[50]'"

* Test 3.3: Forward-looking interval
clear
set obs 100
gen t = _n
gen x = t
crangestat (count) n=x, interval(t 0 5)
if n[50] == 6 test_pass "forward-looking interval"
else test_fail "forward-looking" "expected 6, got `=n[50]'"

* Test 3.4: Single point interval (only self)
clear
set obs 100
gen t = _n
gen x = t
crangestat (count) n=x, interval(t 0 0)
if n[50] == 1 test_pass "single point interval"
else test_fail "single point" "expected 1, got `=n[50]'"

* Test 3.5: Negative infinity (. for low)
clear
set obs 100
gen t = _n
gen x = 1
crangestat (sum) cumsum=x, interval(t . 0)
if cumsum[50] == 50 test_pass "cumulative sum (low=.)"
else test_fail "cumulative sum" "expected 50, got `=cumsum[50]'"

* Test 3.6: Positive infinity (. for high)
clear
set obs 100
gen t = _n
gen x = 1
crangestat (sum) futuresum=x, interval(t 0 .)
if futuresum[50] == 51 test_pass "future sum (high=.)"
else test_fail "future sum" "expected 51, got `=futuresum[50]'"

* Test 3.7: Both bounds infinite
clear
set obs 100
gen t = _n
gen x = 1
crangestat (sum) totalsum=x, interval(t . .)
if totalsum[50] == 100 test_pass "total sum (both bounds infinite)"
else test_fail "total sum" "expected 100, got `=totalsum[50]'"

* Test 3.8: Non-integer interval
clear
set obs 100
gen t = _n / 10
gen x = 1
crangestat (count) n=x, interval(t -0.25 0.25)
* t[50] = 5.0, window = [4.75, 5.25]
* t values in range: 4.8(48), 4.9(49), 5.0(50), 5.1(51), 5.2(52) = 5 obs
if n[50] == 5 test_pass "non-integer interval"
else test_fail "non-integer interval" "expected 5, got `=n[50]'"

* Test 3.9: Asymmetric interval
clear
set obs 100
gen t = _n
gen x = t
crangestat (count) n=x, interval(t -3 7)
if n[50] == 11 test_pass "asymmetric interval"
else test_fail "asymmetric interval" "expected 11, got `=n[50]'"

* Test 3.10: Wide interval
clear
set obs 100
gen t = _n
gen x = 1
crangestat (sum) x_sum=x, interval(t -50 50)
if x_sum[50] == 100 test_pass "wide interval covering all"
else test_fail "wide interval" "expected 100, got `=x_sum[50]'"

* SECTION 4: excludeself option (10 tests)
print_section "excludeself Option"

* Test 4.1: Count with excludeself
clear
set obs 100
gen t = _n
gen x = 1
crangestat (count) n=x, interval(t -2 2) excludeself
if n[50] == 4 test_pass "count with excludeself"
else test_fail "count excludeself" "expected 4, got `=n[50]'"

* Test 4.2: Sum with excludeself
clear
set obs 100
gen t = _n
gen x = t
crangestat (sum) s=x, interval(t -2 2) excludeself
* Sum of 48,49,51,52 = 200
if s[50] == 200 test_pass "sum with excludeself"
else test_fail "sum excludeself" "expected 200, got `=s[50]'"

* Test 4.3: Mean with excludeself
clear
set obs 100
gen t = _n
gen x = t
crangestat (mean) m=x, interval(t -2 2) excludeself
* Mean of 48,49,51,52 = 50
if m[50] == 50 test_pass "mean with excludeself"
else test_fail "mean excludeself" "expected 50, got `=m[50]'"

* Test 4.4: Min with excludeself
clear
set obs 100
gen t = _n
gen x = t
crangestat (min) minval=x, interval(t -2 2) excludeself
if minval[50] == 48 test_pass "min with excludeself"
else test_fail "min excludeself" "expected 48, got `=minval[50]'"

* Test 4.5: Max with excludeself
clear
set obs 100
gen t = _n
gen x = t
crangestat (max) maxval=x, interval(t -2 2) excludeself
if maxval[50] == 52 test_pass "max with excludeself"
else test_fail "max excludeself" "expected 52, got `=maxval[50]'"

* Test 4.6: Single observation interval with excludeself
clear
set obs 100
gen t = _n
gen x = t
crangestat (count) n=x, interval(t 0 0) excludeself
* Window is [t, t] and self is excluded, so count should be 0
if n[50] == 0 test_pass "single point with excludeself"
else test_fail "single point with excludeself" "expected 0, got `=n[50]'"

* Test 4.7: SD with excludeself
clear
set obs 100
gen t = _n
gen x = t
crangestat (sd) sdval=x, interval(t -2 2) excludeself
* Excluding self from window [48,52]: values are 48,49,51,52
* Mean = 200/4 = 50, Var = ((4+1+1+4)/3) = 10/3, SD = sqrt(10/3)
local expected_sd = sqrt(10/3)
sigfigs `=sdval[50]' `expected_sd'
if r(sigfigs) >= $DEFAULT_SIGFIGS {
    test_pass "sd with excludeself"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "sd with excludeself" "sigfigs=`sf'"
}

* Test 4.8: Median with excludeself
clear
set obs 100
gen t = _n
gen x = t
crangestat (median) medval=x, interval(t -2 2) excludeself
* Median of 48,49,51,52 = 50
if medval[50] == 50 test_pass "median with excludeself"
else test_fail "median excludeself" "expected 50, got `=medval[50]'"

* Test 4.9: Leave-one-out mean
clear
set obs 10
gen t = _n
gen x = 10
crangestat (mean) loo_mean=x, interval(t . .) excludeself
* All values are 10, so leave-one-out mean should be 10
sigfigs `=loo_mean[5]' 10
if r(sigfigs) >= $DEFAULT_SIGFIGS {
    test_pass "leave-one-out mean"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "leave-one-out mean" "sigfigs=`sf'"
}

* Test 4.10: Multiple stats with excludeself
clear
set obs 100
gen t = _n
gen x = t
crangestat (mean) m=x (sum) s=x (count) n=x, interval(t -2 2) excludeself
if n[50] == 4 & s[50] == 200 & m[50] == 50 test_pass "multiple stats with excludeself"
else test_fail "multiple excludeself" "values wrong"

* SECTION 5: by() option (10 tests)
print_section "by() Option"

* Test 5.1: Basic by-group
clear
set obs 200
gen group = mod(_n - 1, 2)
gen t = ceil(_n / 2)
gen x = 1
sort group t
crangestat (sum) s=x, interval(t . 0) by(group)
* For group 0, obs 50 has t=50, so cumulative sum should be 50
* Check obs 50 (not obs 99 which has t=99)
if s[50] == 50 test_pass "basic by-group"
else test_fail "by-group" "expected 50, got `=s[50]'"

* Test 5.2: Count by group
clear
set obs 200
gen group = mod(_n - 1, 2)
gen t = ceil(_n / 2)
gen x = 1
sort group t
crangestat (count) n=x, interval(t -2 2) by(group)
* Each group has 100 obs, middle obs should count 5
if n[49] == 5 test_pass "count by group"
else test_fail "count by group" "expected 5, got `=n[49]'"

* Test 5.3: Multiple by-variables
clear
set obs 400
gen g1 = mod(_n - 1, 2)
gen g2 = mod(floor((_n - 1) / 2), 2)
gen t = ceil(_n / 4)
gen x = 1
sort g1 g2 t
benchmark_rangestat sum x, interval(t . 0) by(g1 g2) testname("multiple by-variables")

* Test 5.4: By-group with excludeself
clear
set obs 200
gen group = mod(_n - 1, 2)
gen t = ceil(_n / 2)
gen x = 1
sort group t
crangestat (count) n=x, interval(t -2 2) by(group) excludeself
if n[49] == 4 test_pass "by-group with excludeself"
else test_fail "by excludeself" "expected 4, got `=n[49]'"

* Test 5.5: Groups don't overlap
clear
set obs 200
gen group = mod(_n - 1, 2)
gen t = ceil(_n / 2)
gen x = group * 100 + t
sort group t
crangestat (mean) m=x, interval(t . .) by(group)
* Group 0: mean of 1..100 = 50.5
* Group 1: mean of 101..200 = 150.5
sigfigs `=m[1]' 50.5
local sf1 = r(sigfigs)
sigfigs `=m[100]' 50.5
local sf2 = r(sigfigs)
if `sf1' >= $DEFAULT_SIGFIGS & `sf2' >= $DEFAULT_SIGFIGS {
    test_pass "groups don't overlap"
}
else {
    local sf1_fmt : display %5.1f `sf1'
    local sf2_fmt : display %5.1f `sf2'
    test_fail "groups don't overlap" "m[1] sigfigs=`sf1_fmt', m[100] sigfigs=`sf2_fmt'"
}

* Test 5.6: Single observation per group
clear
set obs 100
gen group = _n
gen t = 1
gen x = group
crangestat (mean) m=x, interval(t 0 0) by(group)
* Each group has one obs, so mean should equal x
local pass = 1
forvalues i = 1/10 {
    if m[`i'] != x[`i'] local pass = 0
}
if `pass' test_pass "single obs per group"
else test_fail "single obs group" "values wrong"

* Test 5.7: String-like numeric by-variable
clear
set obs 200
gen group = floor((_n - 1) / 50)  * 10 + 1
gen t = mod(_n - 1, 50) + 1
gen x = 1
sort group t
crangestat (sum) s=x, interval(t . 0) by(group)
* Each group has 50 obs with t=1..50, cumsum at obs 25 (t=25) should be 25
if s[25] == 25 test_pass "numeric by-variable"
else test_fail "numeric by-variable" "expected 25, got `=s[25]'"

* Test 5.8: By-group mean equals group mean for infinite interval
clear
set obs 200
gen group = mod(_n - 1, 2)
gen t = ceil(_n / 2)
gen x = group * 100 + t
sort group t
crangestat (mean) m=x, interval(t . .) by(group)
* Group 0: values 1-100, mean = 50.5
* Group 1: values 101-200, mean = 150.5
sigfigs `=m[1]' 50.5
if r(sigfigs) >= $DEFAULT_SIGFIGS {
    test_pass "by-group mean with infinite interval"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "by-group mean with infinite interval" "sigfigs=`sf'"
}

* Test 5.9: By-group with multiple stats
clear
set obs 200
gen group = mod(_n - 1, 2)
gen t = ceil(_n / 2)
gen x = 1
sort group t
crangestat (mean) m=x (sum) s=x (count) n=x, interval(t -5 5) by(group)
* Each group has 100 obs, all x=1. Middle obs should have count=11, sum=11, mean=1
if n[50] == 11 & s[50] == 11 & m[50] == 1 test_pass "by-group with multiple stats"
else test_fail "by-group with multiple stats" "expected n=11,s=11,m=1; got n=`=n[50]',s=`=s[50]',m=`=m[50]'"

* Test 5.10: By-group at boundaries
clear
set obs 100
gen group = _n <= 50
gen t = mod(_n - 1, 50) + 1
gen x = 1
sort group t
crangestat (count) n=x, interval(t -10 10) by(group)
* At t=1 (obs 1), window covers t in [-9, 11], so t=1..11 within group = 11 obs
if n[1] == 11 test_pass "by-group at boundaries"
else test_fail "by-group at boundaries" "expected 11, got `=n[1]'"

* SECTION 6: Missing values (10 tests)
print_section "Missing Values"

* Test 6.1: Missing key values
clear
set obs 100
gen t = _n
replace t = . in 50
gen x = 1
crangestat (sum) s=x, interval(t -2 2)
if missing(s[50]) test_pass "missing key value"
else test_fail "missing key" "expected missing"

* Test 6.2: Missing source values excluded
clear
set obs 100
gen t = _n
gen x = 1
replace x = . in 48/52
crangestat (count) n=x, interval(t -5 5)
* At t=50, window covers t in [45,55] = 11 obs total
* Obs 48,49,50,51,52 have x=missing, so 5 missing
* Count of non-missing = 11 - 5 = 6
if n[50] == 6 test_pass "missing source values excluded"
else test_fail "missing source values excluded" "expected 6, got `=n[50]'"

* Test 6.3: Sum ignores missing
clear
set obs 100
gen t = _n
gen x = 1
replace x = . in 49
crangestat (sum) s=x, interval(t -2 2)
* Sum should be 4 (5 minus the missing one)
if s[50] == 4 test_pass "sum ignores missing"
else test_fail "sum missing" "expected 4, got `=s[50]'"

* Test 6.4: Mean with some missing
clear
set obs 100
gen t = _n
gen x = t
replace x = . in 48
crangestat (mean) m=x, interval(t -2 2)
* Mean of 49,50,51,52 = 50.5
sigfigs `=m[50]' 50.5
if r(sigfigs) >= $DEFAULT_SIGFIGS {
    test_pass "mean with some missing"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "mean with some missing" "sigfigs=`sf'"
}

* Test 6.5: All missing in window
clear
set obs 100
gen t = _n
gen x = .
crangestat (mean) m=x, interval(t -2 2)
if missing(m[50]) test_pass "all missing in window"
else test_fail "all missing" "expected missing"

* Test 6.6: Only one non-missing
clear
set obs 100
gen t = _n
gen x = .
replace x = 999 in 50
crangestat (mean) m=x, interval(t -2 2)
if m[50] == 999 test_pass "only one non-missing"
else test_fail "one non-missing" "expected 999"

* Test 6.7: SD with one non-missing
clear
set obs 100
gen t = _n
gen x = .
replace x = 1 in 50
crangestat (sd) sd_val=x, interval(t -2 2)
* SD requires at least 2 non-missing
if missing(sd_val[50]) test_pass "sd with one non-missing"
else test_fail "sd one obs" "expected missing"

* Test 6.8: Min/max with missing
clear
set obs 100
gen t = _n
gen x = t
replace x = . in 48/49
crangestat (min) minval=x (max) maxval=x, interval(t -2 2)
if minval[50] == 50 & maxval[50] == 52 test_pass "min/max with missing"
else test_fail "min/max missing" "values wrong"

* Test 6.9: Firstnm/lastnm with missing
clear
set obs 100
gen t = _n
gen x = t
replace x = . in 48
crangestat (firstnm) fnm=x (lastnm) lnm=x, interval(t -2 2)
if fnm[50] == 49 & lnm[50] == 52 test_pass "firstnm/lastnm with missing"
else test_fail "firstnm/lastnm" "values wrong"

* Test 6.10: Sparse missing pattern
clear
set obs 100
gen t = _n
gen x = 1
replace x = . if mod(_n, 3) == 0
crangestat (count) n=x, interval(t -5 5)
* At obs 50, window covers t in [45,55] = 11 obs
* Missing obs: those where mod(_n, 3)==0: 45,48,51,54 = 4 missing
* So count should be 11 - 4 = 7
if n[50] == 7 test_pass "sparse missing pattern"
else test_fail "sparse missing pattern" "expected 7, got `=n[50]'"

* SECTION 7: Edge cases (10 tests)
print_section "Edge Cases"

* Test 7.1: Single observation
clear
set obs 1
gen t = 1
gen x = 100
crangestat (mean) m=x, interval(t -5 5)
if m[1] == 100 test_pass "single observation"
else test_fail "single obs" "expected 100, got `=m[1]'"

* Test 7.2: Two observations
clear
set obs 2
gen t = _n
gen x = _n * 10
crangestat (mean) m=x (sum) s=x, interval(t -1 1)
if m[1] == 15 & m[2] == 15 test_pass "two observations"
else test_fail "two obs" "values wrong"

* Test 7.3: Identical key values
clear
set obs 100
gen t = 1
gen x = _n
crangestat (mean) m=x, interval(t 0 0)
* All obs have t=1, so all should be included, mean = 50.5
sigfigs `=m[50]' 50.5
if r(sigfigs) >= $DEFAULT_SIGFIGS {
    test_pass "identical key values"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "identical key values" "sigfigs=`sf'"
}

* Test 7.4: Sorted vs unsorted data
clear
set obs 100
* Reverse order
gen t = 101 - _n
gen x = t
crangestat (mean) m=x, interval(t -2 2)
* obs 50 has t=51, x=51; window covers t in [49,53]
* obs with t in {49,50,51,52,53} have x = t, so mean = (49+50+51+52+53)/5 = 51
* Find obs 50's value: t[50]=51, so expected mean = 51
sigfigs `=m[50]' 51
if r(sigfigs) >= $DEFAULT_SIGFIGS {
    test_pass "reverse sorted data"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "reverse sorted data" "sigfigs=`sf'"
}

* Test 7.5: Very negative interval bounds
clear
set obs 100
gen t = _n + 1000
gen x = 1
crangestat (sum) s=x, interval(t -1000 0)
if s[50] == 50 test_pass "very negative interval bound"
else test_fail "negative bound" "expected 50, got `=s[50]'"

* Test 7.6: First and last observations
clear
set obs 100
gen t = _n
gen x = t
crangestat (count) n=x, interval(t -5 5)
* First obs should count 6 (self + 5 forward)
* Last obs should count 6 (self + 5 backward)
if n[1] == 6 & n[100] == 6 test_pass "first and last observations"
else test_fail "first/last" "expected 6"

* Test 7.7: Large interval with small data
clear
set obs 10
gen t = _n
gen x = 1
crangestat (sum) s=x, interval(t -100 100)
if s[5] == 10 test_pass "large interval with small data"
else test_fail "large interval" "expected 10, got `=s[5]'"

* Test 7.8: Zero-width data range
clear
set obs 100
gen t = 50
gen x = _n
crangestat (sum) s=x, interval(t 0 0)
* All have t=50, so all included
if s[1] == 5050 test_pass "zero-width data range"
else test_fail "zero-width" "expected 5050, got `=s[1]'"

* Test 7.9: Multiple variables same stat
clear
set obs 100
gen t = _n
gen x = t
gen y = t * 2
crangestat (mean) mx=x (mean) my=y, interval(t -2 2)
if mx[50] == 50 & my[50] == 100 test_pass "multiple variables same stat"
else test_fail "multi var same stat" "values wrong"

* Test 7.10: Duplicate observations
clear
set obs 200
* Each t appears twice
gen t = ceil(_n / 2)
gen x = _n
crangestat (count) n=x, interval(t -2 2)
* Each unique t has 2 obs, so count should be 10 for middle obs
if n[100] == 10 test_pass "duplicate observations"
else test_fail "duplicates" "expected 10, got `=n[100]'"

* SECTION 8: Large datasets (5 tests)
print_section "Large Datasets"

* Test 8.1: 10K observations
clear
set obs 10000
gen t = _n
gen x = runiform()
benchmark_rangestat mean x, interval(t -10 10) testname("10K observations")

* Test 8.2: 50K observations
clear
set obs 50000
gen t = _n
gen x = runiform()
benchmark_rangestat mean x, interval(t -5 5) testname("50K observations")

* Test 8.3: 100K observations
clear
set obs 100000
gen t = _n
gen x = runiform()
benchmark_rangestat mean x, interval(t -5 5) testname("100K observations")

* Test 8.4: Large with by-groups
clear
set obs 50000
gen group = mod(_n - 1, 100)
gen t = ceil(_n / 100)
gen x = runiform()
sort group t
benchmark_rangestat mean x, interval(t -5 5) by(group) testname("large with by-groups")

* Test 8.5: Large with multiple stats
clear
set obs 50000
gen t = _n
gen x = runiform()
benchmark_rangestat mean x, interval(t -5 5) testname("large multi-stat: mean")
benchmark_rangestat sd x, interval(t -5 5) testname("large multi-stat: sd")
benchmark_rangestat min x, interval(t -5 5) testname("large multi-stat: min")
benchmark_rangestat max x, interval(t -5 5) testname("large multi-stat: max")

* Test 8.6: Path B with duplicate keys (run optimization)
* 10K obs, 200 unique keys → 50 obs per key. Enters Path B (!excludeself, g_count>=1000)
* and each run broadcasts to 50 obs.
clear
set obs 10000
set seed 88888
gen t = ceil(_n / 50)
gen x = rnormal()
benchmark_rangestat mean x, interval(t -5 5) testname("Path B: dup keys, mean")
benchmark_rangestat min x, interval(t -5 5) testname("Path B: dup keys, min")
benchmark_rangestat max x, interval(t -5 5) testname("Path B: dup keys, max")
benchmark_rangestat sd x, interval(t -5 5) testname("Path B: dup keys, sd")

* Test 8.7: Path C parallel sliding window (large + excludeself)
* 20K obs, 1 group, excludeself → Path C since excludeself prevents Path B.
* nonmiss_count=20000 > PARALLEL_THRESHOLD=10000, so parallel sliding window.
clear
set obs 20000
set seed 99988
gen t = _n
gen x = rnormal()
benchmark_rangestat mean x, interval(t -10 10) excludeself testname("Path C: parallel sliding, mean")
benchmark_rangestat count x, interval(t -10 10) excludeself testname("Path C: parallel sliding, count")
benchmark_rangestat min x, interval(t -10 10) excludeself testname("Path C: parallel sliding, min")
benchmark_rangestat sd x, interval(t -10 10) excludeself testname("Path C: parallel sliding, sd")

* Test 8.8: Path A cross-group parallel with rangestat comparison
* 500 groups × 100 obs = 50K obs. avg_group_size=100 < 500 and ngroups=500 >= 8.
clear
set obs 50000
set seed 77788
gen group = mod(_n - 1, 500)
gen t = ceil(_n / 500)
gen x = rnormal()
sort group t
benchmark_rangestat mean x, interval(t -5 5) by(group) testname("Path A: cross-group, mean")
benchmark_rangestat min x, interval(t -5 5) by(group) testname("Path A: cross-group, min")
benchmark_rangestat sd x, interval(t -5 5) by(group) testname("Path A: cross-group, sd")

* SECTION 9: Real-world scenarios (5 tests)
print_section "Real-World Scenarios"

* Test 9.1: Rolling mean (time series)
clear
* Trading days in a year
set obs 252
gen date = _n
gen price = 100 + runiform() * 10
benchmark_rangestat mean price, interval(date -4 0) testname("rolling mean (time series)")

* Test 9.2: Panel data rolling window
ctools_fixture grunfeld, clear
sort company year
benchmark_rangestat mean invest, interval(year -2 0) by(company) testname("panel data rolling window")

* Test 9.3: Age-based similar observations
ctools_fixture nlswork, clear
keep if !missing(ln_wage) & !missing(age)
benchmark_rangestat mean ln_wage, interval(age -1 1) testname("age-based similar observations")

* Test 9.4: Leave-one-out cross-validation
clear
set obs 1000
set seed 12345
gen x = rnormal()
gen y = 2 * x + rnormal()
gen obs = _n
crangestat (mean) loo_y=y, interval(obs . .) excludeself
* LOO mean for obs 500: (sum of all y - y[500]) / 999
quietly summarize y
local total_sum = r(sum)
local expected_loo = (`total_sum' - y[500]) / 999
sigfigs `=loo_y[500]' `expected_loo'
if r(sigfigs) >= $DEFAULT_SIGFIGS {
    test_pass "leave-one-out cross-validation"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "loo cv" "sigfigs=`sf'"
}

* Test 9.5: Cumulative statistics
clear
set obs 100
gen t = _n
gen x = runiform()
crangestat (sum) cumsum=x (count) cumcount=x (mean) cummean=x, interval(t . 0)
if cumcount[100] == 100 test_pass "cumulative statistics"
else test_fail "cumulative" "expected 100, got `=cumcount[100]'"

* SECTION: Intentional Error Tests
* These tests verify that crangestat returns the same error codes as rangestat
* when given invalid inputs or error conditions.
* Note: rangestat is a user-written command (ssc install rangestat).
* If rangestat is not installed, tests compare against expected behavior.
print_section "Intentional Error Tests"

* Check if rangestat is installed
capture which rangestat
local rangestat_installed = (_rc == 0)

* Variable doesn't exist
clear
set obs 100
gen t = _n
gen x = runiform()
if `rangestat_installed' {
    test_error_match, stata_cmd(rangestat (mean) nonexistent_var, interval(t -5 5)) ctools_cmd(crangestat (mean) result=nonexistent_var, interval(t -5 5)) testname("nonexistent variable")
}
else {
    capture crangestat (mean) result=nonexistent_var, interval(t -5 5)
    if _rc != 0 test_pass "[error] nonexistent variable (rc=`=_rc') [rangestat not installed]"
    else test_fail "[error] nonexistent variable" "should have errored"
}

* Interval variable doesn't exist
clear
set obs 100
gen t = _n
gen x = runiform()
if `rangestat_installed' {
    test_error_match, stata_cmd(rangestat (mean) x, interval(nonexistent_t -5 5)) ctools_cmd(crangestat (mean) result=x, interval(nonexistent_t -5 5)) testname("nonexistent interval variable")
}
else {
    capture crangestat (mean) result=x, interval(nonexistent_t -5 5)
    if _rc != 0 test_pass "[error] nonexistent interval variable (rc=`=_rc') [rangestat not installed]"
    else test_fail "[error] nonexistent interval variable" "should have errored"
}

* Missing interval option
clear
set obs 100
gen t = _n
gen x = runiform()
if `rangestat_installed' {
    test_error_match, stata_cmd(rangestat (mean) x) ctools_cmd(crangestat (mean) result=x) testname("missing interval option")
}
else {
    capture crangestat (mean) result=x
    if _rc != 0 test_pass "[error] missing interval option (rc=`=_rc') [rangestat not installed]"
    else test_fail "[error] missing interval option" "should have errored"
}

* Invalid statistic function
clear
set obs 100
gen t = _n
gen x = runiform()
if `rangestat_installed' {
    test_error_match, stata_cmd(rangestat (invalid_stat) x, interval(t -5 5)) ctools_cmd(crangestat (invalid_stat) result=x, interval(t -5 5)) testname("invalid statistic function")
}
else {
    capture crangestat (invalid_stat) result=x, interval(t -5 5)
    if _rc != 0 test_pass "[error] invalid statistic function (rc=`=_rc') [rangestat not installed]"
    else test_fail "[error] invalid statistic function" "should have errored"
}

* Empty dataset
clear
set obs 0
gen t = .
gen x = .
if `rangestat_installed' {
    capture rangestat (mean) result=x, interval(t -5 5)
    local stata_rc = _rc
    capture crangestat (mean) result=x, interval(t -5 5)
    local ctools_rc = _rc
    if `stata_rc' == `ctools_rc' test_pass "[error] empty dataset (rc=`stata_rc')"
    else test_fail "[error] empty dataset" "rangestat rc=`stata_rc', crangestat rc=`ctools_rc'"
}
else {
    capture crangestat (mean) result=x, interval(t -5 5)
    if _rc != 0 test_pass "[error] empty dataset (rc=`=_rc') [rangestat not installed]"
    else test_fail "[error] empty dataset" "should have errored"
}

* SECTION 10: Additional statistics coverage (5 tests)
print_section "Additional Statistics"

* Test 10.1: P5 statistic
clear
set obs 200
gen obs = _n
gen x = obs
benchmark_range_pctile p5 x, interval(obs -20 20) testname("p5 statistic")

* Test 10.2: P10 statistic
clear
set obs 200
gen obs = _n
gen x = obs
benchmark_range_pctile p10 x, interval(obs -20 20) testname("p10 statistic")

* Test 10.3: P90 statistic
clear
set obs 200
gen obs = _n
gen x = obs
benchmark_range_pctile p90 x, interval(obs -20 20) testname("p90 statistic")

* Test 10.4: P95 statistic
clear
set obs 200
gen obs = _n
gen x = obs
benchmark_range_pctile p95 x, interval(obs -20 20) testname("p95 statistic")

* Test 10.5: All percentiles at once
clear
set obs 200
gen obs = _n
gen x = obs
benchmark_rangestat median x, interval(obs -20 20) testname("all percentiles: median vs rangestat")
* Also verify ordering: p1 <= p5 <= p10 <= p25 <= p50 <= p75 <= p90 <= p95 <= p99
crangestat (p1) xp1=x (p5) xp5=x (p10) xp10=x (p25) xp25=x (median) xp50=x (p75) xp75=x (p90) xp90=x (p95) xp95=x (p99) xp99=x, interval(obs -20 20)
local ordered = 1
forvalues i = 80/120 {
    if xp1[`i'] > xp5[`i'] | xp5[`i'] > xp10[`i'] | xp10[`i'] > xp25[`i'] | xp25[`i'] > xp50[`i'] | xp50[`i'] > xp75[`i'] | xp75[`i'] > xp90[`i'] | xp90[`i'] > xp95[`i'] | xp95[`i'] > xp99[`i'] {
        local ordered = 0
    }
}
if `ordered' test_pass "all percentiles ordered correctly"
else test_fail "all percentiles" "percentiles not in correct order"

* SECTION 11: Rangestat head-to-head with real data (5 tests)
print_section "Rangestat Head-to-Head (real data)"

* Test 11.1: Rolling stats on Grunfeld panel
ctools_fixture grunfeld, clear
sort company year
benchmark_rangestat mean invest, interval(year -2 2) by(company) testname("grunfeld: rolling mean")
benchmark_rangestat sd invest, interval(year -2 2) by(company) testname("grunfeld: rolling sd")
benchmark_rangestat count invest, interval(year -2 2) by(company) testname("grunfeld: rolling count")

* Test 11.2: nlswork age-based stats
ctools_fixture nlswork, clear
keep if !missing(ln_wage) & !missing(age)
benchmark_rangestat mean ln_wage, interval(age -2 2) testname("nlswork: mean by age")
benchmark_rangestat min ln_wage, interval(age -2 2) testname("nlswork: min by age")

* SECTION 12: Negative and mixed values (5 tests)
print_section "Negative and Mixed Values"

* Test 12.1: Negative source values
clear
set obs 100
gen t = _n
gen x = _n - 50
crangestat (mean) m=x, interval(t -2 2)
* At obs 50, values are -2,-1,0,1,2: mean=0
if abs(m[50]) < 1e-10 test_pass "negative source values: mean"
else test_fail "negative source: mean" "expected ~0, got `=m[50]'"

* Test 12.2: Negative source sum
clear
set obs 100
gen t = _n
gen x = _n - 50
crangestat (sum) s=x, interval(t -2 2)
* At obs 50, values are -2,-1,0,1,2: sum=0
if abs(s[50]) < 1e-10 test_pass "negative source values: sum"
else test_fail "negative source: sum" "expected ~0, got `=s[50]'"

* Test 12.3: Negative key values
clear
set obs 100
gen t = _n - 50
gen x = 1
crangestat (count) n=x, interval(t -2 2)
* At obs 50 (t=0), window [-2,2] includes t=-2,-1,0,1,2 = 5 obs
if n[50] == 5 test_pass "negative key values"
else test_fail "negative key values" "expected 5, got `=n[50]'"

* Test 12.4: Mixed positive/negative with rangestat
clear
set obs 200
set seed 54321
gen t = _n
gen x = rnormal()
benchmark_rangestat mean x, interval(t -5 5) testname("mixed values: mean")
benchmark_rangestat sd x, interval(t -5 5) testname("mixed values: sd")

* Test 12.5: Large magnitude values (numerical stability)
clear
set obs 100
gen t = _n
gen x = _n * 1e8
crangestat (mean) m=x (sd) s=x, interval(t -2 2)
* At obs 50, values 48e8..52e8, mean = 50e8 = 5e9
sigfigs `=m[50]' 5e9
if r(sigfigs) >= $DEFAULT_SIGFIGS {
    test_pass "large magnitude values: mean"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "large magnitude: mean" "sigfigs=`sf'"
}

* SECTION 13: Data ordering and precision (5 tests)
print_section "Data Ordering and Precision"

* Test 13.1: Random order with rangestat comparison
clear
set obs 500
set seed 99999
gen t = runiform() * 500
gen x = rnormal()
benchmark_rangestat mean x, interval(t -5 5) testname("random order: mean")
benchmark_rangestat count x, interval(t -5 5) testname("random order: count")

* Test 13.2: Float precision data
clear
set obs 100
gen t = _n
gen float x = _n + 0.1
benchmark_rangestat mean x, interval(t -2 2) testname("float precision data")

* Test 13.3: An existing result is protected, as in rangestat.
clear
set obs 100
gen t = _n
gen x = _n
gen double existing_var = 999
capture crangestat (mean) existing_var=x, interval(t -2 2)
local result = _rc
count if existing_var != 999
if `result' == 110 & r(N) == 0 test_pass "existing result rejected without modification"
else test_fail "existing result protection" "expected 110 and unchanged values"

* Test 13.4: Very small interval with dense data
clear
set obs 10000
gen t = _n / 100
gen x = rnormal()
benchmark_rangestat count x, interval(t -0.01 0.01) testname("small interval dense data")

* Test 13.5: Multiple source variables, different stats
clear
set obs 100
gen t = _n
gen x = _n
gen y = _n * 2
gen z = rnormal()
crangestat (mean) mx=x (sum) sy=y (sd) sdz=z (min) minx=x (max) maxy=y, interval(t -3 3)
* Verify mx[50] = 50, sy[50] = 2*(47+48+49+50+51+52+53) = 2*350 = 700
sigfigs `=mx[50]' 50
local sf1 = r(sigfigs)
sigfigs `=sy[50]' 700
local sf2 = r(sigfigs)
if `sf1' >= $DEFAULT_SIGFIGS & `sf2' >= $DEFAULT_SIGFIGS & minx[50] == 47 & maxy[50] == 106 test_pass "multiple source vars different stats"
else test_fail "multi source vars" "mx=`=mx[50]' sy=`=sy[50]' minx=`=minx[50]' maxy=`=maxy[50]'"

* SECTION 14: Advanced by-group tests (5 tests)
print_section "Advanced by-group Tests"

* Test 14.1: by-group + excludeself with rangestat comparison
clear
set obs 200
gen group = mod(_n - 1, 2)
gen t = ceil(_n / 2)
gen x = rnormal()
sort group t
benchmark_rangestat mean x, interval(t -3 3) by(group) excludeself testname("by + excludeself: mean")
benchmark_rangestat count x, interval(t -3 3) by(group) excludeself testname("by + excludeself: count")

* Test 14.2: Many by-groups (100 groups)
clear
set obs 10000
gen group = mod(_n - 1, 100)
gen t = ceil(_n / 100)
gen x = 1
sort group t
crangestat (sum) s=x, interval(t . 0) by(group)
* Each group has 100 obs with t=1..100. At t=50 (obs 50 within each group), cumsum=50
if s[50] == 50 test_pass "100 by-groups"
else test_fail "100 by-groups" "expected 50, got `=s[50]'"

* Test 14.3: Unequal group sizes
clear
set obs 300
gen group = cond(_n <= 100, 0, cond(_n <= 250, 1, 2))
gen t = cond(group == 0, _n, cond(group == 1, _n - 100, _n - 250))
gen x = 1
sort group t
crangestat (count) n=x, interval(t . .) by(group)
* Group 0: 100 obs, Group 1: 150 obs, Group 2: 50 obs
if n[1] == 100 & n[101] == 150 & n[251] == 50 test_pass "unequal group sizes"
else test_fail "unequal group sizes" "n[1]=`=n[1]' n[101]=`=n[101]' n[251]=`=n[251]'"

* Test 14.4: by-group with infinite interval and rangestat
clear
set obs 400
gen group = mod(_n - 1, 4)
gen t = ceil(_n / 4)
set seed 11111
gen x = rnormal()
sort group t
benchmark_rangestat mean x, interval(t . .) by(group) testname("by infinite: mean")
benchmark_rangestat sd x, interval(t . .) by(group) testname("by infinite: sd")

* Test 14.5: by-group where groups have different t ranges
clear
set obs 200
gen group = _n <= 100
gen t = cond(group == 1, _n, _n + 1000)
gen x = 1
sort group t
crangestat (sum) s=x, interval(t -5 5) by(group)
* Groups have non-overlapping t ranges, results should be independent
* Group 1 (obs 1-100): t=1..100, at obs 50 sum should be 11
* Group 0 (obs 101-200): t=1101..1200, at obs 150 sum should be 11
if s[50] == 11 & s[150] == 11 test_pass "by-groups with non-overlapping t ranges"
else test_fail "non-overlapping t" "s[50]=`=s[50]' s[150]=`=s[150]'"

* SECTION 15: Auto dataset head-to-head
print_section "Auto Dataset"

* Test 15.1: Rolling stats on price by rep78
sysuse auto, clear
keep if !missing(rep78) & !missing(price) & !missing(mpg)
sort rep78 price
benchmark_rangestat mean mpg, interval(price -500 500) by(rep78) testname("auto: rolling mean mpg by rep78")
benchmark_rangestat count mpg, interval(price -500 500) by(rep78) testname("auto: rolling count mpg by rep78")

* Test 15.2: Min/max on weight within price range
sysuse auto, clear
keep if !missing(weight) & !missing(price)
benchmark_rangestat min weight, interval(price -1000 1000) testname("auto: min weight by price")
benchmark_rangestat max weight, interval(price -1000 1000) testname("auto: max weight by price")

* Test 15.3: Median and IQR on mpg within weight range
sysuse auto, clear
keep if !missing(mpg) & !missing(weight)
benchmark_rangestat median mpg, interval(weight -300 300) testname("auto: median mpg by weight")

* Test 15.4: Excludeself on auto data
sysuse auto, clear
keep if !missing(mpg) & !missing(price)
crangestat (mean) c_loo=mpg, interval(price . .) excludeself
* LOO mean: (sum_all - mpg_i) / (N - 1)
quietly summarize mpg
local total_sum = r(sum)
local N = r(N)
sigfigs `=c_loo[1]' `=(`total_sum' - mpg[1]) / (`N' - 1)'
if r(sigfigs) >= $DEFAULT_SIGFIGS {
    test_pass "auto: LOO mean mpg"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "auto: LOO mean mpg" "sigfigs=`sf'"
}

* Test 15.5: Multiple stats on auto with foreign grouping
sysuse auto, clear
keep if !missing(mpg) & !missing(price) & !missing(weight)
sort foreign price
benchmark_rangestat mean mpg, interval(price -2000 2000) by(foreign) testname("auto: multi-stat by foreign")

* SECTION 16: Non-uniform key spacing
print_section "Non-Uniform Key Spacing"

* Test 16.1: Gaps in time series (missing dates)
clear
set obs 100
gen t = _n
* Introduce gaps: remove every 5th observation's key
replace t = t + 10 * floor((_n - 1) / 5)
gen x = 1
benchmark_rangestat count x, interval(t -2 2) testname("gaps in time series")

* Test 16.2: Exponential spacing (log-scale data)
clear
set obs 50
gen t = exp(_n / 10)
gen x = _n
benchmark_rangestat mean x, interval(t -0.5 0.5) testname("exponential spacing")

* Test 16.3: Clustered keys (many ties with gaps)
clear
set obs 500
* 5 clusters of 100 obs each, at t = 10, 20, 30, 40, 50
gen t = (floor((_n - 1) / 100) + 1) * 10
gen x = _n
crangestat (mean) m=x (count) n=x, interval(t -5 5)
* At t=10, only the 100 obs with t=10 are in range [5,15]
* Mean of obs 1..100 = 50.5, count = 100
sigfigs `=m[1]' 50.5
if r(sigfigs) >= $DEFAULT_SIGFIGS & n[1] == 100 {
    test_pass "clustered keys"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "clustered keys" "m=`=m[1]' (sf=`sf'), n=`=n[1]'"
}

* Test 16.4: Non-integer key with rangestat
clear
set obs 200
set seed 77777
gen t = runiform() * 100
gen x = rnormal()
benchmark_rangestat mean x, interval(t -2.5 2.5) testname("non-integer key: mean")
benchmark_rangestat sd x, interval(t -2.5 2.5) testname("non-integer key: sd")

* Test 16.5: Date-like key with weekly gaps
clear
set obs 365
gen day = _n
* Only weekdays (remove weekends)
gen dow = mod(_n - 1, 7)
keep if dow < 5
gen x = rnormal()
benchmark_rangestat mean x, interval(day -7 7) testname("weekday-only keys")

* SECTION 17: Combined features stress tests
print_section "Combined Features"

* Test 17.1: by + excludeself + missing + multiple stats
clear
set obs 600
gen group = mod(_n - 1, 3)
gen t = ceil(_n / 3)
set seed 22222
gen x = rnormal()
* Sprinkle missing values
replace x = . if mod(_n, 7) == 0
sort group t
benchmark_rangestat mean x, interval(t -4 4) by(group) excludeself testname("combined: mean (by+excl+miss)")
benchmark_rangestat count x, interval(t -4 4) by(group) excludeself testname("combined: count (by+excl+miss)")

* Test 17.2: All percentiles with by-group on real data
ctools_fixture grunfeld, clear
sort company year
benchmark_rangestat median invest, interval(year -3 3) by(company) testname("grunfeld: median by company")
crangestat (p10) c_p10=invest (p25) c_p25=invest (median) c_p50=invest (p75) c_p75=invest (p90) c_p90=invest, interval(year -3 3) by(company)
* Verify percentile ordering within each observation
local ordered = 1
quietly count
forvalues i = 1/`=r(N)' {
    if !missing(c_p10[`i']) & !missing(c_p90[`i']) {
        if c_p10[`i'] > c_p25[`i'] | c_p25[`i'] > c_p50[`i'] | c_p50[`i'] > c_p75[`i'] | c_p75[`i'] > c_p90[`i'] {
            local ordered = 0
        }
    }
}
if `ordered' test_pass "grunfeld: percentiles by company"
else test_fail "grunfeld: percentiles by company" "percentile ordering violated"

* Test 17.3: Skewness and kurtosis with by-group + rangestat
ctools_fixture nlswork, clear
keep if !missing(ln_wage) & !missing(age) & !missing(race)
sort race age
benchmark_rangestat skewness ln_wage, interval(age -3 3) by(race) testname("nlswork: skewness by race")
benchmark_rangestat kurtosis ln_wage, interval(age -3 3) by(race) testname("nlswork: kurtosis by race")

* Test 17.4: first/last/firstnm/lastnm comprehensive
clear
set obs 100
gen t = _n
gen x = _n * 10
replace x = . in 3
replace x = . in 97
crangestat (first) c_first=x (last) c_last=x (firstnm) c_fnm=x (lastnm) c_lnm=x, interval(t -2 2)
* At obs 3 (t=3): window [1,5], first=10(t=1), last=50(t=5)
* x[3]=., so firstnm should be 10 (first non-missing), lastnm=50
if c_first[3] == 10 & c_last[3] == 50 & c_fnm[3] == 10 & c_lnm[3] == 50 test_pass "first/last/firstnm/lastnm with missing"
else test_fail "first/last/firstnm/lastnm" "first=`=c_first[3]' last=`=c_last[3]' fnm=`=c_fnm[3]' lnm=`=c_lnm[3]'"

* Test 17.5: Large dataset with all feature combinations
clear
set obs 5000
gen group = mod(_n - 1, 10)
gen t = ceil(_n / 10)
set seed 33333
gen x = rnormal() * 100
gen y = runiform() * 50
replace x = . if mod(_n, 13) == 0
sort group t
benchmark_rangestat mean x, interval(t -5 5) by(group) excludeself testname("large combined: mean")

* SECTION 18: Auto-naming convention
print_section "Auto-Naming Convention"

* Test 18.1: Default name for mean
clear
set obs 50
gen t = _n
gen price = _n * 100
crangestat (mean) price, interval(t -3 3)
* Convention is varname_stat, so (mean) price → price_mean
capture confirm variable price_mean
if _rc == 0 {
    sigfigs `=price_mean[25]' 2500
    if r(sigfigs) >= $DEFAULT_SIGFIGS {
        test_pass "auto-name: mean"
    }
    else {
        local sf : display %5.1f r(sigfigs)
        test_fail "auto-name: mean" "sigfigs=`sf'"
    }
}
else {
    test_fail "auto-name: mean" "variable price_mean not created"
}

* Test 18.2: Default name for count
clear
set obs 50
gen t = _n
gen val = 1
crangestat (count) val, interval(t -2 2)
capture confirm variable val_count
if _rc == 0 {
    if val_count[25] == 5 test_pass "auto-name: count"
    else test_fail "auto-name: count" "expected 5, got `=val_count[25]'"
}
else {
    test_fail "auto-name: count" "variable val_count not created"
}

* Test 18.3: Default names for multiple stats
clear
set obs 50
gen t = _n
gen x = _n
crangestat (mean) x (sd) x (min) x (max) x, interval(t -2 2)
capture confirm variable x_mean
local rc1 = _rc
capture confirm variable x_sd
local rc2 = _rc
capture confirm variable x_min
local rc3 = _rc
capture confirm variable x_max
local rc4 = _rc
if `rc1' == 0 & `rc2' == 0 & `rc3' == 0 & `rc4' == 0 test_pass "auto-name: multiple stats"
else test_fail "auto-name: multiple stats" "not all variables created"

* Test 18.4: Mixed explicit and auto names
clear
set obs 50
gen t = _n
gen x = _n
crangestat (mean) my_mean=x (sd) x, interval(t -2 2)
capture confirm variable my_mean
local rc1 = _rc
capture confirm variable x_sd
local rc2 = _rc
if `rc1' == 0 & `rc2' == 0 test_pass "auto-name: mixed explicit and auto"
else test_fail "auto-name: mixed" "my_mean rc=`rc1', x_sd rc=`rc2'"

* SECTION 19: Known distribution verification
print_section "Known Distribution Verification"

* Test 19.1: Mean and SD of uniform distribution
clear
set obs 100000
set seed 44444
gen t = _n
gen x = runiform()
* With infinite interval, mean ~ 0.5, sd ~ 1/sqrt(12) = 0.2887
crangestat (mean) m=x (sd) s=x, interval(t . .)
sigfigs `=m[1]' 0.5
local sf_m = r(sigfigs)
sigfigs `=s[1]' `=1/sqrt(12)'
local sf_s = r(sigfigs)
* With 100K obs, we expect ~2.5 sigfigs of sampling accuracy
if `sf_m' >= 2 & `sf_s' >= 2 {
    test_pass "uniform distribution: mean and sd"
}
else {
    local sf_m_fmt : display %5.1f `sf_m'
    local sf_s_fmt : display %5.1f `sf_s'
    test_fail "uniform distribution" "mean sf=`sf_m_fmt', sd sf=`sf_s_fmt'"
}

* Test 19.2: Sum of constants
clear
set obs 1000
gen t = _n
gen x = 7.5
crangestat (sum) s=x (mean) m=x (sd) sdx=x (count) n=x, interval(t . .)
* sum = 7500, mean = 7.5, sd = 0, count = 1000
sigfigs `=s[1]' 7500
local sf_sum = r(sigfigs)
sigfigs `=m[1]' 7.5
local sf_mean = r(sigfigs)
if `sf_sum' >= $DEFAULT_SIGFIGS & `sf_mean' >= $DEFAULT_SIGFIGS & n[1] == 1000 & (missing(sdx[1]) | sdx[1] == 0) test_pass "constant values: sum, mean, sd, count"
else test_fail "constant values" "sum=`=s[1]' mean=`=m[1]' sd=`=sdx[1]' n=`=n[1]'"

* Test 19.3: Known linear sequence stats
clear
set obs 100
gen t = _n
gen x = _n
crangestat (mean) m=x (sum) s=x (min) lo=x (max) hi=x (count) n=x, interval(t . .)
* For x = 1..100: mean=50.5, sum=5050, min=1, max=100, count=100
sigfigs `=m[1]' 50.5
local sf_m = r(sigfigs)
sigfigs `=s[1]' 5050
local sf_s = r(sigfigs)
if `sf_m' >= $DEFAULT_SIGFIGS & `sf_s' >= $DEFAULT_SIGFIGS & lo[1] == 1 & hi[1] == 100 & n[1] == 100 test_pass "linear sequence: all stats correct"
else test_fail "linear sequence" "m=`=m[1]' s=`=s[1]' lo=`=lo[1]' hi=`=hi[1]' n=`=n[1]'"

* Test 19.4: Variance of known data
clear
set obs 5
gen t = _n
gen x = .
replace x = 2 in 1
replace x = 4 in 2
replace x = 4 in 3
replace x = 4 in 4
replace x = 5 in 5
* Variance (N-1 denom): mean=3.8, SS=((2-3.8)^2+(4-3.8)^2*3+(5-3.8)^2)/(5-1)
* = (3.24 + 0.12 + 1.44) / 4 = 4.8 / 4 = 1.2
crangestat (variance) v=x, interval(t . .)
sigfigs `=v[1]' 1.2
if r(sigfigs) >= $DEFAULT_SIGFIGS {
    test_pass "known variance calculation"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "known variance" "expected 1.2, got `=v[1]' (sf=`sf')"
}

* Test 19.5: Median of odd and even counts
clear
set obs 10
gen t = _n
gen x = _n * 10
* Window of 5 (odd): median = middle value
crangestat (median) med5=x, interval(t -2 2)
* At obs 5 (t=5), window [3,7], values 30,40,50,60,70 → median=50
if med5[5] == 50 test_pass "median: odd count window"
else test_fail "median: odd count" "expected 50, got `=med5[5]'"

* SECTION 20: Skewed and extreme data
print_section "Skewed and Extreme Data"

* Test 20.1: Log-normal data (right-skewed)
clear
set obs 1000
set seed 55555
gen t = _n
gen x = exp(rnormal())
benchmark_rangestat mean x, interval(t -50 50) testname("lognormal: mean")

* Test 20.2: Data with outliers
clear
set obs 101
gen t = _n
gen x = 0
replace x = 1000 in 51
crangestat (mean) m=x (median) med=x (sd) s=x (min) lo=x (max) hi=x, interval(t -5 5)
* At obs 51 (t=51), window [46,56] = 11 obs, one is 1000, rest are 0
* Mean = 1000/11 ≈ 90.909, median = 0, min = 0, max = 1000
sigfigs `=m[51]' `=1000/11'
local sf_m = r(sigfigs)
if `sf_m' >= $DEFAULT_SIGFIGS & med[51] == 0 & lo[51] == 0 & hi[51] == 1000 {
    test_pass "data with outliers"
}
else {
    local sf_m_fmt : display %5.1f `sf_m'
    test_fail "data with outliers" "mean sf=`sf_m_fmt' med=`=med[51]' lo=`=lo[51]' hi=`=hi[51]'"
}

* Test 20.3: Very small values (near machine epsilon)
clear
set obs 100
gen t = _n
gen x = _n * 1e-15
crangestat (mean) m=x (sum) s=x, interval(t -2 2)
* At obs 50, values 48e-15..52e-15, mean = 50e-15 = 5e-14
sigfigs `=m[50]' 5e-14
if r(sigfigs) >= $DEFAULT_SIGFIGS {
    test_pass "very small values"
}
else {
    local sf : display %5.1f r(sigfigs)
    test_fail "very small values" "sigfigs=`sf'"
}

* Test 20.4: Mixed magnitude within same window
clear
set obs 20
gen t = _n
gen x = cond(mod(_n, 2) == 0, 1e6, 1e-6)
benchmark_rangestat mean x, interval(t -2 2) testname("mixed magnitude")

* Test 20.5: Census dataset — population-based range stats
capture ctools_fixture census, clear
if _rc == 0 {
    keep if !missing(pop) & !missing(medage)
    benchmark_rangestat mean pop, interval(medage -1 1) testname("census: mean pop by medage")
}
else {
    test_fail "census: mean pop by medage [dataset not available]" "required validation fixture could not be loaded"
}

* SECTION 21: By-group identity and long windows
print_section "By-group Identity and Long Windows"

* Test 21.1: String by-variable
sysuse auto, clear
gen str8 grp = cond(foreign, "foreign", "domestic")
gen long t = _n
benchmark_rangestat mean price, interval(t -5 5) by(grp) testname("string by-variable")

* Test 21.2: . and .a are separate by-groups, interleaved in data order
sysuse auto, clear
gen double g = cond(mod(_n, 3) == 0, ., cond(mod(_n, 3) == 1, .a, 1))
gen long t = _n
benchmark_rangestat sum price, interval(t -10 10) by(g) testname("by-groups . and .a kept distinct")

* Test 21.3: min/max over windows of 2^20+ observations (sparse-table levels
* are capped, so long ranges span several blocks)
clear
set seed 20260927
set obs 1100000
gen long t = _n
gen double x = runiform()
egen double ref_min = min(x)
egen double ref_max = max(x)
capture crangestat (min) c_min=x (max) c_max=x, interval(t . .)
local rc = _rc
if `rc' {
    test_fail "min/max over a 1.1M-observation window" "crangestat rc=`rc'"
}
else {
    count if c_min != ref_min | c_max != ref_max
    if r(N) == 0 test_pass "min/max over a 1.1M-observation window"
    else test_fail "min/max over a 1.1M-observation window" "`r(N)' mismatches vs egen"
}

* Endpoint missing codes and excludeself must match the reference exactly.
quietly do validation/support/coverage_helpers.do
clear
set obs 24
gen long t=_n
gen byte g=mod(_n,2)
gen double x=_n
replace x=.a if mod(_n,4)==1
replace x=.z if mod(_n,4)==0
foreach radius in 1 12 {
    foreach grouping in "" "by(g)" {
        foreach exclusion in "" "excludeself" {
            coverage_data, reference(rangestat (first) x (last) x (firstnm) x (lastnm) x, interval(t -`radius' `radius') `grouping' `exclusion') ///
                candidate(crangestat (first) x (last) x (firstnm) x (lastnm) x, interval(t -`radius' `radius') `grouping' `exclusion') ///
                name("endpoint semantics radius `radius' `grouping' `exclusion'")
        }
    }
}
replace x=.a
coverage_data, reference(rangestat (first) x (last) x, interval(t 0 0)) ///
    candidate(crangestat (first) x (last) x, interval(t 0 0)) ///
    name("all extended-missing endpoints retain codes")

* SUMMARY
* Rollback of failed calls
* A failed or interrupted crangestat leaves the data as they were without a
* snapshot of the dataset; option snapshot preserves it instead and option
* fast undoes nothing (see validation/support/rollback_helpers.do). The hook
* $CTOOLS_crangestat_fault fails the call with r(1), as Break would:
* outputs  after the result variables were created and labeled
* post     after the plugin filled them
print_section "Rollback of Failed Calls"
capture confirm file "validation/support/rollback_helpers.do"
if !_rc do "validation/support/rollback_helpers.do"
else do "rollback_helpers.do"

clear
set seed 1414
set obs 2500
gen long id = _n
gen int f1 = mod(_n, 31) + 1
gen int month = mod(_n * 13, 40)
gen double y = rnormal()
gen float x1 = rnormal()
gen byte cat = mod(_n, 3)
label define rb_cat 0 "zero" 1 "one" 2 "two"
label values cat rb_cat
label variable y "outcome"
label data "crangestat rollback data"
note: dataset note
note y: note on y
char _dta[rb_char] dataset characteristic
char x1[rb_char] x1 characteristic
sort f1 month id
tempfile rb_copy rb_out
save `rb_copy'

_ctools_rb_case, cmd(crangestat (mean) y (sd) rb_sd=x1 (count) x1, interval(month -3 3) by(f1)) ///
    global(CTOOLS_crangestat_fault) fault(outputs) testname("[rollback] outputs created")
_ctools_rb_case, cmd(crangestat (median) y (max) x1, interval(month -3 3) excludeself) ///
    global(CTOOLS_crangestat_fault) fault(post) testname("[rollback] after plugin")

* Options snapshot and fast give the default's results; together they are refused
use `rb_copy', clear
crangestat (mean) y (sd) x1, interval(month -3 3) by(f1)
save `rb_out', replace
foreach mode in snapshot fast {
    use `rb_copy', clear
    crangestat (mean) y (sd) x1, interval(month -3 3) by(f1) `mode'
    capture cf _all using `rb_out', all
    if !_rc test_pass "[rollback] option `mode' gives the default results"
    else test_fail "[rollback] option `mode' gives the default results" "results differ"
}
use `rb_copy', clear
capture crangestat (mean) y, interval(month -3 3) snapshot fast
local rc = _rc
capture cf _all using `rb_copy', all
if `rc' == 198 & !_rc test_pass "[rollback] snapshot and fast together refused"
else test_fail "[rollback] snapshot and fast together refused" "rc=`rc', data changed=`=_rc!=0'"

* Option fast undoes nothing, but a failed call must not leave values that
* read as results: outputs it created stay missing (an empty sample and
* non-integer frequency weights fail inside the plugin, the hook before it)
local fast_names `""empty sample" "non-integer fweights" "outputs hook""'
forvalues k = 1/3 {
    use `rb_copy', clear
    gen double rb_fw = 1.5
    if `k' == 1 local q "if month > 1000"
    if `k' == 2 local q "[fw=rb_fw]"
    if `k' == 3 local q ""
    local name : word `k' of `fast_names'
    if `k' == 3 global CTOOLS_crangestat_fault outputs
    capture crangestat (mean) fm1=y (sd) fs1=x1 `q', interval(month -1 1) fast
    local rc = _rc
    global CTOOLS_crangestat_fault
    local leftover = 0
    foreach v in fm1 fs1 {
        capture confirm variable `v'
        if !_rc {
            quietly count if !missing(`v')
            local leftover = `leftover' + r(N)
        }
    }
    if `rc' & `leftover' == 0 test_pass "[rollback] fast leaves no values after failure: `name'"
    else test_fail "[rollback] fast leaves no values after failure: `name'" "rc=`rc', nonmissing=`leftover'"
}

* A compensated mean must survive cancellation across every group strategy.
foreach size in 3 8 64 200 {
    foreach groups in 1 8 {
        clear
        set obs `=`size'*`groups''
        gen long g = floor((_n-1)/`size')
        gen double t = mod(_n-1,`size')+1
        gen double x = cond(t==1,1e16,cond(t==2,1,cond(t==3,-1e16,.)))
        * Vary original order without changing key order or group membership.
        gsort -t -g
        foreach nt in 1 4 {
            rangestat (mean) ref=x, interval(t . .) by(g)
            crangestat (mean) got=x, interval(t . .) by(g) threads(`nt')
            assert_var_equal got ref $DEFAULT_SIGFIGS "cancelled mean `size' `groups' threads `nt'"
            capture assert got == 1/3
            if !_rc test_pass "known cancelled mean `size' `groups' threads `nt'"
            else test_fail "known cancelled mean `size' `groups' threads `nt'" "expected 1/3"
            drop got ref
        }
        replace x = cond(t==1,1e16,1)
        crangestat (mean) got=x, interval(t . .) by(g) excludeself threads(4)
        capture assert got == 1 if t==1
        if !_rc test_pass "exclude dominant value `size' `groups'"
        else test_fail "exclude dominant value `size' `groups'" "expected 1"
    }
}

* Overflow must publish genuine Stata missing, preserving endpoint .a/.z.
foreach groups in 1 8 {
    clear
    set obs `=10*`groups''
    gen byte g = floor((_n-1)/10)
    gen double t = mod(_n-1,10)+1
    gen double large = t*1e100
    gen double huge = 8e307
    gen double tiny = t*1e-100
    gen double spread = t*1e155
    gen double endpoints = cond(t==1,.a,cond(t==10,.z,t))
    gsort -t -g
    foreach nt in 1 4 {
        crangestat (kurtosis) k=large (kurtosis) small=tiny ///
            (skewness) sk=spread (variance) v=spread (sd) sd=spread ///
            (sum) s=huge (mean) m=huge (first) f=endpoints (last) l=endpoints, interval(t . .) by(g) threads(`nt')
        capture assert missing(k) & k==. & missing(s) & s==. & m==8e307 & f==.a & l==.z ///
            & missing(small) & small==. & missing(sk) & sk==. & missing(v) & v==. & missing(sd) & sd==.
        if !_rc test_pass "canonical overflow and endpoints `groups' threads `nt'"
        else test_fail "canonical overflow and endpoints `groups' threads `nt'" "invalid numeric output"
        drop k small sk v sd s m f l
    }
}

* Percentiles and iqr follow _pctile on each window: unequal values with
* ties, n even and odd, n*p/100 integer and not, by() groups and excludeself.
clear
set seed 20261102
set obs 240
gen long g = mod(_n, 3)
gen double t = floor(_n / 3)
gen double x = round(rnormal() * 10, 0.5)
replace x = . if mod(_n, 11) == 0
foreach stat in p1 p5 p10 p25 median p75 p90 p95 p99 iqr {
    benchmark_range_pctile `stat' x, interval(t -10 9) by(g) testname("_pctile windows: `stat'")
    benchmark_range_pctile `stat' x, interval(t -4 4) by(g) excludeself testname("_pctile windows excludeself: `stat'")
}
* One 40-row window: n*p/100 is an integer for p5, p10, p25, median, p75, p90
* and p95, and not for p1 and p99.
clear
set obs 40
gen double t = 1
gen double x = (41 - _n)^2
foreach stat in p1 p5 p10 p25 median p75 p90 p95 p99 iqr {
    benchmark_range_pctile `stat' x, interval(t 0 0) testname("_pctile integer h: `stat'")
}
* collapse on the same values (40 rows) is the reference for the definition.
clear
set obs 40
gen double t = 1
gen double x = (41 - _n)^2
crangestat (p10) a=x (p25) b=x (p75) c=x (iqr) d=x, interval(t 0 0)
preserve
collapse (p10) a=x (p25) b=x (p75) c=x (iqr) d=x
foreach v in a b c d {
    local ref_`v' = `v'[1]
}
restore
foreach v in a b c d {
    gen double ref_`v' = `ref_`v''
    assert_var_equal `v' ref_`v' $DEFAULT_SIGFIGS "collapse percentile definition `v'"
}

* rangestat's obs and missing statistics, option abbreviations, the bare
* (mean) form, varlists per statistic, if/in and its error codes.
clear
set seed 4401
set obs 300
gen long g = mod(_n, 3)
gen double t = floor(runiform() * 50)
gen double x = rnormal()
replace x = . if runiform() < .3
replace t = . in 1/5
gen double y = rnormal()
foreach ex in "" excludeself {
    foreach stat in obs missing {
        rangestat (`stat') ref=x, interval(t -3 3) by(g) `ex'
        crangestat (`stat') got=x, interval(t -3 3) by(g) `ex'
        assert_var_equal got ref $DEFAULT_SIGFIGS "rangestat (`stat') `ex'"
        drop ref got
    }
}
rangestat x, i(t -1 1) excl
rename x_mean ref
crangestat x, i(t -1 1) excl
assert_var_equal x_mean ref $DEFAULT_SIGFIGS "bare form with i() and excl abbreviations"
drop x_mean ref
rangestat (sd) x y, interval(t -2 2)
rename (x_sd y_sd) (ref_x ref_y)
crangestat (sd) x y, interval(t -2 2)
assert_var_equal x_sd ref_x $DEFAULT_SIGFIGS "varlist in one statistic: x"
assert_var_equal y_sd ref_y $DEFAULT_SIGFIGS "varlist in one statistic: y"
drop x_sd y_sd ref_x ref_y
rangestat (mean) ref_m=x (count) ref_c=x if y < 0 in 10/250, interval(t -2 2) by(g)
crangestat (mean) got_m=x (count) got_c=x if y < 0 in 10/250, interval(t -2 2) by(g)
assert_var_equal got_m ref_m $DEFAULT_SIGFIGS "if/in mean against rangestat"
assert_var_equal got_c ref_c $DEFAULT_SIGFIGS "if/in count against rangestat"
drop ref_* got_*
gen double t_if = t if y < 0 in 10/250
benchmark_range_pctile p75 x, interval(t_if -2 2) by(g) testname("if/in reference window")
crangestat (p75) got=x if y < 0 in 10/250, interval(t -2 2) by(g)
crangestat (p75) ref=x, interval(t_if -2 2) by(g)
assert_var_equal got ref $DEFAULT_SIGFIGS "if/in p75 equals the restricted key"
drop got ref t_if
gen double tm = .
foreach call in "(mean) o=x (max) o=x, interval(t -1 1)" "(mean) q=x, interval(tm -1 1)" ///
    "(mean) q=x if 0, interval(t -1 1)" {
    capture rangestat `call'
    local rs_rc = _rc
    capture crangestat `call'
    if _rc == `rs_rc' & `rs_rc' != 0 test_pass "error code matches rangestat: `call' (r(`rs_rc'))"
    else test_fail "error code matches rangestat: `call'" "rangestat r(`rs_rc'), crangestat r(`=_rc')"
}

* rangestat syntax: abbreviated sources name results by their full name;
* interval() separated by commas; extra interval() arguments refused
capture which rangestat
if !_rc {
    sysuse auto, clear
    gen t = _n
    rangestat (mean) pri (sd) mp, interval(t -2 2)
    rename (price_mean mpg_sd) (ref_price_mean ref_mpg_sd)
    capture crangestat (mean) pri (sd) mp, interval(t -2 2)
    local rc = _rc
    capture confirm variable price_mean mpg_sd
    if `rc' == 0 & _rc == 0 {
        assert_var_equal price_mean ref_price_mean $DEFAULT_SIGFIGS "abbreviated source: mean"
        assert_var_equal mpg_sd ref_mpg_sd $DEFAULT_SIGFIGS "abbreviated source: sd"
        if `"`: variable label price_mean'"' == `"`: variable label ref_price_mean'"' test_pass "abbreviated source: label"
        else test_fail "abbreviated source: label" `"`: variable label price_mean'"'
        drop price_mean mpg_sd
    }
    else test_fail "abbreviated source" "rc=`rc'"
    capture crangestat (mean) m_pri=pri, interval(t -2 2)
    if _rc == 0 {
        assert_var_equal m_pri ref_price_mean $DEFAULT_SIGFIGS "abbreviated source with newvar="
        drop m_pri
    }
    else test_fail "abbreviated source with newvar=" "rc=`=_rc'"
    rangestat (sd) price, interval(t,-2,2)
    rename price_sd ref_price_sd
    capture crangestat (sd) price, interval(t,-2,2)
    if _rc == 0 {
        assert_var_equal price_sd ref_price_sd $DEFAULT_SIGFIGS "interval() with commas"
        drop price_sd
    }
    else test_fail "interval() with commas" "rc=`=_rc'"
    test_error_match, stata_cmd(rangestat (sd) price, interval(t -2 2 junk)) ///
        ctools_cmd(crangestat (sd) price, interval(t -2 2 junk)) testname("interval() extra argument")
}

* RSTAT-04/05/06: casewise for every statistic, describe, local(), nocheck,
* r(newvars) and r(rangestat_version), variable ranges with spaced dashes.
* _crs_cmp runs rangestat and then crangestat with the same arguments on the
* same data and compares every new variable (values and labels), the
* variables' order, r(newvars), r(rangestat_version) and local().
capture program drop _crs_cmp
program define _crs_cmp
    gettoken name 0 : 0, parse(":")
    gettoken colon 0 : 0, parse(":")
    local name = strtrim(`"`name'"')
    preserve
    quietly ds
    local before `r(varlist)'
    local loc_ref
    capture noisily rangestat `0'
    local rc_ref = _rc
    local nv_ref `"`r(newvars)'"'
    local ver_ref `"`r(rangestat_version)'"'
    local loc_ref `"`crs_loc'"'
    tempfile ref
    quietly save `ref'
    quietly ds
    local after_ref `r(varlist)'
    restore, preserve
    local crs_loc
    capture noisily crangestat `0'
    local rc_ct = _rc
    local bad
    if `rc_ref' != `rc_ct' local bad rc:`rc_ref'/`rc_ct'
    else if !`rc_ref' {
        if `"`r(newvars)'"' != `"`nv_ref'"' local bad `bad' r(newvars):[`r(newvars)']/[`nv_ref']
        if `"`r(rangestat_version)'"' != `"`ver_ref'"' local bad `bad' r(rangestat_version)
        if `"`crs_loc'"' != `"`loc_ref'"' local bad `bad' local()
        quietly ds
        if "`r(varlist)'" != "`after_ref'" local bad `bad' varlist
        local new : list after_ref - before
        foreach v of local new {
            local lab_ct_`v' : variable label `v'
            rename `v' _ct_`v'
        }
        quietly merge 1:1 _n using `ref', nogenerate keepusing(`new')
        foreach v of local new {
            local lab_ref : variable label `v'
            if `"`lab_ref'"' != `"`lab_ct_`v''"' local bad `bad' label:`v'
            capture assert _ct_`v' == `v' | reldif(_ct_`v', `v') < 1e-9
            if _rc local bad `bad' `v'
        }
    }
    restore
    if "`bad'" == "" test_pass "`name'"
    else test_fail "`name'" "`bad'"
end
capture which rangestat
if !_rc {
    clear
    set seed 4042
    quietly set obs 400
    gen id = _n
    gen g = mod(_n, 3)
    gen t = floor(_n / 2)
    gen double a = cond(runiform() < .25, ., rnormal())
    gen double b = cond(runiform() < .2, ., runiform() * 10)
    gen c = cond(runiform() < .1, ., rpoisson(3))
    _crs_cmp RSTAT-04 casewise every single statistic: ///
        (mean) a b (count) a b (obs) a b (missing) a b (first) a b (last) a b ///
        (sum) a b (min) a b (max) a b (sd) a b (variance) a b (median) a b ///
        (firstnm) a b (lastnm) a b, interval(t -3 3) casewise
    _crs_cmp RSTAT-04 casewise one variable per statistic: ///
        (obs) a (missing) b (first) c (last) a (count) b, interval(t -2 0) casewise
    _crs_cmp RSTAT-04 casewise by() excludeself: ///
        (mean) a b c (obs) a b c (first) a b, interval(t -4 4) by(g) excludeself casewise
    _crs_cmp RSTAT-04 casewise newvar= and if: ///
        (mean) ma=a mb=b (skewness) a b (kurtosis) a b if g != 1, interval(t . 0) casewise
    _crs_cmp RSTAT-04 casewise variable bounds: ///
        (sum) a c (obs) a c, interval(t id .) casewise
    _crs_cmp RSTAT-04 casewise with (corr): ///
        (corr) a b (mean) a b, interval(t -10 10) casewise
    _crs_cmp RSTAT-04 describe and local(): ///
        (mean) mc=a (sd) a - c, interval(id -2 0) describe local(crs_loc)
    _crs_cmp RSTAT-04 nocheck: (mean) a b (count) c, interval(t -1 1) nocheck
    _crs_cmp RSTAT-05 r() with flexible statistics: ///
        (cov) a b (mean) c (reg) a b c, interval(t -20 0) by(g)
    _crs_cmp RSTAT-06 range a - c: (mean) a - c, interval(id -1 1)
    _crs_cmp RSTAT-06 range a -c: (sd) a -c (max) mx = b, interval(id -1 1)
    _crs_cmp RSTAT-06 range in (corr) a - c refused: (corr) a - c, interval(id -10 10)
    _crs_cmp RSTAT-06 range in (reg): (reg) a b - c, interval(id -30 0)
}

* End of crangestat validation
do "validation/support/six_release_regressions.do" crangestat
noi print_summary "crangestat"
}

* Reached only after the complete component script.
global CTOOLS_COMPONENT_COMPLETE "crangestat"
    global CTOOLS_CASE_COMPLETE "crangestat"
    exit
}

if "`__case'" == "group_windows" {
* Regression coverage for cross-group scheduling, tied windows, and sparse-key
* sliding scans. Reference comparisons retain the suite's seven-digit policy.
capture do "validation/support/validate_setup.do"
if _rc do "validate_setup.do"
quietly {
    foreach size in 63 64 499 500 999 1000 9999 10000 {
        foreach exclude in 0 1 {
            clear
            set obs `=8*`size''
            gen long id = _n
            gen long g = floor((_n-1)/`size')
            gen str8 gs = "g" + string(g)
            replace gs = "" if g==7
            replace g = .a if g==7
            gen double key = mod(_n-1,`size')
            if mod(`size',2) == 0 replace key = floor(key/4)
            gen double x = 100 + mod(id,29)/4
            replace x = . if mod(id,17)==0
            replace x = .b if mod(id,37)==0
            replace key = . if mod(id,131)==0
            replace key = .a if mod(id,137)==0
            * Original order intentionally differs from the sorted group order.
            gen double shuffle = mod(id*7919,8*`size'+1)
            sort shuffle id
            drop shuffle
            local option
            if `exclude' local option excludeself
            foreach stat in count sum mean sd min max median skewness kurtosis {
                rangestat (`stat') ref=x, interval(key -2 2) by(g gs) `option'
                crangestat (`stat') got=x, interval(key -2 2) by(g gs) `option' threads(8)
                capture assert missing(got)==missing(ref)
                local rc = _rc
                capture assert got==ref | abs(got-ref)/max(abs(got),abs(ref)) < $DEFAULT_TOL if !missing(ref)
                if `rc' | _rc test_fail "group windows `size' `exclude' `stat'" "reference values differ"
                else test_pass "group windows `size' `exclude' `stat'"
                drop got ref
            }
        }
    }

    * Unbounded, reversed, empty, and offset windows with many equal keys.
    foreach bounds in ". ." ". 0" "0 ." "5 2" "100 101" "2 4" {
        foreach exclude in 0 1 {
            clear
            set obs 1600
            gen long id = _n
            gen long g = floor((_n-1)/200)
            gen double key = floor(mod(_n-1,200)/20)
            gen double x = mod(_n,31)
            replace x = . if g==2
            replace x = .a if mod(id,19)==0
            replace key = . if mod(id,23)==0
            local option
            if `exclude' local option excludeself
            foreach stat in count mean min max median {
                rangestat (`stat') ref=x, interval(key `bounds') by(g) `option'
                crangestat (`stat') got=x, interval(key `bounds') by(g) `option' threads(4)
                capture assert missing(got)==missing(ref)
                local rc = _rc
                capture assert got==ref | abs(got-ref)/max(abs(got),abs(ref)) < $DEFAULT_TOL if !missing(ref)
                if `rc' | _rc test_fail "tied bounds `bounds' `exclude' `stat'" "reference values differ"
                else test_pass "tied bounds `bounds' `exclude' `stat'"
                drop got ref
            }
        }
    }
    * Both sides of the run-count dispatch boundary in one large group.
    foreach mode in 1 2 3 4 {
        clear
        set obs 2048
        gen double key = _n
        if `mode'==2 replace key = floor(_n/2)
        if `mode'==3 replace key = floor((_n-1)/2)
        if `mode'==4 replace key = floor(_n/4)
        gen double x = 100 + mod(_n,41)/4
        foreach stat in mean sd min max median {
            rangestat (`stat') ref=x, interval(key -2 2)
            crangestat (`stat') got=x, interval(key -2 2) threads(8)
            capture assert got==ref | abs(got-ref)/max(abs(got),abs(ref)) < $DEFAULT_TOL
            if _rc test_fail "run dispatch `mode' `stat'" "reference values differ"
            else test_pass "run dispatch `mode' `stat'"
            drop got ref
        }
    }
    * The additional cross-group cases must not send wide min/max requests
    * through the path whose per-group sparse-table buffer has 16 entries.
    foreach width in 16 17 {
        clear
        set obs 8000
        gen long g = floor((_n-1)/1000)
        gen double key = mod(_n-1,1000)
        local stats
        forvalues j=1/`width' {
            gen double x`j' = 100 + mod(_n*`j',47)
            local stats `stats' (min) got`j'=x`j'
        }
        rangestat (min) x1-x`width', interval(key -50 50) by(g)
        crangestat `stats', interval(key -50 50) by(g) threads(8)
        forvalues j=1/`width' {
            capture assert got`j'==x`j'_min
            if _rc test_fail "wide group windows `width' `j'" "reference values differ"
            else test_pass "wide group windows `width' `j'"
        }
    }
}
print_summary "group_windows"

global CTOOLS_COMPONENT_COMPLETE "group_windows"
    global CTOOLS_CASE_COMPLETE "group_windows"
    exit
}

if "`__case'" == "crangestat_excludeby" {
* excludeby() and weights, ctools additions to rangestat. Every statistic is
* checked against a brute-force Mata reference over the same windows; the
* weighted formulas against collapse and summarize, detail on the kept rows of
* sampled windows; excludeby() of a unique variable against excludeself; unit
* weights against no weights; and the results for one thread against several.
capture do "validation/support/validate_setup.do"
if _rc do "validate_setup.do"

capture mata: mata drop _crx_pct()
capture mata: mata drop _crx_ref()
capture mata: mata drop _crx_store()
mata:
/* The columns of R as new double variables ref_1, ref_2, ... */
void _crx_store(real matrix R)
{
    string rowvector names
    names = "ref_" :+ strofreal(1..cols(R))
    (void) st_addvar("double", names)
    st_store(., names, R)
}

/* Percentile p of values x with weights w, sorted by value and equal values
   by weight: _pctile's rule as collapse applies it (with a negative weight
   and a total of zero or less, collapse's rescaled rule) */
real scalar _crx_pct(real colvector x, real colvector w, real scalar p)
{
    real colvector xs, ws
    real scalar W, P, G, cum, i, n, neg, a, b, j, k, t, total, m

    n = rows(x)
    if (n == 0) return(.)
    xs = x
    ws = w
    W = 0
    for (i = 1; i <= n; i++) W = W + ws[i]
    neg = any(ws :< 0)
    if (neg & !(W > 0)) {
        if (W == 0) return(.)
        a = 1
        while (a <= n) {
            b = a
            while (b < n) {
                if (xs[b + 1] != xs[a]) break
                b++
            }
            for (j = a; j < b - (j - a); j++) {
                k = b - (j - a)
                t = xs[j]; xs[j] = xs[k]; xs[k] = t
                t = ws[j]; ws[j] = ws[k]; ws[k] = t
            }
            a = b + 1
        }
        m = n
        total = 0
        for (i = 1; i <= n; i++) total = total + ws[i] * m / W
        G = total * p / 100
        cum = 0
        for (i = 1; i <= n; i++) {
            cum = cum + ws[i] * m / W
            if (cum >= G - 1e-6) break
        }
        if (i > n) i = n
        if (abs(cum - G) <= 1e-6 & i < n) return((xs[i] + xs[i + 1]) / 2)
        return(xs[i])
    }
    P = W * p / 100
    i = 1
    cum = ws[1]
    while (i < n & cum < P) {
        i++
        cum = cum + ws[i]
    }
    if (cum == P & !neg) {
        while (i < n) {
            if (cum + ws[i + 1] != P) break
            i++
            cum = cum + ws[i]
        }
    }
    if (cum == P & i < n) return((xs[i] + xs[i + 1]) / 2)
    return(xs[i])
}

/* The statistics codes of every row: windows of rows with a key in
   [L, H] (missing: unbounded) within group G, in key order (ties in row
   order); rows of the current row's class C left out (C missing: none),
   or the current row under exself; rows with a missing or zero weight
   join no window */
real matrix _crx_ref(real colvector K, real colvector L, real colvector H,
    real colvector G, real colvector C, real scalar exself, real colvector X,
    real colvector W, real scalar wtype, real rowvector codes)
{
    real scalar N, i, r, s, m, n, code, Wt, mean, ss, df, v, d2
    real colvector ord, idx, ex, wv, xv, valid, xs, ws, d, Ks, o, xu
    real matrix R, info
    real scalar g, a, b, e, lo, hi, ws0, we0, l, u, mid

    N = rows(K)
    R = J(N, cols(codes), .)
    ord = order((G, K, (1::N)), (1, 2, 3))
    Ks = K[ord]
    info = panelsetup(G[ord], 1)
    for (g = 1; g <= rows(info); g++) {
        a = info[g, 1]
        b = info[g, 2]
        /* rows with a key are a..e; missing keys sort last */
        e = b
        while (e >= a) {
            if (Ks[e] < .) break
            e--
        }
        for (r = a; r <= e; r++) {
            i = ord[r]
            lo = L[i]
            hi = H[i]
            /* the window: keys in [lo, hi] among a..e, by binary search */
            l = a
            u = e + 1
            if (lo < .) {
                while (l < u) {
                    mid = floor((l + u) / 2)
                    if (Ks[mid] < lo) l = mid + 1
                    else u = mid
                }
            }
            ws0 = l
            l = ws0
            u = e + 1
            if (hi < .) {
                while (l < u) {
                    mid = floor((l + u) / 2)
                    if (Ks[mid] <= hi) l = mid + 1
                    else u = mid
                }
            }
            else l = e + 1
            we0 = l - 1
            if (we0 < ws0) continue
            idx = ord[ws0..we0]
            m = rows(idx)
            if (C[i] < .) ex = C[idx] :== C[i]
            else if (exself) ex = idx :== i
            else ex = J(m, 1, 0)
            wv = (W[idx] :< .) :& (W[idx] :!= 0)
            xv = X[idx]
            valid = (!ex) :& wv :& (xv :< .)
            xs = select(xv, valid)
            ws = select(W[idx], valid)
            n = rows(xs)
            if (n == 0 | cols(xs) == 0) {
                n = 0
                xs = J(0, 1, .)
                ws = J(0, 1, .)
                xu = xs
            }
            else {
                xu = xs
                /* by value, equal values by weight, as collapse orders them;
                   first/last use xv, which keeps the window's order */
                o = order((xs, ws), (1, 2))
                xs = xs[o]
                ws = ws[o]
            }
            Wt = n ? quadsum(ws) : 0
            mean = n ? quadsum(ws :* xs) / Wt : .
            for (s = 1; s <= cols(codes); s++) {
                code = codes[s]
                v = .
                if (code == 0) v = n == 0 ? 0 : ((wtype <= 1) ? n : Wt)
                else if (code == 1) v = mean
                else if (code == 2) v = n == 0 ? 0 : (wtype == 1 ? quadsum(ws :* xs) * n / Wt : quadsum(ws :* xs))
                else if (code == 3) v = n ? min(xs) : .
                else if (code == 4) v = n ? max(xs) : .
                else if (code == 5 | code == 6) {
                    if (n) {
                        d = xs :- mean
                        ss = quadsum(ws :* d :* d)
                        if (wtype == 0) df = n - 1
                        else if (wtype == 1) {
                            df = n - 1
                            ss = ss * (n / Wt)
                        }
                        else df = Wt - 1
                        if (df > 0) v = ss / df
                        if (code == 5 & v < .) v = sqrt(v)
                    }
                }
                else if (code == 7) v = _crx_pct(xs, ws, 50)
                else if (code == 8) {
                    if (n) v = _crx_pct(xs, ws, 75) - _crx_pct(xs, ws, 25)
                }
                else if (code == 9) v = (ex[1] | !wv[1]) ? . : xv[1]
                else if (code == 10) v = (ex[m] | !wv[m]) ? . : xv[m]
                else if (code == 11) v = n ? xu[1] : .
                else if (code == 12) v = n ? xu[n] : .
                else if (code >= 13 & code <= 20) {
                    v = _crx_pct(xs, ws, (1, 5, 10, 25, 75, 90, 95, 99)[code - 12])
                }
                else if (code == 21 | code == 22) {
                    if (n >= 2) {
                        d = xs :- mean
                        d2 = quadsum(ws :* d :* d) / Wt
                        if (d2 > 0) {
                            if (code == 21) v = (quadsum(ws :* d :* d :* d) / Wt) / d2^1.5
                            else v = (quadsum(ws :* d :* d :* d :* d) / Wt) / d2^2
                        }
                    }
                }
                else if (code == 23) v = m
                else if (code == 24) v = m - n
                else if (code == 25) v = n
                R[i, s] = v
            }
        }
    }
    return(R)
}
end

* _crx_data n seed groups: keys with ties and missing values, values with
* missing codes, weights with zeros and missing values, classes with several
* rows each (and missing codes), as numbers and strings
capture program drop _crx_data
program define _crx_data
    args n seed groups
    clear
    set seed `seed'
    set obs `n'
    gen long id = _n
    gen long g = floor(runiform() * `groups')
    gen str3 gs = "g" + string(g)
    gen double t = floor(runiform() * 25)
    replace t = . if runiform() < .03
    gen double x = round(rnormal() * 10, .25)
    replace x = . if runiform() < .08
    replace x = .a if runiform() < .02
    gen double y = round(rnormal() * 3 + x / 4, .5)
    replace y = . if runiform() < .05
    gen double w = floor(runiform() * 5)
    replace w = . if runiform() < .03
    gen double wh = w / 2
    gen double wi = w - 1.5
    gen double one = 1
    gen long firm = floor(runiform() * max(2, `n' / 4))
    replace firm = . if runiform() < .05
    replace firm = .b if runiform() < .02
    gen str8 sfirm = cond(firm == ., "", cond(firm == .b, "b", "f" + string(firm)))
    gen double lo = t - floor(runiform() * 4)
    replace lo = . if runiform() < .05
    gen double hi = t + floor(runiform() * 4) - 1
    replace hi = . if runiform() < .05
end

* _crx_run "label" wtype exself classvar "crangestat options" "weight": runs
* crangestat with every statistic the weight allows and compares each with
* the reference. Data from _crx_data (variables bounds lo/hi when the
* interval names them; group g when by(g) is given).
capture program drop _crx_run
program define _crx_run
    args label wtype exself classvar opts wexp ifexp
    local codes 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24
    local spec
    local keep
    local names
    local j = 0
    foreach s of local codes {
        local ++j
        local name : word `j' of count mean sum min max sd variance median iqr first last firstnm lastnm p1 p5 p10 p25 p75 p90 p95 p99 skewness kurtosis obs missing
        if `wtype' == 4 & inlist(`s', 5, 6, 21, 22) continue
        if `wtype' == 3 & inlist(`s', 21, 22) continue
        local spec `spec' (`name') r_`name'=x
        local keep `keep' `s'
        local names `names' `name'
    }
    capture drop r_*
    capture drop ref_*
    capture noisily crangestat `spec' `ifexp' `wexp', `opts'
    if _rc {
        test_fail "`label'" "crangestat failed with r(`=_rc')"
        exit
    }
    * the reference over the same sample and windows
    tempvar K L H G C W
    quietly {
        gen double `K' = t
        if `"`ifexp'"' != "" replace `K' = . if !(`=substr(`"`ifexp'"', 4, .)')
        local interval = substr(`"`opts'"', strpos(`"`opts'"', "interval(") + 9, .)
        local interval = substr(`"`interval'"', 1, strpos(`"`interval'"', ")") - 1)
        tokenize `interval'
        foreach b in L H {
            local bound = cond("`b'" == "L", "`2'", "`3'")
            capture confirm numeric variable `bound'
            if !_rc gen double ``b'' = `bound'
            else if "`bound'" == "." gen double ``b'' = .
            else gen double ``b'' = `K' + `bound'
        }
        if strpos(`"`opts'"', "by(g)") egen long `G' = group(g), missing
        else gen byte `G' = 1
        if "`classvar'" != "" egen long `C' = group(`classvar'), missing
        else gen byte `C' = .
        if `"`wexp'"' != "" {
            local wv = substr(`"`wexp'"', strpos(`"`wexp'"', "=") + 1, .)
            local wv = subinstr(`"`wv'"', "]", "", .)
            gen double `W' = `wv'
        }
        else gen double `W' = 1
    }
    mata: _crx_store(_crx_ref(st_data(., "`K'"), st_data(., "`L'"), st_data(., "`H'"), ///
        st_data(., "`G'"), st_data(., "`C'"), `exself', st_data(., "x"), st_data(., "`W'"), ///
        `wtype', strtoreal(tokens("`keep'"))))
    local bad
    local j = 0
    foreach s of local keep {
        local ++j
        local name : word `j' of `names'
        capture assert (r_`name' == ref_`j') | (!missing(r_`name', ref_`j') & ///
            reldif(r_`name', ref_`j') < cond(inlist(`s', 21, 22), 1e-8, 1e-10))
        if _rc local bad `bad' `name'
    }
    drop ref_*
    if "`bad'" == "" test_pass "`label'"
    else test_fail "`label'" "differs from the reference: `bad'"
end

quietly {
    print_section "excludeby() and weights against the reference"
    local w0 ""
    local w1 "[aw=w]"
    local w2 "[fw=w]"
    local w3 "[iw=wi]"
    local w4 "[pw=wh]"
    foreach n in 300 1000 {
        _crx_data `n' `=1000 + `n'' 3
        foreach interval in "t 0 0" "t -3 2" "t . ." "t -2 ." "t lo hi" {
            foreach wt in 0 1 2 3 4 {
                * excludeby() of a number; of a string and of two variables
                _crx_run "n=`n' interval(`interval') by(g) excludeby(firm) wt`wt'" ///
                    `wt' 0 firm "interval(`interval') by(g) excludeby(firm)" "`w`wt''"
                if `wt' <= 1 & inlist("`interval'", "t -3 2", "t lo hi") {
                    _crx_run "n=`n' interval(`interval') excludeby(sfirm) wt`wt'" ///
                        `wt' 0 sfirm "interval(`interval') excludeby(sfirm)" "`w`wt''"
                    _crx_run "n=`n' interval(`interval') by(g) excludeby(gs firm) wt`wt'" ///
                        `wt' 0 "gs firm" "interval(`interval') by(g) excludeby(gs firm)" "`w`wt''"
                }
                * weights alone, and with excludeself
                if `wt' & inlist("`interval'", "t -3 2", "t . .", "t lo hi") {
                    _crx_run "n=`n' interval(`interval') by(g) wt`wt'" ///
                        `wt' 0 "" "interval(`interval') by(g)" "`w`wt''"
                    _crx_run "n=`n' interval(`interval') excludeself wt`wt'" ///
                        `wt' 1 "" "interval(`interval') excludeself" "`w`wt''"
                }
            }
        }
        * if, with excludeby() and weights
        _crx_run "n=`n' if, excludeby(firm) aw" 1 0 firm ///
            "interval(t -4 1) by(g) excludeby(firm)" "[aw=w]" "if mod(id, 5) != 0"
    }

    * Large by-groups: prefix sums, sparse tables and rows shared out in
    * chunks (one group of 12,000 rows); many small groups across threads
    clear
    _crx_data 12000 77 1
    replace t = floor(runiform() * 1500) if !missing(t)
    replace lo = t - floor(runiform() * 4) if !missing(lo)
    replace hi = t + floor(runiform() * 4) - 1 if !missing(hi)
    _crx_run "one large group excludeby(firm)" 0 0 firm "interval(t -1 1) excludeby(firm)" ""
    _crx_run "one large group excludeby(firm) bounds" 0 0 firm "interval(t lo hi) excludeby(firm)" ""
    _crx_run "one large group excludeby(firm) aw" 1 0 firm "interval(t -1 0) excludeby(firm)" "[aw=w]"
    _crx_run "one large group fw" 2 0 "" "interval(t 0 1)" "[fw=w]"
    _crx_data 6000 78 400
    _crx_run "many groups excludeby(firm)" 0 0 firm "interval(t -6 6) by(g) excludeby(firm)" ""
    _crx_run "many groups excludeby(firm) iw" 3 0 firm "interval(t . .) by(g) excludeby(firm)" "[iw=wi]"
}

quietly {
    print_section "excludeby() of a unique variable is excludeself"
    local base (count) a1=x (mean) a2=x (sum) a3=x (min) a4=x (max) a5=x
    local base `base' (median) a8=x (iqr) a9=x (first) a10=x (last) a11=x
    local base `base' (firstnm) a12=x (lastnm) a13=x (p10) a14=x (p90) a15=x
    local base `base' (obs) a18=x (missing) a19=x
    local spread (sd) a6=x (variance) a7=x
    local shape (skewness) a16=x (kurtosis) a17=x
    local all `base' `spread' `shape'
    foreach n in 200 5000 {
        foreach interval in "t -2 2" "t . ." "t lo hi" {
            _crx_data `n' `=50 + `n'' 4
            crangestat `all', interval(`interval') by(g) excludeself
            rename a* s*
            crangestat `all', interval(`interval') by(g) excludeby(id)
            local bad
            forvalues j = 1/19 {
                capture assert (a`j' == s`j') | reldif(a`j', s`j') < 1e-13
                if _rc local bad `bad' `j'
            }
            if "`bad'" == "" test_pass "excludeby(id) is excludeself, n=`n' interval(`interval')"
            else test_fail "excludeby(id) is excludeself, n=`n' interval(`interval')" "statistics `bad'"
        }
    }

    print_section "Unit weights are no weights"
    _crx_data 3000 91 3
    crangestat `all', interval(t -3 3) by(g) excludeby(firm)
    rename a* u*
    foreach wt in aw fw iw pw {
        local stats `all'
        if "`wt'" == "pw" local stats `base'
        if "`wt'" == "iw" local stats `base' `spread'
        capture drop a*
        crangestat `stats' [`wt'=one], interval(t -3 3) by(g) excludeby(firm)
        local bad
        forvalues j = 1/19 {
            capture confirm variable a`j'
            if _rc continue
            capture assert (a`j' == u`j') | reldif(a`j', u`j') < 1e-12
            if _rc local bad `bad' `j'
        }
        if "`bad'" == "" test_pass "[`wt'=1] is unweighted"
        else test_fail "[`wt'=1] is unweighted" "statistics `bad'"
    }

    print_section "Threads"
    foreach wexp in "" "[aw=w]" {
        _crx_data 40000 5 2
        crangestat `all' `wexp', interval(t -2 2) by(g) excludeby(firm) threads(1)
        rename a* s*
        crangestat `all' `wexp', interval(t -2 2) by(g) excludeby(firm) threads(4)
        local bad
        forvalues j = 1/19 {
            capture assert a`j' == s`j'
            if _rc local bad `bad' `j'
        }
        if "`bad'" == "" test_pass "one thread and four agree `wexp'"
        else test_fail "one thread and four agree `wexp'" "statistics `bad'"
    }
}

quietly {
    print_section "Weighted formulas against collapse and summarize"
    _crx_data 400 2024 2
    local sampled 0
    foreach wt in aw fw iw pw {
        local wv = cond("`wt'" == "iw", "wi", cond("`wt'" == "pw", "wh", "w"))
        local stats (count) c=x (sum) s=x (mean) m=x (min) mn=x (max) mx=x (median) md=x ///
            (p25) q1=x (p75) q3=x (p10) d1=x (p90) d9=x
        if "`wt'" != "pw" local stats `stats' (sd) sd=x
        capture drop c s m mn mx md q1 q3 d1 d9 sd
        crangestat `stats' [`wt'=`wv'], interval(t -3 3) by(g) excludeby(firm)
        local bad
        forvalues k = 1/25 {
            local i = 1 + mod(`k' * 37, _N)
            if missing(t[`i']) continue
            local ti = t[`i']
            local gi = g[`i']
            local fi = firm[`i']
            preserve
            keep if g == `gi' & t >= `ti' - 3 & t <= `ti' + 3 & !missing(t) & ///
                firm != `fi' & !missing(x) & !missing(`wv') & `wv' != 0
            if _N == 0 {
                restore
                continue
            }
            local ++sampled
            local cstats (count) c=x (sum) s=x (mean) m=x (min) mn=x (max) mx=x ///
                (median) md=x (p25) q1=x (p75) q3=x (p10) d1=x (p90) d9=x
            if "`wt'" != "pw" local cstats `cstats' (sd) sd=x
            collapse `cstats' [`wt'=`wv']
            foreach v in c s m mn mx md q1 q3 d1 d9 sd {
                if "`wt'" == "pw" & "`v'" == "sd" continue
                local want_`v' = `v'[1]
            }
            restore
            foreach v in c s m mn mx md q1 q3 d1 d9 sd {
                if "`wt'" == "pw" & "`v'" == "sd" continue
                local got = `v'[`i']
                if !((`got' == `want_`v'') | (!missing(`got', `want_`v'') & ///
                    reldif(`got', `want_`v'') < 1e-10)) local bad `bad' `v'@`i'
            }
        }
        if "`bad'" == "" test_pass "[`wt'] windows match collapse of their kept rows"
        else test_fail "[`wt'] windows match collapse of their kept rows" "`bad'"
    }
    foreach wt in aw fw {
        capture drop sk ku
        crangestat (skewness) sk=x (kurtosis) ku=x [`wt'=w], interval(t -3 3) by(g) excludeby(firm)
        local bad
        forvalues k = 1/20 {
            local i = 1 + mod(`k' * 53, _N)
            if missing(t[`i']) continue
            summarize x [`wt'=w] if g == g[`i'] & t >= t[`i'] - 3 & t <= t[`i'] + 3 & ///
                !missing(t) & firm != firm[`i'] & w != 0, detail
            if r(N) < 2 continue
            if !(reldif(sk[`i'], r(skewness)) < 1e-8 | (missing(sk[`i']) & missing(r(skewness)))) ///
                local bad `bad' sk@`i'
            if !(reldif(ku[`i'], r(kurtosis)) < 1e-8 | (missing(ku[`i']) & missing(r(kurtosis)))) ///
                local bad `bad' ku@`i'
        }
        if "`bad'" == "" test_pass "[`wt'] skewness and kurtosis match summarize, detail"
        else test_fail "[`wt'] skewness and kurtosis match summarize, detail" "`bad'"
    }
    if `sampled' >= 60 test_pass "collapse comparisons sampled `sampled' windows"
    else test_fail "collapse comparisons sampled `sampled' windows" "too few nonempty windows"
}

quietly {
    print_section "Peer statistics as in the motivating example"
    * firm-level panel: market-year cells, several establishments per firm
    clear
    set seed 4
    set obs 3000
    gen long market = floor(runiform() * 6)
    gen int year = 2000 + floor(runiform() * 4)
    gen long firm_id = floor(runiform() * 150)
    gen double wage = round(20 + rnormal() * 5, .01)
    gen double employment = 1 + floor(runiform() * 50)
    crangestat (mean) peer_wage=wage (sum) peer_employment=employment, ///
        interval(year 0 0) by(market) excludeby(firm_id)
    bysort market year: egen double S_g = total(wage)
    by market year: egen double N_g = count(wage)
    by market year: egen double E_g = total(employment)
    bysort market year firm_id: egen double S_f = total(wage)
    by market year firm_id: egen double N_f = count(wage)
    by market year firm_id: egen double E_f = total(employment)
    gen double want_wage = (S_g - S_f) / (N_g - N_f)
    gen double want_emp = E_g - E_f
    capture assert reldif(peer_wage, want_wage) < 1e-12 | (missing(peer_wage) & N_g == N_f)
    if _rc test_fail "leave-firm-out mean" "differs from the totals"
    else test_pass "leave-firm-out mean"
    capture assert peer_employment == want_emp
    if _rc test_fail "leave-firm-out sum" "differs from the totals"
    else test_pass "leave-firm-out sum"
    * weighted: employment-weighted mean wage of the other firms
    crangestat (mean) wpeer=wage [aw=employment], interval(year 0 0) by(market) excludeby(firm_id)
    gen double ew = employment * wage
    bysort market year: egen double EW_g = total(ew)
    bysort market year firm_id: egen double EW_f = total(ew)
    gen double want_w = (EW_g - EW_f) / (E_g - E_f)
    capture assert reldif(wpeer, want_w) < 1e-12 | (missing(wpeer) & N_g == N_f)
    if _rc test_fail "leave-firm-out weighted mean" "differs from the totals"
    else test_pass "leave-firm-out weighted mean"
}

quietly {
    print_section "Missing classes, strL classes, casewise, flexible statistics"
    * rows with a missing class share it; .b is a class of its own
    clear
    input double(t x) long firm
    1 1 .
    1 2 .
    1 4 .b
    1 8 3
    1 16 3
    end
    crangestat (sum) s=x, interval(t 0 0) excludeby(firm)
    capture assert s == cond(_n <= 2, 28, cond(_n == 3, 27, 7))
    if _rc test_fail "missing classes" "sums `=s[1]' `=s[2]' `=s[3]' `=s[4]' `=s[5]'"
    else test_pass "missing classes"

    * strL classes, also beyond what the plugin reads
    _crx_data 600 12 2
    gen strL lfirm = sfirm
    replace lfirm = lfirm + 3000 * "z" if mod(firm, 3) == 0
    gen str2045 dummy = ""
    drop dummy
    crangestat (mean) a=x (median) b=x, interval(t -2 2) by(g) excludeby(lfirm)
    egen long lclass = group(lfirm), missing
    crangestat (mean) a2=x (median) b2=x, interval(t -2 2) by(g) excludeby(lclass)
    capture assert a == a2 & b == b2
    if _rc test_fail "strL excludeby()" "differs from its class numbers"
    else test_pass "strL excludeby()"

    * casewise with weights: complete rows of x and y, the weight's zeros out
    _crx_data 800 31 2
    crangestat (mean) cm_x=x cm_y=y (obs) co=x y (missing) cmi=x y [aw=w], interval(t -2 2) ///
        by(g) excludeby(firm) casewise
    gen double xc = x if !missing(x, y)
    gen double yc = y if !missing(x, y)
    crangestat (mean) rx=xc ry=yc (count) rn=xc [aw=w], interval(t -2 2) by(g) excludeby(firm)
    gen double xr = xc if !missing(w) & w != 0
    crangestat (count) rawn=xr, interval(t -2 2) by(g) excludeby(firm)
    capture assert (cm_x == rx | reldif(cm_x, rx) < 1e-13) & (cm_y == ry | reldif(cm_y, ry) < 1e-13)
    local ok1 = !_rc
    capture assert co == cond(rawn > 0, rawn, .) | (missing(co) & missing(rawn))
    local ok2 = !_rc
    capture assert cmi == cond(rawn > 0, 0, .) | (missing(cmi) & missing(rawn))
    local ok3 = !_rc
    if `ok1' & `ok2' & `ok3' test_pass "casewise with weights and excludeby()"
    else test_fail "casewise with weights and excludeby()" "mean `ok1' obs `ok2' missing `ok3'"

    * flexible statistics leave the class out too
    _crx_data 300 8 1
    crangestat (corr) x y, interval(t -3 3) excludeby(firm)
    local bad 0
    forvalues i = 1(7)300 {
        if missing(t[`i']) continue
        quietly count if t >= t[`i'] - 3 & t <= t[`i'] + 3 & !missing(t) & firm != firm[`i'] & ///
            !missing(x, y)
        if r(N) < 2 continue
        correlate x y if t >= t[`i'] - 3 & t <= t[`i'] + 3 & !missing(t) & firm != firm[`i']
        if !(reldif(corr_x[`i'], r(rho)) < 1e-10 | (missing(corr_x[`i']) & missing(r(rho)))) local ++bad
        if corr_nobs[`i'] != r(N) local ++bad
    }
    if `bad' == 0 test_pass "(corr) with excludeby()"
    else test_fail "(corr) with excludeby()" "`bad' rows differ"
}

quietly {
    print_section "Errors"
    _crx_data 100 3 1
    gen double wfrac = w + .5
    gen double wneg = w - 1
    local i = 0
    foreach c in "(mean) a=x [fw=wfrac], interval(t -1 1)|401" ///
        "(mean) a=x [aw=wneg], interval(t -1 1)|402" ///
        "(mean) a=x [pw=wneg], interval(t -1 1)|402" ///
        "(sd) a=x [pw=w], interval(t -1 1)|135" ///
        "(variance) a=x [pw=w], interval(t -1 1)|135" ///
        "(skewness) a=x [iw=w], interval(t -1 1)|135" ///
        "(kurtosis) a=x [pw=w], interval(t -1 1)|135" ///
        "(corr) x y [aw=w], interval(t -1 1)|101" ///
        "(mean) a=x, interval(t -1 1) excludeby(nosuchvar)|111" {
        local ++i
        gettoken cmd want : c, parse("|")
        local want = substr("`want'", 2, .)
        capture crangestat `cmd'
        local rc = _rc
        capture confirm new variable a
        local clean = !_rc
        if `rc' == `want' & `clean' test_pass "error r(`want'): `cmd'"
        else test_fail "error r(`want'): `cmd'" "got r(`rc'), new variables left: `=!`clean''"
    }
    * iweights may be negative, and fweights of zero are fine
    capture crangestat (mean) a=x [iw=wneg], interval(t -1 1)
    if _rc test_fail "negative iweights" "r(`=_rc')"
    else test_pass "negative iweights"
}
print_summary "crangestat_excludeby"

global CTOOLS_COMPONENT_COMPLETE "crangestat_excludeby"
    global CTOOLS_CASE_COMPLETE "crangestat_excludeby"
    exit
}

if "`__case'" == "crangestat_paths" {
* The same results whichever way crangestat goes: rows already in (by, key)
* order skip the sort; many by-groups of ten thousand rows or more share the
* threads group by group (one group alone takes a team of its own); min and
* max scan narrow windows and use a sparse table in wide ones.
capture do "validation/support/validate_setup.do"
if _rc do "validate_setup.do"
quietly {
    local all (count) a1=x (mean) a2=x (sum) a3=x (sd) a4=x (min) a5=x (max) a6=x
    local all `all' (median) a7=x (first) a8=x (last) a9=x (firstnm) a10=x (lastnm) a11=x
    local all `all' (obs) a12=x (missing) a13=x
    clear
    set seed 20261127
    set obs 300000
    gen long id = _n
    gen long g = floor(runiform() * 60)
    gen str4 gs = "s" + string(mod(g * 7, 60))
    gen double t = floor(runiform() * 4000)
    replace t = . if runiform() < .01
    gen double x = rnormal()
    replace x = . if runiform() < .05
    replace x = .a if runiform() < .01
    gen long firm = floor(runiform() * 20000)
    foreach cfg in "interval(t -3 3) by(g)" "interval(t -300 300) by(g) excludeself" ///
        "interval(t . .) by(g)" "interval(t -50 50) by(gs) excludeby(firm)" "interval(t -2 2)" {
        * shuffled rows go through the sort; the same rows in key order do not
        crangestat `all', `cfg'
        rename a* u*
        local by = cond(strpos("`cfg'", "by(gs)"), "gs", cond(strpos("`cfg'", "by(g)"), "g", ""))
        sort `by' t id
        crangestat `all', `cfg'
        sort id
        local bad
        forvalues j = 1/13 {
            capture assert a`j' == u`j'
            if _rc local bad `bad' `j'
        }
        if "`bad'" == "" test_pass "crangestat_paths sorted rows: `cfg'"
        else test_fail "crangestat_paths sorted rows: `cfg'" "statistics `bad' differ"
        drop a* u*
    }

    * 80 by-groups of about 12,500 rows together, then one at a time
    clear
    set obs 1000000
    gen long id = _n
    gen long g = floor(runiform() * 80)
    gen double t = floor(runiform() * 50000)
    gen double x = rnormal()
    replace x = . if runiform() < .05
    foreach cfg in "interval(t -10 10)" "interval(t -2000 2000) excludeself" {
        crangestat `all', `cfg' by(g)
        rename a* u*
        forvalues j = 1/13 {
            gen double o`j' = .
        }
        forvalues k = 0/79 {
            crangestat `all' if g == `k', `cfg'
            forvalues j = 1/13 {
                replace o`j' = a`j' if g == `k'
            }
            drop a*
        }
        local bad
        forvalues j = 1/13 {
            capture assert o`j' == u`j'
            if _rc local bad `bad' `j'
        }
        if "`bad'" == "" test_pass "crangestat_paths groups together and alone: `cfg'"
        else test_fail "crangestat_paths groups together and alone: `cfg'" "statistics `bad' differ"
        drop o* u*
    }
}
print_summary "crangestat_paths"

global CTOOLS_COMPONENT_COMPLETE "crangestat_paths"
    global CTOOLS_CASE_COMPLETE "crangestat_paths"
    exit
}

di as error "Unknown crangestat case: `__case'"
exit 198
