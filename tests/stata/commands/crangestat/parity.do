* crangestat: known values on small windows, and comparisons with rangestat
* (statistics, intervals, excludeself, by(), missing values, large data,
* real data, rollback, rangestat's syntax).
do "tests/stata/lib/validate_setup.do"

* _crg_data n gen1 [gen2 ...]: a new dataset of n observations, then
* generate each argument in turn (e.g. t=_n "x = _n * 10")
capture program drop _crg_data
program define _crg_data
    gettoken n 0 : 0
    clear
    set obs `n'
    foreach g of local 0 {
        gen `g'
    }
end

* _crg_is "name" condition: passes when the condition holds
capture program drop _crg_is
program define _crg_is
    gettoken name 0 : 0
    if `0' test_pass "`name'"
    else test_fail "`name'" `"`0' does not hold"'
end

* _crg_sf "name" got expected: passes when got agrees with expected to
* $DEFAULT_SIGFIGS significant figures
capture program drop _crg_sf
program define _crg_sf
    args name got want
    sigfigs `got' `want'
    local sf : display %5.1f r(sigfigs)
    if r(sigfigs) >= $DEFAULT_SIGFIGS test_pass "`name'"
    else test_fail "`name'" "sigfigs=`sf'"
end

* _crg_rows "name" "condition" "crangestat-only options" : arguments
* Runs crangestat and rangestat with the same arguments, each from the same
* saved input, and requires the same new variables with the same values on
* every row (missing codes exact, others to 7 significant figures). It does
* so on the data in memory, where the hand-computed condition must also hold,
* and again after the interval key is given ties and gaps (key ->
* floor(key/2)*3) and every 7th value of each source variable is set missing.
capture program drop _crg_rows
program define _crg_rows
    gettoken name 0 : 0
    gettoken cond 0 : 0
    gettoken extra 0 : 0
    gettoken colon 0 : 0, parse(":")
    if `"`colon'"' != ":" {
        di as error "_crg_rows: name condition options : arguments"
        exit 198
    }
    local args `0'
    gettoken spec opts : args, parse(",")
    local spec = ustrregexra(`"`spec'"', "\([^)]*\)", " ")
    local sources
    foreach tok of local spec {
        local p = strpos("`tok'", "=")
        if `p' local tok = substr("`tok'", `p' + 1, .)
        local sources `sources' `tok'
    }
    if !ustrregexm(`"`opts'"', "interval\(\s*([A-Za-z_][A-Za-z0-9_]*)") {
        di as error "_crg_rows: no interval key in `opts'"
        exit 198
    }
    local key = ustrregexs(1)
    local why
    preserve
    forvalues pass = 1/2 {
        if `pass' == 2 {
            restore, preserve
            quietly replace `key' = floor(`key' / 2) * 3
            foreach s of local sources {
                quietly replace `s' = . if mod(_n, 7) == 0
            }
        }
        quietly ds
        local inputvars `r(varlist)'
        tempfile input cres
        quietly save `input'
        capture noisily crangestat `args' `extra'
        local rc = _rc
        if `rc' {
            local why "crangestat r(`rc') (pass `pass')"
            continue, break
        }
        if `pass' == 1 {
            capture assert `cond'
            if _rc {
                local why "`cond' does not hold"
                continue, break
            }
        }
        quietly ds
        local outs `r(varlist)'
        local outs : list outs - inputvars
        capture cf `inputvars' using `input'
        if _rc {
            local why "crangestat changed or reordered the input rows (pass `pass')"
            continue, break
        }
        local i 0
        foreach o of local outs {
            local ++i
            rename `o' __crg`i'
        }
        quietly keep __crg*
        quietly save `cres'
        quietly use `input', clear
        capture noisily rangestat `args'
        local rc = _rc
        if `rc' {
            local why "rangestat r(`rc') (pass `pass')"
            continue, break
        }
        quietly ds
        local routs `r(varlist)'
        local routs : list routs - inputvars
        if "`routs'" != "`outs'" {
            local why "new variables `outs', rangestat's `routs' (pass `pass')"
            continue, break
        }
        quietly merge 1:1 _n using `cres', nogenerate
        local i 0
        foreach o of local outs {
            local ++i
            quietly count if ((missing(__crg`i') | missing(`o')) & __crg`i' != `o') | ///
                (!missing(__crg`i', `o') & abs(__crg`i' - `o') > 1e-7 * max(abs(__crg`i'), abs(`o')))
            if r(N) local why `why' `o': `r(N)' rows differ from rangestat (pass `pass')
        }
        if "`why'" != "" continue, break
    }
    restore
    if `"`why'"' == "" test_pass "`name'"
    else test_fail "`name'" `"`why'"'
end

quietly {

* Plugin functionality check
set seed 260413
clear
set obs 100
gen obs = _n
gen x = runiform()
_crg_rows "crangestat plugin loads and runs" "1" "" : (mean) x, interval(obs -5 5)

* Basic statistics
_crg_data 100 obs=_n x=1
* Each obs should count 5 (self + 2 before + 2 after), except edges
_crg_rows "count statistic" "n[50] == 5" "" : (count) n=x, interval(obs -2 2)

_crg_data 100 obs=_n x=obs
* Mean of 48,49,50,51,52 = 50
_crg_rows "mean statistic" "abs(x_mean[50] - (50)) <= 1e-7 * abs(50)" "" : (mean) x_mean=x, interval(obs -2 2)

_crg_data 100 obs=_n x=1
_crg_rows "sum statistic" "x_sum[50] == 5" "" : (sum) x_sum=x, interval(obs -2 2)

_crg_data 100 obs=_n x=obs
_crg_rows "min statistic" "x_min[50] == 48" "" : (min) x_min=x, interval(obs -2 2)

_crg_data 100 obs=_n x=obs
_crg_rows "max statistic" "x_max[50] == 52" "" : (max) x_max=x, interval(obs -2 2)

_crg_data 100 obs=_n x=obs
* SD of 48,49,50,51,52 with N-1 denominator = sqrt(10/4) = sqrt(2.5)
local expected_sd = sqrt(2.5)
_crg_rows "sd statistic" "abs(x_sd[50] - (`expected_sd')) <= 1e-7 * abs(`expected_sd')" "" : (sd) x_sd=x, interval(obs -2 2)

_crg_data 100 obs=_n x=obs
_crg_rows "variance statistic" "abs(x_var[50] - (2.5)) <= 1e-7 * abs(2.5)" "" : (variance) x_var=x, interval(obs -2 2)

_crg_data 100 obs=_n x=obs
_crg_rows "median statistic" "x_med[50] == 50" "" : (median) x_med=x, interval(obs -2 2)

_crg_data 100 obs=_n x=obs
assert_same_range_pctile iqr x, interval(obs -4 4) testname("iqr statistic")

* first and last are the values at the lowest and highest key in range
_crg_data 100 obs=_n "x = obs * 10"
_crg_rows "first statistic" "x_first[50] == 480" "" : (first) x_first=x, interval(obs -2 2)

_crg_data 100 obs=_n "x = obs * 10"
_crg_rows "last statistic" "x_last[50] == 520" "" : (last) x_last=x, interval(obs -2 2)

_crg_data 100 obs=_n x=obs
assert_same_range_pctile p25 x, interval(obs -4 4) testname("p25 statistic")

_crg_data 100 obs=_n x=obs
assert_same_range_pctile p75 x, interval(obs -4 4) testname("p75 statistic")

_crg_data 100 obs=_n x=obs
_crg_rows "multiple statistics" "abs(x_mean[50] - 50) <= 1e-7 * 50 & x_sum[50] == 250 & x_n[50] == 5" "" : ///
    (mean) x_mean=x (sum) x_sum=x (count) x_n=x, interval(obs -2 2)

_crg_data 100 obs=_n x=runiform()
_crg_rows "verbose option" "1" "verbose" : (mean) x, interval(obs -5 5)

_crg_data 100 obs=_n x=runiform()
_crg_rows "threads(2) option" "1" "threads(2)" : (mean) x, interval(obs -5 5)

_crg_data 100 obs=_n x=obs
assert_same_rangestat skewness x, interval(obs -4 4) testname("skewness statistic")

_crg_data 100 obs=_n x=obs
assert_same_rangestat kurtosis x, interval(obs -4 4) testname("kurtosis statistic")

_crg_data 100 obs=_n x=obs
assert_same_range_pctile p1 x, interval(obs -10 10) testname("p1 statistic")

_crg_data 100 obs=_n x=obs
assert_same_range_pctile p99 x, interval(obs -10 10) testname("p99 statistic")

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

* Interval options
_crg_data 100 t=_n x=t
_crg_rows "symmetric interval" "n[50] == 11" "" : (count) n=x, interval(t -5 5)

_crg_data 100 t=_n x=t
_crg_rows "backward-looking interval" "n[50] == 6" "" : (count) n=x, interval(t -5 0)

_crg_data 100 t=_n x=t
_crg_rows "forward-looking interval" "n[50] == 6" "" : (count) n=x, interval(t 0 5)

_crg_data 100 t=_n x=t
_crg_rows "single point interval" "n[50] == 1" "" : (count) n=x, interval(t 0 0)

_crg_data 100 t=_n x=1
_crg_rows "cumulative sum (low=.)" "cumsum[50] == 50" "" : (sum) cumsum=x, interval(t . 0)

_crg_data 100 t=_n x=1
_crg_rows "future sum (high=.)" "futuresum[50] == 51" "" : (sum) futuresum=x, interval(t 0 .)

_crg_data 100 t=_n x=1
_crg_rows "total sum (both bounds infinite)" "totalsum[50] == 100" "" : (sum) totalsum=x, interval(t . .)

_crg_data 100 "t = _n / 10" x=1
* t[50] = 5.0, window = [4.75, 5.25]
* t values in range: 4.8(48), 4.9(49), 5.0(50), 5.1(51), 5.2(52) = 5 obs
_crg_rows "non-integer interval" "n[50] == 5" "" : (count) n=x, interval(t -0.25 0.25)

_crg_data 100 t=_n x=t
_crg_rows "asymmetric interval" "n[50] == 11" "" : (count) n=x, interval(t -3 7)

_crg_data 100 t=_n x=1
_crg_rows "wide interval covering all" "x_sum[50] == 100" "" : (sum) x_sum=x, interval(t -50 50)

* excludeself
_crg_data 100 t=_n x=1
_crg_rows "count with excludeself" "n[50] == 4" "" : (count) n=x, interval(t -2 2) excludeself

_crg_data 100 t=_n x=t
* Sum of 48,49,51,52 = 200
_crg_rows "sum with excludeself" "s[50] == 200" "" : (sum) s=x, interval(t -2 2) excludeself

_crg_data 100 t=_n x=t
* Mean of 48,49,51,52 = 50
_crg_rows "mean with excludeself" "m[50] == 50" "" : (mean) m=x, interval(t -2 2) excludeself

_crg_data 100 t=_n x=t
_crg_rows "min with excludeself" "minval[50] == 48" "" : (min) minval=x, interval(t -2 2) excludeself

_crg_data 100 t=_n x=t
_crg_rows "max with excludeself" "maxval[50] == 52" "" : (max) maxval=x, interval(t -2 2) excludeself

_crg_data 100 t=_n x=t
* Window is [t, t] and self is excluded, so count should be 0
_crg_rows "single point with excludeself" "n[50] == 0" "" : (count) n=x, interval(t 0 0) excludeself

_crg_data 100 t=_n x=t
* Excluding self from window [48,52]: values are 48,49,51,52
* Mean = 200/4 = 50, Var = ((4+1+1+4)/3) = 10/3, SD = sqrt(10/3)
local expected_sd = sqrt(10/3)
_crg_rows "sd with excludeself" "abs(sdval[50] - (`expected_sd')) <= 1e-7 * abs(`expected_sd')" "" : (sd) sdval=x, interval(t -2 2) excludeself

_crg_data 100 t=_n x=t
* Median of 48,49,51,52 = 50
_crg_rows "median with excludeself" "medval[50] == 50" "" : (median) medval=x, interval(t -2 2) excludeself

_crg_data 10 t=_n x=10
* All values are 10, so leave-one-out mean should be 10
_crg_rows "leave-one-out mean" "abs(loo_mean[5] - (10)) <= 1e-7 * abs(10)" "" : (mean) loo_mean=x, interval(t . .) excludeself

_crg_data 100 t=_n x=t
_crg_rows "multiple stats with excludeself" "n[50] == 4 & s[50] == 200 & m[50] == 50" "" : (mean) m=x (sum) s=x (count) n=x, interval(t -2 2) excludeself

* by()
_crg_data 200 "group = mod(_n - 1, 2)" "t = ceil(_n / 2)" x=1
sort group t
* For group 0, obs 50 has t=50, so cumulative sum should be 50
* Check obs 50 (not obs 99 which has t=99)
_crg_rows "basic by-group" "s[50] == 50" "" : (sum) s=x, interval(t . 0) by(group)

_crg_data 200 "group = mod(_n - 1, 2)" "t = ceil(_n / 2)" x=1
sort group t
* Each group has 100 obs, middle obs should count 5
_crg_rows "count by group" "n[49] == 5" "" : (count) n=x, interval(t -2 2) by(group)

_crg_data 400 "g1 = mod(_n - 1, 2)" "g2 = mod(floor((_n - 1) / 2), 2)" "t = ceil(_n / 4)" x=1
sort g1 g2 t
assert_same_rangestat sum x, interval(t . 0) by(g1 g2) testname("multiple by-variables")

_crg_data 200 "group = mod(_n - 1, 2)" "t = ceil(_n / 2)" x=1
sort group t
_crg_rows "by-group with excludeself" "n[49] == 4" "" : (count) n=x, interval(t -2 2) by(group) excludeself

_crg_data 200 "group = mod(_n - 1, 2)" "t = ceil(_n / 2)" "x = group * 100 + t"
sort group t
* Group 0 (rows 1-100): mean of 1..100 = 50.5
* Group 1 (rows 101-200): mean of 101..200 = 150.5
_crg_rows "groups don't overlap" "abs(m - cond(group, 150.5, 50.5)) <= 1e-7 * cond(group, 150.5, 50.5)" "" : ///
    (mean) m=x, interval(t . .) by(group)

_crg_data 100 group=_n t=1 x=group
* Each group has one obs, so mean should equal x
_crg_rows "single obs per group" "m == x" "" : (mean) m=x, interval(t 0 0) by(group)

_crg_data 200 "group = floor((_n - 1) / 50)  * 10 + 1" "t = mod(_n - 1, 50) + 1" x=1
sort group t
* Each group has 50 obs with t=1..50, cumsum at obs 25 (t=25) should be 25
_crg_rows "numeric by-variable" "s[25] == 25" "" : (sum) s=x, interval(t . 0) by(group)

_crg_data 200 "group = mod(_n - 1, 2)" "t = ceil(_n / 2)" x=1
sort group t
* Each group has 100 obs, all x=1. Middle obs should have count=11, sum=11, mean=1
_crg_rows "by-group with multiple stats" "n[50] == 11 & s[50] == 11 & m[50] == 1" "" : (mean) m=x (sum) s=x (count) n=x, interval(t -5 5) by(group)

_crg_data 100 "group = _n <= 50" "t = mod(_n - 1, 50) + 1" x=1
sort group t
* At t=1 (obs 1), window covers t in [-9, 11], so t=1..11 within group = 11 obs
_crg_rows "by-group at boundaries" "n[1] == 11" "" : (count) n=x, interval(t -10 10) by(group)

* Missing values
_crg_data 100 t=_n
replace t = . in 50
gen x = 1
_crg_rows "missing key value" "missing(s[50])" "" : (sum) s=x, interval(t -2 2)

_crg_data 100 t=_n x=1
replace x = . in 48/52
* At t=50, window covers t in [45,55] = 11 obs
* Obs 48,49,50,51,52 have x=missing, so 5 missing
* Count of non-missing = 11 - 5 = 6
_crg_rows "missing source values excluded" "n[50] == 6" "" : (count) n=x, interval(t -5 5)

_crg_data 100 t=_n x=1
replace x = . in 49
* Sum should be 4 (5 minus the missing one)
_crg_rows "sum ignores missing" "s[50] == 4" "" : (sum) s=x, interval(t -2 2)

_crg_data 100 t=_n x=t
replace x = . in 48
* Mean of 49,50,51,52 = 50.5
_crg_rows "mean with some missing" "abs(m[50] - (50.5)) <= 1e-7 * abs(50.5)" "" : (mean) m=x, interval(t -2 2)

_crg_data 100 t=_n x=.
_crg_rows "all missing in window" "missing(m[50])" "" : (mean) m=x, interval(t -2 2)

_crg_data 100 t=_n x=.
replace x = 999 in 50
_crg_rows "only one non-missing" "m[50] == 999" "" : (mean) m=x, interval(t -2 2)

_crg_data 100 t=_n x=.
replace x = 1 in 50
* SD requires at least 2 non-missing
_crg_rows "sd with one non-missing" "missing(sd_val[50])" "" : (sd) sd_val=x, interval(t -2 2)

_crg_data 100 t=_n x=t
replace x = . in 48/49
_crg_rows "min/max with missing" "minval[50] == 50 & maxval[50] == 52" "" : (min) minval=x (max) maxval=x, interval(t -2 2)

_crg_data 100 t=_n x=t
replace x = . in 48
_crg_rows "firstnm/lastnm with missing" "fnm[50] == 49 & lnm[50] == 52" "" : (firstnm) fnm=x (lastnm) lnm=x, interval(t -2 2)

_crg_data 100 t=_n x=1
replace x = . if mod(_n, 3) == 0
* At obs 50, window covers t in [45,55] = 11 obs
* Missing obs: those where mod(_n, 3)==0: 45,48,51,54 = 4 missing
* So count should be 11 - 4 = 7
_crg_rows "sparse missing pattern" "n[50] == 7" "" : (count) n=x, interval(t -5 5)

* Edge cases
_crg_data 1 t=1 x=100
_crg_rows "single observation" "m[1] == 100" "" : (mean) m=x, interval(t -5 5)

_crg_data 2 t=_n "x = _n * 10"
_crg_rows "two observations" "m[1] == 15 & m[2] == 15" "" : (mean) m=x (sum) s=x, interval(t -1 1)

_crg_data 100 t=1 x=_n
* All obs have t=1, so all should be included, mean = 50.5
_crg_rows "identical key values" "abs(m[50] - (50.5)) <= 1e-7 * abs(50.5)" "" : (mean) m=x, interval(t 0 0)

* Reverse order
_crg_data 100 "t = 101 - _n" x=t
* obs 50 has t=51, x=51; window covers t in [49,53]
* obs with t in {49,50,51,52,53} have x = t, so mean = (49+50+51+52+53)/5 = 51
_crg_rows "reverse sorted data" "abs(m[50] - (51)) <= 1e-7 * abs(51)" "" : (mean) m=x, interval(t -2 2)

_crg_data 100 "t = _n + 1000" x=1
_crg_rows "very negative interval bound" "s[50] == 50" "" : (sum) s=x, interval(t -1000 0)

_crg_data 100 t=_n x=t
* First obs should count 6 (self + 5 forward)
* Last obs should count 6 (self + 5 backward)
_crg_rows "first and last observations" "n[1] == 6 & n[100] == 6" "" : (count) n=x, interval(t -5 5)

_crg_data 10 t=_n x=1
_crg_rows "large interval with small data" "s[5] == 10" "" : (sum) s=x, interval(t -100 100)

_crg_data 100 t=50 x=_n
* All have t=50, so all included
_crg_rows "zero-width data range" "s[1] == 5050" "" : (sum) s=x, interval(t 0 0)

_crg_data 100 t=_n x=t "y = t * 2"
_crg_rows "multiple variables same stat" "mx[50] == 50 & my[50] == 100" "" : (mean) mx=x (mean) my=y, interval(t -2 2)

* Each t appears twice
_crg_data 200 "t = ceil(_n / 2)" x=_n
* Each unique t has 2 obs, so count should be 10 for middle obs
_crg_rows "duplicate observations" "n[100] == 10" "" : (count) n=x, interval(t -2 2)

* Large datasets
_crg_data 10000 t=_n x=runiform()
assert_same_rangestat mean x, interval(t -10 10) testname("10K observations")

* Keys with ties and gaps (pairs of rows share a key, keys step by 3) and
* missing values, unlike "large multi-stat: mean" below
_crg_data 50000 "t = floor(_n / 2) * 3" x=runiform()
replace x = . if mod(_n, 7) == 0
assert_same_rangestat mean x, interval(t -5 5) testname("50K observations")

_crg_data 100000 t=_n x=runiform()
assert_same_rangestat mean x, interval(t -5 5) testname("100K observations")

_crg_data 50000 "group = mod(_n - 1, 100)" "t = ceil(_n / 100)" x=runiform()
sort group t
assert_same_rangestat mean x, interval(t -5 5) by(group) testname("large with by-groups")

_crg_data 50000 t=_n x=runiform()
assert_same_rangestat mean x, interval(t -5 5) testname("large multi-stat: mean")
assert_same_rangestat sd x, interval(t -5 5) testname("large multi-stat: sd")
assert_same_rangestat min x, interval(t -5 5) testname("large multi-stat: min")
assert_same_rangestat max x, interval(t -5 5) testname("large multi-stat: max")

* Path B with duplicate keys (run optimization)
* 10K obs, 200 unique keys → 50 obs per key. Enters Path B (!excludeself, g_count>=1000)
* and each run broadcasts to 50 obs.
set seed 88888
_crg_data 10000 "t = ceil(_n / 50)" x=rnormal()
assert_same_rangestat mean x, interval(t -5 5) testname("Path B: dup keys, mean")
assert_same_rangestat min x, interval(t -5 5) testname("Path B: dup keys, min")
assert_same_rangestat max x, interval(t -5 5) testname("Path B: dup keys, max")
assert_same_rangestat sd x, interval(t -5 5) testname("Path B: dup keys, sd")

* Path C parallel sliding window (large + excludeself)
* 20K obs, 1 group, excludeself → Path C since excludeself prevents Path B.
* nonmiss_count=20000 > PARALLEL_THRESHOLD=10000, so parallel sliding window.
set seed 99988
_crg_data 20000 t=_n x=rnormal()
assert_same_rangestat mean x, interval(t -10 10) excludeself testname("Path C: parallel sliding, mean")
assert_same_rangestat count x, interval(t -10 10) excludeself testname("Path C: parallel sliding, count")
assert_same_rangestat min x, interval(t -10 10) excludeself testname("Path C: parallel sliding, min")
assert_same_rangestat sd x, interval(t -10 10) excludeself testname("Path C: parallel sliding, sd")

* Path A cross-group parallel with rangestat comparison
* 500 groups × 100 obs = 50K obs. avg_group_size=100 < 500 and ngroups=500 >= 8.
set seed 77788
_crg_data 50000 "group = mod(_n - 1, 500)" "t = ceil(_n / 500)" x=rnormal()
sort group t
assert_same_rangestat mean x, interval(t -5 5) by(group) testname("Path A: cross-group, mean")
assert_same_rangestat min x, interval(t -5 5) by(group) testname("Path A: cross-group, min")
assert_same_rangestat sd x, interval(t -5 5) by(group) testname("Path A: cross-group, sd")

* Real-world scenarios
* Rolling mean over the trading days of a year
_crg_data 252 date=_n "price = 100 + runiform() * 10"
assert_same_rangestat mean price, interval(date -4 0) testname("rolling mean (time series)")

ctools_fixture grunfeld, clear
sort company year
assert_same_rangestat mean invest, interval(year -2 0) by(company) testname("panel data rolling window")

ctools_fixture nlswork, clear
keep if !missing(ln_wage) & !missing(age)
assert_same_rangestat mean ln_wage, interval(age -1 1) testname("age-based similar observations")

set seed 12345
_crg_data 1000 x=rnormal() "y = 2 * x + rnormal()" obs=_n
* LOO mean of every obs: (sum of all y - y) / 999
quietly summarize y
local total_sum = r(sum)
_crg_rows "leave-one-out cross-validation" "abs(loo_y - (`total_sum' - y) / 999) <= 1e-7 * abs((`total_sum' - y) / 999)" "" : ///
    (mean) loo_y=y, interval(obs . .) excludeself

_crg_data 100 t=_n x=runiform()
_crg_rows "cumulative statistics" "cumcount[100] == 100" "" : (sum) cumsum=x (count) cumcount=x (mean) cummean=x, interval(t . 0)

* Intentional error tests: crangestat returns the same error codes as
* rangestat (ssc install rangestat) when given invalid inputs. The harness
* requires rangestat, so each code is compared with rangestat's.

* Variable doesn't exist
_crg_data 100 t=_n x=runiform()
test_error_match, stata_cmd(rangestat (mean) nonexistent_var, interval(t -5 5)) ctools_cmd(crangestat (mean) result=nonexistent_var, interval(t -5 5)) testname("nonexistent variable")

* Interval variable doesn't exist
_crg_data 100 t=_n x=runiform()
test_error_match, stata_cmd(rangestat (mean) x, interval(nonexistent_t -5 5)) ctools_cmd(crangestat (mean) result=x, interval(nonexistent_t -5 5)) testname("nonexistent interval variable")

* Missing interval option
_crg_data 100 t=_n x=runiform()
test_error_match, stata_cmd(rangestat (mean) x) ctools_cmd(crangestat (mean) result=x) testname("missing interval option")

* Invalid statistic function
_crg_data 100 t=_n x=runiform()
test_error_match, stata_cmd(rangestat (invalid_stat) x, interval(t -5 5)) ctools_cmd(crangestat (invalid_stat) result=x, interval(t -5 5)) testname("invalid statistic function")

* Empty dataset
_crg_data 0 t=. x=.
capture rangestat (mean) result=x, interval(t -5 5)
local stata_rc = _rc
capture crangestat (mean) result=x, interval(t -5 5)
local ctools_rc = _rc
if `stata_rc' == `ctools_rc' test_pass "[error] empty dataset (rc=`stata_rc')"
else test_fail "[error] empty dataset" "rangestat rc=`stata_rc', crangestat rc=`ctools_rc'"

* Additional statistics coverage
_crg_data 200 obs=_n x=obs
assert_same_range_pctile p5 x, interval(obs -20 20) testname("p5 statistic")

_crg_data 200 obs=_n x=obs
assert_same_range_pctile p10 x, interval(obs -20 20) testname("p10 statistic")

_crg_data 200 obs=_n x=obs
assert_same_range_pctile p90 x, interval(obs -20 20) testname("p90 statistic")

_crg_data 200 obs=_n x=obs
assert_same_range_pctile p95 x, interval(obs -20 20) testname("p95 statistic")

_crg_data 200 obs=_n x=obs
assert_same_rangestat median x, interval(obs -20 20) testname("all percentiles: median vs rangestat")
* Also verify ordering: p1 <= p5 <= p10 <= p25 <= p50 <= p75 <= p90 <= p95 <= p99
crangestat (p1) xp1=x (p5) xp5=x (p10) xp10=x (p25) xp25=x (median) xp50=x (p75) xp75=x (p90) xp90=x (p95) xp95=x (p99) xp99=x, interval(obs -20 20)
local ordered = 1
forvalues i = 1/`=_N' {
    if xp1[`i'] > xp5[`i'] | xp5[`i'] > xp10[`i'] | xp10[`i'] > xp25[`i'] | xp25[`i'] > xp50[`i'] | xp50[`i'] > xp75[`i'] | xp75[`i'] > xp90[`i'] | xp90[`i'] > xp95[`i'] | xp95[`i'] > xp99[`i'] {
        local ordered = 0
    }
}
_crg_is "all percentiles ordered correctly" `ordered'

* Rangestat head-to-head with real data
ctools_fixture grunfeld, clear
sort company year
assert_same_rangestat mean invest, interval(year -2 2) by(company) testname("grunfeld: rolling mean")
assert_same_rangestat sd invest, interval(year -2 2) by(company) testname("grunfeld: rolling sd")
assert_same_rangestat count invest, interval(year -2 2) by(company) testname("grunfeld: rolling count")

ctools_fixture nlswork, clear
keep if !missing(ln_wage) & !missing(age)
assert_same_rangestat mean ln_wage, interval(age -2 2) testname("nlswork: mean by age")
assert_same_rangestat min ln_wage, interval(age -2 2) testname("nlswork: min by age")

* Negative and mixed values
_crg_data 100 t=_n "x = _n - 50"
* At obs 50, values are -2,-1,0,1,2: mean=0
_crg_rows "negative source values: mean" "abs(m[50]) < 1e-10" "" : (mean) m=x, interval(t -2 2)

_crg_data 100 t=_n "x = _n - 50"
* At obs 50, values are -2,-1,0,1,2: sum=0
_crg_rows "negative source values: sum" "abs(s[50]) < 1e-10" "" : (sum) s=x, interval(t -2 2)

_crg_data 100 "t = _n - 50" x=1
* At obs 50 (t=0), window [-2,2] includes t=-2,-1,0,1,2 = 5 obs
_crg_rows "negative key values" "n[50] == 5" "" : (count) n=x, interval(t -2 2)

set seed 54321
_crg_data 200 t=_n x=rnormal()
assert_same_rangestat mean x, interval(t -5 5) testname("mixed values: mean")
assert_same_rangestat sd x, interval(t -5 5) testname("mixed values: sd")

* Large magnitude values (numerical stability)
_crg_data 100 t=_n "x = _n * 1e8"
* At obs 50, values 48e8..52e8, mean = 50e8 = 5e9
_crg_rows "large magnitude values: mean" "abs(m[50] - (5e9)) <= 1e-7 * abs(5e9)" "" : (mean) m=x (sd) s=x, interval(t -2 2)

* Data ordering and precision
set seed 99999
_crg_data 500 "t = runiform() * 500" x=rnormal()
assert_same_rangestat mean x, interval(t -5 5) testname("random order: mean")
assert_same_rangestat count x, interval(t -5 5) testname("random order: count")

_crg_data 100 t=_n "float x = _n + 0.1"
assert_same_rangestat mean x, interval(t -2 2) testname("float precision data")

* An existing result is protected, as in rangestat.
_crg_data 100 t=_n x=_n "double existing_var = 999"
capture crangestat (mean) existing_var=x, interval(t -2 2)
local result = _rc
count if existing_var != 999
_crg_is "existing result rejected without modification" `result' == 110 & r(N) == 0

_crg_data 10000 "t = _n / 100" x=rnormal()
assert_same_rangestat count x, interval(t -0.01 0.01) testname("small interval dense data")

_crg_data 100 t=_n x=_n "y = _n * 2" z=rnormal()
* mx[50] = 50, sy[50] = 2*(47+48+49+50+51+52+53) = 2*350 = 700
_crg_rows "multiple source vars different stats" "abs(mx[50] - 50) <= 1e-7 * 50 & abs(sy[50] - 700) <= 1e-7 * 700 & minx[50] == 47 & maxy[50] == 106" "" : ///
    (mean) mx=x (sum) sy=y (sd) sdz=z (min) minx=x (max) maxy=y, interval(t -3 3)

* Advanced by-group tests
_crg_data 200 "group = mod(_n - 1, 2)" "t = ceil(_n / 2)" x=rnormal()
sort group t
assert_same_rangestat mean x, interval(t -3 3) by(group) excludeself testname("by + excludeself: mean")
assert_same_rangestat count x, interval(t -3 3) by(group) excludeself testname("by + excludeself: count")

_crg_data 10000 "group = mod(_n - 1, 100)" "t = ceil(_n / 100)" x=1
sort group t
* Each group has 100 obs with t=1..100. At t=50 (obs 50 within each group), cumsum=50
_crg_rows "100 by-groups" "s[50] == 50" "" : (sum) s=x, interval(t . 0) by(group)

_crg_data 300 "group = cond(_n <= 100, 0, cond(_n <= 250, 1, 2))" "t = cond(group == 0, _n, cond(group == 1, _n - 100, _n - 250))" x=1
sort group t
* Group 0: 100 obs, Group 1: 150 obs, Group 2: 50 obs
_crg_rows "unequal group sizes" "n[1] == 100 & n[101] == 150 & n[251] == 50" "" : (count) n=x, interval(t . .) by(group)

set seed 11111
_crg_data 400 "group = mod(_n - 1, 4)" "t = ceil(_n / 4)" x=rnormal()
sort group t
assert_same_rangestat mean x, interval(t . .) by(group) testname("by infinite: mean")
assert_same_rangestat sd x, interval(t . .) by(group) testname("by infinite: sd")

_crg_data 200 "group = _n <= 100" "t = cond(group == 1, _n, _n + 1000)" x=1
sort group t
* Groups have non-overlapping t ranges, results should be independent
* Group 1 (obs 1-100): t=1..100, at obs 50 sum should be 11
* Group 0 (obs 101-200): t=1101..1200, at obs 150 sum should be 11
_crg_rows "by-groups with non-overlapping t ranges" "s[50] == 11 & s[150] == 11" "" : (sum) s=x, interval(t -5 5) by(group)

* Auto dataset head-to-head
sysuse auto, clear
keep if !missing(rep78) & !missing(price) & !missing(mpg)
sort rep78 price
assert_same_rangestat mean mpg, interval(price -500 500) by(rep78) testname("auto: rolling mean mpg by rep78")
assert_same_rangestat count mpg, interval(price -500 500) by(rep78) testname("auto: rolling count mpg by rep78")

sysuse auto, clear
keep if !missing(weight) & !missing(price)
assert_same_rangestat min weight, interval(price -1000 1000) testname("auto: min weight by price")
assert_same_rangestat max weight, interval(price -1000 1000) testname("auto: max weight by price")

sysuse auto, clear
keep if !missing(mpg) & !missing(weight)
assert_same_rangestat median mpg, interval(weight -300 300) testname("auto: median mpg by weight")

sysuse auto, clear
keep if !missing(mpg) & !missing(price)
* LOO mean: (sum_all - mpg_i) / (N - 1), on every row
quietly summarize mpg
local total_sum = r(sum)
local N = r(N)
_crg_rows "auto: LOO mean mpg" "abs(c_loo - (`total_sum' - mpg) / (`N' - 1)) <= 1e-7 * abs((`total_sum' - mpg) / (`N' - 1))" "" : ///
    (mean) c_loo=mpg, interval(price . .) excludeself

sysuse auto, clear
keep if !missing(mpg) & !missing(price) & !missing(weight)
sort foreign price
assert_same_rangestat mean mpg, interval(price -2000 2000) by(foreign) testname("auto: multi-stat by foreign")

* Non-uniform key spacing
_crg_data 100 t=_n
* Introduce gaps: remove every 5th observation's key
replace t = t + 10 * floor((_n - 1) / 5)
gen x = 1
assert_same_rangestat count x, interval(t -2 2) testname("gaps in time series")

_crg_data 50 "t = exp(_n / 10)" x=_n
assert_same_rangestat mean x, interval(t -0.5 0.5) testname("exponential spacing")

* 5 clusters of 100 obs each, at t = 10, 20, 30, 40, 50
_crg_data 500 "t = (floor((_n - 1) / 100) + 1) * 10" x=_n
* Each cluster's window holds its own 100 obs only: at t=10 the mean of obs
* 1..100 is 50.5, and each later cluster's mean is 100 higher
_crg_rows "clustered keys" "abs(m - (50.5 + (t/10 - 1) * 100)) <= 1e-7 * (50.5 + (t/10 - 1) * 100) & n == 100" "" : ///
    (mean) m=x (count) n=x, interval(t -5 5)

set seed 77777
_crg_data 200 "t = runiform() * 100" x=rnormal()
assert_same_rangestat mean x, interval(t -2.5 2.5) testname("non-integer key: mean")
assert_same_rangestat sd x, interval(t -2.5 2.5) testname("non-integer key: sd")

* Date-like key with weekly gaps: only weekdays
_crg_data 365 day=_n "dow = mod(_n - 1, 7)"
keep if dow < 5
gen x = rnormal()
assert_same_rangestat mean x, interval(day -7 7) testname("weekday-only keys")

* Combined features stress tests
set seed 22222
_crg_data 600 "group = mod(_n - 1, 3)" "t = ceil(_n / 3)" x=rnormal()
* Sprinkle missing values
replace x = . if mod(_n, 7) == 0
sort group t
assert_same_rangestat mean x, interval(t -4 4) by(group) excludeself testname("combined: mean (by+excl+miss)")
assert_same_rangestat count x, interval(t -4 4) by(group) excludeself testname("combined: count (by+excl+miss)")

ctools_fixture grunfeld, clear
sort company year
assert_same_rangestat median invest, interval(year -3 3) by(company) testname("grunfeld: median by company")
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
_crg_is "grunfeld: percentiles by company" `ordered'

ctools_fixture nlswork, clear
keep if !missing(ln_wage) & !missing(age) & !missing(race)
sort race age
assert_same_rangestat skewness ln_wage, interval(age -3 3) by(race) testname("nlswork: skewness by race")
assert_same_rangestat kurtosis ln_wage, interval(age -3 3) by(race) testname("nlswork: kurtosis by race")

_crg_data 100 t=_n "x = _n * 10"
replace x = . in 3
replace x = . in 97
* At obs 3 (t=3): window [1,5], first=10(t=1), last=50(t=5)
* x[3]=., so firstnm should be 10 (first non-missing), lastnm=50
_crg_rows "first/last/firstnm/lastnm with missing" "c_first[3] == 10 & c_last[3] == 50 & c_fnm[3] == 10 & c_lnm[3] == 50" "" : (first) c_first=x (last) c_last=x (firstnm) c_fnm=x (lastnm) c_lnm=x, interval(t -2 2)

set seed 33333
_crg_data 5000 "group = mod(_n - 1, 10)" "t = ceil(_n / 10)" "x = rnormal() * 100" "y = runiform() * 50"
replace x = . if mod(_n, 13) == 0
sort group t
assert_same_rangestat mean x, interval(t -5 5) by(group) excludeself testname("large combined: mean")

* Auto-naming convention: varname_stat
_crg_data 50 t=_n "price = _n * 100"
_crg_rows "auto-name: mean" "abs(price_mean[25] - 2500) <= 1e-7 * 2500" "" : (mean) price, interval(t -3 3)

_crg_data 50 t=_n val=1
_crg_rows "auto-name: count" "val_count[25] == 5" "" : (count) val, interval(t -2 2)

_crg_data 50 t=_n x=_n
_crg_rows "auto-name: multiple stats" "1" "" : (mean) x (sd) x (min) x (max) x, interval(t -2 2)

_crg_data 50 t=_n x=_n
_crg_rows "auto-name: mixed explicit and auto" "1" "" : (mean) my_mean=x (sd) x, interval(t -2 2)

* Known distribution verification
set seed 44444
_crg_data 100000 t=_n x=runiform()
* With an infinite interval every row holds the whole sample's mean and sd,
* which summarize gives (rangestat would take O(N^2) here)
quietly summarize x
local mean = r(mean)
local sd = r(sd)
crangestat (mean) m=x (sd) s=x, interval(t . .)
capture assert abs(m - `mean') <= 1e-12 * `mean' & abs(s - `sd') <= 1e-12 * `sd'
if !_rc test_pass "uniform distribution: mean and sd"
else test_fail "uniform distribution: mean and sd" "rows differ from summarize's mean `mean' and sd `sd'"

_crg_data 1000 t=_n x=7.5
* sum = 7500, mean = 7.5, sd = 0, count = 1000 on every row
_crg_rows "constant values: sum, mean, sd, count" "abs(s - 7500) <= 1e-7 * 7500 & abs(m - 7.5) <= 1e-7 * 7.5 & n == 1000 & sdx == 0" "" : ///
    (sum) s=x (mean) m=x (sd) sdx=x (count) n=x, interval(t . .)

_crg_data 100 t=_n x=_n
* For x = 1..100: mean=50.5, sum=5050, min=1, max=100, count=100 on every row
_crg_rows "linear sequence: all stats correct" "abs(m - 50.5) <= 1e-7 * 50.5 & abs(s - 5050) <= 1e-7 * 5050 & lo == 1 & hi == 100 & n == 100" "" : ///
    (mean) m=x (sum) s=x (min) lo=x (max) hi=x (count) n=x, interval(t . .)

_crg_data 5 t=_n x=.
replace x = 2 in 1
replace x = 4 in 2
replace x = 4 in 3
replace x = 4 in 4
replace x = 5 in 5
* Variance (N-1 denom): mean=3.8, SS=((2-3.8)^2+(4-3.8)^2*3+(5-3.8)^2)/(5-1)
* = (3.24 + 0.12 + 1.44) / 4 = 4.8 / 4 = 1.2
_crg_rows "known variance calculation" "abs(v[1] - (1.2)) <= 1e-7 * abs(1.2)" "" : (variance) v=x, interval(t . .)

_crg_data 10 t=_n "x = _n * 10"
* Window of 5 (odd): median = middle value
* At obs 5 (t=5), window [3,7], values 30,40,50,60,70 → median=50
_crg_rows "median: odd count window" "med5[5] == 50" "" : (median) med5=x, interval(t -2 2)

* Skewed and extreme data
set seed 55555
_crg_data 1000 t=_n "x = exp(rnormal())"
assert_same_rangestat mean x, interval(t -50 50) testname("lognormal: mean")

_crg_data 101 t=_n x=0
replace x = 1000 in 51
* At obs 51 (t=51), window [46,56] = 11 obs, one is 1000, rest are 0
* Mean = 1000/11 ≈ 90.909, median = 0, min = 0, max = 1000
_crg_rows "data with outliers" "abs(m[51] - 1000/11) <= 1e-7 * 1000/11 & med[51] == 0 & lo[51] == 0 & hi[51] == 1000" "" : ///
    (mean) m=x (median) med=x (sd) s=x (min) lo=x (max) hi=x, interval(t -5 5)

* Very small values (near machine epsilon)
_crg_data 100 t=_n "x = _n * 1e-15"
* At obs 50, values 48e-15..52e-15, mean = 50e-15 = 5e-14
_crg_rows "very small values" "abs(m[50] - (5e-14)) <= 1e-7 * abs(5e-14)" "" : (mean) m=x (sum) s=x, interval(t -2 2)

_crg_data 20 t=_n "x = cond(mod(_n, 2) == 0, 1e6, 1e-6)"
assert_same_rangestat mean x, interval(t -2 2) testname("mixed magnitude")

* Census dataset: population-based range stats
capture ctools_fixture census, clear
if _rc == 0 {
    keep if !missing(pop) & !missing(medage)
    assert_same_rangestat mean pop, interval(medage -1 1) testname("census: mean pop by medage")
}
else {
    test_fail "census: mean pop by medage [dataset not available]" "required validation fixture could not be loaded"
}

* By-group identity and long windows

* Test 21.1: String by-variable
sysuse auto, clear
gen str8 grp = cond(foreign, "foreign", "domestic")
gen long t = _n
assert_same_rangestat mean price, interval(t -5 5) by(grp) testname("string by-variable")

* Test 21.2: . and .a are separate by-groups, interleaved in data order
sysuse auto, clear
gen double g = cond(mod(_n, 3) == 0, ., cond(mod(_n, 3) == 1, .a, 1))
gen long t = _n
assert_same_rangestat sum price, interval(t -10 10) by(g) testname("by-groups . and .a kept distinct")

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
quietly do tests/stata/lib/coverage_helpers.do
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

* Rollback of failed calls
* A failed or interrupted crangestat leaves the data as they were without a
* snapshot of the dataset; option snapshot preserves it instead and option
* fast undoes nothing (see tests/stata/lib/rollback_helpers.do). The hook
* $CTOOLS_crangestat_fault fails the call with r(1), as Break would:
* outputs  after the result variables were created and labeled
* post     after the plugin filled them
do "tests/stata/lib/rollback_helpers.do"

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
    assert_same_range_pctile `stat' x, interval(t -10 9) by(g) testname("_pctile windows: `stat'")
    assert_same_range_pctile `stat' x, interval(t -4 4) by(g) excludeself testname("_pctile windows excludeself: `stat'")
}
* One 40-row window: n*p/100 is an integer for p5, p10, p25, median, p75, p90
* and p95, and not for p1 and p99.
clear
set obs 40
gen double t = 1
gen double x = (41 - _n)^2
foreach stat in p1 p5 p10 p25 median p75 p90 p95 p99 iqr {
    assert_same_range_pctile `stat' x, interval(t 0 0) testname("_pctile integer h: `stat'")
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
assert_same_range_pctile p75 x, interval(t_if -2 2) by(g) testname("if/in reference window")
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
if _rc test_skip "rangestat syntax: abbreviated sources, interval() with commas" "rangestat reference is not installed"
else {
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
if _rc test_skip "RSTAT-04/05/06 against rangestat" "rangestat reference is not installed"
else {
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

* Skewness and kurtosis of several variables in one specification: rangestat
* computes them with Mata's mean() over all the variables at once, so a window
* uses only the rows where none of them is missing, even without casewise.
sysuse auto, clear
gen t = _n
capture which rangestat
if _rc test_fail "multi-variable skewness and kurtosis" "rangestat reference is not installed"
else {
    foreach xs in "" excludeself {
        preserve
        rangestat (skewness) price rep78 (kurtosis) price rep78, interval(t -10 10) `xs'
        rename (price_skewness rep78_skewness price_kurtosis rep78_kurtosis) (r_ps r_rs r_pk r_rk)
        crangestat (skewness) price rep78 (kurtosis) price rep78, interval(t -10 10) `xs'
        crangestat (skewness) a=price b=rep78, interval(t -10 10) `xs'
        foreach pair in "price_skewness r_ps" "rep78_skewness r_rs" "price_kurtosis r_pk" "rep78_kurtosis r_rk" "a r_ps" "b r_rs" {
            gettoken c r : pair
            quietly count if missing(`c') != missing(`r')
            if r(N) test_fail "multi-variable skewness/kurtosis `c' `xs'" "`r(N)' rows with mismatched missing patterns"
            else assert_var_equal `c' `r' $DEFAULT_SIGFIGS "multi-variable skewness/kurtosis `c' `xs'"
        }
        restore
    }
}

* An excluded outlier, exact scalar interval bounds, bounds that overflow
* and diagnostic scalar names shadowed by variables
foreach size in 7 8 10 63 64 1000 {
    foreach position in 1 `size' {
        clear
        set obs `size'
        gen key = 0
        gen double x = 1
        replace x = 1e16 in `position'
        crangestat (sum) total=x (skewness) skew=x (kurtosis) kurt=x, interval(key . .) excludeself
        capture assert total == `size' - 1 & missing(skew) & missing(kurt) in `position'
        if !_rc test_pass "AUDIT-02 excluded outlier: group `size', position `position'"
        else test_fail "AUDIT-02 excluded outlier: group `size', position `position'" ///
            "total `=total[`position']', skewness `=skew[`position']', kurtosis `=kurt[`position']'"
    }
}
foreach offset in 1.0000000000000002 .12345678901234567 123456789012345.67 {
    clear
    set obs 3
    gen double key = cond(_n == 1, 0, `offset')
    gen double x = _n
    gen double y = 2 * x
    crangestat (count) count=x (cov) x y, interval(key `offset' `offset')
    capture assert count == 2 & cov_x == 1 in 1
    if !_rc test_pass "AUDIT-04 exact scalar interval survives C and Mata transport: `offset'"
    else test_fail "AUDIT-04 exact scalar interval survives C and Mata transport: `offset'" ///
        "count `=count[1]', cov `=cov_x[1]'"
}
* Scalar addition overflow becomes missing/unbounded, as with a bound
* generated in Stata. Exercise small groups, cross-group and run paths.
foreach size in 3 1001 {
    foreach groups in 1 8 {
        foreach offset in 1e307 -1e307 {
            foreach side in low high {
                clear
                set obs `=`size'*`groups''
                gen g = floor((_n - 1) / `size')
                gen double key = cond(mod(_n - 1, 3) == 0, -8e307, cond(mod(_n - 1, 3) == 1, 0, 8e307))
                gen x = 1
                gen double bound = key + `offset'
                local lo = cond("`side'" == "low", "`offset'", ".")
                local hi = cond("`side'" == "high", "`offset'", ".")
                local lovar = cond("`side'" == "low", "bound", ".")
                local hivar = cond("`side'" == "high", "bound", ".")
                crangestat (count) expected=x, interval(key `lovar' `hivar') by(g) threads(1)
                crangestat (count) actual=x, interval(key `lo' `hi') by(g) threads(4)
                capture assert actual == expected
                if !_rc test_pass "AUDIT-07 overflow bounds: size `size', groups `groups', `side' `offset'"
                else test_fail "AUDIT-07 overflow bounds: size `size', groups `groups', `side' `offset'" ///
                    "counts differ from the variable bounds"
            }
        }
    }
}
clear
set obs 10
gen key = _n
gen x = _n
foreach suffix in time_load time_sort time_groups time_compute time_store time_total threads_max openmp_enabled {
    gen str1 _crangestat_`suffix' = "x"
}
capture noisily crangestat (count) count=x, interval(key . .) verbose
if _rc test_fail "AUDIT-05 rangestat diagnostic scalars cannot be shadowed" "crangestat r(`=_rc')"
else {
    capture assert count == 10
    if !_rc test_pass "AUDIT-05 rangestat diagnostic scalars cannot be shadowed"
    else test_fail "AUDIT-05 rangestat diagnostic scalars cannot be shadowed" "counts are not 10"
}
noi print_summary "crangestat"
}

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
