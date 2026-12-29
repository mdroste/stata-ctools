* Run from the repository root: do benchmarks/creplace.do
* Optional arguments: output CSV, sizes, repetitions, workers, build directory, cases.
* Timings include ado dispatch, selection, computation and writes. Resets,
* setup and exact comparisons are outside the timed region. AB/BA alternates.
* Both commands write the same physical column with identical row layout.
* Request lag, sum and sum_if in cases to time subscripts and running sums.
* Self-references are self_first, self_last, self_lead, self_lag, self_add
* and self_diff. Reset them to a nonconstant series before each update.
* in_one, in_short and in_mid select 1, 1,000 and 10,000 rows.
* in_reload repeats in_one after discard. The clock loads the plugin library
* before timing, so this measures ado reload within a running Stata session.
* in_few, in_middle and in_tail select 20 rows at different offsets.
* in_lag, in_self, in_sum and in_arithmetic update up to 30,000 rows.
* promotion_* cases restore the original integer type outside the timer.
* promotion_reload measures the first data-dependent promotion after
* a one-row update has loaded creplace. Compare with promotion.
* For short arithmetic updates, a seventh argument sets calls per timing.
* Vary the addend on each call and report seconds per call, including the loop.
args output sizes reps workers builddir cases batch
if `"`output'"' == "" local output "temp/creplace/timings.csv"
if `"`sizes'"' == "" local sizes "1000 100000 500000 1000000 5000000 10000000"
if "`reps'" == "" local reps 4
if "`workers'" == "" local workers 16
if "`batch'" == "" local batch 1
if !inrange(`batch', 1, 2147483647) | `batch' != int(`batch') exit 198
if `"`builddir'"' == "" local builddir "build"
if `"`cases'"' == "" local cases "constant copy arithmetic self arithmetic_if sparse_if general_if in string string_if string_expression byte float promotion decimal decimal_affine decimal_self float_decimal abs sqrt floor ceil int sign missing min max inrange cond clip function_if nested"
capture mkdir "temp"
capture mkdir "temp/creplace"
adopath ++ "build"
adopath ++ "src/ado"
adopath ++ `"`builddir'"'
set more off
set seed 173901
quietly ctools, threads(`workers')
di "BENCH_ENV Stata=`c(stata_version)' Stata_workers=`c(processors)' ctools_worker_limit=`workers'"
tempname results
file open `results' using `"`output'"', write text replace
file write `results' "rows,case,rep,workers,native_seconds,creplace_seconds,speedup" _n

foreach n of local sizes {
    clear
    quietly set obs `n'
    * Exercise both signs and extended missing values in every timed case.
    quietly gen double y = cond(mod(_n, 3), _n / 13, -_n / 13)
    quietly replace y = .a if mod(_n, 127) == 0
    quietly gen byte flag = mod(_n, 4) == 0
    quietly gen str16 source = "payload"
    foreach case of local cases {
        if `batch' > 1 & !inlist("`case'", "arithmetic", "in", "in_one", "in_few", ///
            "in_middle", "in_tail", "in_short", "in_mid", "in_arithmetic") {
            di as error "Batch timing requires an arithmetic case, got `case'"
            exit 198
        }
        capture drop x reference
        local type "double"
        local initial "0"
        local expression "y * 2 + 1"
        local qualifier ""
        if "`case'" == "constant" local expression "42"
        if "`case'" == "copy" local expression "y"
        if "`case'" == "self" local expression "@ + y / 2"
        if substr("`case'", 1, 5) == "self_" local initial "_n / 13"
        if "`case'" == "self_first" local expression "@[1]"
        if "`case'" == "self_last" local expression "@[_N]"
        if "`case'" == "self_lead" local expression "@[_n+1]"
        if inlist("`case'", "self_lag", "self_add", "self_diff") {
            local qualifier "if _n > 1"
            if "`case'" == "self_lag" local expression "@[_n-1]"
            if "`case'" == "self_add" local expression "@[_n-1] + 1"
            if "`case'" == "self_diff" local expression "@ - @[_n-1]"
        }
        if "`case'" == "lag" local expression "y - y[_n-1]"
        if inlist("`case'", "sum", "sum_if") local expression "sum(y)"
        if "`case'" == "sum_if" local qualifier "if flag"
        if "`case'" == "arithmetic_if" local qualifier "if flag == 1"
        if "`case'" == "sparse_if" local qualifier "if y < 100"
        if "`case'" == "general_if" local qualifier "if mod(_n, 7) == 0"
        if "`case'" == "in" local qualifier "in 1/`=max(1, floor(`n'/10))'"
        if inlist("`case'", "in_one", "in_reload") local qualifier "in l"
        if "`case'" == "in_few" local qualifier "in 1/`=min(`n',20)'"
        if "`case'" == "in_middle" {
            local mid = ceil(`n'/2)
            local qualifier "in `mid'/`=min(`n',`mid'+19)'"
        }
        if "`case'" == "in_tail" local qualifier "in -`=min(`n',20)'/l"
        if "`case'" == "in_short" local qualifier "in 1/`=min(`n', 1000)'"
        if "`case'" == "in_mid" local qualifier "in `=max(1,`n'-9999)'/l"
        if inlist("`case'", "in_lag", "in_self", "in_sum", "in_arithmetic") {
            local qualifier "in 2/`=min(`n',30001)'"
            if "`case'" == "in_lag" local expression "y[_n-1]"
            if "`case'" == "in_sum" local expression "sum(y)"
            if "`case'" == "in_self" {
                local initial "_n / 13"
                local expression "@[_n-1]"
            }
        }
        if "`case'" == "decimal" local expression "0.1"
        if "`case'" == "decimal_affine" local expression "y * 1.1 + 0.25"
        if "`case'" == "decimal_self" local expression "@ + y / 1.5"
        if "`case'" == "float_decimal" {
            local type "float"
            local expression "0.1"
        }
        if inlist("`case'", "abs", "sqrt", "floor", "ceil", "int", "sign", "missing") local expression "`case'(y)"
        if inlist("`case'", "min", "max") local expression "`case'(y, 100)"
        if "`case'" == "inrange" local expression "inrange(y, 10, 10000)"
        if "`case'" == "cond" local expression "cond(flag, y, -y)"
        if "`case'" == "clip" local expression "min(max(y, 100), 10000)"
        if "`case'" == "function_if" {
            local expression "sqrt(y)"
            local qualifier "if inrange(y, 10, 10000)"
        }
        if "`case'" == "nested" local expression "sqrt(abs(-y * 1.1 + 0.25))"
        if substr("`case'", 1, 6) == "string" {
            local type "str16"
            local initial `""before""'
            local expression `""after""'
            if "`case'" == "string_if" local qualifier "if flag"
            if "`case'" == "string_expression" local expression `"upper(source) + "!""'
        }
        if inlist("`case'", "byte", "float") {
            local type "`case'"
            local expression "42"
        }
        local promote = substr("`case'", 1, 9) == "promotion"
        if `promote' {
            local type "byte"
            local expression "y"
            if "`case'" == "promotion_int" local expression "200"
            if "`case'" == "promotion_long" local expression "50000"
            if "`case'" == "promotion_double" local type "long"
            if "`case'" == "promotion_if" local qualifier "if flag"
            if "`case'" == "promotion_self" local expression "@ + 0.5"
            if "`case'" == "promotion_late" local expression "cond(_n < _N, 1, y)"
        }
        quietly gen `type' x = `initial'
        local reference_type "double"
        if substr("`type'", 1, 3) == "str" local reference_type "`type'"
        quietly gen `reference_type' reference = `initial'
        local candidate = subinstr(`"`expression'"', "@", "x", .)
        local native `"`candidate'"'
        * Warm up both paths; iteration zero is never reported.
        forvalues rep = 0/`reps' {
            local order "native candidate"
            if mod(`rep', 2) local order "candidate native"
            local first 1
            foreach command of local order {
                quietly replace x = `initial'
                if `promote' quietly recast `type' x, force
                if "`case'" == "in_reload" discard
                if "`case'" == "promotion_reload" {
                    discard
                    quietly creplace x = 0 in l
                }
                if `batch' == 1 {
                    quietly _ctools_clock start
                    if "`command'" == "native" quietly replace x = `native' `qualifier'
                    else quietly creplace x = `candidate' `qualifier'
                    quietly _ctools_clock stop
                }
                else {
                    local cmd = cond("`command'" == "native", "replace", "creplace")
                    quietly _ctools_clock start
                    forvalues j = 1/`batch' {
                        quietly `cmd' x = y * 2 + `j' `qualifier'
                    }
                    quietly _ctools_clock stop
                }
                local `command'_seconds = (`stop' - `start') / `batch'
                if `first' {
                    quietly replace reference = x
                    local first_type : type x
                    local first 0
                }
                else {
                    assert x == reference
                    assert "`: type x'" == "`first_type'"
                }
            }
            if `rep' {
                local speedup = `native_seconds' / `candidate_seconds'
                file write `results' "`n',`case',`rep',`workers',`native_seconds',`candidate_seconds',`speedup'" _n
            }
        }
        di "BENCH_OK rows=`n' case=`case'"
    }
}
file close `results'
di "CREPLACE_BENCHMARK_OK"
