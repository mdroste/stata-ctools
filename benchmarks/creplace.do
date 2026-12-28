* Run from the repository root: do benchmarks/creplace.do
* Optional arguments: output CSV, sizes, repetitions, workers, build directory, cases.
* Timings include ado dispatch, selection, computation and writes. Resets,
* setup and exact comparisons are outside the timed region. AB/BA alternates.
* Both commands write the same physical column with identical row layout.
* Request lag, sum and sum_if in cases to time subscripts and running sums.
args output sizes reps workers builddir cases
if `"`output'"' == "" local output "temp/creplace/timings.csv"
if `"`sizes'"' == "" local sizes "1000 100000 500000 1000000 5000000 10000000"
if "`reps'" == "" local reps 4
if "`workers'" == "" local workers 16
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
        capture drop x reference
        local type "double"
        local initial "0"
        local expression "y * 2 + 1"
        local qualifier ""
        if "`case'" == "constant" local expression "42"
        if "`case'" == "copy" local expression "y"
        if "`case'" == "self" local expression "@ + y / 2"
        if "`case'" == "lag" local expression "y - y[_n-1]"
        if inlist("`case'", "sum", "sum_if") local expression "sum(y)"
        if "`case'" == "sum_if" local qualifier "if flag"
        if "`case'" == "arithmetic_if" local qualifier "if flag == 1"
        if "`case'" == "sparse_if" local qualifier "if y < 100"
        if "`case'" == "general_if" local qualifier "if mod(_n, 7) == 0"
        if "`case'" == "in" local qualifier "in 1/`=max(1, floor(`n'/10))'"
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
        if inlist("`case'", "byte", "float", "promotion") {
            local type "`case'"
            local expression "42"
            if "`case'" == "promotion" {
                local type "byte"
                local expression "y"
            }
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
                if "`case'" == "promotion" quietly recast byte x, force
                quietly _ctools_clock start
                if "`command'" == "native" quietly replace x = `native' `qualifier'
                else quietly creplace x = `candidate' `qualifier'
                quietly _ctools_clock stop
                local `command'_seconds = `stop' - `start'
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
