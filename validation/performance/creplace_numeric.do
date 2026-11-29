* Four-thread numeric crossover benchmark: same column, AB/BA, exact checks.
* args: CSV, row counts, repetitions, ado directory, layouts, storage types.
args output sizes reps builddir layouts types
if `"`output'"' == "" local output "temp/creplace/float-timings.csv"
if `"`sizes'"' == "" local sizes "1000 10000 100000 250000 500000 1000000 10000000"
if "`reps'" == "" local reps 6
if `"`builddir'"' == "" local builddir "build"
if `"`layouts'"' == "" local layouts "compact padded"
if `"`types'"' == "" local types "float double"
adopath ++ "src/ado"
adopath ++ "build"
adopath ++ `"`builddir'"'
set more off
set seed 624129
quietly ctools, threads(4)
di "NUMERIC_BENCH_ENV Stata=`c(stata_version)' Stata_workers=`c(processors)' ctools_workers=4"
tempname results
file open `results' using `"`output'"', write text replace
file write `results' "rows,type,layout,case,rep,native_seconds,creplace_seconds" _n
foreach n of local sizes {
foreach type of local types {
foreach layout of local layouts {
    clear
    quietly set obs `n'
    quietly gen `type' y = cond(mod(_n,3), _n/13, -_n/13)
    quietly replace y = .a if mod(_n,127) == 0
    quietly gen byte flag = mod(_n,4) == 0
    if "`layout'" == "padded" {
        quietly gen str16 padding = "unrelated"
        quietly gen double other1 = _n
        quietly gen double other2 = _n/7
    }
    quietly gen `type' x = y
    quietly gen `type' reference = y
    foreach case in constant decimal copy arithmetic affine self_affine self_scale self_div sqrt self_sqrt floor nested if sparse {
        local expression "y * 2 + 1"
        local qualifier ""
        if "`case'" == "constant" local expression "42"
        if "`case'" == "decimal" local expression ".1"
        if "`case'" == "copy" local expression "y"
        if "`case'" == "affine" local expression "y * 1.1 + .25"
        if "`case'" == "self_affine" local expression "x * 1.1 + .25"
        if "`case'" == "self_scale" local expression "x * 1.1"
        if "`case'" == "self_div" local expression "x + y / 1.5"
        if "`case'" == "sqrt" local expression "sqrt(y)"
        if "`case'" == "self_sqrt" local expression "sqrt(x)"
        if "`case'" == "floor" local expression "floor(y)"
        if "`case'" == "nested" local expression "sqrt(abs(-y * 1.1 + .25))"
        if "`case'" == "if" local qualifier "if flag"
        if "`case'" == "sparse" local qualifier "if inrange(y,10,10000)"
        forvalues rep = 0/`reps' {
            local order "native candidate"
            if mod(`rep',2) local order "candidate native"
            local first 1
            foreach command of local order {
                quietly replace x = y / 3
                quietly _ctools_clock start
                if "`command'" == "native" quietly replace x = `expression' `qualifier'
                else quietly creplace x = `expression' `qualifier'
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
            if `rep' file write `results' "`n',`type',`layout',`case',`rep',`native_seconds',`candidate_seconds'" _n
        }
        di "NUMERIC_BENCH_OK rows=`n' type=`type' layout=`layout' case=`case'"
    }
}
}
}
file close `results'
di "CREPLACE_NUMERIC_BENCHMARK_OK"
