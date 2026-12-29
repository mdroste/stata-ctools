* Run from the repository root: do benchmarks/cgenerate.do
* Optional arguments: output CSV, quoted sizes, repetitions, ctools threads,
* build directory, quoted cases, route (c: skip the size crossover, as
* CTOOLS_cgenerate_route c does, to measure it), math mode (exact: as
* ctools, exact(on); the default is cgenerate's fast mode).
* Times generate and cgenerate, alternating AB/BA, on 20 variables of mixed
* types (the README profile's layout). Timings include ado dispatch, parsing,
* variable creation, evaluation and writes; making the data, dropping the
* new variable and the comparison (type, format and values: exact, or in
* fast mode within 4e-15 of generate's, which covers the cases' sums of
* function values) are not timed. Both commands of a pair start from one RNG state, so random draws
* compare too. Case esample repeats the arithmetic case after a regression and
* a variable created since, which Stata keeps behind its hidden e(sample)
* variable. Prints the median of each case and writes every timing to the
* CSV. Request sum_if and by_sum_if in cases to time selected running sums.
* in_one, in_short and in_mid select 1, 1,000 and 10,000 rows.
* Additional draw cases are runiform_ab, rexponential, rlogistic, rlogistic_ms,
* runiform_if, runiform_sparse, rnormal_if, rexponential_if, runiform_var,
* rnormal_var and rexponential_var. Check the final RNG state outside timing.
args output sizes reps workers builddir cases route mode
if `"`output'"' == "" local output "temp/cgenerate/timings.csv"
if `"`sizes'"' == "" local sizes "100000 1000000"
if "`reps'" == "" local reps 7
if "`workers'" == "" local workers 0
if `"`builddir'"' == "" local builddir "build"
if `"`cases'"' == "" local cases "arithmetic if float function byte integer in lag sum by_n by_N by_lag by_sum string string_fn string_test string_var string_num sin exp atan atan2 invlogit math5 runiform rnormal rnormal_ms runiformint esample"
capture mkdir "temp"
capture mkdir "temp/cgenerate"
adopath ++ "src/ado"
adopath ++ `"`builddir'"'
set more off
set seed 173902
if `workers' quietly ctools, threads(`workers')
if "`route'" == "c" global CTOOLS_cgenerate_route c
global CTOOLS_EXACT = cond("`mode'" == "exact", "on", "")
di "BENCH_ENV Stata=`c(stata_version)' Stata_processors=`c(processors)' ctools_threads=`workers' route=`route' math=`=cond("`mode'" == "exact", "exact", "fast")'"
capture mata: mata drop _cgb_median()
mata:
real scalar _cgb_median(string scalar t)
{
    real colvector x
    x = sort(strtoreal(tokens(t))', 1)
    return((x[floor((rows(x) + 1) / 2)] + x[ceil((rows(x) + 1) / 2)]) / 2)
}
end
tempname results
file open `results' using `"`output'"', write text replace
file write `results' "rows,case,rep,generate_seconds,cgenerate_seconds" _n

foreach n of local sizes {
    clear
    quietly set obs `n'
    quietly gen long id = _n
    quietly gen long firm = mod(id - 1, max(floor(`n' / 200), 1)) + 1
    quietly gen int month = floor((id - 1) / max(floor(`n' / 200), 1))
    quietly gen double x1 = rnormal()
    quietly gen float x2 = rnormal()
    quietly gen float x3 = rnormal()
    quietly gen double y = cond(runiform() < .1, ., rnormal())
    quietly gen byte category = mod(id, 4) + 1
    quietly gen str8 region = cond(category == 1, "North", cond(category == 2, "South", ///
        cond(category == 3, "East", "West")))
    quietly gen str8 sector = "S" + string(mod(id * 73, 1000), "%04.0f")
    quietly gen str40 code = region + "|" + sector + "|" + string(mod(id * 37, 1000000) / 100, "%12.2f")
    forvalues j = 1/9 {
        quietly gen double v`j' = runiform()
    }
    sort firm id
    * Warm-up: programs compiled, plugin loaded, threads started, and room
    * made for the two new variables each repetition keeps at once.
    global CTOOLS_cgenerate_route c
    quietly cgenerate double warm1 = x1 * 2
    quietly generate double warm2 = x1 * 2
    drop warm1 warm2
    global CTOOLS_cgenerate_route
    if "`route'" == "c" global CTOOLS_cgenerate_route c
    foreach case of local cases {
        local prefix
        local stmt "double r = x1 * 2 + 1"
        if "`case'" == "if" local stmt "double r = sqrt(abs(x1)) if x2 > 0"
        if "`case'" == "float" local stmt "r = x2 * 1.1"
        if "`case'" == "function" local stmt "double r = round(ln(abs(x1) + 1), .001)"
        if "`case'" == "byte" local stmt "byte r = x1 > 0 & x2 < 0"
        if "`case'" == "integer" local stmt "long r = id * 2 + month"
        if "`case'" == "in" local stmt "double r = x1 + y in 1/`=floor(`n' / 2)'"
        if "`case'" == "in_one" local stmt "double r = x1 + y in l"
        if "`case'" == "in_short" local stmt "double r = x1 + y in 1/`=min(`n', 1000)'"
        if "`case'" == "in_mid" local stmt "double r = x1 + y in `=max(1,`n'-9999)'/l"
        if "`case'" == "lag" local stmt "double r = x1 - x1[_n-1]"
        if "`case'" == "sum" local stmt "double r = sum(y)"
        if inlist("`case'", "sum_if", "by_sum_if") local stmt "double r = sum(y) if x2 > 0"
        if inlist("`case'", "by_n", "by_N", "by_lag", "by_sum", "by_sum_if") local prefix "by firm:"
        if "`case'" == "by_n" local stmt "long r = _n"
        if "`case'" == "by_N" local stmt "r = _N"
        if "`case'" == "by_lag" local stmt "double r = x1 - x1[_n-1]"
        if "`case'" == "by_sum" local stmt "double r = sum(y)"
        if "`case'" == "string" local stmt `"r = region + "-" + sector"'
        if "`case'" == "string_fn" local stmt "r = upper(substr(code, 1, 5))"
        if "`case'" == "string_test" local stmt `"byte r = region == "North" | strpos(code, "S01") > 0"'
        if "`case'" == "string_var" local stmt "r = upper(region)"
        if "`case'" == "string_num" local stmt `"r = region == "North""'
        if "`case'" == "sin" local stmt "double r = sin(x1)"
        if "`case'" == "exp" local stmt "double r = exp(x1)"
        if "`case'" == "atan" local stmt "double r = atan(x1)"
        if "`case'" == "atan2" local stmt "double r = atan2(x1, x2)"
        if "`case'" == "invlogit" local stmt "double r = invlogit(x1)"
        if "`case'" == "math5" local stmt "double r = exp(x1) + ln(v1 + 1) + abs(atan(x1)) + cos(x2) * sin(v1) + 1"
        if "`case'" == "runiform" local stmt "double r = runiform()"
        if "`case'" == "runiform_ab" local stmt "double r = runiform(-3, 7.5)"
        if "`case'" == "rexponential" local stmt "double r = rexponential(2)"
        if "`case'" == "rlogistic" local stmt "double r = rlogistic()"
        if "`case'" == "rlogistic_ms" local stmt "double r = rlogistic(2, 3)"
        if "`case'" == "rnormal" local stmt "double r = rnormal()"
        if "`case'" == "rnormal_ms" local stmt "double r = rnormal(2, 3)"
        if "`case'" == "runiformint" local stmt "double r = runiformint(1, 6)"
        if "`case'" == "runiform_if" local stmt "double r = runiform() if x2 > 0"
        if "`case'" == "runiform_sparse" local stmt "double r = runiform() if x2 > 2"
        if "`case'" == "rnormal_if" local stmt "double r = rnormal() if x2 > 0"
        if "`case'" == "rexponential_if" local stmt "double r = rexponential(3) if x2 > 0"
        if "`case'" == "runiform_var" local stmt "double r = runiform(x1, x1 + 2)"
        if "`case'" == "rnormal_var" local stmt "double r = rnormal(x1, 1)"
        if "`case'" == "rexponential_var" local stmt "double r = rexponential(v1)"
        local tg
        local tc
        forvalues rep = 1/`reps' {
            local order = cond(mod(`rep', 2), "g c", "c g")
            local rngstate `c(rngstate)'
            if "`case'" == "esample" {
                quietly regress x1 x2
                quietly generate byte later = 1
            }
            foreach m of local order {
                local cmd = cond("`m'" == "g", "generate", "cgenerate")
                quietly set rngstate `rngstate'
                quietly _ctools_clock t0
                quietly `prefix' `cmd' `stmt'
                quietly _ctools_clock t1
                if substr("`case'", 1, 1) == "r" local end_`m' = c(rngstate)
                local t`m' `t`m'' `=`t1' - `t0''
                local s_`m' = `t1' - `t0'
                if "`m'" == "`: word 1 of `order''" rename r reference
                else {
                    capture confirm string variable r
                    if !_rc capture assert r == reference
                    else capture assert r == reference | ("`mode'" != "exact" & ///
                        r < . & reference < . & abs(r - reference) <= 4e-15 * abs(reference))
                    local ok = !_rc
                    capture assert "`: type r'" == "`: type reference'" & ///
                        "`: format r'" == "`: format reference'"
                    if _rc | !`ok' {
                        di as error "MISMATCH rows=`n' case=`case'"
                        exit 9
                    }
                    drop r reference
                }
            }
            if substr("`case'", 1, 1) == "r" assert "`end_c'" == "`end_g'"
            file write `results' "`n',`case',`rep',`s_g',`s_c'" _n
            if "`case'" == "esample" {
                drop later
                ereturn clear
            }
        }
        mata: st_local("mg", strofreal(_cgb_median(st_local("tg"))))
        mata: st_local("mc", strofreal(_cgb_median(st_local("tc"))))
        di "BENCH rows=`n' case=`case' generate=" %9.6f `mg' " cgenerate=" %9.6f `mc' ///
            " speedup=" %6.2f `mg' / `mc'
    }
}
file close `results'
global CTOOLS_cgenerate_route
global CTOOLS_EXACT
