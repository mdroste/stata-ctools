* Run from the repository root: do benchmarks/csummarize.do
* Optional arguments: output CSV, quoted sizes, repetitions, ctools threads,
* build directory, quoted cases.
* Times summarize and csummarize, alternating AB/BA, on 20 variables of mixed
* types. Both run quietly, so the timings hold parsing, computation and r()
* but no display; case shown displays both. Making the data and the comparison
* of r(), which must have the same bits, are not timed. Prints the median of
* each case and writes every timing to the CSV.
args output sizes reps workers builddir cases
if `"`output'"' == "" local output "temp/csummarize/timings.csv"
if `"`sizes'"' == "" local sizes "1000 10000 100000 1000000"
if "`reps'" == "" local reps 5
if "`workers'" == "" local workers 0
if `"`builddir'"' == "" local builddir "build"
if `"`cases'"' == "" local cases "one five all byte meanonly if if_string in aweight fweight detail detail5 detail_byte detail_aweight by by_detail shown"
capture mkdir "temp"
capture mkdir "temp/csummarize"
adopath ++ "src/ado"
adopath ++ `"`builddir'"'
set more off
set seed 173902
if `workers' quietly ctools, threads(`workers')
di "BENCH_ENV Stata=`c(stata_version)' Stata_processors=`c(processors)' ctools_threads=`workers'"
capture mata: mata drop _csb_median()
mata:
real scalar _csb_median(string scalar t)
{
    real colvector x
    x = sort(strtoreal(tokens(t))', 1)
    return((x[floor((rows(x) + 1) / 2)] + x[ceil((rows(x) + 1) / 2)]) / 2)
}
end
tempname results
file open `results' using `"`output'"', write text replace
file write `results' "rows,case,rep,summarize_seconds,csummarize_seconds" _n

foreach n of local sizes {
    clear
    quietly set obs `n'
    quietly gen long id = _n
    quietly gen byte group = mod(id, 50)
    quietly gen double x1 = rnormal()
    quietly gen float x2 = rnormal()
    quietly gen double x3 = cond(runiform() < .1, ., rnormal())
    quietly gen byte flag = runiform() < .3
    quietly gen int count = floor(runiform() * 400)
    quietly gen double w = runiform()
    quietly gen byte freq = ceil(runiform() * 5)
    quietly gen str8 region = cond(mod(id, 3), "North", "South")
    forvalues j = 1/10 {
        quietly gen double v`j' = runiform()
    }
    sort group id
    * Warm-up: programs compiled, plugin loaded, threads started
    quietly csummarize x1, detail
    quietly summarize x1, detail
    foreach case of local cases {
        local prefix
        local stmt "x1"
        if "`case'" == "five" local stmt "x1 x2 x3 flag count"
        if "`case'" == "all" local stmt ""
        if "`case'" == "byte" local stmt "flag"
        if "`case'" == "meanonly" local stmt "x1, meanonly"
        if "`case'" == "if" local stmt "x1 if x2 > 0"
        if "`case'" == "if_string" local stmt `"x1 if region == "North""'
        if "`case'" == "in" local stmt "x1 in 1/`=ceil(`n' / 2)'"
        if "`case'" == "aweight" local stmt "x1 [aw=w]"
        if "`case'" == "fweight" local stmt "x1 [fw=freq]"
        if "`case'" == "detail" local stmt "x1, detail"
        if "`case'" == "detail5" local stmt "x1 x2 x3 flag count, detail"
        if "`case'" == "detail_byte" local stmt "flag, detail"
        if "`case'" == "detail_aweight" local stmt "x1 [aw=w], detail"
        if inlist("`case'", "by", "by_detail") local prefix "by group:"
        if "`case'" == "by_detail" local stmt "x1, detail"
        if "`case'" == "shown" local stmt "x1 x2 x3 flag count"
        local loud = cond("`case'" == "shown", "noisily", "quietly")
        local ts
        local tc
        forvalues rep = 1/`reps' {
            local order = cond(mod(`rep', 2), "s c", "c s")
            foreach m of local order {
                local cmd = cond("`m'" == "s", "summarize", "csummarize")
                quietly _ctools_clock t0
                `loud' `prefix' `cmd' `stmt'
                quietly _ctools_clock t1
                local t`m' `t`m'' `=`t1' - `t0''
                local s_`m' = `t1' - `t0'
                local bits_`m'
                foreach s in N sum_w mean Var sd skewness kurtosis sum min max p1 p5 p10 p25 ///
                    p50 p75 p90 p95 p99 {
                    local bits_`m' `bits_`m'' `=string(r(`s'), "%21x")'
                }
            }
            if "`bits_s'" != "`bits_c'" {
                di as error "MISMATCH rows=`n' case=`case'"
                exit 9
            }
            file write `results' "`n',`case',`rep',`s_s',`s_c'" _n
        }
        mata: st_local("ms", strofreal(_csb_median(st_local("ts"))))
        mata: st_local("mc", strofreal(_csb_median(st_local("tc"))))
        di "BENCH rows=`n' case=`case' summarize=" %9.6f `ms' " csummarize=" %9.6f `mc' ///
            " speedup=" %6.2f `ms' / `mc'
    }
}
file close `results'
