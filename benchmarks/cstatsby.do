* Grouped workloads outside the README profile. Run from the project root.
* do benchmarks/cstatsby.do [candidate_directory] [repetitions] [observations]
* A candidate directory can hold a plugin and/or an ado to override build/.
clear all
set more off
args candidate reps n
if "`reps'" == "" local reps 5
if "`n'" == "" local n 200000
adopath ++ "src/ado"
adopath ++ "build"
if `"`candidate'"' != "" adopath ++ `"`candidate'"'
which cstatsby
ctools, version
set seed 95183
set sortseed 95183

program define timecase
    gettoken name 0 : 0
    gettoken reps 0 : 0
    forvalues i = 0/`reps' {
        preserve
        quietly _ctools_clock start
        quietly cstatsby `0'
        quietly _ctools_clock stop
        if `i' display "TIME `name' `i' " %12.9f (`stop' - `start')
        else {
            quietly _datasignature
            display "CHECK `name' `r(datasignature)'"
        }
        restore
    }
end

quietly {
    set obs `n'
    generate long id = _n
    generate int g = floor(100*runiform()) + 1
    generate byte few = mod(g, 4)
    generate long firm = mod(id, ceil(_N/200))
    generate double x = rnormal()
    generate double z = rnormal()
    generate double y = 1 + x - .3*z + rnormal()
    generate double w = .2 + runiform()
    generate int f = 1 + mod(id, 5)
    generate double m = cond(mod(id, 11), y, .)
    forvalues i = 1/8 {
        generate double extra`i' = rnormal()
    }
    generate str12 sector = string(g)
    generate str40 code = "industry " + sector + " " + string(id)
}

local ci r(mean) r(lb) r(ub)
local pct r(p10) r(p50) r(p90)
timecase ci `reps' `ci', by(g) clear nodots : ci means y
timecase ci_many `reps' `ci', by(firm) clear nodots : ci means m
timecase ci_aw `reps' , by(g) clear nodots : ci means m [aw=w], level(90)
timecase expr `reps' d=(r(max)-r(min)) se=(r(sd)/sqrt(r(N))), by(g) clear nodots : summarize y
timecase mean_aw `reps' _b _se, by(g) clear nodots : mean m x [aw=w]
timecase mean `reps' _b, by(g) clear nodots : mean m x z
timecase robust `reps' _b _se e(N), by(g) clear nodots : regress y x z, vce(robust)
timecase corr `reps' r(rho), by(g) clear nodots : correlate y x
timecase sum `reps' , by(g) clear nodots : summarize y
timecase sum_few `reps' , by(few) clear nodots : summarize y
timecase pct_aw `reps' `pct', by(g) clear nodots : summarize m [aw=w], detail
timecase pct_fw `reps' `pct', by(few) clear nodots : summarize m [fw=f], detail
timecase reg `reps' _b _se, by(g) clear nodots : regress y x z
timecase reg_few `reps' _b _se, by(few) clear nodots : regress y x z
timecase reg_many `reps' _b _se, by(firm) clear nodots : regress y x z
timecase reg_aw `reps' _b _se, by(g) clear nodots : regress y x z [aw=w]
display "CSTATSBY_COMPLETE"
exit, clear
