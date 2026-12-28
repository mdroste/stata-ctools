* Named benchmark workloads. All original sizes, seeds and timing checks are retained.
if "`__workload'" == "" {
    gettoken __workload 0 : 0
    macro shift
}

if "`__workload'" == "speed" {
/*******************************************************************************
 * Speed benchmarks comparing ctools commands vs Stata native equivalents
 * on synthetic data
 * Saves timestamped log to temp/ folder
 ******************************************************************************/

clear all
set more off

* Add build directory with ctools to adopath
capture adopath ++ "build"
capture adopath ++ "../build"
local candidate : environment CTOOLS_TEST_PLUGIN_DIR
if `"`candidate'"' != "" adopath ++ `"`candidate'"'


* Create timestamped log
local datetime : di %tcCCYY-NN-DD-HH-MM-SS clock("`c(current_date)' `c(current_time)'", "DMY hms")
local datetime = subinstr("`datetime'", " ", "", .)
capture mkdir "temp"
local logfile "temp/benchmark_speed_`datetime'.log"
capture log close speed
log using "`logfile'", replace text name(speed)


quietly {

noi di as text "Benchmark started: `c(current_date)' `c(current_time)'"
noi di as text "Log file: `logfile'"


*-------------------------------------------------------------------------------
* Create main test dataset (10 variables + outcome)
*-------------------------------------------------------------------------------


local N = 10000000
local G1 = 10000      
local G2 = 10000000   
noi di as text _n "Creating test data with N = `N' observations..."

set seed 510271
set obs `N'
forval i = 1/4 {
    gen double x`i' = rnormal()
    gen long g`i' = ceil(runiform()*`G1')
}
gen str6 s1 = "A1B2C3"
replace s1 = char(runiformint(65,90)) + char(runiformint(48,57)) + char(runiformint(65,90)) + char(runiformint(65,90)) + char(runiformint(48,57)) + char(runiformint(65,90))
gen str6 s2 = "A1B2C3"
replace s2 = char(runiformint(65,90)) + char(runiformint(48,57)) + char(runiformint(65,90)) + char(runiformint(65,90)) + char(runiformint(48,57)) + char(runiformint(65,90))
gen double y = 1 + x1 + 2*x2 + 3*x3 + sin(g1) + cos(g2) + rnormal()
gen double y_count = ceil(exp(0.5 + 0.1*x1 + 0.05*x2 + 0.03*x3))

* Variables for encode/decode/destring benchmarks
gen str_cat = "category_" + string(ceil(runiform()*1000))
gen str_num = string(x1, "%9.3f")

compress
tempfile main
save `main', replace

* Merge dataset (m:1 on large int)
clear
set obs `G2'
gen long g1 = _n
gen double z1 = rnormal()
tempfile using1
save `using1', replace

noi di as text "Starting benchmarks..."

*===============================================================================
* SORT BENCHMARKS
*===============================================================================

noi di as text "  Running sort benchmarks"

* Sort on double
use `main', clear
timer clear
timer on 1
sort x1
timer off 1
quietly timer list 1
local t_sort_dbl = r(t1)
use `main', clear
timer clear
timer on 1
csort x1, verbose
timer off 1
quietly timer list 1
local t_csort_dbl = r(t1)

* Sort on long int
use `main', clear
timer clear
timer on 1
sort g1
timer off 1
quietly timer list 1
local t_sort_long = r(t1)
use `main', clear
timer clear
timer on 1
csort g1, verbose
timer off 1
quietly timer list 1
local t_csort_long = r(t1)

* Sort on string
use `main', clear
timer clear
timer on 1
sort s1
timer off 1
quietly timer list 1
local t_sort_str = r(t1)
use `main', clear
timer clear
timer on 1
csort s1, verbose
timer off 1
quietly timer list 1
local t_csort_str = r(t1)

* Sort on multiple keys
use `main', clear
timer clear
timer on 1
sort g1 g2 x1
timer off 1
quietly timer list 1
local t_sort_multi = r(t1)
use `main', clear
timer clear
timer on 1
csort g1 g2 x1, verbose
timer off 1
quietly timer list 1
local t_csort_multi = r(t1)

*===============================================================================
* MERGE BENCHMARKS
*===============================================================================

noi di as text "  Running merge benchmarks"

* m:1 merge on large int
use `main', clear
timer clear
timer on 1
merge m:1 g1 using `using1', nogen
timer off 1
quietly timer list 1
local t_merge = r(t1)
use `main', clear
timer clear
timer on 1
cmerge m:1 g1 using `using1', nogen verbose
timer off 1
quietly timer list 1
local t_cmerge = r(t1)

*===============================================================================
* REGRESSION BENCHMARKS
*===============================================================================

noi di as text "  Running reghdfe benchmarks"

* reghdfe vs creghdfe (1-way FE)
use `main', clear
timer clear
timer on 1
reghdfe y x1 x2 x3, absorb(g1)
timer off 1
quietly timer list 1
local t_reghdfe = r(t1)
timer clear
timer on 1
creghdfe y x1 x2 x3, absorb(g1) verbose
timer off 1
quietly timer list 1
local t_creghdfe = r(t1)

* reghdfe vs creghdfe (2-way FE)
use `main', clear
timer clear
timer on 1
reghdfe y x1 x2 x3, absorb(g1 g2)
timer off 1
quietly timer list 1
local t_reghdfe_2fe = r(t1)
timer clear
timer on 1
creghdfe y x1 x2 x3, absorb(g1 g2) verbose
timer off 1
quietly timer list 1
local t_creghdfe_2fe = r(t1)

noi di as text "  Running qreg benchmarks"

* qreg vs cqreg
use `main', clear
timer clear
timer on 1
qreg y x1 x2 x3
timer off 1
quietly timer list 1
local t_qreg = r(t1)
timer clear
timer on 1
cqreg y x1 x2 x3, verbose
timer off 1
quietly timer list 1
local t_cqreg = r(t1)

noi di as text "  Running ivreghdfe benchmarks"

* ivreghdfe vs civreghdfe (1-way FE)
use `main', clear
timer clear
timer on 1
ivreghdfe y (x1=x4) x2 x3, absorb(g1)
timer off 1
quietly timer list 1
local t_ivreghdfe = r(t1)
timer clear
timer on 1
civreghdfe y (x1=x4) x2 x3, absorb(g1) verbose
timer off 1
quietly timer list 1
local t_civreghdfe = r(t1)

* ivreghdfe vs civreghdfe (2-way FE)
use `main', clear
timer clear
timer on 1
ivreghdfe y (x1=x4) x2 x3, absorb(g1 g2)
timer off 1
quietly timer list 1
local t_ivreghdfe_2fe = r(t1)
timer clear
timer on 1
civreghdfe y (x1=x4) x2 x3, absorb(g1 g2) verbose
timer off 1
quietly timer list 1
local t_civreghdfe_2fe = r(t1)

*===============================================================================
* PPML BENCHMARKS
*===============================================================================

noi di as text "  Running ppmlhdfe benchmarks"

capture which ppmlhdfe
local ppmlhdfe_installed = (_rc == 0)

* ppmlhdfe vs cppmlhdfe (1-way FE)
if `ppmlhdfe_installed' {
    use `main', clear
    timer clear
    timer on 1
    ppmlhdfe y_count x1 x2 x3, absorb(g1)
    timer off 1
    quietly timer list 1
    local t_ppmlhdfe = r(t1)
}
else {
    noi di as text "    (ppmlhdfe not installed - skipping Stata comparison)"
    local t_ppmlhdfe = .
}
use `main', clear
timer clear
timer on 1
cppmlhdfe y_count x1 x2 x3, absorb(g1) verbose
timer off 1
quietly timer list 1
local t_cppmlhdfe = r(t1)

* ppmlhdfe vs cppmlhdfe (2-way FE)
if `ppmlhdfe_installed' {
    use `main', clear
    timer clear
    timer on 1
    ppmlhdfe y_count x1 x2 x3, absorb(g1 g2)
    timer off 1
    quietly timer list 1
    local t_ppmlhdfe_2fe = r(t1)
}
else {
    local t_ppmlhdfe_2fe = .
}
use `main', clear
timer clear
timer on 1
cppmlhdfe y_count x1 x2 x3, absorb(g1 g2) verbose
timer off 1
quietly timer list 1
local t_cppmlhdfe_2fe = r(t1)

*===============================================================================
* BINSCATTER BENCHMARKS
*===============================================================================

noi di as text "  Running binscatter benchmarks"

capture which binsreg
local binsreg_installed = (_rc == 0)

use `main', clear
timer clear
timer on 1
binscatter y x1, nquantiles(20)
timer off 1
quietly timer list 1
local t_binscatter = r(t1)
timer clear
timer on 1
cbinscatter y x1, nquantiles(20) nograph verbose
timer off 1
quietly timer list 1
local t_cbinscatter = r(t1)

if `binsreg_installed' {
    use `main', clear
    timer clear
    timer on 1
    binsreg y x1, nbins(20)
    timer off 1
    quietly timer list 1
    local t_binsreg = r(t1)
}
else {
    noi di as text "    (binsreg not installed - skipping binsreg comparison)"
    local t_binsreg = .
}

* With controls and absorb
use `main', clear
timer clear
timer on 1
binscatter y x1, controls(x2 x3) absorb(g1) nquantiles(20)
timer off 1
quietly timer list 1
local t_binscatter2 = r(t1)
timer clear
timer on 1
cbinscatter y x1, controls(x2 x3) absorb(g1) nquantiles(20) nograph verbose
timer off 1
quietly timer list 1
local t_cbinscatter2 = r(t1)

if `binsreg_installed' {
    use `main', clear
    timer clear
    timer on 1
    binsreg y x1 x2 x3, nbins(20) absorb(g1)
    timer off 1
    quietly timer list 1
    local t_binsreg2 = r(t1)
}
else {
    local t_binsreg2 = .
}

*===============================================================================
* IMPORT/EXPORT BENCHMARKS
*===============================================================================

noi di as text "  Running import/export benchmarks"

* Export (1M rows subset)
use `main', clear
tempfile exp_stata exp_ctools
timer clear
timer on 1
export delimited using "`exp_stata'.csv", replace
timer off 1
quietly timer list 1
local t_export = r(t1)
timer clear
timer on 1
cexport delimited using "`exp_ctools'.csv", replace verbose
timer off 1
quietly timer list 1
local t_cexport = r(t1)

* Import
timer clear
timer on 1
import delimited using "`exp_stata'.csv", clear
timer off 1
quietly timer list 1
local t_import = r(t1)

timer clear
timer on 1
cimport delimited using "`exp_stata'.csv", clear verbose
timer off 1
quietly timer list 1
local t_cimport = r(t1)

*===============================================================================
* EXCEL IMPORT/EXPORT BENCHMARKS
*===============================================================================

noi di as text "  Running Excel import/export benchmarks"

* xlsx has a 1,048,576 row limit per sheet
local N_excel = min(`N', 1000000)

* Export Excel - Stata
use `main' in 1/`N_excel', clear
tempfile exp_xlsx_stata exp_xlsx_ctools
timer clear
timer on 1
export excel using "`exp_xlsx_stata'.xlsx", firstrow(variables) replace
timer off 1
quietly timer list 1
local t_export_xl = r(t1)

* Export Excel - ctools
use `main' in 1/`N_excel', clear
timer clear
timer on 1
cexport excel using "`exp_xlsx_ctools'.xlsx", replace verbose
timer off 1
quietly timer list 1
local t_cexport_xl = r(t1)

* Import Excel - Stata
timer clear
timer on 1
import excel using "`exp_xlsx_stata'.xlsx", firstrow clear
timer off 1
quietly timer list 1
local t_import_xl = r(t1)

* Import Excel - ctools
timer clear
timer on 1
cimport excel using "`exp_xlsx_stata'.xlsx", firstrow clear verbose
timer off 1
quietly timer list 1
local t_cimport_xl = r(t1)

*===============================================================================
* DECODE BENCHMARKS
*===============================================================================

noi di as text "  Running decode benchmarks"

* First encode str_cat to get a labeled numeric variable
use `main', clear
encode str_cat, gen(cat_encoded)
tempfile encoded
save `encoded', replace

* Stata decode
timer clear
timer on 1
decode cat_encoded, gen(decoded_stata)
timer off 1
quietly timer list 1
local t_decode = r(t1)

* ctools cdecode
use `encoded', clear
timer clear
timer on 1
cdecode cat_encoded, gen(decoded_ctools) verbose
timer off 1
quietly timer list 1
local t_cdecode = r(t1)

*===============================================================================
* ENCODE BENCHMARKS
*===============================================================================

noi di as text "  Running encode benchmarks"

use `main', clear
timer clear
timer on 1
encode str_cat, gen(encoded_stata)
timer off 1
quietly timer list 1
local t_encode = r(t1)

use `main', clear
timer clear
timer on 1
cencode str_cat, gen(encoded_ctools) verbose
timer off 1
quietly timer list 1
local t_cencode = r(t1)

*===============================================================================
* DESTRING BENCHMARKS
*===============================================================================

noi di as text "  Running destring benchmarks"

use `main', clear
timer clear
timer on 1
destring str_num, gen(num_stata)
timer off 1
quietly timer list 1
local t_destring = r(t1)

use `main', clear
timer clear
timer on 1
cdestring str_num, gen(num_ctools) verbose
timer off 1
quietly timer list 1
local t_cdestring = r(t1)

*===============================================================================
* WINSOR BENCHMARKS
*===============================================================================

noi di as text "  Running winsor benchmarks"

use `main', clear
timer clear
timer on 1
winsor2 x1 x2 x3 x4, cuts(1 99) replace
timer off 1
quietly timer list 1
local t_winsor = r(t1)

use `main', clear
timer clear
timer on 1
cwinsor x1 x2 x3 x4, cuts(1 99) replace verbose
timer off 1
quietly timer list 1
local t_cwinsor = r(t1)

capture which gtools
local gtools_installed = (_rc == 0)

if `gtools_installed' {
    use `main', clear
    timer clear
    timer on 1
    gstats winsor x1 x2 x3 x4, cuts(1 99) replace
    timer off 1
    quietly timer list 1
    local t_gwinsor = r(t1)
}
else {
    noi di as text "    (gtools not installed - skipping gstats winsor comparison)"
    local t_gwinsor = .
}

*===============================================================================
* SAMPLE BENCHMARKS
*===============================================================================

noi di as text "  Running sample benchmarks"

use `main', clear
set seed 12345
timer clear
timer on 1
sample 50
timer off 1
quietly timer list 1
local t_sample = r(t1)

use `main', clear
set seed 12345
timer clear
timer on 1
csample 50, verbose
timer off 1
quietly timer list 1
local t_csample = r(t1)

*===============================================================================
* BSAMPLE BENCHMARKS
*===============================================================================

noi di as text "  Running bsample benchmarks"

use `main', clear
set seed 12345
timer clear
timer on 1
bsample
timer off 1
quietly timer list 1
local t_bsample = r(t1)

use `main', clear
set seed 12345
timer clear
timer on 1
cbsample, verbose
timer off 1
quietly timer list 1
local t_cbsample = r(t1)

*===============================================================================
* RANGESTAT BENCHMARKS
*===============================================================================

noi di as text "  Running rangestat benchmarks"

capture which rangestat
local rangestat_installed = (_rc == 0)

if `rangestat_installed' {
    use `main', clear
    gen long obs = _n
    timer clear
    timer on 1
    rangestat (mean) rs_mean=x1, interval(obs -50 50)
    timer off 1
    quietly timer list 1
    local t_rangestat = r(t1)
}
else {
    noi di as text "    (rangestat not installed - skipping Stata comparison)"
    local t_rangestat = .
}

use `main', clear
gen long obs = _n
timer clear
timer on 1
crangestat (mean) cr_mean=x1, interval(obs -50 50) verbose
timer off 1
quietly timer list 1
local t_crangestat = r(t1)

* Path A: many small groups (cross-group parallelism)
* 10K groups × ~1000 obs each = ~10M. avg_group_size < 500? No, 1000 >= 500.
* Need avg < 500: use 50K groups × 200 obs = 10M, avg = 200.
if `rangestat_installed' {
    use `main', clear
    gen long grp = mod(_n - 1, 50000)
    gen long obs = ceil(_n / 50000)
    sort grp obs
    timer clear
    timer on 1
    rangestat (mean) rs_mean=x1, interval(obs -10 10) by(grp)
    timer off 1
    quietly timer list 1
    local t_rangestat_a = r(t1)
}
else {
    local t_rangestat_a = .
}

use `main', clear
gen long grp = mod(_n - 1, 50000)
gen long obs = ceil(_n / 50000)
sort grp obs
timer clear
timer on 1
crangestat (mean) cr_mean=x1, interval(obs -10 10) by(grp) verbose
timer off 1
quietly timer list 1
local t_crangestat_a = r(t1)

* Path C: excludeself (forces standard obs loop with parallel sliding window)
local N_pathc = 1000000
if `rangestat_installed' {
    use `main' in 1/`N_pathc', clear
    gen long obs = _n
    timer clear
    timer on 1
    rangestat (mean) rs_mean=x1, interval(obs -50 50) excludeself
    timer off 1
    quietly timer list 1
    local t_rangestat_c = r(t1)
}
else {
    local t_rangestat_c = .
}

use `main' in 1/`N_pathc', clear
gen long obs = _n
timer clear
timer on 1
crangestat (mean) cr_mean=x1, interval(obs -50 50) excludeself verbose
timer off 1
quietly timer list 1
local t_crangestat_c = r(t1)

*===============================================================================
* PSMATCH BENCHMARKS
*===============================================================================

noi di as text "  Running psmatch benchmarks"

capture which psmatch2
local psmatch2_installed = (_rc == 0)

local N_psm = 10000
clear
set obs `N_psm'
set seed 12345
gen x1 = rnormal()
gen x2 = rnormal()
gen treat = (0.3*x1 + 0.2*x2 + rnormal() > 0)
gen y = 2*treat + x1 + 0.5*x2 + rnormal()
tempfile psm_data
save `psm_data', replace

if `psmatch2_installed' {
    timer clear
    timer on 1
    psmatch2 treat x1 x2, outcome(y)
    timer off 1
    quietly timer list 1
    local t_psmatch = r(t1)
}
else {
    noi di as text "    (psmatch2 not installed - skipping Stata comparison)"
    local t_psmatch = .
}

use `psm_data', clear
timer clear
timer on 1
cpsmatch treat x1 x2, outcome(y) verbose
timer off 1
quietly timer list 1
local t_cpsmatch = r(t1)

*===============================================================================
* RESULTS SUMMARY
*===============================================================================

	
noi di as text _n "{hline 70}"
noi di as text "SPEED BENCHMARK RESULTS (seconds)"
noi di as text "{hline 70}"
noi di as text ""
noi di as text "Command                         Stata      ctools     Speedup"
noi di as text "{hline 70}"
noi di as text "SORT (N=`N'):"
noi di as text "  sort (double)             " %8.2f `t_sort_dbl' "    " %8.2f `t_csort_dbl' "    " %5.1f (`t_sort_dbl'/`t_csort_dbl') "x"
noi di as text "  sort (long)               " %8.2f `t_sort_long' "    " %8.2f `t_csort_long' "    " %5.1f (`t_sort_long'/`t_csort_long') "x"
noi di as text "  sort (string)             " %8.2f `t_sort_str' "    " %8.2f `t_csort_str' "    " %5.1f (`t_sort_str'/`t_csort_str') "x"
noi di as text "  sort (multi-key)          " %8.2f `t_sort_multi' "    " %8.2f `t_csort_multi' "    " %5.1f (`t_sort_multi'/`t_csort_multi') "x"
noi di as text ""
noi di as text "MERGE (N=`N', m:1):"
noi di as text "  merge m:1                 " %8.2f `t_merge' "    " %8.2f `t_cmerge' "    " %5.1f (`t_merge'/`t_cmerge') "x"
noi di as text ""
noi di as text "REGRESSION (N=`N'):"
noi di as text "  reghdfe (1-way FE)        " %8.2f `t_reghdfe' "    " %8.2f `t_creghdfe' "    " %5.1f (`t_reghdfe'/`t_creghdfe') "x"
noi di as text "  reghdfe (2-way FE)        " %8.2f `t_reghdfe_2fe' "    " %8.2f `t_creghdfe_2fe' "    " %5.1f (`t_reghdfe_2fe'/`t_creghdfe_2fe') "x"
noi di as text "  ivreghdfe (1-way FE)      " %8.2f `t_ivreghdfe' "    " %8.2f `t_civreghdfe' "    " %5.1f (`t_ivreghdfe'/`t_civreghdfe') "x"
noi di as text "  ivreghdfe (2-way FE)      " %8.2f `t_ivreghdfe_2fe' "    " %8.2f `t_civreghdfe_2fe' "    " %5.1f (`t_ivreghdfe_2fe'/`t_civreghdfe_2fe') "x"
noi di as text ""
noi di as text "PPML (N=`N'):"
if `t_ppmlhdfe' != . {
    noi di as text "  ppmlhdfe (1-way FE)       " %8.2f `t_ppmlhdfe' "    " %8.2f `t_cppmlhdfe' "    " %5.1f (`t_ppmlhdfe'/`t_cppmlhdfe') "x"
}
else {
    noi di as text "  ppmlhdfe (1-way FE)            N/A    " %8.2f `t_cppmlhdfe' "       N/A"
}
if `t_ppmlhdfe_2fe' != . {
    noi di as text "  ppmlhdfe (2-way FE)       " %8.2f `t_ppmlhdfe_2fe' "    " %8.2f `t_cppmlhdfe_2fe' "    " %5.1f (`t_ppmlhdfe_2fe'/`t_cppmlhdfe_2fe') "x"
}
else {
    noi di as text "  ppmlhdfe (2-way FE)            N/A    " %8.2f `t_cppmlhdfe_2fe' "       N/A"
}
noi di as text ""
noi di as text "QREG (N=`N'):"
noi di as text "  qreg                      " %8.2f `t_qreg' "    " %8.2f `t_cqreg' "    " %5.1f (`t_qreg'/`t_cqreg') "x"
noi di as text ""
noi di as text "BINSCATTER (N=`N', 20 bins):"
noi di as text "  binscatter                " %8.2f `t_binscatter' "    " %8.2f `t_cbinscatter' "    " %5.1f (`t_binscatter'/`t_cbinscatter') "x"
if `t_binsreg' != . {
    noi di as text "  binsreg                   " %8.2f `t_binsreg' "    " %8.2f `t_cbinscatter' "    " %5.1f (`t_binsreg'/`t_cbinscatter') "x"
}
else {
    noi di as text "  binsreg                        N/A    " %8.2f `t_cbinscatter' "       N/A"
}
noi di as text "  binscatter (controls+abs) " %8.2f `t_binscatter2' "    " %8.2f `t_cbinscatter2' "    " %5.1f (`t_binscatter2'/`t_cbinscatter2') "x"
if `t_binsreg2' != . {
    noi di as text "  binsreg (controls+abs)    " %8.2f `t_binsreg2' "    " %8.2f `t_cbinscatter2' "    " %5.1f (`t_binsreg2'/`t_cbinscatter2') "x"
}
else {
    noi di as text "  binsreg (controls+abs)         N/A    " %8.2f `t_cbinscatter2' "       N/A"
}
noi di as text ""
noi di as text "DECODE (N=`N'):"
noi di as text "  decode                    " %8.2f `t_decode' "    " %8.2f `t_cdecode' "    " %5.1f (`t_decode'/`t_cdecode') "x"
noi di as text ""
noi di as text "ENCODE (N=`N'):"
noi di as text "  encode                    " %8.2f `t_encode' "    " %8.2f `t_cencode' "    " %5.1f (`t_encode'/`t_cencode') "x"
noi di as text ""
noi di as text "DESTRING (N=`N'):"
noi di as text "  destring                  " %8.2f `t_destring' "    " %8.2f `t_cdestring' "    " %5.1f (`t_destring'/`t_cdestring') "x"
noi di as text ""
noi di as text "WINSOR (N=`N'):"
noi di as text "  winsor2                   " %8.2f `t_winsor' "    " %8.2f `t_cwinsor' "    " %5.1f (`t_winsor'/`t_cwinsor') "x"
if `t_gwinsor' != . {
    noi di as text "  gstats winsor             " %8.2f `t_gwinsor' "    " %8.2f `t_cwinsor' "    " %5.1f (`t_gwinsor'/`t_cwinsor') "x"
}
else {
    noi di as text "  gstats winsor                  N/A    " %8.2f `t_cwinsor' "       N/A"
}
noi di as text ""
noi di as text "IMPORT/EXPORT DELIMITED (N=`N'):"
noi di as text "  export delimited          " %8.2f `t_export' "    " %8.2f `t_cexport' "    " %5.1f (`t_export'/`t_cexport') "x"
noi di as text "  import delimited          " %8.2f `t_import' "    " %8.2f `t_cimport' "    " %5.1f (`t_import'/`t_cimport') "x"
noi di as text ""
noi di as text "IMPORT/EXPORT EXCEL (N=`N_excel'):"
noi di as text "  export excel              " %8.2f `t_export_xl' "    " %8.2f `t_cexport_xl' "    " %5.1f (`t_export_xl'/`t_cexport_xl') "x"
noi di as text "  import excel              " %8.2f `t_import_xl' "    " %8.2f `t_cimport_xl' "    " %5.1f (`t_import_xl'/`t_cimport_xl') "x"
noi di as text ""
noi di as text "SAMPLE (N=`N'):"
noi di as text "  sample (50%)              " %8.2f `t_sample' "    " %8.2f `t_csample' "    " %5.1f (`t_sample'/`t_csample') "x"
noi di as text ""
noi di as text "BSAMPLE (N=`N'):"
noi di as text "  bsample                   " %8.2f `t_bsample' "    " %8.2f `t_cbsample' "    " %5.1f (`t_bsample'/`t_cbsample') "x"
noi di as text ""
noi di as text "RANGESTAT (N=`N'):"
if `t_rangestat' != . {
    noi di as text "  Path B (mean)             " %8.2f `t_rangestat' "    " %8.2f `t_crangestat' "    " %5.1f (`t_rangestat'/`t_crangestat') "x"
}
else {
    noi di as text "  Path B (mean)                  N/A    " %8.2f `t_crangestat' "       N/A"
}
if `t_rangestat_a' != . {
    noi di as text "  Path A (by 50K groups)    " %8.2f `t_rangestat_a' "    " %8.2f `t_crangestat_a' "    " %5.1f (`t_rangestat_a'/`t_crangestat_a') "x"
}
else {
    noi di as text "  Path A (by 50K groups)         N/A    " %8.2f `t_crangestat_a' "       N/A"
}
noi di as text "RANGESTAT (N=`N_pathc'):"
if `t_rangestat_c' != . {
    noi di as text "  Path C (excludeself)      " %8.2f `t_rangestat_c' "    " %8.2f `t_crangestat_c' "    " %5.1f (`t_rangestat_c'/`t_crangestat_c') "x"
}
else {
    noi di as text "  Path C (excludeself)           N/A    " %8.2f `t_crangestat_c' "       N/A"
}
noi di as text ""
noi di as text "PSMATCH (N=`N_psm'):"
if `t_psmatch' != . {
    noi di as text "  psmatch2 (NN)             " %8.2f `t_psmatch' "    " %8.2f `t_cpsmatch' "    " %5.1f (`t_psmatch'/`t_cpsmatch') "x"
}
else {
    noi di as text "  cpsmatch (NN)                  N/A    " %8.2f `t_cpsmatch' "       N/A"
}
noi di as text "{hline 70}"

* Reuse the checked README comparisons for commands outside the dataset
* above, including cregress (creg), csummarize and the other estimators.
* Keep the smaller fuzzy-linkage datasets in cfuzzyjoin.do.
local extra "append joinby rangejoin reshape_wide reshape_long collapse_mean statsby egen_mean"
local extra "`extra' cgenerate replace tsfill csummarize distinct ineqdeco ineqdec0 ipolate cipolate split"
local extra "`extra' geonear geodist cregress logit probit hdfe csql"
noi do benchmarks/readme_benchmarks.do sizes(1000000) pairs(`extra') output(temp/speed_`datetime')

noi di as text _n "Benchmark completed: `c(current_date)' `c(current_time)'"
log close speed
noi di as text "Log saved to: `logfile'"

}
exit
}

if "`__workload'" == "speed_synthetic" {
*===============================================================================
* FILE: speed benchmark
*===============================================================================


timer clear
clear all
adopath ++ "build"
local candidate : environment CTOOLS_TEST_PLUGIN_DIR
if `"`candidate'"' != "" adopath ++ `"`candidate'"'

sysuse auto
csort price

local N 25000000
local G1 10000
local G2 10000000

local N 250000
local G1 10000
local G2 10000


*-------------------------------------------------------------------------------
* Create test datasets
*-------------------------------------------------------------------------------

* Main 25M obs test dataset
set seed 901613
clear
set obs `N'
forval i=1/4 {
	gen float`i' = rnormal()
	gen int`i' = ceil(runiform()*`G1')
	gen bigint`i' = ceil(runiform()*`G2')
}
gen string1 = char(runiformint(65,90)) +  string(runiformint(0,9)) + char(runiformint(65,90)) + char(runiformint(65,90)) + string(runiformint(0,9)) + char(runiformint(65,90))
gen string2 = char(runiformint(65,90)) +  string(runiformint(0,9)) + char(runiformint(65,90)) + char(runiformint(65,90)) + string(runiformint(0,9)) + char(runiformint(65,90))
gen y = 1 + float1 + 2*float2 + 3*float3 + sin(int1) + cos(int2) + rnormal()
tempfile main big small
save `main'

* Auxiliary dataset for merging on big ints
clear
set obs `G2'
gen bigint1 = _n
gen z1 = rnormal()
save `big'

* Auxiliary dataset for merging on small ints
clear
set obs `G1'
gen int1 = _n
gen z2 = rnormal()
save `small'


*-------------------------------------------------------------------------------
* Sort benchmarks
*-------------------------------------------------------------------------------

use `main', clear

* Sort on float
timer on 1
sort float1
timer off 1
timer on 2
csort float2
timer off 2

* Sort on small int1
timer on 3
sort int1
timer off 3
timer on 4
csort int2
timer off 4

* Sort on big int1
timer on 5
sort bigint1
timer off 5
timer on 6
csort bigint2
timer off 6

* Sort on string
timer on 7
sort string1
timer off 7
timer on 8
csort string2
timer off 8

*-------------------------------------------------------------------------------
* Binscatter benchmarks
*-------------------------------------------------------------------------------

* Simple binscatter
timer on 9
binscatter y float1
timer off 9
timer on 10
cbinscatter y float1
timer off 10

* Absorbing binscatter
timer on 11
binscatter y float1, controls(float2 float3) absorb(int1)
timer off 11
timer on 12
cbinscatter y float1, controls(float2 float3) absorb(int1)
timer off 12


*-------------------------------------------------------------------------------
* reghdfe benchmarks
*-------------------------------------------------------------------------------

* basic reghdfe
timer on 13
reghdfe y float1 float2 float3, absorb(int1 int2)
timer off 13
timer on 14
creghdfe y float1 float2 float3, absorb(int1 int2)
timer off 14

* basic ivreghdfe
timer on 15
ivreghdfe y (float1=float4) float2 float3, absorb(int1 int2)
timer off 15
timer on 16
civreghdfe y (float1=float4) float2 float3, absorb(int1 int2)
timer off 16

*-------------------------------------------------------------------------------
* merge benchmarks
*-------------------------------------------------------------------------------

* m:1 big int merge
use `main', clear
timer on 17
merge m:1 bigint1 using `big'
timer off 17
use `main', clear
timer on 18
cmerge m:1 bigint1 using `big'
timer off 18

timer list
exit
}

di as error "Unknown workload: `__workload'"
exit 198
