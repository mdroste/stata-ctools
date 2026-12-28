* Named benchmark workloads. All original sizes, seeds and timing checks are retained.
if "`__workload'" == "" {
    gettoken __workload 0 : 0
    macro shift
}

if "`__workload'" == "profile_readme" {
* One-shot README profiler. Run from the repository root; see docs/performance/README.md.
* Arguments: output directory, quoted observation counts, Stata/MP processors,
* quoted subset of pairs (default all). ctools commands take no threads()
* option, so they use the ctools default.
* A pair is one Stata command and the ctools command that replaces it, named by
* the Stata command. A ctools command with several Stata counterparts has one
* pair for each (cbinscatter: binscatter, binscatter2, binsreg; creghdfe:
* reghdfe, fereg, xhdfe; cppmlhdfe: ppmlhdfe, feppml; cwinsor: winsor, winsor2;
* cineq: ineqdeco, ineqdec0; cregress: regress, areg), and each pair times the
* ctools command again.
* fereg and xhdfe run every reghdfe case, and feppml every ppmlhdfe case.
* binscatter2 and binsreg run every absorbed case (binscatter absorbs one variable only).
* A pair named <command>_<case> is another workload for the same two commands
* (other options, formats or data shapes); it is listed under <command>.
* Every pair's Stata and ctools names go to pairs.csv in the output folder.
args outdir sizes threads pairs
clear all
set more off
set linesize 255
set graphics off
if `"`outdir'"' == "" local outdir "docs/benchmarks/readme_profile"
if `"`sizes'"' == "" local sizes "1000000 10000000 25000000"
if "`threads'" == "" local threads = c(processors)
local allpairs "export export_excel export_spss export_sasxport8 export_dbase export_pq import import_excel import_spss import_sas import_sasxport8 import_dbase import_parquet import_pq sql_count sort sort_str merge merge_11 join joinby append append_many append_wide append_str reshape_wide reshape_long greshape_wide greshape_long fastreshape_wide fastreshape_long collapse_mean collapse_stats collapse_str collapse_w gcollapse_mean gcollapse_stats gcollapse_str gcollapse_w fcollapse_mean fcollapse_stats fcollapse_str fcollapse_w egen_mean egen_tag egen_group egen_median gegen_mean gegen_tag gegen_group gegen_median sample bsample encode decode destring replace replace_if replace_float replace_int replace_str generate generate_if generate_float generate_fn generate_lag generate_str generate_random summarize summarize_detail distinct gdistinct ineqdeco ineqdec0 ipolate cipolate tsfill tsfill_full tsfill_ts split rangejoin rangejoin_wide geonear geodist winsor winsor2 rangestat rangestat_stats rangestat_x binscatter binscatter_controls binscatter2 binscatter2_controls binscatter2_absorb binscatter2_3fe binscatter2_4fe binscatter2_5fe binsreg binsreg_absorb binsreg_controls binsreg_3fe binsreg_4fe binsreg_5fe reghdfe reghdfe_1fe reghdfe_3fe reghdfe_4fe reghdfe_5fe reghdfe_cluster reghdfe_aw fereg fereg_1fe fereg_3fe fereg_4fe fereg_5fe fereg_cluster fereg_aw xhdfe xhdfe_1fe xhdfe_3fe xhdfe_4fe xhdfe_5fe xhdfe_cluster xhdfe_aw ivreghdfe ivreghdfe_3fe ivreghdfe_4fe ivreghdfe_5fe ivreghdfe_cluster ppmlhdfe ppmlhdfe_1fe ppmlhdfe_3fe ppmlhdfe_4fe ppmlhdfe_5fe ppmlhdfe_cluster feppml feppml_1fe feppml_3fe feppml_4fe feppml_5fe feppml_cluster hdfe hdfe_1fe hdfe_3fe hdfe_many psmatch2 psmatch2_nn5 psmatch2_probit psmatch2_ate qreg regress regress_robust regress_cluster regress_fe areg areg_cluster logit logit_robust logit_cluster logit_fe probit probit_cluster statsby statsby_sum statsby_many statsby_generic"
if `"`pairs'"' == "" local pairs "`allpairs'"
capture mkdir "`outdir'"
log using "`outdir'/profile.log", text replace name(profile)

* One replace or generate takes a few milliseconds at 1M observations, close
* to the timer's resolution, so these pairs time ten identical statements. A
* # in the statement is the repetition's number (generate's new variables).
program define profile_repeat
    gettoken times 0 : 0
    forvalues i = 1/`times' {
        local statement : subinstr local 0 "#" "`i'", all
        `statement'
    }
end

program define profile_readme
    args outdir sizes threads pairs allpairs
    set processors `threads'
    if `"`: list pairs - allpairs'"' != "" | `"`: list dups pairs'"' != "" error 198
    * The generate pairs run first. After the wide datasets of the append
    * pairs, Stata's numeric generate takes two to four times as long on data
    * loaded later in the session, which would flatter cgenerate.
    local first
    foreach p of local pairs {
        if strpos("`p'", "generate") == 1 local first `first' `p'
    }
    local pairs : list first | pairs
    adopath ++ "build"
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"' != "" adopath ++ `"`candidate'"'
    about
    ctools, version
    di "PROFILE_SETTINGS sizes=`sizes' variables=20 processors=`threads' seed=95183 pairs=`pairs'"
    foreach cmd in cimport cexport csql csort cmerge cappend cjoinby csample cbsample cencode cdecode ///
        cdestring creplace cgenerate ctsfill csummarize cdistinct distinct cinterpolate csplit crangejoin cqreg cwinsor crangestat cpsmatch ///
        cbinscatter creghdfe civreghdfe cppmlhdfe chdfe cstatsby cregress clogistic cprobit rangejoin rangestat gstats winsor2 ///
        psmatch2 binscatter binscatter2 binsreg reghdfe fereg xhdfe ivreghdfe ppmlhdfe feppml hdfe ///
        cipolate ftools ivreg2 cgeonear geonear geodist cineq ineqdeco ineqdec0 ///
        ccollapse cegen creshape join fcollapse gcollapse gegen greshape ///
        fastreshape gdistinct pq {
        capture noisily which `cmd'
    }
    * Keep every program loaded for the whole run. Past adosize, Stata drops
    * the least recently used ado programs; dropping pq unloads its plugin
    * while its threads still run, and Stata then crashes.
    set adosize 10000
    * qreg, ppmlhdfe and geonear take minutes per run at 25M observations, so
    * their pairs are not run above this size. benchmarks/bench_profiles.py (profile_LIMITS)
    * and readme_benchmarks.do repeat these limits.
    local limit_qreg 10000000
    local limit_ppmlhdfe 10000000
    local limit_ppmlhdfe_1fe 10000000
    local limit_ppmlhdfe_3fe 10000000
    local limit_ppmlhdfe_4fe 10000000
    local limit_ppmlhdfe_5fe 10000000
    local limit_ppmlhdfe_cluster 10000000
    * geonear takes over ten minutes per run at 25M observations.
    local limit_geonear 10000000
    * An Excel worksheet holds at most 1,048,576 rows.
    local limit_export_excel 1000000
    local limit_import_excel 1000000
    * The other file formats, the wider joins and appends and the extra
    * matching cases would add tens of minutes (and, for the appends, tens of
    * GB) at 25M observations without a different result.
    local limit_export_spss 10000000
    local limit_export_sasxport8 10000000
    local limit_export_dbase 10000000
    local limit_import_spss 10000000
    local limit_import_sas 10000000
    local limit_import_sasxport8 10000000
    local limit_import_dbase 10000000
    local limit_rangejoin_wide 10000000
    local limit_append_wide 10000000
    local limit_append_str 10000000
    local limit_rangestat_x 10000000
    local limit_psmatch2_nn5 10000000
    local limit_psmatch2_probit 10000000
    local limit_psmatch2_ate 10000000
    * statsby runs its command on the whole dataset for each group: by firm
    * that is minutes per run at 10M observations.
    local limit_statsby_many 1000000
    * Names of each pair's two commands: the Stata command (as the README chart
    * labels it) and the ctools command.
    foreach p of local allpairs {
        gettoken stem : p, parse("_")
        local stata_`p' "`stem'"
        local ctools_`p' "c`stem'"
    }
    foreach p in export export_excel export_spss export_sasxport8 export_dbase {
        local stata_`p' "export"
        local ctools_`p' "cexport"
    }
    foreach p in import import_excel import_spss import_sas import_sasxport8 import_dbase import_parquet {
        local stata_`p' "import"
        local ctools_`p' "cimport"
    }
    local stata_export_pq "pq save"
    local ctools_export_pq "cexport"
    local stata_import_pq "pq use"
    local ctools_import_pq "cimport"
    local stata_sql_count "collapse (count)"
    local ctools_sql_count "csql"
    foreach p in sort sort_str {
        local ctools_`p' "csort"
    }
    foreach p in merge merge_11 join {
        local ctools_`p' "cmerge"
    }
    foreach p in reshape greshape fastreshape {
        local ctools_`p'_wide "creshape"
        local ctools_`p'_long "creshape"
    }
    foreach p in collapse gcollapse fcollapse {
        foreach case in mean stats str w {
            local ctools_`p'_`case' "ccollapse"
        }
    }
    foreach p in egen gegen {
        foreach case in mean tag group median {
            local ctools_`p'_`case' "cegen"
        }
    }
    local stata_summarize_detail "summarize, detail"
    local ctools_gdistinct "cdistinct"
    local stata_winsor "gstats winsor"
    local ctools_winsor2 "cwinsor"
    local ctools_ipolate "cinterpolate"
    local ctools_cipolate "cinterpolate, cubic"
    local ctools_ineqdeco "cineq"
    local ctools_ineqdec0 "cineq, nonpositive"
    local ctools_geodist "cgeonear"
    foreach p in binscatter2 binscatter2_controls binscatter2_absorb binscatter2_3fe ///
        binscatter2_4fe binscatter2_5fe binsreg binsreg_absorb binsreg_controls binsreg_3fe ///
        binsreg_4fe binsreg_5fe {
        local ctools_`p' "cbinscatter"
    }
    foreach p in fereg fereg_1fe fereg_3fe fereg_4fe fereg_5fe fereg_cluster fereg_aw ///
        xhdfe xhdfe_1fe xhdfe_3fe xhdfe_4fe xhdfe_5fe xhdfe_cluster xhdfe_aw {
        local ctools_`p' "creghdfe"
    }
    foreach p in feppml feppml_1fe feppml_3fe feppml_4fe feppml_5fe feppml_cluster {
        local ctools_`p' "cppmlhdfe"
    }
    foreach p in psmatch2 psmatch2_nn5 psmatch2_probit psmatch2_ate {
        local ctools_`p' "cpsmatch"
    }
    foreach p in regress regress_robust regress_cluster regress_fe {
        local ctools_`p' "cregress"
    }
    foreach p in areg areg_cluster {
        local ctools_`p' "cregress, absorb()"
    }
    foreach p in logit logit_robust logit_cluster logit_fe {
        local ctools_`p' "clogistic"
    }
    foreach p in probit probit_cluster {
        local ctools_`p' "cprobit"
    }
    tempname names
    file open `names' using "`outdir'/pairs.csv", write text replace
    file write `names' "pair,stata,ctools" _n
    foreach p of local allpairs {
        file write `names' `"`p',"`stata_`p''","`ctools_`p''""' _n
    }
    file close `names'
    * Older ctools releases installed a linear cipolate; the reference is SSC's cubic one.
    capture findfile cipolate.ado
    if !_rc & strpos(" `pairs' ", " cipolate ") {
        local cipolate_file `"`r(fn)'"'
        tempname header
        file open `header' using `"`cipolate_file'"', read text
        file read `header' line
        file close `header'
        if strpos(`"`macval(line)'"', "stata-ctools") {
            di as error `"`cipolate_file' is an old ctools copy, not SSC cipolate"'
            error 198
        }
    }
    tempname results steps
    file open `results' using "`outdir'/timings.csv", write text replace
    file write `results' "command,observations,method,seconds,rc,check_rc" _n
    * Wall-clock seconds of every step, timed or not, to show where a run spends
    * its time. Timer 98 never overlaps timer 99, which times only the command.
    file open `steps' using "`outdir'/steps.csv", write text replace
    file write `steps' "observations,command,method,step,seconds" _n
    local total 0
    * Warm-up: before the timed sizes, every pair's ctools command runs once
    * on 10,000 observations, untimed and unrecorded, so that each timed
    * ctools call finds its ado programs compiled, the plugin loaded and its
    * worker threads started, as in a session that has used ctools before.
    * Nothing unloads them afterwards: data are reloaded with use, clear, and
    * adosize (above) keeps every program. The Stata commands are not warmed.
    local pass 0
    foreach N in 10000 `sizes' {
        local ++pass
        local warm = `pass' == 1
        local methods = cond(`warm', "c", "ref c")
        if `N' < 1000 | mod(`N',200) != 0 error 198
        timer clear 98
        timer on 98
        clear
        set seed 95183
        set sortseed 95183
        quietly set obs `N'
        * Exactly 20 variables: 16 numeric (all five storage types), four strings.
        quietly gen long id = _n
        quietly gen long firm = mod(id-1,`N'/200)+1
        quietly gen int month = floor((id-1)/(`N'/200))
        quietly gen int group = floor(runiform()*100)+1
        quietly gen double z = rnormal()
        quietly gen double x1 = .7*z + rnormal()
        quietly gen float x2 = rnormal()
        quietly gen float x3 = rnormal()
        quietly gen double y = 1 + x1 + .5*x2 - .2*x3 + .1*sin(firm) + rnormal()
        quietly gen double yi = cond(runiform()<.3,.,y)
        quietly gen long count = rpoisson(exp(.3+.1*x1+.1*x2+.1*sin(firm)))
        quietly gen byte treat = runiform()<invlogit(.2*x1-.1*x2)
        quietly gen byte category = mod(id,4)+1
        label define category 1 "North" 2 "South" 3 "East" 4 "West", replace
        label values category category
        quietly gen str8 region = cond(category==1,"North",cond(category==2,"South",cond(category==3,"East","West")))
        quietly gen str8 sector = "S" + string(mod(id*73,1000),"%04.0f")
        quietly gen str16 number = string(mod(id*37,1000000)/100,"%12.2f")
        quietly gen str40 code = region + "|" + sector + "|" + strtrim(number)
        quietly gen float noise = rnormal()
        quietly gen int year = 2000 + mod(month,20)
        quietly gen byte flag = mod(id,2)
        assert c(k)==20
        if strpos(" `pairs' ", " distinct ") {
            quietly tabulate group
            local group_count = r(r)
        }
        tempfile base lookup events offers places inputcsv outputcsv idfile ///
            appsame appquarter appwide appstr
        quietly save `base'
        * Input files for the import pairs, written before timing. Only ctools
        * writes SAS7BDAT, and Stata has no Parquet writer, so ctools (or pq)
        * writes the inputs; each import then reads the same file.
        * The delimited import reads what the export pair's Stata command
        * wrote, which the warm-up does not run.
        if `warm' & strpos(" `pairs' ", " import ") {
            quietly cexport delimited using "`inputcsv'", replace nolabel
        }
        if strpos(" `pairs' ", " import_excel ") & `N' <= `limit_import_excel' {
            quietly cexport excel using "`inputcsv'.xlsx", firstrow(variables) replace
        }
        if `N' <= 10000000 {
            if strpos(" `pairs' ", " import_spss ") quietly cexport spss using "`inputcsv'.sav", replace
            if strpos(" `pairs' ", " import_sas ") quietly cexport sas using "`inputcsv'.sas7bdat", replace
            if strpos(" `pairs' ", " import_sasxport8 ") quietly cexport sasxport8 using "`inputcsv'.v8xpt", replace
            if strpos(" `pairs' ", " import_dbase ") quietly cexport dbase using "`inputcsv'.dbf", replace
        }
        if strpos(" `pairs' ", " import_parquet ") | strpos(" `pairs' ", " import_pq ") {
            capture which pq
            if !_rc quietly pq save using "`inputcsv'.parquet", replace
            else quietly cexport parquet using "`inputcsv'.parquet", replace
        }
        * One row per observation with three other variables, for a 1:1 merge.
        if strpos(" `pairs' ", " merge_11 ") {
            preserve
            keep id x2 x3 noise
            rename (x2 x3 noise) (id_x2 id_x3 id_noise)
            quietly save `idfile'
            restore
        }
        preserve
        quietly keep if month==0
        keep firm noise region
        rename noise lookup_value
        rename region lookup_region
        quietly save `lookup'
        restore
        * Two events for each of the first half of the firms. joinby pairs every
        * observation of those firms with both events and leaves out the other
        * firms, so its result has `N' observations again when 400 divides `N'.
        preserve
        quietly keep if month==0 & firm<=floor(`N'/400)
        keep firm noise region
        rename noise event_value
        rename region event_region
        quietly expand 2
        quietly bysort firm: gen byte event = _n
        quietly save `events'
        restore
        * One place per firm, at the coordinates (in degrees, within a few of 0)
        * of its first observation: geonear finds the nearest place of every
        * observation.
        preserve
        quietly keep if month==0
        keep firm z noise
        rename (z noise) (place_lat place_lon)
        quietly save `places'
        restore
        * Twenty-variable using input; a narrow interval yields one match per row.
        preserve
        quietly recast double month
        quietly replace month = month+.25
        quietly save `offers'
        restore
        * Files for the append pairs: the same 20 variables (append); a
        * quarter of the observations, appended four times (append_many); 50
        * more variables, 40 doubles and 10 str12 (append_wide); region and
        * sector widened to str20 and eight str24 variables more (append_str).
        if strpos(" `pairs' ", " append") {
            quietly save `appsame'
            preserve
            quietly keep in 1/`=`N'/4'
            quietly save `appquarter'
            restore
            if `N' <= `limit_append_wide' {
                preserve
                forvalues j = 1/40 {
                    quietly gen double w`j' = runiform()
                }
                forvalues j = 1/10 {
                    quietly gen str12 ws`j' = "wide" + string(id)
                }
                quietly save `appwide'
                restore
            }
            if `N' <= `limit_append_str' {
                preserve
                quietly recast str20 region sector
                forvalues j = 1/8 {
                    quietly gen str24 s`j' = sector + "-" + string(`j') + region
                }
                quietly save `appstr'
                restore
            }
        }

        local ref_export `"export delimited using "`inputcsv'", replace nolabel"'
        local c_export `"cexport delimited using "`outputcsv'", replace nolabel"'
        local ref_import `"import delimited using "`inputcsv'", clear"'
        local c_import `"cimport delimited using "`inputcsv'", clear"'
        local ref_sort "sort x1 id, stable"
        local c_sort "csort x1 id"
        local ref_merge `"merge m:1 firm using "`lookup'", nogen"'
        local c_merge `"cmerge m:1 firm using "`lookup'", nogen"'
        local ref_joinby `"joinby firm using "`events'""'
        local c_joinby `"cjoinby firm using "`events'""'
        local ref_append `"append using "`appsame'""'
        local c_append `"cappend using "`appsame'""'
        local ref_append_many `"append using "`appquarter'" "`appquarter'" "`appquarter'" "`appquarter'""'
        local c_append_many `"cappend using "`appquarter'" "`appquarter'" "`appquarter'" "`appquarter'""'
        local ref_append_wide `"append using "`appwide'""'
        local c_append_wide `"cappend using "`appwide'""'
        local ref_append_str `"append using "`appstr'""'
        local c_append_str `"cappend using "`appstr'""'
        local ref_sample "sample 10"
        local c_sample "csample 10"
        local ref_bsample "bsample"
        local c_bsample "cbsample"
        local ref_encode "encode region, gen(result)"
        local c_encode "cencode region, gen(result)"
        local ref_decode "decode category, gen(result)"
        local c_decode "cdecode category, gen(result)"
        local ref_destring "destring number, gen(result)"
        local c_destring "cdestring number, gen(result)"
        * replace: arithmetic into a double, a function with a condition, a
        * float self-update, an integer constant and a string constant. These
        * are statements creplace runs itself; others go to replace.
        local ref_replace "profile_repeat 10 replace y = x1 * 2 + 1"
        local c_replace "profile_repeat 10 creplace y = x1 * 2 + 1"
        local ref_replace_if "profile_repeat 10 replace y = sqrt(abs(x1)) if x2 > 0"
        local c_replace_if "profile_repeat 10 creplace y = sqrt(abs(x1)) if x2 > 0"
        local ref_replace_float "profile_repeat 10 replace x2 = x2 * 1.1"
        local c_replace_float "profile_repeat 10 creplace x2 = x2 * 1.1"
        local ref_replace_int "profile_repeat 10 replace count = 0 if flag == 1"
        local c_replace_int "profile_repeat 10 creplace count = 0 if flag == 1"
        local ref_replace_str `"profile_repeat 10 replace region = "Other" if category == 4"'
        local c_replace_str `"profile_repeat 10 creplace region = "Other" if category == 4"'
        * generate: the same kinds of statement, each making ten new variables;
        * all are statements cgenerate runs itself.
        local ref_generate "profile_repeat 10 generate double r# = x1 * 2 + 1"
        local c_generate "profile_repeat 10 cgenerate double r# = x1 * 2 + 1"
        local ref_generate_if "profile_repeat 10 generate double r# = sqrt(abs(x1)) if x2 > 0"
        local c_generate_if "profile_repeat 10 cgenerate double r# = sqrt(abs(x1)) if x2 > 0"
        local ref_generate_float "profile_repeat 10 generate r# = x2 * 1.1"
        local c_generate_float "profile_repeat 10 cgenerate r# = x2 * 1.1"
        local ref_generate_fn "profile_repeat 10 generate double r# = round(ln(abs(x1) + 1), .001)"
        local c_generate_fn "profile_repeat 10 cgenerate double r# = round(ln(abs(x1) + 1), .001)"
        local ref_generate_lag "profile_repeat 10 generate double r# = x1 - x1[_n-1]"
        local c_generate_lag "profile_repeat 10 cgenerate double r# = x1 - x1[_n-1]"
        local ref_generate_str `"profile_repeat 10 generate r# = region + "-" + sector"'
        local c_generate_str `"profile_repeat 10 cgenerate r# = region + "-" + sector"'
        * Random draws: from the same seed, both commands draw the same values.
        local ref_generate_random "profile_repeat 10 generate double r# = rnormal()"
        local c_generate_random "profile_repeat 10 cgenerate double r# = rnormal()"
        * The gaps are made when the data are loaded for these pairs (below).
        local ref_tsfill "tsfill"
        local c_tsfill "ctsfill"
        local ref_tsfill_full "tsfill, full"
        local c_tsfill_full "ctsfill, full"
        local ref_tsfill_ts "tsfill"
        local c_tsfill_ts "ctsfill"
        * summarize: five variables, one of each numeric storage type (byte, int,
        * long, float, double). Ten calls, because one takes only milliseconds at
        * 1M observations; three with detail, where Stata's take half a minute or
        * more each at 25M. The table is displayed, as in ordinary use.
        local ref_summarize "profile_repeat 10 summarize category month count x2 y"
        local c_summarize "profile_repeat 10 csummarize category month count x2 y"
        local ref_summarize_detail "profile_repeat 3 summarize category month count x2 y, detail"
        local c_summarize_detail "profile_repeat 3 csummarize category month count x2 y, detail"
        local ref_distinct "distinct firm group region sector"
        local c_distinct "cdistinct firm group region sector"
        local ref_ipolate "ipolate yi month, by(firm) gen(result) epolate"
        local c_ipolate "cinterpolate yi month, by(firm) gen(result) epolate"
        local ref_cipolate "cipolate yi month, by(firm) gen(result)"
        local c_cipolate "cinterpolate yi month, by(firm) gen(result) cubic"
        local ref_split `"split code, gen(part) parse("|")"'
        local c_split `"csplit code, gen(part) parse("|")"'
        local ref_rangejoin `"rangejoin month -.5 .5 using "`offers'", by(firm) keepusing(x2 region)"'
        local c_rangejoin `"crangejoin month -.5 .5 using "`offers'", by(firm) keepusing(x2 region)"'
        local ref_geonear `"geonear id z noise using "`places'", neighbors(firm place_lat place_lon)"'
        local c_geonear `"cgeonear id z noise using "`places'", neighbors(firm place_lat place_lon)"'
        local ref_geodist "geodist z noise x2 x3, gen(result)"
        local c_geodist "cgeonear z noise x2 x3, gen(result)"
        * income and w are made when the data are loaded for these pairs (below).
        local ref_ineqdeco "ineqdeco income [aw=w]"
        local c_ineqdeco "cineq income [aw=w]"
        local ref_ineqdec0 "ineqdec0 income [aw=w]"
        local c_ineqdec0 "cineq income [aw=w], nonpositive"
        local ref_qreg "qreg y x1 x2 x3"
        local c_qreg "cqreg y x1 x2 x3"
        * Least squares on three regressors: classical, robust and clustered
        * (by firm, 200 rows each) errors, 104 indicators, and firm absorbed,
        * as areg does.
        local ref_regress "regress y x1 x2 x3"
        local c_regress "cregress y x1 x2 x3"
        local ref_regress_robust "regress y x1 x2 x3, vce(robust)"
        local c_regress_robust "cregress y x1 x2 x3, vce(robust)"
        local ref_regress_cluster "regress y x1 x2 x3, vce(cluster firm)"
        local c_regress_cluster "cregress y x1 x2 x3, vce(cluster firm)"
        local ref_regress_fe "regress y x1 x2 x3 i.category i.group"
        local c_regress_fe "cregress y x1 x2 x3 i.category i.group"
        local ref_areg "areg y x1 x2 x3, absorb(firm)"
        local c_areg "cregress y x1 x2 x3, absorb(firm)"
        local ref_areg_cluster "areg y x1 x2 x3, absorb(firm) vce(cluster firm)"
        local c_areg_cluster "cregress y x1 x2 x3, absorb(firm) vce(cluster firm)"
        * Binary outcomes: treat on four regressors; clusters are the firms
        * (200 rows each), the fixed effects 100 groups and 4 categories.
        local ref_logit "logit treat x1 x2 x3 z, nolog"
        local c_logit "clogistic treat x1 x2 x3 z, nolog"
        local ref_logit_robust "logit treat x1 x2 x3 z, vce(robust) nolog"
        local c_logit_robust "clogistic treat x1 x2 x3 z, vce(robust) nolog"
        local ref_logit_cluster "logit treat x1 x2 x3 z, vce(cluster firm) nolog"
        local c_logit_cluster "clogistic treat x1 x2 x3 z, vce(cluster firm) nolog"
        local ref_logit_fe "logit treat x1 x2 x3 z i.category i.group, nolog"
        local c_logit_fe "clogistic treat x1 x2 x3 z i.category i.group, nolog"
        local ref_probit "probit treat x1 x2 x3 z, nolog"
        local c_probit "cprobit treat x1 x2 x3 z, nolog"
        local ref_probit_cluster "probit treat x1 x2 x3 z, vce(cluster firm) nolog"
        local c_probit_cluster "cprobit treat x1 x2 x3 z, vce(cluster firm) nolog"
        local ref_winsor "gstats winsor x1 x2 x3, cuts(1 99) replace"
        local c_winsor "cwinsor x1 x2 x3, cuts(1 99) replace"
        local ref_winsor2 "winsor2 x1 x2 x3, cuts(1 99) replace"
        local c_winsor2 "`c_winsor'"
        local ref_rangestat "rangestat (mean) y, interval(month -2 2) by(firm)"
        local c_rangestat "crangestat (mean) y, interval(month -2 2) by(firm)"
        local ref_psmatch2 "psmatch2 treat x1 x2, outcome(y) logit neighbor(1)"
        local c_psmatch2 "cpsmatch treat x1 x2, outcome(y) logit neighbor(1)"
        local ref_binscatter "binscatter y x1, nquantiles(20)"
        local c_binscatter "cbinscatter y x1, nquantiles(20)"
        local ref_binscatter2 "binscatter2 y x1, nquantiles(20)"
        local c_binscatter2 "`c_binscatter'"
        * binsreg chooses its number of bins from the data unless told; 20
        * quantile-spaced bins with their means is what the others draw.
        local ref_binsreg "binsreg y x1, nbins(20)"
        local c_binsreg "`c_binscatter'"
        local ref_reghdfe "reghdfe y x1 x2, absorb(firm group) tolerance(1e-8)"
        local c_reghdfe "creghdfe y x1 x2, absorb(firm group) tolerance(1e-8)"
        local ref_fereg "fereg y x1 x2, absorb(firm group) tolerance(1e-8)"
        local c_fereg "`c_reghdfe'"
        local ref_xhdfe "xhdfe y x1 x2, absorb(firm group) tolerance(1e-8)"
        local c_xhdfe "`c_reghdfe'"
        local ref_ivreghdfe "ivreghdfe y x2 (x1=z), absorb(firm group) tolerance(1e-8)"
        local c_ivreghdfe "civreghdfe y x2 (x1=z), absorb(firm group) tolerance(1e-8)"
        local ref_ppmlhdfe "ppmlhdfe count x1 x2, absorb(firm group) tolerance(1e-8)"
        local c_ppmlhdfe "cppmlhdfe count x1 x2, absorb(firm group) tolerance(1e-8)"
        local ref_feppml "feppml count x1 x2, absorb(firm group) tolerance(1e-8)"
        local c_feppml "`c_ppmlhdfe'"
        local ref_hdfe "hdfe y x1 x2, absorb(firm group) gen(res_) tol(1e-8)"
        local c_hdfe "chdfe y x1 x2, absorb(firm group) gen(res_) tol(1e-8)"

        * Other formats and readers. File names carry their extension.
        local ref_export_excel `"export excel using "`outputcsv'.xlsx", firstrow(variables) replace"'
        local c_export_excel `"cexport excel using "`outputcsv'.xlsx", firstrow(variables) replace"'
        local ref_export_spss `"export spss using "`outputcsv'.sav", replace"'
        local c_export_spss `"cexport spss using "`outputcsv'.sav", replace"'
        local ref_export_sasxport8 `"export sasxport8 using "`outputcsv'.v8xpt", replace"'
        local c_export_sasxport8 `"cexport sasxport8 using "`outputcsv'.v8xpt", replace"'
        local ref_export_dbase `"export dbase using "`outputcsv'.dbf", replace"'
        local c_export_dbase `"cexport dbase using "`outputcsv'.dbf", replace"'
        local ref_export_pq `"pq save using "`outputcsv'.parquet", replace"'
        local c_export_pq `"cexport parquet using "`outputcsv'.parquet", replace"'
        local ref_import_excel `"import excel using "`inputcsv'.xlsx", firstrow clear"'
        local c_import_excel `"cimport excel using "`inputcsv'.xlsx", firstrow clear"'
        local ref_import_spss `"import spss using "`inputcsv'.sav", clear"'
        local c_import_spss `"cimport spss using "`inputcsv'.sav", clear"'
        local ref_import_sas `"import sas using "`inputcsv'.sas7bdat", clear"'
        local c_import_sas `"cimport sas using "`inputcsv'.sas7bdat", clear"'
        local ref_import_sasxport8 `"import sasxport8 using "`inputcsv'.v8xpt", clear"'
        local c_import_sasxport8 `"cimport sasxport8 using "`inputcsv'.v8xpt", clear"'
        local ref_import_dbase `"import dbase using "`inputcsv'.dbf", clear"'
        local c_import_dbase `"cimport dbase using "`inputcsv'.dbf", clear"'
        local ref_import_parquet `"import parquet using "`inputcsv'.parquet", clear"'
        local c_import_parquet `"cimport parquet using "`inputcsv'.parquet", clear"'
        local ref_import_pq `"pq use using "`inputcsv'.parquet", clear"'
        local c_import_pq `"cimport parquet using "`inputcsv'.parquet", clear"'
        * Sorting and merging.
        local ref_sort_str "sort code id, stable"
        local c_sort_str "csort code id"
        local ref_merge_11 `"merge 1:1 id using "`idfile'", nogen"'
        local c_merge_11 `"cmerge 1:1 id using "`idfile'", nogen"'
        local ref_join `"join lookup_value lookup_region, from("`lookup'") by(firm) nogen"'
        local c_join `"cmerge m:1 firm using "`lookup'", nogen"'
        * Reshape: firm by 200 months of two variables. The long pairs start
        * from the wide data, made before timing.
        local ref_reshape_wide "reshape wide y x1, i(firm) j(month)"
        local c_reshape_wide "creshape wide y x1, i(firm) j(month)"
        local ref_reshape_long "reshape long y x1, i(firm) j(month)"
        local c_reshape_long "creshape long y x1, i(firm) j(month)"
        local ref_greshape_wide "greshape wide y x1, i(firm) j(month)"
        local c_greshape_wide "creshape wide y x1, i(firm) j(month)"
        local ref_greshape_long "greshape long y x1, i(firm) j(month)"
        local c_greshape_long "creshape long y x1, i(firm) j(month)"
        local ref_fastreshape_wide "fastreshape wide y x1, i(firm) j(month)"
        local c_fastreshape_wide "creshape wide y x1, i(firm) j(month)"
        local ref_fastreshape_long "fastreshape long y x1, i(firm) j(month)"
        local c_fastreshape_long "creshape long y x1, i(firm) j(month)"
        * Collapse: many groups, several statistics over few groups, string
        * keys, and frequency weights.
        * Both leave sorted firm IDs and counts of nonmissing outcomes in memory.
        local ref_sql_count "collapse (count) nobs=yi, by(firm) fast"
        local c_sql_count `"csql, query("SELECT firm, count(yi) AS nobs FROM stata GROUP BY firm ORDER BY firm") clear"'
        local ref_collapse_mean "collapse (mean) x1 x2 x3, by(firm) fast"
        local c_collapse_mean "ccollapse (mean) x1 x2 x3, by(firm) fast"
        local ref_collapse_stats "collapse (mean) y (sd) x1 (p50) x2 (count) yi, by(group) fast"
        local c_collapse_stats "ccollapse (mean) y (sd) x1 (p50) x2 (count) yi, by(group) fast"
        local ref_collapse_str "collapse (sum) x1 (max) x2, by(region sector) fast"
        local c_collapse_str "ccollapse (sum) x1 (max) x2, by(region sector) fast"
        local ref_collapse_w "collapse (mean) x1 x2 (sum) y [fw=category], by(group) fast"
        local c_collapse_w "ccollapse (mean) x1 x2 (sum) y [fw=category], by(group) fast"
        local ref_gcollapse_mean "gcollapse (mean) x1 x2 x3, by(firm) fast"
        local c_gcollapse_mean "ccollapse (mean) x1 x2 x3, by(firm) fast"
        local ref_gcollapse_stats "gcollapse (mean) y (sd) x1 (p50) x2 (count) yi, by(group) fast"
        local c_gcollapse_stats "ccollapse (mean) y (sd) x1 (p50) x2 (count) yi, by(group) fast"
        local ref_gcollapse_str "gcollapse (sum) x1 (max) x2, by(region sector) fast"
        local c_gcollapse_str "ccollapse (sum) x1 (max) x2, by(region sector) fast"
        local ref_gcollapse_w "gcollapse (mean) x1 x2 (sum) y [fw=category], by(group) fast"
        local c_gcollapse_w "ccollapse (mean) x1 x2 (sum) y [fw=category], by(group) fast"
        local ref_fcollapse_mean "fcollapse (mean) x1 x2 x3, by(firm) fast"
        local c_fcollapse_mean "ccollapse (mean) x1 x2 x3, by(firm) fast"
        local ref_fcollapse_stats "fcollapse (mean) y (sd) x1 (p50) x2 (count) yi, by(group) fast"
        local c_fcollapse_stats "ccollapse (mean) y (sd) x1 (p50) x2 (count) yi, by(group) fast"
        local ref_fcollapse_str "fcollapse (sum) x1 (max) x2, by(region sector) fast"
        local c_fcollapse_str "ccollapse (sum) x1 (max) x2, by(region sector) fast"
        local ref_fcollapse_w "fcollapse (mean) x1 x2 (sum) y [fw=category], by(group) fast"
        local c_fcollapse_w "ccollapse (mean) x1 x2 (sum) y [fw=category], by(group) fast"
        * egen: a by-group mean over many groups, tag, group of two strings and
        * a by-group median.
        local ref_egen_mean "egen result = mean(y), by(firm)"
        local c_egen_mean "cegen result = mean(y), by(firm)"
        local ref_egen_tag "egen result = tag(firm group)"
        local c_egen_tag "cegen result = tag(firm group)"
        local ref_egen_group "egen result = group(region sector)"
        local c_egen_group "cegen result = group(region sector)"
        local ref_egen_median "egen result = median(y), by(group)"
        local c_egen_median "cegen result = median(y), by(group)"
        local ref_gegen_mean "gegen result = mean(y), by(firm)"
        local c_gegen_mean "cegen result = mean(y), by(firm)"
        local ref_gegen_tag "gegen result = tag(firm group)"
        local c_gegen_tag "cegen result = tag(firm group)"
        local ref_gegen_group "gegen result = group(region sector)"
        local c_gegen_group "cegen result = group(region sector)"
        local ref_gegen_median "gegen result = median(y), by(group)"
        local c_gegen_median "cegen result = median(y), by(group)"
        local ref_gdistinct "gdistinct firm group region sector"
        local c_gdistinct "cdistinct firm group region sector"
        * Wider windows and other keys.
        local ref_rangejoin_wide `"rangejoin month -2.5 2.5 using "`offers'", by(firm) keepusing(x2)"'
        local c_rangejoin_wide `"crangejoin month -2.5 2.5 using "`offers'", by(firm) keepusing(x2)"'
        local ref_rangestat_stats "rangestat (mean) y (sd) x1 (count) yi, interval(month -12 0) by(firm)"
        local c_rangestat_stats "crangestat (mean) y (sd) x1 (count) yi, interval(month -12 0) by(firm)"
        local ref_rangestat_x "rangestat (mean) y, interval(x1 -.001 .001) by(group)"
        local c_rangestat_x "crangestat (mean) y, interval(x1 -.001 .001) by(group)"
        * Binned scatter plots with controls and with two to five absorbed
        * effects (binscatter absorbs one variable only). industry and state,
        * the fourth and fifth effects, are made when the data are loaded for
        * the 4fe and 5fe pairs (below).
        local ref_binscatter_controls "binscatter y x1, controls(x2 x3) nquantiles(20)"
        local c_binscatter_controls "cbinscatter y x1, controls(x2 x3) nquantiles(20)"
        local ref_binsreg_controls "binsreg y x1 x2 x3, nbins(20)"
        local c_binsreg_controls "cbinscatter y x1, controls(x2 x3) nquantiles(20)"
        local ref_binscatter2_controls "binscatter2 y x1, controls(x2 x3) nquantiles(20)"
        local c_binscatter2_controls "cbinscatter y x1, controls(x2 x3) nquantiles(20)"
        local ref_binsreg_absorb "binsreg y x1, absorb(firm group) nbins(20)"
        local c_binsreg_absorb "cbinscatter y x1, absorb(firm group) nquantiles(20)"
        local ref_binscatter2_absorb "binscatter2 y x1, absorb(firm group) nquantiles(20)"
        local c_binscatter2_absorb "cbinscatter y x1, absorb(firm group) nquantiles(20)"
        local ref_binsreg_3fe "binsreg y x1, absorb(firm group year) nbins(20)"
        local c_binsreg_3fe "cbinscatter y x1, absorb(firm group year) nquantiles(20)"
        local ref_binscatter2_3fe "binscatter2 y x1, absorb(firm group year) nquantiles(20)"
        local c_binscatter2_3fe "cbinscatter y x1, absorb(firm group year) nquantiles(20)"
        local ref_binsreg_4fe "binsreg y x1, absorb(firm group year industry) nbins(20)"
        local c_binsreg_4fe "cbinscatter y x1, absorb(firm group year industry) nquantiles(20)"
        local ref_binscatter2_4fe "binscatter2 y x1, absorb(firm group year industry) nquantiles(20)"
        local c_binscatter2_4fe "cbinscatter y x1, absorb(firm group year industry) nquantiles(20)"
        local ref_binsreg_5fe "binsreg y x1, absorb(firm group year industry state) nbins(20)"
        local c_binsreg_5fe "cbinscatter y x1, absorb(firm group year industry state) nquantiles(20)"
        local ref_binscatter2_5fe "binscatter2 y x1, absorb(firm group year industry state) nquantiles(20)"
        local c_binscatter2_5fe "cbinscatter y x1, absorb(firm group year industry state) nquantiles(20)"
        * Fixed-effect models: one, three, four and five effects, clustered
        * errors, weights. fereg, xhdfe and feppml run every corresponding case.
        local ref_reghdfe_1fe "reghdfe y x1 x2, absorb(firm) tolerance(1e-8)"
        local c_reghdfe_1fe "creghdfe y x1 x2, absorb(firm) tolerance(1e-8)"
        local ref_fereg_1fe "fereg y x1 x2, absorb(firm) tolerance(1e-8)"
        local c_fereg_1fe "creghdfe y x1 x2, absorb(firm) tolerance(1e-8)"
        local ref_xhdfe_1fe "xhdfe y x1 x2, absorb(firm) tolerance(1e-8)"
        local c_xhdfe_1fe "creghdfe y x1 x2, absorb(firm) tolerance(1e-8)"
        local ref_ppmlhdfe_1fe "ppmlhdfe count x1 x2, absorb(firm) tolerance(1e-8)"
        local c_ppmlhdfe_1fe "cppmlhdfe count x1 x2, absorb(firm) tolerance(1e-8)"
        local ref_feppml_1fe "feppml count x1 x2, absorb(firm) tolerance(1e-8)"
        local c_feppml_1fe "cppmlhdfe count x1 x2, absorb(firm) tolerance(1e-8)"
        local ref_reghdfe_3fe "reghdfe y x1 x2, absorb(firm group year) tolerance(1e-8)"
        local c_reghdfe_3fe "creghdfe y x1 x2, absorb(firm group year) tolerance(1e-8)"
        local ref_fereg_3fe "fereg y x1 x2, absorb(firm group year) tolerance(1e-8)"
        local c_fereg_3fe "creghdfe y x1 x2, absorb(firm group year) tolerance(1e-8)"
        local ref_xhdfe_3fe "xhdfe y x1 x2, absorb(firm group year) tolerance(1e-8)"
        local c_xhdfe_3fe "creghdfe y x1 x2, absorb(firm group year) tolerance(1e-8)"
        local ref_ppmlhdfe_3fe "ppmlhdfe count x1 x2, absorb(firm group year) tolerance(1e-8)"
        local c_ppmlhdfe_3fe "cppmlhdfe count x1 x2, absorb(firm group year) tolerance(1e-8)"
        local ref_feppml_3fe "feppml count x1 x2, absorb(firm group year) tolerance(1e-8)"
        local c_feppml_3fe "cppmlhdfe count x1 x2, absorb(firm group year) tolerance(1e-8)"
        local ref_reghdfe_4fe "reghdfe y x1 x2, absorb(firm group year industry) tolerance(1e-8)"
        local c_reghdfe_4fe "creghdfe y x1 x2, absorb(firm group year industry) tolerance(1e-8)"
        local ref_fereg_4fe "fereg y x1 x2, absorb(firm group year industry) tolerance(1e-8)"
        local c_fereg_4fe "creghdfe y x1 x2, absorb(firm group year industry) tolerance(1e-8)"
        local ref_xhdfe_4fe "xhdfe y x1 x2, absorb(firm group year industry) tolerance(1e-8)"
        local c_xhdfe_4fe "creghdfe y x1 x2, absorb(firm group year industry) tolerance(1e-8)"
        local ref_ppmlhdfe_4fe "ppmlhdfe count x1 x2, absorb(firm group year industry) tolerance(1e-8)"
        local c_ppmlhdfe_4fe "cppmlhdfe count x1 x2, absorb(firm group year industry) tolerance(1e-8)"
        local ref_feppml_4fe "feppml count x1 x2, absorb(firm group year industry) tolerance(1e-8)"
        local c_feppml_4fe "cppmlhdfe count x1 x2, absorb(firm group year industry) tolerance(1e-8)"
        local ref_reghdfe_5fe "reghdfe y x1 x2, absorb(firm group year industry state) tolerance(1e-8)"
        local c_reghdfe_5fe "creghdfe y x1 x2, absorb(firm group year industry state) tolerance(1e-8)"
        local ref_fereg_5fe "fereg y x1 x2, absorb(firm group year industry state) tolerance(1e-8)"
        local c_fereg_5fe "creghdfe y x1 x2, absorb(firm group year industry state) tolerance(1e-8)"
        local ref_xhdfe_5fe "xhdfe y x1 x2, absorb(firm group year industry state) tolerance(1e-8)"
        local c_xhdfe_5fe "creghdfe y x1 x2, absorb(firm group year industry state) tolerance(1e-8)"
        local ref_ppmlhdfe_5fe "ppmlhdfe count x1 x2, absorb(firm group year industry state) tolerance(1e-8)"
        local c_ppmlhdfe_5fe "cppmlhdfe count x1 x2, absorb(firm group year industry state) tolerance(1e-8)"
        local ref_feppml_5fe "feppml count x1 x2, absorb(firm group year industry state) tolerance(1e-8)"
        local c_feppml_5fe "cppmlhdfe count x1 x2, absorb(firm group year industry state) tolerance(1e-8)"
        local ref_ivreghdfe_4fe "ivreghdfe y x2 (x1=z), absorb(firm group year industry) tolerance(1e-8)"
        local c_ivreghdfe_4fe "civreghdfe y x2 (x1=z), absorb(firm group year industry) tolerance(1e-8)"
        local ref_ivreghdfe_5fe "ivreghdfe y x2 (x1=z), absorb(firm group year industry state) tolerance(1e-8)"
        local c_ivreghdfe_5fe "civreghdfe y x2 (x1=z), absorb(firm group year industry state) tolerance(1e-8)"
        local ref_hdfe_1fe "hdfe y x1 x2, absorb(firm) gen(res_) tol(1e-8)"
        local c_hdfe_1fe "chdfe y x1 x2, absorb(firm) gen(res_) tol(1e-8)"
        local ref_hdfe_3fe "hdfe y x1 x2, absorb(firm group year) gen(res_) tol(1e-8)"
        local c_hdfe_3fe "chdfe y x1 x2, absorb(firm group year) gen(res_) tol(1e-8)"
        local ref_reghdfe_cluster "reghdfe y x1 x2, absorb(firm group) vce(cluster firm) tolerance(1e-8)"
        local c_reghdfe_cluster "creghdfe y x1 x2, absorb(firm group) vce(cluster firm) tolerance(1e-8)"
        local ref_fereg_cluster "fereg y x1 x2, absorb(firm group) vce(cluster firm) tolerance(1e-8)"
        local c_fereg_cluster "creghdfe y x1 x2, absorb(firm group) vce(cluster firm) tolerance(1e-8)"
        local ref_xhdfe_cluster "xhdfe y x1 x2, absorb(firm group) vce(cluster firm) tolerance(1e-8)"
        local c_xhdfe_cluster "creghdfe y x1 x2, absorb(firm group) vce(cluster firm) tolerance(1e-8)"
        local ref_ppmlhdfe_cluster "ppmlhdfe count x1 x2, absorb(firm group) vce(cluster firm) tolerance(1e-8)"
        local c_ppmlhdfe_cluster "cppmlhdfe count x1 x2, absorb(firm group) vce(cluster firm) tolerance(1e-8)"
        local ref_feppml_cluster "feppml count x1 x2, absorb(firm group) vce(cluster firm) tolerance(1e-8)"
        local c_feppml_cluster "cppmlhdfe count x1 x2, absorb(firm group) vce(cluster firm) tolerance(1e-8)"
        local ref_reghdfe_aw "reghdfe y x1 x2 [aw=category], absorb(firm group) tolerance(1e-8)"
        local c_reghdfe_aw "creghdfe y x1 x2 [aw=category], absorb(firm group) tolerance(1e-8)"
        local ref_fereg_aw "fereg y x1 x2 [aw=category], absorb(firm group) tolerance(1e-8)"
        local c_fereg_aw "creghdfe y x1 x2 [aw=category], absorb(firm group) tolerance(1e-8)"
        local ref_xhdfe_aw "xhdfe y x1 x2 [aw=category], absorb(firm group) tolerance(1e-8)"
        local c_xhdfe_aw "creghdfe y x1 x2 [aw=category], absorb(firm group) tolerance(1e-8)"
        local ref_hdfe_many "hdfe y x1 x2 x3 z noise, absorb(firm group) gen(res_) tol(1e-8)"
        local c_hdfe_many "chdfe y x1 x2 x3 z noise, absorb(firm group) gen(res_) tol(1e-8)"
        local ref_ivreghdfe_3fe "ivreghdfe y x2 (x1=z), absorb(firm group year) tolerance(1e-8)"
        local c_ivreghdfe_3fe "civreghdfe y x2 (x1=z), absorb(firm group year) tolerance(1e-8)"
        local ref_ivreghdfe_cluster "ivreghdfe y x2 (x1=z), absorb(firm group) cluster(firm) tolerance(1e-8)"
        local c_ivreghdfe_cluster "civreghdfe y x2 (x1=z), absorb(firm group) cluster(firm) tolerance(1e-8)"
        * statsby: regress by 100 groups, summarize, regress by firm
        * (N/200 groups) and a command cstatsby runs in Stata for each group.
        local ref_statsby "statsby _b _se, by(group) clear nodots: regress y x1 x2"
        local c_statsby "cstatsby _b _se, by(group) clear nodots: regress y x1 x2"
        local ref_statsby_sum "statsby, by(group) clear nodots: summarize y"
        local c_statsby_sum "cstatsby, by(group) clear nodots: summarize y"
        local ref_statsby_many "statsby _b _se, by(firm) clear nodots: regress y x1 x2"
        local c_statsby_many "cstatsby _b _se, by(firm) clear nodots: regress y x1 x2"
        local ref_statsby_generic "statsby r(mean) r(lb) r(ub), by(group) clear nodots: ci means y"
        local c_statsby_generic "cstatsby r(mean) r(lb) r(ub), by(group) clear nodots: ci means y"
        * Matching: five neighbors, a probit score, and the ATE.
        local ref_psmatch2_nn5 "psmatch2 treat x1 x2, outcome(y) logit neighbor(5)"
        local c_psmatch2_nn5 "cpsmatch treat x1 x2, outcome(y) logit neighbor(5)"
        local ref_psmatch2_probit "psmatch2 treat x1 x2, outcome(y) neighbor(1)"
        local c_psmatch2_probit "cpsmatch treat x1 x2, outcome(y) neighbor(1)"
        local ref_psmatch2_ate "psmatch2 treat x1 x2, outcome(y) logit neighbor(1) ate"
        local c_psmatch2_ate "cpsmatch treat x1 x2, outcome(y) logit neighbor(1) ate"
        timer off 98
        quietly timer list 98
        local setup = r(t98)
        local total = `total' + `setup'
        if !`warm' file write `steps' "`N',setup,,setup,`setup'" _n
        di "PROFILE_STEP N=`N' step=setup seconds=" strtrim(string(`setup', "%15.3f")) ///
            " total=" strtrim(string(`total', "%15.3f")) " clock=`c(current_time)'" ///
            cond(`warm', " warmup", "")

        foreach cmd of local pairs {
            if "`limit_`cmd''" != "" {
                if `N' > `limit_`cmd'' {
                    di "PROFILE_SKIP N=`N' command=`cmd' limit=`limit_`cmd''"
                    continue
                }
            }
            foreach method of local methods {
                timer clear 98
                timer on 98
                quietly use `base', clear
                set seed 95183
                set sortseed 95183
                * A positive lognormal income and a positive analytic weight, added
                * only for the inequality pairs so the other pairs keep the
                * 20-variable data. Not timed.
                if inlist("`cmd'","ineqdeco","ineqdec0") {
                    quietly gen double income = exp(10 + .9*z)
                    quietly gen float w = .5 + runiform()
                }
                * tsfill pairs: about a tenth of the observations are taken out
                * of the panels (firm by 200 months) or of one series, and
                * tsfill puts them back. With full, panels also start late.
                * Not timed.
                if inlist("`cmd'","tsfill","tsfill_full") {
                    quietly drop if inrange(month,1,198) & mod(firm*7+month,10)==3
                    if "`cmd'"=="tsfill_full" quietly drop if month < mod(firm,20)
                    quietly tsset firm month
                }
                if "`cmd'"=="tsfill_ts" {
                    quietly drop if mod(id,10)==3
                    quietly tsset id
                }
                * Reshape pairs use firm, month and two variables; the long
                * pairs start from the wide form.
                gettoken stem variant : cmd, parse("_")
                local variant : subinstr local variant "_" ""
                if inlist("`stem'","reshape","greshape","fastreshape") {
                    keep firm month y x1
                    if "`variant'"=="long" quietly creshape wide y x1, i(firm) j(month)
                }
                * The fourth and fifth fixed effects, crossed with the others:
                * 500 industries and 50 states drawn at random. Not timed.
                if inlist("`variant'","4fe","5fe") {
                    quietly gen int industry = floor(runiform()*500)+1
                    quietly gen byte state = floor(runiform()*50)+1
                }
                timer off 98
                quietly timer list 98
                local load = r(t98)
                local command `"``method'_`cmd''"'
                di `"PROFILE_START N=`N' method=`method' command=`command'"'
                timer clear 99
                timer on 99
                capture noisily `command'
                local rc = _rc
                timer off 99
                if "`stem'"=="summarize" & `rc'==0 {
                    local summary_`method'
                    foreach s in N sum_w mean Var sd skewness kurtosis sum min max ///
                        p1 p5 p10 p25 p50 p75 p90 p95 p99 {
                        local summary_`method' `summary_`method'' `=string(r(`s'), "%21x")'
                    }
                }
                if "`cmd'"=="distinct" & `rc'==0 {
                    local count_n = r(N)
                    local count_d = r(ndistinct)
                }
                if inlist("`cmd'","ineqdeco","ineqdec0") & `rc'==0 {
                    local ineq_n = r(N)
                    local ineq_gini_`method' = r(gini)
                }
                quietly timer list 99
                local elapsed = r(t99)
                if `warm' {
                    di "PROFILE_WARMUP `cmd' rc=`rc' seconds=" strtrim(string(`elapsed', "%15.3f"))
                    if `rc' == 1 exit 1
                    continue
                }
                timer clear 98
                timer on 98
                local checkrc = 0
                if `rc'==0 {
                    local expected = `N'
                    if "`cmd'"=="sql_count" local expected = `N'/200
                    if "`cmd'"=="sample" local expected = `N'/10
                    if "`cmd'"=="joinby" local expected = 400*floor(`N'/400)
                    if "`stem'"=="append" local expected = 2*`N'
                    if "`variant'"=="wide" & inlist("`stem'","reshape","greshape","fastreshape") {
                        local expected = `N'/200
                    }
                    * Results whose size the data decide: the ctools result has
                    * as many observations as the Stata one.
                    if inlist("`stem'","collapse","gcollapse","fcollapse","statsby") | "`cmd'"=="rangejoin_wide" {
                        if "`method'"=="ref" local expected = cond(_N>0, _N, -1)
                        else local expected = `n_ref'
                    }
                    local n_ref = _N
                    capture assert _N==`expected'
                    local checkrc = _rc
                    if "`cmd'"=="sql_count" {
                        capture assert c(k)==2 & firm==_n & inrange(nobs, 0, 200)
                        if _rc local checkrc = _rc
                        if "`method'"=="ref" {
                            tempfile counts
                            quietly save `counts'
                        }
                        else {
                            capture cf firm nobs using `counts'
                            if _rc local checkrc = _rc
                        }
                    }
                    if inlist("`stem'","qreg","reghdfe","fereg","xhdfe","ivreghdfe","ppmlhdfe","feppml","logit","probit") {
                        capture assert e(N)==`N'
                        if _rc local checkrc = _rc
                    }
                    * Both commands estimate the same coefficient and standard error.
                    if inlist("`stem'","regress","areg","logit","probit") {
                        capture assert e(N)==`N' & !missing(_b[x1], _se[x1])
                        if _rc local checkrc = _rc
                        local b_`method' = _b[x1]
                        local se_`method' = _se[x1]
                        if "`method'"=="c" & !`checkrc' {
                            capture assert reldif(`b_c',`b_ref') < 1e-7 & reldif(`se_c',`se_ref') < 1e-7
                            if _rc local checkrc = _rc
                        }
                    }
                    if "`stem'"=="import" {
                        capture assert c(k)==20
                        if _rc local checkrc = _rc
                    }
                    if inlist("`stem'","egen","gegen") {
                        capture assert !missing(result)
                        if _rc local checkrc = _rc
                    }
                    * Both commands leave the same values in every variable.
                    if inlist("`stem'","append","replace","generate","tsfill") {
                        quietly _datasignature, fast
                        if "`method'"=="ref" local signature_ref "`r(datasignature)'"
                        else {
                            capture assert "`r(datasignature)'"=="`signature_ref'"
                            if _rc local checkrc = _rc
                        }
                    }
                    * Every kept observation is paired with an event of its firm.
                    if "`cmd'"=="joinby" {
                        capture assert c(k)==23 & inlist(event,1,2) & firm<=floor(`N'/400) & !missing(event_value)
                        if _rc local checkrc = _rc
                    }
                    * Every observation has a nearest place and a distance.
                    if "`cmd'"=="geonear" {
                        capture assert c(k)==22 & !missing(nid, km_to_nid)
                        if _rc local checkrc = _rc
                    }
                    if "`cmd'"=="geodist" {
                        capture assert c(k)==21 & !missing(result)
                        if _rc local checkrc = _rc
                    }
                    * Every income is used, and both commands give the same Gini.
                    if inlist("`cmd'","ineqdeco","ineqdec0") {
                        capture assert `ineq_n'==`N' & inrange(`ineq_gini_`method'',.01,.99)
                        if _rc local checkrc = _rc
                        if "`method'"=="c" & !`checkrc' {
                            capture assert reldif(`ineq_gini_c',`ineq_gini_ref') < 1e-8
                            if _rc local checkrc = _rc
                        }
                    }
                    * The design has no singletons, so every row is kept.
                    if "`stem'"=="hdfe" {
                        capture assert !missing(res_y, res_x1, res_x2)
                        if _rc local checkrc = _rc
                    }
                    * Both commands return the same bits and leave the data alone.
                    if "`stem'"=="summarize" {
                        capture assert "`: word 1 of `summary_`method'''"==string(`N', "%21x") & ///
                            id==_n & c(k)==20
                        if _rc local checkrc = _rc
                        if "`method'"=="c" & !`checkrc' {
                            capture assert "`summary_c'"=="`summary_ref'"
                            if _rc local checkrc = _rc
                        }
                    }
                    if "`cmd'"=="distinct" {
                        capture assert `count_n'==`N' & `count_d'==1000 & id==_n
                        if _rc local checkrc = _rc
                        * Check every column against its known count, outside timing.
                        local counter distinct
                        if "`method'"=="c" local counter cdistinct
                        local cardinalities `=`N'/200' `group_count' 4 1000
                        local column 0
                        foreach key in firm group region sector {
                            local ++column
                            local expected_d : word `column' of `cardinalities'
                            capture quietly `counter' `key'
                            if _rc local checkrc = _rc
                            else {
                                capture assert r(N)==`N' & r(ndistinct)==`expected_d' & id==_n
                                if _rc local checkrc = _rc
                            }
                        }
                    }
                }
                timer off 98
                quietly timer list 98
                local check = r(t98)
                local total = `total' + `load' + `elapsed' + `check'
                file write `results' "`cmd',`N',`method',`elapsed',`rc',`checkrc'" _n
                file write `steps' "`N',`cmd',`method',load,`load'" _n ///
                    "`N',`cmd',`method',run,`elapsed'" _n "`N',`cmd',`method',check,`check'" _n
                di "PROFILE_RESULT `cmd',`N',`method',`elapsed',`rc',`checkrc'"
                di "PROFILE_STEP N=`N' method=`method' command=`cmd'" ///
                    " load=" strtrim(string(`load', "%15.3f")) ///
                    " run=" strtrim(string(`elapsed', "%15.3f")) ///
                    " check=" strtrim(string(`check', "%15.3f")) ///
                    " total=" strtrim(string(`total', "%15.3f")) " clock=`c(current_time)'"
                * Break (r(1)) ends the run; the rows written so far are kept.
                if `rc' == 1 | `checkrc' == 1 exit 1
            }
        }
        * Release disk space before generating the next scale.
        erase `base'
        erase `lookup'
        erase `events'
        erase `offers'
        erase `places'
        capture erase `inputcsv'
        capture erase `outputcsv'
        capture erase `idfile'
        foreach ext in xlsx sav sas7bdat v8xpt dbf parquet {
            capture erase "`inputcsv'.`ext'"
            capture erase "`outputcsv'.`ext'"
        }
    }
    file close `results'
    di "PROFILE_COMPLETE"
end
capture noisily profile_readme `"`outdir'"' `"`sizes'"' `threads' `"`pairs'"' `"`allpairs'"'
local rc = _rc
di "PROFILE_EXIT rc=`rc'"
log close profile
exit `rc'
}

if "`__workload'" == "readme_commands" {
* Native/SSC comparisons for the README. Prepared by `bench.py readme`.
* Generation, input reloads, and exact comparisons are outside the timed region.
args buildpath refpath outdir N threads reps
clear all
set more off
set linesize 255
set processors `threads'
set seed 95183
set sortseed 95183
adopath ++ "`refpath'"
adopath ++ "`buildpath'"
ctools, version
about
which ipolate
which split
which rangejoin
which rangestat
program perf_clock, plugin using("`outdir'/clock.plugin")
program define readme_run
    args case method threads usingfile
    local cap
    if "`method'"=="ctools" local cap threads(`threads')
    if "`case'"=="ipolate" {
        local command ipolate
        if "`method'"=="ctools" local command cinterpolate
        `command' sales month, generate(sales_i) by(firm) epolate `cap'
    }
    else if "`case'"=="split" {
        local command split
        if "`method'"=="ctools" local command csplit
        `command' code, generate(part) parse("|") `cap'
    }
    else {
        local command rangejoin
        if "`method'"=="ctools" local command crangejoin
        `command' date -1 1 using "`usingfile'", by(firm) keepusing(offer_id price venue) `cap'
    }
end

foreach case in ipolate split rangejoin {
    clear
    set seed 95183
    quietly set obs `N'
    quietly gen long row_id=_n
    local expected_rows `N'
    tempfile base offers expected
    if "`case'"=="ipolate" {
        * 200 monthly extracts, interleaved firms, 35% missing sales.
        quietly gen long firm=mod(row_id-1,`N'/200)+1
        quietly gen int month=ym(2000,1)+floor((row_id-1)/(`N'/200))
        format month %tm
        quietly gen byte sector=1+mod(firm,20)
        quietly gen int employment=20+mod(firm*73,1980)
        quietly gen str2 region=substr("NYSFTXFL",1+2*mod(firm,4),2)
        quietly gen double sales=exp(8+ln(employment)+.002*(month-ym(2000,1))+.15*rnormal())
        quietly replace sales=. if runiform()<.35
    }
    else if "`case'"=="split" {
        * Six heterogeneous fields in transaction records, not a constant string.
        quietly gen str64 code=substr("NYSFTXFL",1+2*mod(row_id,4),2)+"|"+ ///
            cond(mod(row_id,3)==0,"wholesale",cond(mod(row_id,3)==1,"retail","online"))+"|SKU"+ ///
            string(mod(row_id*73,1000000),"%06.0f")+"|"+string(mod(row_id*37,100000000),"%08.0f")+ ///
            "|"+cond(mod(row_id,2)==0,"USD","EUR")+"|"+string(td(01jan2020)+mod(row_id,1461),"%tdCCYY-NN-DD")
        quietly gen int quantity=1+mod(row_id,50)
        quietly gen double amount=quantity*(10+mod(row_id*17,10000)/100)
    }
    else {
        * N offers: 500 daily quotes per firm, numeric and string payloads.
        rename row_id offer_id
        quietly gen long firm=floor((offer_id-1)/500)+1
        quietly gen int date=td(01jan2020)+mod(offer_id-1,500)
        format date %td
        quietly gen double price=100+mod(firm*13,10000)/100+.01*mod(offer_id-1,500)
        quietly gen str3 venue=cond(mod(offer_id,2)==0,"NYC","CHI")
        quietly save `offers'
        * N inquiries: two adjacent daily offers (one at each firm's last date).
        clear
        quietly set obs `N'
        quietly gen long row_id=_n
        quietly gen long firm=floor((row_id-1)/500)+1
        quietly gen double date=td(01jan2020)+mod(row_id-1,500)+.5
        format date %td
        quietly gen int quantity=1+mod(row_id*17,50)
        quietly gen str2 region=substr("NYSFTXFL",1+2*mod(firm,4),2)
        local expected_rows=2*`N'-`N'/500
    }
    quietly save `base'
    * Full-size warmups also verify every output cell against the reference.
    foreach method in reference ctools {
        quietly use `base', clear
        quietly readme_run `case' `method' `threads' "`offers'"
        assert _N==`expected_rows'
        if "`case'"=="rangejoin" sort row_id offer_id
        else sort row_id
        if "`method'"=="reference" quietly save `expected'
        else cf _all using `expected'
    }
    di "README_CHECK,`case',`N',PASS,`expected_rows'"
    erase `expected'
    * Four repeats by default: AB, BA, AB, BA to balance ordering.
    forvalues rep=1/`reps' {
        local methods reference ctools
        if mod(`rep',2)==0 local methods ctools reference
        foreach method of local methods {
            quietly use `base', clear
            plugin call perf_clock, "start"
            quietly readme_run `case' `method' `threads' "`offers'"
            plugin call perf_clock, "stop"
            assert _N==`expected_rows'
            di "README_BENCH,`case',`N',`method',`threads',`rep'," %12.6f scalar(__ctools_perf_seconds) "," _N
        }
    }
    erase `base'
    if "`case'"=="rangejoin" erase `offers'
}
di "README_BENCHMARK_COMPLETE N=`N'"
exit
}

di as error "Unknown workload: `__workload'"
exit 198
