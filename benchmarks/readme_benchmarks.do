* Run the README speedup comparisons and report the timings.
*
* Run in Stata from the ctools folder (the one holding build/ and README.md):
*
*     do benchmarks/readme_benchmarks.do
*     do benchmarks/readme_benchmarks.do quick
*     do benchmarks/readme_benchmarks.do pairs(sort merge) sizes(1000000)
*
* Options follow the file name without a comma (do itself rejects a comma).
*     sizes(numbers)  observation counts; default 1000000 10000000 25000000, the
*                     README sizes. Each must be at least 1000 and a multiple of 200.
*     quick           smoke test with 10,000 observations.
*     pairs(names)    comparisons to run, named by the Stata command; default all
*                     (the allpairs list below). A pair named <command>_<case>
*                     is another workload for the same two commands, such as
*                     reghdfe_cluster or import_excel. A ctools command with
*                     several Stata counterparts has one comparison for each,
*                     for example ccollapse (collapse, gcollapse, fcollapse).
*                     winsor is gstats winsor. sql_count uses DuckDB.
*                     creg, csu, csum, csumm and cgen select all cases of
*                     their respective commands, as do their full names.
*     processors(#)   Stata/MP processors for the Stata commands; default 4 (or
*                     all available, if fewer), as in the published run. ctools
*                     commands use their default thread count.
*     output(folder)  where results go; default temp/readme_benchmarks.
*
* The timed workloads are the profile_readme block of profiles.do, which
* produced the published numbers; this file adds checks and a report.
*
* The slowest comparisons (qreg, the ppmlhdfe cases, geonear, the extra file
* formats and matching cases) are not run above 10M observations, and the
* Excel comparisons and statsby_many not above 1M (an Excel sheet holds
* 1,048,576 rows; statsby runs regress on the whole dataset for each firm).
*
* Run time: a comparison times only the command itself. Making the test data
* for each size, reloading it before each command and checking each result are
* untimed steps that also take time. During the run, a PROFILE_STEP line after
* each step gives its seconds and the running total. The report at the end gives
* the seconds of every step, and the run time of each comparison, slowest first.
* Press Break to stop a run early; the report then covers the finished steps.
*
* Output, in the output folder:
*     report.txt     the tables printed at the end
*     speedups.csv   Stata and ctools seconds and the speedup, per command and size
*     timings.csv    timed seconds, one row per command, size and method
*     steps.csv      seconds of every step, timed or not
*     profile.log    Stata output from the run
* The speedup table is also left in memory.
*
* The full run needs several GB of memory and tens of GB of free disk space and
* can take well over an hour. A comparison whose reference command (a
* user-written package) is not installed is skipped and listed, with how to
* install it. For the machine and settings behind the published figures, see
* docs/benchmarks/readme_profile/.

* Messages print with noisily; quietly blocks keep the code out of the output.
quietly {
    local allpairs "export export_excel export_spss export_sasxport8 export_dbase export_pq import import_excel import_spss import_sas import_sasxport8 import_dbase import_parquet import_pq sql_count sort sort_str merge merge_11 join joinby append append_many append_wide append_str reshape_wide reshape_long greshape_wide greshape_long fastreshape_wide fastreshape_long collapse_mean collapse_stats collapse_str collapse_w gcollapse_mean gcollapse_stats gcollapse_str gcollapse_w fcollapse_mean fcollapse_stats fcollapse_str fcollapse_w egen_mean egen_tag egen_group egen_median gegen_mean gegen_tag gegen_group gegen_median sample bsample encode decode destring replace replace_if replace_float replace_int replace_str generate generate_if generate_float generate_fn generate_lag generate_str generate_random summarize summarize_detail distinct gdistinct ineqdeco ineqdec0 ipolate cipolate tsfill tsfill_full tsfill_ts split rangejoin rangejoin_wide geonear geodist winsor winsor2 rangestat rangestat_stats rangestat_x binscatter binscatter_controls binscatter2 binscatter2_controls binscatter2_absorb binscatter2_3fe binscatter2_4fe binscatter2_5fe binsreg binsreg_absorb binsreg_controls binsreg_3fe binsreg_4fe binsreg_5fe reghdfe reghdfe_1fe reghdfe_3fe reghdfe_4fe reghdfe_5fe reghdfe_cluster reghdfe_aw fereg fereg_1fe fereg_3fe fereg_4fe fereg_5fe fereg_cluster fereg_aw xhdfe xhdfe_1fe xhdfe_3fe xhdfe_4fe xhdfe_5fe xhdfe_cluster xhdfe_aw ivreghdfe ivreghdfe_3fe ivreghdfe_4fe ivreghdfe_5fe ivreghdfe_cluster ppmlhdfe ppmlhdfe_1fe ppmlhdfe_3fe ppmlhdfe_4fe ppmlhdfe_5fe ppmlhdfe_cluster feppml feppml_1fe feppml_3fe feppml_4fe feppml_5fe feppml_cluster hdfe hdfe_1fe hdfe_3fe hdfe_many psmatch2 psmatch2_nn5 psmatch2_probit psmatch2_ate qreg regress regress_robust regress_cluster regress_fe areg areg_cluster logit logit_robust logit_cluster logit_fe probit probit_cluster statsby statsby_sum statsby_many statsby_generic"
    * Largest size at which these comparisons run, as in profiles.do.
    local limit_qreg 10000000
    local limit_ppmlhdfe 10000000
    local limit_ppmlhdfe_1fe 10000000
    local limit_ppmlhdfe_3fe 10000000
    local limit_ppmlhdfe_4fe 10000000
    local limit_ppmlhdfe_5fe 10000000
    local limit_ppmlhdfe_cluster 10000000
    local limit_geonear 10000000
    local limit_export_excel 1000000
    local limit_import_excel 1000000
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

    capture confirm file "benchmarks/profiles.do"
    if _rc {
        noisily di as error "Run this do-file from the ctools folder, for example:"
        noisily di as error `"    cd "path/to/stata-ctools""'
        noisily di as error "    do benchmarks/readme_benchmarks.do"
        exit 601
    }

    local 0 `", `0'"'
    syntax [, Sizes(string) QUICK PAIRS(string) PROCessors(integer 0) Output(string)]

    * Sizes
    if "`quick'" != "" {
        if `"`sizes'"' != "" {
            noisily di as error "specify sizes() or quick, not both"
            exit 198
        }
        local sizes 10000
    }
    if `"`sizes'"' == "" local sizes "1000000 10000000 25000000"
    local normalized
    local largest 0
    foreach N of local sizes {
        capture confirm integer number `N'
        local bad = _rc != 0
        if !`bad' local bad = `N' < 1000 | mod(`N', 200) != 0
        if `bad' {
            noisily di as error `"sizes(): `N' is not a whole number of at least 1000 that is a multiple of 200"'
            exit 198
        }
        local N = `N'
        local normalized `normalized' `N'
        local largest = max(`largest', `N')
    }
    local sizes : list uniq normalized

    * Comparisons
    if `"`pairs'"' == "" local pairs "`allpairs'"
    local selected
    foreach pair of local pairs {
        local stems
        if inlist("`pair'", "creg", "cregress") local stems regress areg
        if inlist("`pair'", "csu", "csum", "csumm", "csummarize") local stems summarize
        if inlist("`pair'", "cgen", "cgenerate") local stems generate
        if "`pair'" == "csql" local stems sql
        if "`stems'" == "" local selected `selected' `pair'
        else {
            foreach p of local allpairs {
                gettoken base : p, parse("_")
                if `: list base in stems' local selected `selected' `p'
            }
        }
    }
    local pairs : list uniq selected
    local unknown : list pairs - allpairs
    if `"`unknown'"' != "" {
        noisily di as error `"pairs(): unknown comparison `unknown'"'
        noisily di as error "choose from: `allpairs'"
        exit 198
    }

    * Processors
    local original_processors = c(processors)
    if `processors' == 0 local processors = min(4, c(processors_max))
    if !inrange(`processors', 1, c(processors_max)) {
        noisily di as error "processors() must be from 1 through `c(processors_max)'"
        exit 198
    }

    * Output folder
    if `"`output'"' == "" {
        capture mkdir "temp"
        local output "temp/readme_benchmarks"
    }
    capture mkdir `"`output'"'
    mata: st_local("exists", strofreal(direxists(st_local("output"))))
    if !`exists' {
        noisily di as error `"output(): cannot create folder `output'"'
        exit 693
    }

    * ctools must be found and its plugin must load.
    capture confirm file "build/ctools.ado"
    if !_rc adopath ++ "build"
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"' != "" adopath ++ `"`candidate'"'
    capture which ctools
    if _rc {
        noisily di as error "ctools was not found. Build it into build/ or install it, then rerun."
        exit 111
    }
    capture noisily ctools, version
    if _rc {
        local rc = _rc
        noisily di as error "The ctools plugin did not load, so the ctools commands cannot run."
        exit `rc'
    }

    * User-written reference commands, and the packages they call.
    local need_distinct    distinct
    local need_ineqdeco    ineqdeco
    local need_ineqdec0    ineqdec0
    local need_cipolate    cipolate
    local need_rangejoin   rangejoin rangestat
    local need_geonear     geonear
    local need_geodist     geodist
    local need_winsor      gstats
    local need_winsor2     winsor2
    local need_rangestat   rangestat
    local need_psmatch2    psmatch2
    local need_binscatter  binscatter
    local need_binscatter2 binscatter2 gstats
    local need_binsreg     binsreg
    local need_reghdfe     reghdfe ftools
    local need_fereg       fereg
    local need_xhdfe       xhdfe
    local need_ivreghdfe   ivreghdfe ivreg2 ranktest reghdfe ftools
    local need_ppmlhdfe    ppmlhdfe reghdfe ftools
    local need_feppml      feppml
    local need_hdfe        hdfe
    local need_join        join ftools
    local need_greshape    greshape
    local need_fastreshape fastreshape
    local need_gcollapse   gcollapse
    local need_fcollapse   fcollapse ftools
    local need_gegen       gegen
    local need_gdistinct   gdistinct
    local need_export      
    local need_pq          pq
    * Packages that are not on SSC.
    local from_binsreg     "net install binsreg, from(https://raw.githubusercontent.com/nppackages/binsreg/main/stata)"
    local from_binscatter2 "net install binscatter2, from(https://raw.githubusercontent.com/mdroste/stata-binscatter2/master/)"
    local from_fereg       "see https://github.com/johannes-schmieder/fereg"
    local from_xhdfe       "see https://github.com/reisportela/xhdfe-xfe"
    local from_DuckDB      "csql, install"
    local from_feppml      "it comes with fereg; see https://github.com/johannes-schmieder/fereg"
    local run
    local skipped
    local missing
    foreach pair of local pairs {
        local absent
        gettoken base : pair, parse("_")
        local needed `need_`base''
        if "`pair'" == "sql_count" {
            capture csql, version
            if _rc local absent DuckDB
        }
        * pq is the reference of export_pq and import_pq.
        if inlist("`pair'", "export_pq", "import_pq") local needed pq
        foreach ado of local needed {
            capture which `ado'
            if _rc local absent `absent' `ado'
        }
        if "`absent'" == "" local run `run' `pair'
        else {
            local skipped `skipped' `pair'
            local missing : list missing | absent
        }
    }
    * Older ctools releases installed a linear cipolate, which is no reference.
    local stale_cipolate
    if strpos(" `run' ", " cipolate ") {
        findfile cipolate.ado
        local stale_cipolate `"`r(fn)'"'
        tempname header
        file open `header' using `"`stale_cipolate'"', read text
        file read `header' line
        file close `header'
        if strpos(`"`macval(line)'"', "stata-ctools") {
            local drop cipolate
            local run : list run - drop
            local skipped `skipped' cipolate
        }
        else local stale_cipolate
    }
    if "`skipped'" != "" {
        noisily di as error _n "Skipping comparisons with missing dependencies: `skipped'"
        if "`missing'" != "" {
            noisily di as text "To include them, install the missing packages and rerun:"
            foreach ado of local missing {
                local package "`ado'"
                if inlist("`ado'", "gstats", "greshape", "gcollapse", "gegen", "gdistinct") local package gtools
                if inlist("`ado'", "join", "fcollapse") local package ftools
                if `"`from_`ado''"' == "" noisily di as text "    ssc install `package'"
                else noisily di as text `"    `ado': `from_`ado''"'
            }
        }
        if `"`stale_cipolate'"' != "" {
            noisily di as text `"cipolate: `stale_cipolate'"'
            noisily di as text "is an old ctools copy that does linear interpolation, not SSC cipolate."
            noisily di as text "Delete that file, then run: ssc install cipolate"
        }
    }
    if "`run'" == "" {
        noisily di as error "None of the selected comparisons can run."
        exit 111
    }

    noisily di as text _n "{hline 78}"
    noisily di as text "README benchmarks"
    noisily di as text "  Observations:  `sizes'"
    noisily di as text "  Comparisons:   `run'"
    noisily di as text "  Stata/MP processors for Stata commands: `processors'; ctools uses its default threads"
    noisily di as text `"  Output folder: `output'"'
    noisily di as text "  A PROFILE_STEP line after each step gives its seconds. Press Break to stop."
    if `largest' >= 10000000 {
        noisily di as text "  This needs several GB of memory and tens of GB of free disk space, and"
        noisily di as text "  can take well over an hour."
    }
    local limited
    foreach pair of local run {
        if "`limit_`pair''" != "" {
            if `largest' > `limit_`pair'' {
                local shown = strtrim(string(`limit_`pair'', "%15.0fc"))
                local limited "`limited' `pair' (`shown')"
            }
        }
    }
    local limited = strtrim("`limited'")
    if "`limited'" != "" {
        noisily di as text "  Largest size run for the slowest comparisons: `limited'"
    }
    noisily di as text "{hline 78}" _n
}

* Timed run. profiles.do starts with clear all and leaves processors and
* graphics changed, so restore those afterward.
local original_graphics = c(graphics)
capture log close profile
capture noisily do "benchmarks/profiles.do" profile_readme `"`output'"' `"`sizes'"' `processors' `"`run'"'
local rc = _rc
set graphics `original_graphics'
capture set processors `original_processors'
if `rc' {
    * A stopped run can leave the profile's log and result files open.
    capture log close profile
    capture file close _all
    if `rc' == 1 noisily di as error _n "The run was stopped."
    else noisily di as error _n `"The run stopped with error `rc'; see `output'/profile.log."'
    noisily di as error "The report covers the steps that finished."
}

* Report
quietly {
    capture log close readme_report
    log using `"`output'/report.txt"', text replace name(readme_report)
    local count : word count `sizes'

    * Speedups, from timings.csv
    * The Stata and ctools command of each pair, from profiles.do.
    tempfile pairnames
    capture import delimited pair stata_command ctools_command using `"`output'/pairs.csv"', ///
        clear varnames(nonames) rowrange(2) stringcols(_all)
    if !_rc {
        rename pair command
        save `pairnames'
    }
    else {
        clear
        generate str1 command = ""
        generate str1 stata_command = ""
        generate str1 ctools_command = ""
        save `pairnames'
    }
    local have_speedups 0
    capture import delimited using `"`output'/timings.csv"', clear varnames(1) ///
        stringcols(1 3) numericcols(2 4 5 6) asdouble
    if !_rc & _N > 0 local have_speedups 1
    if `have_speedups' {
        generate long order = _n
        bysort command (order): replace order = order[1]
        reshape wide seconds rc check_rc, i(command observations) j(method) string
        foreach v in secondsref secondsc rcref rcc check_rcref check_rcc {
            capture confirm variable `v'
            if _rc generate double `v' = .
        }
        generate byte ok = rcref == 0 & rcc == 0 & check_rcref == 0 & check_rcc == 0 & ///
            !missing(secondsref, secondsc) & secondsref > 0 & secondsc > 0
        generate double speedup = secondsref / secondsc if ok
        merge m:1 command using `pairnames', keep(master match) nogenerate
        replace stata_command = command if stata_command == ""
        replace ctools_command = "c" + command if ctools_command == ""
        sort order observations

        noisily di as text _n "Timed seconds; speedup = Stata time / ctools time"
        noisily di as text "Short names: creg = cregress, csu/csum/csumm = csummarize, cgen = cgenerate"
        noisily di as text "{hline 98}"
        noisily di as text %-21s "Stata command" %-21s "ctools command" %14s "Observations" ///
            %12s "Stata (s)" %12s "ctools (s)" %18s "Speedup"
        noisily di as text "{hline 98}"
        forvalues i = 1/`=_N' {
            if ok[`i'] local result = strtrim(string(speedup[`i'], "%9.2f")) + "x"
            else if missing(rcref[`i']) | missing(rcc[`i']) local result "not run"
            else if rcref[`i'] == 1 | rcc[`i'] == 1 local result "stopped"
            else if rcref[`i'] local result "Stata r(`=rcref[`i']')"
            else if rcc[`i'] local result "ctools r(`=rcc[`i']')"
            else if check_rcref[`i'] | check_rcc[`i'] local result "check failed"
            else local result "too fast to time"
            noisily di as text %-21s stata_command[`i'] %-21s ctools_command[`i'] ///
                as result %14.0fc observations[`i'] ///
                %12.3f secondsref[`i'] %12.3f secondsc[`i'] %18s "`result'"
        }
        noisily di as text "{hline 98}"

        * Ranges are rounded outward as in the README: tenths below 2x, whole
        * numbers below 10x, then tens. A range needs every size the
        * comparison runs at.
        noisily di as text _n "Approximate speedup, as in the README table (observations: `sizes')"
        if "`limited'" != "" {
            noisily di as text "Largest size run for the slowest comparisons: `limited'"
        }
        noisily di as text "{hline 60}"
        noisily di as text %-21s "Stata command" %-21s "ctools command" %18s "Approx. speedup"
        noisily di as text "{hline 60}"
        foreach pair of local run {
            count if command == "`pair'"
            if r(N) == 0 continue
            local expected 0
            foreach N of local sizes {
                if "`limit_`pair''" == "" local ++expected
                else if `N' <= `limit_`pair'' local ++expected
            }
            summarize speedup if command == "`pair'"
            if r(N) == `expected' {
                local low = r(min)
                local high = r(max)
                if `low' < 2 local low = strtrim(string(floor(`low' * 10) / 10, "%9.1f"))
                else if `low' < 10 local low = floor(`low')
                else local low = floor(`low' / 10) * 10
                if `high' < 2 local high = strtrim(string(ceil(`high' * 10) / 10, "%9.1f"))
                else if `high' < 10 local high = ceil(`high')
                else local high = ceil(`high' / 10) * 10
                if "`low'" == "`high'" local range "`low'x"
                else local range "`low'-`high'x"
            }
            else local range "-"
            local command_name "`pair'"
            levelsof ctools_command if command == "`pair'", local(ctools_name) clean
            noisily di as text %-21s "`command_name'" %-21s "`ctools_name'" as result %18s "`range'"
        }
        noisily di as text "{hline 60}"
        tempfile speedups
        save `speedups'
    }

    * Run time of every step, from steps.csv
    local have_steps 0
    capture import delimited using `"`output'/steps.csv"', clear varnames(1) ///
        stringcols(2 3 4) numericcols(1 5) asdouble
    if !_rc & _N > 0 local have_steps 1
    if `have_steps' {
        generate long order = _n
        bysort observations command method (order): replace order = order[1]
        reshape wide seconds, i(observations command method) j(step) string
        foreach v in secondssetup secondsload secondsrun secondscheck {
            capture confirm variable `v'
            if _rc generate double `v' = .
        }
        egen double total = rowtotal(secondssetup secondsload secondsrun secondscheck)
        merge m:1 command using `pairnames', keep(master match) nogenerate
        generate str40 name = cond(method == "c", ctools_command, stata_command)
        replace name = cond(method == "c", "c", "") + command if name == ""
        drop stata_command ctools_command
        replace name = "make test data" if command == "setup"
        sort order
        summarize total, meanonly
        local grand = r(sum)
        generate double share = 100 * total / `grand'

        noisily di as text _n "Run time of each step, in the order run (seconds)"
        noisily di as text "Command is the timed part; loading the data and checking the result are not timed."
        noisily di as text "{hline 98}"
        noisily di as text %-21s "Step" %14s "Observations" %11s "Load data" %11s "Command" ///
            %11s "Checks" %12s "Total" %12s "Share"
        noisily di as text "{hline 98}"
        forvalues i = 1/`=_N' {
            if command[`i'] == "setup" {
                noisily di as text %-21s name[`i'] as result %14.0fc observations[`i'] ///
                    %33s "" %12.3f total[`i'] %11.1f share[`i'] "%"
            }
            else {
                noisily di as text %-21s name[`i'] as result %14.0fc observations[`i'] ///
                    %11.3f secondsload[`i'] %11.3f secondsrun[`i'] %11.3f secondscheck[`i'] ///
                    %12.3f total[`i'] %11.1f share[`i'] "%"
            }
        }
        noisily di as text "{hline 98}"
        noisily di as text %-21s "Total" as result %59s "" %12.3f `grand'

        tempfile steps
        save `steps'
        generate double stata_total = total if method == "ref"
        generate double ctools_total = total if method == "c"
        collapse (sum) stata_total ctools_total total (min) order, by(command)
        generate str32 label = command
        replace label = "gstats winsor" if command == "winsor"
        replace label = "make test data" if command == "setup"
        generate double share = 100 * total / `grand'
        gsort -total order

        noisily di as text _n "Run time by comparison, slowest first (seconds, all sizes, untimed steps included)"
        noisily di as text "{hline 66}"
        noisily di as text %-21s "Comparison" %12s "Stata" %12s "ctools" %12s "Total" %9s "Share"
        noisily di as text "{hline 66}"
        forvalues i = 1/`=_N' {
            if command[`i'] == "setup" {
                noisily di as text %-21s label[`i'] as result %24s "" ///
                    %12.3f total[`i'] %8.1f share[`i'] "%"
            }
            else {
                noisily di as text %-21s label[`i'] as result %12.3f stata_total[`i'] ///
                    %12.3f ctools_total[`i'] %12.3f total[`i'] %8.1f share[`i'] "%"
            }
        }
        noisily di as text "{hline 66}"

        use `steps', clear
        collapse (sum) total, by(observations)
        noisily di as text _n "Run time by size (seconds)"
        forvalues i = 1/`=_N' {
            noisily di as text %14.0fc observations[`i'] " observations" as result %16.3f total[`i']
        }
        noisily di as text %-27s "Total" as result %16.3f `grand' as text "  (" ///
            strtrim(string(`grand' / 60, "%9.1f")) " minutes)"
    }

    if "`skipped'" != "" noisily di as error _n "Skipped (missing dependencies): `skipped'"
    noisily di as text _n "Published figures, with the machine and settings behind them, are in"
    noisily di as text "docs/benchmarks/readme_profile/."
    log close readme_report

    if `have_speedups' {
        use `speedups', clear
        keep order stata_command ctools_command observations secondsref secondsc speedup
        rename (secondsref secondsc) (stata_seconds ctools_seconds)
        label variable stata_command "Stata command"
        label variable ctools_command "ctools command"
        label variable observations "Observations"
        label variable stata_seconds "Stata time (s)"
        label variable ctools_seconds "ctools time (s)"
        label variable speedup "Stata time / ctools time"
        export delimited stata_command ctools_command observations stata_seconds ///
            ctools_seconds speedup using `"`output'/speedups.csv"', replace
        drop order
    }
    else clear
    noisily di as text _n `"Files in `output': report.txt, speedups.csv, timings.csv, steps.csv, profile.log"'
}
if `rc' exit `rc'
