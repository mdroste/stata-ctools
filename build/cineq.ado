*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! C-accelerated inequality measures and distributional statistics
*! original: ineqdeco 2.2.0 (March 2024) by Stephen P. Jenkins
*! original: ineqdec0 2.2.0 (March 2024) by Stephen P. Jenkins
*! original: see help cineq for details

program define cineq, rclass
    version 14.1
    _ctools_protect cineq
    nobreak {
        capture noisily break version `=_caller()': _cineq_run `macval(0)'
        local __ct_rc = _rc
        if "`__ct_saved'" != "" _ctools_protect restore `__ct_saved'
    }
    return add
    exit `__ct_rc'
end

program define _cineq_run, rclass
    version 14.1
    * The plugin's scalars (_cineq_*) are read by _cineq_impl and dropped
    * here, also when it fails.
    local __cineq_mats
    capture noisily _cineq_impl `macval(0)'
    local rc = _rc
    if `rc' {
        * after Break: the matrices the plugin fills, and its results
        foreach m of local __cineq_mats {
            capture matrix drop `m'
        }
        capture plugin call ctools_plugin, "cineq clear"
    }
    local __s : all scalars "_cineq_*"
    if "`__s'" != "" scalar drop `__s'
    if `rc' exit `rc'
    return add
end

program define _cineq_impl, rclass
    version 14.1

    * Check observation limit (Stata plugin API limitation)
    if _N > 2147483647 {
        di as error "ctools does not support datasets exceeding 2^31 (2.147 billion) observations"
        di as error "This is a limitation of Stata's plugin API"
        exit 920
    }

    quietly _ctools_clock __ct_start

    syntax varname(numeric) [if] [in] [aw fw pw iw] [,                       ///
        BY(varlist) BYgroup(varname) STATs(string) Welfare Summarize           ///
        NONPOSitive LORenz(integer 0) GLORenz(integer 0) SHAREs(integer 0)     ///
        SGini(numlist >0 <=100) SUMDist(integer 0) SOURces(varlist numeric)    ///
        GRaph(string asis)                                                     ///
        REPs(integer 0) SEED(string) CLuster(varname) STRata(varlist)          ///
        Level(cilevel) PERCentile SAVing(string asis) CLEAR FRAME(string asis) ///
        SUBGroupsaving(string asis) noPRINT FORmat(string) THReads(integer 0) Verbose COMPAT(string)]
    local inc `varlist'

    * Both Jenkins commands allow by() as the shortest form of bygroup().
    * Resolve the ambiguity before building the sample or choosing statistics.
    if "`compat'" != "" {
        if !inlist("`compat'", "ineqdeco", "ineqdec0") error 198
        if "`by'" != "" {
            if "`bygroup'" != "" | `: word count `by'' != 1 {
                di as error "compat(`compat') accepts one decomposition variable in by() or bygroup()"
                exit 198
            }
            local bygroup `by'
            local by
        }
        if "`compat'" == "ineqdec0" local nonpositive nonpositive
        else if "`nonpositive'" != "" {
            di as error "nonpositive requires compat(ineqdec0) or native cineq syntax"
            exit 198
        }
    }

    * ---------------------------------------------------------------------
    * Options
    * ---------------------------------------------------------------------
    if !inrange(`threads', 0, 256) {
        di as error "threads() must be between 0 and 256"
        exit 198
    }
    if `reps' < 0 {
        di as error "reps() must be a nonnegative integer"
        exit 198
    }
    if `reps' == 0 {
        foreach opt in seed cluster strata percentile {
            if `"``opt''"' != "" {
                di as error "option {bf:`opt'} requires {bf:reps()}"
                exit 198
            }
        }
    }
    foreach opt in lorenz glorenz shares {
        if ``opt'' != 0 & !inrange(``opt'', 2, 100) {
            di as error "`opt'() must be an integer between 2 and 100"
            exit 198
        }
    }
    if `sumdist' != 0 & !inrange(`sumdist', 2, 100) {
        di as error "sumdist() must be an integer between 2 and 100"
        exit 198
    }
    if "`sources'" != "" {
        if `reps' > 0 {
            di as error "sources() may not be combined with reps()"
            exit 198
        }
        if "`bygroup'" != "" {
            di as error "sources() may not be combined with bygroup()"
            exit 198
        }
        if `: list inc in sources' {
            di as error "{bf:`inc'} may not be among its own sources()"
            exit 198
        }
        local sources : list uniq sources
    }
    * graph(type [, twoway options])
    local gtype
    local gopts
    if `"`graph'"' != "" {
        gettoken gtype gopts : graph, parse(",")
        local gtype = lower(strtrim(`"`gtype'"'))
        if "`gtype'" == "" local gtype lorenz
        if inlist("`gtype'", "lor", "lore", "loren") local gtype lorenz
        if inlist("`gtype'", "glor", "glore", "gloren") local gtype glorenz
        if !inlist("`gtype'", "lorenz", "glorenz", "pen") {
            di as error "graph() must be lorenz, glorenz or pen"
            exit 198
        }
        gettoken comma gopts : gopts, parse(",")
    }
    if "`format'" != "" {
        confirm format `format'
        capture confirm numeric format `format'
        if _rc error 120
    }
    local by : list uniq by
    local nby : word count `by'
    if "`bygroup'" != "" & `: list bygroup in by' {
        di as error "{bf:`bygroup'} may not be both in by() and bygroup()"
        exit 198
    }
    foreach v in `by' `bygroup' `cluster' `strata' {
        if "`: type `v''" == "strL" {
            di as error "strL variable {bf:`v'} not allowed"
            exit 109
        }
    }
    local savefile
    local savereplace
    if `"`saving'"' != "" {
        _cineq_saveopt `saving'
        local savefile `"`s(file)'"'
        local savereplace `s(replace)'
        if "`savereplace'" == "" confirm new file `"`savefile'"'
    }
    if `"`subgroupsaving'"' != "" {
        if "`bygroup'" == "" | c(stata_version) < 16 {
            di as error "subgroupsaving() requires bygroup() and Stata 16 or later"
            exit 198
        }
        _cineq_subopt `subgroupsaving'
        local subskip `s(nomatrix)'
        local subfile `"`s(file)'"'
        local subreplace `s(replace)'
        * Compare absolute names with dot components removed before writing.
        local samefile 0
        if `"`savefile'"' != "" {
            mata: st_local("samefile", strofreal(_ctools_abspath(pwd(),st_local("subfile")) == _ctools_abspath(pwd(),st_local("savefile"))))
        }
        if `samefile' {
            di as error "specify different files for the pooled and subgroup results"
            exit 198
        }
        if "`subreplace'" == "" confirm new file `"`subfile'"'
    }
    local frname
    if `"`frame'"' != "" {
        if c(stata_version) < 16 {
            di as error "frame() requires Stata 16 or later"
            exit 198
        }
        _cineq_frameopt `frame'
        local frname `s(name)'
        if "`frname'" == "`c(frame)'" {
            di as error "frame() may not name the current frame"
            exit 198
        }
        if "`s(replace)'" == "" {
            capture confirm frame `frname'
            if !_rc {
                di as error "frame {bf:`frname'} already exists"
                exit 110
            }
        }
    }
    local tomemory = "`clear'" != "" | `"`savefile'"' != "" | "`frname'" != ""

    * ---------------------------------------------------------------------
    * The statistics: those to show and, without by(), every one that
    * ineqdeco returns, which go to r() too
    * ---------------------------------------------------------------------
    local welfstats edehalf ede1 ede2 whalf w1 w2 wgini
    local cineq_shown `stats'
    if `"`stats'"' == "" local cineq_shown p90p10 p90p50 p10p50 p75p25 gem1 ge0 ge1 ge2 gini ahalf a1 a2
    if "`welfare'" != "" local cineq_shown `cineq_shown' `welfstats'
    * the ordinates and shares at the exact fractions k/# (the plugin names
    * them by the %9.0g values, as lorenz# and share(#-#) would be)
    foreach opt in lorenz glorenz {
        if ``opt'' {
            forvalues k = 1/`=``opt''-1' {
                local cineq_shown `cineq_shown' `opt'(`k'/``opt'')
            }
        }
    }
    if `shares' {
        forvalues k = 1/`shares' {
            local cineq_shown `cineq_shown' share(`k'/`shares')
        }
    }
    foreach nu of local sgini {
        local cineq_shown `cineq_shown' sgini(`nu')
    }
    * sumdist's quantile groups (displayed in a table of their own)
    local sdtokens
    if `sumdist' {
        forvalues j = 1/`sumdist' {
            local sdtokens `sdtokens' qsh(`j'/`sumdist') qcush(`j'/`sumdist') qgl(`j'/`sumdist')
            if `j' < `sumdist' local sdtokens `sdtokens' q(`j'/`sumdist') qrel(`j'/`sumdist')
        }
        local cineq_shown `cineq_shown' `sdtokens'
    }
    local cineq_hidden
    if `nby' == 0 {
        local cineq_hidden mean Var sd sumw N min max p5 p10 p25 p50 p75 p90 p95 ///
            p90p10 p75p25 p90p50 p10p50 p25p50 p75p50 gini gem1 ge0 ge1 ge2 ahalf a1 a2
        if "`welfare'" != "" local cineq_hidden `cineq_hidden' `welfstats'
        * ineqdeco returns the overall equally distributed equivalent
        * incomes with bygroup(), with or without welfare (ineqdec0 does not)
        else if "`bygroup'" != "" & "`nonpositive'" == "" {
            local cineq_hidden `cineq_hidden' edehalf ede1 ede2
        }
        * ineqdec0 returns Sen's index with or without welfare
        if "`nonpositive'" != "" local cineq_hidden `cineq_hidden' wgini
    }
    local summstats N sumw mean sd min p5 p10 p25 p50 p75 p90 p95 max
    if "`summarize'" != "" local cineq_hidden `cineq_hidden' `summstats'
    * the ordinates a graph draws: at every percent
    local gstem = cond("`gtype'" == "pen", "p", "`gtype'")
    if "`gtype'" != "" {
        forvalues k = 1/99 {
            local cineq_hidden `cineq_hidden' `gstem'`k'
        }
        local cineq_hidden `cineq_hidden' mean min max
    }
    local shlen : length local cineq_shown
    local hilen : length local cineq_hidden

    _ctools_load
    * Stata scopes plugin registrations to the calling ado program.
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture confirm number 0

    * parse: the plugin names the result columns (cineq_K, cineq_nshown;
    * cineq_n# name, cineq_a# every name, cineq_l# label, cineq_c# class)
    * and the decomposition columns (cineq_D, cineq_Dsh; cineq_dn# name,
    * cineq_dp# part, cineq_ds# source column, cineq_dl# header)
    local bgflag = cond("`bygroup'" != "", "bygroup", "")
    capture plugin call ctools_plugin, "cineq parse shlen=`shlen' hilen=`hilen' `bgflag'"
    if _rc {
        local rc = _rc
        if `rc' == 198 {
            if `"`cineq_bad'"' != "" di as error `"statistic {bf:`cineq_bad'} not recognized"'
            if `"`cineq_why'"' != "" di as error `"`cineq_why'"'
        }
        exit `rc'
    }
    local K `cineq_K'
    local nshown `cineq_nshown'
    local D 0
    local Dsh 0
    if "`bygroup'" != "" {
        local D `cineq_D'
        local Dsh `cineq_Dsh'
    }
    local KD = `K' + `D'
    * formats of the columns
    forvalues j = 1/`K' {
        if "`format'" != "" local fmt`j' `format'
        else local fmt`j' = cond("`cineq_c`j''" == "level", "%9.0g", "%9.4f")
    }
    forvalues d = 1/`D' {
        local fmtd`d' `fmt`cineq_ds`d'''
    }

    * the result variables of a dataset of results: by() variables, N,
    * sumw, the shown statistics and their decomposition columns (and their
    * _se, _lb, _ub); the rest are temporary and dropped
    if `tomemory' {
        local rnames
        local takenN = 0
        local takenW = 0
        forvalues j = 1/`nshown' {
            if "`cineq_n`j''" == "N" local takenN = 1
            if "`cineq_n`j''" == "sumw" local takenW = 1
        }
        local resvars
        local hidvars
        local nl 0
        foreach a in N sumw {
            if ("`a'" == "N" & `takenN') | ("`a'" == "sumw" & `takenW') {
                tempvar t
                local resvars `resvars' `t'
                local hidvars `hidvars' `t'
            }
            else {
                local resvars `resvars' `a'
                local ++nl
                local lv`nl' `a'
                local ll`nl' = cond("`a'" == "N", "Observations", "Sum of weights")
            }
        }
        local colvars
        local i 0
        forvalues j = 1/`K' {
            local ++i
            if `j' <= `nshown' {
                local colvars `colvars' `cineq_n`j''
                local cl`i' `"`cineq_l`j''"'
                local cf`i' `fmt`j''
            }
            else {
                tempvar t
                local colvars `colvars' `t'
                local hidvars `hidvars' `t'
            }
        }
        forvalues d = 1/`D' {
            local ++i
            if `d' <= `Dsh' {
                local colvars `colvars' `cineq_dn`d''
                local cf`i' `fmtd`d''
                local cl`i' = proper("`cineq_dp`d''") + `" `cineq_l`cineq_ds`d'''"'
            }
            else {
                tempvar t
                local colvars `colvars' `t'
                local hidvars `hidvars' `t'
            }
        }
        local allvars `resvars' `colvars'
        local i 0
        foreach v of local colvars {
            local ++i
            if !`: list v in hidvars' {
                local ++nl
                local lv`nl' `v'
                local ll`nl' `"`cl`i''"'
                local lf`nl' `cf`i''
            }
        }
        if `reps' > 0 {
            foreach part in se lb ub {
                local ptext = cond("`part'" == "se", "std. err.", cond("`part'" == "lb", "lower bound", "upper bound"))
                local i 0
                foreach v of local colvars {
                    local ++i
                    if `: list v in hidvars' {
                        tempvar t
                        local allvars `allvars' `t'
                        local hidvars `hidvars' `t'
                    }
                    else {
                        local allvars `allvars' `v'_`part'
                        local ++nl
                        local lv`nl' `v'_`part'
                        local lf`nl' `cf`i''
                        local ll`nl' `"`cl`i'', `ptext'"'
                    }
                }
            }
        }
        local kept : list allvars - hidvars
        * the order of the variables: by(), N, sumw, then each result with
        * its _se, _lb and _ub
        local ordered : list resvars - hidvars
        foreach v of local colvars {
            if !`: list v in hidvars' {
                local ordered `ordered' `v'
                if `reps' > 0 local ordered `ordered' `v'_se `v'_lb `v'_ub
            }
        }
        local clash : list kept & by
        if "`clash'" != "" {
            di as error "{bf:`: word 1 of `clash''} is a by() variable and the name of a result"
            exit 110
        }
        local dups : list dups kept
        if "`dups'" != "" {
            di as error "the result {bf:`: word 1 of `dups''} is named twice"
            exit 198
        }
        * every result must be a valid variable name (a derived _se, _lb,
        * _ub or decomposition name can exceed 32 characters): check before
        * the data in memory or an existing frame are replaced
        foreach v of local kept {
            capture confirm name `v'
            if _rc | strlen("`v'") > 32 {
                di as error "the result {bf:`v'} is not a valid variable name; " ///
                    "a dataset of results needs names of at most 32 characters"
                exit 198
            }
        }
    }

    * ---------------------------------------------------------------------
    * Weights, sample marker and the plugin's variables
    * ---------------------------------------------------------------------
    local touse
    local markeropt
    local range `in'
    if `"`if'"' != "" {
        tempvar touse
        _ctools_mark `touse' `macval(if)' `in'
        local markeropt marker
        local range
    }
    local wvar
    local wtype none
    local wexp
    if "`weight'" != "" {
        local wtype `weight'
        local wexp = trim(substr(trim(`"`exp'"'), 2, .))
        local direct 0
        if `: word count `wexp'' == 1 {
            capture confirm numeric variable `wexp', exact
            if !_rc local direct 1
        }
        if `direct' local wvar `wexp'
        else {
            tempvar wvar
            local selection `range'
            if "`touse'" != "" local selection if `touse'
            quietly generate double `wvar' `macval(exp)' `selection'
        }
    }
    local threadopt
    if `threads' > 0 local threadopt threads(`threads')
    local nstrata : word count `strata'
    * The plugin groups by(), cluster() and strata() (or by() and bygroup())
    * together, at most 64 variables
    if `nby' + `nstrata' + ("`cluster'" != "") > 64 | `nby' + ("`bygroup'" != "") > 64 {
        di as error "too many variables in by(), bygroup(), cluster() and strata(); at most 64 together"
        exit 103
    }
    local bootopt
    if `reps' > 0 {
        if `"`seed'"' == "" {
            * drawn from Stata's generator, so that set seed governs it
            local seed = string(runiformint(0, 2147483646), "%12.0f") + ///
                string(runiformint(0, 999999), "%06.0f")
        }
        else {
            capture confirm integer number `seed'
            if _rc | real(`"`seed'"') < 0 {
                di as error "seed() must be a nonnegative integer"
                exit 198
            }
            * the plugin reads plain decimal digits up to 2^64-1: write
            * forms such as +5, 1e6 or 1.0 as digits
            local s = ustrregexrf(`"`seed'"', "^[+]?0*", "")
            if !ustrregexm(`"`s'"', "^[0-9]*$") {
                if real(`"`seed'"') >= 2^53 {
                    di as error "seed() must be a nonnegative integer written in digits"
                    exit 198
                }
                local s = strofreal(real(`"`seed'"'), "%20.0f")
            }
            if `"`s'"' == "" local s 0
            if strlen(`"`s'"') > 20 | (strlen(`"`s'"') == 20 & `"`s'"' > "18446744073709551615") {
                di as error "seed() must be at most 18446744073709551615"
                exit 198
            }
            local seed `s'
        }
        local z = strtrim(string(invnormal(1 - (1 - `level'/100)/2), "%21.17g"))
        local bootopt reps=`reps' seed=`seed' level=`level' z=`z'
        if "`percentile'" != "" local bootopt `bootopt' pctci
    }
    local flags `bgflag'
    if "`cluster'" != "" local flags `flags' cluster
    if "`nonpositive'" != "" local flags `flags' nonpositive
    local nsrc : word count `sources'
    if `nsrc' local flags `flags' nsrc=`nsrc'
    local pvars `inc' `wvar' `by' `bygroup' `cluster' `strata' `sources' `touse'

    quietly _ctools_lap __time_setup __ct_start `__ct_start'

    * compute: every statistic, in the plugin; the dataset is not changed
    _ctools_strw `pvars'
    capture noisily plugin call ctools_plugin `pvars' `range', ///
        "cineq `threadopt' compute nby=`nby' wtype=`wtype' nstrata=`nstrata' shlen=`shlen' hilen=`hilen' `flags' `markeropt' `bootopt' `verbose'"
    local rc = _rc
    capture local nneg = scalar(_cineq_nneg)
    capture local nzero = scalar(_cineq_nzero)
    if inlist(`rc', 0, 2000) {
        local used = cond("`nonpositive'" != "", "Used", "Not used")
        if 0`nneg' > 0 & "`nneg'" != "." {
            di as txt " "
            di as txt "Warning: `inc' has `nneg' values < 0. `used' in calculations"
        }
        if 0`nzero' > 0 & "`nzero'" != "." {
            di as txt " "
            di as txt "Warning: `inc' has `nzero' values = 0. `used' in calculations"
        }
    }
    if `rc' {
        capture plugin call ctools_plugin, "cineq clear"
        if inlist(`rc', 401, 402, 2000) error `rc'
        exit `rc'
    }
    local G = scalar(_cineq_G)
    local nfine = scalar(_cineq_nfine)
    local Ntot = scalar(_cineq_N)
    local Wtot = scalar(_cineq_W)
    quietly _ctools_lap __time_compute __ct_start `__ct_start'

    * ---------------------------------------------------------------------
    * The results as matrices: __cineq_R (G x (K+D)), __cineq_I (G x 3:
    * observation holding the group's by() values, N, sum of weights),
    * __cineq_B (by() values), the bootstrap's __cineq_SE/LB/UB/NR and the
    * subgroups' __cineq_S
    * ---------------------------------------------------------------------
    local maxdim = 11000
    capture local maxdim = c(max_matdim)
    if "`maxdim'" == "" | "`maxdim'" == "." local maxdim = c(matsize)
    * The pooled results and the subgroup table have independent row limits.
    local inmat = `G' <= `maxdim' & `KD' <= `maxdim'
    local submat = `inmat' & `nfine' <= `maxdim' & `K' + 9 <= `maxdim'
    if "`subskip'" != "" local submat 0
    else if "`bygroup'" != "" & !`submat' {
        di as txt "note: `nfine' subgroup rows and `=`K' + 9' columns exceed the matrix limit."
        di as txt "      Subgroup matrices, levels and individual subgroup scalars omitted. Use subgroupsaving() for all rows."
    }
    if !`inmat' & !`tomemory' & `"`subfile'"' == "" {
        capture plugin call ctools_plugin, "cineq clear"
        di as error "`G' groups are too many for matrices; specify clear, saving() or frame() to keep the results"
        if c(stata_version) < 16 di as error "  (or raise the limit with {bf:set matsize}; it is now `maxdim')"
        exit 915
    }
    tempname R I B SE LB UB NR S V X
    local nnu 0
    if `nsrc' local nnu : word count `cineq_srcnu'
    local ncolX = 3 + 6 * `nnu'
    if `inmat' & `nsrc' & `G' * (`nsrc' + 1) > `maxdim' local inmat 0
    if !`inmat' & `nsrc' {
        capture plugin call ctools_plugin, "cineq clear"
        di as error "`G' groups are too many for the source decomposition's matrix"
        exit 915
    }
    if `inmat' {
        * The plugin fills matrices of these fixed names; a user's matrices
        * of the same names are set aside and put back.
        foreach m in R I B SE LB UB NR S V X {
            tempname U`m'
            capture matrix rename __cineq_`m' `U`m''
            local fixed `fixed' __cineq_`m'
        }
        c_local __cineq_mats `fixed'
        matrix __cineq_R = J(`G', `KD', .)
        matrix __cineq_I = J(`G', 3, .)
        local fetchopt
        if `nby' {
            matrix __cineq_B = J(`G', `nby', .)
            local fetchopt by
        }
        if `reps' > 0 {
            foreach m in SE LB UB NR {
                matrix __cineq_`m' = J(`G', `KD', .)
            }
            local fetchopt `fetchopt' boot
        }
        if "`bygroup'" != "" & `submat' {
            * Some editions run out of memory on tall matrices below
            * c(max_matdim). Preserve the separate pooled fetch in that case.
            capture matrix __cineq_S = J(`nfine', 9 + `K', .)
            local allocrc = _rc
            if !`allocrc' {
                capture matrix __cineq_V = J(`nfine', 1, .)
                local allocrc = _rc
            }
            if inlist(`allocrc', 908, 915, 950) {
                capture matrix drop __cineq_S
                local submat 0
                di as txt "note: insufficient space for subgroup results. Use subgroupsaving(filename, nomatrix)."
            }
            else if `allocrc' {
                foreach m in R I B SE LB UB NR S V X {
                    capture matrix drop __cineq_`m'
                    capture matrix rename `U`m'' __cineq_`m'
                }
                c_local __cineq_mats
                capture plugin call ctools_plugin, "cineq clear"
                exit `allocrc'
            }
            else local fetchopt `fetchopt' sub
        }
        if `nsrc' {
            matrix __cineq_X = J(`G' * (`nsrc' + 1), `ncolX', .)
            local fetchopt `fetchopt' src
        }
        * also sets the locals cineq_rows (row names), and with sub
        * cineq_srows, cineq_swhole and cineq_levels
        capture noisily plugin call ctools_plugin, "cineq fetch `fetchopt'"
        local rc = _rc
        foreach m in R I B SE LB UB NR S V X {
            capture matrix rename __cineq_`m' ``m''
            capture matrix rename `U`m'' __cineq_`m'
        }
        c_local __cineq_mats
        if `rc' {
            capture plugin call ctools_plugin, "cineq clear"
            exit `rc'
        }
    }

    * ---------------------------------------------------------------------
    * Display
    * ---------------------------------------------------------------------
    if "`print'" == "" & `inmat' {
        * sumdist's columns, by name
        local sdcols
        if `sumdist' {
            foreach stem in sh cush gl q qrel {
                forvalues j = 1/`sumdist' {
                    local sdc_`stem'`j' 0
                }
            }
            forvalues c = 1/`nshown' {
                foreach nm of local cineq_a`c' {
                    if regexm("`nm'", "^(sh|cush|gl|qrel|q)([0-9]+)$") {
                        local sdc_`=regexs(1)'`=regexs(2)' `c'
                        local sdcols `sdcols' `c'
                    }
                }
            }
        }
        local slabels
        local sformats
        local scols
        forvalues j = 1/`nshown' {
            if `: list j in sdcols' continue
            local scols `scols' `j'
            local slabels `"`slabels' `"`cineq_l`j''"'"'
            local sformats `sformats' `fmt`j''
        }
        local bootdisp
        if `reps' > 0 {
            local cit = cond("`percentile'" != "", "percentile", "normal")
            local bootdisp se(`SE') lb(`LB') ub(`UB') level(`level') citype(`cit')
        }
        di
        di as txt "Inequality and distributional statistics of " as res "`inc'"
        if `nby' == 0 {
            di as txt "Number of obs  = " as res %12.0fc `Ntot'
            if "`weight'" != "" di as txt "Sum of weights = " as res %12.0g `Wtot'
        }
        else {
            di as txt "Number of obs  = " as res %12.0fc `Ntot' as txt "   Groups = " as res %9.0fc `G'
        }
        if `reps' > 0 {
            local unit = cond("`cluster'" != "", "clusters of `cluster'", "observations")
            if "`strata'" != "" local unit `unit' within strata
            di as txt "Bootstrap: " as res `reps' as txt " replications, resampling `unit'" ///
                cond(`nby' > 0, " within each group", "")
        }
        * summary statistics
        if "`summarize'" != "" & "`compat'" != "" {
            _cineq_detail `inc' `range', bygroup(`bygroup') marker(`touse') wvar(`wvar') `nonpositive'
        }
        else if "`summarize'" != "" {
            local qcols
            local qlabels
            local qformats
            foreach s of local summstats {
                forvalues j = 1/`K' {
                    if `: list s in cineq_a`j'' {
                        local qcols `qcols' `j'
                        local qlabels `"`qlabels' `"`cineq_l`j''"'"'
                        local qformats `qformats' %9.0g
                        continue, break
                    }
                }
            }
            di
            di as txt "Summary statistics"
            if `nby' == 0 {
                _cineq_list, matrix(`R') columns(`qcols') labels(`qlabels') formats(`qformats')
            }
            else {
                _cineq_table, matrix(`R') columns(`qcols') labels(`qlabels') ///
                    formats(`qformats') keys(`by') obsmat(`I') obscol(1)
            }
        }
        if "`scols'" != "" {
            di
            if `nby' == 0 {
                _cineq_list, matrix(`R') columns(`scols') labels(`slabels') formats(`sformats') `bootdisp'
            }
            else {
                local bootse
                if `reps' > 0 local bootse se(`SE')
                _cineq_table, matrix(`R') columns(`scols') labels(`slabels') formats(`sformats') ///
                    keys(`by') obsmat(`I') obscol(1) `bootse'
                if `reps' > 0 {
                    di as txt "(bootstrap standard errors in parentheses)"
                }
            }
        }
        * sumdist's table: one per group
        if `sumdist' {
            local spec
            foreach stem in q qrel sh cush gl {
                forvalues j = 1/`sumdist' {
                    local spec `spec' `sdc_`stem'`j''
                }
            }
            forvalues g = 1/`G' {
                di
                di as txt "Distributional summary statistics, `sumdist' quantile groups" _continue
                if `nby' {
                    _cineq_keytext `by', obs(`=`I'[`g', 1]')
                    local keytext = r(text)
                    di as txt ", " as res `"`macval(keytext)'"'
                }
                else di
                _cineq_sumdist, matrix(`R') row(`g') ngroups(`sumdist') spec(`spec')
            }
            di as txt "Share = quantile group share of total `inc'; "
            di as txt "L(p) = cumulative group share; GL(p) = L(p)*mean(`inc')"
        }
        * the decomposition by source: one table per index and group
        if `nsrc' {
            forvalues q = 1/`nnu' {
                local nu : word `q' of `cineq_srcnu'
                forvalues g = 1/`G' {
                    di
                    local iname = cond(`q' == 1, "Gini", "S-Gini(`nu')")
                    di as txt "Decomposition of the `iname' by source" _continue
                    if `nby' {
                        _cineq_keytext `by', obs(`=`I'[`g', 1]')
                        local keytext = r(text)
                    di as txt ", " as res `"`macval(keytext)'"'
                    }
                    else di
                    _cineq_sources, matrix(`X') first(`=(`g' - 1) * (`nsrc' + 1) + 1') ///
                        sources(`sources') column(`=3 + 6 * (`q' - 1) + 1') ///
                        index(`iname') shorrocks(`=`q' == 1')
                }
            }
            di as txt "Share: of the total; Corr.: Gini correlation with `inc';"
            di as txt "% of ind.: share times concentration index, over the index;"
            di as txt "Elastic.: elasticity of the index to a 1% change of the source;"
            di as txt "Shorrocks: cov(source, `inc')/var(`inc')"
        }
        * decomposition
        if "`bygroup'" != "" & `submat' {
            * subgroup summary and indices: rows of __cineq_S, whose column 2
            * holds an observation of the subgroup (and of its by() group)
            di
            di as txt "Subgroup summary statistics, by `bygroup'"
            _cineq_table, matrix(`S') columns(3 4 5 6 7 8 9) ///
                labels("Obs." "Sum wgt." "Pop. share" "Mean" "Rel. mean" "Inc. share" "log(mean)") ///
                formats(%9.0g %9.0g %9.4f %9.0g %9.4f %9.4f %9.4f) keys(`by' `bygroup') obsmat(`S') obscol(2)
            local icols
            local ilabels
            local iformats
            forvalues j = 1/`nshown' {
                local icols `icols' `=9 + `j''
                local ilabels `"`ilabels' `"`cineq_l`j''"'"'
                local iformats `iformats' `fmt`j''
            }
            di
            di as txt "Subgroup indices, by `bygroup'"
            _cineq_table, matrix(`S') columns(`icols') labels(`ilabels') formats(`iformats') ///
                keys(`by' `bygroup') obsmat(`S') obscol(2)
        }
        if "`bygroup'" != "" {
            if `Dsh' > 0 {
                di
                di as txt "Decomposition into within-group and between-group inequality"
                if `nby' == 0 {
                    * one row per decomposed statistic: total, within, between, overlap
                    local spec
                    local dlabels
                    local dformats
                    local d 1
                    while `d' <= `Dsh' {
                        local src `cineq_ds`d''
                        local w = `K' + `d'
                        local b = `K' + `d' + 1
                        local o 0
                        local step 2
                        if "`cineq_dp`=`d'+2''" == "overlap" & `d' + 2 <= `Dsh' {
                            local o = `K' + `d' + 2
                            local step 3
                        }
                        local spec `spec' `src' `w' `b' `o'
                        local dlabels `"`dlabels' `"`cineq_l`src''"'"'
                        local dformats `dformats' `fmt`src''
                        local d = `d' + `step'
                    }
                    local dboot
                    if `reps' > 0 local dboot se(`SE')
                    _cineq_decomp, matrix(`R') spec(`spec') labels(`dlabels') formats(`dformats') `dboot'
                }
                else {
                    local dcols
                    local dlabels
                    local dformats
                    forvalues d = 1/`Dsh' {
                        local dcols `dcols' `=`K' + `d''
                        local dlabels `"`dlabels' `"`cineq_dl`d''"'"'
                        local dformats `dformats' `fmtd`d''
                    }
                    local bootse
                    if `reps' > 0 local bootse se(`SE')
                    _cineq_table, matrix(`R') columns(`dcols') labels(`dlabels') formats(`dformats') ///
                        keys(`by') obsmat(`I') obscol(1) `bootse'
                    di as txt "W: within, B: between, O: overlap (Gini)"
                }
            }
        }
    }
    if "`gtype'" != "" & `inmat' & ("`bygroup'" == "" | `submat') {
        * the columns of the ordinates at 1, ..., 99 percent, the mean, the
        * min and the max
        forvalues c = 1/`K' {
            foreach nm of local cineq_a`c' {
                * (in a block: a one-line if would expand regexs() first)
                if regexm("`nm'", "^`gstem'([0-9]+)$") {
                    local gc_`=regexs(1)' `c'
                }
                else if inlist("`nm'", "mean", "min", "max") local gc_`nm' `c'
            }
        }
        local gcols
        forvalues k = 1/99 {
            local gcols `gcols' `gc_`k''
        }
        local gcols `gcols' `gc_mean' `gc_min' `gc_max'
        _cineq_graph, matrix(`R') submatrix(`S') type(`gtype') varname(`inc') ///
            by(`by') bygroup(`bygroup') obsmat(`I') nby(`nby') ngroups(`G') ///
            nfine(`nfine') columns(`gcols') `gopts'
    }
    quietly _ctools_lap __time_display __ct_start `__ct_start'

    * ---------------------------------------------------------------------
    * The results as a dataset: in a frame, in a file, in memory
    * ---------------------------------------------------------------------
    if `"`subfile'"' != "" {
        * Keep all keys in their original types. The plugin writes only the
        * requested columns into this frame, including when the matrix is too large.
        local subkeys `by' `bygroup'
        local subvars N sumw v mean lambda theta lgmean
        local duplicate
        forvalues j = 1/`nshown' {
            local name `cineq_n`j''
            if `: list name in subvars' {
                tempvar extra
                local duplicate `duplicate' `extra'
                local name `extra'
            }
            local subvars `subvars' `name'
        }
        local clash : list subkeys & subvars
        if "`clash'" != "" {
            capture plugin call ctools_plugin, "cineq clear"
            di as error "key name conflicts with subgroup results: `clash'"
            exit 110
        }
        tempname scratch
        capture noisily {
            quietly frame put `subkeys' in 1, into(`scratch')
            frame `scratch' {
                quietly set obs `nfine'
                mata: (void) st_addvar("double",tokens(st_local("subvars")),1)
                plugin call ctools_plugin `subkeys' `subvars', "cineq store subgroups"
                if "`cineq_subgroups_stored'" != "1" error 601
                forvalues j = 1/`nshown' {
                    label variable `cineq_n`j'' `"`cineq_l`j''"'
                    format `cineq_n`j'' `fmt`j''
                }
                if "`duplicate'" != "" drop `duplicate'
                save `"`subfile'"', `subreplace'
            }
        }
        local subrc = _rc
        capture frame drop `scratch'
        if `subrc' {
            capture plugin call ctools_plugin, "cineq clear"
            exit `subrc'
        }
    }
    if `tomemory' {
        local storeopt = cond(`reps' > 0, "boot", "")
        * metadata of the by() variables, for the dataset in memory
        local i 0
        foreach v of local by {
            local ++i
            local bty`i' : type `v'
            local bfm`i' : format `v'
            local bvl`i' : value label `v'
            local blb`i' : variable label `v'
            local bch`i' : char `v'[]
            local j 0
            foreach c of local bch`i' {
                local ++j
                local bcv`i'_`j' : char `v'[`c']
            }
        }
        local dlabel : data label
        local targets
        if "`frname'" != "" local targets frame
        if `"`savefile'"' != "" & "`clear'" == "" local targets `targets' file
        if "`clear'" != "" local targets `targets' memory
        foreach target of local targets {
            if inlist("`target'", "frame", "file") & c(stata_version) >= 16 {
                * a frame of results, by() variables carried by frame put
                * Temporary frames are reclaimed even on a format or save error.
                tempname f
                if "`target'" == "frame" local staged `f'
                if `nby' quietly frame put `by' in 1, into(`f')
                else frame create `f'
                frame `f' {
                    quietly set obs `G'
                    quietly generate long `: word 1 of `allvars'' = .
                    foreach v of local allvars {
                        if "`v'" != "`: word 1 of `allvars''" quietly generate double `v' = .
                    }
                    capture noisily plugin call ctools_plugin `by' `allvars', "cineq store `storeopt'"
                    local rc = _rc
                    if !`rc' {
                        forvalues i = 1/`nl' {
                            label variable `lv`i'' `"`ll`i''"'
                            if "`lf`i''" != "" format `lv`i'' `lf`i''
                        }
                        if "`hidvars'" != "" drop `hidvars'
                        order `by' `ordered'
                        if "`target'" == "file" save `"`savefile'"', `savereplace'
                    }
                }
                if "`target'" == "file" capture frame drop `f'
                if `rc' {
                    capture plugin call ctools_plugin, "cineq clear"
                    exit `rc'
                }
                continue
            }
            * Retain the original through saving, r() and the frame swap.
            * On error Stata unwinds this preserve automatically.
            preserve
            nobreak {
                quietly drop _all
                quietly set obs `G'
                local i 0
                foreach v of local by {
                    local ++i
                    if substr("`bty`i''", 1, 3) == "str" quietly generate `bty`i'' `v' = ""
                    else quietly generate `bty`i'' `v' = .
                }
                quietly generate long `: word 1 of `allvars'' = .
                foreach v of local allvars {
                    if "`v'" != "`: word 1 of `allvars''" quietly generate double `v' = .
                }
                capture noisily plugin call ctools_plugin `by' `allvars', "cineq store `storeopt'"
                local rc = _rc
                local i 0
                foreach v of local by {
                    local ++i
                    * (label values widens a default format: format comes after)
                    if "`bvl`i''" != "" label values `v' `bvl`i''
                    format `v' `bfm`i''
                    mata: st_varlabel(st_local("v"), st_local("blb`i'"))
                    local names `bch`i''
                    forvalues j = `: word count `names''(-1)1 {
                        local c : word `j' of `names'
                        mata: st_global("`v'[`c']", st_local("bcv`i'_`j'"))
                    }
                }
                label data `"`macval(dlabel)'"'
                if !`rc' {
                    forvalues i = 1/`nl' {
                        label variable `lv`i'' `"`ll`i''"'
                        if "`lf`i''" != "" format `lv`i'' `lf`i''
                    }
                    if "`hidvars'" != "" drop `hidvars'
                    order `by' `ordered'
                }
            }
            if `rc' {
                capture plugin call ctools_plugin, "cineq clear"
                exit `rc'
            }
            global S_FN
            global S_FNDATE
            if `"`savefile'"' != "" save `"`savefile'"', `savereplace'
            if "`target'" == "file" restore
        }
    }
    capture plugin call ctools_plugin, "cineq clear"
    quietly _ctools_lap __time_store __ct_start `__ct_start'

    * ---------------------------------------------------------------------
    * r()
    * ---------------------------------------------------------------------
    if `inmat' {
        * rows (from the plugin): by() values when there is one numeric by()
        * variable with whole nonnegative values, else group numbers
        local rows `cineq_rows'
        local cnames
        forvalues j = 1/`nshown' {
            local cnames `cnames' `cineq_n`j''
        }
        forvalues d = 1/`Dsh' {
            local cnames `cnames' `cineq_dn`d''
        }
        * (naming the rows costs about 4 microseconds a row and matrix; side
        * by side and cut apart again costs more: Stata copies the names)
        local mats R
        if `reps' > 0 local mats R SE LB UB NR
        foreach m of local mats {
            tempname o`m'
            matrix `o`m'' = ``m''[1..., 1..`nshown']
            if `Dsh' > 0 matrix `o`m'' = `o`m'', ``m''[1..., `K'+1..`K'+`Dsh']
            matrix colnames `o`m'' = `cnames'
            matrix rownames `o`m'' = `rows'
        }
        if `nby' == 0 {
            * every statistic as a scalar, ineqdeco's names included
            * and the globals both Jenkins commands still set for their
            * pre-2006 versions (ineqdec0 sets four of them)
            local legacy p90p10 9010 p75p25 7525 gini gini gem1 im1 ge0 i0 ///
                ge1 i1 ge2 i2 ahalf ahalf a1 a1 a2 a2
            if "`nonpositive'" != "" local legacy p90p10 9010 p75p25 7525 gini gini ge2 i2
            forvalues j = 1/`K' {
                foreach nm of local cineq_a`j' {
                    local pooled `pooled' `nm'
                    return scalar `nm' = `R'[1, `j']
                    local at : list posof "`nm'" in legacy
                    if `at' & mod(`at', 2) {
                        global S_`: word `=`at'+1' of `legacy'' = `R'[1, `j']
                    }
                }
            }
            * a name holds 32 characters: a longer one is only in the
            * matrices
            forvalues d = 1/`D' {
                if strlen("`cineq_dn`d''") <= 32 return scalar `cineq_dn`d'' = `R'[1, `K' + `d']
            }
            if `reps' > 0 {
                forvalues j = 1/`nshown' {
                    if strlen("se_`cineq_n`j''") <= 32 return scalar se_`cineq_n`j'' = `SE'[1, `j']
                }
                forvalues d = 1/`Dsh' {
                    if strlen("se_`cineq_dn`d''") <= 32 return scalar se_`cineq_dn`d'' = `SE'[1, `K' + `d']
                }
            }
        }
        if "`bygroup'" != "" & `submat' {
            * subgroups: r(subgroups), and as ineqdeco, without by(),
            * r(<statistic>_<k>) and r(levels)
            * (from the plugin: cineq_srows row names, the values when they
            * are whole nonnegative numbers, cineq_levels the values)
            tempname sub
            local srows `cineq_srows'
            capture matrix `sub' = `S'[1..., 1], `V', `S'[1..., 3..9+`nshown']
            local allocrc = _rc
            if inlist(`allocrc', 908, 915, 950) {
                local submat 0
                di as txt "note: insufficient space for subgroup results. Use subgroupsaving(filename, nomatrix)."
            }
            else if `allocrc' exit `allocrc'
        }
        if "`bygroup'" != "" & `submat' {
            local snames group value N sumw v mean lambda theta lgmean
            forvalues j = 1/`nshown' {
                local snames `snames' `cineq_n`j''
            }
            matrix colnames `sub' = `snames'
            matrix rownames `sub' = `srows'
            return matrix subgroups = `sub'
            if `nby' == 0 {
                * ineqdeco's subgroup results and those of the displayed
                * statistics: pairs of a name and its column
                local ineqk gem1 ge0 ge1 ge2 gini ahalf a1 a2
                if "`welfare'" != "" local ineqk `ineqk' `welfstats'
                local np 0
                forvalues j = 1/`K' {
                    foreach nm of local cineq_a`j' {
                        if `j' <= `nshown' | `: list nm in ineqk' {
                            local ++np
                            local pn`np' `nm'
                            local pc`np' = 9 + `j'
                        }
                    }
                }
                * a name holds 32 characters: when <statistic>_<value>
                * would be longer, k is the subgroup's number, as for values
                * that are not whole numbers (r(levels) keeps the values)
                local longest 6
                forvalues p = 1/`np' {
                    local longest = max(`longest', strlen("`pn`p''"))
                }
                local klong 0
                foreach k of local srows {
                    local klong = max(`klong', strlen("`k'"))
                }
                if `longest' + 1 + `klong' > 32 {
                    local nsrows : word count `srows'
                    local srows
                    forvalues k = 1/`nsrows' {
                        local srows `srows' `k'
                    }
                }
                local f 0
                foreach k of local srows {
                    local ++f
                    forvalues p = 1/`np' {
                        local key `pn`p''_`k'
                        if `: list key in pooled' local key sg_`key'
                        if strlen("`key'") <= 32 return scalar `key' = `S'[`f', `pc`p'']
                    }
                    return scalar mean_`k' = `S'[`f', 6]
                    return scalar lgmean_`k' = `S'[`f', 9]
                    return scalar theta_`k' = `S'[`f', 8]
                    return scalar lambda_`k' = `S'[`f', 7]
                    return scalar v_`k' = `S'[`f', 5]
                    return scalar sumw_`k' = `S'[`f', 4]
                    return scalar N_`k' = `S'[`f', 3]
                }
                return local levels `"`cineq_levels'"'
            }
        }
        if `nby' > 0 {
            tempname grp
            matrix `grp' = `I'[1..., 2..3]
            matrix colnames `grp' = N sumw
            matrix rownames `grp' = `rows'
            return matrix groups = `grp'
            matrix colnames `B' = `by'
            matrix rownames `B' = `rows'
            return matrix byvalues = `B'
        }
        if `reps' > 0 {
            return matrix nreps = `oNR'
            return matrix ub = `oUB'
            return matrix lb = `oLB'
            return matrix se = `oSE'
        }
        return matrix stats = `oR'
        if `nsrc' {
            * rows: the sources and the total (with by(), each group's, its
            * row name as the equation)
            local xrows
            local gi 0
            foreach rn of local rows {
                local ++gi
                foreach v in `sources' Total {
                    if `nby' local xrows `xrows' `rn':`v'
                    else local xrows `xrows' `v'
                }
            }
            local xcols mean share shorrocks
            forvalues q = 1/`nnu' {
                local nu : word `q' of `cineq_srcnu'
                local sfx = cond(`q' == 1, "", "_sgini" + subinstr("`nu'", ".", "_", .))
                local idx = cond(`q' == 1, "gini", "sgini" + subinstr("`nu'", ".", "_", .))
                local xcols `xcols' `idx' conc`sfx' corr`sfx' contrib`sfx' relcontrib`sfx' elasticity`sfx'
            }
            matrix colnames `X' = `xcols'
            matrix rownames `X' = `xrows'
            return matrix sources = `X'
        }
    }
    if `sumdist' return scalar ngps = `sumdist'
    if `reps' > 0 {
        return scalar reps = `reps'
        return scalar level = `level'
        return local seed "`seed'"
        return local citype = cond("`percentile'" != "", "percentile", "normal")
        if "`cluster'" != "" return local cluster "`cluster'"
        if "`strata'" != "" return local strata "`strata'"
    }
    return scalar N_groups = `G'
    if `nby' == 0 {
        if !`inmat' {
            return scalar N = `Ntot'
            return scalar sumw = `Wtot'
        }
    }
    else {
        return scalar N = `Ntot'
        return scalar sum_w = `Wtot'
    }
    local snames
    forvalues j = 1/`nshown' {
        local snames `snames' `cineq_n`j''
    }
    return local statlist "`snames'"
    if "`bygroup'" != "" {
        return local bygroup "`bygroup'"
        return scalar N_subgroups = `nfine'
        return scalar subgroup_matrix = `submat'
        if `"`subfile'"' != "" return local subgroup_file `"`subfile'"'
    }
    if "`sources'" != "" return local sourcevars "`sources'"
    if "`by'" != "" return local by "`by'"
    if "`weight'" != "" {
        return local wtype "`weight'"
        return local wexp "= `wexp'"
    }
    return local varname "`inc'"
    return local cmd "cineq"
    quietly _ctools_lap __time_return __ct_start `__ct_start'

    if "`verbose'" != "" {
        * the shared ctools layout (cdestring's)
        local __c_total = scalar(_cineq_t_total)
        local __call_overhead = max(`__time_compute' - `__c_total', 0)
        local __stata_overhead = `__time_setup' + `__call_overhead' + `__time_display' + `__time_store' + `__time_return'
        di as text ""
        di as text "{hline 55}"
        di as text "cineq timing breakdown:"
        di as text "{hline 55}"
        di as text "  C plugin internals:"
        di as text "    Data load:              " as result %8.4f scalar(_cineq_t_load) " sec"
        di as text "    Sample:                 " as result %8.4f scalar(_cineq_t_sample) " sec"
        di as text "    Groups:                 " as result %8.4f scalar(_cineq_t_group) " sec"
        di as text "    Sort:                   " as result %8.4f scalar(_cineq_t_sort) " sec"
        di as text "    Statistics:             " as result %8.4f scalar(_cineq_t_stats) " sec"
        di as text "    Decomposition:          " as result %8.4f scalar(_cineq_t_decomp) " sec"
        di as text "    Bootstrap:              " as result %8.4f scalar(_cineq_t_boot) " sec"
        di as text "  {hline 53}"
        di as text "    C plugin total:         " as result %8.4f `__c_total' " sec"
        di as text ""
        di as text "  Stata overhead:"
        di as text "    Pre-plugin setup:       " as result %8.4f `__time_setup' " sec"
        di as text "    Plugin call overhead:   " as result %8.4f `__call_overhead' " sec"
        di as text "    Results and display:    " as result %8.4f `__time_display' " sec"
        di as text "    Dataset of results:     " as result %8.4f `__time_store' " sec"
        di as text "    Stored results:         " as result %8.4f `__time_return' " sec"
        di as text "  {hline 53}"
        di as text "    Stata overhead total:   " as result %8.4f `__stata_overhead' " sec"
        di as text "{hline 55}"
        di as text "    Wall clock total:       " as result %8.4f `__c_total' + `__stata_overhead' " sec"
        di as text "{hline 55}"
        di as text ""
        di as text "  Observations:             " as result `Ntot'
        di as text "  Groups:                   " as result `G'
        capture local __threads_max = scalar(_cineq_threads_max)
        if _rc == 0 {
            capture local __openmp_enabled = scalar(_cineq_openmp_enabled)
            if _rc != 0 local __openmp_enabled = 0
            di as text ""
            di as text "  Thread diagnostics:"
            di as text "    OpenMP enabled:         " as result %8.0f `__openmp_enabled'
            di as text "    Max threads available:  " as result %8.0f `__threads_max'
            di as text "{hline 55}"
        }
    }
    nobreak {
        if "`frname'" != "" {
            tempname previous
            capture confirm frame `frname'
            local exists = !_rc
            if `exists' frame rename `frname' `previous'
            capture noisily frame rename `staged' `frname'
            local rc = _rc
            if `rc' {
                if `exists' frame rename `previous' `frname'
                exit `rc'
            }
        }
        if "`clear'" != "" restore, not
    }
end

* The text of the by() values held by observation obs, as in the tables
program define _cineq_keytext, rclass
    syntax varlist, obs(integer)
    local text
    foreach v of local varlist {
        if substr("`: type `v''", 1, 3) == "str" local t = `v'[`obs']
        else {
            local x = `v'[`obs']
            local vl : value label `v'
            if "`vl'" != "" & !missing(`x') & `x' == floor(`x') local t : label `vl' `x'
            else local t = string(`x', "`: format `v''")
        }
        mata: st_local("text", st_local("text") + (strlen(st_local("text")) ? " " : "") + st_local("v") + " = " + strtrim(st_local("t")))
    }
    return local text `"`macval(text)'"'
end

* sumdist's table of one row of results: spec holds, for each of q, qrel,
* sh, cush and gl, the column of each group (0: none)
program define _cineq_sumdist
    syntax, Matrix(name) ROW(integer) NGroups(integer) SPEC(numlist integer >=0)
    di as txt "{hline 9}{c TT}{hline 55}"
    di as txt %8s "Group" " {c |}" %11s "Quantile" %11s "% of med." %11s "Share, %" %11s "L(p), %" %11s "GL(p)"
    di as txt "{hline 9}{c +}{hline 55}"
    forvalues j = 1/`ngroups' {
        local line
        local i 0
        foreach stem in q qrel sh cush gl {
            local c : word `=`i' * `ngroups' + `j'' of `spec'
            local ++i
            local t
            if `c' > 0 {
                local v = `matrix'[`row', `c']
                if inlist("`stem'", "qrel", "sh", "cush") local v = 100 * `v'
                if !missing(`v') local t = string(`v', "%10.3f")
            }
            local line `"`line' %11s "`t'""'
        }
        di as txt %8s "`j'" " {c |}" as res `line'
    }
    di as txt "{hline 9}{c BT}{hline 55}"
end

* The decomposition by source of one index for one group: rows first ..
* first + k of matrix (the sources, then the total), the index's six
* columns from column (the table shows share, index, correlation, share
* of the index and elasticity; r(sources) holds them all)
program define _cineq_sources
    syntax, Matrix(name) FIRST(integer) SOURces(varlist) COLumn(integer) INDEX(string) ///
        SHORrocks(integer)
    local lw 13
    foreach v in `sources' {
        local lw = max(`lw', udstrlen("`v'") + 2)
    }
    local lw = min(`lw', 24)
    local width = 5 * 10 + 10 * `shorrocks'
    di as txt "{hline `lw'}{c TT}{hline `width'}"
    local head `"%10s "Share" %10s "`=usubstr("`index'", 1, 9)'" %10s "Corr." %10s "% of ind." %10s "Elastic.""'
    if `shorrocks' local head `"`head' %10s "Shorrocks""'
    di as txt %`=`lw'-1's "Source" " {c |}" `head'
    di as txt "{hline `lw'}{c +}{hline `width'}"
    local r `first'
    foreach v in `sources' Total {
        if "`v'" == "Total" di as txt "{hline `lw'}{c +}{hline `width'}"
        local line
        foreach c in 2 `column' `=`column'+2' `=`column'+4' `=`column'+5' {
            local x = `matrix'[`r', `c']
            if `c' == `column' + 4 & !missing(`x') local x = 100 * `x'
            local t = cond(missing(`x'), "", string(`x', "%9.4f"))
            local line `"`line' %10s "`t'""'
        }
        if `shorrocks' {
            local x = `matrix'[`r', 3]
            local line `"`line' %10s "`=cond(missing(`x'), "", string(`x', "%9.4f"))'""'
        }
        di as txt %`=`lw'-1's "`=usubstr("`v'", 1, `lw' - 2)'" " {c |}" as res `line'
        local ++r
    }
    di as txt "{hline `lw'}{c BT}{hline `width'}"
end

* graph(lorenz|glorenz|pen): the curve of every group (or subgroup) from the
* ordinates at every percent, drawn from the numbers (scatteri), so that the
* data in memory are not touched
program define _cineq_graph
    syntax, Matrix(name) TYPE(string) VARname(string) OBSmat(name) NBY(integer) ///
        NGroups(integer) NFINE(integer) COLumns(numlist integer >0) [SUBmatrix(name) ///
        BY(string) BYgroup(string) *]
    * the curves: rows of the results, or of the subgroups
    local src `matrix'
    local off 0
    local nc `ngroups'
    if "`bygroup'" != "" {
        local src `submatrix'
        local off 9
        local nc `nfine'
    }
    if `nc' > 20 {
        di as error "graph() draws at most 20 curves; there are `nc' groups"
        exit 198
    }
    * the columns of the ordinates (1 .. 99 percent), the mean, min and max
    forvalues k = 1/99 {
        local c_`k' : word `k' of `columns'
    }
    local c_mean : word 100 of `columns'
    local c_min : word 101 of `columns'
    local c_max : word 102 of `columns'
    local plots
    local order
    forvalues r = 1/`nc' {
        local m = `src'[`r', `off' + `c_mean']
        if "`type'" == "lorenz" local pts "0 0"
        else if "`type'" == "glorenz" local pts "0 0"
        else local pts "`=string(`src'[`r', `off' + `c_min'], "%12.0g")' 0"
        forvalues k = 1/99 {
            local y = `src'[`r', `off' + `c_`k'']
            if !missing(`y') local pts `pts' `=string(`y', "%12.0g")' `=`k'/100'
        }
        if "`type'" == "lorenz" local pts `pts' 1 1
        else if "`type'" == "glorenz" local pts `pts' `=string(`m', "%12.0g")' 1
        else local pts `pts' `=string(`src'[`r', `off' + `c_max'], "%12.0g")' 1
        local plots `plots' (scatteri `pts', recast(line))
        * the label: the group's values
        local lab
        if "`bygroup'" != "" {
            local o = `submatrix'[`r', 2]
            _cineq_keytext `by' `bygroup', obs(`o')
            local lab = r(text)
        }
        else if `nby' {
            _cineq_keytext `by', obs(`=`obsmat'[`r', 1]')
            local lab = r(text)
        }
        local order `"`macval(order)' `r' `"`macval(lab)'"'"'
    }
    local legend legend(off)
    if `nc' > 1 local legend legend(order(`macval(order)'))
    if "`type'" == "lorenz" {
        twoway `plots' (function y = x, range(0 1) lpattern(dash)), ///
            xtitle("Cumulative population share") ytitle("Cumulative share of `varname'") ///
            title("Lorenz curve") aspectratio(1) `macval(legend)' `options'
    }
    else if "`type'" == "glorenz" {
        twoway `plots', xtitle("Cumulative population share") ///
            ytitle("Generalized Lorenz ordinate of `varname'") title("Generalized Lorenz curve") ///
            `macval(legend)' `options'
    }
    else {
        twoway `plots', xtitle("Population share") ytitle("`varname'") ///
            title("Pen's parade (quantile function)") `macval(legend)' `options'
    }
end

* Reproduce the Jenkins detail table only on an explicit reference request.
* Mark the input range before any subgroup sort and never reevaluate if.
program define _cineq_detail, sortpreserve
    version 14.1
    syntax varname [in] [, BYgroup(varname) MARKer(varname) WVar(varname) NONPOSitive]
    tempvar selected
    mark `selected' `in'
    if "`marker'" != "" quietly replace `selected' = 0 if !`marker'
    if "`nonpositive'" == "" quietly replace `selected' = 0 if `varlist' <= 0
    if "`bygroup'" != "" markout `selected' `bygroup', strok
    if "`wvar'" == "" local wvar 1
    di as txt "Summary statistics for distribution of `varlist': all valid cases"
    summarize `varlist' [aw=`wvar'] if `selected', detail
    if "`bygroup'" != "" {
        di as txt "Subgroup summary statistics, for each subgroup k = 1,...,K:"
        bysort `bygroup': summarize `varlist' [aw=`wvar'] if `selected', detail
    }
end

* Avoid the additional Stata matrices and per-level macros when only
* the long table is needed. The plugin already has all subgroup rows.
program define _cineq_subopt, sclass
    syntax anything(name=file id="filename") [, REPLACE NOMATrix]
    _cineq_saveopt `macval(file)', `replace'
    sreturn local nomatrix `nomatrix'
end

* saving(filename [, replace])
program define _cineq_saveopt, sclass
    syntax anything(name=file id="filename") [, REPLACE]
    local file `file'
    mata: st_local("file", st_local("file") + (pathsuffix(st_local("file")) == "" ? ".dta" : ""))
    sreturn local file `"`file'"'
    sreturn local replace `replace'
end

* frame(name [, replace])
program define _cineq_frameopt, sclass
    syntax name(name=name id="frame name") [, REPLACE]
    sreturn local name `name'
    sreturn local replace `replace'
end

* The statistics of one row, one per line: estimate, and with a bootstrap
* its standard error and confidence interval
program define _cineq_list
    syntax, Matrix(name) COLumns(numlist integer) LABels(string asis) FORMats(string) ///
        [SE(name) LB(name) UB(name) LEVel(real 95) CItype(string)]
    local boot = "`se'" != ""
    local lw 14
    foreach lab of local labels {
        if ustrlen(`"`lab'"') + 1 > `lw' local lw = min(ustrlen(`"`lab'"') + 1, 24)
    }
    local rest = cond(`boot', 49, 12)
    di as txt "{hline `lw'}{c TT}{hline `rest'}"
    if `boot' {
        local cil = cond("`citype'" == "percentile", "percentile", "normal")
        di as txt %`lw's "Statistic " "{c |}" %11s "Estimate" %12s "Std. err." %25s "[`=string(`level')'% conf. interval]"
        di as txt %`lw's "" "{c |}" %48s "(`cil')"
    }
    else di as txt %`lw's "Statistic " "{c |}" %11s "Estimate"
    di as txt "{hline `lw'}{c +}{hline `rest'}"
    local i 0
    foreach c of local columns {
        local ++i
        local lab : word `i' of `labels'
        local fmt : word `i' of `formats'
        local lab = usubstr(`"`lab'"', 1, `lw' - 1)
        local e = string(`matrix'[1, `c'], "`fmt'")
        if `boot' {
            local s = string(`se'[1, `c'], "`fmt'")
            local l = string(`lb'[1, `c'], "`fmt'")
            local u = string(`ub'[1, `c'], "`fmt'")
            di as txt %`lw's `"`lab' "' "{c |}" as res %11s "`e'" %12s "`s'" %13s "`l'" %12s "`u'"
        }
        else di as txt %`lw's `"`lab' "' "{c |}" as res %11s "`e'"
    }
    di as txt "{hline `lw'}{c BT}{hline `rest'}"
end

* The decomposition of the statistics of one row: spec holds four column
* numbers per statistic (total, within, between, overlap or 0)
program define _cineq_decomp
    syntax, Matrix(name) SPEC(numlist integer >=0) LABels(string asis) FORMats(string) [SE(name)]
    local boot = "`se'" != ""
    local lw 14
    di as txt "{hline `lw'}{c TT}{hline 48}"
    di as txt %`lw's "Statistic " "{c |}" %12s "Total" %12s "Within" %12s "Between" %12s "Overlap"
    di as txt "{hline `lw'}{c +}{hline 48}"
    local n : word count `spec'
    local i 0
    forvalues at = 1(4)`n' {
        local ++i
        local lab : word `i' of `labels'
        local fmt : word `i' of `formats'
        local line
        local sline
        forvalues p = 0/3 {
            local c : word `=`at' + `p'' of `spec'
            local e
            local s
            if `c' > 0 {
                local e = string(`matrix'[1, `c'], "`fmt'")
                if `boot' local s = "(" + string(`se'[1, `c'], "`fmt'") + ")"
            }
            local line `"`line' as res %12s "`e'""'
            local sline `"`sline' as res %12s "`s'""'
        }
        di as txt %`lw's `"`=usubstr(`"`lab'"', 1, `lw' - 1)' "' "{c |}" `line'
        if `boot' di as txt %`lw's "" "{c |}" `sline'
    }
    di as txt "{hline `lw'}{c BT}{hline 48}"
end

* A table with one row per row of matrix: first the key variables, read at
* the observation in column obscol of obsmat, then the listed columns.
* Columns that do not fit the line go to further tables.
program define _cineq_table
    syntax, Matrix(name) COLumns(numlist integer) LABels(string asis) FORMats(string) ///
        [KEYs(varlist) OBSmat(name) OBScol(integer 1) SE(name)]
    local rows = rowsof(`matrix')
    local boot = "`se'" != ""
    * the key texts and their widths
    local nk : word count `keys'
    local k 0
    foreach v of local keys {
        local ++k
        local kw`k' = max(udstrlen("`v'"), 4)
        local isstr`k' = substr("`: type `v''", 1, 3) == "str"
        local vl`k' : value label `v'
        local vf`k' : format `v'
    }
    forvalues r = 1/`rows' {
        local o = `obsmat'[`r', `obscol']
        local k 0
        foreach v of local keys {
            local ++k
            if `isstr`k'' local t = `v'[`o']
            else {
                local x = `v'[`o']
                if "`vl`k''" != "" & !missing(`x') & `x' == floor(`x') local t : label `vl`k'' `x'
                else local t = string(`x', "`vf`k''")
            }
            * (in Mata: the text can hold quotes that end a string literal)
            mata: st_local("t", usubstr(st_local("t"), 1, 24))
            mata: st_local("kw`k'", strofreal(max((`kw`k'', udstrlen(st_local("t"))))))
            local t`r'_`k' : copy local t
        }
    }
    local keyw 0
    forvalues k = 1/`nk' {
        local keyw = `keyw' + `kw`k'' + 1
    }
    if `nk' == 0 local keyw 1
    * column widths, and blocks of columns that fit the line; the width a
    * column's format prints (9 for %9.4f; 9 when the format has none)
    local i 0
    foreach c of local columns {
        local ++i
        local lab : word `i' of `labels'
        local fmt : word `i' of `formats'
        local fw`i' 9
        if regexm("`fmt'", "^%-?0?([0-9]+)") local fw`i' = real(regexs(1))
        local cw`i' = max(11, udstrlen(`"`lab'"') + 2, `fw`i'' + 2)
        local col`i' `c'
        local fmt`i' `fmt'
    }
    local ncol `i'
    local avail = c(linesize) - `keyw' - 2
    local first 1
    while `first' <= `ncol' {
        local last `first'
        local used `cw`first''
        * (Stata evaluates both sides of &: test the next width on its own)
        while `last' < `ncol' {
            local nx = `last' + 1
            if `used' + `cw`nx'' > `avail' continue, break
            local last `nx'
            local used = `used' + `cw`nx''
        }
        * header: the key names, then the column labels
        local head
        local k 0
        foreach v of local keys {
            local ++k
            local head `"`head' %`kw`k''s "`v'" " ""'
        }
        if `nk' == 0 local head `"" ""'
        local head `"`head' "{c |}""'
        forvalues i = `first'/`last' {
            local lab : word `i' of `labels'
            local head `"`head' %`cw`i''s `"`lab'"'"'
        }
        di as txt "{hline `keyw'}{c TT}{hline `used'}"
        di as txt `head'
        di as txt "{hline `keyw'}{c +}{hline `used'}"
        * one template per block, the row number @R put in per row: cheaper
        * than formatting each cell into a macro
        local tmpl
        local stmpl
        forvalues i = `first'/`last' {
            local tmpl `"`tmpl' _skip(`=`cw`i'' - `fw`i''') `fmt`i'' `matrix'[@R,`col`i'']"'
            if `boot' local stmpl `"`stmpl' %`cw`i''s ("(" + strtrim(string(`se'[@R,`col`i''], "`fmt`i''")) + ")")"'
        }
        local blank
        forvalues k = 1/`nk' {
            local blank `"`blank' %`kw`k''s "" " ""'
        }
        if `nk' == 0 local blank `"" ""'
        * the key texts are shown from string scalars, set for each row
        local line
        forvalues k = 1/`nk' {
            tempname ks`k'
            local line `"`line' %`kw`k''s `ks`k'' " ""'
        }
        if `nk' == 0 local line `"" ""'
        forvalues r = 1/`rows' {
            forvalues k = 1/`nk' {
                mata: st_strscalar("`ks`k''", st_local("t`r'_`k'"))
            }
            local cells : subinstr local tmpl "@R" "`r'", all
            di as txt `line' "{c |}" as res `cells'
            if `boot' {
                local cells : subinstr local stmpl "@R" "`r'", all
                di as txt `blank' "{c |}" as res `cells'
            }
        }
        di as txt "{hline `keyw'}{c BT}{hline `used'}"
        local first = `last' + 1
    }
end

* ctools-helpers:begin (generated by scripts/sync_release.py from src/ado; edit those files)
* Normalize a local file path lexically, including relative dot components.
program define _ctools_abspath
    version 14.1
    args result filename
    mata: st_local("filename", _ctools_abspath(pwd(),st_local("filename")))
    c_local `result' `"`macval(filename)'"'
end

capture mata: mata drop _ctools_abspath()
mata:
/* An absolute path from the working directory and a relative path, made as
   Stata 16's path resolution makes it (which Stata 14.1 lacks): forward
   slashes, no empty, . or .. components, no trailing slash. */
string scalar _ctools_abspath(string scalar base, string scalar f)
{
    string scalar s, prefix, part
    string rowvector stack
    real scalar at
    s = subinstr(pathisabs(f) ? f : base + "/" + f, "\", "/", .)
    prefix = ""
    if (substr(s, 1, 2) == "//") prefix = "//"
    else if (substr(s, 1, 1) == "/") prefix = "/"
    else if (regexm(s, "^[A-Za-z]:")) {
        prefix = substr(s, 1, 2) + "/"
        s = substr(s, 3, .)
    }
    stack = J(1, 0, "")
    while (s != "") {
        at = strpos(s, "/")
        if (at) {
            part = substr(s, 1, at - 1)
            s = substr(s, at + 1, .)
        }
        else {
            part = s
            s = ""
        }
        if (part == "" | part == ".") continue
        if (part == "..") {
            if (cols(stack)) stack = cols(stack) > 1 ? stack[1..cols(stack) - 1] : J(1, 0, "")
            continue
        }
        stack = (stack, part)
    }
    return(prefix + invtokens(stack, "/"))
}
end

* Private monotonic timestamp in seconds; no public Stata timer IDs.
program define _ctools_clock
    version 14.1
    args target
    tempname held
    _return hold `held'
    capture noisily {
        * Once registered, this plugin stays loaded for the Stata session.
        * Resolve its path and check its protocol only on first use (or
        * after discard), rather than searching the ado-path at every lap.
        capture plugin call ctools_clock_plugin, "clock"
        if _rc {
            _ctools_load
            capture program ctools_clock_plugin, plugin using("`__ctools_plugin'")
            if _rc != 0 & _rc != 110 exit _rc
            plugin call ctools_clock_plugin, "clock"
        }
    }
    local rc = _rc
    _return restore `held'
    if `rc' exit `rc'
    c_local `target' `ctools_clock_value'
end

* ctools: seconds since the previous lap of a caller-local wall clock
* _ctools_lap <target> <clock> <clock value> stores the elapsed seconds in the
* caller's local <target> and restarts the clock, a local the caller starts
* with _ctools_clock <clock> and passes back expanded:
*     _ctools_clock __ct_lap
*     ...
*     _ctools_lap __time_setup __ct_lap `__ct_lap'
program define _ctools_lap
    version 14.1
    args target clock start
    quietly _ctools_clock now
    c_local `target' = `now' - `start'
    c_local `clock' `now'
end

* Shared plugin loader and identity contract
program define _ctools_load
    version 14.1
    * Not rclass, and findfile's r() is undone, so the caller's r() survives;
    * identity comes back through c_local.
    local __os = c(os)
    local __machine = c(machine_type)
    local __is_mac = 0
    if "`__os'" == "MacOSX" {
        local __is_mac = 1
    }
    else if strpos(lower("`__machine'"), "mac") > 0 {
        local __is_mac = 1
    }

    local __plugin = ""
    if "`__os'" == "Windows" {
        local __plugin "ctools_windows.plugin"
    }
    else if `__is_mac' {
        local __is_arm = 0
        if strpos(lower("`__machine'"), "apple") > 0 | strpos(lower("`__machine'"), "arm") > 0 | strpos(lower("`__machine'"), "silicon") > 0 {
            local __is_arm = 1
        }
        if `__is_arm' == 0 & !strpos(lower("`__machine'"), "intel") & !strpos(lower("`__machine'"), "x86") {
            tempfile __archfile
            quietly shell uname -m > "`__archfile'" 2>&1
            tempname __fh
            file open `__fh' using "`__archfile'", read text
            file read `__fh' __archline
            file close `__fh'
            capture erase "`__archfile'"
            if strpos("`__archline'", "arm64") > 0 {
                local __is_arm = 1
            }
        }
        if `__is_arm' {
            local __plugin "ctools_mac_arm.plugin"
        }
        else {
            local __plugin "ctools_mac_x86.plugin"
        }
    }
    else if "`__os'" == "Unix" {
        local __plugin "ctools_linux.plugin"
    }
    else {
        local __plugin "ctools.plugin"
    }

    * The ado/plugin argument protocol, stamped from config/release.json.
    local __ado_protocol "12"
    local __reinstall `"net install ctools, from("https://raw.githubusercontent.com/mdroste/stata-ctools/main/build") replace"'

    tempname __rhold
    _return hold `__rhold'
    capture findfile `__plugin'
    local __found = (_rc == 0)
    local __path `"`r(fn)'"'
    _return restore `__rhold'
    local __wanted "`__plugin'"
    if !`__found' & "`__plugin'" != "ctools.plugin" local __plugin "ctools.plugin"
    capture program ctools_plugin, plugin using("`__plugin'")
    local __load_rc = _rc
    if `__load_rc' != 0 & `__load_rc' != 110 {
        di as error "ctools: could not load the plugin `__plugin'"
        di as error `"  Stata reports c(os) "`__os'" and c(machine_type) "`__machine'"; ctools selected `__wanted'."'
        if `__found' di as error `"  The plugin file is `__path'."'
        else di as error "  `__wanted' was not found on the ado-path; reinstall ctools."
        di as error "  Stata's plugin loader reported:"
        capture noisily program ctools_plugin, plugin using("`__plugin'")
        if "`__os'" == "Unix" & !`__is_mac' {
            di as error "  The distribution Linux plugin needs x86-64 and glibc 2.17 or later; OpenMP is linked statically."
            di as error "  Run ldd -r on the plugin to inspect missing libraries or symbols."
        }
        else if `__is_mac' {
            di as error "  On macOS, check that the plugin is the notarized ctools release and is not quarantined."
        }
        di as error "  See https://github.com/mdroste/stata-ctools/blob/main/docs/INSTALLATION.md#troubleshooting"
        exit `__load_rc'
    }
    local ctools_plugin_hdfe_screen
    local ctools_plugin_hdfe_markout
    local ctools_plugin_hdfe_fvlevels
    capture plugin call ctools_plugin, "version"
    local __id_rc = _rc
    if `__id_rc' | "`ctools_plugin_protocol'" != "`__ado_protocol'" {
        local __has = cond("`ctools_plugin_protocol'" == "", "none", "`ctools_plugin_protocol'")
        di as error "ctools: the plugin `__plugin' does not match the installed ado files."
        local __ident = cond("`ctools_plugin_version'" == "", "", " (plugin version `ctools_plugin_version', revision `ctools_plugin_revision')")
        di as error "  The ado files need plugin protocol `__ado_protocol'; the loaded plugin reports `__has'`__ident'."
        di as error "  Reinstall ctools so its ado files and plugins come from the same release:"
        di as error `"    `__reinstall'"'
        di as error "  Then restart Stata, because a plugin stays loaded until Stata exits."
        exit 9
    }
    * Stata keeps a loaded plugin until it exits: ctools, update checks this
    * (Windows cannot replace a loaded plugin file)
    global CTOOLS_PLUGIN_LOADED 1
    c_local __ctools_plugin "`__plugin'"
    c_local __ctools_plugin_version "`ctools_plugin_version'"
    c_local __ctools_plugin_revision "`ctools_plugin_revision'"
    c_local __ctools_plugin_protocol "`ctools_plugin_protocol'"
    c_local __ctools_plugin_hdfe_screen = ("`ctools_plugin_hdfe_screen'" == "1")
    c_local __ctools_plugin_hdfe_markout = ("`ctools_plugin_hdfe_markout'" == "1")
    c_local __ctools_plugin_hdfe_fvlevels = ("`ctools_plugin_hdfe_fvlevels'" == "1")
    capture confirm number 0
end

* Stata's mark for an if condition, evaluated by the plugin on all threads.
* _ctools_mark newvar if exp [in range]
* newvar gets 1 for the observations in the sample and 0 for the others, as
* after mark (1.9 ms instead of 6.3 for a million rows and one comparison,
* 3.4 instead of 12.4 for a string). From 100,000 observations a condition of the grammar of cgenerate is
* evaluated in C; mark does the rest, and every error. Not for a program that
* runs under by with byable(recall), where mark also selects the group. The
* caller passes the condition through macval(), so that dollar signs and left
* quotes in its string literals survive.
program define _ctools_mark
    version 14.1
    if _N >= 100000 & c(k) & "$CTOOLS_mark" != "stata" {
        capture program list ctools_plugin
        if _rc {
            capture _ctools_load
            if !_rc capture program ctools_plugin, plugin using("`__ctools_plugin'")
        }
    }
    _ctools_mark_loaded `macval(0)'
end

* Evaluate a qualifier after the caller has registered the plugin.
program define _ctools_mark_loaded
    version 14.1
    gettoken touse 0 : 0
    local _ctm_ok
    if _N >= 100000 & c(k) & "$CTOOLS_mark" != "stata" {
        capture plugin call ctools_plugin, "mark scan"
        if _rc local _ctm_ok
    }
    local names
    local __ctools_strw
    if "`_ctm_ok'" != "" {
        * a name is a variable, by its exact name and not strL, or a scalar
        foreach v of local _ctm_vars {
            capture confirm variable `v', exact
            if _rc {
                capture confirm variable `v'
                if _rc capture confirm scalar `v'
                else capture error 1
                if _rc {
                    local _ctm_ok
                    continue, break
                }
                local _ctm_scalars `_ctm_scalars' `v'
                continue
            }
            local type : type `v'
            if "`type'" == "strL" {
                local _ctm_ok
                continue, break
            }
            local names `names' `v'
            local width = cond(substr("`type'", 1, 3) == "str", substr("`type'", 4, .), "0")
            local __ctools_strw "`__ctools_strw'`width',"
        }
    }
    if "`_ctm_ok'" != "" {
        * Stata parses each literal once, into a scalar the plugin reads
        local values
        foreach literal of local _ctm_literals {
            tempname value
            capture scalar `value' = `literal'
            if _rc {
                local _ctm_ok
                continue, break
            }
            local values `values' `value'
        }
        local _ctm_scalars `values' `_ctm_scalars'
    }
    local _ctm_done
    if "`_ctm_ok'" != "" {
        local _ctm_vars `names' `touse'
        local __ctools_strw "`__ctools_strw'0"
        nobreak {
            capture confirm new variable `touse'
            if !_rc {
                capture mata: (void) st_addvar("byte", st_local("touse"), 1)
                if !_rc capture plugin call ctools_plugin `_ctm_vars', "mark fill"
                if _rc | "`_ctm_done'" == "" {
                    local _ctm_done
                    capture drop `touse'
                }
            }
        }
    }
    if "`_ctm_done'" == "" {
        mark `touse' `macval(0)'
    }
end

* Protect caller scalars and matrices while the fixed-name plugin interface runs.
* The saved objects live only until the
* matching restore, including across nested invocations of the same command.
program define _ctools_protect
    version 14.1
    args command holder
    if "`command'" == "restore" {
        if "`holder'" == "" exit
        mata: _ctools_putback(`holder')
        mata: mata drop `holder'
        exit
    }
    local scalars
    local matrices
    foreach prefix in _`command'_ __`command'_ {
        local ss : all scalars "`prefix'*"
        local mm : all matrices "`prefix'*"
        local scalars `scalars' `ss'
        local matrices `matrices' `mm'
    }
    if "`scalars'`matrices'" == "" {
        c_local __ct_saved
        exit
    }
    * Only allocate storage on collisions. Reserve a distinct Mata name even
    * when a nested command has the same Stata temporary name.
    local i 0
    local busy 1
    while `busy' {
        local ++i
        local holder _ctools_backup_`i'
        mata: st_local("busy", strofreal(findexternal(st_local("holder")) != NULL))
    }
    mata: `holder' = _ctools_getbackup(tokens(st_local("scalars")), tokens(st_local("matrices")))
    c_local __ct_saved `holder'
end

capture mata: mata drop _ctools_getbackup()
capture mata: mata drop _ctools_putback()
mata:
transmorphic scalar _ctools_getbackup(string rowvector ss, string rowvector mm)
{
    transmorphic scalar saved
    real scalar i
    saved = asarray_create()
    asarray(saved, "scalars", ss)
    asarray(saved, "matrices", mm)
    for (i=1; i<=cols(ss); i++) {
        if (length(st_numscalar(ss[i]))) asarray(saved, "s"+ss[i], st_numscalar(ss[i]))
        else asarray(saved, "s"+ss[i], st_strscalar(ss[i]))
    }
    for (i=1; i<=cols(mm); i++) {
        asarray(saved, "m"+mm[i], st_matrix(mm[i]))
        asarray(saved, "r"+mm[i], st_matrixrowstripe(mm[i]))
        asarray(saved, "c"+mm[i], st_matrixcolstripe(mm[i]))
    }
    return(saved)
}
void _ctools_putback(transmorphic scalar saved)
{
    string rowvector ss, mm
    real scalar i
    transmorphic matrix value
    ss = asarray(saved, "scalars")
    mm = asarray(saved, "matrices")
    for (i=1; i<=cols(ss); i++) {
        value = asarray(saved, "s"+ss[i])
        if (eltype(value) == "real") st_numscalar(ss[i], value)
        else st_strscalar(ss[i], value)
    }
    for (i=1; i<=cols(mm); i++) {
        st_matrix(mm[i], asarray(saved, "m"+mm[i]))
        st_matrixrowstripe(mm[i], asarray(saved, "r"+mm[i]))
        st_matrixcolstripe(mm[i], asarray(saved, "c"+mm[i]))
    }
}
end

* _ctools_strw — set string width metadata for ctools flat buffer optimization
* 
* Usage:  _ctools_strw varlist
* 
* Sets local __ctools_strw in CALLER's scope containing comma-separated
* string variable widths (0 = numeric or strL, >0 = str width e.g. 17 for str17).
* The ctools C plugin reads this local automatically via SF_macro_use
* to enable flat buffer string I/O (eliminates per-string strlen, memcpy,
* and arena atomic CAS overhead).
* 
* Example:
* _ctools_strw `allvars'
* plugin call ctools_plugin `allvars', "mycommand args"
* * C plugin automatically detects __ctools_strw local

capture mata: mata drop _ctools_strw_list()
mata:
void _ctools_strw_list()
{
    string rowvector names, widths
    string scalar type
    real scalar j

    names = tokens(st_local("varlist"))
    widths = J(1, cols(names), "0")
    for (j = 1; j <= cols(names); j++) {
        type = st_vartype(names[j])
        if (substr(type, 1, 3) == "str" & type != "strL")
            widths[j] = substr(type, 4, .)
    }
    st_local("__strw", invtokens(widths, ","))
}
end

program define _ctools_strw
    syntax varlist
    mata: _ctools_strw_list()
    c_local __ctools_strw `__strw'
end
* ctools-helpers:end
