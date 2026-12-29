*! version 1.7.1 20261227 github.com/mdroste/stata-ctools
*! C-accelerated nearest neighbors and geodetic distances (ctools)
*! original: geonear 2.0.3 (September 4, 2019) by Robert Picard
*! original: geodist 1.1.0 (June 18, 2019) by Robert Picard
*! original: see help cgeonear for details

* Mata helpers: what the plugin cannot reach through Stata's plugin
* interface (variable creation, labels, characteristics and notes). The
* distances and the neighbors are found in the plugin.
capture mata: mata drop _cgeonear_labels_define()
capture mata: mata drop _cgeonear_stash()
capture mata: mata drop _cgeonear_fetch()
capture mata: mata drop _cgeonear_chars()
capture mata: mata drop _cgeonear_set_chars()
capture mata: mata drop _cgeonear_merge_dta()
capture mata: mata drop _cgeonear_hold_labels()
capture mata: mata drop _cgeonear_define_labels()
capture mata: mata drop _cgeonear_hold_var()
capture mata: mata drop _cgeonear_apply_var()
mata:

void _cgeonear_labels_define(string scalar name, real colvector values, string colvector text)
{
    real scalar j
    st_vlmodify(name,values,text)
    // Mata deletes empty mappings. The native command creates them; only
    // a validated label identifier, numeric code and literal empty text enter it.
    for(j=1;j<=rows(values);j++) if(text[j]=="")
        stata("label define "+name+" "+strofreal(values[j],"%21.0g")+" "+char(34)+char(34)+", modify")
}

/* Metadata held between the data of the two files, in one external */
void _cgeonear_stash(string scalar key, transmorphic value)
{
    pointer() scalar p

    if ((p = findexternal("__cgeonear_meta")) == NULL) {
        p = crexternal("__cgeonear_meta")
        *p = asarray_create()
    }
    asarray(*p, key, value)
}

transmorphic _cgeonear_fetch(string scalar key)
{
    pointer() scalar p

    p = findexternal("__cgeonear_meta")
    if (p == NULL) return(J(0, 2, ""))
    if (!asarray_contains(*p, key)) return(J(0, 2, ""))
    return(asarray(*p, key))
}

/* The characteristics of name (_dta or a variable), in Stata's order */
string matrix _cgeonear_chars(string scalar name)
{
    string rowvector c
    string matrix out
    real scalar j

    c = tokens(st_macroexpand("`" + ": char " + name + "[]" + "'"))
    out = J(cols(c), 2, "")
    for (j = 1; j <= cols(c); j++) {
        out[j, 1] = c[j]
        out[j, 2] = st_global(name + "[" + c[j] + "]")
    }
    return(out)
}

/* Define characteristics; Stata lists them newest first, so defining them
   from the end of the list leaves the list as it was */
void _cgeonear_set_chars(string scalar name, string matrix c)
{
    real scalar j

    for (j = rows(c); j >= 1; j--) st_global(name + "[" + c[j, 1] + "]", c[j, 2])
}

/* What merging the neighbor file's dataset characteristics does to those
   in memory (geonear's last step): its notes are appended unless the same
   text is already a note, its other characteristics are added where the
   data have none of that name */
void _cgeonear_merge_dta()
{
    string matrix c
    string scalar name, text
    real scalar j, k, n, isnote, dup

    c = _cgeonear_fetch("n_dta")
    n = strtoreal(st_global("_dta[note0]"))
    if (missing(n)) n = 0
    for (j = 1; j <= rows(c); j++) {
        name = c[j, 1]
        isnote = regexm(name, "^note[0-9]+$")
        if (name == "note0") continue
        if (isnote) {
            text = c[j, 2]
            dup = 0
            for (k = 1; k <= n; k++) {
                if (st_global("_dta[note" + strofreal(k) + "]") == text) {
                    dup = 1
                    break
                }
            }
            if (dup) continue
            n++
            st_global("_dta[note" + strofreal(n) + "]", text)
            st_global("_dta[note0]", strofreal(n))
            continue
        }
        if (st_global("_dta[" + name + "]") == "") st_global("_dta[" + name + "]", c[j, 2])
    }
}

/* The value labels attached to vars, kept under key */
void _cgeonear_hold_labels(string scalar key, string rowvector vars)
{
    string colvector names, text
    real colvector values
    string scalar lab
    real scalar j, n

    names = J(cols(vars), 1, "")
    n = 0
    for (j = 1; j <= cols(vars); j++) {
        lab = st_varvaluelabel(vars[j])
        if (lab == "" | anyof(names, lab)) continue
        if (!st_vlexists(lab)) continue
        names[++n] = lab
        st_vlload(lab, values, text)
        _cgeonear_stash(key + ":v:" + lab, values)
        _cgeonear_stash(key + ":t:" + lab, text)
    }
    _cgeonear_stash(key, n ? names[|1 \ n|] : J(0, 1, ""))
}

/* Define the labels held under key that the data do not have */
void _cgeonear_define_labels(string scalar key)
{
    string colvector names
    real scalar j

    names = _cgeonear_fetch(key)
    for (j = 1; j <= rows(names); j++) {
        if (st_vlexists(names[j])) continue
        _cgeonear_labels_define(names[j], _cgeonear_fetch(key + ":v:" + names[j]),
            _cgeonear_fetch(key + ":t:" + names[j]))
    }
}

/* What describes variable v: type, format, label, value label and
   characteristics, kept under key */
void _cgeonear_hold_var(string scalar key, string scalar v)
{
    _cgeonear_stash(key + ":desc", (st_vartype(v), st_varformat(v), st_varlabel(v),
        st_varvaluelabel(v)))
    _cgeonear_stash(key + ":chars", _cgeonear_chars(v))
}

void _cgeonear_apply_var(string scalar key, string scalar v)
{
    string rowvector desc

    desc = _cgeonear_fetch(key + ":desc")
    st_varformat(v, desc[2])
    st_varlabel(v, desc[3])
    if (desc[4] != "") st_varvaluelabel(v, desc[4])
    _cgeonear_set_chars(v, _cgeonear_fetch(key + ":chars"))
}
end

program define cgeonear, rclass
    version 14.1
    _ctools_protect cgeonear
    nobreak {
        capture noisily break version `=_caller()': _cgeonear_run `macval(0)'
        local __ct_rc = _rc
        if "`__ct_saved'" != "" _ctools_protect restore `__ct_saved'
    }
    return add
    exit `__ct_rc'
end

program define _cgeonear_run, rclass
    version 14.1
    * Two forms. With a using file (or neighbors()), geonear's: the nearest
    * neighbors of each base location. With four coordinates, geodist's: the
    * distance between two points, in each observation or once.
    capture syntax anything [if] [in] [using/] [, Neighbors(string) COMPAT(string) *]
    if _rc local near = strpos(`" `macval(0)' "', " using ") > 0
    * neighbors() without a using file is geonear's form unless four
    * coordinates are given: geodist's syntax then rejects the option
    else local near = `"`using'"' != "" | (`"`neighbors'"' != "" & `: word count `anything'' != 4)
    if `near' {
        * The pin also accepts strL neighbor IDs (and strL bases in long
        * form). Never inspect the using file twice to decide on dispatch.
        if "`compat'" != "" {
            if "`compat'" != "geonear" error 198
            _parse comma lhs rhs : 0
            local 0 `"`macval(rhs)'"'
            syntax , COMPAT(string) [*]
            version `=_caller()': geonear `macval(lhs)', `macval(options)'
            exit
        }
        * Break is recognized only inside _cgeonear_impl. A failure leaves
        * the data as they were: the plugin frees what it holds, and the
        * wide-form variables made for the results are dropped.
        nobreak {
            macro drop CTOOLS_cgeonear_plugin
            local cgeonear_newvars
            local cgeonear_stage ""
            local original_frame ""
            if c(stata_version)>=16 local original_frame "`c(frame)'"
            capture noisily break _cgeonear_impl `macval(0)'
            local rc = _rc
            if "`original_frame'"!="" frame change `original_frame'
            if "`cgeonear_stage'"!="" capture frame drop `cgeonear_stage'
            if `rc' {
                if "$CTOOLS_cgeonear_plugin" != "" {
                    capture program ctools_plugin, plugin using("$CTOOLS_cgeonear_plugin")
                    capture plugin call ctools_plugin, "cgeonear clear"
                }
                if "`cgeonear_newvars'" != "" capture drop `cgeonear_newvars'
            }
            macro drop CTOOLS_cgeonear_plugin
            capture mata: mata drop __cgeonear_meta
            _ctools_cleanup cgeonear
            if `rc' exit `rc'
            if "`cgeonear_skipped'" != "" return local skipped "`cgeonear_skipped'"
            if "`cgeonear_tied'" != "" {
                return scalar tied_bases = `cgeonear_tied'
                return scalar failed_pairs = `cgeonear_failed'
            }
        }
        exit
    }
    _ctools_cleanup cgeonear
    capture noisily _cgeonear_dist `macval(0)'
    local rc = _rc
    if !`rc' & "`cgeonear_dscalar'" != "" {
        return scalar distance = scalar(__cgeonear_dd)
        if "`cgeonear_diter'" != "" return scalar iterations = `cgeonear_diter'
    }
    _ctools_cleanup cgeonear
    if `rc' exit `rc'
end

program define _cgeonear_impl
    version 14.1
    syntax varlist(min=3 max=3) using/ , Neighbors(namelist min=3 max=3) ///
        [ ///
        MIles Ellipsoid a(string) f(string) Ignoreself RAdius(string) ///
        NEArcount(integer 1) Genstub(name) REport(numlist max=1 >=0) ///
        MAxbases(string) ///
        WIDe LOng Ops(numlist max=1 integer >0) WIThin(numlist max=1 >0) ///
        LImit(numlist max=1 integer >0) ///
        Verbose THReads(integer 0) ///
        ]
    quietly _ctools_clock __ct_start
    local __ct_lap `__ct_start'
    if !inrange(`threads', 0, 256) {
        di as error "threads() must be between 0 and 256"
        exit 198
    }
    if _N > 2147483647 {
        di as error "ctools does not support datasets exceeding 2^31 (2.147 billion) observations"
        di as error "This is a limitation of Stata's plugin API"
        exit 920
    }
    _ctools_cleanup cgeonear

    * geonear's checks, in its order and with its messages. report(), ops()
    * and maxbases() steer geonear's regions; they are accepted and change
    * nothing here.
    if "`wide'" != "" & "`long'" != "" {
        dis as err "wide and long cannot be combined"
        exit 198
    }
    local wide = cond("`long'" == "", 1, 0)
    if `wide' {
        if `nearcount' < 1 {
            dis as err "value must be >= 1 : option nearcount(`nearcount')"
            exit 198
        }
        if "`genstub'" == "" local genstub nid
        if "`within'`limit'" != "" {
            dis as err "long form option(s) not allowed"
            exit 198
        }
    }
    else {
        if `nearcount' < 0 {
            dis as err "value must be >= 0 : option nearcount(`nearcount')"
            exit 198
        }
        if "`genstub'" != "" {
            dis as err "genstub(`genstub') not allowed in long form mode"
            exit 198
        }
    }
    local limitopt
    if "`limit'" != "" {
        if `limit' < `nearcount' {
            dis as err "limit(`limit') < nearcount(`nearcount')"
            exit 198
        }
        local limitopt limit=`limit'
    }
    if "`miles'" != "" local units mi
    else local units km
    local mi2km 1.609344
    local ignore = "`ignoreself'" != ""
    local minnbor = `nearcount' + `ignore'

    if "`ellipsoid'`a'`f'" != "" {
        if "`radius'" != "" {
            dis as err "Sphere and ellipsoid model cannot be combined"
            exit 198
        }
        if "`a'`f'" != "" {
            capture confirm number `a'
            local rc = _rc
            capture confirm number `f'
            if _rc | `rc' {
                dis as err "reference ellipsoid parameters incorrectly specified"
                dis as err "use option a() for the semi-major axis, in meters"
                dis as err "use option f() for the reciprocal of flattening ratio"
                dis as err "e.g. a(6378249.145) f(293.465) for Clarke 1880"
                exit 7
            }
            if `a' <= 0 {
                dis as err "semi-major axis (in meters) <= 0 : option a(`a')"
                exit 198
            }
            if `f' <= 0 {
                dis as err "reciprocal of flattening ratio <= 0 : option f(`f')"
                exit 198
            }
            if `f' <= 1 {
                dis as err "reciprocal of flattening ratio <= 1 : option f(`f')"
                exit 198
            }
            scalar __cgeonear_a = `a'
            scalar __cgeonear_f = 1 / `f'
        }
        else {
            * WGS 1984: semi-major axis and flattening
            scalar __cgeonear_a = 6378137
            scalar __cgeonear_f = 1 / 298.257223563
        }
        local sphere 0
        local modelopt
    }
    else {
        if "`radius'" == "" scalar __cgeonear_R = 6371
        else {
            capture confirm number `radius'
            if _rc {
                dis as err "was expecting a number: option radius(`radius')"
                exit 7
            }
            scalar __cgeonear_R = `radius'
            if scalar(__cgeonear_R) <= 0 {
                dis as err "radius must be > 0"
                exit 198
            }
        }
        local sphere 1
        local modelopt sphere
    }
    if "`within'" == "" scalar __cgeonear_within = 0
    else scalar __cgeonear_within = `within'
    if "`units'" == "mi" scalar __cgeonear_within = scalar(__cgeonear_within) * `mi2km'

    tokenize `varlist'
    local baseid `1'
    local baselat `2'
    local baselon `3'
    if "`: type `baseid''" == "strL" {
        dis as err "cgeonear: strL identifiers are not supported; recast `baseid' to str#"
        exit `=cond(`wide', 106, 109)'
    }

    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    global CTOOLS_cgeonear_plugin "`__ctools_plugin'"
    local threadopt
    if `threads' local threadopt threads(`threads')
    * verbose: the plugin saves its phase times, and the wall time of each
    * plugin call is kept (__t_c*) for the timing breakdown
    local timing = "`verbose'" != ""
    local vopt
    if `timing' local vopt verbose
    quietly _ctools_lap __time_setup __ct_lap `__ct_lap'

    * 1. The base locations: one per identifier with coordinates
    local cgeonear_fail
    _ctools_strw `varlist'
    if `timing' quietly _ctools_clock __ct_call
    capture plugin call ctools_plugin `varlist', "cgeonear `threadopt' base `vopt'"
    if _rc _cgeonear_fail `=_rc' "`cgeonear_fail'" base `varlist'
    if `timing' {
        quietly _ctools_clock __ct_done
        local __t_cbase = `__ct_done' - `__ct_call'
    }
    local baseN = scalar(__cgeonear_nbase)
    local basestr = substr("`: type `baseid''", 1, 3) == "str"
    quietly _ctools_lap __time_base __ct_lap `__ct_lap'

    * 2. The neighbor locations, read from the file in a frame of their own
    * (Stata 16 or later) or in place of the master data
    local longopt
    if !`wide' local longopt long baseid(`baseid')
    local usingopts names(`neighbors') threadopt(`threadopt') `longopt' `vopt'
    if c(stata_version) >= 16 {
        tempname uframe
        frame create `uframe'
        frame `uframe': _cgeonear_using `"`macval(using)'"', `usingopts'
        frame drop `uframe'
    }
    else {
        preserve
        _cgeonear_using `"`macval(using)'"', `usingopts'
        restore
    }
    local nborN = scalar(__cgeonear_nnbor)
    if `nborN' < `minnbor' {
        dis as err "not enough observations to satisfy nearcount"
        dis as err "number of nbor locations = " `nborN'
        error 2001
    }
    * geonear compares the identifiers under ignoreself
    if `ignore' & `basestr' != `nborstr' error 109
    quietly _ctools_lap __time_using __ct_lap `__ct_lap'

    local copts `modelopt' nearcount=`nearcount' `limitopt'
    if `ignore' local copts `copts' ignoreself
    if "`units'" == "mi" local copts `copts' miles
    if `timing' local copts `copts' verbose

    if `wide' {
        * 3. Wide form: two new variables per neighbor, written for every
        * observation of the master data, which is then ordered by baseid
        local newvars
        local newtypes
        local ignored
        local outputnames
        forvalues i = 1/`nearcount' {
            local j
            if `nearcount' > 1 local j `i'
            foreach v in `genstub'`j' `units'_to_`genstub'`j' {
                capture confirm name `v'
                if _rc {
                    dis as err "`v' invalid name"
                    exit 198
                }
                * The merge key itself cannot also be a neighbor output.
                if "`v'" == "`baseid'" {
                    dis as err "variable `v' already defined"
                    exit 110
                }
                if `: list v in outputnames' {
                    dis as err "variable `v' already defined"
                    exit 110
                }
                local outputnames `outputnames' `v'
                * geonear's merge keeps an existing master variable. The
                * plugin still needs its output slot, so use a temporary
                * column only for that slot, without touching the original.
                capture confirm new variable `v'
                if _rc {
                    tempvar discard
                    local newvars `newvars' `discard'
                    local ignored `ignored' `discard'
                    local skipped `skipped' `v'
                }
                else local newvars `newvars' `v'
            }
            local newtypes `newtypes' `nbortype' double
        }
        mata: (void) st_addvar(tokens(st_local("newtypes")), tokens(st_local("newvars")), 1)
        c_local cgeonear_newvars `newvars'
        _ctools_strw `newvars'
        if `timing' quietly _ctools_clock __ct_call
        plugin call ctools_plugin `newvars', "cgeonear `threadopt' compute wide `copts'"
        quietly _ctools_lap __time_compute __ct_lap `__ct_lap'
        if `timing' local __t_ccompute = `__ct_lap' - `__ct_call'
        * geonear orders the data by baseid; csort (stable) only when the
        * observations are not in that order already
        if !scalar(__cgeonear_inorder) quietly csort `baseid'
        mata: _cgeonear_merge_dta()
        if "`ignored'" != "" {
            drop `ignored'
            di as txt "note: kept existing master values in `skipped'. These columns do not contain new results."
            c_local cgeonear_skipped `skipped'
        }
        c_local cgeonear_newvars
        quietly _ctools_lap __time_store __ct_lap `__ct_lap'
    }
    else {
        * 3. Long form: one observation per base and neighbor pair, in place
        * of the master data
        local dname `units'_to_`nborid'
        capture confirm name `dname'
        if _rc {
            dis as err "`dname' invalid name"
            exit 198
        }
        if "`dname'" == "`baseid'" {
            dis as err "variable `dname' already defined"
            exit 110
        }
        if `timing' quietly _ctools_clock __ct_call
        plugin call ctools_plugin, "cgeonear `threadopt' compute long `copts'"
        local nout = scalar(__cgeonear_nout)
        quietly _ctools_lap __time_compute __ct_lap `__ct_lap'
        if `timing' local __t_ccompute = `__ct_lap' - `__ct_call'
        * What geonear's result keeps of the base data: the identifier with
        * everything that describes it, the data label, the dataset's
        * characteristics and notes. Of the value labels only baseid's:
        * geonear's intermediate files drop labels no variable uses
        mata: _cgeonear_hold_var("b_id", st_local("baseid"))
        mata: _cgeonear_stash("b_dta", _cgeonear_chars("_dta"))
        local keeplabs : value label `baseid'
        local dlabel : data label
        local btype : type `baseid'
        local frame_stage = c(stata_version)>=16
        if `frame_stage' {
            local original_frame "`c(frame)'"
            tempname result_frame retired_frame
            mata: _cgeonear_hold_labels("b_labels",st_local("baseid"))
            frame create `result_frame'
            c_local cgeonear_stage `result_frame'
            frame change `result_frame'
            mata: _cgeonear_define_labels("b_labels")
        }
        else preserve
        nobreak {
            quietly drop _all
            if "$CTOOLS_cgeonear_fault" == "outputs" error 909
            quietly label dir
            foreach l in `r(names)' {
                if !`: list l in keeplabs' label drop `l'
            }
            mata: _cgeonear_define_labels("n_labels")
            local rtypes `btype' `nbortype' double
            local rnames `baseid' `nborid' `dname'
            mata: (void) st_addvar(tokens(st_local("rtypes")), tokens(st_local("rnames")), 1)
            * the plugin writes the pairs in this order
            sort `baseid' `dname' `nborid'
            quietly set obs `nout'
            _ctools_strw `rnames'
            if `timing' quietly _ctools_clock __ct_call
            capture noisily plugin call ctools_plugin `rnames', "cgeonear `threadopt' store `vopt'"
            local rc = _rc
            if `timing' {
                quietly _ctools_clock __ct_done
                local __t_cstore = `__ct_done' - `__ct_call'
            }
            mata: _cgeonear_apply_var("b_id", st_local("baseid"))
            mata: _cgeonear_apply_var("n_id", st_local("nborid"))
            label data `"`macval(dlabel)'"'
            mata: _cgeonear_set_chars("_dta", _cgeonear_fetch("b_dta"))
            mata: _cgeonear_merge_dta()
            global S_FN
            global S_FNDATE
            if `rc' exit `rc'
        }
        if `frame_stage' {
            nobreak {
                frame rename `original_frame' `retired_frame'
                frame rename `result_frame' `original_frame'
                frame change `original_frame'
                frame drop `retired_frame'
                c_local cgeonear_stage
            }
        }
        else restore, not
        quietly _ctools_lap __time_store __ct_lap `__ct_lap'
    }

    local ndist = scalar(__cgeonear_ndist)
    local nthreads = scalar(__cgeonear_threads)
    quietly _ctools_lap __time_end __ct_start `__ct_start'
    dis as txt _n "{hline 79}"
    dis as txt "Unique base locations   = " ///
        as res %-10.0fc `baseN' ///
        _col(42) as txt "Unique neighbor locations = " ///
        as res %-10.0fc `nborN'
    dis as txt "Bases * Neighbors  " _cont
    if `baseN' * `nborN' > 1e6 ///
        dis as txt "(M)  = " ///
        as res %-12.1fc `baseN' * `nborN' / 1e6 _cont
    else dis as txt "     = " ///
        as res %-12.0fc `baseN' * `nborN' _cont
    dis _col(42) as txt "Threads                   = " ///
        as res %-10.0fc `nthreads'
    dis as txt "Computed distances " _cont
    if `ndist' > 1e6 ///
        dis as txt "(M)  = " as res %-12.2fc `ndist' / 1e6 _cont
    else dis as txt "     = " as res %-12.0fc `ndist' _cont
    dis _col(42) as txt "Total run time (seconds)  = " ///
        as res %-10.3f `__time_end'
    dis "{hline 79}"

    if `timing' {
        capture confirm scalar __cgeonear_tied_bases
        if !_rc {
            local tied = scalar(__cgeonear_tied_bases)
            local failed = scalar(__cgeonear_failed_pairs)
            di as txt "Base locations with a split distance tie: " as res `tied'
            di as txt "Returned pairs with a failed distance: " as res `failed'
            c_local cgeonear_tied `tied'
            c_local cgeonear_failed `failed'
        }
        else di as txt "note: rebuild the plugin for tie and distance diagnostics"
        local __t_calls = `__t_cbase' + `__t_cusing' + `__t_ccompute'
        if `wide' local __t_cstore 0
        else local __t_calls = `__t_calls' + `__t_cstore'
        _cgeonear_timing `wide' `__ct_start' `__time_end' `__time_setup' ///
            `=`__time_base' - `__t_cbase'' `=`__time_using' - `__t_cusing'' ///
            `=`__time_compute' - `__t_ccompute'' `=`__time_store' - `__t_cstore'' `__t_calls'
    }
end

* verbose: the timing breakdown (_ctools_timing). The C rows are the phases
* the plugin saved (__cgeonear_time_*, dropped with cgeonear's other scalars);
* the Stata rows are the wall clock outside the plugin calls: the setup, the
* neighbor file, the new variables (wide) or the result dataset (long), the
* calls beyond the plugin's own time, the order by baseid (wide) and the
* summary above. Not rclass, so r() stays as cgeonear leaves it.
program define _cgeonear_timing
    version 14.1
    args wide end run setup base using compute store calls
    quietly _ctools_clock now
    local display = `now' - `end'
    foreach p in base using index search store {
        local c_`p' = scalar(__cgeonear_time_`p')
    }
    local ctotal = `c_base' + `c_using' + `c_index' + `c_search' + `c_store'
    local overhead = `calls' - `ctotal'
    if `wide' {
        local stata `""New variables" `compute' "Plugin call overhead" `overhead' "Order by baseid" `store'"'
    }
    else {
        local stata `""Result dataset" `=`compute' + `store'' "Plugin call overhead" `overhead'"'
    }
    _ctools_timing cgeonear, c("Base locations" `c_base' "Neighbor locations" `c_using' ///
        "Index" `c_index' "Search" `c_search' "Write" `c_store') ctotal(`ctotal') ///
        stata("Pre-plugin setup" `=`setup' + `base'' "Read neighbor file" `using' ///
        `stata' "Display output" `display') wall(`=`run' + `display'') ///
        threads(`=scalar(__cgeonear_threads_max)') openmp(`=scalar(__cgeonear_openmp_enabled)')
end

* Read the neighbor locations from the file, in the current (empty or
* preserved) data: geonear's checks, the plugin's location table, and what
* the result needs from the file. Sets nborid, nbortype and nborstr in the
* caller.
program define _cgeonear_using
    version 14.1
    syntax anything(name=files), names(string) [threadopt(string) long baseid(string) ///
        verbose]
    gettoken using : files
    * The varlist-using form of use rescans macro characters in its file
    * name: such names are loaded whole, then the variables are selected
    local literal = strpos(`"`macval(using)'"', char(36)) | strpos(`"`macval(using)'"', char(96))
    if !`literal' quietly use `names' using `"`macval(using)'"', clear
    else {
        quietly use `"`macval(using)'"', clear
        keep `names'
    }
    unab full : `names'
    tokenize `full'
    local nid `1'
    local nlat `2'
    local nlon `3'
    if "`long'" != "" & "`nid'" == "`baseid'" {
        dis as err "identifier variables names must not be the same"
        exit 198
    }
    if "`: type `nid''" == "strL" {
        dis as err "cgeonear: strL identifiers are not supported; recast `nid' to str#"
        exit 109
    }
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    local cgeonear_fail
    _ctools_strw `nid' `nlat' `nlon'
    if "`verbose'" != "" quietly _ctools_clock __ct_call
    capture plugin call ctools_plugin `nid' `nlat' `nlon', "cgeonear `threadopt' using `verbose'"
    if _rc {
        * geonear names the variables as the neighbors() option gave them
        * in wide form, and in full in long form
        local shown `names'
        if "`long'" != "" local shown `full'
        _cgeonear_fail `=_rc' "`cgeonear_fail'" nbor `shown'
    }
    if "`verbose'" != "" {
        quietly _ctools_clock __ct_done
        c_local __t_cusing = `__ct_done' - `__ct_call'
    }
    mata: _cgeonear_stash("n_dta", _cgeonear_chars("_dta"))
    if "`long'" != "" {
        mata: _cgeonear_hold_var("n_id", st_local("nid"))
        mata: _cgeonear_hold_labels("n_labels", st_local("nid"))
    }
    c_local nborid `nid'
    c_local nbortype `: type `nid''
    c_local nborstr = substr("`: type `nid''", 1, 3) == "str"
end

* geonear_prep_locations' message for a check the plugin reports
program define _cgeonear_fail
    version 14.1
    args rc why loctype id lat lon
    if "`why'" == "notconst" dis as err "`lat' or `lon' not constant within `id' group"
    else if "`why'" == "noobs" dis as err "no observation for `loctype' locations"
    else if "`why'" == "string" dis as err "lat/lon variables not numeric for `loctype' locations"
    else if "`why'" == "lat" dis as err "`loctype' latitude var `lat' must be between -90 and 90"
    else if "`why'" == "lon" dis as err "`loctype' longitude var `lon' must be between -180 and 180"
    else error `rc'
    exit `rc'
end

* geodist's form: lat1 lon1 lat2 lon2, each a variable, a scalar or a
* number. With a variable, one distance per observation into generate();
* otherwise one distance, displayed and returned in r(). The plugin call
* is "cgeonear dist ..." (src/cgeonear/cgeonear_dist.c).
program define _cgeonear_dist
    version 14.1
    syntax anything [in] [if], [Generate(name) MIles Radius(string) Sphere ///
        Ellipsoid(string) Maxiter(integer 25) Verbose THReads(integer 0)]
    * The if is evaluated now, before anything replaces the r() or e()
    * results it may name
    local iftouse
    if `"`if'"' != "" {
        tempvar iftouse
        _ctools_mark `iftouse' `macval(if)' `in'
    }
    if !inrange(`threads', 0, 256) {
        di as error "threads() must be between 0 and 256"
        exit 198
    }
    if _N > 2147483647 {
        di as error "ctools does not support datasets exceeding 2^31 (2.147 billion) observations"
        di as error "This is a limitation of Stata's plugin API"
        exit 920
    }
    local timing = "`verbose'" != ""
    if `timing' quietly _ctools_clock __ct_start

    if ("`sphere'" != "" | "`radius'" != "") & "`ellipsoid'" != "" {
        dis as err "You must choose either a sphere or ellipsoid model"
        exit 198
    }
    * each lat1 lon1 lat2 lon2 is either a variable, a scalar, or a number;
    * coordinates are in signed decimal degrees, east and north positive
    tokenize `anything'
    if "`5'" != "" {
        dis as err "unexpected extra text: `5'"
        exit 198
    }
    if "`4'" == "" {
        dis as err "You must provide lat1 lon1 lat2 lon2"
        exit 198
    }

    * geodist checks the coordinates in order and stops at the first that
    * fails. A variable's range is checked on the observations still in the
    * sample once the variables before it are marked out, which the plugin
    * does in one pass; the first other failure is recorded here (errpos)
    * and reported after the checks of the variables before it.
    local hasvar 0
    local allmissing 0
    local kinds
    local vars
    local errpos 0
    local j 0
    forvalues i = 1/2 {
        foreach l in lat lon {
            local ++j
            if `errpos' continue
            local tok ``j''
            capture confirm string var `tok'
            if !_rc {
                local errpos `j'
                local errrc 109
                local errmsg "`tok' is a string variable"
                continue
            }
            capture confirm numeric var `tok'
            if !_rc {
                local hasvar 1
                unab full : `tok', max(1)
                local vars `vars' `full'
                local kinds `kinds'V
                continue
            }
            capture confirm number `tok'
            local isnum = _rc == 0
            capture confirm scalar `tok'
            local isscalar = _rc == 0
            if `isscalar' {
                tempname what
                capture scalar `what' = `tok' / 1
                if _rc {
                    local errpos `j'
                    local errrc 109
                    local errmsg "`tok' is a string scalar"
                    continue
                }
            }
            capture local is_missing = mi(`tok')
            if _rc local is_missing 0
            if !(`isnum' | `isscalar' | `is_missing') {
                local errpos `j'
                local errrc 198
                local errmsg "Was expecting a number or a numeric scalar instead of -`tok'-"
                continue
            }
            if `is_missing' local allmissing 1
            else {
                if "`l'" == "lat" & abs(`tok') > 90 {
                    local errpos `j'
                    local errrc 198
                    local errmsg "latitude `i' must be between -90 and 90"
                    continue
                }
                if "`l'" == "lon" & abs(`tok') > 180 {
                    local errpos `j'
                    local errrc 198
                    local errmsg "longitude `i' must be between -180 and 180"
                    continue
                }
            }
            scalar __cgeonear_dc`j' = `tok'
            local kinds `kinds'C
        }
    }

    if "`miles'" != "" {
        local km_to_miles / 1.609344
        local units miles
    }
    else local units km
    if "`sphere'" != "" | "`radius'" != "" {
        if "`radius'" == "" local radius 6371
        local model sphere
    }
    else {
        tempname a f
        if "`ellipsoid'" != "" {
            tokenize "`ellipsoid'", parse(" ,")
            capture confirm number `1'
            local rc = _rc
            if "`2'" == "," local 2 `3'
            capture confirm number `2'
            if _rc | `rc' {
                dis as err "the reference ellipsoid parameters (a,f^-1) are not numbers"
                dis as err "a = semi-major axis, in meters"
                dis as err "f^-1 = reciprocal of flattening ratio"
                dis as err "e.g. ellipsoid(6378249.145, 293.465) for Clarke 1880"
                exit 198
            }
            scalar `a' = `1'
            scalar `f' = 1 / `2'
        }
        else {
            * WGS 1984: semi-major axis and flattening
            scalar `a' = 6378137
            scalar `f' = 1 / 298.257223563
            local ename "WGS 1984"
        }
    }

    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    local threadopt
    if `threads' local threadopt threads(`threads')
    local modelopt `model' `=cond("`units'" == "miles", "miles", "")' bodies=`=`maxiter' - 1'
    if "`model'" == "sphere" scalar __cgeonear_dfac = `radius' `km_to_miles'
    else {
        scalar __cgeonear_da = `a'
        scalar __cgeonear_df = `f'
    }

    * The sample geodist starts from: if and in
    local markopt
    local inopt `in'
    if "`iftouse'" != "" {
        local markopt marker
        local markvar `iftouse'
    }

    if `errpos' {
        * the variables before the failing coordinate are checked first
        if `hasvar' {
            * the coordinates from the failing one on are not read
            local pad = 4 - length("`kinds'")
            forvalues k = `=5 - `pad''/4 {
                scalar __cgeonear_dc`k' = 0
            }
            local kinds `kinds'`=substr("CCCC", 1, `pad')'
            _ctools_strw `vars'
            plugin call ctools_plugin `vars' `markvar' `inopt', ///
                "cgeonear `threadopt' dist vars kinds=`kinds' check=`=`errpos' - 1' `modelopt' `markopt'"
            _cgeonear_dist_range `cgeonear_dviol'
        }
        dis as err "`errmsg'"
        exit `errrc'
    }

    if !`hasvar' {
        if "`if'`in'" != "" {
            dis as err "lat/lon are not variables, if or in option not allowed"
            exit 198
        }
        if "`generate'" != "" {
            dis as err "lat/lon are not variables, nothing to generate"
            exit 198
        }
        c_local cgeonear_dscalar 1
        if `allmissing' {
            scalar __cgeonear_dd = .
            exit 0
        }
        if "`model'" != "sphere" & `maxiter' <= 1 {
            * geodist reads sin_sigma, which no iteration has set
            dis as err "sin_sigma not found"
            exit 111
        }
        plugin call ctools_plugin, "cgeonear `threadopt' dist scalar `modelopt'"
        if "`model'" == "sphere" {
            dis as txt "Great-circle distance " ///
                "(haversine formula, radius of `radius'km) = " ///
                as res scalar(__cgeonear_dd) " `units'"
        }
        else {
            if "`cgeonear_dfailed'" == "1" {
                dis as err "Warning: failed to converge due to near-antipodal points"
            }
            else {
                dis as txt "`ename' ellipsoid(`=`a'',`=1/`f'') distance = " ///
                    as res scalar(__cgeonear_dd) " `units'"
            }
            c_local cgeonear_diter = scalar(__cgeonear_diter)
        }
        exit 0
    }

    * coordinates in variables: one distance per observation of the sample
    local out out
    local fail
    if "`generate'" == "" local out
    else {
        capture confirm new variable `generate'
        if _rc local out
    }
    local allopt
    if `allmissing' local allopt allmissing
    if "`out'" != "" {
        mata: (void) st_addvar("double", st_local("generate"), 1)
        local outvar `generate'
    }
    _ctools_strw `vars'
    local vopt
    if `timing' {
        local vopt verbose
        quietly _ctools_clock __ct_call
    }
    capture noisily plugin call ctools_plugin `vars' `outvar' `markvar' `inopt', ///
        "cgeonear `threadopt' dist vars kinds=`kinds' check=4 `modelopt' `out' `markopt' `allopt' `vopt'"
    local rc = _rc
    if `timing' quietly _ctools_clock __ct_done
    if `rc' | "`cgeonear_dviol'" != "0" {
        if "`out'" != "" capture drop `generate'
        if `rc' exit `rc'
        _cgeonear_dist_range `cgeonear_dviol'
    }
    if "`generate'" == "" {
        dis as err "you must specify gen(newvar) option"
        exit 198
    }
    if "`out'" == "" {
        * geodist's generate fails here: the name is in use
        confirm new variable `generate'
    }
    if "`model'" != "sphere" & "`cgeonear_dnfail'" != "" & "`cgeonear_dnfail'" != "0" {
        dis as err "Warning: failed to converge due to near-antipodal points"
        dis as err "Replaced distance(s) with missing value .a"
        dis as err "Number of distance(s) affected = " `cgeonear_dnfail'
    }
    if `timing' _cgeonear_dist_timing `__ct_start' `__ct_call' `__ct_done'
end

* verbose, distance form: the timing breakdown (_ctools_timing). The C rows
* are the phases of the plugin call (__cgeonear_dtime_*); the Stata rows are
* the checks before it, the call beyond the plugin's own time, and the checks
* and messages after it.
program define _cgeonear_dist_timing
    version 14.1
    args start call done
    quietly _ctools_clock now
    foreach p in load check dist store {
        local c_`p' = scalar(__cgeonear_dtime_`p')
    }
    local ctotal = `c_load' + `c_check' + `c_dist' + `c_store'
    _ctools_timing cgeonear, c("Data load" `c_load' "Range checks" `c_check' ///
        "Distances" `c_dist' "Write distances" `c_store') ctotal(`ctotal') ///
        stata("Pre-plugin setup" `=`call' - `start'' ///
        "Plugin call overhead" `=`done' - `call' - `ctotal'' ///
        "Post-plugin checks" `=`now' - `done'') wall(`=`now' - `start'') ///
        info("Observations in sample" `=scalar(__cgeonear_dnsample)') ///
        threads(`=scalar(__cgeonear_d_threads_max)') ///
        openmp(`=scalar(__cgeonear_d_openmp_enabled)')
end

* geodist's message for a variable outside its range: coordinate j (1-4)
program define _cgeonear_dist_range
    version 14.1
    args j
    if "`j'" == "" | "`j'" == "0" exit 0
    local i = ceil(`j' / 2)
    if mod(`j', 2) dis as err "latitude `i' must be between -90 and 90"
    else dis as err "longitude `i' must be between -180 and 180"
    exit 198
end

* ctools-helpers:begin (generated by scripts/sync_release.py from src/ado; edit those files)
* ctools: drop the scalars and matrices a command and its plugin leave behind
* _ctools_cleanup <command> [<command> ...] drops every scalar and matrix
* named __<command>_* or _<command>_*.
program define _ctools_cleanup
    version 14.1
    foreach command of local 0 {
        foreach pattern in __`command'_* _`command'_* {
            local found : all scalars "`pattern'"
            if "`found'" != "" capture scalar drop `found'
            local found : all matrices "`pattern'"
            if "`found'" != "" capture matrix drop `found'
        }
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

* ctools: the timing breakdown that verbose displays
* _ctools_timing <title> [, C(rows) CTOTal(#) STata(rows) WALL(#) INFO(rows)
*     THReads(#) OPENmp(#)]
* draws the layout every ctools command uses for verbose:
*
*     -------------------------------------------------------
*     <title> timing breakdown:
*     -------------------------------------------------------
*       C plugin internals:
*         Data load:                0.0012 sec
*       -----------------------------------------------------
*         C plugin total:           0.0012 sec
*
*       Stata overhead:
*         Pre-plugin setup:         0.0010 sec
*       -----------------------------------------------------
*         Stata overhead total:     0.0010 sec
*     -------------------------------------------------------
*         Wall clock total:         0.0022 sec
*     -------------------------------------------------------
*
*       Observations:             2000
*
*       Thread diagnostics:
*         OpenMP enabled:                1
*         Max threads available:        16
*     -------------------------------------------------------
*
* c() and stata() hold "label" seconds pairs; each seconds is one number
* (empty or missing shows as 0), optionally followed by a note in
* parentheses shown after it, as in "IRLS loop" 0.31 "(5 iterations)". A
* label that starts with spaces is part of the row above it: it is indented
* by those spaces and left out of the section total. ctotal() defaults to the sum of the C rows and wall() to the
* two totals; give them when the rows do not add up to the measured total.
* The C section is shown when c() or ctotal() is given, the Stata section
* when stata() is. info() holds "label" "value" pairs shown below the totals,
* and threads() (with openmp()) adds the thread diagnostics. Display only:
* r(), s() and e() are left alone.
program define _ctools_timing
    version 14.1
    syntax anything(name=title) [, C(string asis) CTOTal(string) STata(string asis) ///
        WALL(string) INFO(string asis) THReads(string) OPENmp(string)]
    local csum 0
    local ssum 0
    di as text ""
    di as text "{hline 55}"
    di as text `"`title' timing breakdown:"'
    di as text "{hline 55}"
    local hasc = `"`c'"' != "" | "`ctotal'" != ""
    if `hasc' {
        di as text "  C plugin internals:"
        _ctools_timing_rows csum `c'
        if "`ctotal'" == "" local ctotal `csum'
        di as text "  {hline 53}"
        _ctools_timing_rows csum "C plugin total" `ctotal'
    }
    if `"`stata'"' != "" {
        if `hasc' di as text ""
        di as text "  Stata overhead:"
        _ctools_timing_rows ssum `stata'
        di as text "  {hline 53}"
        _ctools_timing_rows ssum "Stata overhead total" `ssum'
    }
    if "`wall'" == "" local wall = `csum' + `ssum'
    di as text "{hline 55}"
    _ctools_timing_rows wall "Wall clock total" `wall'
    di as text "{hline 55}"
    if `"`info'"' != "" {
        di as text ""
        while `"`info'"' != "" {
            gettoken label info : info
            gettoken value info : info
            di as text `"  `label':"' _col(29) as result `"`value'"'
        }
    }
    if "`threads'" != "" {
        di as text ""
        di as text "  Thread diagnostics:"
        if "`openmp'" != "" di as text "    OpenMP enabled:" _col(29) as result %8.0f `openmp'
        di as text "    Max threads available:" _col(29) as result %8.0f `threads'
        di as text "{hline 55}"
    }
end

* _ctools_timing_rows <total> ["label" seconds ["(note)"] ...] shows the rows
* of one section and puts the sum of its top-level seconds in the caller's
* <total>.
program define _ctools_timing_rows
    version 14.1
    gettoken total 0 : 0
    local sum 0
    while `"`0'"' != "" {
        gettoken label 0 : 0
        gettoken value 0 : 0
        if "`value'" == "" | "`value'" == "." local value 0
        local note
        gettoken next rest : 0
        if substr(`"`next'"', 1, 1) == "(" {
            local note `"  `next'"'
            local 0 `"`rest'"'
        }
        local name = strltrim(`"`label'"')
        local indent = strlen(`"`label'"') - strlen(`"`name'"')
        if !`indent' local sum = `sum' + `value'
        di as text _col(`=5 + `indent'') `"`name':"' _col(29) as result %8.4f `value' ///
            " sec" as text `"`note'"'
    }
    c_local `total' `sum'
end
* ctools-helpers:end
