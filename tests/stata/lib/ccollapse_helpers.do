* ccollapse_helpers.do: comparisons with collapse for tests/stata/commands/ccollapse/.
* Load with do, after validate_setup.do.

* The collapsed dataset as describe shows it: counts, sort marker, data label,
* each variable's type, format, labels and characteristics (names and values),
* the dataset's characteristics, and every value label defined (values and
* texts). Characteristic values and label texts enter as hashes.
capture program drop _cc_meta
program define _cc_meta, rclass
    mata: st_local("dta", _cc_chars("_dta"))
    local sig `"N=`=_N' k=`=c(k)' sort=<`: sortedby'> label=<`: data label'> dta=<`dta'>"'
    foreach v of varlist _all {
        mata: st_local("ch", _cc_chars("`v'"))
        local sig `"`sig' | `v' `: type `v'' `: format `v'' <`: variable label `v''> <`: value label `v''> <`ch'>"'
    }
    quietly label dir
    local labs `r(names)'
    local labs : list sort labs
    foreach l of local labs {
        mata: st_local("lh", _cc_label("`l'"))
        local sig `"`sig' L[`l':`lh']"'
    }
    return local sig `"`sig'"'
end

capture mata: mata drop _cc_chars()
capture mata: mata drop _cc_label()
mata:
/* "name=hash" for each characteristic of a variable (or _dta), sorted */
string scalar _cc_chars(string scalar v)
{
    string colvector names
    string scalar s
    real scalar i

    names = sort(st_dir("char", v, "*"), 1)
    s = ""
    for (i = 1; i <= rows(names); i++) {
        s = s + " " + names[i] + "=" + strofreal(hash1(st_global(v + "[" + names[i] + "]")), "%12.0f")
    }
    return(s)
}

/* "entries:hash" of a value label's values and texts */
string scalar _cc_label(string scalar name)
{
    real colvector values
    string colvector texts
    string scalar s
    real scalar i

    st_vlload(name, values, texts)
    s = ""
    for (i = 1; i <= rows(values); i++) {
        s = s + strofreal(values[i], "%21x") + "=" + texts[i] + char(1)
    }
    return(strofreal(rows(values)) + ":" + strofreal(hash1(s), "%12.0f"))
}
end

* _cc_pair "name" tol [ccollapse options] : clist [if] [in] [weight] [, options]
* runs collapse and ccollapse on the data in memory and compares the return
* codes and, after success, the two datasets in full (collapse must succeed:
* a refusal is compared with _cc_error): observations, order,
* names, storage types, formats, labels, characteristics, sort marker, values.
* tol 0 asks for identical values; tol > 0 allows that relative difference in
* numeric values (at least float rounding for float variables). Standard
* deviations and standard errors of the mean are compared to 1e-13 unless
* global CC_EXACT_SD is set: Stata/MP sums the squared deviations of a group
* in as many pieces as it has processors, so collapse's own last bits change
* with set processors. Extra words before the colon are options of ccollapse
* only.
capture program drop _cc_pair
program define _cc_pair
    gettoken name 0 : 0
    gettoken tol 0 : 0
    gettoken extra 0 : 0, parse(":")
    if `"`extra'"' == ":" local extra
    else gettoken colon 0 : 0, parse(":")
    local cmd `"`0'"'
    local why
    preserve
    capture collapse `cmd'
    local rc_ref = _rc
    if !`rc_ref' {
        _cc_meta
        local meta_ref `"`r(sig)'"'
        local i 0
        foreach v of varlist _all {
            local ++i
            rename `v' __r`i'
        }
        tempfile ref
        quietly save `"`ref'"'
    }
    restore, preserve
    if `"`extra'"' != "" & strpos(`"`cmd'"', ",") == 0 local extra `", `extra'"'
    capture ccollapse `cmd' `extra'
    local rc_new = _rc
    if `rc_ref' != `rc_new' local why "return codes `rc_ref' (collapse) and `rc_new' (ccollapse)"
    else if `rc_ref' local why "collapse failed with r(`rc_ref'), so nothing was compared (errors go through _cc_error)"
    else {
        _cc_meta
        if `"`r(sig)'"' != `"`meta_ref'"' {
            local why `"description: `r(sig)' instead of `meta_ref'"'
        }
        else {
            unab mine : _all
            quietly merge 1:1 _n using `"`ref'"', nogenerate
            local i 0
            foreach v of local mine {
                local ++i
                local t `tol'
                local label : variable label `v'
                if "$CC_EXACT_SD" == "" & regexm(`"`label'"', "^(\(sd\)|\(semean\)|sd of|semean of)") {
                    local t = max(`t', 1e-13)
                }
                if `t' > 0 & "`: type `v''" == "float" local t = max(`t', 2e-7)
                capture confirm string variable `v'
                if !_rc | `t' == 0 quietly count if `v' != __r`i'
                else quietly count if `v' != __r`i' & !(reldif(`v', __r`i') <= `t')
                if r(N) & `"`why'"' == "" local why "`r(N)' values of `v' differ"
            }
        }
    }
    restore
    if `"`why'"' == "" test_pass `"`name'"'
    else test_fail `"`name'"' `"`why'"'
end

* What a command prints, and its return code. Must run with output on.
capture program drop _cc_output
program define _cc_output, rclass
    _ct_loud _cc_output
    tempfile log
    tempname handle
    quietly log using `"`log'"', text replace name(__cc_output) nomsg
    capture noisily `0'
    local rc = _rc
    quietly log close __cc_output
    file open `handle' using `"`log'"', read text
    file read `handle' line
    local text
    while r(eof) == 0 {
        local text `"`text';`macval(line)'"'
        file read `handle' line
    }
    file close `handle'
    return local text `"`text'"'
    return scalar rc = `rc'
end

* _cc_error "name" : arguments   both commands fail alike: return code, the
* message, and the data left as they were
capture program drop _cc_error
program define _cc_error
    _ct_loud _cc_error
    gettoken name 0 : 0
    gettoken colon 0 : 0, parse(":")
    local cmd `"`0'"'
    preserve
    noisily _cc_output collapse `cmd'
    local rc_ref = r(rc)
    local text_ref `"`r(text)'"'
    restore, preserve
    quietly datasignature
    local before `r(datasignature)'
    noisily _cc_output ccollapse `cmd'
    local rc_new = r(rc)
    local text_new `"`r(text)'"'
    quietly datasignature
    local after `r(datasignature)'
    restore
    if `rc_ref' == 0 | `rc_ref' != `rc_new' {
        test_fail `"`name'"' "return codes `rc_ref' (collapse) and `rc_new' (ccollapse)"
    }
    else if `"`text_ref'"' != `"`text_new'"' {
        test_fail `"`name'"' `"message `text_new' instead of `text_ref'"'
    }
    else if "`before'" != "`after'" test_fail `"`name'"' "the data changed"
    else test_pass `"`name'"'
end
