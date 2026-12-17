* New variables (kept using variables and _merge) are created without filling
* them where a failure is undone by dropping them (not option fast); the
* plugin then writes every row. Master-only, using-only and matched rows,
* numeric and string columns, and their formats, variable labels, value
* labels, characteristics and notes must be what merge gives, with nolabel
* and nonotes and in every mode. A store that fails part way leaves the
* master as it was. 250,000 master rows engage the parallel writers.
do "tests/stata/lib/validate_setup.do"

capture mata: mata drop _cm_newcol_meta()
mata:
/* Every variable's storage type, format, variable label, value-label name,
   and characteristics (notes included) by name, and the value labels
   defined, as one string per line in local `out' */
void _cm_newcol_meta(string scalar out)
{
    real scalar j, i
    string colvector chars
    string scalar s, v

    s = ""
    for (j = 1; j <= st_nvar(); j++) {
        v = st_varname(j)
        s = s + v + "|" + st_vartype(j) + "|" + st_varformat(j) + "|" + st_varlabel(j) +
            "|" + st_varvaluelabel(j) + char(10)
        chars = sort(st_dir("char", v, "*"), 1)
        for (i = 1; i <= rows(chars); i++) {
            s = s + "  " + chars[i] + "=" + st_global(v + "[" + chars[i] + "]") + char(10)
        }
    }
    chars = sort(st_dir("char", "_dta", "*"), 1)
    for (i = 1; i <= rows(chars); i++) {
        s = s + "  _dta " + chars[i] + "=" + st_global("_dta[" + chars[i] + "]") + char(10)
    }
    stata("quietly label dir")
    s = s + "labels: " + invtokens(sort(tokens(st_global("r(names)"))', 1)')
    st_local(out, s)
}
end

tempfile usingdata master expected before
clear
set seed 31
quietly set obs 4000
* even keys to 6,000 and keys past every master key (using-only rows)
gen long key = _n * 2 + cond(_n > 3000, 600000, 0)
gen double u_num = key / 8
gen float u_flt = runiform()
gen str12 u_str = "u" + string(key)
gen byte u_cat = mod(key, 3)
format u_num %10.3f
format u_str %-12s
label variable u_num "using number"
label variable u_str "using text"
label define u_cat_l 0 "zero" 1 "one" 2 "two"
label values u_cat u_cat_l
char u_num[source] "using file"
notes u_str: a note on the using text
notes: a dataset note from the using file
char _dta[origin] "using"
save `usingdata'

foreach relation in "1:1" "m:1" {
    clear
    quietly set obs 250000
    gen long id = _n
    * even keys to 6,000 match; the other master keys do not
    gen long key = cond("`relation'" == "1:1", _n, mod(_n * 7, 9000) + 1)
    gen double m = sin(_n)
    gen str6 tag = "m" + string(mod(_n, 97))
    save `master', replace
    foreach mode in "" "snapshot" "fast" {
        foreach opt in "" "keepusing(u_num u_str)" "nolabel nonotes" "keep(master match)" ///
            "nogenerate" "update" {
            if "`relation'" == "1:1" & "`opt'" == "update" continue
            foreach threads in 1 4 {
                local name "new columns `relation' [`opt'] mode(`mode') threads(`threads') match merge"
                capture noisily {
                    use `master', clear
                    quietly merge `relation' key using `usingdata', `opt' noreport
                    sort id key, stable
                    mata: _cm_newcol_meta("want")
                    quietly save `expected', replace
                    use `master', clear
                    quietly cmerge `relation' key using `usingdata', `opt' `mode' threads(`threads') noreport
                    sort id key, stable
                    mata: _cm_newcol_meta("got")
                    cf _all using `expected', all
                    if `"`macval(got)'"' != `"`macval(want)'"' {
                        noisily di as error `"merge:"' _n `"`macval(want)'"'
                        noisily di as error `"cmerge:"' _n `"`macval(got)'"'
                        error 9
                    }
                }
                if _rc test_fail "`name'" "r(`=_rc')"
                else test_pass "`name'"
            }
        }
    }
    * a store that fails after writing half of the output rows
    foreach mode in "" "snapshot" {
        local name "new columns `relation' mode(`mode'): failed store leaves the master as it was"
        capture noisily {
            use `master', clear
            mata: _cm_newcol_meta("want")
            global CTOOLS_cmerge_fault store
            capture cmerge `relation' key using `usingdata', `mode' noreport
            local rc = _rc
            global CTOOLS_cmerge_fault
            assert `rc' != 0
            mata: _cm_newcol_meta("got")
            cf _all using `master', all
            assert `"`macval(got)'"' == `"`macval(want)'"'
        }
        global CTOOLS_cmerge_fault
        if _rc test_fail "`name'" "r(`=_rc')"
        else test_pass "`name'"
    }
}

* A str2045 master variable cannot be staged by rows: the master moves by
* columns and the new variables are written one at a time
clear
quietly set obs 30000
gen long id = _n
gen long key = mod(_n * 7, 9000) + 1
gen str2045 big = "m" + string(_n)
save `master', replace
foreach mode in "" "snapshot" {
    foreach opt in "" "nolabel nonotes" "keep(master match)" {
        local name "new columns m:1 by columns [`opt'] mode(`mode') match merge"
        capture noisily {
            use `master', clear
            quietly merge m:1 key using `usingdata', `opt' noreport
            sort id key, stable
            mata: _cm_newcol_meta("want")
            quietly save `expected', replace
            use `master', clear
            quietly cmerge m:1 key using `usingdata', `opt' `mode' noreport
            sort id key, stable
            mata: _cm_newcol_meta("got")
            cf _all using `expected', all
            assert `"`macval(got)'"' == `"`macval(want)'"'
        }
        if _rc test_fail "`name'" "r(`=_rc')"
        else test_pass "`name'"
    }
}

print_summary "cmerge new columns"
global CTOOLS_TEST_COMPLETE "checks"
