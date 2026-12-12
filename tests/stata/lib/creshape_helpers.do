* creshape_helpers.do: comparisons with reshape for tests/stata/commands/creshape/.
* Load with do, after validate_setup.do.

* Everything but the values, in global RSH_SIG: counts, sort order, data
* label, each variable's type, format, labels (the value label's values and
* texts as a hash) and characteristics, and the dataset's characteristics.
* The dataset's characteristics alone (reshape's settings among them) go in
* RSH_DSIG. Every value label defined, "name:hash" in name order, goes in
* RSH_LABS.
capture program drop _rsh_sig
program define _rsh_sig
    local sig "N=`=_N' k=`=c(k)' sort=`: sortedby' label=`: data label'"
    foreach v of varlist * {
        local chars : char `v'[]
        local chars : list sort chars
        local cs
        foreach c of local chars {
            local cs `"`cs' `c'=<`: char `v'[`c']'>"'
        }
        local vl : value label `v'
        local lh
        if "`vl'" != "" mata: st_local("lh", ":" + _rsh_label("`vl'"))
        local sig `"`sig' | `v' `: type `v'' `: format `v'' [`vl'`lh'] {`: variable label `v''}`cs'"'
    }
    local chars : char _dta[]
    local chars : list sort chars
    local dsig
    foreach c of local chars {
        * favor() is reshape's method; creshape records it only when given
        if "`c'" == "ReS_favor" continue
        local dsig `"`dsig' ; `c'=<`: char _dta[`c']'>"'
    }
    local sig `"`sig'`dsig'"'
    global RSH_SIG `"`sig'"'
    global RSH_DSIG `"`dsig'"'
    _rsh_labs
end

* Every value label defined, "name:hash" in name order, in global RSH_LABS
capture program drop _rsh_labs
program define _rsh_labs
    quietly label dir
    local labs `r(names)'
    local labs : list sort labs
    local out
    foreach l of local labs {
        mata: st_local("lh", _rsh_label("`l'"))
        local out `out' `l':`lh'
    }
    global RSH_LABS `out'
end

capture mata: mata drop _rsh_label()
mata:
/* "entries:hash" of a value label's values and texts */
string scalar _rsh_label(string scalar name)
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
    return(strofreal(rows(values)) + ":" + strtrim(strofreal(hash1(s), "%12.0f")))
}
end

* _rsh_cmp "name" [refuses] <arguments of reshape>: reshape and creshape from
* the same saved data. They must return the same code; reshape must succeed
* unless the word refuses follows the name (then both must refuse). After
* success the data and their description must be equal, and c(changed) must
* be reshape's; the value labels defined must be reshape's, plus those of
* the input that reshape drops (creshape keeps unattached value labels, as
* documented), unchanged; after a refusal creshape must leave the data as
* they were, with the settings reshape leaves. The data in memory end as
* creshape left them.
capture program drop _rsh_cmp
program define _rsh_cmp
    gettoken name 0 : 0
    local refuses 0
    gettoken word rest : 0
    if "`word'" == "refuses" {
        local refuses 1
        local 0 `"`rest'"'
    }
    tempfile in ref
    local N0 = _N
    local sort0 : sortedby
    quietly save "`in'", emptyok orphans
    quietly use "`in'", clear
    _rsh_labs
    local labs0 $RSH_LABS
    capture reshape `0'
    local rc1 = _rc
    local ch1 = c(changed)
    _rsh_sig
    local sig1 `"$RSH_SIG"'
    local dsig1 `"$RSH_DSIG"'
    local labs1 $RSH_LABS
    quietly save "`ref'", emptyok orphans
    quietly use "`in'", clear
    capture creshape `0'
    local rc2 = _rc
    local ch2 = c(changed)
    if `rc1' != `rc2' {
        test_fail "`name'" "reshape r(`rc1'), creshape r(`rc2')"
        exit
    }
    if `rc1' & !`refuses' {
        test_fail "`name'" "reshape refused with r(`rc1'), so nothing was compared"
        exit
    }
    if !`rc1' & `refuses' {
        test_fail "`name'" "both succeeded where a refusal was expected"
        exit
    }
    _rsh_sig
    if `rc1' {
        capture cf _all using "`in'"
        if _rc | _N != `N0' | "`: sortedby'" != "`sort0'" {
            test_fail "`name'" "data changed after r(`rc1')"
            exit
        }
        mata: st_local("same", strofreal(st_global("RSH_DSIG") == st_local("dsig1")))
        if !`same' {
            test_fail "`name'" "settings after r(`rc1') differ from reshape's"
            exit
        }
        test_pass "`name'"
        exit
    }
    mata: st_local("same", strofreal(st_global("RSH_SIG") == st_local("sig1")))
    if !`same' {
        test_fail "`name'" "description differs from reshape's"
        exit
    }
    * reshape's value labels, and the input's that reshape dropped
    local want `labs1'
    local names1
    foreach l of local labs1 {
        gettoken n : l, parse(":")
        local names1 `names1' `n'
    }
    foreach l of local labs0 {
        gettoken n : l, parse(":")
        if !`: list n in names1' local want `want' `l'
    }
    local want : list sort want
    local got $RSH_LABS
    local got : list sort got
    if !`: list want == got' {
        test_fail "`name'" "value labels defined: `got' instead of `want'"
        exit
    }
    capture cf _all using "`ref'"
    if _rc {
        test_fail "`name'" "values differ from reshape's"
        exit
    }
    if `ch1' != `ch2' {
        test_fail "`name'" "c(changed) `ch2', reshape's `ch1'"
        exit
    }
    test_pass "`name'"
end
