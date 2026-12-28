/* Already ordered input without a Stata sort marker must retain every payload
   and skip stores. A final-row inversion must still match native stable sort.
   str2045 payloads force the column fallback; other cases use row staging. */
do "tests/stata/lib/validate_setup.do"

capture program drop _csort_identity_case
program define _csort_identity_case
    syntax, LAYOUT(string) ALGorithm(string) THReads(integer)
    clear
    quietly set obs 4096
    generate double key = floor((_n - 1) / 16)
    quietly replace key = -0 in 1
    quietly replace key = . in 4094
    quietly replace key = .a in 4095
    quietly replace key = .z in 4096
    generate long row = _n
    generate double payload = sin(_n) * _n
    local keys "key"
    if "`layout'" == "mixed" {
        generate str8 text = string(floor((_n - 1) / 32), "%08.0f")
        local keys "text key"
    }
    if "`layout'" == "fallback" {
        generate str2045 text = "row:" + string(_n)
    }
    local marked : sortedby
    assert `"`marked'"' == ""
    quietly datasignature
    local before `"`r(datasignature)'"'
    quietly csort `keys', algorithm(`algorithm') threads(`threads') nostream nosortedby
    assert r(time_store) == 0
    assert r(stream) == 0
    assert row == _n
    quietly datasignature
    assert `"`r(datasignature)'"' == `"`before'"'

    /* Only the last adjacent pair is inverted. A stable native oracle checks
       both the full key order and row alignment; nosortedby prevents Stata's
       metadata sort from concealing an incorrect plugin order. */
    quietly replace key = -1 in 4096
    tempfile expected
    preserve
    quietly sort `keys', stable
    quietly save `expected'
    restore
    quietly csort `keys', algorithm(`algorithm') threads(`threads') nostream nosortedby
    assert r(time_store) > 0
    quietly cf _all using `expected'
    local marked : sortedby
    assert `"`marked'"' == ""
end

capture program drop _csort_strl_case
program define _csort_strl_case
    syntax, STATE(string) MODE(string) KEY(string) API(string)
    clear
    local n = cond("`state'" == "empty", 0, cond("`state'" == "single", 1, 4))
    quietly set obs `n'
    generate long key = _n
    generate strL text = "payload:" + string(_n)
    generate long row = _n
    if "`state'" == "inverted" quietly replace key = -1 in 4
    if "`state'" == "marked" quietly sort key, stable
    local marked : sortedby
    quietly datasignature
    local before `"`r(datasignature)'"'
    local options ""
    if "`mode'" == "standard" local options "nostream"
    if "`mode'" == "stream" local options "stream(1)"
    if "`api'" == "ado" {
        * csort hands data with strL variables to sort (stable); nosortedby
        * drops the marker, including the already-sorted shortcut.
        preserve
        sort `key', stable
        tempfile expected
        quietly save `expected'
        restore
        csort `key', `options' nosortedby
        cf _all using `expected'
        local after : sortedby
        assert "`after'" == ""
        exit
    }
    * The plugin itself still refuses strL I/O.
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    local index = cond("`key'" == "key", 1, 2)
    capture plugin call ctools_plugin key text row, "csort `index' `options'"
    local rc = _rc
    assert `rc' == 109
    assert row == _n & text == "payload:" + string(_n)
    quietly datasignature
    assert `"`r(datasignature)'"' == `"`before'"'
    local after : sortedby
    assert `"`after'"' == `"`marked'"'
end

quietly {
    foreach threads in 1 8 {
        foreach layout in numeric mixed fallback {
            foreach algorithm in auto lsd msd timsort sample counting merge ips4o {
                capture noisily _csort_identity_case, layout(`layout') ///
                    algorithm(`algorithm') threads(`threads')
                if _rc {
                    test_fail "identity/inversion: `layout' `algorithm' threads(`threads')" "r(`=_rc')"
                }
                else test_pass "identity/inversion: `layout' `algorithm' threads(`threads')"
            }
        }
    }
    foreach state in empty single ordered inverted marked {
        foreach mode in auto standard stream {
            foreach key in key text {
                foreach api in ado plugin {
                    capture noisily _csort_strl_case, state(`state') mode(`mode') key(`key') api(`api')
                    if _rc test_fail "strL: `state' `mode' `key' `api'" "r(`=_rc')"
                    else test_pass "strL: `state' `mode' `key' `api'"
                }
            }
        }
    }
}
/* csort keeps no copy of the data, so a failed store must put every variable
   back itself, in every mode. The plugin's validation hook fault=<var>:<row>
   fails a store once <row> sorted rows are written: in streaming mode only
   the store of plugin variable <var> (any variable of its group when rows
   are staged), otherwise the one store of every variable. str2045 cannot be
   staged, so it forces the column transport (and the column stream). */
capture program drop _csort_fault_case
program define _csort_fault_case
    syntax, MODE(string) LAYOUT(string) VAR(integer) ROW(string) THReads(integer)
    clear
    quietly set obs 3000
    generate long id = _n
    generate double key = mod(_n * 7919, 3001) + (_n == 17) * .5
    generate str8 label = "r" + string(_n)
    generate double y = sin(_n)
    generate int code = mod(_n, 17)
    if "`layout'" == "column" generate str2045 text = "t" + string(_n)
    else generate str12 text = "t" + string(_n)
    generate float z = _n / 3
    sort id
    local marked : sortedby
    tempfile before
    quietly save `before'
    local options
    if "`mode'" == "standard" local options nostream
    if "`mode'" == "stream" local options stream(2)
    if "`row'" == "last" local row = _N - 1
    unab allvars : *
    local strw
    foreach v of local allvars {
        local t : type `v'
        local w = cond(substr("`t'", 1, 3) == "str", substr("`t'", 4, .), "0")
        local strw = cond("`strw'" == "", "`w'", "`strw',`w'")
    }
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture plugin call ctools_plugin `allvars', ///
        "csort threads(`threads') 2 `options' strw:`strw' fault=`var':`row'"
    local rc = _rc
    assert `rc' == 459
    assert id == _n
    cf _all using `before'
    local after : sortedby
    assert `"`after'"' == `"`marked'"'
    * Without the hook the same call sorts
    plugin call ctools_plugin `allvars', "csort threads(`threads') 2 `options' strw:`strw'"
    assert key[_n - 1] <= key if _n > 1
    assert label == "r" + string(id) & code == mod(id, 17) & z == float(id / 3)
end

quietly {
    foreach mode in auto standard stream {
        foreach layout in staged column {
            foreach var in 1 2 4 7 {
                foreach row in 0 1500 last {
                    foreach threads in 1 4 {
                        capture noisily _csort_fault_case, mode(`mode') layout(`layout') ///
                            var(`var') row(`row') threads(`threads')
                        local label "failed store: `mode' `layout' var `var' row `row' threads(`threads')"
                        if _rc test_fail "`label'" "r(`=_rc')"
                        else test_pass "`label'"
                    }
                }
            }
        }
    }
}

/* The sort marker set on zero observations. Where csort.ado's rule takes
   that route, the plugin holds the sorted observations ("hold"), the ado
   drops them, sorts the empty dataset, grows it back with set obs and the
   plugin writes them ("put"). The result must be what sort, stable gives:
   data in the same order, the same marker, e(sample), labels, formats,
   characteristics, notes and xtset settings; and c(sortrngstate) must be
   left alone, as the final sort of ordered data leaves it. */
capture program drop _csort_marker_data
program define _csort_marker_data
    args n
    clear
    set seed 20261127
    quietly set obs `n'
    generate double x = floor(runiform() * 50) / 7
    quietly replace x = .a in 3
    quietly replace x = .b in 5
    quietly replace x = . in 7
    generate str6 s = substr("abcdefghij", 1 + floor(runiform() * 5), 1 + floor(runiform() * 3))
    quietly replace s = "" in 2
    generate byte b = floor(runiform() * 4)
    generate int i = floor(runiform() * 300) - 150
    generate long id = _n
    generate float f = rnormal()
    generate str12 t = "row" + string(floor(runiform() * 1e6))
    label define _csort_bl 0 "zero" 1 "one" 2 "two", replace
    label values b _csort_bl
    label variable x "the x key"
    format f %9.3f
    char x[note] "key char"
    char _dta[who] "marker test"
    notes x: a variable note
    generate int t2 = mod(_n - 1, 20) + 1
    generate long pan = ceil(_n / 20)
end

capture program drop _csort_marker_arm
program define _csort_marker_arm
    syntax, N(integer) KEYS(string) ARM(string) SAVING(string) [ESAMPLE XTSET]
    * (generated in id order, with no marker)
    _csort_marker_data `n'
    if "`xtset'" != "" quietly xtset pan t2
    if "`esample'" != "" quietly regress f i if b > 0
    set sortseed 7
    local rng0 "`c(sortrngstate)'"
    capture scalar drop _csort_held
    if "`arm'" == "sort" sort `keys', stable
    else if "`arm'" == "plugin" csort `keys', nosortedby
    else csort `keys'
    * (sort, stable on unordered data with ties draws from the sort RNG;
    * csort, by either route, sorts only ordered data and draws nothing)
    if "`arm'" != "sort" assert "`c(sortrngstate)'" == "`rng0'"
    local held 0
    capture local held = scalar(_csort_held)
    local marker : sortedby
    if "`esample'" != "" generate byte __es = e(sample)
    * (xtset with no arguments could sort the data again)
    local panel "`_dta[_TSpanel]' `_dta[_TStvar]'"
    c_local marker "`marker'"
    c_local held "`held'"
    c_local panel "`panel'"
    quietly save `"`saving'"', replace
end

capture program drop _csort_marker_case
program define _csort_marker_case
    syntax, N(integer) KEYS(string) EXPect(integer) [ESAMPLE XTSET]
    tempfile ref got
    _csort_marker_arm, n(`n') keys(`keys') arm(sort) saving(`ref') `esample' `xtset'
    local marker0 "`marker'"
    local panel0 "`panel'"
    * the plugin's own order (nosortedby: no final sort repairs it) is sort's,
    * and it leaves no marker
    tempfile own
    _csort_marker_arm, n(`n') keys(`keys') arm(plugin) saving(`own') `esample' `xtset'
    assert "`marker'" == ""
    use `ref', clear
    cf _all using `own'
    _csort_marker_arm, n(`n') keys(`keys') arm(csort) saving(`got') `esample' `xtset'
    assert `held' == `expect'
    assert "`marker'" == "`marker0'" & "`marker'" == "`keys'"
    assert "`panel'" == "`panel0'"
    use `ref', clear
    cf _all using `got'
    use `got', clear
    assert `"`: variable label x'"' == "the x key"
    assert "`: value label b'" == "_csort_bl"
    assert "`: format f'" == "%9.3f"
    assert `"`x[note]'"' == "key char"
    assert `"`x[note1]'"' == "a variable note"
    assert `"`_dta[who]'"' == "marker test"
end

quietly {
    * string key, two numeric keys, a repeated key, one numeric key from 1
    * million observations: held; one numeric key below 1 million, keys
    * already in order: sort, stable. Each case: keys|N|held|options
    foreach spec in "s x|120000|1|" "t|120000|1|esample xtset" "i x|120000|1|" ///
        "x x b|120000|1|esample" "f|1000000|1|xtset" "f|120000|0|" "id|1000000|0|" {
        tokenize "`spec'", parse("|")
        local keys "`1'"
        local n "`3'"
        local expect "`5'"
        local opts "`7'"
        capture noisily _csort_marker_case, n(`n') keys(`keys') expect(`expect') `opts'
        local label "sort marker on zero observations: `keys' N=`n' `opts'"
        if _rc test_fail "`label'" "r(`=_rc')"
        else test_pass "`label'"
    }
}

/* put: writes only what hold kept, into a dataset of the held size. A store
   that fails writes the observations back in their original order. */
capture program drop _csort_put_case
program define _csort_put_case
    syntax, WHAT(string) THReads(integer)
    _csort_marker_data 150000
    tempfile before
    quietly save `before'
    unab allvars : *
    local strw
    foreach v of local allvars {
        local t : type `v'
        local w = cond(substr("`t'", 1, 3) == "str", substr("`t'", 4, .), "0")
        local strw = cond("`strw'" == "", "`w'", "`strw',`w'")
    }
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    if "`what'" == "nothing held" {
        capture plugin call ctools_plugin `allvars', "csort put"
        assert _rc == 198
        cf _all using `before'
        exit
    }
    * key s (plugin variable 2)
    plugin call ctools_plugin `allvars', "csort threads(`threads') hold 2 strw:`strw'"
    assert scalar(_csort_held) == 1
    cf _all using `before'
    if "`what'" == "released" {
        * release frees what hold kept, with nothing to write (the ado's
        * path when set obs fails)
        plugin call ctools_plugin, "csort release"
        capture plugin call ctools_plugin `allvars', "csort put"
        assert _rc == 198
        cf _all using `before'
        * and freeing nothing is no error
        plugin call ctools_plugin, "csort release"
        exit
    }
    if "`what'" == "freed by another call" {
        plugin call ctools_plugin `allvars', "csort threads(`threads') 5 strw:`strw'"
        capture plugin call ctools_plugin `allvars', "csort put"
        assert _rc == 198
        assert id[_n - 1] <= id if _n > 1
        exit
    }
    local N = _N
    quietly drop in 1/l
    sort s, stable
    if "`what'" == "count changed" quietly set obs `=`N' + 1'
    else quietly set obs `N'
    if "`what'" == "count changed" {
        capture plugin call ctools_plugin `allvars', "csort put"
        assert _rc == 198
        exit
    }
    if "`what'" == "write fails" {
        capture plugin call ctools_plugin `allvars', "csort put fault=1:70000"
        assert _rc == 459
        * the original order, every variable
        assert id == _n
        cf _all using `before'
        exit
    }
    plugin call ctools_plugin `allvars', "csort put"
    local marked : sortedby
    assert "`marked'" == "s"
    assert s[_n - 1] <= s if _n > 1
    sort id
    cf _all using `before'
end

quietly {
    foreach what in "nothing held" "released" "freed by another call" "count changed" "write fails" "writes" {
        foreach threads in 1 4 {
            capture noisily _csort_put_case, what(`what') threads(`threads')
            local label "csort put: `what' threads(`threads')"
            if _rc test_fail "`label'" "r(`=_rc')"
            else test_pass "`label'"
        }
    }
}
* Raw plugin calls above bypass the ado's cleanup. Release their private
* results here so subsequent calls start with the same session as a user.
_ctools_cleanup csort

* When set obs cannot grow the emptied dataset back, the sorted observations
* are lost: csort says so (with set obs's error) and frees the plugin's copy,
* so that nothing is held after it
capture noisily {
    _csort_marker_data 150000
    global CTOOLS_csort_fault setobs
    capture noisily csort s x
    local rc = _rc
    global CTOOLS_csort_fault
    assert `rc' == 909
    assert _N == 0 & c(k) == 9
    unab allvars : *
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture plugin call ctools_plugin `allvars', "csort put"
    assert _rc == 198
    * nosortedby never empties the dataset
    _csort_marker_data 150000
    tempfile before
    quietly save `before'
    global CTOOLS_csort_fault setobs
    csort s x, nosortedby
    global CTOOLS_csort_fault
    assert _N == 150000
    sort s x, stable
    tempfile ref
    quietly save `ref'
    use `before', clear
    csort s x, nosortedby
    cf _all using `ref'
}
global CTOOLS_csort_fault
if _rc test_fail "held observations released when set obs fails" "r(`=_rc')"
else test_pass "held observations released when set obs fails"

* Automatic streaming follows the memory available: with little, csort
* streams; with plenty, it does not, however many variables. Either way the
* data are those of sort, stable.
capture program drop _csort_memory_case
program define _csort_memory_case
    syntax, MEMory(string) STREAM(integer) [WIDE]
    clear
    set seed 4242
    quietly set obs 250000
    generate double x = floor(runiform() * 1000)
    generate str20 s = "k" + string(floor(runiform() * 5000))
    generate long id = _n
    if "`wide'" != "" {
        forvalues j = 1/31 {
            generate float v`j' = runiform()
        }
    }
    tempfile before ref
    quietly save `before'
    sort s x, stable
    quietly save `ref'
    use `before', clear
    global CTOOLS_csort_memavail `memory'
    capture noisily csort s x, nosortedby
    local rc = _rc
    global CTOOLS_csort_memavail
    assert `rc' == 0
    assert r(stream) == `stream'
    cf _all using `ref'
end

quietly {
    foreach spec in "0|1|" "1000000|1|" "1000000000000|0|" "1000000000000|0|wide" "1000000|1|wide" {
        tokenize "`spec'", parse("|")
        local memory "`1'"
        local stream "`3'"
        local wide "`5'"
        capture noisily _csort_memory_case, memory(`memory') stream(`stream') `wide'
        global CTOOLS_csort_memavail
        local label "automatic streaming by available memory: `memory' bytes `wide'"
        if _rc test_fail "`label'" "r(`=_rc')"
        else test_pass "`label'"
    }
}

* csort on an empty dataset posts its own r() and leaves no plugin scalars
capture noisily {
    clear
    set obs 300000
    generate double price = runiform()
    quietly csort price, stream(4)
    clear
    set obs 0
    generate x = .
    csort x
    assert r(N) == 0 & r(stream) == 0
    local left : all scalars "_csort_*"
    local keep _csort_held
    local left : list left - keep
    assert "`left'" == ""
}
if _rc test_fail "csort on an empty dataset posts its own r() and leaves no plugin scalars" "r(`=_rc')"
else test_pass "csort on an empty dataset posts its own r() and leaves no plugin scalars"

* the held route passes threads() to the store (csort put) as well as the
* sort: threads(1) gives the same rows and marker as sort, stable
capture noisily {
    tempfile ref
    _csort_marker_data 120000
    sort s x, stable
    quietly save `ref'
    _csort_marker_data 120000
    capture scalar drop _csort_held
    csort s x, threads(1)
    assert scalar(_csort_held) == 1
    assert "`: sortedby'" == "s x"
    cf _all using `ref'
}
if _rc test_fail "held route with threads(1) stores the sorted rows" "r(`=_rc')"
else test_pass "held route with threads(1) stores the sorted rows"

* sort leaves c(changed) as it was; so does the held route, which empties the
* dataset on the way, with and without e(sample)
foreach keys in "s" "x id" {
    foreach changed in 0 1 {
        foreach esample in 0 1 {
            capture noisily {
                _csort_marker_data 100000
                if `esample' quietly regress f id in 1/500
                capture scalar drop _csort_held
                mata: st_updata(`changed')
                csort `keys'
                assert scalar(_csort_held) == 1
                assert c(changed) == `changed'
                if `esample' {
                    quietly count if e(sample)
                    assert r(N) == 500
                }
            }
            local label "held route keeps c(changed) = `changed': `keys', e(sample) `esample'"
            if _rc test_fail "`label'" "r(`=_rc')"
            else test_pass "`label'"
            ereturn clear
        }
    }
}

print_summary "csort_identity"
    global CTOOLS_TEST_COMPLETE "checks"
