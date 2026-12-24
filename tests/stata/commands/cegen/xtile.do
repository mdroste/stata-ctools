* xtile() against its references: egenmore's egen xtile() (_gxtile.ado 2.1,
* SSC egenmore) for every option, with and without by-groups, the by
* prefix, if and in, storage types, weights and errors; Stata's xtile
* command looped over the groups (nquantiles, altdef, weights, cutpoints);
* and pctile() with altdef or weights() against _pctile within each group.
* Ties at the cut points, missing values, groups of 0 to 2 observations,
* string and numeric keys with missing values, byte/int/float sources.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/cegen_helpers.do"
capture findfile _gxtile.ado
if _rc {
    di as error "cegen_xtile: egenmore's _gxtile.ado is not installed:"
    di as error "    ssc install egenmore"
    exit 601
}

* _cegen_tloop newvar src by "weight" "options": Stata's xtile within each
* group of by, the categories in double newvar; .z in the groups where
* xtile refuses (no observations, more quantiles than observations + 1)
capture program drop _cegen_tloop
program define _cegen_tloop
    args new src by wt opts
    quietly generate double `new' = .
    quietly levelsof `by', local(levels)
    tempvar t
    foreach l of local levels {
        capture drop `t'
        capture xtile `t' = `src' `wt' if `by' == `l', `opts'
        if _rc == 0 quietly replace `new' = `t' if `by' == `l'
        else quietly replace `new' = .z if `by' == `l'
    }
end

quietly {
    clear
    set seed 20261127
    set obs 4000
    gen long id = _n
    * 60 groups, then groups of 1 and 2 observations, and a group whose
    * values are all missing
    gen int g = ceil(runiform() * 60)
    replace g = 100 + _n in 1/30
    replace g = 200 + ceil(_n / 2) in 31/60
    replace g = 300 in 61/70
    gen byte h = mod(_n, 3)
    gen double y = round(rnormal() * 20) / 4
    replace y = . if runiform() < .06
    replace y = .a if runiform() < .01
    replace y = . if g == 300
    gen float yf = rnormal() * 10
    replace yf = . if runiform() < .05
    gen byte yb = floor(runiform() * 6)
    replace yb = .b if runiform() < .03
    gen int yi = floor(runiform() * 400) - 200
    gen str6 s = "k" + string(mod(g, 13))
    replace s = "" if mod(g, 13) == 4
    gen gm = g
    replace gm = . if mod(id, 17) == 0
    replace gm = .c if mod(id, 23) == 0
    gen double wi = ceil(runiform() * 4)
    gen double wt = 0.1 * ceil(runiform() * 7)
    gen float wf = runiform()
    gen double w0 = cond(runiform() < .25, 0, ceil(runiform() * 3))
    replace w0 = . if runiform() < .05
    * group 7's weights are zero or missing
    replace w0 = cond(mod(id, 2), 0, .) if g == 7

    * egenmore
    foreach o in "" "nq(2)" "nq(3)" "nq(4)" "nq(10)" "nq(150)" "p(50)" "p(10 50 90)" ///
        "p(33.3 66.6)" "p(25 25 50)" "p(10(10)90)" "p(1 99)" "p(12.5(25)87.5)" ///
        "altdef" "nq(4) altdef" "p(33.3 66.6) altdef" "nq(5) w(wi)" "p(20 50) w(wt)" ///
        "nq(4) w(wf)" "nq(3) w(w0)" "p(10 90) w(w0)" {
        local c = cond(`"`o'"' != "", ",", "")
        _cegen_cmp xtile : NEW = xtile(y)`c' `o'
        _cegen_cmp xtile : NEW = xtile(y) if h == 1`c' `o'
        _cegen_cmp xtile : NEW = xtile(y) in 100/3000`c' `o'
        _cegen_cmp xtile : NEW = xtile(y), by(g) `o'
        _cegen_cmp xtile : NEW = xtile(y) if h != 2, by(s) `o'
        _cegen_cmp xtile : NEW = xtile(y), by(gm h) `o'
        * the by prefix needs data sorted by the groups
        sort g id
        _cegen_cmp xtile by g : NEW = xtile(y)`c' `o'
        sort s h id
        _cegen_cmp xtile by s h : NEW = xtile(y) if id > 300`c' `o'
        sort id
        _cegen_cmp xtile : NEW = xtile(yf), by(g) `o'
        _cegen_cmp xtile : NEW = xtile(yb), by(s) `o'
        _cegen_cmp xtile : NEW = xtile(yi)`c' `o'
    }
    * storage types: replace widens byte and int
    foreach t in byte int long float double {
        _cegen_cmp xtile : `t' NEW = xtile(y), nq(4) by(g)
        _cegen_cmp xtile : `t' NEW = xtile(id), nq(150)
        _cegen_cmp xtile : `t' NEW = xtile(id), nq(1601) by(h)
    }
    * data sorted by the groups take runs without a permutation
    sort g y
    foreach o in "nq(4)" "p(10 50 90) w(wi)" "nq(3) altdef" {
        _cegen_cmp xtile : NEW = xtile(y), by(g) `o'
        _cegen_cmp xtile by g : NEW = xtile(yf), `o'
    }
    sort id
    * empty and one-observation samples
    _cegen_cmp xtile : NEW = xtile(y) if y > 1e9
    _cegen_cmp xtile : NEW = xtile(y) if y > 1e9, by(g)
    _cegen_cmp xtile : NEW = xtile(y) in 5, nq(10)
    _cegen_cmp xtile : NEW = xtile(y) in 5/6, nq(10) w(wi)
    * errors, and the option forms egenmore takes
    foreach o in "nq(1)" "nq(0)" "nq(-3)" "nq(2.5)" "nq(abc)" "p(75 25)" "p(0 50)" ///
        "p(50 100)" "p(abc)" "nq(3) p(50)" "w(wi) altdef" "w(s)" "nq(1e1)" "p() nq()" ///
        "nq( 3 )" "w(wi/2)" "w(wi*(id > 1500))" "percentiles(30 60) weights(wi)" ///
        "nquantiles(6) altdef" "n(3)" "pc(50)" {
        * egenmore refuses all but the option forms it takes
        local f fails
        if inlist(`"`o'"', "nq(1e1)", "p() nq()", "nq( 3 )", "w(wi/2)", "w(wi*(id > 1500))") | ///
            inlist(`"`o'"', "percentiles(30 60) weights(wi)", "nquantiles(6) altdef", "n(3)") local f
        _cegen_cmp xtile `f' : NEW = xtile(y), `o'
    }
    _cegen_cmp xtile fails : NEW = xtile(s)
    _cegen_cmp xtile fails : str5 NEW = xtile(y)
    gen double wn = wi
    replace wn = -1 in 2000
    _cegen_cmp xtile fails : NEW = xtile(y), w(wn)
    _cegen_cmp xtile fails : NEW = xtile(y), w(wn) by(g)
    * a negative weight where the value is missing is not used
    replace wn = cond(y >= ., -1, wi)
    _cegen_cmp xtile : NEW = xtile(y), w(wn) by(g)
    drop wn

    * percentiles() as _pctile reads it: every digit of a number (numlist
    * shows 13) and ranges expanded as Stata expands them
    local t1 = 100/3
    local t2 = 200/3
    local s1 = 100/7
    local s3 = 500/7
    foreach o in "p(`t1' `t2')" "p(`t1' `t2') altdef" "p(`s1', 50 `s3')" "p(10(3.3)90)" ///
        "p(1(0.7)30) altdef" "p(5 10 (3.3) 40, 60)" "p(0.1[0.1]0.9)" "p(50(0.05)55)" ///
        "p(12.34567890123456 50)" "p(2.5/7.5 33.3)" {
        _cegen_cmp xtile : NEW = xtile(y), `o'
        _cegen_cmp xtile : NEW = xtile(y), by(g) `o'
        _cegen_cmp xtile : NEW = xtile(yf), by(s) `o'
    }
    preserve
    * x = 1..32 with x[11] just above 11: the cut point 100/3 (altdef) is
    * within 2 units in the last place of it
    clear
    set obs 32
    gen double x = _n
    replace x = 11 + 1e-13 in 11
    _cegen_cmp xtile : NEW = xtile(x), p(`t1') altdef
    * terciles in groups of 30: n*p/100 is 10 to within 1e-15
    clear
    set obs 300
    gen int gg = ceil(_n / 30)
    gen double x = rnormal()
    _cegen_cmp xtile : NEW = xtile(x), p(`t1' `t2') by(gg)
    _cegen_cmp xtile : NEW = xtile(x) in 1/30, p(`t1' `t2')
    restore

    * many more cut points than values: the cut points kept as runs
    _cegen_cmp xtile : NEW = xtile(y) if id <= 150, nq(400) by(h)
    _cegen_cmp xtile : NEW = xtile(yi) in 1/100, nq(1601)
    _cegen_cmp xtile : NEW = xtile(y) if id <= 300, nq(1000) by(s)
    * the limit of nquantiles(): 2^24, egenmore's error code above it
    foreach q in 16777217 3000000000 1e20 {
        capture drop xc
        capture cegen xc = xtile(y), nq(`q')
        local rc_c = _rc
        capture confirm variable xc
        if `rc_c' == 198 & _rc == 111 test_pass "cegen_xtile nq(`q') refused"
        else test_fail "cegen_xtile nq(`q') refused" "rc `rc_c', variable left `=!_rc'"
        capture drop xc
    }
    capture drop xc
    capture cegen double xc = xtile(y), nq(16777216) by(g)
    local rc_c = _rc
    local bad 0
    if `rc_c' == 0 {
        sort g y id
        by g: gen byte __dec = xc < xc[_n-1] if _n > 1 & y < .
        count if __dec == 1
        local bad = r(N)
        count if xc > 16777216 & xc < .
        local bad = `bad' + r(N)
        drop __dec
        sort id
    }
    if `rc_c' == 0 & `bad' == 0 test_pass "cegen_xtile nq(16777216) by(g)"
    else test_fail "cegen_xtile nq(16777216) by(g)" "rc `rc_c', `bad' values"
    capture drop xc

    * one large group: parallel selection, the weighted parallel sort
    preserve
    clear
    set obs 300000
    gen double x = rnormal()
    replace x = . in 1/1000
    gen float xf = round(rnormal() * 8)
    gen double w = runiform() * 2
    replace w = 0 if mod(_n, 20) == 0
    gen byte gg = mod(_n, 7)
    foreach o in "nq(10)" "p(1 33.3 50 99)" "nq(7) altdef" "nq(10) w(w)" "p(10 50 90) w(w)" {
        _cegen_cmp xtile : NEW = xtile(x), `o'
        _cegen_cmp xtile : NEW = xtile(xf), `o'
    }
    _cegen_cmp xtile : NEW = xtile(x), nq(4) w(w) by(gg)
    foreach a in "w(w)" "altdef" {
        local wt = cond("`a'" == "w(w)", "[aw=w]", "")
        local alt = cond("`a'" == "altdef", "altdef", "")
        cegen double pc = pctile(x), p(37) `a'
        _pctile x `wt', p(37) `alt'
        scalar __cegen_r1 = r(r1)
        count if pc != scalar(__cegen_r1)
        if r(N) == 0 test_pass "cegen_xtile pctile(), one large group, `a'"
        else test_fail "cegen_xtile pctile(), one large group, `a'" "`r(N)' values"
        cegen double pt = pctile(x), p(37) `a' threads(1)
        count if pc != pt
        if r(N) == 0 test_pass "cegen_xtile pctile(), one large group, `a', threads(1)"
        else test_fail "cegen_xtile pctile(), one large group, `a', threads(1)" "`r(N)' values"
        drop pc pt
    }
    restore

    * expressions (egenmore takes only a variable name)
    gen double e1 = y * 2 + 1
    cegen double c1 = xtile(y * 2 + 1), nq(5) by(g)
    egen double r1 = xtile(e1), nq(5) by(g)
    count if c1 != r1
    if r(N) == 0 test_pass "cegen_xtile expression source"
    else test_fail "cegen_xtile expression source" "`r(N)' values"
    drop e1 c1 r1

    * threads do not change the categories
    foreach o in "nq(4)" "p(10 50 90) w(wt)" "nq(3) altdef" {
        cegen double t1 = xtile(y), by(g) `o' threads(1)
        cegen double t4 = xtile(y), by(g) `o' threads(4)
        count if t1 != t4
        if r(N) == 0 test_pass "cegen_xtile threads(1) and threads(4): `o'"
        else test_fail "cegen_xtile threads(1) and threads(4): `o'" "`r(N)' values"
        drop t1 t4
    }

    * Stata's xtile command
    * xtile drops observations with zero or missing weights from the
    * sample; egenmore keeps them, so they are compared where w0 > 0
    foreach spec in "y|nq(2)|" "y|nq(5)|" "y|nq(7) altdef|" "yf|nq(4)|" "yb|nq(3)|" ///
        "yi|nq(10)|" "y|nq(4)|[aw=wi]" "y|nq(3)|[aw=wt]" "y|nq(6)|[fw=wi]" "y|nq(4)|[aw=w0]" {
        gettoken v spec : spec, parse("|")
        gettoken bar spec : spec, parse("|")
        gettoken o spec : spec, parse("|")
        gettoken bar wt : spec, parse("|")
        local copt "`o'"
        if "`wt'" != "" {
            local wv = regexr(regexr("`wt'", "^\[[a-z]+=", ""), "\]$", "")
            local copt "`o' w(`wv')"
        }
        foreach by in g s h {
            capture drop xr xc
            if "`by'" == "s" {
                egen int sg = group(s), missing
                _cegen_tloop xr `v' sg "`wt'" "`o'"
                drop sg
            }
            else _cegen_tloop xr `v' `by' "`wt'" "`o'"
            cegen double xc = xtile(`v'), by(`by') `copt'
            if "`wt'" != "" count if xr != xc & !missing(`wv') & `wv' > 0 & xr != .z
            else count if xr != xc & xr != .z
            if r(N) == 0 test_pass "cegen_xtile xtile command `v' `o' `wt' by `by'"
            else test_fail "cegen_xtile xtile command `v' `o' `wt' by `by'" "`r(N)' values"
        }
        capture drop xr xc
        xtile xr = `v' `wt', `o'
        cegen double xc = xtile(`v'), `copt'
        if "`wt'" != "" count if xr != xc & !missing(`wv') & `wv' > 0
        else count if xr != xc
        if r(N) == 0 test_pass "cegen_xtile xtile command `v' `o' `wt'"
        else test_fail "cegen_xtile xtile command `v' `o' `wt'" "`r(N)' values"
        drop xr xc
    }

    * cutpoints(): the nonmissing values of a variable over all observations,
    * repeated values and values below the smallest one included
    gen double cp = .
    replace cp = -3 in 3900
    replace cp = 0 in 3950
    replace cp = 0 in 3951
    replace cp = 4.25 in 3999
    replace cp = .a in 3998
    replace cp = -100 in 4000
    foreach src in y yf yb yi {
        foreach sample in "" "in 10/400" "if h == 2" {
            capture drop xr xc
            xtile xr = `src' `sample', cutpoints(cp)
            cegen xc = xtile(`src') `sample', cutpoints(cp)
            count if xr != xc
            local bad = r(N)
            if "`: type xc'" != "float" local bad = `bad' + 1
            if `bad' == 0 test_pass "cegen_xtile cutpoints `src' `sample'"
            else test_fail "cegen_xtile cutpoints `src' `sample'" "`bad' values"
            capture drop xb
            cegen xb = xtile(`src') `sample', cutpoints(cp) by(g)
            count if xr != xb
            if r(N) == 0 test_pass "cegen_xtile cutpoints `src' `sample' by(g)"
            else test_fail "cegen_xtile cutpoints `src' `sample' by(g)" "`r(N)' values"
        }
    }
    capture drop xr xc xb
    gen double cp2 = yi in 1/300
    xtile xr = y, cutpoints(cp2)
    cegen byte xc = xtile(y), cutpoints(cp2)
    count if xr != xc
    if r(N) == 0 & "`: type xc'" == "int" test_pass "cegen_xtile cutpoints, many"
    else test_fail "cegen_xtile cutpoints, many" "`r(N)' values, type `: type xc'"
    drop xr xc
    foreach o in "nq(3)" "p(50)" "w(wi)" "altdef" {
        capture drop xc
        capture cegen xc = xtile(y), cutpoints(cp) `o'
        local rc_c = _rc
        capture confirm variable xc
        if `rc_c' == 198 & _rc == 111 test_pass "cegen_xtile cutpoints with `o' refused"
        else test_fail "cegen_xtile cutpoints with `o' refused" "rc `rc_c', variable left `=!_rc'"
        capture drop xc
    }
    * a sample without a nonmissing value: xtile's "no observations"
    capture drop xc
    capture drop xr
    capture cegen xc = xtile(y) if y > 1e9, cutpoints(cp)
    local rc_c = _rc
    capture xtile xr = y if y > 1e9, cutpoints(cp)
    if `rc_c' == _rc & `rc_c' == 2000 test_pass "cegen_xtile cutpoints, no observations"
    else test_fail "cegen_xtile cutpoints, no observations" "rc cegen `rc_c' xtile `=_rc'"
    capture drop xc
    capture drop xr
    capture drop xc
    capture cegen xc = xtile(y) if y > 1e9, cutpoints(cp) by(g)
    local rc_c = _rc
    capture confirm variable xc
    if `rc_c' == 2000 & _rc == 111 test_pass "cegen_xtile cutpoints, no observations, by(g)"
    else test_fail "cegen_xtile cutpoints, no observations, by(g)" "rc `rc_c', variable left `=!_rc'"
    capture drop xc
    replace cp = .
    capture cegen xc = xtile(y), cutpoints(cp)
    local rc_c = _rc
    capture xtile xr = y, cutpoints(cp)
    if `rc_c' == _rc & `rc_c' == 2000 test_pass "cegen_xtile cutpoints all missing"
    else test_fail "cegen_xtile cutpoints all missing" "rc cegen `rc_c' xtile `=_rc'"
    capture drop xc xr
    capture drop xc
    capture cegen xc = xtile(y), cutpoints(s)
    local rc_c = _rc
    capture confirm variable xc
    if `rc_c' == 109 & _rc == 111 test_pass "cegen_xtile string cutpoints refused"
    else test_fail "cegen_xtile string cutpoints refused" "rc `rc_c', variable left `=!_rc'"
    capture drop xc

    * pctile() with altdef or weights()
    foreach a in "altdef" "w(wi)" "w(wt)" "w(w0)" {
        local wt = cond(substr("`a'", 1, 2) == "w(", "[aw=" + substr("`a'", 3, length("`a'") - 3) + "]", "")
        local alt = cond("`a'" == "altdef", "altdef", "")
        foreach p in 10 25 50 66.6 90 {
            capture drop pc pr
            cegen double pc = pctile(y), p(`p') `a' by(g)
            gen double pr = .
            levelsof g, local(levels)
            foreach l of local levels {
                capture _pctile y `wt' if g == `l', p(`p') `alt'
                if _rc == 0 replace pr = r(r1) if g == `l'
            }
            count if pr != pc & !(missing(pr) & missing(pc))
            if r(N) == 0 test_pass "cegen_xtile pctile(), p(`p') `a' by(g)"
            else test_fail "cegen_xtile pctile(), p(`p') `a' by(g)" "`r(N)' values"
            capture drop pc
            cegen double pc = pctile(y) if h, p(`p') `a'
            _pctile y `wt' if h, p(`p') `alt'
            scalar __cegen_r1 = r(r1)
            count if (pc != scalar(__cegen_r1)) & h
            if r(N) == 0 test_pass "cegen_xtile pctile(), p(`p') `a'"
            else test_fail "cegen_xtile pctile(), p(`p') `a'" "`r(N)' values"
        }
    }
    capture drop pc pr
    capture drop pc
    capture cegen pc = pctile(y), w(wi) altdef
    local rc_c = _rc
    capture confirm variable pc
    if `rc_c' == 111 & _rc == 111 test_pass "cegen_xtile pctile weights with altdef refused"
    else test_fail "cegen_xtile pctile weights with altdef refused" "rc `rc_c', variable left `=!_rc'"
    capture drop pc
    * without the options, pctile() is egen's
    _cegen_cmp xtile : double NEW = pctile(y), p(33.3) by(g)
}
* The options egen does not have, with a by-value longer than 2,045 bytes
capture noisily {
    clear
    set obs 60
    set seed 8
    gen double y = runiform()
    gen double w = 1 + mod(_n, 3)
    gen byte g = mod(_n, 3)
    gen strL L = cond(g == 0, "", cond(g == 1, 3000 * "x", "k"))
    gen double cuts = _n / 5 in 1/4
    local k 0
    foreach spec in "pctile(y), altdef p(30)" "pctile(y), weights(w) p(30)" "xtile(y), cutpoints(cuts)" "xtile(y), nq(4)" "mean(y)," {
        local ++k
        cegen a`k' = `spec' by(g)
        cegen b`k' = `spec' by(L)
        assert a`k' == b`k'
    }
}
if _rc test_fail "cegen_xtile options with a long strL by-value" "r(`=_rc')"
else test_pass "cegen_xtile options with a long strL by-value"
print_summary "cegen_xtile"
    global CTOOLS_TEST_COMPLETE "checks"
