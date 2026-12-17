* cbsample without weight() keeps the drawn observations and appends each
* one's extra copies after the last observation, as drop if and expand do
* with its draw counts. The plugin writes the copies; with a strL variable
* or e(sample) in memory, which it cannot copy, expand does. Either way the
* data, the sort order Stata records and e(sample) must be those of drop
* and expand applied to the counts weight() stores from the same seed.
* weight() stores the counts in the variable itself when they fit its
* storage type and copies them with replace otherwise.
do tests/stata/lib/validate_setup.do
set seed 31

capture program drop _cbs_expansion_data
program define _cbs_expansion_data
    args setup n
    clear
    set seed 5150
    quietly set obs `n'
    gen long id = _n
    gen byte b = mod(_n, 7)
    gen int i = mod(_n * 13, 501) - 250
    gen float f = runiform()
    gen double d = cond(mod(_n, 11) == 0, .a, rnormal())
    gen str5 s5 = substr("abcdefgh", 1 + mod(_n, 4), 1 + mod(_n, 5))
    gen str30 s30 = cond(mod(_n, 9) == 0, "", "row " + string(_n) + " of the data")
    gen byte st = 1 + mod(_n * 7, 5)
    gen long cl = ceil(_n / 6)
    gen byte flag = mod(_n, 3) != 0
    gen double x = rnormal()
    gen double y = x + rnormal()
    * id breaks ties in f: a draw needs the same data in the same order
    sort f id
    if "`setup'" == "strl" gen strL big = "long text " + string(_n)
    if "`setup'" == "esample" quietly regress y x if flag
end

capture program drop _cbs_expansion_case
program define _cbs_expansion_case
    * qual(): if and in, applied to the data each run makes
    syntax [anything], NAME(string) SETUP(string) N(integer) [OPTS(string) QUAL(string)]
    * Reference: the weight() counts of the same seed, dropped and expanded
    _cbs_expansion_data `setup' `n'
    gen double __w = .
    set seed 4242
    quietly cbsample `anything' `qual', `opts' weight(__w)
    quietly drop if __w == 0
    quietly expand __w
    drop __w
    local sort_ref : sortedby
    * e(sample) is a hidden column: compare it as a variable
    if "`setup'" == "esample" gen byte __es = e(sample)
    quietly datasignature
    local sig_ref "`r(datasignature)'"
    local n_ref = _N
    * cbsample itself
    _cbs_expansion_data `setup' `n'
    set seed 4242
    capture noisily cbsample `anything' `qual', `opts'
    local rc = _rc
    local sort_got : sortedby
    if "`setup'" == "esample" gen byte __es = e(sample)
    quietly datasignature
    local sig_got "`r(datasignature)'"
    if !`rc' & "`sig_got'" == "`sig_ref'" & "`sort_got'" == "`sort_ref'" {
        test_pass "`name'"
    }
    else {
        test_fail "`name'" "rc=`rc' N=`=_N' vs `n_ref', sortedby [`sort_got'] vs [`sort_ref'], signature `sig_got' vs `sig_ref'"
    }
end

* Copies through the plugin, in small data and in data large enough for
* parallel transfers
foreach n in 3000 300000 {
    _cbs_expansion_case, name("copies, whole data (N=`n')") setup(plain) n(`n')
    _cbs_expansion_case, name("copies, if (N=`n')") setup(plain) n(`n') qual(if flag)
    _cbs_expansion_case, name("copies, strata (N=`n')") setup(plain) n(`n') opts(strata(st))
    _cbs_expansion_case, name("copies, clusters (N=`n')") setup(plain) n(`n') opts(cluster(cl))
}
_cbs_expansion_case 500, name("copies, resample size") setup(plain) n(3000)
_cbs_expansion_case, name("copies, in range") setup(plain) n(3000) qual(in 100/2000)
_cbs_expansion_case 3, name("copies, strata and clusters") setup(plain) n(3000) opts(strata(st) cluster(cl))
* A single draw adds no observation: the sort order stays recorded
_cbs_expansion_case 1, name("no copies, sort order kept") setup(plain) n(3000)
* expand instead of the plugin
_cbs_expansion_case, name("copies by expand with a strL variable") setup(strl) n(3000)
_cbs_expansion_case, name("copies by expand with e(sample)") setup(esample) n(3000) qual(if flag)

* weight(): the counts are stored in the variable itself when they fit its
* type, which is unchanged; they are those a double variable receives
capture noisily {
    clear
    set obs 400
    gen long cl = ceil(_n / 4)
    foreach t in byte int long float double {
        gen `t' w_`t' = .
        set seed 77
        cbsample, weight(w_`t')
        assert "`: type w_`t''" == "`t'"
        set seed 77
        cbsample, cluster(cl) weight(w_`t')
        assert "`: type w_`t''" == "`t'"
    }
    foreach t in byte int long float {
        assert w_`t' == w_double
    }
}
if _rc test_fail "weight(): stored in place in every numeric type" "r(`=_rc')"
else test_pass "weight(): stored in place in every numeric type"

* weight() on the variable the data are sorted by: replace forgets the sort
* order when it changes a value of a sort key
capture noisily {
    clear
    set obs 200
    gen double w = 0
    gen double wd = .
    sort w
    set seed 79
    cbsample, weight(w)
    set seed 79
    cbsample, weight(wd)
    assert w == wd
    assert "`: sortedby'" == ""
}
if _rc test_fail "weight(): sort key replaced" "r(`=_rc')"
else test_pass "weight(): sort key replaced"

print_summary "cbsample expansion"
global CTOOLS_TEST_COMPLETE "checks"
