* binary_helpers.do: compare clogistic with logit and cprobit with probit.
* Loaded by the clogistic and cprobit tests after validate_setup.do.
*
* _bin_same <logit|probit> <arguments> [if] [in] [weight], testname() [opts()
*     copts() nosample]
*     fits Stata's command and the ctools one with the same arguments (opts()
*     to both, copts() to the ctools command only) and requires the same
*     results: every e() scalar, macro and matrix logit or probit posts
*     (hidden ones included), with the same names. Counts, codes, names,
*     macros, e(rules), e(Cns) and e(sample) are exact; e(b), e(V),
*     e(V_modelbased), e(mns), e(ilog) and the real-valued scalars agree
*     to $DEFAULT_SIGFIGS significant figures (an off-diagonal covariance
*     may also be zero within roundoff at the scale of the standard
*     errors); e(gradient) is a roundoff-level vector at convergence, so
*     its two versions must differ by less than 1e-7 standard errors of
*     each coefficient. The ctools command must also post e(ctools_cmd);
*     with fallback it must instead have left the fit to Stata's command
*     (no e(ctools_cmd)), for designs the plugin is meant to decline.
*
* _bin_error <logit|probit> "<arguments>": both commands stop with the same
*     return code (and a nonzero one).
*
* _bin_stored <logit|probit>, setup() args() testname() [rargs()]
*     an if or a weight that names stored results: runs setup before each
*     command (it leaves the results args() names) and requires the same
*     e(N), e(b), e(V), e(sample) and e(wtype), and e(cmdline) and e(wexp)
*     with the text as typed (pw or pweight). rargs() are the reference's arguments where
*     Stata's command loses the stored result itself.
*
* _bin_factor_samples <logit|probit>: i.f terms whose levels depend on which
*     rows have missing values (the plugin finds the levels first and drops
*     the missing values as it loads the data): levels that only such rows
*     hold, values a factor may not have on them, absent base levels.
*
* _bin_large_designs <logit|probit>: 140,000 observations, enough for every
*     parallel path: large effects (the step search goes on past the full
*     step), more parameters than one block of the factorization, many
*     clusters, rare outcomes that many levels predict perfectly.
*
* _bin_native: whether the last fit came from the plugin (e(ctools_cmd)
*     set) rather than from the original command; sets r(native).

capture program drop _bin_stored
program define _bin_stored
    gettoken link 0 : 0, parse(" ,")
    syntax , SETUP(string asis) ARGS(string asis) TESTname(string) [RARGS(string asis)]
    local cmd = cond("`link'" == "logit", "clogistic", "cprobit")
    if `"`rargs'"' == "" local rargs `"`args'"'
    global ASE_DIFFS
    tempvar s_ref
    quietly `setup'
    capture quietly `link' `rargs'
    if _rc {
        test_fail `"`testname'"' "`link' returned error `=_rc'"
        exit
    }
    local n = e(N)
    local wtype `e(wtype)'
    matrix _bin_ref_b = e(b)
    matrix _bin_ref_V = e(V)
    quietly generate byte `s_ref' = e(sample)
    quietly `setup'
    capture quietly `cmd' `args'
    if _rc {
        test_fail `"`testname'"' "`cmd' returned error `=_rc'"
        exit
    }
    if e(N) != `n' global ASE_DIFFS $ASE_DIFFS e(N): `=e(N)' against `n'
    if "`e(wtype)'" != "`wtype'" global ASE_DIFFS $ASE_DIFFS e(wtype)
    quietly count if `s_ref' != e(sample)
    if r(N) global ASE_DIFFS $ASE_DIFFS e(sample)
    * the text as typed after the command's own name, but for blanks and
    * the abbreviation pw
    local typed = subinstr(`"`cmd'`args'"', " ", "", .)
    if "`e(ctools_cmd)'" == "" local typed = subinstr(`"`link'`args'"', " ", "", .)
    local typed = subinstr(`"`typed'"', "[pw=", "[pweight=", 1)
    local posted = subinstr(`"`e(cmdline)'"', " ", "", .)
    if subinstr(`"`posted'"', "[pw=", "[pweight=", 1) != `"`typed'"' {
        global ASE_DIFFS $ASE_DIFFS e(cmdline)
    }
    if "`wtype'" != "" & strpos(`"`typed'"', "[pweight" + subinstr(`"`e(wexp)'"', " ", "", .) + "]") == 0 {
        global ASE_DIFFS $ASE_DIFFS e(wexp)
    }
    matrix _bin_cand_b = e(b)
    matrix _bin_cand_V = e(V)
    _ase_names _bin_ref_b _bin_cand_b b
    _ase_matrix _bin_ref_b _bin_cand_b $DEFAULT_SIGFIGS b
    _ase_matrix _bin_ref_V _bin_cand_V $DEFAULT_SIGFIGS V cancel
    _ase_report `"`testname'"'
end

capture program drop _bin_same
program define _bin_same
    gettoken link 0 : 0
    syntax anything(equalok) [if] [in] [fw pw iw aw], TESTname(string) ///
        [opts(string) copts(string) NOSAMPLE FALLBACK]
    local cmd = cond("`link'" == "logit", "clogistic", "cprobit")
    if "`weight'" != "" local wgt [`weight'`exp']
    local ints N ic k k_eq k_dv converged rc k_eq_model df_m rank N_clust N_cdf N_cds ///
        noconstant consonly k_autoCns
    local reals ll ll_0 chi2 p r2_p
    local macs cmd depvar title chi2type vce vcetype clustvar wtype wexp offset user ///
        ml_method technique which opt deriv_useminbound predict estat_cmd marginsok ///
        marginsnotok properties crittype singularHmethod marginsderiv
    global ASE_DIFFS
    tempvar s_ref s_cand
    capture quietly `link' `anything' `if' `in' `wgt', `opts'
    if _rc {
        test_fail `"`testname'"' "`link' returned error `=_rc'"
        exit
    }
    local ref_sc : e(scalars)
    local ref_mc : e(macros)
    local ref_mt : e(matrices)
    foreach s of local ints {
        local ref_`s' = e(`s')
    }
    foreach s of local reals {
        local ref_`s' = e(`s')
    }
    foreach m of local macs {
        local ref_m_`m' `"`e(`m')'"'
    }
    foreach m in b V V_modelbased mns rules Cns ilog gradient {
        local ref_has_`m' = ("`e(`m')'" == "matrix")
        if `ref_has_`m'' matrix _bin_ref_`m' = e(`m')
    }
    quietly generate byte `s_ref' = e(sample)
    capture quietly `cmd' `anything' `if' `in' `wgt', `opts' `copts'
    if _rc {
        test_fail `"`testname'"' "`cmd' returned error `=_rc'"
        exit
    }
    if "`fallback'" != "" {
        if "`e(ctools_cmd)'" != "" global ASE_DIFFS $ASE_DIFFS not_left_to_`link'
    }
    else if "`e(ctools_cmd)'" != "`cmd'" global ASE_DIFFS $ASE_DIFFS e(ctools_cmd)=`e(ctools_cmd)'
    local cand_sc : e(scalars)
    local cand_mc : e(macros)
    local cand_mt : e(matrices)
    local extra ctools_cmd
    if "`fallback'" == "" local cand_mc : list cand_mc - extra
    foreach kind in sc mc mt {
        local a : list ref_`kind' - cand_`kind'
        local b : list cand_`kind' - ref_`kind'
        if "`a'`b'" != "" global ASE_DIFFS $ASE_DIFFS e()-names(`a'|`b')
    }
    foreach s of local ints {
        local c = e(`s')
        if `"`ref_`s''"' != `"`c'"' global ASE_DIFFS $ASE_DIFFS e(`s'):`ref_`s''!=`c'
    }
    foreach s of local reals {
        local c = e(`s')
        if missing(`ref_`s'') != missing(`c') global ASE_DIFFS $ASE_DIFFS e(`s'):missing
        else if !missing(`c') {
            * r2_p and the LR chi2 are differences of log likelihoods:
            * roundoff of zero at the scale of ll_0 agrees
            if "`s'" == "r2_p" sigfigs_cancellation `ref_`s'' `c' 1
            else if "`s'" == "chi2" & "`ref_m_chi2type'" == "LR" {
                sigfigs_cancellation `ref_`s'' `c' `=2 * abs(`ref_ll_0')'
            }
            else sigfigs `ref_`s'' `c'
            if r(sigfigs) < $DEFAULT_SIGFIGS global ASE_DIFFS $ASE_DIFFS e(`s'):sigfigs=`: display %4.1f r(sigfigs)'
        }
    }
    foreach m of local macs {
        if `"`ref_m_`m''"' != `"`e(`m')'"' global ASE_DIFFS $ASE_DIFFS e(`m'):`ref_m_`m''|`e(`m')'
    }
    foreach m in b V V_modelbased mns rules Cns ilog gradient {
        local has = ("`e(`m')'" == "matrix")
        if `has' != `ref_has_`m'' {
            global ASE_DIFFS $ASE_DIFFS e(`m'):presence
            continue
        }
        if !`has' continue
        matrix _bin_cand_`m' = e(`m')
        _ase_names _bin_ref_`m' _bin_cand_`m' `m'
        if inlist("`m'", "rules", "Cns") {
            if rowsof(_bin_ref_`m') != rowsof(_bin_cand_`m') | colsof(_bin_ref_`m') != colsof(_bin_cand_`m') {
                global ASE_DIFFS $ASE_DIFFS e(`m'):dims
            }
            else if mreldif(_bin_ref_`m', _bin_cand_`m') != 0 global ASE_DIFFS $ASE_DIFFS e(`m'):values
        }
        else if "`m'" == "gradient" {
            mata: st_local("bad", strofreal(_bin_grad_differs()))
            if `bad' global ASE_DIFFS $ASE_DIFFS e(gradient)
        }
        else if inlist("`m'", "V", "V_modelbased") {
            _ase_matrix _bin_ref_`m' _bin_cand_`m' $DEFAULT_SIGFIGS `m' cancel
        }
        else _ase_matrix _bin_ref_`m' _bin_cand_`m' $DEFAULT_SIGFIGS `m'
    }
    if "`nosample'" == "" {
        quietly generate byte `s_cand' = e(sample)
        quietly count if `s_ref' != `s_cand'
        if r(N) global ASE_DIFFS $ASE_DIFFS e(sample):`r(N)'
    }
    _ase_report `"`testname'"'
end

capture program drop _bin_error
program define _bin_error
    args link spec
    local cmd = cond("`link'" == "logit", "clogistic", "cprobit")
    capture quietly `link' `spec'
    local rrc = _rc
    capture quietly `cmd' `spec'
    local crc = _rc
    if `rrc' & `crc' == `rrc' test_pass `"error: `cmd' `spec' (r(`rrc'))"'
    else test_fail `"error: `cmd' `spec'"' "`link' r(`rrc'), `cmd' r(`crc')"
end

capture program drop _bin_native
program define _bin_native, rclass
    return scalar native = inlist("`e(ctools_cmd)'", "clogistic", "cprobit")
end

capture mata: mata drop _bin_grad_differs()
capture mata: mata drop _bin_sorted_differ()
mata:
/* Whether two variables' nonmissing values differ as sorted vectors (to
 * 1e-7 relative) */
real scalar _bin_sorted_differ(string scalar a, string scalar b)
{
    real colvector x, y
    x = st_data(., a)
    y = st_data(., b)
    x = sort(select(x, x :< .), 1)
    y = sort(select(y, y :< .), 1)
    if (rows(x) != rows(y)) return(1)
    return(any(abs(x - y) :> 1e-7 :* (abs(x) :+ 1e-300)))
}

/* Whether the gradients of the two fits (matrices _bin_ref_gradient and
 * _bin_cand_gradient) differ by 1e-7 standard errors or more (from the
 * reference's e(V), _bin_ref_V; a zero variance takes the exact
 * comparison) */
real scalar _bin_grad_differs()
{
    real rowvector a, b, se
    a = st_matrix("_bin_ref_gradient")
    b = st_matrix("_bin_cand_gradient")
    se = sqrt(diagonal(st_matrix("_bin_ref_V")))'
    if (cols(a) != cols(b) | cols(se) != cols(a)) return(1)
    return(any(abs(a - b) :* se :>= 1e-7 :| (se :== 0 :& a :!= b)))
}
end

* _bin_post <logit|probit> "<model>" "<command>" "<r() scalars>" "<r() matrices>" "<testname>"
*     runs <command> after Stata's command and after the ctools one on the
*     same model and requires the same return code and the named r()
*     results to $DEFAULT_SIGFIGS significant figures (matrices also with
*     the same names). <command> may name e() results too: prefix an
*     entry with e: (e:b) to compare e() instead of r().
capture program drop _bin_post
program define _bin_post
    args link model command scalars matrices testname
    local cmd = cond("`link'" == "logit", "clogistic", "cprobit")
    global ASE_DIFFS
    foreach pass in ref cand {
        local est = cond("`pass'" == "ref", "`link'", "`cmd'")
        capture quietly `est' `model'
        if _rc {
            test_fail `"`testname'"' "`est' returned error `=_rc'"
            exit
        }
        capture quietly `command'
        local rc_`pass' = _rc
        if _rc continue
        foreach s of local scalars {
            gettoken kind name : s, parse(":")
            if "`name'" == "" {
                local name `kind'
                local kind r
            }
            else local name = substr("`name'", 2, .)
            local v_`pass'_`name' = `kind'(`name')
        }
        foreach m of local matrices {
            gettoken kind name : m, parse(":")
            if "`name'" == "" {
                local name `kind'
                local kind r
            }
            else local name = substr("`name'", 2, .)
            capture matrix _bin_`pass'_m_`name' = `kind'(`name')
            if _rc global ASE_DIFFS $ASE_DIFFS `kind'(`name'):missing_in_`pass'
        }
    }
    if `rc_ref' != `rc_cand' {
        test_fail `"`testname'"' "return codes `rc_ref' and `rc_cand'"
        exit
    }
    if `rc_ref' {
        test_pass `"`testname' (both r(`rc_ref'))"'
        exit
    }
    foreach s of local scalars {
        gettoken kind name : s, parse(":")
        if "`name'" == "" local name `kind'
        else local name = substr("`name'", 2, .)
        local a `v_ref_`name''
        local b `v_cand_`name''
        if missing(`a') != missing(`b') global ASE_DIFFS $ASE_DIFFS `name':missing
        else if !missing(`a') {
            sigfigs `a' `b'
            if r(sigfigs) < $DEFAULT_SIGFIGS global ASE_DIFFS $ASE_DIFFS `name':sigfigs=`: display %4.1f r(sigfigs)'
        }
    }
    foreach m of local matrices {
        gettoken kind name : m, parse(":")
        if "`name'" == "" local name `kind'
        else local name = substr("`name'", 2, .)
        capture confirm matrix _bin_ref_m_`name'
        if _rc continue
        capture confirm matrix _bin_cand_m_`name'
        if _rc continue
        _ase_names _bin_ref_m_`name' _bin_cand_m_`name' `name'
        _ase_matrix _bin_ref_m_`name' _bin_cand_m_`name' $DEFAULT_SIGFIGS `name' cancel
    }
    _ase_report `"`testname'"'
end

* _bin_predict <logit|probit> "<model>" "<predict options>" "<testname>" [if]
*     predict after both fits into new variables and compare them
capture program drop _bin_predict
program define _bin_predict
    args link model popts testname cond
    local cmd = cond("`link'" == "logit", "clogistic", "cprobit")
    capture drop _bin_p_ref _bin_p_cand
    capture quietly `link' `model'
    if _rc {
        test_fail `"`testname'"' "`link' returned error `=_rc'"
        exit
    }
    capture quietly predict double _bin_p_ref `cond', `popts'
    local rrc = _rc
    capture quietly `cmd' `model'
    if _rc {
        test_fail `"`testname'"' "`cmd' returned error `=_rc'"
        exit
    }
    capture quietly predict double _bin_p_cand `cond', `popts'
    local crc = _rc
    if `rrc' != `crc' {
        test_fail `"`testname'"' "predict r(`rrc') against r(`crc')"
        exit
    }
    if `rrc' {
        test_pass `"`testname' (both r(`rrc'))"'
        exit
    }
    assert_var_equal _bin_p_ref _bin_p_cand $DEFAULT_SIGFIGS `"`testname'"'
    drop _bin_p_ref _bin_p_cand
end

capture program drop _bin_factor_samples
program define _bin_factor_samples
    args link
    sysuse auto, clear
    generate byte hr = round(headroom)
    generate double off = 0.1 * turn
    generate int cl = trunk
    generate byte rep = cond(missing(rep78), 3, rep78)
    * the lowest level (the base) and a middle one only where another
    * variable of the model is missing
    foreach v in weight off cl hr {
        preserve
        quietly replace `v' = . if inlist(rep, 1, 4)
        _bin_same `link' foreign weight i.rep i.hr, opts(offset(off) vce(cluster cl)) ///
            testname("levels lost to missing `v'")
        _bin_same `link' foreign weight ib4.rep, opts(offset(off) vce(cluster cl)) ///
            testname("base level lost to missing `v'")
        restore
    }
    preserve
    quietly replace foreign = . if rep == 5
    _bin_same `link' foreign mpg i.rep, testname("level lost to missing outcome")
    _bin_same `link' foreign mpg ib(last).rep, testname("last level lost to missing outcome")
    _bin_same `link' foreign mpg ibn.rep, opts(noconstant) testname("ibn. level lost to missing outcome")
    restore
    * missing values that take no level away
    preserve
    quietly replace weight = . in 1/3
    quietly replace rep = .a in 70/72
    _bin_same `link' foreign weight i.rep, testname("missing values, every level left")
    _bin_same `link' foreign weight i.rep [fw=hr], opts(vce(robust)) testname("missing values, fweights")
    _bin_same `link' foreign weight i.rep if price > 4000 in 3/71, testname("missing values, if and in")
    restore
    * values a factor variable may not have, on rows that drop out
    foreach bad in -1 2.5 70000 {
        preserve
        quietly recast double rep
        quietly replace weight = . in 5
        quietly replace rep = `bad' in 5
        _bin_same `link' foreign weight i.rep, testname("factor value `bad' on a dropped row")
        restore
    }
    preserve
    quietly recast double rep
    quietly replace rep = -1 in 5
    _bin_error `link' "foreign weight i.rep"
    restore
    _bin_same `link' foreign mpg ib9.rep, testname("base level that is not in the data")
    _bin_same `link' foreign mpg i.rep if rep == 3, testname("a single level")
end

capture program drop _bin_large_designs
program define _bin_large_designs
    args link
    local cdf = cond("`link'" == "logit", "invlogit", "normal")
    clear
    quietly set obs 140000
    generate double x1 = rnormal()
    generate double x2 = rnormal() + 0.3 * x1
    generate double x3 = 1000 + rt(5)
    generate int g = runiformint(1, 60)
    generate byte h = runiformint(1, 5)
    generate long cl = runiformint(1, 20000)
    generate double w = 0.5 + runiform()
    generate double off = 0.2 * rnormal()
    generate byte y = runiform() < `cdf'(-1.5 + 2.5 * x1 - x2 + 0.3 * (x3 - 1000) + 0.02 * g)
    generate byte yr = runiform() < `cdf'(cond("`link'" == "logit", -8.5, -3.6) + x1)
    _bin_same `link' y x1 x2 x3, testname("140K, large effects")
    _bin_same `link' y x1 x2 x3 [pw=w], opts(offset(off)) testname("140K, large effects, pweights, offset")
    _bin_same `link' y x1 x2 x3, opts(noconstant vce(cluster cl)) testname("140K, large effects, noconstant, clusters")
    _bin_same `link' y x1 x2 i.g i.h, testname("140K, 64 levels")
    _bin_same `link' y x1 x2 i.g i.h, opts(vce(cluster cl)) testname("140K, 64 levels, clusters")
    _bin_same `link' yr x1 x2 i.g, opts(vce(robust)) testname("140K, rare outcome, levels predicted perfectly")
end
