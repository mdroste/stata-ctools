/*******************************************************************************
 * fvinfo_helpers.do - the factor-variable information an estimation posts
 *
 * cqreg and cppmlhdfe post buildfvinfo's information (the estimability matrix
 * H that margins checks, and the empty cells) from a few rows the plugin picks,
 * keeping it only when it must be the whole sample's (_ctools_fvpost).
 * _ctools_fvinfo_case posts the active e(b) and e(V) again with buildfvinfo on
 * the whole e(sample) and checks that H (exactly) and every element's note and
 * the empty-cell count are the same.
 ******************************************************************************/

capture program drop _ctools_fvinfo_case
program define _ctools_fvinfo_case
    args testname
    capture noisily {
        tempname b V H1 H2
        tempvar es
        matrix `H1' = get(H)
        local k = colsof(e(b))
        local notes1
        forvalues j = 1/`k' {
            quietly _ms_element_info, element(`j') matrix(e(b))
            local notes1 `"`notes1' [`r(note)']"'
        }
        quietly _ms_empty_info e(b)
        local empty1 = r(k_empty)
        matrix `b' = e(b)
        matrix `V' = e(V)
        quietly generate byte `es' = e(sample)
        ereturn post `b' `V', esample(`es') buildfvinfo
        matrix `H2' = get(H)
        local notes2
        forvalues j = 1/`k' {
            quietly _ms_element_info, element(`j') matrix(e(b))
            local notes2 `"`notes2' [`r(note)']"'
        }
        quietly _ms_empty_info e(b)
        assert r(k_empty) == `empty1'
        assert `"`notes1'"' == `"`notes2'"'
        assert rowsof(`H1') == rowsof(`H2') & colsof(`H1') == colsof(`H2')
        mata: st_local("same", strofreal(all(st_matrix("`H1'") :== st_matrix("`H2'"))))
        assert `same' == 1
    }
    if _rc test_fail `"`testname'"' "r(`=_rc')"
    else test_pass `"`testname'"'
end

* The data: 20,000 rows, more than the plugin's 2,000 spaced rows, with a rare
* last level of g, an empty and a rare cell of a#bb, value labels, an fvset
* base, a regressor twice another (an integer combination) and one that is
* 0.3 x1 + 0.7 x2 (not one, so the whole sample's information is posted)
capture program drop _ctools_fvinfo_data
program define _ctools_fvinfo_data
    clear
    set seed 12345
    quietly set obs 20000
    forvalues j = 1/3 {
        quietly generate double x`j' = rnormal()
    }
    quietly generate long g = runiformint(1, 12)
    quietly replace g = 13 in 19998/20000
    quietly generate long h = runiformint(1, 4)
    quietly generate long fe = runiformint(1, 30)
    quietly generate long cl = runiformint(1, 40)
    quietly generate long a = runiformint(1, 3)
    quietly generate long bb = runiformint(1, 3)
    quietly replace bb = 1 if a == 3 & bb == 2
    quietly replace bb = 2 if a == 3 in 19995/20000
    quietly generate long nest = ceil(g / 4)
    quietly generate long gb = g
    quietly generate double x1c = 2 * x1
    quietly generate double x3c = 0.3 * x1 + 0.7 * x2
    quietly generate double w = 0.5 + runiform()
    quietly generate double y = x1 - x2 + g / 3 + rnormal()
    quietly generate double yc = rpoisson(exp(0.3 * x1 - 0.2 * x2 + g / 20))
    label define _fvinfo_glab 1 "one" 2 "two" 3 "three"
    label values g _fvinfo_glab
    fvset base 3 gb
end
