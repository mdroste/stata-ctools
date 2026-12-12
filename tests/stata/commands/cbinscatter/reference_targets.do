* cbinscatter output targets and binsreg controls
do tests/stata/lib/validate_setup.do

capture noisily {
    sysuse auto, clear
    foreach spec in "mpg price" "mpg weight price" {
        tempfile anchor
        mata: st_local("base", pathrmsuffix(st_local("anchor")) + "_bins")
        save "`base'.dta"
        capture cbinscatter `spec', savedata("`base'") replace nograph
        assert _rc == 602
        cf _all using "`base'.dta"
        confirm new file "`base'.csv"
        confirm new file "`base'.do"
        foreach ext in "" ".csv" ".do" ".dta" ".plot" {
            local stem "`base'`ext'"
            if !inlist("`ext'", "", ".dta") {
                tempname fh
                file open `fh' using "`stem'", write text
                file write `fh' "sentinel" _n
                file close `fh'
                capture cbinscatter `spec', savedata("`stem'") replace nograph
                assert inlist(_rc, 198, 602)
            }
            quietly cbinscatter `spec', savedata("`stem'") nograph compat(binscatter)
            confirm file "`stem'.csv"
            confirm file "`stem'.do"
            capture cbinscatter `spec', savedata("`stem'") nograph compat(binscatter)
            assert _rc == 602
            quietly cbinscatter `spec', savedata("`stem'") nograph compat(binscatter) replace
            cf _all using "`base'.dta"
            if !inlist("`ext'", "", ".dta") {
                file open `fh' using "`stem'", read text
                file read `fh' line
                file close `fh'
                assert "`line'" == "sentinel"
                erase "`stem'"
            }
            erase "`stem'.csv"
            erase "`stem'.do"
        }
        erase "`base'.dta"
        quietly cbinscatter `spec', savedata("`base'") method("binsreg") nograph
        confirm file "`base'.dta"
        confirm new file "`base'.csv"
        confirm new file "`base'.do"
        capture cbinscatter `spec', method("binsreg") nograph compat(binscatter)
        assert _rc == 198
        erase "`base'.dta"
    }
}
if _rc test_fail "classic and literal stems protect unrelated targets for one and several outcomes" "r(`=_rc')"
else test_pass "classic and literal stems protect unrelated targets for one and several outcomes"

capture noisily {
    sysuse auto, clear
    tempfile anchor
    mata: st_local("base", pathrmsuffix(st_local("anchor")) + "_bins")
    tempname fh
    file open `fh' using "`base'.do", write text
    file close `fh'
    capture cbinscatter mpg price, nograph savedata("`base'")
    assert _rc == 602
    confirm new file "`base'.csv"
    confirm new file "`base'.dta"
    erase "`base'.do"
}
if _rc test_fail "preflight finds a conflicting do-file before producing a CSV or a dataset" "r(`=_rc')"
else test_pass "preflight finds a conflicting do-file before producing a CSV or a dataset"

capture noisily {
    clear
    set obs 200
    gen double x = _n
    gen double w = mod(x, 17)
    gen double y = w*w + 4*mod(x,3) + x
    gen byte g = cond(_n == 200, 9, mod(_n,4))
    foreach opts in "at(median)" "absorb(g)" "absorb(g) reghdfeopt(keepsingletons)" {
        tempfile expected got
        local spec y x w, nbins(4) nodraw `opts'
        preserve
        quietly binsreg `spec' savedata(`expected') replace
        local N = e(N)
        tempname N_by nbins_by
        matrix `N_by' = e(N_by)
        matrix `nbins_by' = e(nbins_by)
        restore
        quietly cbinscatter `spec' savedata(`got') replace compat(binsreg)
        assert e(N) == `N'
        assert mreldif(e(nbins_by), `nbins_by') == 0
        assert mreldif(e(N_by), `N_by') == 0
        preserve
        use `got', clear
        cf _all using `expected'
        restore
    }
}
if _rc test_fail "positional controls, fixed effects and singleton options reproduce installed binsreg dots" "r(`=_rc')"
else test_pass "positional controls, fixed effects and singleton options reproduce installed binsreg dots"

capture noisily {
    tempfile anchor
    mata: st_local("base", pathrmsuffix(st_local("anchor")) + "_bins")
    clear
    set obs 1
    foreach v in by_group bin_id x_mean y_mean n_obs {
        generate `v' = 42
    }
    save "`base'.dta"
    sysuse auto, clear
    capture cbinscatter mpg price, savedata("`base'") replace nograph
    assert _rc == 602
    confirm new file "`base'.csv"
    confirm new file "`base'.do"
    preserve
    use "`base'.dta", clear
    assert _N == 1 & x_mean == 42
    restore
    quietly cbinscatter mpg price, savedata("`base'.dta") replace nograph
    quietly cbinscatter mpg price, savedata("`base'") replace nograph
    erase "`base'.dta"
    erase "`base'.csv"
    erase "`base'.do"
}
if _rc test_fail "implicit replacement checks the bin data label as well as variable names" "r(`=_rc')"
else test_pass "implicit replacement checks the bin data label as well as variable names"

print_summary "cbinscatter output targets and binsreg controls"
global CTOOLS_TEST_COMPLETE "checks"
