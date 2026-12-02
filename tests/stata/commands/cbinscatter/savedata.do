/* Regression contracts for the silently wrong (S1) functionality gaps fixed on
   4 Nov 2026. Each
   check compares with the command ctools replaces where it can. No fixtures:
   auto.dta and generated data only. */
do tests/stata/lib/validate_setup.do
set seed 20261104
* -------------------------------------------------------------------------
* BIN-05: savedata() does not overwrite a file without replace
* -------------------------------------------------------------------------
capture noisily {
    sysuse auto, clear
    * a name without an extension, to which save adds .dta
    tempfile anchor
    mata: st_local("bins", pathrmsuffix(st_local("anchor")) + "_bins")
    capture erase `"`bins'.dta"'
    quietly cbinscatter mpg price, nograph savedata(`"`bins'"')
    confirm file `"`bins'.dta"'
    capture cbinscatter mpg price, nograph nquantiles(5) savedata(`"`bins'"')
    assert _rc == 602
    preserve
    use `"`bins'"', clear
    assert _N == 20
    restore
    quietly cbinscatter mpg price, nograph nquantiles(5) savedata(`"`bins'"') replace
    preserve
    use `"`bins'"', clear
    assert _N == 5
    restore
    * a file name with its extension is checked as given
    capture cbinscatter mpg price, nograph savedata(`"`bins'.dta"')
    assert _rc == 602
    erase `"`bins'.dta"'
    erase `"`bins'.csv"'
    erase `"`bins'.do"'
}
if _rc test_fail "BIN-05 cbinscatter savedata() honors replace" "r(`=_rc')"
else test_pass "BIN-05 cbinscatter savedata() honors replace"
print_summary "savedata"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
