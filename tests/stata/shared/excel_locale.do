/* Regression contracts for the silently wrong (S1) functionality gaps fixed on
   4 Nov 2026. Each
   check compares with the command ctools replaces where it can. No fixtures:
   auto.dta and generated data only. */
do tests/stata/lib/validate_setup.do
set seed 20261104
* -------------------------------------------------------------------------
* IO-08, IO-09, IO-17: locale() and detail. ctools reads and writes Unicode
* directly, so text needs no locale; detail's r(N) and r(k) are always set.
* -------------------------------------------------------------------------
capture noisily {
    sysuse auto, clear
    keep make price mpg
    replace make = "Citroën ÉÈ ü" in 1
    tempfile xl
    foreach ext in xlsx xls {
        cexport excel using `"`xl'.`ext'"', firstrow(variables) replace locale("ja_JP")
        cimport excel using `"`xl'.`ext'"', firstrow clear locale("ja_JP") detail
        assert r(N) == 74 & r(k) == 3
        assert make[1] == "Citroën ÉÈ ü"
        import excel using `"`xl'.`ext'"', firstrow clear
        assert make[1] == "Citroën ÉÈ ü"
        sysuse auto, clear
        keep make price mpg
        replace make = "Citroën ÉÈ ü" in 1
    }
    * Stata refuses detail with describe, as cimport does
    capture import excel using `"`xl'.xlsx"', describe detail
    local rc_ref = _rc
    capture cimport excel using `"`xl'.xlsx"', describe detail
    assert _rc == `rc_ref' & _rc == 198
}
if _rc test_fail "IO-08/09/17 excel locale() and detail" "r(`=_rc')"
else test_pass "IO-08/09/17 excel locale() and detail"
print_summary "excel_locale"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
