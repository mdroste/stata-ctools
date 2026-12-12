/* cexport sasxport5/sasxport8 write value labels and the file path with
   quotes escaped in the SAS sidecar program. */
do "tests/stata/lib/validate_setup.do"
clear
set obs 3
gen str8 s = "$12"
gen byte code = 1
label define ASTRA 1 "O'Brien; sample"
label values code ASTRA
tempfile out
foreach kind in sasxport5 sasxport8 {
    local opts "vallabfile"
    if "`kind'"=="sasxport5" local opts "vallabfile(sascode)"
    cexport `kind' code using "`out'O'Brien.xpt", `opts' replace
    tempname fh
    file open `fh' using "`out'O'Brien.sas", read text
    local found_label 0
    local found_path 0
    file read `fh' line
    while !r(eof) {
        if strpos(`"`line'"', "O''Brien; sample") local found_label 1
        if strpos(`"`line'"', "O''Brien.xpt") local found_path 1
        file read `fh' line
    }
    file close `fh'
    if `found_label' & `found_path' test_pass "ASTRA-11 SAS sidecar escaped `kind'"
    else test_fail "ASTRA-11 SAS sidecar escaped `kind'" "label found `found_label', path found `found_path'"
    erase "`out'O'Brien.xpt"
    erase "`out'O'Brien.sas"
}
print_summary "cexport SAS sidecar escaping"
global CTOOLS_TEST_COMPLETE "checks"
