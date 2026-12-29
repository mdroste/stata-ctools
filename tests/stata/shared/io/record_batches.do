* Check order and values across worker batches, pages and partial final groups.
do "tests/stata/lib/validate_setup.do"

clear
set obs 40003
gen long id = _n
gen double amount = cond(mod(id, 17), id * 2, .)
gen str20 region = "region " + string(mod(id, 7))
gen str40 item = "entry " + string(id, "%08.0f") + " & " + region
tempfile base expected out
quietly save `base'
quietly keep if mod(id, 5)
local n = _N
quietly save `expected'

foreach pair in "spss sav" "sas sas7bdat" "sasxport8 v8xpt" "dbase dbf" {
    gettoken kind ext : pair
    local ext = strtrim("`ext'")
    capture noisily {
        quietly use `base', clear
        cexport `kind' if mod(id, 5) using "`out'.`ext'", replace
        assert r(N) == `n'
        foreach reader in import cimport {
            `reader' `kind' using "`out'.`ext'", clear
            rename *, lower
            assert _N == `n'
            cf _all using `expected'
        }
    }
    if _rc test_fail "`kind' filtered records in file order" "r(`=_rc')"
    else test_pass "`kind' filtered records in file order"
    capture erase "`out'.`ext'"
}

* All-present and nullable numbers, repeated strings and unique strings.
foreach codec in snappy uncompressed {
    capture noisily {
        quietly use `base', clear
        cexport parquet using "`out'.parquet", replace compression(`codec') rowgroupsize(8193)
        cimport parquet using "`out'.parquet", clear rowrange(4095:37001)
        assert _N == 37001 - 4095 + 1
        assert id == _n + 4094
        assert amount == cond(mod(id, 17), id * 2, .)
        assert region == "region " + string(mod(id, 7))
        assert item == "entry " + string(id, "%08.0f") + " & " + region
    }
    if _rc test_fail "Parquet `codec' partial row groups" "r(`=_rc')"
    else test_pass "Parquet `codec' partial row groups"
    capture erase "`out'.parquet"
}

* Cross a validation block before encountering strings needing OOXML escapes.
quietly use `base', clear
quietly keep in 1/20003
quietly replace item = "café <" + item + ">" if mod(id, 3) == 0
quietly replace item = "_x0041_" in 8194
quietly replace item = char(1) + "special" in 20002
quietly save `expected', replace
foreach writer in export cexport {
    local reader = cond("`writer'" == "export", "cimport", "import")
    capture noisily {
        quietly use `expected', clear
        `writer' excel using "`out'.xlsx", firstrow(variables) replace
        `reader' excel using "`out'.xlsx", firstrow clear
        assert _N == 20003
        cf _all using `expected'
    }
    if _rc test_fail "`writer' excel escaped strings across blocks" "r(`=_rc')"
    else test_pass "`writer' excel escaped strings across blocks"
    capture erase "`out'.xlsx"
}

print_summary "record batches"
global CTOOLS_TEST_COMPLETE "checks"
