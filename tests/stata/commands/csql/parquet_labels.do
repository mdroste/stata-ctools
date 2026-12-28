do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csql_helpers.do"
csql_ready csql_parquet_labels
tempfile base
local dir "`base'_labels"
mkdir "`dir'"

* label bytes are data, including newline, quotes, dollars and backticks.
clear
set obs 3
gen byte x = _n
mata: st_vlmodify("audit_labels", (1\2\3), ("line1"+char(10)+"line2"\"dollar"+char(36)+"audit_global"\"tick"+char(96)+"literal"+char(39)))
label values x audit_labels
global audit_global "EXPANDED"

capture noisily {
    cexport parquet using "`dir'/labels.parquet", replace
    cexport parquet using "`dir'/stripped.parquet", replace nometadata
    clear
    csql using "`dir'/stripped.parquet", query("SELECT * FROM data") clear
    assert "`: value label x'" == ""
    mata: assert(!st_vlexists("audit_labels"))
    clear
    csql using "`dir'/labels.parquet", query("SELECT * FROM data") clear
    assert _N == 3 & x == _n
    assert "`: value label x'" == "audit_labels"
    mata: assert(st_vlexists("audit_labels"))
    mata: assert(st_vlmap("audit_labels", 1) == "line1"+char(10)+"line2")
    mata: assert(st_vlmap("audit_labels", 2) == "dollar"+char(36)+"audit_global")
    mata: assert(st_vlmap("audit_labels", 3) == "tick"+char(96)+"literal"+char(39))
}
if _rc test_fail "parquet value labels keep newlines, dollars, backticks and quotes" "r(`=_rc')"
else test_pass "parquet value labels keep newlines, dollars, backticks and quotes"

macro drop audit_global
quietly csql, close
print_summary "Parquet metadata from the file"
global CTOOLS_TEST_COMPLETE "checks"
