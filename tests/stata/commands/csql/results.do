do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csql_helpers.do"

* r(N), r(k) and r(changed) mean the same wherever the rows of a query go:
* listed, loaded, saved in any format, partitioned or put in a matrix.
csql_ready csql_results

tempfile __base
local __dir `"`__base'_csqlr"'
capture mkdir `"`__dir'"'
sysuse auto, clear
local query SELECT make, price, mpg FROM stata WHERE rep78 = 3

foreach to in "" `"saving("`__dir'/a.dta", replace)"' `"saving("`__dir'/a.csv", replace)"' ///
    `"saving("`__dir'/a.parquet", replace)"' `"saving("`__dir'/a.json", replace)"' ///
    `"saving("`__dir'/p.dta", partition(mpg) replace)"' `"saving("`__dir'/p", partition(mpg) replace)"' {
    capture csql, query("`query'") `to'
    local rc = _rc
    local n = r(N)
    local k = r(k)
    local ch = r(changed)
    local shown : subinstr local to `"`__dir'/"' "", all
    _csql_ok `"csql [results] r(N), r(k), r(changed): `=cond(`"`shown'"' == "", "listed", subinstr(`"`shown'"', char(34), "", .))'"' ///
        `=cond(`rc', `rc', !(`n' == 30 & `k' == 3 & `ch' == .))' "rc `rc' N `n' k `k' changed `ch'"
}
csql, query("SELECT price, mpg FROM stata WHERE rep78 = 3") matrix(M)
_csql_ok "csql [results] r(N), r(k): matrix()" `=!(r(N) == 30 & r(k) == 2 & r(changed) == . & rowsof(M) == 30)'
csql, query("CREATE TEMP TABLE t AS SELECT price FROM stata")
_csql_ok "csql [results] r(changed): a statement that changes a table" `=!(r(changed) == 74 & r(k) == 0)'

* a datetime format may end in s, as string formats do: it was dropped
clear
set obs 3
generate double t = clock("23dec2026 10:00:01.250", "DMYhms") + _n
generate double left = t
generate str4 text = "abc"
format t %tcHH:MM:SS.sss
format left %-tcHH:MM:SS
format text %-9s
foreach to in "" `"saving("`__dir'/t.dta", replace)"' `"saving("`__dir'/t.parquet", replace)"' {
    preserve
    if `"`to'"' == "" csql, query("SELECT * FROM stata") clear
    else csql, query("SELECT * FROM stata") `to'
    if strpos(`"`to'"', ".dta") csql using "`__dir'/t.dta", query("SELECT * FROM data") clear
    if strpos(`"`to'"', ".parquet") csql using "`__dir'/t.parquet", query("SELECT * FROM data") clear
    local got `: format t' `: format left' `: format text' `: type t'
    restore
    _csql_ok "csql [formats] ending in s: `=cond(`"`to'"' == "", "loaded", cond(strpos(`"`to'"', ".dta"), ".dta", ".parquet"))'" ///
        `=!("`got'" == "%tcHH:MM:SS.sss %-tcHH:MM:SS %-9s double")' "`got'"
}
* a string variable's own format is kept, Stata's default follows the width
clear
set obs 2
generate str3 a = "abc"
generate str3 b = "abc"
generate str3 c = "abc"
generate str20 d = "abc"
generate str20 e = "abc"
generate str3 f = "abc"
format a %-12s
format b %~12s
format c %20s
format e %-20s
format f %-12s
csql, query("SELECT a, b, c, d, e, repeat(f, 6) AS f FROM stata") clear
local got
foreach v in a b c d e f {
    local got `got' `: format `v''
}
_csql_ok "csql [formats] of strings" `=!("`got'" == "%-12s %~12s %20s %9s %-9s %-18s")' "`got'"

quietly csql, close

print_summary "csql results"
global CTOOLS_TEST_COMPLETE "checks"
