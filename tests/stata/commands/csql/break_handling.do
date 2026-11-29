do "tests/stata/lib/validate_setup.do"

* Break during a query. Stata in batch cannot press Break, so the global
* CTOOLS_csql_test_break makes a call act as if Break were pressed that many
* milliseconds after it starts, through the path Break takes (DuckDB
* interrupted, the statement's scans stopped, the session kept). Skipped, as
* the csql case is, where no DuckDB library is found.
local __lib : environment CSQL_DUCKDB
if `"`__lib'"' != "" global CSQL_DUCKDB `"`__lib'"'
capture quietly csql, version
if _rc {
    test_skip "csql_break" "no DuckDB library: type csql, install, or set CSQL_DUCKDB to its file"
    print_summary "csql_break"
    global CTOOLS_TEST_COMPLETE "checks"
    exit
}
quietly csql, close
global CTOOLS_csql_test_break

tempfile __base
local dir `"`__base'_csqlb"'
capture mkdir `"`dir'"'

* _cb_break <name> <command>: the command stops with r(1) within 30 seconds
* when the deadline (300 ms) passes; the data in memory are unchanged
capture program drop _cb_break
program define _cb_break
    gettoken name 0 : 0
    quietly datasignature
    local sig `r(datasignature)'
    local k = c(k)
    timer clear 91
    timer on 91
    global CTOOLS_csql_test_break 300
    capture noisily `macval(0)'
    local rc = _rc
    global CTOOLS_csql_test_break
    timer off 91
    quietly timer list 91
    local secs = r(t91)
    quietly datasignature
    if `rc' == 1 & `secs' < 30 & "`r(datasignature)'" == "`sig'" & c(k) == `k' test_pass "`name'"
    else test_fail "`name'" "rc `rc', `secs' seconds, data changed: `="`r(datasignature)'" != "`sig'"'"
end

* _cb_alive <name>: the session answers after a Break
capture program drop _cb_alive
program define _cb_alive
    args name
    capture quietly csql, query("SELECT 41 + 1 AS x") local(x)
    if _rc == 0 & "`x'" == "42" test_pass "`name'"
    else test_fail "`name'" "rc `=_rc' x `x'"
end

clear
set seed 77
quietly set obs 200000
generate long id = _n
generate double v = runiform()
generate strL note = "note " + string(_n) + " " + 20 * "x"
quietly csql, query("CREATE TABLE kept AS SELECT 7 AS k")

* a statement of DuckDB's own
_cb_break "Break during a long statement" csql, query("SELECT count(*) AS n FROM range(200000000000) t WHERE t.range % 7 = 3")
_cb_alive "session answers after Break"
capture quietly csql, query("SELECT k FROM kept") local(k)
if _rc == 0 & "`k'" == "7" test_pass "session tables survive Break"
else test_fail "session tables survive Break" "rc `=_rc' k `k'"

* reading the data in memory, strL values served by the Stata thread
_cb_break "Break while reading strL from memory" csql, query("SELECT count(*) AS n FROM stata a, range(100000) r WHERE length(a.note) > r.range % 50")
_cb_alive "session answers after Break in a scan"
capture quietly csql, query("SELECT max(length(note)) AS m, count(*) AS n FROM stata") local(m n)
if _rc == 0 & "`m'" == "32" & "`n'" == "200000" test_pass "strL reads after Break"
else test_fail "strL reads after Break" "rc `=_rc' m `m' n `n'"

* storing into the data in memory: nothing is created or changed
_cb_break "Break before generate stores" csql, query("SELECT s._n, sum(r.range) AS y FROM stata_n s, range(200000) r GROUP BY s._n") generate
capture confirm variable y
if _rc test_pass "no variable from a Break"
else test_fail "no variable from a Break" "y exists"
_cb_break "Break before replace stores" csql, query("SELECT s._n, sum(r.range) AS v FROM stata_n s, range(200000) r GROUP BY s._n") replace

* a file: an existing file is left as it was
quietly csql, query("SELECT 1 AS one") saving(`"`dir'/out.parquet"', replace)
checksum `"`dir'/out.parquet"'
local before = r(checksum)
_cb_break "Break while saving" csql, query("SELECT range AS x FROM range(200000000000)") saving(`"`dir'/out.parquet"', replace)
capture checksum `"`dir'/out.parquet"'
if _rc == 0 & r(checksum) == `before' test_pass "Break leaves an existing file alone"
else test_fail "Break leaves an existing file alone" "rc `=_rc'"
_cb_break "Break while loading rows" csql, query("SELECT a.range AS x FROM range(200000000000) a") clear

* a statement that ends before the deadline is not stopped
global CTOOLS_csql_test_break 60000
capture quietly csql, query("SELECT count(*) AS n FROM range(1000)") local(n)
global CTOOLS_csql_test_break
if _rc == 0 & "`n'" == "1000" test_pass "no Break before the deadline"
else test_fail "no Break before the deadline" "rc `=_rc' n `n'"
* the deadline lasts one call
global CTOOLS_csql_test_break 1
capture quietly csql, query("SELECT count(*) AS n FROM range(200000000000)")
global CTOOLS_csql_test_break
capture quietly csql, query("SELECT count(*) AS n FROM range(100)") local(n)
if _rc == 0 & "`n'" == "100" test_pass "the deadline lasts one call"
else test_fail "the deadline lasts one call" "rc `=_rc' n `n'"

* the session closes and opens again
capture quietly csql, close
local rc1 = _rc
capture quietly csql, query("SELECT 5 AS f") local(f)
if `rc1' == 0 & _rc == 0 & "`f'" == "5" test_pass "close and reopen after Break"
else test_fail "close and reopen after Break" "rc `rc1' `=_rc'"
quietly csql, close

print_summary "csql_break"
global CTOOLS_TEST_COMPLETE "checks"
