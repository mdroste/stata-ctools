do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csql_helpers.do"
csql_ready csql_exact_values

capture noisily {
    clear
    set obs 100
    gen double x = _n
    capture csql, query("SELECT 1.00000000000000000001::DECIMAL(21,20) AS _n, 99 AS x") replace
    assert _rc == 459
    assert x == _n
    foreach scale of numlist 0 6 17 20/34 {
        csql, query("SELECT CAST(_n AS DECIMAL(38,`scale')) AS _n, x+1 AS y FROM stata_n") generate
        assert y == _n+1
        drop y
    }
    csql, query("SELECT 3::DECIMAL(38,23) AS _n, repeat('z',2200) AS text") generate
    assert text == cond(_n==3,"z"*2200,"")
    csql, query("SELECT 9007199254740993::DECIMAL(38,0) AS a, -0.00000000000000000001::DECIMAL(38,20) AS b") local(a b)
    assert "`a'" == "9007199254740993"
    assert "`b'" == "-0.00000000000000000001"
    csql, query("SELECT 3::DECIMAL(38,23) AS exact") clear
    assert exact == 3
}
_csql_ok "exact DECIMAL row keys, wide integer locals and scaled values" `=_rc'

capture noisily {
    local text "sentinel"
    capture csql, query("SELECT 'abc'||chr(0)||'def' AS x") local(text)
    assert _rc == 198
    assert "`text'" == "sentinel"
    csql, query("SELECT 'abc'||chr(0)||'def' AS x, 'ok' AS y") clear
    assert "`r(x)'" == "" & "`r(y)'" == "ok"
    assert "`: type x'" == "strL"
    mata: assert(st_sdata(1, "x") == "abc"+char(0)+"def")
    local long = c(macrolen) + 20
    capture csql, query("SELECT repeat('x', `long') AS x") local(text)
    assert _rc == 198 & "`text'" == "sentinel"
    csql, query("SELECT repeat('x', `long') AS x") clear
    assert strlen(x) == `long'
    csql, query("SELECT 'ordinary' AS x") local(text)
    assert "`text'" == "ordinary" & "`r(x)'" == "ordinary"
}
_csql_ok "embedded zeros remain in strL and are never truncated to a macro" `=_rc'

quietly csql, close
local prior : copy global CSQL_DUCKDB
capture noisily {
    local library : copy global CSQL_LIBRARY
    mata: st_local("folder",substr(st_local("library"),1,strlen(st_local("library"))-strlen(pathbasename(st_local("library")))))
    mata: st_local("name",pathbasename(st_local("library")))
    * Keep ado resolution independent of the temporary working directory.
    local oldpwd = c(pwd)
    csql, version library("`library'")
    local expected "`r(version)'"
    quietly cd "`folder'"
    csql, version library("./`name'")
    assert "`r(version)'" == "`expected'"
    local path = r(library)
    mata: assert(pathisabs(st_local("path")))
    global CSQL_DUCKDB "./`name'"
    csql, version
    assert "`r(version)'" == "`expected'"
    local path = r(library)
    mata: assert(pathisabs(st_local("path")))
    capture csql, version library("./missing_`name'")
    assert _rc == 601
}
local rc = _rc
quietly cd "`oldpwd'"
global CSQL_DUCKDB "`prior'"
_csql_ok "relative DuckDB filenames resolve before loading" `rc'
print_summary "csql exact values"
global CTOOLS_TEST_COMPLETE "checks"
