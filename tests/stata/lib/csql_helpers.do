* csql_helpers.do: what the csql cases share. Load after validate_setup.do.

* csql_ready <case>: use the DuckDB library named by the environment variable
* CSQL_DUCKDB, else the installed one, and close any session, so that each
* case starts one of its own. The library's path is left in CSQL_LIBRARY.
* Where there is no library, <case> is recorded as skipped, and
* print_summary then stops the case with r(9) (DuckDB is not part of the
* package; csql, install downloads it).
capture program drop csql_ready
program define csql_ready
    args case
    local lib : environment CSQL_DUCKDB
    if `"`lib'"' != "" global CSQL_DUCKDB `"`lib'"'
    capture quietly csql, version
    if _rc {
        test_skip "`case'" "no DuckDB library: type csql, install, or set CSQL_DUCKDB to its file"
        print_summary "`case'"
    }
    global CSQL_LIBRARY `"`r(library)'"'
    quietly csql, close
end

* _csql_ok name rc [detail]: pass when rc is 0
capture program drop _csql_ok
program define _csql_ok
    args name rc detail
    if `rc' == 0 test_pass `"`name'"'
    else test_fail `"`name'"' `"`detail'"'
end

* _csql_sig [sort]: everything the data in memory carry besides their values
* (dimensions, each variable's type, format, value label and variable label,
* and each value label's count and range; with sort, also the sort order),
* in CSQL_SIG.
capture program drop _csql_sig
program define _csql_sig
    args sort
    local sig "N=`=_N' k=`=c(k)'"
    if "`sort'" != "" local sig "`sig' sort=`: sortedby'"
    foreach v of varlist * {
        local sig `"`sig' | `v' `: type `v'' `: format `v'' [`: value label `v''] {`: variable label `v''}"'
    }
    foreach v of varlist * {
        local l : value label `v'
        if "`l'" != "" {
            capture label list `l'
            if _rc == 0 local sig `"`sig' L[`l':`r(k)':`r(min)':`r(max)']"'
        }
    }
    global CSQL_SIG `"`sig'"'
end
