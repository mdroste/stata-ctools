* One fresh session per build. Arguments: package directory, repetitions, threads.
* Supply rows for large results or store for generate and replace.
* The first run of each query warms the session and reports phase times.
* CSQL_TIME gives observations, case, repetition and elapsed milliseconds.
clear all
set more off
args package reps threads suite
if `"`package'"' == "" local package "build"
if "`reps'" == "" local reps 7
if "`threads'" == "" local threads 0
adopath ++ `"`package'"'
local lib : environment CSQL_DUCKDB
if `"`lib'"' != "" global CSQL_DUCKDB `"`lib'"'
which csql
csql, version
local plugin "ctools_windows.plugin"
if c(os) == "Unix" local plugin "ctools_linux.plugin"
if c(os) == "MacOSX" | strpos(lower(c(machine_type)), "mac") {
    local plugin "ctools_mac_x86.plugin"
    if regexm(lower(c(machine_type)), "apple|arm|silicon") local plugin "ctools_mac_arm.plugin"
}
program csql_clock, plugin using(`"`package'/`plugin'"')
quietly csql, query("SELECT 1") threads(`threads')

if "`suite'" == "store" {
    * Keep the input in memory and reset the targets outside each timed call.
    foreach n in 200000 1000000 {
        clear
        quietly set obs `n'
        quietly generate long id = _n
        quietly generate double x = cond(mod(id, 7), id / 8, .)
        quietly generate double expect = x * 2
        quietly generate str8 txt = "s" + string(id)
        quietly csql, query("CREATE OR REPLACE TEMP TABLE saved AS SELECT _n, x FROM stata_n") threads(`threads')
        foreach case in generate replace filtered reversed widegen widerep text table inplace {
            local mode generate
            if inlist("`case'", "replace", "filtered", "widerep") local mode replace
            local src stata_n
            local keys "_n"
            local cols "x * 2 AS y"
            local suffix
            local targets "y"
            if "`case'" == "filtered" local suffix "WHERE id % 3 <> 0"
            if "`case'" == "reversed" local keys "`n'+1-_n AS _n"
            if "`case'" == "table" local src saved
            if "`case'" == "inplace" {
                local mode replace
                local targets ""
                local cols "x * 2 AS x"
            }
            if "`case'" == "text" {
                local cols "txt AS s, x * 2 AS y"
                local targets "s y"
            }
            if inlist("`case'", "widegen", "widerep") {
                forvalues j = 1/7 {
                    local cols "`cols', x + `j' AS y`j'"
                    local targets "`targets' y`j'"
                }
            }
            local cmd csql, query("SELECT `keys', `cols' FROM `src' `suffix'") `mode' threads(`threads')
            forvalues rep = 0/`reps' {
                if "`mode'" == "replace" {
                    foreach v of local targets {
                        quietly generate double `v' = -1
                    }
                }
                if `rep' == 0 {
                    display "Warmup `n' `case'"
                    `cmd' verbose
                }
                else {
                    plugin call csql_clock, "clock"
                    local start = real("`ctools_clock_value'")
                    quietly `cmd'
                    plugin call csql_clock, "clock"
                    local stop = real("`ctools_clock_value'")
                    display "CSQL_TIME,`n',`case',`rep'," %12.6f ((`stop' - `start') * 1000)
                }
                if "`case'" == "inplace" {
                    assert x == expect
                    quietly replace x = expect / 2
                }
                else if "`case'" == "filtered" assert y == cond(mod(id, 3), expect, -1)
                else if "`case'" == "reversed" assert y == expect[`n'+1-_n]
                else assert y == expect
                if "`case'" == "text" assert s == txt
                if inlist("`case'", "widegen", "widerep") {
                    forvalues j = 1/7 {
                        assert y`j' == x + `j'
                    }
                }
                if "`targets'" != "" drop `targets'
            }
        }
    }
    quietly csql, close
    exit, clear
}

if "`suite'" == "rows" {
    * Large result sets. The DuckDB table isolates output from Stata input scans.
    tempfile original
    foreach n in 200000 1000000 {
        clear
        quietly set obs `n'
        quietly generate long id = _n
        quietly generate double x = cond(mod(id, 7), id / 8, .)
        quietly generate int k = mod(id, 12000)
        quietly generate str12 tag = "s" + string(id)
        quietly forvalues j = 1/8 {
            generate double x`j' = id + `j' / 16
        }
        quietly save "`original'", replace
        quietly csql, query("CREATE OR REPLACE TEMP TABLE wide AS SELECT * FROM stata") threads(`threads')
        local narrow "id, x, k, tag"
        foreach case in one numeric mixed wide file memory filter generate {
            local cols "`narrow'"
            local vars id x k tag
            local src wide
            local opts clear
            local where
            if "`case'" == "one" {
                local cols id
                local vars id
            }
            if "`case'" == "numeric" {
                local cols "id, x, k, x1, x2, x3, x4, x5, x6, x7, x8"
                local vars id x k x1-x8
            }
            if inlist("`case'", "wide", "file", "memory", "filter") {
                local cols "*"
                local vars "_all"
            }
            if "`case'" == "file" local src "read_dta('`original'')"
            if inlist("`case'", "memory", "filter") local src stata
            if "`case'" == "filter" local where "WHERE id % 5 <> 0"
            if "`case'" == "generate" {
                local src stata_n
                local cols "_n, x*2 AS y"
                local opts generate
            }
            local cmd csql, query("SELECT `cols' FROM `src' `where'") `opts' threads(`threads')
            forvalues rep = 0/`reps' {
                if inlist("`case'", "memory", "filter", "generate") quietly use "`original'", clear
                else clear
                if `rep' == 0 {
                    display "Warmup `n' `case'"
                    `cmd' verbose
                }
                else {
                    plugin call csql_clock, "clock"
                    local start = real("`ctools_clock_value'")
                    quietly `cmd'
                    plugin call csql_clock, "clock"
                    local stop = real("`ctools_clock_value'")
                    display "CSQL_TIME,`n',`case',`rep'," %12.6f ((`stop' - `start') * 1000)
                }
                if "`case'" != "filter" assert _N == `n'
                if "`case'" == "generate" assert y == 2*x
                else if "`case'" == "filter" {
                    assert _N == `n'*4/5 & id == _n + floor((_n - 1)/4)
                    assert x == cond(mod(id,7), id/8, .) & tag == "s" + string(id)
                    assert x8 == id + .5
                }
                else quietly cf `vars' using "`original'"
            }
        }
    }
    quietly csql, close
    exit, clear
}

tempfile source counts
foreach n in 20000 1000000 {
    clear
    set seed 95183
    quietly set obs `n'
    quietly generate long id = _n
    quietly generate long firm = mod(id - 1, `n'/200) + 1
    quietly generate double yi = cond(runiform() < .3, ., id / 4)
    quietly generate str8 code = "F" + string(firm)
    quietly count if !missing(yi)
    local valid = r(N)
    quietly save "`source'", replace
    quietly collapse (count) nobs=yi, by(firm) fast
    quietly save "`counts'", replace

    local cases file first sum nonmissing count generate load
    if `n' == 20000 local cases empty constant `cases'
    foreach case of local cases {
        local cmd csql, query("SELECT 42 AS answer")
        if "`case'" == "file"     local cmd csql, query("SELECT count(yi) AS nvalid FROM read_dta('`source'')")
        if "`case'" == "first"    local cmd csql, query("SELECT * FROM stata LIMIT 1")
        if "`case'" == "sum"      local cmd csql, query("SELECT sum(id::BIGINT) AS total FROM stata")
        if "`case'" == "nonmissing" local cmd csql, query("SELECT count(yi) AS nvalid FROM stata")
        if "`case'" == "count"    local cmd csql, query("SELECT firm, count(yi) AS nobs FROM stata GROUP BY firm ORDER BY firm") clear
        if "`case'" == "generate" local cmd csql, query("SELECT _n, yi * 2 AS twice FROM stata_n") generate
        if "`case'" == "load"     local cmd csql, query("SELECT * FROM stata") clear
        forvalues rep = 0/`reps' {
            if inlist("`case'", "empty", "file") clear
            else quietly use "`source'", clear
            if `rep' == 0 {
                display "Warmup `n' `case'"
                `cmd' threads(`threads') verbose
            }
            else {
                plugin call csql_clock, "clock"
                local start = real("`ctools_clock_value'")
                quietly `cmd' threads(`threads')
                plugin call csql_clock, "clock"
                local stop = real("`ctools_clock_value'")
                display "CSQL_TIME,`n',`case',`rep'," %12.6f ((`stop' - `start') * 1000)
            }
            if inlist("`case'", "empty", "constant") & r(answer) != 42 error 9
            if "`case'" == "first" assert r(N) == 1 & r(id) == 1
            if "`case'" == "sum" assert r(total) == `n' * (`n' + 1) / 2
            if inlist("`case'", "nonmissing", "file") & r(nvalid) != `valid' error 9
            if "`case'" == "count" quietly cf _all using "`counts'"
            if "`case'" == "generate" assert twice == 2 * yi
            if "`case'" == "load" quietly cf _all using "`source'"
        }
    }
}
quietly csql, close
exit, clear
