do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csql_helpers.do"

* The session (tables, settings and views kept between calls until csql,
* close), storing rows back into the data in memory by _n (generate,
* replace), and frames (frames.<name> in SQL, frame() for the result).
* Skipped, as the csql case is, where no DuckDB library is found.
csql_ready csql_session

tempfile __base
local __dir `"`__base'_csqls"'
capture mkdir `"`__dir'"'

* =============================================================================
* The session
* =============================================================================
clear
csql, query("CREATE TEMP TABLE kept AS SELECT range AS x FROM range(5); SET VARIABLE kept_v = 42")
csql, query("SELECT sum(x) AS s, getvariable('kept_v') AS v FROM kept") clear
local ok = s[1] == 10 & v[1] == 42
quietly csql, version
local open = r(session)
csql, close
quietly csql, version
local closed = !r(session)
capture csql, query("SELECT * FROM kept")
local gone = _rc == 198
_csql_ok "csql [close] a session keeps tables and settings until close" ///
    `=!(`ok' & `open' & `closed' & `gone')' "ok `ok' open `open' closed `closed' gone `gone'"

* a view over the data in memory reads the data of each later call
sysuse auto, clear
csql, query("CREATE OR REPLACE TEMP VIEW cheap AS SELECT make FROM stata WHERE price < 4000")
quietly count if price < 4000
local w1 = r(N)
quietly count if price < 4000 in 1/20
local w2 = r(N)
csql, query("SELECT count(*) AS n FROM cheap") clear
local n1 = n[1]
sysuse auto, clear
quietly keep in 1/20
csql, query("SELECT count(*) AS n FROM cheap") clear
local n2 = n[1]
_csql_ok "csql a view of stata reads the data in memory of the call that uses it" ///
    `=!(`n1' == `w1' & `n2' == `w2' & `w1' != `w2')' "n1 `n1' n2 `n2' want `w1' `w2'"

* data: the using file of one call is not the data of the next
sysuse auto, clear
quietly save `"`__dir'/auto.dta"', replace
clear
csql using `"`__dir'/auto.dta"', query("SELECT count(*) AS n FROM data")
capture csql, query("SELECT count(*) AS n FROM data")
_csql_ok "csql data names the using file of its own call only" `=_rc != 198' "r(`=_rc')"

* memory(): the limit of one call
csql, query("SELECT current_setting('memory_limit') AS m") clear
local m0 = m[1]
csql, memory(300MB) query("SELECT current_setting('memory_limit') AS m") clear
local m1 = m[1]
csql, query("SELECT current_setting('memory_limit') AS m") clear
local m2 = m[1]
_csql_ok "csql [memory] memory() applies to its own call" `=!(`"`m2'"' == `"`m0'"' & `"`m1'"' != `"`m0'"')' ///
    "`m0' / `m1' / `m2'"

* database(): attached for the call, detached after it
capture erase `"`__dir'/w.duckdb"'
csql, database(`"`__dir'/w.duckdb"') query("CREATE OR REPLACE TABLE a AS SELECT 7 AS x")
csql, query("SELECT count(*) AS n FROM duckdb_databases() WHERE database_name = 'w'") clear
local att = n[1]
csql, database(`"`__dir'/w.duckdb"') query("SELECT x FROM a") clear
_csql_ok "csql [database] the file is attached for its call only" `=!(`att' == 0 & x[1] == 7)' "attached `att'"

* stata, stata_n and data are the data of the call beside tables so named, in
* database() or in the session; these are read with their database.
* _csql_s <csql arguments>: leaves the query's r(s), or r(#), in local s.
capture program drop _csql_s
program define _csql_s
    capture csql `0'
    if _rc c_local s "r(`=_rc')"
    else c_local s `r(s)'
end
capture erase `"`__dir'/names.duckdb"'
clear
quietly set obs 3
gen z = _n
quietly export delimited using `"`__dir'/names.csv"', replace
quietly replace z = z * 10
local d `"database(`"`__dir'/names.duckdb"')"'
csql, `d' query("CREATE TABLE stata AS SELECT 500 AS z; CREATE TABLE names.data AS SELECT 1000 AS z; CREATE TABLE names.stata_vars AS SELECT 1 AS z")
local got ""
foreach t in stata stata_n data names.stata names.data {
    _csql_s, `d' query("SELECT sum(z) AS s FROM `t'")
    local got `got' `s'
}
_csql_s, `d' query("SELECT count(name) AS s FROM stata_vars")
local got `got' `s'
_csql_s using `"`__dir'/names.csv"', `d' query("SELECT sum(z) AS s FROM data")
local got `got' `s'
_csql_s using `"`__dir'/names.csv"', `d' query("SELECT sum(z) AS s FROM names.data")
local got `got' `s'
_csql_ok "csql [database] stata and data are the data of the call, not tables of the file" ///
    `="`got'" != "60 60 60 500 1000 1 6 1000"' "`got'"

* a view of the file keeps reading the file's own table
csql, `d' query("CREATE VIEW own AS SELECT z FROM names.data")
local got ""
foreach t in own names.data data {
    _csql_s, `d' query("SELECT sum(z) AS s FROM `t'")
    local got `got' `s'
}
_csql_ok "csql [database] a view of the file over its table data reads that table" `="`got'" != "1000 1000 60"' "`got'"

csql, close
csql, query("CREATE TEMP VIEW early AS SELECT z FROM stata")
csql, query("CREATE TABLE memory.data AS SELECT 11 AS z; CREATE TABLE memory.stata AS SELECT 12 AS z")
local got ""
foreach t in stata data memory.stata memory.data early {
    _csql_s, query("SELECT sum(z) AS s FROM `t'")
    local got `got' `s'
}
_csql_s using `"`__dir'/names.csv"', query("SELECT sum(z) AS s FROM data")
local got `got' `s'
_csql_ok "csql stata and data are the data of the call, not tables of the session" ///
    `="`got'" != "60 60 12 11 60 6"' "`got'"

* an attached database holding such tables
csql, close
csql, query(`"ATTACH '`__dir'/names.duckdb' AS ref"')
local got ""
foreach t in stata data ref.stata ref.data {
    _csql_s, query("SELECT sum(z) AS s FROM `t'")
    local got `got' `s'
}
_csql_ok "csql an attached database's tables stata and data leave the names alone" ///
    `="`got'" != "60 60 500 1000"' "`got'"

* a temporary table of the user's keeps the name, in any case
csql, close
preserve
clear
csql, query("CREATE TEMP TABLE Data AS SELECT 13 AS z")
restore
local got ""
_csql_s, query("SELECT sum(z) AS s FROM data")
local got `got' `s'
_csql_s, query("SELECT sum(z) AS s FROM stata")
local got `got' `s'
capture csql, query("DROP TABLE data")
_csql_s, query("SELECT sum(z) AS s FROM data")
local got `got' `s'
_csql_ok "csql the user's own temporary table data keeps its name until it is dropped" `="`got'" != "13 60 60"' "`got'"

* threads() can change between calls of one session
csql, threads(1) query("SELECT current_setting('threads') AS t") clear
local t1 = t[1]
csql, threads(2) query("SELECT current_setting('threads') AS t") clear
local t2 = t[1]
_csql_ok "csql [threads] threads() sets the session's threads for each call" `=!(`t1' == 1 & `t2' == 2)' "`t1' `t2'"

* tempdir(): close removes csql's own folder only
capture mkdir `"`__dir'/spill"'
csql, close
csql, tempdir(`"`__dir'/spill"') query("SELECT 1 AS one")
csql, close
mata: st_local("kept", strofreal(direxists(st_local("__dir") + "/spill")))
_csql_ok "csql [tempdir] close leaves the folder tempdir() names" `=!`kept'' ""

* =============================================================================
* stata_n, generate, replace
* =============================================================================
sysuse auto, clear
csql, query("SELECT min(_n) AS a, max(_n) AS b, count(*) AS n, sum(_n) AS s FROM stata_n") clear
_csql_ok "csql stata_n numbers the observations from 1" `=!(a[1] == 1 & b[1] == 74 & n[1] == 74 & s[1] == 2775)' ""

* window functions into new variables, matched by _n; the sort order stays
sysuse auto, clear
sort foreign price
_csql_sig sort
local before `"$CSQL_SIG"'
csql, query(`"SELECT _n, rank() OVER (PARTITION BY "foreign" ORDER BY price, make) AS r, avg(price) OVER (PARTITION BY "foreign") AS mp, lag(price) OVER (PARTITION BY "foreign" ORDER BY price, make) AS lp FROM stata_n"') generate
local rN = r(N)
local rk = r(k)
quietly {
    by foreign (price): gen int r2 = _n
    by foreign: egen double mp2 = mean(price)
    by foreign (price): gen double lp2 = price[_n - 1]
    count if r != r2 | reldif(mp, mp2) > 1e-12 | !(lp == lp2)
}
local bad = r(N)
local sorted : sortedby
_csql_ok "csql [generate] window functions over stata_n store into new variables" ///
    `=!(`bad' == 0 & `rN' == 74 & `rk' == 3 & "`sorted'" == "foreign price" & "`: type r'" == "byte")' ///
    "bad `bad' N `rN' k `rk' sorted `sorted' type `: type r'"

* a filter: observations without a row stay missing
sysuse auto, clear
csql, query(`"SELECT _n, price * 2.0 AS p2, 'f' AS tag FROM stata_n WHERE "foreign" = 1"') generate
quietly count if foreign == 1 & p2 == price * 2 & tag == "f"
local a = r(N)
quietly count if foreign == 0 & missing(p2) & tag == ""
_csql_ok "csql [generate] observations the result has no row for are missing" `=!(`a' == 22 & r(N) == 52)' "`a' `r(N)'"

* the rows may come in any order, from a join, a group, a sort
sysuse auto, clear
csql, query(`"SELECT s._n, g.n AS same_rep FROM stata_n s JOIN (SELECT rep78, count(*) AS n FROM stata GROUP BY rep78) g ON s.rep78 IS NOT DISTINCT FROM g.rep78 ORDER BY random()"') generate
quietly bysort rep78: gen int n2 = _N
quietly count if same_rep != n2
_csql_ok "csql [generate] rows in any order go to the observation _n names" `=r(N)' "`r(N)' differ"

* replace: promoted, never demoted; a sort variable's new values clear the sort
sysuse auto, clear
gen byte b = 1
gen str3 s3 = "abc"
gen double d = 0.5
sort b price
csql, query("SELECT _n, price::INTEGER * 1000 AS b, make AS s3, 1 AS d FROM stata_n") replace
local tb : type b
local ts : type s3
local td : type d
quietly count if b != price * 1000 | s3 != make | d != 1
local bad = r(N)
local sorted : sortedby
_csql_ok "csql [replace] existing variables are widened, never narrowed, and a sort is cleared" ///
    `=!(`bad' == 0 & "`tb'" == "long" & "`ts'" == "str17" & "`td'" == "double" & "`sorted'" == "")' ///
    "bad `bad' types `tb' `ts' `td' sorted `sorted'"

* replace: rows not returned keep their values; NULL clears a value
sysuse auto, clear
gen str5 tag = "keep"
csql, query(`"SELECT _n, NULL AS tag, NULL AS mpg FROM stata_n WHERE "foreign" = 1"') replace
quietly count if foreign == 1 & tag == "" & missing(mpg)
local a = r(N)
quietly count if foreign == 0 & tag == "keep" & !missing(mpg)
_csql_ok "csql [replace] observations without a row keep their values; NULL clears" `=!(`a' == 22 & r(N) == 52)' "`a' `r(N)'"

* strL: from the data in memory through stata_n, and long results back
clear
set obs 300
gen strL big = "L" * (mod(_n, 7) * 900) + string(_n)
gen long id = _n
csql, query("SELECT _n, length(big) AS lb, big || '!' AS big2 FROM stata_n") generate
quietly count if lb != strlen(big) | big2 != big + "!"
_csql_ok "csql [generate] strL values read through stata_n and stored back as strL" ///
    `=!(r(N) == 0 & "`: type big2'" == "strL")' "`r(N)' differ, `: type big2'"
csql, query("SELECT _n, 'short' AS big FROM stata_n WHERE _n <= 10") replace
quietly count if big == "short"
local a = r(N)
quietly count if big == "L" * (mod(id, 7) * 900) + string(id) & id > 10
_csql_ok "csql [replace] a strL variable takes new values in place" `=!(`a' == 10 & r(N) == 290)' "`a' `r(N)'"

* labels: an ENUM's, and those of a source's variables
sysuse auto, clear
csql, query("SELECT _n, CAST(CASE WHEN mpg > 25 THEN 'high' ELSE 'low' END AS ENUM('low','high')) AS mpgc FROM stata_n") generate
local l1 : value label mpgc
local t1 : label (mpgc) 2
quietly count if (mpgc == 2) != (mpg > 25)
local bad = r(N)
_csql_ok "csql [generate] an ENUM becomes labeled codes" `=!(`bad' == 0 & "`l1'" == "mpgc" & "`t1'" == "high")' "`l1' `t1' `bad'"

* a label named like one in memory: shared when the same, else renamed
clear
quietly set obs 74
gen int obs = _n
gen byte grp = mod(_n, 2)
gen byte fgn = _n > 52
label define origin 0 "even" 1 "odd"
label define origin_same 0 "Domestic" 1 "Foreign"
label values grp origin
label values fgn origin_same
label variable grp "Parity"
preserve
drop fgn
quietly save `"`__dir'/lab.dta"', replace
restore
drop grp
label drop origin_same
label define origin 0 "Domestic" 1 "Foreign", replace
label values fgn origin
quietly save `"`__dir'/lab2.dta"', replace
sysuse auto, clear
csql, query("SELECT s._n, l.grp, m.fgn FROM stata_n s JOIN '`__dir'/lab.dta' l ON s._n = l.obs JOIN '`__dir'/lab2.dta' m ON s._n = m.obs") generate
local l2 : value label grp
local t2 : label (grp) 1
local t3 : label origin 1
local l4 : value label fgn
local v2 : variable label grp
_csql_ok "csql [generate] a value label named like another in memory is renamed; the same one is shared" ///
    `=!("`l2'" == "origin_1" & "`t2'" == "odd" & "`t3'" == "Foreign" & "`l4'" == "origin" & `"`v2'"' == "Parity")' ///
    "`l2' `t2' `t3' `l4' `v2'"

* nothing changes when the store is refused
sysuse auto, clear
sort price
tempfile before_store
save "`before_store'"
_csql_sig sort
local before `"$CSQL_SIG"'
capture program drop _csql_original
program define _csql_original
    args original signature
    _csql_sig sort
    assert `"`signature'"' == `"$CSQL_SIG"'
    cf _all using "`original'"
    mata: st_vlload("origin", __csql_codes=., __csql_text="")
    mata: assert(__csql_codes==(0\1) & __csql_text==("Domestic"\"Foreign"))
end
* A mutation of a cell or of one label must fail the same check.
foreach mutation in cell mapping {
    preserve
    if "`mutation'" == "cell" replace mpg = 77 in 1
    else label define origin 1 "changed", modify
    capture _csql_original "`before_store'" `"`before'"'
    local detected = _rc != 0
    restore
    _csql_ok "detect a changed `mutation' in the store reference" `=!`detected''
}
capture csql, query("SELECT _n, 1 AS price FROM stata_n") generate
local r1 = _rc
capture noisily _csql_original "`before_store'" `"`before'"'
_csql_ok "store refusal 1 preserves every observation and label" `=_rc'
capture csql, query("SELECT 1 AS z") generate
local r2 = _rc
capture noisily _csql_original "`before_store'" `"`before'"'
_csql_ok "store refusal 2 preserves every observation and label" `=_rc'
capture csql, query("SELECT 1 AS _n, 2 AS z UNION ALL SELECT 1, 3") generate
local r3 = _rc
capture noisily _csql_original "`before_store'" `"`before'"'
_csql_ok "store refusal 3 preserves every observation and label" `=_rc'
capture csql, query("SELECT _n, make AS price FROM stata_n") replace
local r4 = _rc
capture noisily _csql_original "`before_store'" `"`before'"'
_csql_ok "store refusal 4 preserves every observation and label" `=_rc'
capture csql, query("SELECT 100 AS _n, 2 AS z") generate
local r5 = _rc
capture noisily _csql_original "`before_store'" `"`before'"'
_csql_ok "store refusal 5 preserves every observation and label" `=_rc'
capture csql, query("SELECT NULL::INTEGER AS _n, 2 AS z") generate
local r6 = _rc
capture noisily _csql_original "`before_store'" `"`before'"'
_csql_ok "store refusal 6 preserves every observation and label" `=_rc'
capture csql, query("SELECT _n, 1 AS z FROM stata_n") generate clear
local r7 = _rc
capture noisily _csql_original "`before_store'" `"`before'"'
_csql_ok "store refusal 7 preserves every observation and label" `=_rc'
capture csql, query("CREATE TEMP TABLE nothing AS SELECT 1") generate
local r8 = _rc
capture noisily _csql_original "`before_store'" `"`before'"'
_csql_ok "store refusal 8 preserves every observation and label" `=_rc'
_csql_sig sort
_csql_ok "csql [generate] [replace] refusals leave the data in memory unchanged" ///
    `=!(`r1' == 110 & `r2' == 198 & `r3' == 459 & `r4' == 109 & `r5' == 459 & `r6' == 459 & `r7' == 198 & `r8' == 198 & `"`before'"' == `"$CSQL_SIG"')' ///
    "r(`r1' `r2' `r3' `r4' `r5' `r6' `r7' `r8')"

* an empty result still makes the variables
sysuse auto, clear
csql, query("SELECT _n, 1.5 AS z FROM stata_n WHERE false") generate
quietly count if missing(z)
_csql_ok "csql [generate] an empty result makes all-missing variables" `=!(r(N) == 74 & r(N) == _N)' "`r(N)'"

* =============================================================================
* Frames
* =============================================================================
if c(stata_version) >= 16 {
    sysuse auto, clear
    capture frame drop firms
    capture frame drop out
    frame create firms
    frame firms {
        quietly set obs 2
        gen byte foreign = _n - 1
        gen str10 region = cond(foreign, "abroad", "home")
        gen strL note = "n" * 3000 + string(_n)
        label define regl 0 "x"
        gen byte rcode = _n
        label define rcl 1 "first" 2 "second"
        label values rcode rcl
        label variable region "Region"
    }
    csql, query(`"SELECT s.make, f.region, f.rcode, length(f.note) AS ln FROM stata s JOIN frames.firms f USING ("foreign") ORDER BY make"') frame(out)
    frame out {
        local nout = _N
        local rl : value label rcode
        local vl : variable label region
        quietly count if ln != 3001
        local badln = r(N)
    }
    local okfr = `nout' == 74 & "`rl'" == "rcl" & `"`vl'"' == "Region" & `badln' == 0 & c(frame) == "default" & _N == 74
    _csql_ok "csql [frame] frames.name reads another frame, with its labels; frame() takes the rows" `=!`okfr'' ///
        "N `nout' label `rl' varlabel `vl' ln `badln' frame `c(frame)'"

    csql, query("SELECT count(*) AS n FROM frames.default") frame(out, replace)
    frame out: local n = n[1]
    capture csql, query("SELECT 1 AS x") frame(out)
    local r1 = _rc
    _csql_ok "csql [frame] frames.<current frame> is the data in memory; frame() needs replace for an existing frame" ///
        `=!(`n' == 74 & `r1' == 110)' "n `n' r(`r1')"

    csql, query(`"SELECT s._n, f.region FROM stata_n s JOIN frames.firms f USING ("foreign")"') generate
    quietly count if region != cond(foreign, "abroad", "home")
    _csql_ok "csql [frame] [generate] a frame joined to stata_n stores into the data" `=r(N)' "`r(N)'"

    csql, query("SELECT count(*) AS n FROM duckdb_tables() WHERE database_name = 'frames'") clear
    _csql_ok "csql [frame] the copies of frames go when the call ends" `=n[1] != 0' "`=n[1]' left"

    * frames named like csql's own tables
    sysuse auto, clear
    local got ""
    foreach t in data stata {
        capture frame drop `t'
        frame create `t'
        frame `t': quietly set obs 2
        frame `t': gen y = _n
        capture csql, query("SELECT count(*) AS n, sum(b.y) AS s FROM `t' a, frames.`t' b")
        local got `got' `=cond(_rc, "r(`=_rc')", "`r(n)' `r(s)'")'
        frame drop `t'
    }
    _csql_ok "csql [frame] frames named data and stata leave these names alone" `="`got'" != "148 222 148 222"' "`got'"

    frame create empty
    sysuse auto, clear
    capture csql, query("SELECT * FROM frames.empty")
    local r1 = _rc
    frame drop empty
    frame drop firms
    frame drop out
    _csql_ok "csql [frame] a frame without variables is refused" `=`r1' != 111' "r(`r1')"
}

* the numbers of the first row reach the caller only through the results
sysuse auto, clear
quietly csql, query("SELECT count(*) AS n, sum(price) AS p FROM stata") scalar(sn sp)
quietly csql, query("SELECT price, mpg FROM stata") local(l1 l2)
quietly csql, query("SELECT price, mpg FROM stata") matrix(SM)
capture csql, query("SELECT price, make FROM stata") scalar(s1 s2)
local rc = _rc
local left : all scalars "*csql_*"
_csql_ok "csql leaves no scalars of its own" `=!("`left'" == "" & `rc' == 109 & sn == 74 & sp == 456229)' "`left' rc `rc'"

* a file named like a reserved database name, in any case
tempfile stub
foreach name in Temp Main MEMORY System {
    capture mkdir "`stub'_d"
    capture csql, query("CREATE TABLE t AS SELECT 7 AS x; SELECT x FROM t") database("`stub'_d/`name'.duckdb") local(x)
    _csql_ok "csql [database] `name'.duckdb" `=!(_rc == 0 & "`x'" == "7")' "rc `=_rc'"
    capture erase "`stub'_d/`name'.duckdb"
}
capture rmdir "`stub'_d"

quietly csql, close
print_summary "csql_session"
global CTOOLS_TEST_COMPLETE "checks"
