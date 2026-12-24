do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csql_helpers.do"

* varlist/if/in, the description of datasets (data label, notes,
* characteristics) through .dta and Parquet files (parqit's keys), COPY to
* .dta and partitions, saving() options, r()/scalar()/local()/matrix(),
* args(), Stata's functions in SQL and period dates, explain. Skipped, as
* the csql case is, where no DuckDB library is found.
csql_ready csql_features

tempfile __base
local D `"`__base'_csqlf"'
capture mkdir `"`D'"'

* =============================================================================
* varlist, if, in
* =============================================================================
sysuse auto, clear
quietly count if foreign in 1/70
local want = r(N)
csql price mpg if foreign in 1/70, query("SELECT * FROM stata_n") clear
quietly describe, varlist
local vars `"`r(varlist)'"'
local got = _N
local first = __n[1]
local ok = `got' == `want' & `"`vars'"' == "__n price mpg" & `first' == 53
_csql_ok "csql varlist, if and in select the variables and observations of stata; _n keeps the observation" `=!`ok'' ///
    "N `got' want `want' first `first' `vars'"

sysuse auto, clear
csql if foreign, query("SELECT _n, price * 2 AS p2 FROM stata_n") generate
quietly count if !missing(p2)
local a = r(N)
quietly count if p2 == 2 * price & foreign
_csql_ok "csql [generate] with if stores the observations selected only" `=!(`a' == 22 & r(N) == 22)' "`a' `r(N)'"

* =============================================================================
* What Stata knows, as tables
* =============================================================================
sysuse auto, clear
label data "Cars"
note: a dataset note
note price: a note on price
char price[source] "the 1978 guide"
label define spare 1 "one"
csql, query("SELECT count(*) AS n, max(CASE WHEN name = 'foreign' THEN value_label END) AS vl, max(CASE WHEN name = 'make' THEN type END) AS ty FROM stata_vars") clear
local ok = n[1] == 12 & vl[1] == "origin" & ty[1] == "str18"
sysuse auto, clear
label data "Cars"
note price: a note on price
char price[source] "the 1978 guide"
label define spare 1 "one"
csql, query("SELECT (SELECT count(*) FROM stata_labels WHERE name = 'spare') AS sp, (SELECT text FROM stata_labels WHERE name = 'origin' AND value = 1) AS fo, (SELECT text FROM stata_chars WHERE owner = 'price' AND name = 'source') AS src") clear
local ok = `ok' & sp[1] == 1 & fo[1] == "Foreign" & src[1] == "the 1978 guide"
_csql_ok "csql stata_vars, stata_labels and stata_chars describe the data in memory" `=!`ok'' ""

* =============================================================================
* The description of a result: data label, notes, characteristics
* =============================================================================
sysuse auto, clear
label data "Cars"
note: a dataset note
note price: a note on price
char price[source] "the 1978 guide"
csql, query(`"SELECT make, price, "foreign" FROM stata WHERE price > 10000"') clear
local ok = `"`: data label'"' == "Cars" & `"`: char price[source]'"' == "the 1978 guide"
notes _fetch n2 : _dta 2
notes _fetch p1 : price 1
local ok = `ok' & `"`n2'"' == "a dataset note" & `"`p1'"' == "a note on price" & "`: value label foreign'" == "origin"
_csql_ok "csql [clear] the data label, notes and characteristics of the first source read come through" `=!`ok'' ///
    `"`: data label' / `n2' / `p1'"'

* csql_query: the last statement only (earlier ones can hold secrets)
csql, query("CREATE OR REPLACE TEMP TABLE secretive AS SELECT 'k3y' AS k; SELECT 1 AS one") clear
local q : char _dta[csql_query]
local v : char _dta[csql_duckdb]
_csql_ok "csql _dta[csql_query] holds the last statement, _dta[csql_duckdb] the DuckDB version" ///
    `=!(`"`q'"' == "SELECT 1 AS one" & strpos(`"`v'"', "DuckDB v") == 1)' `"`q' / `v'"'

* Parquet: written in parqit's keys and read back
sysuse auto, clear
label data "Cars"
note price: a note on price
char price[source] "the 1978 guide"
csql, query(`"SELECT make, price, "foreign", rep78 FROM stata"') saving(`"`D'/autop.parquet"', replace)
csql, query("SELECT string_agg(CAST(decode(key) AS VARCHAR), ' ' ORDER BY decode(key)) AS keys, max(CASE WHEN decode(key) = 'parqit.schema' THEN json_extract_string(CAST(decode(value) AS VARCHAR), '\$.vars[1].varlab') END) AS pl, max(CASE WHEN decode(key) = 'parqit.vallabs' THEN json_extract_string(CAST(decode(value) AS VARCHAR), '\$.origin.entries[1][1]') END) AS fo FROM parquet_kv_metadata('`D'/autop.parquet')") clear
local ok = keys[1] == "parqit.chars parqit.dtalabel parqit.schema parqit.vallabs" & pl[1] == "Price" & fo[1] == "Foreign"
_csql_ok "csql [saving] a Parquet file gets the Stata description in parqit's keys" `=!`ok'' `"`=keys[1]' / `=pl[1]' / `=fo[1]'"'
clear
csql, query("SELECT * FROM '`D'/autop.parquet' WHERE price < 4000") clear
notes _fetch p1 : price 1
local ok = `"`: data label'"' == "Cars" & "`: value label foreign'" == "origin" & `"`: variable label price'"' == "Price" ///
    & `"`p1'"' == "a note on price" & `"`: char price[source]'"' == "the 1978 guide" & "`: label origin 1'" == "Foreign"
_csql_ok "csql a Parquet file's Stata description comes back with the rows" `=!`ok'' `"`: data label'"'

* a file in parqit's format made without csql (as parqit writes it); the
* SQL goes through a file (~ stands for a double quote)
local pq "COPY (SELECT 1::TINYINT AS grp, 'a' AS s UNION ALL SELECT 2, 'b') TO '`D'/parqit_like.parquet' (FORMAT parquet, KV_METADATA {'parqit.schema': '{~version~:1,~vars~:[{~name~:~grp~,~src~:~grp~,~type~:~byte~,~fmt~:~%9.0g~,~varlab~:~Group~,~vallab~:~gl~},{~name~:~s~,~src~:~s~,~type~:~str1~,~fmt~:~%9s~,~varlab~:~Letter~,~vallab~:~~}],~sortedby~:[]}', 'parqit.vallabs': '{~gl~:{~entries~:[[~1~,~first~],[~2~,~second~]]}}', 'parqit.chars': '{~_dta~:{~note0~:~1~,~note1~:~made elsewhere~},~grp~:{~origin~:~test~}}', 'parqit.dtalabel': '~From parqit~'})"
tempfile __pqsql
mata: _cf_fh = fopen(st_local("__pqsql"), "w"); fput(_cf_fh, subinstr(st_local("pq"), "~", char(34))); fclose(_cf_fh)
csql, file(`__pqsql')
csql using `"`D'/parqit_like.parquet"', query("SELECT * FROM data") clear
notes _fetch d1 : _dta 1
local ok = `"`: data label'"' == "From parqit" & "`: value label grp'" == "gl" & "`: label gl 2'" == "second" ///
    & `"`: variable label s'"' == "Letter" & `"`d1'"' == "made elsewhere" & `"`: char grp[origin]'"' == "test"
_csql_ok "csql reads the Stata description of Parquet files in parqit's format" `=!`ok'' `"`: data label'"'

* =============================================================================
* COPY ... TO .dta, partitions, saving() options
* =============================================================================
sysuse auto, clear
quietly count if price > 5000
local want = r(N)
capture erase `"`D'/autoc.dta"'
csql, query(`"COPY (SELECT make, price, "foreign" FROM stata WHERE price > 5000) TO '`D'/autoc.dta'; SELECT count(*) AS n FROM '`D'/autoc.dta'"') clear
local n1 = n[1]
use `"`D'/autoc.dta"', clear
local ok = `n1' == _N & _N == `want' & "`: value label foreign'" == "origin"
_csql_ok "csql COPY ... TO a .dta file writes it in a script, with labels" `=!`ok'' "n `n1' N `=_N'"

sysuse auto, clear
capture erase `"`D'/byorigin/foreign=0/data_0.dta"'
capture erase `"`D'/byorigin/foreign=1/data_0.dta"'
csql, query(`"COPY (SELECT make, price, "foreign" FROM stata) TO '`D'/byorigin' (FORMAT dta, PARTITION_BY ("foreign"))"')
local ch = r(changed)
use `"`D'/byorigin/foreign=1/data_0.dta"', clear
local ok = _N == 22 & `ch' == 74
capture confirm variable foreign
local ok = `ok' & _rc
sysuse auto, clear
capture csql, query(`"COPY (SELECT make, "foreign" FROM stata) TO '`D'/byorigin' (FORMAT dta, PARTITION_BY ("foreign"))"')
local r1 = _rc
capture csql, query(`"COPY (SELECT make, "foreign" FROM stata) TO '`D'/byorigin' (FORMAT dta, PARTITION_BY ("foreign"), OVERWRITE_OR_IGNORE)"')
local r2 = _rc
_csql_ok "csql COPY ... TO .dta with PARTITION_BY writes one file per value; OVERWRITE_OR_IGNORE replaces" ///
    `=!(`ok' & `r1' == 602 & `r2' == 0)' "N `=_N' r(`r1' `r2')"

sysuse auto, clear
csql, query("SELECT make, price, rep78 FROM stata") saving(`"`D'/byrep.dta"', partition(rep78) replace)
csql, query("SELECT count(*) AS n FROM glob('`D'/byrep/*/data_0.dta')") clear
_csql_ok "csql [saving] partition() writes a folder of .dta files, one per value" `=!(n[1] == 6)' "files `=n[1]'"

clear
quietly set obs 10000
gen long id = _n
gen double x = runiform()
gen byte g = mod(_n, 3)
label define gl 0 "zero" 1 "one" 2 "two"
label values g gl
csql, query("SELECT * FROM stata") saving(`"`D'/big.parquet"', replace compression(snappy) rowgroupsize(2048))
csql, query("SELECT max(compression) AS c, count(DISTINCT row_group_id) AS rg FROM parquet_metadata('`D'/big.parquet')") clear
local ok = c[1] == "SNAPPY" & rg[1] >= 2
_csql_ok "csql [saving] compression() and rowgroupsize() set the Parquet writer's options" `=!`ok'' "`=c[1]' `=rg[1]'"
clear
quietly set obs 10000
gen long id = _n
gen byte g = mod(_n, 3)
label define gl 0 "zero" 1 "one" 2 "two"
label values g gl
csql, query("SELECT * FROM stata") saving(`"`D'/bypart.parquet"', partition(g) replace)
csql, query("SELECT * FROM read_parquet('`D'/bypart/*/*.parquet', hive_partitioning = true) WHERE g = 2") clear
local ok = _N == 3333 & "`: value label g'" == "gl"
_csql_ok "csql [saving] partition() writes a folder of Parquet files, each with the description" `=!`ok'' "N `=_N'"

* =============================================================================
* r(), scalar(), local(), matrix()
* =============================================================================
sysuse auto, clear
csql, query("SELECT count(*) AS n, avg(price) AS mean_price, max(make) AS last_make, NULL::DOUBLE AS nothing FROM stata")
local ok = r(n) == 74 & reldif(r(mean_price), 6165.256756756757) < 1e-15 & `"`r(last_make)'"' == "Volvo 260" & r(nothing) == .
quietly summarize price
local ok = `ok' & r(mean) == 6165.256756756757
_csql_ok "csql a one-row result leaves its columns in r()" `=!`ok'' ""

sysuse auto, clear
csql, query("SELECT count(*), avg(price), max(make) FROM stata") scalar(cs_n cs_p) local(ln lp lm)
local ok = scalar(cs_n) == 74 & reldif(scalar(cs_p), 6165.256756756757) < 1e-15 & "`ln'" == "74" & "`lm'" == "Volvo 260"
capture csql, query("SELECT max(make) FROM stata") scalar(cs_bad)
local r1 = _rc
_csql_ok "csql [scalar] [local] take the first row's values" `=!(`ok' & `r1' == 109)' "`ln' `lp' `lm' r(`r1')"

sysuse auto, clear
csql, query(`"SELECT "foreign", avg(price) AS p, count(*) AS n FROM stata GROUP BY ALL ORDER BY 1"') matrix(CM)
local cn : colnames CM
quietly summarize price if foreign
local ok = rowsof(CM) == 2 & colsof(CM) == 3 & "`cn'" == "foreign p n" & reldif(CM[2, 2], r(mean)) < 1e-14 & CM[1, 3] == 52
capture csql, query("SELECT make FROM stata") matrix(CM2)
_csql_ok "csql [matrix] puts the rows in a matrix named after its columns; text is refused" `=!(`ok' & _rc == 109)' "`cn'"

* =============================================================================
* args()
* =============================================================================
sysuse auto, clear
csql, query("SELECT count(*) AS n FROM stata WHERE price > ? AND make LIKE ?") args(5000 "B%")
local n1 = r(n)
quietly count if price > 5000 & substr(make, 1, 1) == "B"
local ok = `n1' == r(N)
csql, query("SELECT ?::VARCHAR AS a, typeof(?) AS b, ? IS NULL AS c") args("007" 7 .)
local ok = `ok' & `"`r(a)'"' == "007" & `"`r(b)'"' == "BIGINT" & r(c) == 1
tempfile __sq
tempname __fh
file open `__fh' using `__sq', write text replace
file write `__fh' "SELECT \$1 * 2 AS d, \$2 AS s" _n
file close `__fh'
csql, file(`__sq') args(21 `"two words"')
local ok = `ok' & r(d) == 42 & `"`r(s)'"' == "two words"
capture csql, query("SELECT ? + ? AS x") args(1)
_csql_ok "csql [args] binds numbers, text and NULL to the statements' parameters" `=!(`ok' & _rc == 198)' "n `n1'"

* =============================================================================
* Stata's functions in SQL; period dates
* =============================================================================
clear
quietly set obs 20000
gen long d = _n * 7 - 60000
format d %td
csql, query("SELECT _n, mofd(d) AS m1, qofd(d) AS q1, hofd(d) AS h1, wofd(d) AS w1, dofm(mofd(d)) AS dm, dofw(wofd(d)) AS dw, mdy(month(d), day(d), year(d)) AS dd FROM stata_n") generate
quietly count if m1 != mofd(d) | q1 != qofd(d) | h1 != hofd(d) | w1 != wofd(d) | dm != dofm(mofd(d)) | dw != dofw(wofd(d)) | dd != d
local bad = r(N)
csql, query("SELECT ym(2020, 13) AS a, mdy(2, 30, 2023) AS b, yw(2020, 52) AS c, yq(1960, 1) AS e")
local ok = `bad' == 0 & r(a) == . & r(b) == . & r(c) == yw(2020, 52) & r(e) == 0
_csql_ok "csql Stata's date functions in SQL agree with Stata's" `=!`ok'' "`bad' differ"

clear
quietly set obs 400
gen double z = (_n - 200) / 25
gen double p = _n / 401
gen double df = 1 + mod(_n, 37) / 3
csql, query("SELECT _n, normal(z) AS a1, normalden(z) AS a2, invnormal(p) AS a3, ttail(df, z) AS a4, invttail(df, p) AS a5, chi2(df, abs(z)) AS a6, chi2tail(df, abs(z)) AS a7, invchi2(df, p) AS a8, invchi2tail(df, p) AS a9, F(df, df + 3, abs(z)) AS a10, Ftail(df, df + 3, abs(z)) AS a11, invF(df, df + 3, p) AS a12, invFtail(df, df + 3, p) AS a13 FROM stata_n") generate
gen double b1 = normal(z)
gen double b2 = normalden(z)
gen double b3 = invnormal(p)
gen double b4 = ttail(df, z)
gen double b5 = invttail(df, p)
gen double b6 = chi2(df, abs(z))
gen double b7 = chi2tail(df, abs(z))
gen double b8 = invchi2(df, p)
gen double b9 = invchi2tail(df, p)
gen double b10 = F(df, df + 3, abs(z))
gen double b11 = Ftail(df, df + 3, abs(z))
gen double b12 = invF(df, df + 3, p)
gen double b13 = invFtail(df, df + 3, p)
local worst 0
forvalues j = 1/13 {
    quietly gen double r`j' = reldif(a`j', b`j')
    quietly summarize r`j'
    if r(max) > `worst' local worst = r(max)
}
_csql_ok "csql Stata's distribution functions in SQL agree with Stata's to 1e-12" `=!(`worst' < 1e-12)' "worst reldif `worst'"

clear
quietly set obs 30
gen int m = ym(2015, 1) + _n
format m %tm
gen int q = yq(2010, 1) + _n
format q %tq
gen int h = yh(2000, 1) + _n
format h %th
gen int w = yw(2019, 40) + _n
format w %tw
csql, query("SELECT m, q, h, w, typeof(m) AS t FROM stata") clear
local ok = t[1] == "DATE" & "`: format m'" == "%tm" & "`: format w'" == "%tw" & m[1] == ym(2015, 2) & w[30] == yw(2019, 40) + 30 & h[3] == yh(2000, 1) + 3
clear
quietly set obs 30
gen int m = ym(2015, 1) + _n
format m %tm
csql, query("SELECT _n, (m + INTERVAL 1 MONTH)::DATE AS m FROM stata_n") replace
local ok = `ok' & m[1] == ym(2015, 3) & "`: format m'" == "%tm"
_csql_ok "csql %tm, %tq, %th and %tw read as DATEs and come back as periods" `=!`ok'' "m `=m[1]'"

* =============================================================================
* explain, noprogress
* =============================================================================
sysuse auto, clear
tempfile __lg
quietly log using `__lg', text name(cfx) replace
csql, query(`"SELECT "foreign", count(*) FROM stata GROUP BY ALL"') explain
quietly log close cfx
local saw 0
tempname __lh
file open `__lh' using `__lg', read text
file read `__lh' line
while r(eof) == 0 {
    if strpos(`"`macval(line)'"', "__CSQL_STATA") local saw 1
    file read `__lh' line
}
file close `__lh'
capture csql, query("SELECT 1") explain clear
_csql_ok "csql [explain] shows the plan with timings, and goes with no result option" `=!(`saw' & _rc == 198)' "saw `saw'"
csql, noprogress query("SELECT 41 + 1 AS a")
_csql_ok "csql [noprogress] runs the query without progress lines" `=!(r(a) == 42)' ""

* Value labels with extended-missing entries reach generate and Parquet as .a, .b
clear
set obs 4
generate byte id = _n
generate byte q = cond(_n == 1, 0, cond(_n == 2, 1, cond(_n == 3, .a, .b)))
label define cf_yn 0 "no" 1 "yes" .a "refused" .b "skipped"
label values q cf_yn
quietly save `"`D'/cf_lab.dta"', replace
clear
set obs 4
generate byte k = _n
csql, query(`"SELECT s._n, d.q FROM stata_n s JOIN '`D'/cf_lab.dta' d ON s._n = d.id"') generate
local t1 : label cf_yn .a
local t2 : label cf_yn .b
_csql_ok "csql [generate] keeps value-label entries of .a and .b" `=!("`t1'" == "refused" & "`t2'" == "skipped")' "`t1' `t2'"

* A partitioned .dta write without replace checks every partition first
clear
set obs 1
generate str2 s = "CA"
generate x = 1
capture shell rm -rf `"`D'/cf_part"'
quietly csql, query("SELECT * FROM stata") saving(`"`D'/cf_part.dta"', partition(s))
clear
set obs 2
generate str2 s = cond(_n == 1, "AK", "CA")
generate x = _n
capture csql, query("SELECT * FROM stata") saving(`"`D'/cf_part.dta"', partition(s))
local rc = _rc
local ak : dir `"`D'/cf_part"' dirs "*"
_csql_ok "csql partitioned saving() refuses before writing any partition" `=!(`rc' == 602 & `: word count `ak'' == 1)' "rc `rc' dirs `ak'"

* Format-117 files with Latin-1 text are read as UTF-8
clear
set obs 1
generate str5 s = "caf" + char(233)
quietly saveold `"`D'/cf_old13.dta"', version(13) replace
csql, query(`"SELECT * FROM '`D'/cf_old13.dta'"') clear
_csql_ok "csql read_dta converts Latin-1 strings of format-117 files to UTF-8" `=!(s[1] == "caf" + uchar(233))' `"`=s[1]'"'

* replace refuses an ENUM column into an existing numeric variable
clear
set obs 3
generate byte r = _n
label define cf_rl 1 "North" 2 "South" 3 "East"
label values r cf_rl
capture csql, query("SELECT _n, CAST(CASE WHEN _n = 1 THEN 'x' ELSE 'z' END AS ENUM('z','y','x')) AS r FROM stata_n") replace
_csql_ok "csql replace refuses an ENUM column into an existing numeric variable" `=!(_rc == 109)' "rc `=_rc'"

* SQL-01: a .dta replaced earlier in the call is read afresh
sysuse auto, clear
quietly save `"`D'/cf_stale.dta"', replace
csql, query(`"SELECT count(*) AS n FROM '`D'/cf_stale.dta'; COPY (SELECT * FROM '`D'/cf_stale.dta' WHERE price > 6000) TO '`D'/cf_stale.dta'; SELECT count(*) AS n FROM '`D'/cf_stale.dta'"') local(n)
_csql_ok "csql reads a .dta rewritten earlier in the same call as it is now" `=!("`n'" == "23")' "n `n'"

* Format-117 files whose text is UTF-8 already (saveold writes it as it is)
clear
set obs 1
generate str5 s = "caf" + uchar(233)
generate strL t = "caf" + uchar(233) + " " + uchar(8364)
quietly saveold `"`D'/cf_utf13.dta"', version(13) replace
csql, query(`"SELECT * FROM '`D'/cf_utf13.dta'"') clear
_csql_ok "csql read_dta keeps UTF-8 strings of format-117 files" ///
    `=!(s[1] == "caf" + uchar(233) & t[1] == "caf" + uchar(233) + " " + uchar(8364))' `"`=s[1]' `=t[1]'"'

* Labels of older files are converted as their strings are
foreach enc in latin1 utf8 {
    local e = cond("`enc'" == "latin1", char(233), uchar(233))
    clear
    set obs 1
    generate byte id = 1
    generate byte b = 1
    label data `"data `e'"'
    label variable b `"var `e'"'
    label define cf_lat 1 `"no`e'"'
    label values b cf_lat
    char b[note1] `"char `e'"'
    quietly saveold `"`D'/cf_lab13.dta"', version(13) replace
    csql, query(`"SELECT * FROM '`D'/cf_lab13.dta'"') clear
    local ok = `"`: variable label b'"' == "var " + uchar(233) & `"`: label cf_lat 1'"' == "no" + uchar(233) & ///
        `"`: data label'"' == "data " + uchar(233) & `"`: char b[note1]'"' == "char " + uchar(233)
    _csql_ok "csql read_dta gives the labels of format-117 files as UTF-8 [`enc']" `=!`ok'' ///
        `"`: variable label b' | `: label cf_lat 1' | `: data label' | `: char b[note1]'"'
    capture csql, query(`"SELECT id, b FROM '`D'/cf_lab13.dta'"') saving(`"`D'/cf_lab13.parquet"', replace)
    local rc1 = _rc
    capture csql, query(`"SELECT upper(b) AS u, b FROM read_dta('`D'/cf_lab13.dta', decode := true)"') clear
    local rc2 = _rc
    _csql_ok "csql saves and decodes the labels of format-117 files [`enc']" ///
        `=!(`rc1' == 0 & `rc2' == 0 & b[1] == "no" + uchar(233) & u[1] == "NO" + uchar(201))' "rc `rc1' `rc2'"
}

* Dates that come back as periods: the scalars, macros, r() and the matrix hold the periods too
clear
set obs 1
generate int mm = 663
generate int qq = 222
generate int hh = 111
generate int ww = 2889
generate int dd = 20179
format mm %tm
format qq %tq
format hh %th
format ww %tw
format dd %td
quietly save `"`D'/cf_per.dta"', replace
foreach how in list clear nodatetime {
    use `"`D'/cf_per.dta"', clear
    local opt = cond("`how'" == "list", "", cond("`how'" == "clear", "clear", "nodatetime"))
    quietly csql, query("SELECT mm, qq, hh, ww, dd FROM stata") scalar(p1 p2 p3 p4 p5) local(l1 l2 l3 l4 l5) `opt'
    local got = "`=p1' `=p2' `=p3' `=p4' `=p5' `l1' `l2' `l3' `l4' `l5' `r(mm)' `r(qq)' `r(hh)' `r(ww)' `r(dd)'"
    local want "663 222 111 2889 20179"
    _csql_ok "csql scalar(), local() and r() hold periods as the variables do [`how']" ///
        `=!("`got'" == "`want' `want' `want'")' "`got'"
}
quietly csql, query("SELECT mm, qq, hh, ww, dd FROM stata") matrix(P)
_csql_ok "csql matrix() holds periods as the variables do" ///
    `=!(P[1,1] == 663 & P[1,2] == 222 & P[1,3] == 111 & P[1,4] == 2889 & P[1,5] == 20179)' "`=P[1,1]' `=P[1,2]'"
clear
set obs 1
generate int dd = 20179
generate int mm = .
format mm %tm
quietly csql, query("SELECT _n, CAST('2015-04-01' AS DATE) AS mm FROM stata_n") replace scalar(p0 p1)
_csql_ok "csql replace: scalar() holds the period stored into a %tm variable" `=!(mm[1] == 663 & p1 == 663)' "`=mm[1]' `=p1'"

* a PIVOT whose values come from the data: to every destination, lists as text
sysuse auto, clear
rename foreign o
local pivot "PIVOT stata ON o USING avg(price) GROUP BY rep78 ORDER BY rep78 DESC"
csql, query("`pivot'") saving(`"`D'/pv.dta"', replace)
foreach ext in csv parquet {
    csql, query("`pivot'") saving(`"`D'/pv.`ext'"', replace)
    local n `r(N)' `r(k)'
    preserve
    csql using `"`D'/pv.`ext'"', query("SELECT * FROM data") clear
    capture cf _all using `"`D'/pv.dta"'
    _csql_ok "csql a dynamic PIVOT saves to .`ext'" `=!(_rc == 0 & "`n'" == "6 3")' "rc `=_rc' `n'"
    restore
}
preserve
csql, query("PIVOT stata ON o USING list(price) GROUP BY rep78 ORDER BY rep78") clear
quietly ds, has(type string)
_csql_ok "csql a dynamic PIVOT of lists loads them as text" `=!(_N == 6 & `: word count `r(varlist)'' == 2)' "`=_N' `r(varlist)'"
restore
quietly csql, query("SELECT count(*) AS n FROM duckdb_tables() WHERE table_name LIKE '%csql_pivot%'") local(left)
_csql_ok "csql leaves no table of a PIVOT" `=!("`left'" == "0")' "`left'"

quietly csql, close
print_summary "csql_features"
global CTOOLS_TEST_COMPLETE "checks"
