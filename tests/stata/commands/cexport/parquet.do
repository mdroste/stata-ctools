do "tests/stata/lib/validate_setup.do"

tempfile __base
local dir `"`__base'_pq"'
capture mkdir `"`dir'"'

* _pq_check <name> <condition>
capture program drop _pq_check
program define _pq_check
    gettoken name 0 : 0
    capture assert `macval(0)'
    if _rc == 0 test_pass "`name'"
    else test_fail "`name'" "condition false"
end

* _pq_rc <name> <rc> <command>: the command fails with return code rc
capture program drop _pq_rc
program define _pq_rc
    gettoken name 0 : 0
    gettoken want 0 : 0
    capture `macval(0)'
    if _rc == `want' test_pass "`name'"
    else test_fail "`name'" "rc `=_rc', expected `want'"
end

* _pq_same <name> <file> [<stata reader>]: the Parquet file read back equals
* the data in memory, value by value (extended missing values read as .),
* with the same variable names in the same order
capture program drop _pq_same
program define _pq_same
    args name file reader
    if "`reader'" == "" local reader "cimport parquet using"
    preserve
    foreach v of varlist * {
        capture confirm numeric variable `v'
        if _rc == 0 quietly replace `v' = . if missing(`v')
    }
    tempfile mem
    quietly save `"`mem'"'
    capture `reader' `"`file'"', clear
    if _rc {
        restore
        test_fail "`name'" "read rc `=_rc'"
        exit
    }
    capture cf _all using `"`mem'"'
    local rc = _rc
    restore
    if `rc' == 0 test_pass "`name'"
    else test_fail "`name'" "values differ"
end

* ---------------------------------------------------------------------------
* Types, missing values, dates and text
* ---------------------------------------------------------------------------
clear
set seed 20261127
set obs 3000
gen byte b = runiformint(-127, 100)
gen int i = runiformint(-32767, 32740)
gen long l = runiformint(-2147483647, 2147483620)
gen float f = rnormal() * 1000
gen double d = rnormal() * 1e6
gen double dmiss = cond(runiform() < .2, ., rnormal())
replace dmiss = .a in 1
replace dmiss = .z in 2
replace b = .b in 3
gen long day = mdy(1, 1, 1900) + runiformint(0, 60000)
format day %td
gen double ms = clock("1999-12-31 23:59:59.999", "YMDhms") + runiformint(-1e9, 1e9)
format ms %tc
gen str12 word = word("alpha beta gamma delta epsilon", runiformint(1, 5))
gen str30 uniq = "row " + string(_n) + " of " + string(_N)
gen str1 empty = ""
gen strL note = "x" * runiformint(0, 3000)
replace word = "caf" + uchar(233) + " " + uchar(8364) in 5
replace b = -127 in 6
replace b = 100 in 7
replace l = 2147483620 in 8
replace l = -2147483647 in 9
tempfile orig
quietly save `"`orig'"'

cexport parquet using `"`dir'/types.parquet"', replace
_pq_check "r(N)" r(N) == 3000
_pq_check "r(k)" r(k) == 12
_pq_same "cimport round trip" `"`dir'/types.parquet"'
quietly cimport parquet using `"`dir'/types.parquet"', clear
_pq_check "day stays %td" "`: format day'" == "%td"
_pq_check "ms stays %tc" "`: format ms'" == "%tc"
_pq_check "long text is strL" "`: type note'" == "strL"
_pq_check "unicode text" word[5] == "caf" + uchar(233) + " " + uchar(8364)
_pq_check "extended missing read as ." missing(dmiss[1]) & missing(dmiss[2]) & missing(b[3])

* StataNow's own reader (Apache Arrow), where it exists
use `"`orig'"', clear
capture which import_parquet
if _rc == 0 & c(stata_version) >= 19 {
    _pq_same "import parquet round trip" `"`dir'/types.parquet"' "import parquet using"
}

* Fractional %td values are written as the day they display; %tc values
* as whole milliseconds
clear
set obs 4
gen double day = 21915 + (_n - 1) / 4
format day %td
gen double ms = 1e12 + (_n - 1) * 0.25
format ms %tc
cexport parquet using `"`dir'/frac.parquet"', replace
quietly cimport parquet using `"`dir'/frac.parquet"', clear
_pq_check "fractional days" day == 21915
_pq_check "fractional ms" ms[1] == 1e12 & ms[3] == 1e12 + 1

* ---------------------------------------------------------------------------
* Selection and layout
* ---------------------------------------------------------------------------
use `"`orig'"', clear
cexport parquet word d b using `"`dir'/sub.parquet"' if b > 0 & !missing(b) in 101/2500, replace
local n = r(N)
quietly count if b > 0 & !missing(b) in 101/2500
_pq_check "if/in rows" `n' == r(N)
keep in 101/2500
keep if b > 0 & !missing(b)
keep word d b
_pq_same "if/in/varlist values" `"`dir'/sub.parquet"'

* Small row groups, every codec, and threads: identical values; files that
* do not depend on the thread count
use `"`orig'"', clear
foreach c in snappy gzip uncompressed {
    cexport parquet using `"`dir'/c_`c'.parquet"', replace compression(`c') rowgroupsize(700)
    _pq_same "compression(`c')" `"`dir'/c_`c'.parquet"'
    cexport parquet using `"`dir'/c_`c'_1.parquet"', replace compression(`c') rowgroupsize(700) threads(1)
    checksum `"`dir'/c_`c'.parquet"'
    local s1 = r(checksum)
    checksum `"`dir'/c_`c'_1.parquet"'
    _pq_check "threads(1) same file, `c'" r(checksum) == `s1'
}
checksum `"`dir'/c_gzip.parquet"'
local gz = r(filelen)
checksum `"`dir'/c_uncompressed.parquet"'
_pq_check "gzip is smaller" `gz' < r(filelen)
cexport parquet using `"`dir'/one.parquet"', replace rowgroupsize(1)
_pq_same "one row per group" `"`dir'/one.parquet"'

* A larger file: many row groups, a dictionary column, a column whose
* dictionary would pass 1 MiB, missing values in runs
clear
set obs 400000
gen long id = _n
gen str8 cat = "c" + string(mod(_n * 7, 97))
gen str40 key = "k" + string(_n * 2654435761, "%20.0f")
gen double x = cond(mod(_n, 1000) < 300, ., _n / 3)
gen byte flag = mod(_n, 3)
cexport parquet using `"`dir'/big.parquet"', replace rowgroupsize(150000)
_pq_check "big r(N)" r(N) == 400000
_pq_same "big round trip" `"`dir'/big.parquet"'
capture which import_parquet
if _rc == 0 & c(stata_version) >= 19 {
    _pq_same "big import parquet" `"`dir'/big.parquet"' "import parquet using"
}

* No observations
clear
set obs 0
gen double x = .
gen str5 s = ""
cexport parquet using `"`dir'/empty.parquet"', replace
_pq_check "empty r(N)" r(N) == 0
capture confirm file `"`dir'/empty.parquet"'
_pq_check "empty file written" _rc == 0

* ---------------------------------------------------------------------------
* File names and errors
* ---------------------------------------------------------------------------
use `"`orig'"', clear
local pwd `"`c(pwd)'"'
quietly cd `"`dir'"'
capture erase noext.parquet
cexport parquet using noext
capture confirm file noext.parquet
_pq_check ".parquet added" _rc == 0
cexport parquet noext2, replace
capture confirm file noext2.parquet
_pq_check "filename without using" _rc == 0
_pq_rc "existing file without replace" 602 cexport parquet using noext
quietly cd `"`pwd'"'
_pq_rc "bad compression" 198 cexport parquet using `"`dir'/x.parquet"', compression(zstd) replace
_pq_rc "bad rowgroupsize" 198 cexport parquet using `"`dir'/x.parquet"', rowgroupsize(0) replace
_pq_rc "missing folder" 603 cexport parquet using `"`dir'/no/such/folder/x.parquet"', replace
capture confirm file `"`dir'/no/such/folder/x.parquet.ctools-tmp"'
_pq_check "no partial file" _rc != 0
clear
_pq_rc "no variables" 102 cexport parquet using `"`dir'/x.parquet"', replace

* ---------------------------------------------------------------------------
* Stata metadata, read back by csql (parqit's keys)
* ---------------------------------------------------------------------------
local __lib : environment CSQL_DUCKDB
if `"`__lib'"' != "" global CSQL_DUCKDB `"`__lib'"'
capture quietly csql, version
if _rc == 0 {
    sysuse auto, clear
    label data "Parquet metadata"
    format price %9.0fc
    cexport parquet using `"`dir'/auto.parquet"', replace
    csql, query(`"SELECT * FROM '`dir'/auto.parquet'"') clear
    _pq_check "csql data label" `"`: data label'"' == "Parquet metadata"
    _pq_check "csql variable label" `"`: variable label price'"' == "Price"
    _pq_check "csql format" "`: format price'" == "%9.0fc"
    _pq_check "csql value label" "`: value label foreign'" == "origin"
    _pq_check "csql label text" "`: label origin 1'" == "Foreign"
    sysuse auto, clear
    cexport parquet using `"`dir'/auto2.parquet"', replace nolabel
    csql, query(`"SELECT * FROM '`dir'/auto2.parquet'"') clear
    _pq_check "nolabel" "`: value label foreign'" == ""
    _pq_check "nolabel keeps variable labels" `"`: variable label price'"' == "Price"
    sysuse auto, clear
    cexport parquet using `"`dir'/auto3.parquet"', replace nometadata
    csql, query(`"SELECT count(*) AS n FROM parquet_kv_metadata('`dir'/auto3.parquet') WHERE decode(key) LIKE 'parqit.%'"') clear
    _pq_check "nometadata" n == 0
    * statistics: DuckDB reads them as the column ranges
    sysuse auto, clear
    cexport parquet using `"`dir'/auto4.parquet"', replace
    csql, query(`"SELECT path_in_schema AS c, stats_min_value AS lo, stats_max_value AS hi, stats_null_count AS nn FROM parquet_metadata('`dir'/auto4.parquet')"') clear
    _pq_check "statistics min" lo == "3291" if c == "price"
    _pq_check "statistics max" hi == "15906" if c == "price"
    _pq_check "statistics nulls" nn == 5 if c == "rep78"
    _pq_check "statistics text" lo == "AMC Concord" & hi == "Volvo 260" if c == "make"
    quietly csql, close
}
else di as text "(metadata checks need csql's DuckDB library; skipped)"

print_summary "cexport_parquet"
global CTOOLS_TEST_COMPLETE "checks"
