* csql input safety: what a failed or unusual query must leave intact.
* Run by commands/csql/parity.do.
capture noisily {
    clear
    set obs 1
    gen str22 s = char(233) + " invalid long string"
    capture csql, query("SELECT * FROM stata") clear
    assert _rc != 0
    assert _N == 1 & c(k) == 1
    assert substr(s, 1, 1) == char(233)
    recast strL s
    capture csql, query("SELECT * FROM stata") clear
    assert _rc != 0
    tempfile latin
    save `latin'
    capture csql using `latin', query("SELECT * FROM data") clear
    assert _rc != 0
}
if _rc test_fail "SQL-01 invalid UTF-8 leaves input intact" "r(`=_rc')"
else test_pass "SQL-01 invalid UTF-8 leaves input intact"

capture noisily {
    clear
    set obs 500000
    gen strL s = "not an integer"
    capture csql, query("SELECT count(DISTINCT s::INTEGER) FROM stata") threads(4)
    assert _rc != 0
    csql, query("SELECT count(*) AS n FROM stata")
    assert r(n) == 500000
}
if _rc test_fail "SQL-02 strL query error returns and session recovers" "r(`=_rc')"
else test_pass "SQL-02 strL query error returns and session recovers"

capture noisily {
    clear
    set obs 2
    gen double d = td(01jan2020)
    gen double m = ym(2020, 1)
    format d %td
    format m %tm
    csql, query("SELECT _n, d + INTERVAL 1 MONTH AS d, m + INTERVAL 1 MONTH AS m FROM stata_n") replace threads(2)
    assert d == td(01feb2020) & m == ym(2020, 2)
    csql, query("SELECT _n, 7 AS z FROM stata_n") generate threads(2)
    assert z == 7
}
if _rc test_fail "SQL-03/08 date units and threaded store" "r(`=_rc')"
else test_pass "SQL-03/08 date units and threaded store"

capture noisily {
    clear
    set obs 1
    gen str80 s = "x" + char(36) + "CTOOLS_AUDIT_EXPAND" + char(96)
    global CTOOLS_AUDIT_EXPAND EXPANDED
    csql, query("SELECT s FROM stata") local(text)
    mata: assert(st_local("text") == st_sdata(1,"s"))
    mata: assert(st_global("r(s)") == st_sdata(1,"s"))
    * A terminal backtick adjacent to a compound closing quote is not a
    * syntactically valid Stata option. Exercise expression bytes inside it.
    replace s = "x" + char(36) + "CTOOLS_AUDIT_EXPAND" + char(96) + "=1+1" + char(39) + "z"
    mata: st_local("text", st_sdata(1,"s"))
    csql, query("SELECT ?::VARCHAR AS s") args(`"`macval(text)'"')
    mata: assert(st_global("r(s)") == st_sdata(1,"s"))
    global CTOOLS_AUDIT_EXPAND
}
if _rc test_fail "SQL-04 data and arguments are literal" "r(`=_rc')"
else test_pass "SQL-04 data and arguments are literal"

capture noisily {
    tempfile anchor
    local partition "`anchor'_partition"
    csql, query("SELECT 1 AS a, 2 AS b, 3 AS c, 4 AS d, 5 AS e, 6 AS f, 7 AS g, 8 AS h, 9 AS i, 99 AS x") saving(`partition'.dta, partition(a b c d e f g h i))
    assert r(N) == 1
    local path `"`partition'/a=1/b=2/c=3/d=4/e=5/f=6/g=7/h=8/i=9/data_0.dta"'
    confirm file `"`path'"'
    csql, query("SELECT * FROM (VALUES ('A',1),('a',2),('NULL',3),(NULL,4),('a ',5)) t(g,x)") saving(`partition'_case.dta, partition(g))
    assert r(N) == 5
    foreach part in %41 a %4E%55%4C%4C NULL a%20 {
        confirm file `"`partition'_case/g=`part'/data_0.dta"'
    }
}
if _rc test_fail "SQL-05/06 partition width and collision-free paths" "r(`=_rc')"
else test_pass "SQL-05/06 partition width and collision-free paths"
capture erase `"`path'"'
local directories
local directory "`partition'"
foreach part in a=1 b=2 c=3 d=4 e=5 f=6 g=7 h=8 i=9 {
    local directory "`directory'/`part'"
    local directories `""`directory'" `directories'"'
}
foreach directory of local directories {
    capture rmdir "`directory'"
}
capture rmdir "`partition'"
foreach part in %41 a %4E%55%4C%4C NULL a%20 {
    capture erase "`partition'_case/g=`part'/data_0.dta"
    capture rmdir "`partition'_case/g=`part'"
}
capture rmdir "`partition'_case"

capture noisily {
    tempfile out
    csql, query("CREATE OR REPLACE TABLE audit_copy AS SELECT 1 AS x")
    capture csql, query("COPY audit_copy (x) TO '`out'.dta'")
    assert _rc == 198
    capture confirm file `out'.dta
    assert _rc == 601
    csql, query("DROP TABLE audit_copy")
}
if _rc test_fail "SQL-07 unsupported dta COPY creates no disguised CSV" "r(`=_rc')"
else test_pass "SQL-07 unsupported dta COPY creates no disguised CSV"

capture noisily {
    csql, close
    clear
    csql, query("CREATE TEMP TABLE data AS SELECT 13 AS x")
    set obs 1
    gen x = 42
    csql, query("SELECT x FROM data")
    assert r(x) == 13
    csql, query("DROP TABLE data")
    csql, query("SELECT x FROM data")
    assert r(x) == 42
    csql, close
}
if _rc test_fail "SQL-10 user tables survive aliases and remain accessible" "r(`=_rc')"
else test_pass "SQL-10 user tables survive aliases and remain accessible"

capture noisily {
    csql, query("SELECT ? AS n") args(9007199254740993) local(exact)
    assert "`exact'" == "9007199254740993"
    csql, query("SELECT ? AS n") args(1d2)
    assert r(n) == 100
    capture csql, query("SELECT ? AS n") args(1 2)
    assert _rc == 198
    csql, query("SELECT 9223372036854775807::BIGINT AS n") local(exact)
    assert "`exact'" == "9223372036854775807"
    csql, query("SELECT ? AS n") args(170141183460469231731687303715884105727) local(exact)
    assert "`exact'" == "170141183460469231731687303715884105727"
    csql, query("SELECT [?] AS list") args(7) local(list)
    assert "`list'" == "[7]"
    csql, query("SELECT ?::UUID AS u, ?::INTERVAL AS i") args("00000000-0000-0000-0000-000000000001" "1 month") local(uuid interval)
    assert "`uuid'" == "00000000-0000-0000-0000-000000000001"
    assert "`interval'" == "1 month"
}
if _rc test_fail "SQL-11/13/17 exact arguments and complex prepared results" "r(`=_rc')"
else test_pass "SQL-11/13/17 exact arguments and complex prepared results"

capture noisily {
    clear
    set obs 1
    gen x = 1
    gen x_2 = 99
    capture csql, query("SELECT _n, 2 AS x, 3 AS x FROM stata_n") replace
    assert _rc != 0
    assert x == 1 & x_2 == 99
    clear
    csql, query("SELECT count(*) AS n FROM __csql_stata_labels()")
    assert r(n) == 0
}
if _rc test_fail "SQL-12/14 duplicate targets and empty metadata" "r(`=_rc')"
else test_pass "SQL-12/14 duplicate targets and empty metadata"

capture noisily {
    csql, query("SELECT 1 AS x") clear
    assert c(changed)
    label var x "variable label"
    csql, query("SELECT label FROM stata_vars WHERE name='x'") nolabel local(lab)
    assert "`lab'" == "variable label"
    csql, query("SELECT invttail(10, 1e-20) AS t, invchi2tail(3, 1e-20) AS c, invnormal(1e-320) AS z")
    assert reldif(r(t), invttail(10, 1e-20)) < 1e-8
    assert reldif(r(c), invchi2tail(3, 1e-20)) < 1e-8
    assert reldif(r(z), invnormal(1e-320)) < 1e-8
    capture frame drop audit_other
    frame create audit_other
    frame audit_other: set obs 1
    frame audit_other: gen x = 8
    csql, query("SELECT x FROM frames.audit_other")
    csql, query("DETACH frames")
    csql, query("SELECT x FROM frames.audit_other") threads(2)
    assert r(x) == 8
    frame drop audit_other
}
if _rc test_fail "SQL-15 changed marker, metadata, tails and detached frames" "r(`=_rc')"
else test_pass "SQL-15 changed marker, metadata, tails and detached frames"

capture noisily {
    clear
    set obs 3
    gen long sentinel = _n
    tempfile wide original
    save `original'
    tempname fh
    file open `fh' using `wide', write text replace
    file write `fh' "SELECT 1 AS v1"
    forvalues j = 2/`=c(maxvar)+1' {
        file write `fh' ", 1 AS v`j'"
    }
    file close `fh'
    capture csql, file(`wide') clear
    assert _rc == 900
    cf _all using `original'
    capture csql, file(`wide') frame(`c(frame)', replace)
    assert _rc == 900
    cf _all using `original'
    capture frame drop audit_target
    frame put _all, into(audit_target)
    capture csql, file(`wide') frame(audit_target, replace)
    assert _rc == 900
    frame audit_target: cf _all using `original'
    frame drop audit_target
}
if _rc test_fail "SQL-09 failed wide loads preserve data and target frame" "r(`=_rc')"
else test_pass "SQL-09 failed wide loads preserve data and target frame"

capture noisily {
    clear
    set obs 1
    gen double d = 1.5
    format d %td
    capture csql, query("SELECT _n, d FROM stata_n") replace
    assert _rc != 0
    assert d == 1.5
    csql, query("SELECT _n, d FROM stata_n") replace nodatetime
    assert d == 1.5
    gen byte x = 1
    label define audit_missing 1 "one" .a "refused"
    label values x audit_missing
    csql, query("SELECT x FROM stata") clear
    assert "`: label audit_missing .a'" == "refused"
    gen double m = 720
    format m %tm
    tempfile pq
    csql, query("SELECT m FROM stata") saving(`pq'.parquet)
    csql using `pq'.parquet, query("SELECT * FROM data") clear
    assert "`: format m'" == "%tm"
    assert m == 720
}
if _rc test_fail "SQL-15 fractional dates and extended metadata" "r(`=_rc')"
else test_pass "SQL-15 fractional dates and extended metadata"

capture noisily {
    clear
    set obs 1
    gen double x = 1
    tempfile damaged
    save `damaged'
    mata: fh = fopen(st_local("damaged"), "rw"); bytes = fread(fh,512); pos = strpos(bytes,"<N>") + 2; assert(pos > 2); fseek(fh,pos,-1); fwrite(fh,char(0)*7+char(32)); fclose(fh)
    capture csql using `damaged', query("SELECT * FROM data LIMIT 1") clear
    assert _rc != 0
    assert _N == 1 & x == 1
    mata: mata drop fh bytes pos
}
if _rc test_fail "SQL-16 damaged dta row count is rejected" "r(`=_rc')"
else test_pass "SQL-16 damaged dta row count is rejected"

csql, close
