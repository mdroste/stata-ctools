do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csql_helpers.do"
csql_ready csql_aliases_and_scans

* Two replacements alongside four csql views. Refreshing the latter must
* never give csql ownership of either replacement.
capture noisily {
    clear
    set obs 20000
    generate long id = _n
    csql, query("CREATE OR REPLACE TEMP VIEW DaTa AS SELECT 9 AS x; CREATE OR REPLACE TEMP VIEW STATA_LABELS AS SELECT 4 AS y")
    forvalues i = 1/2 {
        csql, query("SELECT x, y, (SELECT sum(id) FROM stata) AS total FROM data, stata_labels")
        assert r(x) == 9 & r(y) == 4 & r(total) == 200010000
    }
    preserve
    clear
    csql, query("SELECT x + y AS z FROM data, stata_labels") local(z)
    if "`z'" != "13" error 9
    capture csql, query("SELECT * FROM stata")
    assert _rc == 198
    csql, query("DROP VIEW data; DROP VIEW stata_labels")
    restore
    csql, query("SELECT count(id) AS n FROM data")
    assert r(n) == 20000
}
_csql_ok "user views survive alias refreshes and removal of the data in memory" `=_rc'

* A failed using file occurs after the in-memory views have been created.
* A new schema must still replace those views on the next call.
quietly csql, close
capture noisily {
    clear
    set obs 20000
    generate long oldname = _n
    tempfile absent
    capture csql using "`absent'.csv", query("SELECT * FROM data")
    assert _rc == 601
    rename oldname newname
    csql, query("SELECT sum(newname) AS total FROM stata_n")
    assert r(total) == 200010000
}
_csql_ok "refresh in-memory views after a using error" `=_rc'

capture noisily {
    label define places 1 "first"
    label variable newname "first"
    char newname[rank] "first"
    foreach word in first second {
        label define places 1 "`word'", modify
        label variable newname "`word'"
        char newname[rank] "`word'"
        local vars "SELECT label FROM stata_vars WHERE name='newname'"
        local labs "SELECT text FROM stata_labels WHERE name='places' AND value=1"
        local chars "SELECT text FROM stata_chars WHERE owner='newname' AND name='rank'"
        csql, query("SELECT (`vars') AS v, (`labs') AS l, (`chars') AS c")
        assert "`r(v)' `r(l)' `r(c)'" == "`word' `word' `word'"
    }
}
_csql_ok "metadata views reflect edits between calls" `=_rc'

* Exercise a partial final word, missing values on both sides of word
* boundaries and alternating inline and long strings across reused chunks.
capture noisily {
    clear
    set obs 137217
    generate long id = _n
    generate double x = cond(mod(id, 64) == 0, .a, cond(mod(id, 64) == 1, .z, id / 8))
    generate str32 s = cond(mod(floor((id-1)/2048), 3), "a", "longer than twelve ") + string(id)
    foreach threads in 1 4 {
        csql, query("SELECT _n, x AS v, s AS t FROM stata_n") generate threads(`threads')
        assert v == cond(missing(x), ., x) & t == s
        drop v t
        csql if mod(id, 3), query("SELECT _n, x AS v, s AS t FROM stata_n") generate threads(`threads')
        assert v == cond(missing(x) | !mod(id, 3), ., x) & t == cond(mod(id, 3), s, "")
        drop v t
    }
}
_csql_ok "missing doubles and short and long strings across scan chunks" `=_rc'
quietly csql, close

print_summary "csql aliases and scans"
global CTOOLS_TEST_COMPLETE "checks"
