do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csql_helpers.do"
csql_ready csql_parallel_store

* Repeated in-place updates see the current rows. An early LIMIT can
* stop a scan while the workers are reading the next batch.
capture noisily {
    clear
    set obs 131137
    gen long id = _n
    gen double x = cond(mod(id, 11), id/16, .)
    gen double z = x
    gen str32 s = cond(mod(id, 2), "a", "longer than twelve ") + string(id)
    foreach threads in 4 2 1 4 {
        csql, query("SELECT _n, z+1 AS z, s AS t FROM stata_n LIMIT 4101") replace threads(`threads')
        assert z == cond(id <= 4101, x+1, x)
        assert t == cond(id <= 4101, s, "")
        drop t
        csql, query("SELECT _n, x AS z FROM stata_n") replace threads(`threads')
        assert z == x
    }
    csql, query("SELECT _n, z+2 AS z, z*2 AS a, z*3 AS b FROM stata_n WHERE id%3<>0") replace threads(4)
    assert z == cond(mod(id, 3), x+2, x)
    assert a == cond(mod(id, 3), x*2, .) & b == cond(mod(id, 3), x*3, .)
}
_csql_ok "early stop, thread changes and multiple targets reading an old value" `=_rc'

capture noisily {
    clear
    set obs 70003
    gen long id = _n
    gen double x = id/8
    gen double y = -1
    gen str16 kind = ""
    foreach type in DOUBLE DATE DOUBLE {
        if "`type'" == "DATE" format x %td
        else format x %10.0g
        quietly replace x = id
        csql id x, query("SELECT _n, typeof(x) AS kind, id*2 AS y FROM stata_n") replace threads(4)
        assert kind == "`type'" & y == 2*id
    }
    csql x id, query("SELECT _n, id+1 AS y FROM stata_n") replace threads(4)
    assert y == id+1
    rename id obsid
    csql x obsid, query("SELECT _n, obsid+2 AS y FROM stata_n") replace threads(4)
    assert y == obsid+2
    csql x obsid, query("CREATE OR REPLACE TEMP VIEW stata_n AS SELECT 1 AS _n, 9 AS obsid")
    csql x obsid, query("SELECT _n, obsid AS y FROM stata_n") replace threads(4)
    assert y == cond(obsid == 1, 9, obsid+2)
    csql, query("DROP VIEW stata_n")
    csql x obsid, query("SELECT _n, obsid AS y FROM stata_n") replace threads(4)
    assert y == obsid
}
_csql_ok "view reuse respects dates, projected schema and user view ownership" `=_rc'

capture noisily {
    clear
    set obs 131137
    gen long id = _n
    gen double d = id
    format d %td
    gen double y = -1
    quietly replace d = 3.5 in 50001
    * DuckDB reports a table function failure as a statement error.
    foreach threads in 1 4 {
        capture csql, query("SELECT _n, d AS y FROM stata_n") replace threads(`threads')
        assert _rc == 198
        assert y == -1
    }
    quietly replace d = id in 50001
    csql, query("SELECT _n::INTEGER AS _n, d AS y, id AS k FROM stata_n") replace threads(4)
    assert y == id & k == id
}
_csql_ok "a deferred read error leaves targets alone and the next scan succeeds" `=_rc'

* A repeated endpoint can be in the next chunk, even when both chunks
* separately decrease. All checks must finish before any writes.
capture noisily {
    clear
    set obs 65539
    gen long id = _n
    gen double y = -1
    foreach bad in 0 65540 65539 4 {
        capture csql, query("SELECT CASE WHEN id=65537 THEN `bad' ELSE 65540-_n END AS _n, id AS y FROM stata_n") replace threads(4)
        assert _rc == 459
        assert y == -1
    }
    csql, query("SELECT 65540-_n AS _n, id AS y FROM stata_n WHERE id%2=1") replace threads(4)
    assert y == cond(mod(id, 2), 65540-id, -1)
}
_csql_ok "descending observation numbers respect bounds, uniqueness and gaps" `=_rc'
quietly csql, close

print_summary "csql parallel store"
global CTOOLS_TEST_COMPLETE "checks"
