do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csql_helpers.do"
csql_ready csql_large_results

* Partial final vector and validity word. The extrema, NULL and nonfinite
* values occur in different chunks, including the last row.
capture noisily {
    clear
    local n 131137
    local q "SELECT i, i/8.0 AS x, i/16.0 AS z, CASE WHEN i=`n' THEN NULL ELSE i/2.0 END AS y,"
    local q "`q' CASE WHEN i=2049 THEN 'NaN'::DOUBLE WHEN i=65537 THEN 'Inf'::DOUBLE ELSE i/4.0 END AS d,"
    local q "`q' CASE WHEN i=`n' THEN '-Inf'::FLOAT ELSE i::FLOAT END AS f,"
    local q "`q' CASE WHEN i=65536 THEN -127 ELSE 100 END::TINYINT AS b,"
    local q "`q' CASE WHEN i=`n' THEN 32740 ELSE -32767 END::SMALLINT AS k,"
    local q "`q' CASE WHEN i=`n' THEN 2147483621 ELSE i END::INTEGER AS big,"
    local q "`q' i::DECIMAL(20,3) AS decval FROM range(1, `n'+1) r(i)"
    foreach threads in 1 4 {
        csql, query("`q'") clear threads(`threads')
        assert _N == `n' & i == _n & x == i/8 & z == i/16
        assert y == cond(i == `n', ., i/2)
        assert d == cond(inlist(i, 2049, 65537), ., i/4)
        assert f == cond(i == `n', ., i)
        assert b == cond(i == 65536, -127, 100) & k == cond(i == `n', 32740, -32767)
        assert big == cond(i == `n', 2147483621, i) & decval == i
        assert "`: type i' `: type b' `: type k' `: type big'" == "long byte int double"
        assert "`: type x' `: type f' `: type decval'" == "double float double"
    }
}
_csql_ok "large numeric results preserve storage boundaries, NULLs and nonfinite values" `=_rc'

* No conversions or temporary columns are needed in this group.
capture noisily {
    clear
    local cols "i::DOUBLE AS x0"
    forvalues j = 1/7 {
        local cols "`cols', i + `j'/16.0 AS x`j'"
    }
    csql, query("SELECT `cols' FROM range(1, 65540) r(i)") clear threads(4)
    assert _N == 65539 & x0 == _n
    forvalues j = 1/7 {
        assert x`j' == _n + `j'/16
    }
}
_csql_ok "all-double groups outlive the writer's last read" `=_rc'

capture noisily {
    clear
    set obs 65539
    gen long id = _n
    gen double x = id / 16
    gen str8 s = "s" + string(id)
    gen str32 payload = cond(mod(id, 31), "longer than twelve " + s, "")
    label variable x "fraction"
    tempfile saved
    local cols "x, s, id, payload, x * 2 AS y"
    csql, query("SELECT `cols', x AS a, x AS b, x AS c FROM stata") saving("`saved'.dta", replace) strl(12) threads(4)
    use "`saved'.dta", clear
    erase "`saved'.dta"
    assert _N == 65539 & id == _n & x == id/16 & y == id/8
    assert a == x & b == x & c == x
    assert s == "s" + string(id) & payload == cond(mod(id, 31), "longer than twelve " + s, "")
    assert "`: type payload'" == "strL" & "`: variable label x'" == "fraction"
    csql, query("SELECT `cols' FROM stata") clear strl(12) threads(4)
    assert _N == 65539 & id == _n & x == id/16 & y == id/8
    assert s == "s" + string(id) & payload == cond(mod(id, 31), "longer than twelve " + s, "")
}
_csql_ok "mixed numeric, str# and strL groups survive both writer passes" `=_rc'

* Check both ordered subsets and the general _n validation path.
capture noisily {
    clear
    set obs 65539
    gen long id = _n
    csql, query("SELECT id*2 AS y, _n FROM stata_n WHERE id%3<>0") generate threads(4)
    assert y == cond(mod(id, 3), id*2, .)
    csql, query("SELECT _n, -id AS y FROM stata_n ORDER BY _n DESC") replace threads(4)
    assert y == -id
    foreach bad in NULL 0 65540 65536 1 {
        capture csql, query("SELECT CASE WHEN id=65537 THEN `bad' ELSE _n END AS _n, id AS y FROM stata_n") replace threads(4)
        assert _rc == 459
        assert y == -id
    }
}
_csql_ok "observation order, cross-chunk duplicates and invalid _n before replace" `=_rc'
quietly csql, close

print_summary "csql large results"
global CTOOLS_TEST_COMPLETE "checks"
