do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csql_helpers.do"
csql_ready csql_safe_outputs

* Read the actual files with Stata, independently of csql.
capture program drop _csql_check_partitions
program define _csql_check_partitions
    args folder n
    local parts : dir "`folder'" dirs "*"
    assert `: word count `parts'' == `n'
    clear
    foreach part of local parts {
        append using "`folder'/`part'/data_0.dta"
    }
    sort id
    assert _N == `n' & id == _n
end

capture noisily {
    clear
    set obs 100
    gen id = _n
    gen x = id
    quietly summarize x
    csql if x < r(mean) in 11/80, query("SELECT _n, -1 AS x FROM stata_n") replace
    assert r(N) == 40
    assert x == cond(inrange(id, 11, 50), -1, id)
    quietly summarize id
    csql if id > r(mean), query("SELECT _n, id+1 AS y FROM stata_n") generate
    assert r(N) == 50
    assert y == cond(id > 50, id+1, .)
    quietly summarize id
    csql if id < r(mean), query("SELECT sum(id) AS selected FROM stata")
    assert r(selected) == 1275
}
_csql_ok "if expressions retain the caller's r() for queries and writes" `=_rc'

foreach storage in byte int long float double {
    capture noisily {
        clear
        set obs 5
        gen `storage' dt = _n
        format dt %tc
        csql in 2/4, query("SELECT _n, CASE WHEN _n!=3 THEN DATE '2025-01-01' END AS dt FROM stata_n") replace
        assert "`: type dt'" == "double"
        assert "`: format dt'" == "%tc"
        assert dt == cond(inlist(_n,2,4), tc(01jan2025 00:00:00), cond(_n==3,.,_n))
        csql in 1, query("SELECT _n, DATE '2025-01-01' AS dt FROM stata_n") replace
        assert dt[1] == tc(01jan2025 00:00:00)
    }
    _csql_ok "DATE stores milliseconds in `storage' %tc destinations" `=_rc'
}

tempfile base
local dir "`base'_sql"
mkdir "`dir'"
foreach expansion in OTHER "" {
    global csql_test_grp "`expansion'"
    capture noisily {
        local literal "`dir'/file_\$csql_test_grp"
        local sentinel "`dir'/file_`expansion'"
        csql, query("SELECT -1 AS y") saving("`sentinel'.dta", replace)
        csql, query("SELECT 99 AS y") saving("`dir'/file_\$csql_test_grp.dta", replace)
        local saved = r(saving)
        assert "`macval(saved)'" == "`macval(literal)'.dta"
        use "`sentinel'.dta", clear
        assert y == -1 & _N == 1
        use "`macval(literal)'.dta", clear
        assert y == 99 & _N == 1
        csql using "`dir'/file_\$csql_test_grp.dta", query("SELECT y FROM data")
        assert r(y) == 99
        tempname fh
        file open `fh' using "`sentinel'.sql", write replace
        file write `fh' "SELECT -1 AS y"
        file close `fh'
        file open `fh' using "`macval(literal)'.sql", write replace
        file write `fh' "SELECT 99 AS y"
        file close `fh'
        csql, file("`dir'/file_\$csql_test_grp.sql")
        assert r(y) == 99
    }
    _csql_ok "literal dollars in saving(), using and file() with expansion `expansion'" `=_rc'
    capture macro drop csql_test_grp
}

capture noisily {
    foreach option in "" replace {
        csql, query("SELECT 'null' AS g, 1 AS id UNION ALL SELECT NULL, 2 UNION ALL SELECT 'NULL', 3") ///
            saving("`dir'/mix.dta", partition(g) `option')
        assert r(N) == 3
        _csql_check_partitions "`dir'/mix" 3
    }
    capture csql, query("SELECT 'null' AS g, 7 AS id UNION ALL SELECT 'abc'||chr(0)||'def', 8") ///
        saving("`dir'/mix.dta", partition(g) replace)
    assert _rc == 198
    _csql_check_partitions "`dir'/mix" 3
}
_csql_ok "distinct partition paths and rejection before publication of a zero byte" `=_rc'

capture noisily {
    mkdir "`dir'/archive"
    csql, query("SELECT 'one' AS g, 1 AS id") saving("`dir'/archive.dta", partition(g))
    capture csql, query("SELECT 'two' AS g, 2 AS id") saving("`dir'/archive.dta", partition(g))
    assert _rc == 602
    _csql_check_partitions "`dir'/archive" 1
    csql, query("SELECT 'two' AS g, 2 AS id") saving("`dir'/archive.dta", partition(g) replace)
    _csql_check_partitions "`dir'/archive" 2
    mkdir "`dir'/other"
    save "`dir'/other/unrelated.dta"
    capture csql, query("SELECT 'one' AS g, 1 AS id") saving("`dir'/other.dta", partition(g))
    assert _rc == 602
    cf _all using "`dir'/other/unrelated.dta"
    assert !direxists("`dir'/other/g=one")
}
_csql_ok "partitioned saves require a new or empty directory unless replace is set" `=_rc'

quietly csql, close
print_summary "csql selection and output destinations"
global CTOOLS_TEST_COMPLETE "checks"
