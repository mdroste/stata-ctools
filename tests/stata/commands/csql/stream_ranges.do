do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csql_helpers.do"
csql_ready csql_stream_ranges

clear
set obs 20000
gen long id = _n
gen str8 s = "a" + string(id)
gen strL big = "z" * mod(id, 300) + s
gen byte unused = 1
foreach qual in "" "if mod(id, 3) == 1" {
    csql id s big `qual' in -9000/l, ///
        query("SELECT a._n, a.id AS v, a.s AS txt, b.big AS payload FROM stata_n a JOIN stata_n b ON a._n=b._n") generate
    gen byte wanted = id > 11000
    if "`qual'" != "" replace wanted = wanted & mod(id, 3) == 1
    quietly count if cond(wanted, v != id | txt != s | payload != big, !missing(v) | txt != "" | payload != "")
    _csql_ok "absolute observations in repeated scans `qual' in -9000/l" `=r(N)' "`r(N)' differ"
    drop wanted v txt payload
}
quietly csql, close

print_summary "csql absolute observations in ranges"
global CTOOLS_TEST_COMPLETE "checks"
