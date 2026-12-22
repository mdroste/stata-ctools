* matchit extensions: user Mata callbacks and complete long strL values.
do tests/stata/lib/validate_setup.do
clear
input str8 a str8 b
"abcd" "abcd"
"abcd" "abef"
"abcd" "wxyz"
end
quietly matchit a b, gen(warmup)
drop warmup
mata:
function simf_cttest(string scalar s) {
    transmorphic scalar a
    real scalar i
    string scalar key
    a = asarray_create()
    for (i=1; i<strlen(s); i++) {
        key = substr(s,i,2)
        asarray(a,key,asarray_contains(a,key) ? asarray(a,key)+1 : 1)
    }
    return(a)
}
real scalar score_cttest(real scalar n, real scalar d1, real scalar d2) {
    return(d1+d2>0 ? 2*n/(d1+d2) : 0)
}
real scalar weight_cttest(real scalar n) {
    return(1/(1+n))
}
end
capture noisily {
    foreach opts in "sim(cttest)" "score(cttest)" "weights(cttest)" "sim(cttest) score(cttest) weights(cttest)" {
        quietly matchit a b, gen(ref) `opts'
        quietly cfuzzyjoin match a b, gen(actual) `opts' threads(2)
        assert actual == ref
        drop ref actual
    }
    capture matchit a b, gen(ref) score(no_such_callback)
    local rc = _rc
    capture cfuzzyjoin match a b, gen(actual) score(no_such_callback)
    assert _rc == `rc' & `rc'
}
if _rc test_fail "Mata similarity, weight and scoring callbacks and missing-function errors" "r(`=_rc')"
else test_pass "Mata similarity, weight and scoring callbacks and missing-function errors"

clear
set obs 3
gen strL a = "a" * 2050
gen strL b = cond(_n==1,a,cond(_n==2,"b" * 2050,"a" * 2049 + "z"))
capture noisily {
    foreach opts in "" "sim(token)" "sim(ngram,3) score(simple)" {
        quietly matchit a b, gen(ref) `opts'
        quietly cfuzzyjoin match a b, gen(actual) `opts'
        assert reldif(actual,ref) < 1e-14
        drop ref actual
    }
}
if _rc test_fail "column matching reads complete strL strings beyond 2045 bytes" "r(`=_rc')"
else test_pass "column matching reads complete strL strings beyond 2045 bytes"

tempfile master using expected
gen long id = _n
save `master'
keep id b
rename id uid
rename b text
save `using'
foreach opts in "" "sim(cttest) score(cttest) weights(cttest)" {
    use `master', clear
    quietly matchit id a using `using', idu(uid) txtu(text) threshold(0) `opts'
    sort id uid
    save `expected', replace
    use `master', clear
    quietly cfuzzyjoin match id a using `using', idu(uid) txtu(text) threshold(0) `opts'
    sort id uid
    cf _all using `expected', all
}
test_pass "long strings and custom callbacks in joins retain complete result text"
* the documented quoted tokenwrap form runs compiled, never through matchit
capture program drop matchit
program matchit
    global CFJ_TEST_DELEGATED 1
    exit 199
end
global CFJ_TEST_DELEGATED
capture noisily {
    clear
    input str12 a str12 b
    "john smith" "jon smyth"
    "mary jones" "marie jonas"
    end
    foreach f in soundex nysiis_fk {
        quietly cfuzzyjoin match a b, gen(q_`f') sim(tokenwrap, "`f'")
        quietly cfuzzyjoin match a b, gen(u_`f') sim(tokenwrap, `f')
        assert q_`f' == u_`f' & !missing(q_`f')
    }
    assert "$CFJ_TEST_DELEGATED" == ""
}
local rc = _rc
capture program drop matchit
global CFJ_TEST_DELEGATED
if `rc' test_fail "quoted tokenwrap form uses the compiled method" "r(`rc')"
else test_pass "quoted tokenwrap form uses the compiled method"
print_summary "cfuzzyjoin extensions"
global CTOOLS_TEST_COMPLETE "checks"
