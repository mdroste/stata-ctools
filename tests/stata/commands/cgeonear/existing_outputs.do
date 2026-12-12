* geonear keeps overlapping master columns when merging wide results.
do tests/stata/lib/validate_setup.do
tempfile base neighbors expected
clear
input long nid double(lat lon)
10 0 0
20 1 1
30 2 2
end
save `neighbors'
clear
input long id double(lat lon)
3 0.2 0.1
1 1.1 1.2
2 1.9 2.1
end
save `base'
local bad
foreach near in 1 2 {
    foreach overlap in id distance both {
        use `base', clear
        local j = cond(`near'==1,"","1")
        if inlist("`overlap'","id","both") {
            gen str7 nid`j' = "keep" + string(id)
            label var nid`j' "Master identifier"
        }
        if inlist("`overlap'","distance","both") {
            gen int km_to_nid`j' = -id
            format km_to_nid`j' %10.2f
            label var km_to_nid`j' "Master distance"
        }
        preserve
        geonear id lat lon using `neighbors', n(nid lat lon) near(`near')
        save `expected', replace
        restore
        capture noisily {
            cgeonear id lat lon using `neighbors', n(nid lat lon) near(`near')
            cf _all using `expected', all
            local k = c(k)
            describe using `expected'
            assert r(k) == `k' & r(N) == _N
            * geonear's own: the master's columns keep their type, label
            * and format
            if inlist("`overlap'","id","both") {
                assert "`: type nid`j''" == "str7"
                assert "`: variable label nid`j''" == "Master identifier"
            }
            if inlist("`overlap'","distance","both") {
                assert "`: type km_to_nid`j''" == "int"
                assert "`: format km_to_nid`j''" == "%10.2f"
            }
        }
        if _rc local bad `bad' near(`near')/`overlap'
    }
}
if "`bad'" == "" test_pass "wide results preserve existing master values and metadata"
else test_fail "wide results preserve existing master values and metadata" "differ from geonear: `bad'"
use `base', clear
tostring id, replace
recast strL id
capture geonear id lat lon using `neighbors', n(nid lat lon)
local reference = _rc
capture cgeonear id lat lon using `neighbors', n(nid lat lon)
if _rc == `reference' & _rc test_pass "strL base identifier error agrees with geonear"
else test_fail "strL base identifier error agrees with geonear" "cgeonear r(`=_rc'), geonear r(`reference')"
print_summary "cgeonear existing outputs"
global CTOOLS_TEST_COMPLETE "checks"
