* Small merges: duplicate keys that do not match the other side (and an
* empty other side), borrowed string keys with an empty key, and sorted
* inputs with using-only rows, shared columns and duplicate master groups,
* compared with merge.
do "tests/stata/lib/validate_setup.do"

* Duplicates that do not match the opposite side; empty-side bypasses.
foreach side in master using {
    foreach empty in 0 1 {
        foreach strings in 0 1 {
            clear
            set obs 3
            gen long k = cond(_n == 1,1,2)
            gen str12 payload = "duplicate"
            if `strings' tostring k, replace
            tempfile duplicate other
            save `duplicate'
            clear
            set obs 1
            gen long k = 99
            gen str12 other = "unique"
            if `strings' tostring k, replace
            if `empty' keep if 0
            save `other'
            if "`side'" == "master" {
                use `duplicate', clear
                capture cmerge 1:1 k using `other'
            }
            else {
                use `other', clear
                capture cmerge 1:1 k using `duplicate'
            }
            local name "cmerge 1:1 with duplicate `side' keys fails with r(459) (other side empty `empty', string keys `strings')"
            if _rc == 459 test_pass "`name'"
            else test_fail "`name'" "r(`=_rc')"
        }
    }
}
* Borrowed key strings, using-only keys, duplicates and shared payload.
clear
input str4 k double x str10 s
"b" 2 "bee"
"" 0 "empty"
"a" 1 "aye"
"b" 3 "bee2"
end
tempfile m u ref
save `m'
clear
input str4 k double z str10 t
"d" 4 "dee"
"a" 1 "aye"
"b" 2 "bee"
"" 0 "empty"
end
save `u'
capture noisily {
    use `m', clear
    merge m:1 k using `u'
    sort k x
    save `ref'
    use `m', clear
    cmerge m:1 k using `u'
    sort k x
    cf _all using `ref'
}
if _rc test_fail "cmerge m:1 string keys with an empty key and using-only keys matches merge" "r(`=_rc')"
else test_pass "cmerge m:1 string keys with an empty key and using-only keys matches merge"
* Sorted inputs with inserted using-only rows, shared columns, and duplicate
* master groups. Compare every value against merge; include both key types.
foreach strings in 0 1 {
    foreach sorted_master in 0 1 {
        foreach shared in 0 1 {
            clear
            set obs 3
            gen long k = cond(_n == 2, 1, 3)
            gen double x = cond(_n == 1, 30, cond(_n == 2, 10, .))
            gen str12 s = cond(_n == 1, "three", cond(_n == 2, "one", ""))
            if `strings' tostring k, replace
            if `sorted_master' sort k
            tempfile master using reference
            save `master'
            clear
            set obs 2
            gen long k = _n + 1
            gen double x = cond(_n == 1, 20, 33)
            gen str12 s = cond(_n == 1, "two", "using3")
            gen double z = 100 * k
            if !`shared' drop x s
            if `strings' tostring k, replace
            sort k
            save `using'
            foreach opts in "" "update" "update replace" {
                capture noisily {
                    use `master', clear
                    local genopt ""
                    if "`opts'" != "" local genopt "nogenerate"
                    merge m:1 k using `using', `opts' `genopt'
                    sort k x s
                    save `reference', replace
                    use `master', clear
                    cmerge m:1 k using `using', `opts' `genopt'
                    sort k x s
                    cf _all using `reference'
                }
                local shown = cond("`opts'" == "", "no options", "`opts'")
                local name "cmerge m:1 with using-only rows matches merge (string keys `strings', sorted master `sorted_master', shared columns `shared', `shown')"
                if _rc test_fail "`name'" "r(`=_rc')"
                else test_pass "`name'"
            }
        }
    }
}
print_summary "cmerge duplicate keys and using-only rows"
global CTOOLS_TEST_COMPLETE "checks"
