* Duplicate keys where the merge type forbids them: cmerge fails with merge's
* r(459) and leaves the master exactly as merge does (values and metadata)
do tests/stata/lib/validate_setup.do
capture noisily {
    tempfile using_data
    foreach relation in 1:1 m:1 1:m {
        foreach side in master using {
            if ("`relation'" == "m:1" & "`side'" == "master") | ("`relation'" == "1:m" & "`side'" == "using") continue
            clear
            set obs 3
            gen double id = _n
            if "`side'" == "using" replace id = 99 in 2/3
            gen str8 us = "using"
            save `using_data', replace
            clear
            set obs 3
            gen double id = _n
            if "`side'" == "master" replace id = 99 in 2/3
            gen long row = _n
            quietly datasignature
            local before "`r(datasignature)'"
            merge_vs_cmerge `relation' id using `using_data'
            assert `cm_rc' == 459
            quietly datasignature
            assert "`r(datasignature)'" == "`before'"
        }
    }
    * Missing string keys obey the same cardinality contract.
    clear
    set obs 2
    gen str5 key = ""
    gen row = _n
    save `using_data', replace
    merge_vs_cmerge 1:1 key using `using_data'
    assert `cm_rc' == 459
    assert _N == 2 & row == _n
}
if _rc test_fail "S01 merge cardinality and rollback" "r(`=_rc')"
else test_pass "S01 merge cardinality and rollback"
print_summary "rollback"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
