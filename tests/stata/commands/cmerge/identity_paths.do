* preserve_order(1) with threads(4): the merged result equals merge's in master
* order, and a fault after the plugin wrote (post) or after keep() leaves the
* master exactly as it was
do "tests/stata/lib/validate_setup.do"
tempfile usingdata master expected
clear
set obs 60
gen long key=_n
gen double shared=key*2
gen double added=key/3
sort key
save `usingdata'
foreach relation in "1:1" "m:1" {
    clear
    set obs 1000
    gen long id=_n
    gen long key=mod(_n*37,1000)+1
    if "`relation'"=="m:1" replace key=mod(_n*37,100)+1
    gen double shared=cond(mod(id,3),id/7,.a)
    gen str20 payload="row"+string(id)
    sort id
    label var payload "Original label"
    char payload[test] "Original characteristic"
    save `master', replace
    foreach opt in "" "update" "update replace" "keep(match)" "update keep(match master)" {
        local name "preserve_order(1) `relation' [`opt'] matches merge and keeps metadata"
        capture noisily {
            use `master', clear
            quietly merge `relation' key using `usingdata', `opt' noreport
            sort id
            save `expected', replace
            use `master', clear
            quietly cmerge `relation' key using `usingdata', `opt' preserve_order(1) threads(4) noreport
            if "`opt'"=="" assert scalar(_cmerge_same_order)==1
            cf _all using `expected', all
            assert "`: variable label payload'"=="Original label"
            assert "`: char payload[test]'"=="Original characteristic"
        }
        if _rc test_fail "`name'" "r(`=_rc')"
        else test_pass "`name'"
    }
    foreach fault in post keep {
        foreach opt in "" "update replace" "keep(match)" {
            local name "preserve_order(1) `relation' fault `fault' [`opt'] leaves the master as it was"
            capture noisily {
                use `master', clear
                global CTOOLS_cmerge_fault `fault'
                capture cmerge `relation' key using `usingdata', `opt' preserve_order(1) threads(4) noreport
                local rc=_rc
                global CTOOLS_cmerge_fault
                assert `rc'==1
                cf _all using `master', all
                assert "`: sortedby'"=="id"
                assert "`: variable label payload'"=="Original label"
                assert "`: char payload[test]'"=="Original characteristic"
            }
            if _rc test_fail "`name'" "r(`=_rc')"
            else test_pass "`name'"
        }
    }
}
print_summary "cmerge identity paths"
global CTOOLS_TEST_COMPLETE "checks"
