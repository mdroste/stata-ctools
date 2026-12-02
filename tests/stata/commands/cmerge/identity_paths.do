do tests/stata/lib/validate_setup.do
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
    foreach fault in post keep {
        foreach opt in "" "update replace" "keep(match)" {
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
    }
}
global CTOOLS_TEST_COMPLETE "asserts"
