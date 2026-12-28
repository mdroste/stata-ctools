do tests/stata/lib/validate_setup.do
clear
quietly set obs 30000
gen long id=_n
foreach legacy in 0 1 {
    if `legacy' {
        version 8: set seed 23
    }
    foreach expr in "rnormal()" "2+rnormal(1,2)" "id if rnormal()>0" {
        capture noisily {
            set seed 13
            gen double ref = `expr'
            local state = c(rngstate)
            foreach option in "" "exact" {
                set seed 13
                cgenerate double actual = `expr', `option'
                assert actual==ref & c(rngstate)=="`state'"
                drop actual
            }
            drop ref
        }
        if _rc test_fail "`expr' legacy seed `legacy'" "r(`=_rc')"
        else test_pass "`expr' legacy seed `legacy'"
    }
}
print_summary "versioned normal draws"
global CTOOLS_TEST_COMPLETE "checks"
