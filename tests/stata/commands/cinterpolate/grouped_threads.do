/* cinterpolate by() groups (radix sort and aliased keys, extended missing
   group values) at several thread counts: ipolate's values, data in order. */
do tests/stata/lib/validate_setup.do
quietly {
clear
set seed 43211
set obs 70001
gen long id=_n
gen double x=floor(runiform()*100)
gen double y=rnormal()
replace y=. if runiform()<.6
gen double g=floor(runiform()*100)
replace g=.a if mod(_n,97)==0
replace g=.z if mod(_n,101)==0
foreach groups in "g" "x" "y" "x y" {
    sort id
    ipolate y x, gen(ref) by(`groups') epolate
    sort id
    foreach threads in 1 4 12 {
        cinterpolate y x, gen(got) by(`groups') epolate threads(`threads')
        capture assert id==_n
        if _rc test_fail "radix/alias by(`groups') threads(`threads')" "rows reordered"
        else assert_var_equal got ref $DEFAULT_SIGFIGS "radix/alias by(`groups') threads(`threads')"
        drop got
    }
    drop ref
}
}
print_summary "cinterpolate grouped threads"
global CTOOLS_TEST_COMPLETE "checks"
