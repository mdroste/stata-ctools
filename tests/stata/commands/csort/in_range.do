* csort refuses if, sorts in ranges as sort does, and gives sort's stable
* order with every algorithm and with the stream path
do tests/stata/lib/validate_setup.do
set seed 516083
program p2_sort
    clear
    set obs 600
    gen id = _n
    gen key = mod(600-_n,17)
    gen double nonkey = _n^2
    gen str20 text = "row"+string(_n)
    capture csort key if id<=2
    assert _rc == 101
    assert id == _n & nonkey == _n^2
    tempfile source expected in_expected
    save `source'
    * in ranges are sorted as sort sorts them (SORT-01)
    sort key in 1/5, stable
    gen rank = _n
    save `in_expected'
    use `source', clear
    csort key in 1/5
    gen rank = _n
    cf _all using `in_expected'
    use `source', clear
    sort key, stable
    gen rank = _n
    save `expected'
    foreach algorithm in auto lsd msd merge timsort sample counting ips4o {
        use `source', clear
        csort key, algorithm(`algorithm') nosortedby
        gen rank = _n
        cf _all using `expected'
    }
    use `source', clear
    csort key, stream(1) nosortedby
    gen rank = _n
    cf _all using `expected'
end

capture noisily p2_sort
if _rc test_fail "A18-A29: sort" "r(`=_rc')"
else test_pass "A18-A29: sort"
print_summary "in_range"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
