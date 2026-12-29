* Scramble score groups while preserving observation order within ties.
* Skipping the sort on ordered input must preserve all five donor IDs.
do tests/stata/lib/validate_setup.do
capture noisily {
    clear
    set obs 40000
    generate long id = _n
    generate byte d = mod(id, 2)
    generate double p = ceil(id/8)/5001
    generate double y = id + d
    generate int block = mod(73*ceil(id/8), 5000)
    tempfile want
    preserve
    quietly cpsmatch d, pscore(p) outcome(y) neighbor(5) ate threads(4)
    quietly save `want'
    restore
    sort block id
    quietly cpsmatch d, pscore(p) outcome(y) neighbor(5) ate threads(1)
    sort id
    cf _all using `want'
}
if _rc test_fail "already ordered scores with ties" "r(`=_rc')"
else test_pass "already ordered scores with ties"
print_summary "cpsmatch score order"
global CTOOLS_TEST_COMPLETE "checks"
