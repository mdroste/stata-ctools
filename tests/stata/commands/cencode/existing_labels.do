/* Targeted regression tests for audit findings A01--A17. Run from the root. */
do tests/stata/lib/validate_setup.do
set seed 530467
program p1_labels
    clear
    set obs 3
    gen str1 s = char(64+_n)
    label define existing 10 "A" 20 "B" 30 "unused"
    label copy existing existing_s
    gen other = 30
    label values other existing
    * encode extends a copy; cencode the original: both must end the same
    encode s, gen(expected) label(existing_s)
    cencode s, gen(actual) label(existing)
    assert actual == expected
    mata: st_local("same", strofreal(_asd_same_vl("existing", "existing_s")))
    assert `same'
    local unused : label existing 30
    assert "`unused'" == "unused"
    cencode s, gen(again) label(existing)
    assert again == actual
    gen str1 s2 = s
    cencode s s2, gen(multi1 multi2) label(existing)
    assert multi1 == expected & multi2 == expected
end

capture noisily p1_labels
if _rc test_fail "P1 labels" "r(`=_rc')"
else test_pass "P1 labels"
print_summary "existing_labels"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
