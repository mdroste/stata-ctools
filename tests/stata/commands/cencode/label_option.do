do "tests/stata/lib/validate_setup.do"
* label() naming a label with negative values already defined, and noextend
* with a label that does not exist
input str3 s
"Yes"
"No"
end
label define yn -9 "Refused" -8 "Unknown"
label define yn2 -9 "Refused" -8 "Unknown"
encode s, gen(expected) label(yn)
capture noisily {
    cencode s, gen(actual) label(yn2)
    assert actual==expected
    mata: st_local("same", strofreal(_asd_same_vl("yn", "yn2")))
    assert `same'
}
if _rc test_fail "label() with negative values already defined matches encode" "r(`=_rc')"
else test_pass "label() with negative values already defined matches encode"
capture encode s, gen(bad) label(nonexistent) noextend
local rc_native = _rc
capture cencode s, gen(bad) label(nonexistent) noextend
if _rc==459 & `rc_native'==459 test_pass "noextend with a label that does not exist: r(459)"
else test_fail "noextend with a label that does not exist: r(459)" "encode r(`rc_native'), cencode r(`=_rc')"
print_summary "cencode label option"
global CTOOLS_TEST_COMPLETE "checks"
