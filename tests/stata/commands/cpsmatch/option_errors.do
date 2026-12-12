* cpsmatch's invalid matching options against psmatch2's: the same return
* code, and the same results when psmatch2 accepts the option.
do "tests/stata/lib/validate_setup.do"
version 16
* Reference treatment and option semantics, not assumptions about valid inputs.
* psmatch2 4.1.0 rejects neighbor(0) and neighbor(-1) with r(111) and an
* unknown kernel with r(198); it accepts bwidth(0) and a negative caliper.
local codes 111 111 0 0 198
local i 0
foreach options in "neighbor(0)" "neighbor(-1)" "kernel bwidth(0)" "caliper(-1)" "kerneltype(unknown)" {
    local ++i
    clear
    set obs 10
    gen t=mod(_n,2)
    gen p=_n/11
    gen y=_n
    capture quietly psmatch2 t, pscore(p) outcome(y) `options'
    local expected_rc=_rc
    scalar expected_att=r(att)
    scalar expected_seatt=r(seatt)
    foreach v in _weight _support _nn {
        capture drop ref`v'
        capture gen double ref`v' = `v'
    }
    capture drop _pscore _treated _support _weight _y _id _n1 _nn _pdif
    capture quietly cpsmatch t, pscore(p) outcome(y) `options'
    local rc=_rc
    local bad
    if `expected_rc' != `: word `i' of `codes'' local bad psmatch2 r(`expected_rc'), expected r(`: word `i' of `codes'')
    else if `rc' != `expected_rc' local bad rc `rc' vs `expected_rc'
    else if !`rc' {
        if !(r(att)==expected_att | reldif(r(att),expected_att)<1e-12) local bad att `=r(att)' vs `=expected_att'
        if !(r(seatt)==expected_seatt | reldif(r(seatt),expected_seatt)<1e-12) local bad `bad' seatt `=r(seatt)' vs `=expected_seatt'
        foreach v in _weight _support _nn {
            * psmatch2's kernel matching makes no _nn; cpsmatch's does
            * (documented in docs/commands/cpsmatch.md), so _nn is compared
            * where psmatch2 has it
            capture confirm variable ref`v'
            local has_ref = !_rc
            capture confirm variable `v'
            if `has_ref' & _rc local bad `bad' `v':missing
            else if !`has_ref' & "`v'" != "_nn" & !_rc local bad `bad' `v':not in psmatch2
            else if `has_ref' {
                quietly count if !(`v'==ref`v' | reldif(`v',ref`v')<1e-12)
                if r(N) local bad `bad' `v':`r(N)'
            }
        }
    }
    if "`bad'" != "" test_fail "cpsmatch `options': psmatch2's return code and ATT" "`bad'"
    else test_pass "cpsmatch `options': psmatch2's return code and ATT"
}
print_summary "cpsmatch_option_errors"
    global CTOOLS_TEST_COMPLETE "checks"
