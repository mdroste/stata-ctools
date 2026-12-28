* Separate serial test plugin: publication_fault.h in cdestring_impl.c only.
local enabled : environment CTOOLS_TEST_PUBLICATION_PLUGIN
assert "`enabled'" == "1"
do "tests/stata/lib/validate_setup.do"
clear
set obs 40
gen str8 source = string(_n)
gen str8 second = string(2*_n)
label var source "original source"
label data "destring publication fixture"
tempfile original
save `original'
scalar __ctools_test_macro_after = 0
scalar __ctools_test_store_after = 0
foreach mode in generate replace empty {
    foreach kind in scalar macro {
        local last = cond("`kind'"=="scalar",14,5)
        forvalues checkpoint = 1/`=`last'+1' {
            quietly use `original', clear
            scalar __ctools_test_macro_after = 0
            scalar __ctools_test_scalar_after = 0
            scalar __ctools_test_`kind'_after = `checkpoint'
            if "`mode'"=="generate" capture noisily cdestring source second, generate(a b)
            else if "`mode'"=="replace" capture noisily cdestring source second, replace
            else capture noisily cdestring source if 0, generate(a) verbose
            local rc = _rc
            if `checkpoint' > `last' {
                assert !`rc' & scalar(__ctools_test_`kind'_after)==1
                if "`mode'"=="generate" assert a==_n & b==2*_n
                else if "`mode'"=="replace" assert source==_n & second==2*_n
                else assert missing(a)
                test_pass "destring `mode' recovers after `last' `kind' writes"
                continue
            }
            * The first macro acknowledges the ignore string at parse time.
            assert `rc' == cond("`kind'"=="macro" & `checkpoint'==1,198,459)
            assert scalar(__ctools_test_`kind'_after)==0
            cf _all using `original', all
            confirm new variable a b
            assert "`: type source'"=="str8" & "`: type second'"=="str8"
            assert "`: variable label source'"=="original source"
            assert "`: data label'"=="destring publication fixture"
            test_pass "destring `mode' `kind' failure `checkpoint' leaves originals"
        }
    }
}
scalar __ctools_test_macro_after = 0
scalar __ctools_test_scalar_after = 0
use `original', clear
cdestring source second, generate(a b)
assert a==_n & b==2*_n
test_pass "destring recovers after publication failures"
print_summary "destring publication rollback"
