* Staged conversion: column order, characteristics and excluded rows survive
* publication when several original columns are removed together.
do "tests/stata/lib/validate_setup.do"

foreach cmd in cdestring cencode cdecode {
    foreach mode in generate replace {
        clear
        set obs 120
        generate long id = _n
        if "`cmd'" == "cdecode" {
            generate byte a = mod(id, 3) + 1
            generate byte b = mod(id + 1, 3) + 1
            label define categories 1 "1" 2 "2" 3 "3"
            label values a b categories
        }
        else {
            generate str1 a = string(mod(id, 3) + 1)
            generate str1 b = string(mod(id + 1, 3) + 1)
        }
        generate double keep = id / 7
        order id a keep b
        sort id
        char a[user] "first characteristic"
        char b[user] "second characteristic"
        label variable a "first source"
        label variable b "second source"
        local opt "generate(bb aa)"
        if "`mode'" == "replace" local opt "replace"
        * Reverse the inputs, including one at the end and one in the middle.
        capture noisily {
            `cmd' b a if mod(id, 2) in 9/110, `opt'
            local x = cond("`mode'" == "replace", "a", "aa")
            local y = cond("`mode'" == "replace", "b", "bb")
            assert id == _n & keep == id / 7
            assert missing(`x') & missing(`y') if !mod(id, 2) | id < 9 | id > 110
            if "`cmd'" == "cdecode" {
                assert `x' == string(mod(id, 3) + 1) if mod(id, 2) & inrange(id, 9, 110)
                assert `y' == string(mod(id + 1, 3) + 1) if mod(id, 2) & inrange(id, 9, 110)
            }
            else {
                assert `x' == mod(id, 3) + 1 if mod(id, 2) & inrange(id, 9, 110)
                assert `y' == mod(id + 1, 3) + 1 if mod(id, 2) & inrange(id, 9, 110)
                * destring stores the values 1-3 as byte
                if "`cmd'" == "cdestring" assert "`: type `x''`: type `y''" == "bytebyte"
            }
            assert "`: variable label `x''" == "first source"
            assert "`: variable label `y''" == "second source"
            assert "`: sortedby'" == "id"
            unab actual : _all
            if "`mode'" == "replace" {
                assert "`actual'" == "id a keep b"
                assert "`: char a[user]'" == "first characteristic"
                assert "`: char b[user]'" == "second characteristic"
            }
            else if "`cmd'" == "cdestring" assert "`actual'" == "id a aa keep b bb"
            else assert "`actual'" == "id a keep b bb aa"
        }
        if _rc test_fail "`cmd' `mode': staged columns, sample and metadata" "r(`=_rc')"
        else test_pass "`cmd' `mode': staged columns, sample and metadata"
    }
    * Repeated replacement inputs retain the previous sequential behavior.
    clear
    set obs 5
    if "`cmd'" == "cdecode" {
        generate byte x = 1
        label define one 1 "1"
        label values x one
    }
    else generate str1 x = "1"
    char x[user] "retained"
    capture noisily {
        `cmd' x x, replace
        if "`cmd'" == "cdecode" assert x == "1"
        else assert x == 1
        assert "`: char x[user]'" == "retained"
        unab actual : _all
        assert "`actual'" == "x"
    }
    if _rc test_fail "`cmd': repeated replacement source" "r(`=_rc')"
    else test_pass "`cmd': repeated replacement source"
}

print_summary "string conversion publication"
global CTOOLS_TEST_COMPLETE "checks"
