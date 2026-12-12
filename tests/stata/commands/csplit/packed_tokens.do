/* csplit on long strings with many tokens and multi-byte parse strings, with
   and without trimming and limit(), at several thread counts: split's
   variables and values. */
do tests/stata/lib/validate_setup.do
quietly {
clear
set obs 40001
gen str2045 s=cond(mod(_n,3)==0, 150*"a::東京: "+" end  ", "  :aa::|--z;::end  ")
foreach trim in "" "notrim" {
    foreach limit in 1 5 200 {
        split s if mod(_n,7), gen(ref) parse("::" ":" "|" "--" ";" "東京") `trim' limit(`limit')
        local k=r(k_new)
        foreach threads in 1 4 12 {
            csplit s if mod(_n,7), gen(got) parse("::" ":" "|" "--" ";" "東京") `trim' limit(`limit') threads(`threads')
            local k_got=r(k_new)
            capture {
                assert `k_got'==`k'
                forvalues j=1/`k' {
                    assert got`j'==ref`j' & "`: type got`j''"=="`: type ref`j''"
                }
            }
            if _rc test_fail "packed tokens `trim' limit(`limit') threads(`threads')" "r(k_new)=`k_got' vs split's `k', or values/types differ"
            else test_pass "packed tokens `trim' limit(`limit') threads(`threads')"
            drop got*
        }
        drop ref*
    }
}
}
print_summary "csplit packed tokens"
global CTOOLS_TEST_COMPLETE "checks"
