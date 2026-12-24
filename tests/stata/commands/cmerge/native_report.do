/* cmerge's table and results where Stata's merge does the work (strL variables,
   an empty dataset): the table counts what keep() kept, as merge's does, and
   nogenerate names no variable in it. r(keyvars) holds expanded names. */
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"

tempfile strl empty master
clear
input k1 k2 a
1 1 2
2 2 3
4 4 5
end
generate strL text = "t" + string(k1)
quietly save "`strl'"
quietly drop if 1
quietly save "`empty'", emptyok
clear
input k1 k2 b
1 1 2
3 3 3
4 4 9
end
quietly save "`master'"

foreach using in strl empty {
    foreach options in "" "nogenerate" "keep(match)" "keep(master match) nogenerate" "generate(g)" "update" "noreport" {
        noisily _ct_same_output "report, `using' using file [`options']" ///
            `"merge 1:1 k1 k2 using "``using''", `options'"' `"cmerge 1:1 k1 k2 using "``using''", `options'"'
    }
    quietly use "`master'", clear
    capture cmerge 1:1 k1-k2 using "``using''"
    if "`r(keyvars)'" == "k1 k2" test_pass "r(keyvars) expanded, `using' using file"
    else test_fail "r(keyvars) expanded, `using' using file" "`r(keyvars)'"
    quietly use "`master'", clear
}

print_summary "cmerge report of the native route"
global CTOOLS_TEST_COMPLETE "checks"
