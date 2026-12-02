* Recognized Java encodings without a platform converter use native import.
do tests/stata/lib/validate_setup.do
tempfile source expected
tempname f
foreach encoding in Big5-HKSCS x-EUC-TW x-ISCII91 ISO-2022-JP-2 {
    file open `f' using `source', write binary replace
    foreach byte in 118 97 108 117 101 10 104 101 108 108 111 10 {
        file write `f' %1bu (`byte')
    }
    file close `f'
    import delimited using `source', clear encoding(`encoding') varnames(1)
    local enc `"`r(encoding)'"'
    save `expected', replace
    cimport delimited using `source', clear encoding(`encoding') varnames(1) threads(2)
    assert `"`r(encoding)'"' == `"`enc'"'
    cf _all using `expected', all
}
test_pass "all audited converter gaps accept ASCII content and return native metadata"

* Big5-HKSCS extension text (outside ordinary Big5); Japanese escape
* sequences exercise a stateful decoder, not just ASCII acceptance.
foreach fixture in hkscs jp2 {
    local encoding = cond("`fixture'"=="hkscs","Big5-HKSCS","ISO-2022-JP-2")
    local bytes = cond("`fixture'"=="hkscs","250 64","27 36 66 36 34 27 40 66")
    file open `f' using `source', write binary replace
    foreach byte in 118 97 108 117 101 10 {
        file write `f' %1bu (`byte')
    }
    foreach byte of local bytes {
        file write `f' %1bu (`byte')
    }
    file write `f' %1bu (10)
    file close `f'
    import delimited using `source', clear encoding(`encoding') varnames(1) stringcols(_all)
    save `expected', replace
    cimport delimited using `source', clear encoding(`encoding') varnames(1) stringcols(_all)
    cf _all using `expected', all
    assert value != ""
}
test_pass "non-ASCII and stateful text uses the complete native converter"
save `expected', replace
capture cimport delimited using `source', clear encoding(not_a_charset)
assert _rc == 198
cf _all using `expected', all
test_pass "unknown encoding still fails without changing existing data"
print_summary "cimport encoding capability"
global CTOOLS_TEST_COMPLETE "checks"
