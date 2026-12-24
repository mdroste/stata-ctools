* Recognized Java encodings without a platform converter use native import.
do tests/stata/lib/validate_setup.do
tempfile source expected
tempname f
local bad
foreach encoding in Big5-HKSCS x-EUC-TW x-ISCII91 ISO-2022-JP-2 {
    capture noisily {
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
    if _rc local bad `bad' `encoding'(r(`=_rc'))
}
if "`bad'" == "" test_pass "all audited converter gaps accept ASCII content and return native metadata"
else test_fail "all audited converter gaps accept ASCII content and return native metadata" "`bad'"

* Big5-HKSCS extension text (outside ordinary Big5); Japanese escape
* sequences exercise a stateful decoder, not just ASCII acceptance.
local bad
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
    capture noisily {
        import delimited using `source', clear encoding(`encoding') varnames(1) stringcols(_all)
        save `expected', replace
        cimport delimited using `source', clear encoding(`encoding') varnames(1) stringcols(_all)
        cf _all using `expected', all
        assert value != ""
    }
    if _rc local bad `bad' `fixture'(r(`=_rc'))
}
if "`bad'" == "" test_pass "non-ASCII and stateful text uses the complete native converter"
else test_fail "non-ASCII and stateful text uses the complete native converter" "`bad'"
save `expected', replace
capture cimport delimited using `source', clear encoding(not_a_charset)
local rc = _rc
capture cf _all using `expected', all
if `rc' == 198 & !_rc test_pass "unknown encoding still fails without changing existing data"
else test_fail "unknown encoding still fails without changing existing data" "r(`rc'), data changed: `=_rc != 0'"
* SPSS text with bytes that are not UTF-8: each reads as U+FFFD, in values
* (also the last character) and in variable labels
forvalues case = 1/3 {
    clear
    set obs 3
    gen s = "ok"
    gen x = _n
    if `case' == 1 replace s = "na" + char(239) + "ve" in 2
    if `case' < 3 replace s = "caf" + char(233) in 3
    else label variable x "caf`=char(233)' x"
    capture noisily {
        cexport spss using "temp/invalid_bytes.sav", replace
        import spss using "temp/invalid_bytes.sav", clear
        local want : variable label x
        save `expected', replace
        cimport spss using "temp/invalid_bytes.sav", clear
        assert `"`: variable label x'"' == `"`want'"'
        cf _all using `expected', all
    }
    if _rc test_fail "SPSS text with invalid bytes, case `case'" "r(`=_rc')"
    else test_pass "SPSS text with invalid bytes, case `case'"
}
capture erase "temp/invalid_bytes.sav"
print_summary "cimport encoding capability"
global CTOOLS_TEST_COMPLETE "checks"
