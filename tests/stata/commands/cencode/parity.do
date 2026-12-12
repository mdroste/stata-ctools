* cencode against Stata's encode: options, data types and edge cases
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"

* _ce_vs_encode "name" source output ok ["if/in"] ["encode options"] [label]
* Passes when ok is true and output holds the codes and value-label entries
* encode gives source on the same rows. label names a copy of an existing
* label definition as it was before cencode ran; encode starts from it.
capture program drop _ce_vs_encode
program define _ce_vs_encode
    args name src out ok qual eopts from
    local why ""
    if !(`ok') local why "the check's own condition is false;"
    tempvar ref
    tempname reflab
    if "`from'" != "" label copy `from' `reflab'
    capture encode `src' `qual', generate(`ref') label(`reflab') `eopts'
    if _rc local why "`why' encode r(`=_rc');"
    else {
        capture assert `out' == `ref'
        if _rc local why "`why' codes differ from encode's;"
        local lab : value label `out'
        mata: st_local("same", strofreal(_asd_same_vl(st_local("lab"), st_local("reflab"))))
        if !`same' local why "`why' value label `lab' differs from encode's;"
    }
    capture drop `ref'
    capture label drop `reflab'
    if "`why'" == "" test_pass `"`name'"'
    else test_fail `"`name'"' "`why'"
end

quietly {

* SECTION 2: Basic functionality

* Test 2.4: Compare with encode
sysuse auto, clear
assert_same_encode make, testname("vs encode: auto make")

* Test 2.7: Single observation
clear
set obs 1
gen str20 name = "only_one"
capture drop name_code
cencode name, generate(name_code)
local ok = (name_code[1] == 1)
_ce_vs_encode "single observation" name name_code `ok'

* Test 2.8: Two observations
clear
set obs 2
gen str10 x = cond(_n == 1, "apple", "banana")
cencode x, generate(x_code)
local ok = (x_code[1] == 1 & x_code[2] == 2)
_ce_vs_encode "two observations alphabetical" x x_code `ok'

* Test 2.9: verbose option - verify correctness with verbose enabled
sysuse auto, clear
assert_same_encode make, testname("[syntax] verbose option") cencodeopts(verbose)

* Test 2.10: threads option - verify correctness with threads(2)
assert_same_encode make, testname("[syntax] threads(2) option") cencodeopts(threads(2))

* SECTION 3: Missing values

* Test 3.1: Empty strings become missing
clear
set obs 20
gen str20 name = "name" + string(_n)
replace name = "" in 1/5
cencode name, generate(name_code)
count if missing(name_code) & name == ""
local ok = (r(N) == 5)
_ce_vs_encode "empty strings become missing" name name_code `ok'

* Test 3.2: Non-empty strings encoded
clear
set obs 20
gen str20 name = "name" + string(_n)
replace name = "" in 1/5
cencode name, generate(name_code)
count if !missing(name_code) & name != ""
local ok = (r(N) == 15)
_ce_vs_encode "non-empty strings encoded" name name_code `ok'

* Test 3.3: All empty strings
clear
set obs 10
gen str10 empty = ""
cencode empty, generate(empty_code)
count if missing(empty_code)
local ok = (r(N) == 10)
_ce_vs_encode "all empty strings -> all missing" empty empty_code `ok'

* Test 3.4: First observation empty
clear
set obs 10
gen str20 name = "name" + string(_n)
replace name = "" in 1
cencode name, generate(name_code)
local pass = missing(name_code[1]) & !missing(name_code[2])
local ok = (`pass')
_ce_vs_encode "first observation empty" name name_code `ok'

* Test 3.5: Last observation empty
clear
set obs 10
gen str20 name = "name" + string(_n)
replace name = "" in 10
cencode name, generate(name_code)
local pass = missing(name_code[10]) & !missing(name_code[9])
local ok = (`pass')
_ce_vs_encode "last observation empty" name name_code `ok'

* Test 3.6: Alternating empty/non-empty
clear
set obs 20
gen str20 name = cond(mod(_n, 2) == 0, "even", "")
cencode name, generate(name_code)
count if missing(name_code)
local ok = (r(N) == 10)
_ce_vs_encode "alternating empty/non-empty" name name_code `ok'

* Test 3.7: 90% empty strings
clear
set obs 100
gen str20 name = cond(_n <= 10, "name" + string(_n), "")
cencode name, generate(name_code)
count if missing(name_code)
local ok = (r(N) == 90)
_ce_vs_encode "90% empty strings" name name_code `ok'

* Test 3.8: Only one non-empty
clear
set obs 100
gen str20 name = ""
replace name = "singleton" in 50
cencode name, generate(name_code)
local pass = (name_code[50] == 1) & missing(name_code[1])
local ok = (`pass')
_ce_vs_encode "only one non-empty" name name_code `ok'

* Test 3.9: Empty vs single space
clear
set obs 6
gen str10 name = ""
replace name = " " in 1/3
cencode name, generate(name_code)
count if !missing(name_code)
local ok = (r(N) == 3)
_ce_vs_encode "space treated as non-empty" name name_code `ok'

* Test 3.10: Compare missing handling with encode
clear
set obs 50
gen str20 name = cond(mod(_n, 3) == 0, "", "val" + string(_n))
assert_same_encode name, testname("vs encode: missing pattern")

* SECTION 4: Label options

* Test 4.1: Custom label name
sysuse auto, clear
capture label drop my_labels
cencode make, generate(make_code) label(my_labels)
capture label list my_labels
local ok = (_rc == 0)
_ce_vs_encode "custom label name" make make_code `ok'
drop make_code
capture label drop my_labels

* Test 4.2: Default label name
sysuse auto, clear
capture label drop make_encoded
cencode make, generate(make_encoded)
capture label list make_encoded
local ok = (_rc == 0)
_ce_vs_encode "default label name matches varname" make make_encoded `ok'
drop make_encoded
capture label drop make_encoded

* Test 4.3: Label attached to variable
sysuse auto, clear
capture label drop car_labels
cencode make, generate(make_code) label(car_labels)
local attached : value label make_code
local ok = ("`attached'" == "car_labels")
_ce_vs_encode "label attached to variable" make make_code `ok'
drop make_code
capture label drop car_labels

* Test 4.4: noextend must preserve codes in an existing label definition.
clear
set obs 3
gen str10 category = cond(_n == 2, "other", "known")
label define noextend_c 10 "known" 30 "other"
label copy noextend_c noextend_s
cencode category, generate(code_c) label(noextend_c) noextend
encode category, generate(code_s) label(noextend_s) noextend
count if code_c != code_s
local n_diff = r(N)
mata: st_local("same", strofreal(_asd_same_vl("noextend_c", "noextend_s")))
if `n_diff' == 0 & `same' & code_c[1] == 10 & code_c[2] == 30 & code_c[3] == 10 test_pass "noextend preserves existing codes"
else test_fail "noextend option" "codes differ from encode with an existing label"

* Unknown strings must produce the same rejection as encode.
replace category = "unknown" in 3
drop code_c code_s
capture encode category, generate(code_s) label(noextend_s) noextend
local native_rc = _rc
capture cencode category, generate(code_c) label(noextend_c) noextend
local ctools_rc = _rc
if `native_rc' == 459 & `ctools_rc' == `native_rc' test_pass "noextend rejects unknown strings"
else test_fail "noextend rejects unknown strings" "encode rc=`native_rc', cencode rc=`ctools_rc'"

* Test 4.5: Reuse the SAME label definition across two encoding calls.
clear
set obs 10
gen str10 var_a = "cat" + string(mod(_n, 3))
gen str10 var_b = "cat" + string(mod(_n, 3) + 1)
cencode var_a, generate(a_c) label(shared_c)
encode var_a, generate(a_s) label(shared_s)
cencode var_b, generate(b_c) label(shared_c)
encode var_b, generate(b_s) label(shared_s)
count if a_c != a_s | b_c != b_s
local n_diff = r(N)
mata: st_local("same", strofreal(_asd_same_vl("shared_c", "shared_s")))
if `n_diff' == 0 & `same' test_pass "multiple vars reuse and extend the same label"
else test_fail "multiple vars same label" "`n_diff' codes differ from encode; same label `same'"

* Test 4.8: Long label name (32 chars)
clear
set obs 5
gen str10 x = "val" + string(_n)
capture label drop abcdefghijklmnopqrstuvwxyz123456
cencode x, generate(x_code) label(abcdefghijklmnopqrstuvwxyz123456)
local ok = ("`: value label x_code'" == "abcdefghijklmnopqrstuvwxyz123456")
_ce_vs_encode "long label name (32 chars)" x x_code `ok'

* Test 4.9: Label with underscore
clear
set obs 5
gen str10 x = "val" + string(_n)
assert_same_encode x, testname("label name with underscore") label(my_label_name)

* Test 4.10: Compare labels with encode
sysuse auto, clear
assert_same_encode make, testname("vs encode: labels") label(test_lbl)

* SECTION 5: if/in conditions

sysuse auto, clear

* Test 5.2: in range
cencode make in 1/20, generate(make_code)
count if !missing(make_code) in 1/20
local in_range = r(N)
count if missing(make_code) in 21/74
local out_range = r(N)
local ok = (`in_range' == 20 & `out_range' == 54)
_ce_vs_encode "in range" make make_code `ok' "in 1/20"
drop make_code
capture label drop make_code

* Test 5.3: Empty if result
cencode make if price > 100000, generate(make_code)
count if !missing(make_code)
local ok = (r(N) == 0)
_ce_vs_encode "empty if result" make make_code `ok' "if price > 100000"
drop make_code
capture label drop make_code

* Test 5.4: if matches all
cencode make if price > 0, generate(make_code)
count if !missing(make_code)
local ok = (r(N) == _N)
_ce_vs_encode "if matches all" make make_code `ok' "if price > 0"
drop make_code
capture label drop make_code

* Test 5.5: Compare if with encode
assert_same_encode make, testname("vs encode: if foreign") if2("foreign == 1")

* Test 5.7: Compare in with encode
assert_same_encode make, testname("vs encode: in 1/30") in2("1/30")

* Test 5.8: Single observation in
cencode make in 1/1, generate(make_code)
count if !missing(make_code)
local ok = (r(N) == 1)
_ce_vs_encode "single observation in" make make_code `ok' "in 1/1"
drop make_code
capture label drop make_code

* Test 5.9: if on another string var
clear
set obs 100
gen str10 category = "cat" + string(mod(_n, 5))
gen str10 group = cond(_n <= 50, "A", "B")
cencode category if group == "A", generate(cat_code)
count if !missing(cat_code)
local ok = (r(N) == 50)
_ce_vs_encode "if on string variable" category cat_code `ok' `"if group == "A""'

* Test 5.10: in from middle
sysuse auto, clear
cencode make in 30/50, generate(make_code)
count if !missing(make_code) in 30/50
local ok = (r(N) == 21)
_ce_vs_encode "in from middle" make make_code `ok' "in 30/50"
drop make_code
capture label drop make_code

* SECTION 6: Alphabetical ordering

* Test 6.2: Numbers sort before letters
clear
set obs 5
gen str10 x = ""
replace x = "Zebra" in 1
replace x = "Apple" in 2
replace x = "123" in 3
replace x = "banana" in 4
replace x = "99" in 5
cencode x, generate(x_code)
local lbl1 : label (x_code) 1
local ok = (substr("`lbl1'", 1, 1) >= "0" & substr("`lbl1'", 1, 1) <= "9")
_ce_vs_encode "numbers sort before letters" x x_code `ok'

* Test 6.3: Case sensitivity
clear
set obs 4
gen str10 x = ""
replace x = "Apple" in 1
replace x = "apple" in 2
replace x = "APPLE" in 3
replace x = "banana" in 4
cencode x, generate(x_code)
quietly tab x_code
local ok = (r(r) == 4)
_ce_vs_encode "case sensitivity preserved" x x_code `ok'

* Test 6.5: Mixed length strings
clear
set obs 5
gen str20 x = ""
replace x = "a" in 1
replace x = "aa" in 2
replace x = "aaa" in 3
replace x = "ab" in 4
replace x = "b" in 5
cencode x, generate(x_code)
local lbl1 : label (x_code) 1
local lbl5 : label (x_code) 5
local ok = ("`lbl1'" == "a" & "`lbl5'" == "b")
_ce_vs_encode "mixed length strings sort" x x_code `ok'

* Test 6.6: Whitespace affects sort
clear
set obs 4
gen str20 x = ""
replace x = "a b" in 1
replace x = "ab" in 2
replace x = " ab" in 3
replace x = "a  b" in 4
cencode x, generate(x_code)
quietly tab x_code
local ok = (r(r) == 4)
_ce_vs_encode "whitespace distinguished" x x_code `ok'

* Test 6.7: Empty strings excluded from codes
clear
set obs 5
gen str10 x = ""
replace x = "beta" in 2
replace x = "alpha" in 4
cencode x, generate(x_code)
local lbl1 : label (x_code) 1
local ok = ("`lbl1'" == "alpha")
_ce_vs_encode "empty strings not coded" x x_code `ok'

* Test 6.8: Reverse order input
clear
set obs 5
gen str10 x = ""
replace x = "e" in 1
replace x = "d" in 2
replace x = "c" in 3
replace x = "b" in 4
replace x = "a" in 5
cencode x, generate(x_code)
local lbl1 : label (x_code) 1
local ok = ("`lbl1'" == "a")
_ce_vs_encode "reverse order input sorted" x x_code `ok'

* Test 6.9: Already sorted input
clear
set obs 5
gen str10 x = ""
replace x = "a" in 1
replace x = "b" in 2
replace x = "c" in 3
replace x = "d" in 4
replace x = "e" in 5
cencode x, generate(x_code)
local pass = 1
forvalues i = 1/5 {
    if x_code[`i'] != `i' local pass = 0
}
local ok = (`pass')
_ce_vs_encode "already sorted stays sorted" x x_code `ok'

* SECTION 7: Large datasets

* Test 7.1: 100k observations
clear
set obs 100000
gen str20 category = "cat" + string(mod(_n, 100))
cencode category, generate(cat_code)
quietly tab cat_code
local ok = (r(r) == 100)
_ce_vs_encode "100k observations, 100 unique" category cat_code `ok'

* Test 7.2: 500k observations - verify correctness
clear
set obs 500000
gen str20 category = "cat" + string(mod(_n, 500))
assert_same_encode category, testname("500k observations")

* Test 7.3: 10k unique values
clear
set obs 50000
gen str20 name = "unique_" + string(mod(_n, 10000))
cencode name, generate(name_code)
quietly tab name_code
local ok = (r(r) == 10000)
_ce_vs_encode "10k unique values" name name_code `ok'

* Test 7.4: 1M obs, 10 unique - compare on subset
clear
set obs 1000000
gen str10 category = "cat" + string(mod(_n, 10))
assert_same_encode category, testname("1M obs, 10 unique") generate(cat_code)

* Test 7.5: Large with if condition
clear
set obs 500000
gen str20 category = "cat" + string(mod(_n, 100))
gen byte flag = mod(_n, 2)
assert_same_encode category, testname("large with if condition") if2("flag == 1")

* Test 7.6: Large with long strings
clear
set obs 100000
gen str100 longcat = "category_with_long_name_" + string(mod(_n, 100))
assert_same_encode longcat, testname("large with long strings") generate(long_code)

* Test 7.7: threads(4)
clear
set obs 500000
gen str20 category = "cat" + string(mod(_n, 100))
assert_same_encode category, testname("large with threads(4)") cencodeopts(threads(4))

* Test 7.8: 25k unique values
clear
set obs 100000
gen str20 name = "v" + string(mod(_n, 25000))
assert_same_encode name, testname("25k unique values")

* Test 7.9: Sparse unique pattern
clear
set obs 100000
gen str20 category = cond(mod(_n, 1000) == 0, "unique" + string(_n), "common")
assert_same_encode category, testname("sparse unique pattern")

* Test 7.10: Large dataset, small sample
clear
set obs 1000000
gen str20 category = "cat" + string(mod(_n, 100))
assert_same_encode category, testname("large dataset, small sample") in2("1/100")

* SECTION 8: Special characters

* Test 8.1: Spaces in strings
clear
set obs 5
gen str30 x = ""
replace x = "hello world" in 1
replace x = "foo bar baz" in 2
replace x = "single" in 3
replace x = "multi  space" in 4
replace x = "a b c" in 5
assert_same_encode x, testname("spaces in strings")

* Test 8.2: Leading/trailing spaces
clear
set obs 4
gen str20 x = ""
replace x = "  leading" in 1
replace x = "trailing  " in 2
replace x = "  both  " in 3
replace x = "none" in 4
assert_same_encode x, testname("leading/trailing spaces distinguished")

* Test 8.3: Commas
clear
set obs 3
gen str30 x = ""
replace x = "one,two,three" in 1
replace x = "a,b" in 2
replace x = "no comma" in 3
assert_same_encode x, testname("commas in strings")

* Test 8.4: Dashes and underscores
clear
set obs 4
gen str30 x = ""
replace x = "with-dash" in 1
replace x = "with_underscore" in 2
replace x = "with-both_here" in 3
replace x = "plain" in 4
assert_same_encode x, testname("dashes and underscores")

* Test 8.5: Parentheses and brackets
clear
set obs 4
gen str30 x = ""
replace x = "(parens)" in 1
replace x = "[brackets]" in 2
replace x = "{braces}" in 3
replace x = "plain" in 4
assert_same_encode x, testname("parentheses and brackets")

* Test 8.6: Ampersand and percent
clear
set obs 3
gen str30 x = ""
replace x = "A & B" in 1
replace x = "50%" in 2
replace x = "plain" in 3
assert_same_encode x, testname("ampersand and percent")

* Test 8.7: Apostrophes
clear
set obs 3
gen str30 x = ""
replace x = "don't" in 1
replace x = "it's" in 2
replace x = "plain" in 3
assert_same_encode x, testname("apostrophes")

* Test 8.8: Slashes
clear
set obs 3
gen str30 x = ""
replace x = "path/to/file" in 1
replace x = "win\path" in 2
replace x = "plain" in 3
assert_same_encode x, testname("forward and back slashes")

* Test 8.9: Tab characters
clear
set obs 3
gen str30 x = ""
replace x = "col1" + char(9) + "col2" in 1
replace x = "no tab" in 2
replace x = "another" in 3
assert_same_encode x, testname("tab characters")

* Test 8.10: Compare special chars with encode
clear
set obs 5
gen str50 x = ""
replace x = "Hello! How are you?" in 1
replace x = "#hashtag @mention" in 2
replace x = "$100 + 50%" in 3
replace x = "plain" in 4
replace x = "another" in 5
assert_same_encode x, testname("vs encode: special chars")

* SECTION 9: Real-world datasets

* Test 9.2: census - state
sysuse census, clear
assert_same_encode state, testname("census: state")

* Test 9.3: census - region (decode first)
sysuse census, clear
decode region, generate(region_str)
assert_same_encode region_str, testname("census: region")

* Test 9.4: lifeexp - country
ctools_fixture lifeexp, clear
assert_same_encode country, testname("lifeexp: country")

* Test 9.5: nlswork - race (tostring first)
ctools_fixture nlswork, clear
tostring race, generate(race_str)
assert_same_encode race_str, testname("nlswork: race")

* Test 9.6: citytemp - region
sysuse citytemp, clear
decode region, generate(region_str)
assert_same_encode region_str, testname("citytemp: region")

* Test 9.7: pop2000 - agegrp
sysuse pop2000, clear
decode agegrp, generate(agegrp_str)
assert_same_encode agegrp_str, testname("pop2000: agegrp")

* Test 9.8: voter - candidat
sysuse voter, clear
decode candidat, generate(cand_str)
assert_same_encode cand_str, testname("voter: candidat")

* Test 9.9: educ99gdp - country
ctools_fixture educ99gdp, clear
assert_same_encode country, testname("educ99gdp: country")

* Test 9.10: bpwide - patient
sysuse bpwide, clear
tostring patient, generate(patient_str)
assert_same_encode patient_str, testname("bpwide: patient")

* SECTION 10: Pathological data

* Test 10.1: All same value
clear
set obs 1000
gen str20 x = "identical"
cencode x, generate(x_code)
quietly sum x_code
local ok = (r(min) == 1 & r(max) == 1)
_ce_vs_encode "all same value" x x_code `ok'

* Test 10.2: All unique values
clear
set obs 1000
gen str20 x = "unique_" + string(_n)
cencode x, generate(x_code)
quietly tab x_code
local ok = (r(r) == 1000)
_ce_vs_encode "all unique values" x x_code `ok'

* Test 10.3: Binary values 50/50
clear
set obs 1000
gen str10 x = cond(_n <= 500, "A", "B")
cencode x, generate(x_code)
quietly tab x_code
local ok = (r(r) == 2)
_ce_vs_encode "binary values 50/50" x x_code `ok'

* Test 10.4: Very long strings (244 chars)
clear
set obs 10
gen str244 longstr = "a" * 240 + string(_n)
capture cencode longstr, generate(long_code_c)
local ok = (_rc == 0)
_ce_vs_encode "very long strings (244 chars)" longstr long_code_c `ok'

* Test 10.5: strL variables
clear
set obs 10
gen strL bigtext = "This is a longer piece of text number " + string(_n)
capture cencode bigtext, generate(big_code_c)
local ok = (_rc == 0)
_ce_vs_encode "strL variables" bigtext big_code_c `ok'

* Test 10.6: Bookend pattern (first and last same)
clear
set obs 100
gen str20 x = cond(_n == 1 | _n == 100, "bookend", "middle" + string(_n))
cencode x, generate(x_code)
local ok = (x_code[1] == x_code[100])
_ce_vs_encode "bookend pattern" x x_code `ok'

* Test 10.7: Cyclic pattern
clear
set obs 1000
gen str10 x = "cycle" + string(mod(_n - 1, 7))
cencode x, generate(x_code)
quietly tab x_code
local ok = (r(r) == 7)
_ce_vs_encode "cyclic pattern" x x_code `ok'

* Test 10.8: Shuffled duplicates
clear
set obs 100
set seed 54321
gen str10 x = "val" + string(ceil(runiform() * 5))
gen double shuffle = runiform()
sort shuffle
drop shuffle
cencode x, generate(x_code)
quietly tab x_code
local ok = (r(r) == 5)
_ce_vs_encode "shuffled duplicates" x x_code `ok'

* Test 10.9: Strings at str2045 boundary
clear
set obs 3
gen str2045 longstr = "a" * 2040 + string(_n)
capture cencode longstr, generate(long_code)
local ok = (_rc == 0)
_ce_vs_encode "str2045 boundary" longstr long_code `ok'

* Test 10.10: Compare pathological with encode
clear
set obs 50
gen str20 x = cond(mod(_n, 10) == 0, "rare", "common")
assert_same_encode x, testname("vs encode: pathological")

* SECTION 11: Error handling

* Test 11.1: Generate var exists
sysuse auto, clear
gen make_code = 1
capture cencode make, generate(make_code)
if _rc == 110 test_pass "error: generate var exists"
else test_fail "var exists" "expected rc=110, got `=_rc'"

* Test 11.4: Invalid generate name
sysuse auto, clear
capture encode make, generate(123invalid)
local rc_s = _rc
capture cencode make, generate(123invalid)
if _rc == `rc_s' & `rc_s' == 198 test_pass "error: invalid generate name"
else test_fail "error: invalid generate name" "encode r(`rc_s'), cencode r(`=_rc')"

* SECTION 12: Consistency/comparison

* Test 12.3: Repeated encoding same data
clear
set obs 100
gen str20 x = "val" + string(mod(_n, 10))
capture label drop x1 x2
cencode x, generate(x1) label(x1)
cencode x, generate(x2) label(x2)
capture assert x1 == x2
local ok = (_rc == 0)
mata: st_local("same", strofreal(_asd_same_vl("x1", "x2")))
local ok = (`ok' & `same')
_ce_vs_encode "repeated encoding same data" x x2 `ok'

* SECTION 13: Extended sysuse/webuse datasets

* Test 13.3: census - state2 (string variable)
sysuse census, clear
assert_same_encode state2, testname("sysuse census: state2")

* Test 13.5: nlsw88 - occupation (decode first since labeled)
sysuse nlsw88, clear
decode occupation, generate(occ_str)
assert_same_encode occ_str, testname("sysuse nlsw88: occupation")

* Test 13.6: nlsw88 - industry (decode first since labeled)
sysuse nlsw88, clear
decode industry, generate(ind_str)
assert_same_encode ind_str, testname("sysuse nlsw88: industry")

* Test 13.7: nlswork - occ (tostring since numeric)
ctools_fixture nlswork, clear
tostring occ, generate(occ_str)
assert_same_encode occ_str, testname("webuse nlswork: occ")

* Test 13.8: nlswork - ind (tostring since numeric)
ctools_fixture nlswork, clear
tostring ind, generate(ind_str)
assert_same_encode ind_str, testname("webuse nlswork: ind")

* Test 13.9: grunfeld - company (tostring since numeric)
ctools_fixture grunfeld, clear
tostring company, generate(company_str)
assert_same_encode company_str, testname("webuse grunfeld: company")

* Test 13.10: citytemp - division (decode since labeled)
sysuse citytemp, clear
decode division, generate(div_str)
assert_same_encode div_str, testname("sysuse citytemp: division")

* SECTION 14: Empty string edge cases

* Test 14.1: All empty strings
clear
set obs 50
gen str20 allEmpty = ""
cencode allEmpty, generate(code)
count if missing(code)
local ok = (r(N) == 50)
_ce_vs_encode "all empty: all become missing" allEmpty code `ok'

* Test 14.2: Mixed empty/non-empty (50/50)
clear
set obs 100
gen str20 mixed = cond(mod(_n, 2) == 0, "value" + string(_n), "")
cencode mixed, generate(code)
count if missing(code) & mixed == ""
local n_miss = r(N)
count if !missing(code) & mixed != ""
local n_enc = r(N)
local ok = (`n_miss' == 50 & `n_enc' == 50)
_ce_vs_encode "mixed 50/50: correct split" mixed code `ok'

* Test 14.3: First 10 empty, rest non-empty
clear
set obs 100
gen str20 firstEmpty = cond(_n <= 10, "", "val" + string(_n))
cencode firstEmpty, generate(code)
count if missing(code) in 1/10
local first_miss = r(N)
count if !missing(code) in 11/100
local rest_enc = r(N)
local ok = (`first_miss' == 10 & `rest_enc' == 90)
_ce_vs_encode "first 10 empty" firstEmpty code `ok'

* Test 14.4: Last 10 empty, rest non-empty
clear
set obs 100
gen str20 lastEmpty = cond(_n > 90, "", "val" + string(_n))
cencode lastEmpty, generate(code)
count if missing(code) in 91/100
local last_miss = r(N)
count if !missing(code) in 1/90
local first_enc = r(N)
local ok = (`last_miss' == 10 & `first_enc' == 90)
_ce_vs_encode "last 10 empty" lastEmpty code `ok'

* Test 14.5: Only first observation empty
clear
set obs 100
gen str20 x = "val" + string(_n)
replace x = "" in 1
cencode x, generate(code)
local ok = (missing(code[1]) & !missing(code[2]))
_ce_vs_encode "only first empty" x code `ok'

* Test 14.6: Only last observation empty
clear
set obs 100
gen str20 x = "val" + string(_n)
replace x = "" in 100
cencode x, generate(code)
local ok = (missing(code[100]) & !missing(code[99]))
_ce_vs_encode "only last empty" x code `ok'

* Test 14.7: Random sparse empty (10% empty)
clear
set obs 1000
set seed 12345
gen str20 x = cond(runiform() < 0.1, "", "val" + string(_n))
cencode x, generate(code)
count if missing(code) & x == ""
local correct_miss = r(N)
count if x == ""
local total_empty = r(N)
local ok = (`correct_miss' == `total_empty')
_ce_vs_encode "10% sparse empty" x code `ok'

* Test 14.8: Compare with encode - mixed empty
clear
set obs 50
gen str20 x = cond(mod(_n, 5) == 0, "", "val" + string(_n))
assert_same_encode x, testname("vs encode: mixed empty")

* SECTION 15: Single character strings

* Test 15.2: Single character a-z
clear
set obs 26
gen str1 letter = char(96 + _n)
cencode letter, generate(code)
quietly tab code
local ok = (r(r) == 26)
_ce_vs_encode "26 single letters a-z" letter code `ok'

* Test 15.3: Single digits 0-9
clear
set obs 10
gen str1 digit = string(_n - 1)
cencode digit, generate(code)
quietly tab code
local ok = (r(r) == 10)
_ce_vs_encode "10 single digits 0-9" digit code `ok'

* Test 15.4: Single special characters
clear
set obs 10
gen str1 special = ""
replace special = "!" in 1
replace special = "@" in 2
replace special = "#" in 3
replace special = "$" in 4
replace special = "%" in 5
replace special = "^" in 6
replace special = "&" in 7
replace special = "*" in 8
replace special = "(" in 9
replace special = ")" in 10
assert_same_encode special, testname("10 single special chars")

* Test 15.5: Single space character
clear
set obs 10
gen str1 sp = " "
cencode sp, generate(code)
quietly sum code
local ok = (r(min) == 1 & r(max) == 1)
_ce_vs_encode "single space - all same code" sp code `ok'

* Test 15.6: Mix of single chars with duplicates
clear
set obs 100
gen str1 x = char(65 + mod(_n - 1, 5))
cencode x, generate(code)
quietly tab code
local ok = (r(r) == 5)
_ce_vs_encode "5 repeated single chars" x code `ok'

* Test 15.7: Compare single chars with encode
clear
set obs 26
gen str1 letter = char(64 + _n)
assert_same_encode letter, testname("vs encode: single chars A-Z")

* SECTION 16: Very long strings

* Test 16.1: 100 character strings
clear
set obs 10
gen str100 long100 = "a" * 95 + string(_n)
assert_same_encode long100, testname("100 char strings")

* Test 16.2: 200 character strings
clear
set obs 10
gen str200 long200 = "b" * 195 + string(_n)
assert_same_encode long200, testname("200 char strings")

* Test 16.3: Maximum str244 strings
clear
set obs 5
gen str244 max244 = "c" * 240 + string(_n)
assert_same_encode max244, testname("244 char strings (max str244)")

* Test 16.4: strL with 500 characters
clear
set obs 5
gen strL longL = "d" * 495 + string(_n)
assert_same_encode longL, testname("strL 500 char")

* Test 16.5: strL with 1000 characters
clear
set obs 5
gen strL longL2 = "e" * 995 + string(_n)
assert_same_encode longL2, testname("strL 1000 char")

* Test 16.6: strL with 2000 characters
clear
set obs 3
gen strL longL3 = "f" * 1995 + string(_n)
assert_same_encode longL3, testname("strL 2000 char")

* Test 16.7: Very long strings differing only at end
clear
set obs 5
gen str244 diffEnd = "x" * 240
replace diffEnd = diffEnd + "1" in 1
replace diffEnd = diffEnd + "2" in 2
replace diffEnd = diffEnd + "3" in 3
replace diffEnd = diffEnd + "4" in 4
replace diffEnd = diffEnd + "5" in 5
assert_same_encode diffEnd, testname("long strings differing at end")

* Test 16.8: Very long strings differing only at start
clear
set obs 5
gen str244 diffStart = ""
replace diffStart = "1" + "y" * 240 in 1
replace diffStart = "2" + "y" * 240 in 2
replace diffStart = "3" + "y" * 240 in 3
replace diffStart = "4" + "y" * 240 in 4
replace diffStart = "5" + "y" * 240 in 5
assert_same_encode diffStart, testname("long strings differing at start")

* Test 16.9: Mixed long and short strings
clear
set obs 10
gen str244 mixed = cond(mod(_n, 2) == 0, "short" + string(_n), "z" * 200 + string(_n))
assert_same_encode mixed, testname("mixed long and short strings")

* SECTION 17: Strings with special characters

* Test 17.1: Strings with double quotes
clear
set obs 5
gen str50 withQuotes = ""
replace withQuotes = `"He said "hello""' in 1
replace withQuotes = `"She replied "goodbye""' in 2
replace withQuotes = `"Quote: "test""' in 3
replace withQuotes = `"Multiple "quotes" here"' in 4
replace withQuotes = "no quotes" in 5
assert_same_encode withQuotes, testname("strings with double quotes")

* Test 17.2: Strings with commas
clear
set obs 5
gen str50 withCommas = ""
replace withCommas = "Smith, John" in 1
replace withCommas = "one, two, three" in 2
replace withCommas = "a,b,c,d,e" in 3
replace withCommas = "comma,at,end," in 4
replace withCommas = "no comma" in 5
assert_same_encode withCommas, testname("strings with commas")

* Test 17.3: Strings with tabs
clear
set obs 5
gen str50 withTabs = ""
replace withTabs = "col1" + char(9) + "col2" in 1
replace withTabs = "a" + char(9) + "b" + char(9) + "c" in 2
replace withTabs = char(9) + "leading tab" in 3
replace withTabs = "trailing tab" + char(9) in 4
replace withTabs = "no tab" in 5
assert_same_encode withTabs, testname("strings with tabs")

* Test 17.4: Strings with newlines
clear
set obs 5
gen str50 withNewlines = ""
replace withNewlines = "line1" + char(10) + "line2" in 1
replace withNewlines = "a" + char(13) + "b" in 2
replace withNewlines = "cr" + char(13) + char(10) + "lf" in 3
replace withNewlines = char(10) + "leading" in 4
replace withNewlines = "no newline" in 5
assert_same_encode withNewlines, testname("strings with newlines")

* Test 17.5: Strings with apostrophes
clear
set obs 5
gen str50 withApos = ""
replace withApos = "don't" in 1
replace withApos = "it's" in 2
replace withApos = "O'Brien" in 3
replace withApos = "couldn't've" in 4
replace withApos = "no apostrophe" in 5
assert_same_encode withApos, testname("strings with apostrophes")

* Test 17.6: Strings with backslashes
clear
set obs 5
gen str50 withSlash = ""
replace withSlash = "path\to\file" in 1
replace withSlash = "C:\Windows\System32" in 2
replace withSlash = "\\server\share" in 3
replace withSlash = "escape\\n" in 4
replace withSlash = "no backslash" in 5
assert_same_encode withSlash, testname("strings with backslashes")

* Test 17.7: Strings with various punctuation
clear
set obs 10
gen str50 punct = ""
replace punct = "hello!" in 1
replace punct = "what?" in 2
replace punct = "stop." in 3
replace punct = "item: value" in 4
replace punct = "semi;colon" in 5
replace punct = "50%" in 6
replace punct = "$100" in 7
replace punct = "@mention" in 8
replace punct = "#hashtag" in 9
replace punct = "a & b" in 10
assert_same_encode punct, testname("various punctuation")

* Test 17.8: Strings with brackets
clear
set obs 6
gen str50 brackets = ""
replace brackets = "(parens)" in 1
replace brackets = "[square]" in 2
replace brackets = "{curly}" in 3
replace brackets = "<angle>" in 4
replace brackets = "((nested))" in 5
replace brackets = "no brackets" in 6
assert_same_encode brackets, testname("strings with brackets")

* Test 17.9: Compare special chars with encode
clear
set obs 5
gen str50 x = ""
replace x = "A,B,C" in 1
replace x = "X;Y;Z" in 2
replace x = "a	b	c" in 3
replace x = "1|2|3" in 4
replace x = "plain" in 5
assert_same_encode x, testname("vs encode: special chars mix")

* SECTION 18: Leading/trailing spaces

* Test 18.1: Leading spaces
clear
set obs 5
gen str20 lead = ""
replace lead = " one" in 1
replace lead = "  two" in 2
replace lead = "   three" in 3
replace lead = "    four" in 4
replace lead = "five" in 5
cencode lead, generate(code)
quietly tab code
local ok = (r(r) == 5)
_ce_vs_encode "leading spaces distinguished" lead code `ok'

* Test 18.2: Trailing spaces
clear
set obs 5
gen str20 trail = ""
replace trail = "one " in 1
replace trail = "two  " in 2
replace trail = "three   " in 3
replace trail = "four    " in 4
replace trail = "five" in 5
cencode trail, generate(code)
quietly tab code
local ok = (r(r) == 5)
_ce_vs_encode "trailing spaces distinguished" trail code `ok'

* Test 18.3: Both leading and trailing
clear
set obs 4
gen str20 both = ""
replace both = " x " in 1
replace both = "  x  " in 2
replace both = "x" in 3
replace both = "   x   " in 4
cencode both, generate(code)
quietly tab code
local ok = (r(r) == 4)
_ce_vs_encode "leading and trailing distinguished" both code `ok'

* Test 18.4: Strings differing only by whitespace
clear
set obs 5
gen str20 ws = ""
replace ws = "abc" in 1
replace ws = " abc" in 2
replace ws = "abc " in 3
replace ws = " abc " in 4
replace ws = "a bc" in 5
cencode ws, generate(code)
quietly tab code
local ok = (r(r) == 5)
_ce_vs_encode "differ only by whitespace" ws code `ok'

* Test 18.5: Only whitespace strings
clear
set obs 5
gen str10 onlyWs = ""
replace onlyWs = " " in 1
replace onlyWs = "  " in 2
replace onlyWs = "   " in 3
replace onlyWs = char(9) in 4
replace onlyWs = " " + char(9) + " " in 5
cencode onlyWs, generate(code)
quietly tab code
local ok = (r(r) == 5)
_ce_vs_encode "only whitespace strings distinguished" onlyWs code `ok'

* Test 18.6: Compare whitespace with encode
clear
set obs 4
gen str20 x = ""
replace x = "test" in 1
replace x = " test" in 2
replace x = "test " in 3
replace x = " test " in 4
assert_same_encode x, testname("vs encode: whitespace variations")

* SECTION 19: Numeric-looking strings

* Test 19.1: Leading zeros
clear
set obs 5
gen str10 zeros = ""
replace zeros = "001" in 1
replace zeros = "01" in 2
replace zeros = "1" in 3
replace zeros = "0001" in 4
replace zeros = "00001" in 5
cencode zeros, generate(code)
quietly tab code
local ok = (r(r) == 5)
_ce_vs_encode "leading zeros distinguished" zeros code `ok'

* Test 19.2: Zip codes with leading zeros
clear
set obs 5
gen str5 zip = ""
replace zip = "01234" in 1
replace zip = "00501" in 2
replace zip = "00101" in 3
replace zip = "00001" in 4
replace zip = "90210" in 5
cencode zip, generate(code)
quietly tab code
local ok = (r(r) == 5)
_ce_vs_encode "zip codes preserved" zip code `ok'

* Test 19.3: Decimal number strings
clear
set obs 5
gen str10 decs = ""
replace decs = "1.5" in 1
replace decs = "1.50" in 2
replace decs = "1.500" in 3
replace decs = "01.5" in 4
replace decs = "1.05" in 5
cencode decs, generate(code)
quietly tab code
local ok = (r(r) == 5)
_ce_vs_encode "decimal strings distinguished" decs code `ok'

* Test 19.4: Negative number strings
clear
set obs 5
gen str10 negs = ""
replace negs = "-1" in 1
replace negs = "-01" in 2
replace negs = "-001" in 3
replace negs = "-1.0" in 4
replace negs = "-1.00" in 5
cencode negs, generate(code)
quietly tab code
local ok = (r(r) == 5)
_ce_vs_encode "negative strings distinguished" negs code `ok'

* Test 19.5: Scientific notation strings
clear
set obs 5
gen str15 sci = ""
replace sci = "1e5" in 1
replace sci = "1E5" in 2
replace sci = "1.0e5" in 3
replace sci = "1e+5" in 4
replace sci = "1e-5" in 5
cencode sci, generate(code)
quietly tab code
local ok = (r(r) == 5)
_ce_vs_encode "scientific notation distinguished" sci code `ok'

* Test 19.6: Phone numbers
clear
set obs 5
gen str15 phone = ""
replace phone = "555-1234" in 1
replace phone = "555-1234" in 2
replace phone = "(555) 123-4567" in 3
replace phone = "5551234567" in 4
replace phone = "+1-555-123-4567" in 5
cencode phone, generate(code)
quietly tab code
local ok = (r(r) == 4)
_ce_vs_encode "phone numbers (4 unique)" phone code `ok'

* Test 19.7: Compare numeric strings with encode
clear
set obs 5
gen str10 x = ""
replace x = "001" in 1
replace x = "01" in 2
replace x = "1" in 3
replace x = "1.0" in 4
replace x = "1.00" in 5
assert_same_encode x, testname("vs encode: numeric strings")

* SECTION 20: Unicode/international characters

* Test 20.1: Basic Latin Extended
clear
set obs 5
gen str50 latin = ""
replace latin = "Café" in 1
replace latin = "José" in 2
replace latin = "François" in 3
replace latin = "München" in 4
replace latin = "Zürich" in 5
capture cencode latin, generate(code)
local ok = (_rc == 0)
_ce_vs_encode "basic Latin extended" latin code `ok'

* Test 20.2: Mixed ASCII and extended
clear
set obs 5
gen str50 mixed = ""
replace mixed = "normal" in 1
replace mixed = "Café" in 2
replace mixed = "test123" in 3
replace mixed = "José García" in 4
replace mixed = "Ångström" in 5
capture cencode mixed, generate(code)
local ok = (_rc == 0)
_ce_vs_encode "mixed ASCII and extended" mixed code `ok'

* Test 20.3: Compare international with encode
clear
set obs 5
gen str50 x = ""
replace x = "García" in 1
replace x = "Müller" in 2
replace x = "Jensen" in 3
replace x = "東京" in 4
replace x = "Ωmega" in 5
assert_same_encode x, testname("vs encode: international chars")

* SECTION 21: Case sensitivity tests

* Test 21.1: Same word different cases
clear
set obs 5
gen str10 cases = ""
replace cases = "Apple" in 1
replace cases = "apple" in 2
replace cases = "APPLE" in 3
replace cases = "aPpLe" in 4
replace cases = "ApPlE" in 5
cencode cases, generate(code)
quietly tab code
local ok = (r(r) == 5)
_ce_vs_encode "case variations distinguished" cases code `ok'

* Test 21.2: Uppercase vs lowercase letters
clear
set obs 52
gen str1 letter = ""
replace letter = char(65 + _n - 1) in 1/26
replace letter = char(97 + _n - 27) in 27/52
cencode letter, generate(code)
quietly tab code
local ok = (r(r) == 52)
_ce_vs_encode "52 letters (A-Z, a-z)" letter code `ok'

* Test 21.3: Case difference with duplicates
clear
set obs 100
gen str10 x = cond(mod(_n, 4) == 0, "UPPER", cond(mod(_n, 4) == 1, "lower", cond(mod(_n, 4) == 2, "Mixed", "mIxEd")))
cencode x, generate(code)
quietly tab code
local ok = (r(r) == 4)
_ce_vs_encode "4 case variations with duplicates" x code `ok'

* Test 21.4: Case sort order - compare with Stata's encode
clear
set obs 4
gen str10 x = ""
replace x = "Zebra" in 1
replace x = "apple" in 2
replace x = "APPLE" in 3
replace x = "zebra" in 4
cencode x, generate(code_ctools)
_ce_vs_encode "case sort order matches Stata" x code_ctools 1

* Test 21.5: Compare case sensitivity with encode
clear
set obs 4
gen str10 x = ""
replace x = "Test" in 1
replace x = "test" in 2
replace x = "TEST" in 3
replace x = "tEsT" in 4
assert_same_encode x, testname("vs encode: case sensitivity")

* SECTION 22: Label edge cases

* Test 22.1: Using existing label with noextend
clear
set obs 10
gen str10 x = cond(mod(_n, 2) == 0, "even", "odd")
capture label drop mylab
label define mylab 1 "odd" 2 "even"
label copy mylab mylab_before, replace
cencode x, generate(code) label(mylab) noextend
local lbl_1 : label mylab 1
local lbl_2 : label mylab 2
local ok = ("`lbl_1'" == "odd" & "`lbl_2'" == "even")
_ce_vs_encode "noextend uses existing label" x code `ok' "" "noextend" mylab_before
label drop mylab_before
capture label drop mylab

* Test 22.2: Extending existing labels
clear
set obs 15
gen str10 x = "cat" + string(mod(_n, 5) + 1)
capture label drop extlab
label define extlab 1 "cat1" 2 "cat2"
label copy extlab extlab_before, replace
capture cencode x, generate(code) label(extlab)
local ok = (_rc == 0)
_ce_vs_encode "extending existing labels" x code `ok' "" "" extlab_before
label drop extlab_before
capture label drop extlab

* Test 22.3: Very long label text (244 chars in value) - compare with Stata
clear
set obs 3
gen str244 x = ""
replace x = "a" * 240 in 1
replace x = "b" * 240 in 2
replace x = "c" * 240 in 3
assert_same_encode x, testname("very long label text and all codes match Stata")

* Tests 22.4-22.7: Unique value counts
foreach k in 100 500 1000 5000 {
    clear
    set obs `k'
    gen str15 x = "val_" + string(_n)
    assert_same_encode x, testname("`k' unique values encoded")
}

* Test 22.8: Label name same as variable name
clear
set obs 10
gen str10 myvar = "cat" + string(mod(_n, 3))
capture label drop myvar
capture cencode myvar, generate(myvar_code) label(myvar)
local ok = (_rc == 0 & "`: value label myvar_code'" == "myvar")
_ce_vs_encode "label name same as var name" myvar myvar_code `ok'
capture label drop myvar

* SECTION 23: Large dataset tests

* Tests 23.1-23.5: Various N/K combinations
clear
set obs 10000
gen str10 x = "cat" + string(mod(_n, 10))
assert_same_encode x, testname("10K obs, 10 unique")

clear
set obs 50000
gen str10 x = "cat" + string(mod(_n, 50))
assert_same_encode x, testname("50K obs, 50 unique")

clear
set obs 100000
gen str15 x = "category_" + string(mod(_n, 100))
assert_same_encode x, testname("100K obs, 100 unique")

clear
set obs 100000
gen str15 x = "val_" + string(mod(_n, 1000))
assert_same_encode x, testname("100K obs, 1K unique (high cardinality)")

clear
set obs 100000
gen str10 x = cond(mod(_n, 2) == 0, "A", "B")
assert_same_encode x, testname("100K obs, 2 unique (low cardinality)")

* Test 23.6: 500K observations
clear
set obs 500000
gen str10 x = "cat" + string(mod(_n, 100))
capture cencode x, generate(code)
local ok = (_rc == 0)
_ce_vs_encode "500K observations" x code `ok'

* Test 23.9: Large with if condition
clear
set obs 500000
gen str10 x = "cat" + string(mod(_n, 50))
gen byte flag = mod(_n, 3) == 0
cencode x if flag == 1, generate(code)
count if !missing(code)
local ok = (abs(r(N) - 166667) <= 1)
_ce_vs_encode "large with if condition, every third row" x code `ok' "if flag == 1"

* Test 23.10: Large with in range
clear
set obs 500000
gen str10 x = "cat" + string(mod(_n, 50))
cencode x in 1/100000, generate(code)
count if !missing(code)
local ok = (r(N) == 100000)
_ce_vs_encode "large with in range" x code `ok' "in 1/100000"

* SECTION 24: Extended if/in conditions

* Test 24.1: if on numeric condition
sysuse auto, clear
cencode make if price > 10000, generate(code)
count if !missing(code)
local n_code = r(N)
count if price > 10000
local ok = (`n_code' == r(N) & r(N) > 0)
_ce_vs_encode "if numeric condition" make code `ok' "if price > 10000"
drop code
capture label drop code

* Test 24.2: if on string condition
clear
set obs 100
gen str10 category = "cat" + string(mod(_n, 5))
gen str10 group = cond(_n <= 50, "GroupA", "GroupB")
cencode category if group == "GroupA", generate(code)
count if !missing(code) & group == "GroupA"
local ok = (r(N) == 50)
_ce_vs_encode "if string condition" category code `ok' `"if group == "GroupA""'

* Test 24.3: Complex if with AND
sysuse auto, clear  // reload after 24.2's different data
cencode make if price > 5000 & foreign == 1, generate(code)
count if !missing(code)
local n_enc = r(N)
count if price > 5000 & foreign == 1
local ok = (`n_enc' == r(N))
_ce_vs_encode "if with AND condition" make code `ok' "if price > 5000 & foreign == 1"
drop code
capture label drop code

* Test 24.4: Complex if with OR
cencode make if price > 10000 | mpg > 30, generate(code)
count if !missing(code)
local n_enc = r(N)
count if price > 10000 | mpg > 30
local ok = (`n_enc' == r(N))
_ce_vs_encode "if with OR condition" make code `ok' "if price > 10000 | mpg > 30"
drop code
capture label drop code

* Test 24.5: in first few rows
cencode make in 1/5, generate(code)
count if !missing(code) in 1/5
local ok = (r(N) == 5)
_ce_vs_encode "in first 5 rows" make code `ok' "in 1/5"
drop code
capture label drop code

* Test 24.6: in last few rows
local last5 = _N - 4
cencode make in `last5'/`=_N', generate(code)
count if !missing(code)
local ok = (r(N) == 5)
_ce_vs_encode "in last 5 rows" make code `ok' "in `last5'/`=_N'"
drop code
capture label drop code

* Test 24.7: in middle rows
cencode make in 30/40, generate(code)
count if !missing(code)
local ok = (r(N) == 11)
_ce_vs_encode "in middle rows 30/40" make code `ok' "in 30/40"
drop code
capture label drop code

* Test 24.10: Compare if/in with encode
assert_same_encode make, testname("vs encode: if price>8000") if2("price > 8000")
assert_same_encode make, testname("vs encode: in 10/60") in2("10/60")

* SECTION 25: Replace option tests

* Test 25.1: Replace basic functionality
clear
set obs 10
gen str20 x = "category_" + string(mod(_n - 1, 5) + 1)
clonevar x_backup = x
cencode x, replace
capture confirm numeric variable x
local ok = (_rc == 0)
_ce_vs_encode "replace converts to numeric" x_backup x `ok'

* Test 25.2: Replace preserves values
clear
set obs 10
gen str10 x = "cat" + string(mod(_n - 1, 3) + 1)
clonevar x_backup = x
cencode x, replace
* Check that each unique string maps to same code
quietly tab x
local ok = (r(r) == 3)
_ce_vs_encode "replace preserves unique values" x_backup x `ok'

* Test 25.3: Replace comparison with encode
clear
set obs 50
gen str20 x = "item_" + string(mod(_n - 1, 10) + 1)
clonevar x_c = x
cencode x_c, replace
_ce_vs_encode "replace matches encode" x x_c 1

* Test 25.4: Replace with empty strings
clear
set obs 20
gen str20 x = cond(mod(_n, 3) == 0, "", "val" + string(_n))
clonevar x_backup = x
cencode x, replace
count if missing(x) & x_backup == ""
local n_miss = r(N)
count if !missing(x) & x_backup != ""
local n_enc = r(N)
* Empty strings should become missing (just like encode)
local ok = (`n_miss' == 6 & `n_enc' == 14)
_ce_vs_encode "replace handles empty strings" x_backup x `ok'

* Test 25.5: Replace with if condition
clear
set obs 100
gen str10 x = "cat" + string(mod(_n - 1, 5) + 1)
gen flag = mod(_n, 2)
clonevar x_backup = x
cencode x if flag == 1, replace
capture confirm numeric variable x
local ok = (_rc == 0)
_ce_vs_encode "replace with if condition" x_backup x `ok' "if flag == 1"

* Test 25.6: Replace with in range
clear
set obs 100
gen str10 x = "cat" + string(mod(_n - 1, 5) + 1)
clonevar x_backup = x
cencode x in 1/50, replace
capture confirm numeric variable x
local ok = (_rc == 0)
_ce_vs_encode "replace with in range" x_backup x `ok' "in 1/50"

* Test 25.7: Replace with label option
clear
set obs 20
gen str10 x = "val" + string(mod(_n - 1, 4) + 1)
capture label drop my_custom_label
clonevar x_backup = x
cencode x, replace label(my_custom_label)
local attached : value label x
local ok = ("`attached'" == "my_custom_label")
_ce_vs_encode "replace with custom label" x_backup x `ok'
capture label drop my_custom_label

* SECTION 26: Multiple variables (varlist) tests

* Test 26.2: Two variables comparison with encode
clear
set obs 50
gen str10 a = "cat" + string(mod(_n - 1, 5) + 1)
gen str10 b = "grp" + string(mod(_n - 1, 3) + 1)
capture label drop a_c b_c a_s b_s
cencode a b, generate(a_c b_c)
encode a, generate(a_s)
encode b, generate(b_s)
count if a_c != a_s
local n1 = r(N)
count if b_c != b_s
local n2 = r(N)
mata: st_local("same", strofreal(_asd_same_vl("a_c", "a_s") & _asd_same_vl("b_c", "b_s")))
if `n1' == 0 & `n2' == 0 & `same' test_pass "two variables match encode"
else test_fail "two vars encode" "a diff=`n1' b diff=`n2'"
drop a_c b_c a_s b_s

* Test 26.3: Three variables
clear
set obs 30
gen str10 x = "x_" + string(mod(_n - 1, 3) + 1)
gen str10 y = "y_" + string(mod(_n - 1, 4) + 1)
gen str10 z = "z_" + string(mod(_n - 1, 5) + 1)
capture label drop x_num y_num z_num x_e y_e z_e
cencode x y z, generate(x_num y_num z_num)
encode x, generate(x_e)
encode y, generate(y_e)
encode z, generate(z_e)
count if x_num != x_e
local n1 = r(N)
count if y_num != y_e
local n2 = r(N)
count if z_num != z_e
local n3 = r(N)
mata: st_local("same", strofreal(_asd_same_vl("x_num", "x_e") & _asd_same_vl("y_num", "y_e") & _asd_same_vl("z_num", "z_e")))
if `n1' == 0 & `n2' == 0 & `n3' == 0 & `same' test_pass "three variables match encode"
else test_fail "three vars" "x diff=`n1' y diff=`n2' z diff=`n3'"
drop x_num y_num z_num x_e y_e z_e

* Test 26.4: Multiple variables with replace
clear
set obs 40
gen str10 a = "cat" + string(mod(_n - 1, 4) + 1)
gen str10 b = "grp" + string(mod(_n - 1, 2) + 1)
clonevar a_backup = a
clonevar b_backup = b
encode a_backup, generate(a_expected)
encode b_backup, generate(b_expected)
cencode a b, replace
count if a != a_expected
local n1 = r(N)
count if b != b_expected
local n2 = r(N)
mata: st_local("same", strofreal(_asd_same_vl("a", "a_expected") & _asd_same_vl("b", "b_expected")))
if `n1' == 0 & `n2' == 0 & `same' test_pass "multiple variables replace"
else test_fail "multi replace" "a diff=`n1' b diff=`n2'"

* Test 26.5: Multiple variables with if condition
clear
set obs 50
gen str10 a = "cat" + string(mod(_n - 1, 5) + 1)
gen str10 b = "grp" + string(mod(_n - 1, 3) + 1)
gen flag = mod(_n, 2)
capture label drop a_num b_num
cencode a b if flag == 1, generate(a_num b_num)
encode a if flag == 1, generate(a_s)
encode b if flag == 1, generate(b_s)
capture assert a_num == a_s & b_num == b_s
local same = (_rc == 0)
mata: st_local("same", strofreal(`same' & _asd_same_vl("a_num", "a_s") & _asd_same_vl("b_num", "b_s")))
count if !missing(a_num) & flag == 1
local n_conv = r(N)
count if flag == 1
if `n_conv' == r(N) & `same' test_pass "multiple vars with if"
else test_fail "multi if" "wrong count"
drop a_num b_num

* Test 26.6: Multiple variables count mismatch error
clear
set obs 10
gen str10 a = "cat" + string(_n)
gen str10 b = "grp" + string(_n)
* encode takes one variable; destring and tostring, which take a varlist and
* generate(), refuse a count mismatch with r(198)
capture destring a b, generate(only_one)
local rc_s = _rc
capture cencode a b, generate(only_one)
if _rc == `rc_s' & `rc_s' == 198 test_pass "error: generate count mismatch"
else test_fail "error: generate count mismatch" "destring r(`rc_s'), cencode r(`=_rc')"

* SECTION 27: Empty string edge cases comprehensive

* Test 27.1: Single empty string observation
clear
set obs 5
gen str10 x = "val" + string(_n)
replace x = "" in 3
assert_same_encode x, testname("single empty matches encode")

* Test 27.2: First observation empty
clear
set obs 10
gen str10 x = "val" + string(_n)
replace x = "" in 1
assert_same_encode x, testname("first empty matches encode")

* Test 27.3: Last observation empty
clear
set obs 10
gen str10 x = "val" + string(_n)
replace x = "" in 10
assert_same_encode x, testname("last empty matches encode")

* Test 27.4: Consecutive empties
clear
set obs 20
gen str10 x = "val" + string(_n)
replace x = "" in 5/10
assert_same_encode x, testname("consecutive empties match encode")

* Test 27.5: Bookend pattern (first and last empty)
clear
set obs 20
gen str10 x = "val" + string(_n)
replace x = "" in 1
replace x = "" in 20
assert_same_encode x, testname("bookend empties match encode")

* SECTION 28: Combined options tests

* Test 28.1: verbose with threads
clear
set obs 1000
gen str20 x = "category_" + string(mod(_n - 1, 10) + 1)
capture cencode x, generate(x_num) verbose threads(2)
local ok = (_rc == 0)
_ce_vs_encode "verbose with threads" x x_num `ok'
drop x_num

* Test 28.2: label with noextend (existing label)
clear
set obs 20
gen str10 x = "cat" + string(mod(_n - 1, 3) + 1)
capture label drop test_label
label define test_label 1 "cat1" 2 "cat2" 3 "cat3"
label copy test_label test_label_before, replace
capture cencode x, generate(x_num) label(test_label) noextend
local ok = (_rc == 0)
_ce_vs_encode "label with noextend" x x_num `ok' "" "noextend" test_label_before
label drop test_label_before
capture label drop test_label

* Test 28.3: if with threads
clear
set obs 1000
gen str10 x = "cat" + string(mod(_n - 1, 5) + 1)
gen flag = mod(_n, 2)
capture cencode x if flag == 1, generate(x_num) threads(2)
local ok = (_rc == 0)
_ce_vs_encode "if with threads" x x_num `ok' "if flag == 1"
drop x_num

* Test 28.4: in with verbose
clear
set obs 100
gen str10 x = "cat" + string(mod(_n - 1, 5) + 1)
capture cencode x in 1/50, generate(x_num) verbose
local ok = (_rc == 0)
_ce_vs_encode "in with verbose" x x_num `ok' "in 1/50"
drop x_num

* Test 28.5: replace with threads
clear
set obs 5000
gen str10 x = "cat" + string(mod(_n - 1, 20) + 1)
clonevar x_backup = x
capture cencode x, replace threads(4)
local ok = (_rc == 0)
_ce_vs_encode "replace with threads" x_backup x `ok'

* SECTION 29: strL variable type tests

* Test 29.1: Basic strL encoding
clear
set obs 10
gen strL x = "value_" + string(_n)
capture cencode x, generate(x_num)
local ok = (_rc == 0)
_ce_vs_encode "basic strL encoding" x x_num `ok'

* Test 29.2: strL with long content
clear
set obs 5
gen strL x = ""
replace x = "short" in 1
replace x = "a" * 500 + "_1" in 2
replace x = "b" * 500 + "_2" in 3
replace x = "c" * 500 + "_3" in 4
replace x = "medium length text" in 5
capture cencode x, generate(x_num)
local ok = (_rc == 0)
_ce_vs_encode "strL with long content" x x_num `ok'

* Test 29.3: strL comparison with encode
clear
set obs 20
gen strL x = "category_" + string(mod(_n - 1, 5) + 1)
capture label drop x_c
capture cencode x, generate(x_c)
local ok = (_rc == 0)
_ce_vs_encode "strL matches encode" x x_c `ok'

* SECTION: Intentional Error Tests
* These tests verify that cencode returns the same error codes as Stata's encode
* when given invalid inputs or error conditions.

* Variable doesn't exist
sysuse auto, clear
test_error_match, stata_cmd(encode nonexistent_var, generate(test)) ctools_cmd(cencode nonexistent_var, generate(test)) testname("nonexistent variable")

* Generate variable already exists
sysuse auto, clear
test_error_match, stata_cmd(encode make, generate(price)) ctools_cmd(cencode make, generate(price)) testname("generate var already exists")

* No generate option (missing required option)
sysuse auto, clear
test_error_match, stata_cmd(encode make) ctools_cmd(cencode make) testname("missing generate option")

* Numeric variable (encode expects string)
sysuse auto, clear
test_error_match, stata_cmd(encode price, generate(test)) ctools_cmd(cencode price, generate(test)) testname("numeric variable input")

* Empty dataset: encode accepts it, so cencode must give encode's output
clear
set obs 0
gen str10 x = ""
assert_same_encode x, testname("empty dataset matches encode")

* Compare observable metadata as well as codes and label definitions.
quietly do tests/stata/lib/coverage_helpers.do
foreach width in 1 9 40 200 {
    clear
    set obs 4
    gen long id=_n
    local repeated ""
    forvalues i=1/`width' {
        local repeated "`repeated'x"
    }
    gen str244 text="`repeated'"
    replace text="東京 café" in 2
    replace text="" in 4
    label variable text "Original text label"
    gen byte tail=1
    coverage_data, reference(encode text, gen(code)) ///
        candidate(cencode text, gen(code)) name("encode observed width `width' and metadata")
    coverage_data, reference(coverage_codec_replace text, command(encode)) ///
        candidate(cencode text, replace) name("encode replace width `width' and variable order")
}
clear
set obs 3
gen str8 text=""
coverage_data, reference(encode text, gen(code)) ///
    candidate(cencode text, gen(code)) name("encode all empty strings and format")
drop if _n>0
label variable text "Empty dataset source label"
coverage_data, reference(encode text, gen(code)) ///
    candidate(cencode text, gen(code)) name("encode zero observations and metadata")
coverage_data, reference(coverage_codec_replace text, command(encode)) ///
    candidate(cencode text, replace) name("encode zero observations with replace")

* DAT-05: strL values the plugin cannot read go to encode
clear
set obs 4
gen strL s = 3000 * "a" in 1
replace s = "b" in 2/3
replace s = "c" in 4
capture cencode s, gen(n)
local rc = _rc
encode s, gen(n2)
if !`rc' {
    quietly count if n != n2
    local nd = r(N)
}
else local nd = 1
if !`rc' & `nd' == 0 & "`: value label n'" == "n" & "`: format n'" == "`: format n2'" ///
    test_pass "DAT-05 strL value over 2,045 bytes"
else test_fail "DAT-05 strL value over 2,045 bytes" "rc=`rc'"
* DAT-03: the variable label is copied verbatim
clear
set obs 2
gen s = "a" + string(_n)
mata: st_varlabel("s", "Revenue in " + char(36) + "USD")
cencode s, gen(n1)
encode s, gen(n2)
mata: st_local("same", strofreal(st_varlabel("n1") == st_varlabel("n2")))
if `same' test_pass "DAT-03 variable label with a dollar sign"
else test_fail "DAT-03 variable label with a dollar sign" "label differs from encode"
* DATA-11: replace keeps the source's notes and characteristics
clear
set obs 3
gen s = "a" + string(_n)
note s: from source
char s[g3] kept
cencode s, replace
if "`: char s[note1]'" == "from source" & "`: char s[g3]'" == "kept" test_pass "DATA-11 cencode replace keeps notes and chars"
else test_fail "DATA-11 cencode replace keeps notes and chars" "lost"
* DATA-12: encode's error codes
clear
set obs 3
gen s = "a" + string(_n)
capture encode s, gen(n1) noextend
local rc_native = _rc
capture cencode s, gen(n2) noextend
if _rc == `rc_native' & `rc_native' == 198 test_pass "DATA-12 noextend without label()"
else test_fail "DATA-12 noextend without label()" "encode r(`rc_native'), cencode r(`=_rc')"
clear
set obs 70000
gen s = "v" + string(_n)
capture encode s, gen(n1)
local rc_native = _rc
capture cencode s, gen(n2)
if _rc == `rc_native' & `rc_native' == 134 test_pass "DATA-12 too many values"
else test_fail "DATA-12 too many values" "encode r(`rc_native'), cencode r(`=_rc')"

* ENC-01: encode leaves the caller's r() in place; cencode keeps it and adds
* r(N_unique) and r(N_vars). A failure leaves it too.
sysuse auto, clear
quietly summarize price
local mean = r(mean)
local sd = r(sd)
encode make, gen(native_code)
local native_ok = r(mean) == `mean' & r(sd) == `sd'
quietly summarize price
cencode make, gen(make_code)
if `native_ok' & r(mean) == `mean' & r(sd) == `sd' & r(N_unique) == 74 & r(N_vars) == 1 {
    test_pass "ENC-01 caller r() kept after cencode"
}
else test_fail "ENC-01 caller r() kept after cencode" "r(mean)=`r(mean)' r(N_unique)=`r(N_unique)'"
quietly summarize price
capture cencode price, gen(bad)
local rc = _rc
if `rc' == 107 & r(mean) == `mean' & r(sd) == `sd' test_pass "ENC-01 caller r() kept after a failure"
else test_fail "ENC-01 caller r() kept after a failure" "rc=`rc' r(mean)=`r(mean)'"
quietly summarize price
cencode make if price > r(mean), gen(rich) label(rich)
count if !missing(rich)
local n_rich = r(N)
count if price > `mean'
local ok = (`n_rich' == r(N))
_ce_vs_encode "ENC-01 if may name the caller's r()" make rich `ok' "if price > `mean'"
drop native_code make_code rich
noisily _ct_same_output "ENC-01 numeric source message" "encode price, gen(bad)" "cencode price, gen(bad)"

* SECTION: plugin protocol 3. A label too large for st_vlmodify() to install
* quickly comes back as a dataset to append (the sort order is restored), an
* existing label too long for a macro goes to the plugin in a file, strL
* values the plugin cannot read go to encode, and the outputs are written
* without initial values even with if or in.
capture program drop _ce3_same
program define _ce3_same
    args a b what
    capture assert `a' == `b' | (missing(`a') & missing(`b'))
    local values = !_rc
    local la : value label `a'
    local lb : value label `b'
    local labels = 0
    if "`la'" != "" & "`lb'" != "" {
        mata: st_vlload("`la'", __va = ., __ta = ""); st_vlload("`lb'", __vb = ., __tb = ""); ///
            st_local("labels", strofreal(rows(__va) == rows(__vb) & all(__va :== __vb) & all(__ta :== __tb)))
        capture mata: mata drop __va __vb __ta __tb
    }
    local formats = "`: format `a''" == "`: format `b''"
    if `values' & `labels' & `formats' test_pass "`what'"
    else test_fail "`what'" "values `values' labels `labels' formats `formats'"
end
clear
set obs 60000
generate long k = mod(_n * 7919, 20000)
generate str24 s = "id_" + string(k, "%05.0f") + "_" + string(mod(k, 7))
replace s = "" in 5/9
generate byte g = mod(_n, 4)
generate long pos = -_n
sort g pos
generate long at = _n
local sorted_by : sortedby
encode s, gen(n1)
cencode s, gen(c1)
_ce3_same n1 c1 "P3-01 20,000 categories (label dataset)"
if "`: sortedby'" == "`sorted_by'" & "`sorted_by'" == "g pos" test_pass "P3-01 sort order kept"
else test_fail "P3-01 sort order kept" "sortedby `: sortedby' (was `sorted_by')"
capture assert at == _n
if !_rc test_pass "P3-01 observations not moved"
else test_fail "P3-01 observations not moved" "order changed"
* An existing large label is extended in full
encode s in 1/15000, gen(t1) label(LB_n)
drop t1
label copy LB_n LB_c
label define LB_n 999999 "far away", add
label define LB_c 999999 "far away", add
encode s, gen(n2) label(LB_n)
cencode s, gen(c2) label(LB_c)
_ce3_same n2 c2 "P3-02 existing large label extended"
* An existing label too long for a macro
local L = max(12, ceil(c(macrolen) / 20000) + 8)
generate str`L' long_s = s + (`L' - 14) * "x" if s != ""
encode long_s in 1/40000, gen(t3) label(LM_n)
drop t3
label copy LM_n LM_c
encode long_s, gen(n3) label(LM_n)
cencode long_s, gen(c3) label(LM_c)
_ce3_same n3 c3 "P3-03 existing label longer than a macro"
* strL values the plugin cannot read
generate strL sl = s
replace sl = sl + 2100 * "z" in 11
encode sl, gen(n4)
cencode sl, gen(c4)
_ce3_same n4 c4 "P3-04 strL value over 2,045 bytes (encode)"
replace sl = s in 11
mata: st_sstore(12, "sl", "a" + char(0) + "b")
encode sl, gen(n5)
cencode sl, gen(c5)
_ce3_same n5 c5 "P3-05 binary strL value (encode)"
cencode sl in 13/60000, gen(c5b)
encode sl in 13/60000, gen(n5b)
_ce3_same n5b c5b "P3-06 strL read by the plugin, in"
* if / in: outputs created without initial values
encode s if g == 1 in 100/50000, gen(n6)
cencode s if g == 1 in 100/50000, gen(c6)
_ce3_same n6 c6 "P3-07 if and in"
encode s in 2/59990, gen(n7)
cencode s in 2/59990, gen(c7)
_ce3_same n7 c7 "P3-08 in"
capture assert missing(c7) in 1
local m1 = !_rc
capture assert missing(c7) in 59991/l
if `m1' & !_rc test_pass "P3-08 missing outside in"
else test_fail "P3-08 missing outside in" "values outside the range"
encode s if g == 9, gen(n8)
cencode s if g == 9, gen(c8)
capture assert missing(c8)
local ok = (_rc == 0)
_ce_vs_encode "P3-09 empty if: all missing" s c8 `ok' "if g == 9"
* Several variables, encode taking the middle one: the outputs keep their order
drop n* c*
capture label drop _all
generate strL bad = sl
encode s if g < 3, gen(o_a)
encode bad if g < 3, gen(o_b)
encode long_s if g < 3, gen(o_c)
unab before : _all
drop o_a o_b o_c
label drop o_a o_b o_c
cencode s bad long_s if g < 3, gen(o_a o_b o_c)
unab after : _all
if "`before'" == "`after'" test_pass "P3-10 output order with an encode fallback"
else test_fail "P3-10 output order with an encode fallback" "`after'"
drop o_a o_b o_c
label drop o_a o_b o_c
* Variables named like cencode's diagnostic scalars must not shadow them
foreach mode in generate replace extend {
    clear
    set obs 2
    gen str8 text = cond(_n == 1, "alpha", "beta")
    gen byte _cencode_n_unique = 0
    gen byte _cencode_n_new = 0
    foreach suffix in protocol fallback max_len time_parse time_load time_collect time_sort time_encode time_labels time_total threads_max openmp_enabled {
        gen str1 _cencode_`suffix' = "x"
    }
    if "`mode'" == "extend" {
        label define audit_label 7 "existing", replace
        cencode text, generate(value) label(audit_label) verbose
    }
    else if "`mode'" == "replace" {
        cencode text, replace verbose
        rename text value
    }
    else cencode text, generate(value) verbose
    decode value, generate(roundtrip)
    capture assert roundtrip == cond(_n == 1, "alpha", "beta")
    if !_rc test_pass "AUDIT-05 encode retains labels despite scalar-name variables: `mode'"
    else test_fail "AUDIT-05 encode retains labels despite scalar-name variables: `mode'" "decoded values differ from the source"
}
noi print_summary "cencode"
}

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
