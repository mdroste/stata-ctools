* cdecode against Stata's decode: options, data types and edge cases
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"

* _cd_vs_decode "name" source output ok ["if/in"] ["decode options"]
* Passes when ok is true and output holds, on every row, the strings decode
* gives source, in the same storage type.
capture program drop _cd_vs_decode
program define _cd_vs_decode
    args name src out ok qual dopts
    local why ""
    if !(`ok') local why "the check's own condition is false;"
    tempvar ref
    capture decode `src' `qual', generate(`ref') `dopts'
    if _rc local why "`why' decode r(`=_rc');"
    else {
        capture assert `out' == `ref'
        if _rc local why "`why' strings differ from decode's;"
        if "`: type `out''" != "`: type `ref''" ///
            local why "`why' type `: type `out'' (decode: `: type `ref'');"
    }
    capture drop `ref'
    if "`why'" == "" test_pass `"`name'"'
    else test_fail `"`name'"' "`why'"
end

quietly {

* SECTION 2: Basic functionality

* Test 2.2: Compare with decode
sysuse auto, clear
assert_same_decode foreign, testname("vs decode: foreign")

* Test 2.4: Variable with missing values
clear
set obs 20
gen byte x = _n
replace x = . in 1/5
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five" ///
    6 "six" 7 "seven" 8 "eight" 9 "nine" 10 "ten" ///
    11 "eleven" 12 "twelve" 13 "thirteen" 14 "fourteen" 15 "fifteen"
label values x x_lbl
assert_same_decode x, testname("vs decode: var with missings")

* Test 2.5: verbose option - verify correctness with verbose enabled
sysuse auto, clear
assert_same_decode foreign, testname("[syntax] verbose option") cdecodeopts(verbose)

* Test 2.6: threads option - verify correctness with threads(2)
assert_same_decode foreign, testname("[syntax] threads(2) option") cdecodeopts(threads(2))

* Test 2.7: Single observation
clear
set obs 1
gen byte x = 1
label define x_lbl 1 "one"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (x_str[1] == "one")
_cd_vs_decode "single observation" x x_str `ok'

* Test 2.8: Two observations
clear
set obs 2
gen byte x = _n
label define x_lbl 1 "first" 2 "second"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (x_str[1] == "first" & x_str[2] == "second")
_cd_vs_decode "two observations" x x_str `ok'

* Test 2.9: Many label values
clear
set obs 100
gen byte x = mod(_n - 1, 10) + 1
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five" ///
    6 "six" 7 "seven" 8 "eight" 9 "nine" 10 "ten"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == "one" & x == 1
local n1 = r(N)
count if x_str == "ten" & x == 10
local n10 = r(N)
local ok = (`n1' == 10 & `n10' == 10)
_cd_vs_decode "many label values" x x_str `ok'

* Test 2.10: Compare many labels with decode
clear
set obs 50
gen byte category = mod(_n - 1, 5) + 1
label define cat_lbl 1 "Alpha" 2 "Beta" 3 "Gamma" 4 "Delta" 5 "Epsilon"
label values category cat_lbl
assert_same_decode category, testname("vs decode: 5 categories")

* SECTION 3: Missing values

* Test 3.1: Missing numeric becomes empty string
clear
set obs 20
gen byte x = _n
replace x = . in 1/5
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five" ///
    6 "six" 7 "seven" 8 "eight" 9 "nine" 10 "ten" ///
    11 "eleven" 12 "twelve" 13 "thirteen" 14 "fourteen" 15 "fifteen" ///
    16 "sixteen" 17 "seventeen" 18 "eighteen" 19 "nineteen" 20 "twenty"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == "" & missing(x)
local n_empty = r(N)
count if missing(x)
local ok = (`n_empty' == r(N))
_cd_vs_decode "missing numeric -> empty string" x x_str `ok'

* Test 3.2: Non-missing values decoded
clear
set obs 20
gen byte x = _n
replace x = . in 1/5
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five" ///
    6 "six" 7 "seven" 8 "eight" 9 "nine" 10 "ten" ///
    11 "eleven" 12 "twelve" 13 "thirteen" 14 "fourteen" 15 "fifteen" ///
    16 "sixteen" 17 "seventeen" 18 "eighteen" 19 "nineteen" 20 "twenty"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str != "" & !missing(x)
local n_decoded = r(N)
count if !missing(x)
local ok = (`n_decoded' == r(N))
_cd_vs_decode "non-missing values decoded" x x_str `ok'

* Test 3.3: All missing values
clear
set obs 10
gen x = .
label define x_lbl 1 "one"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == ""
local ok = (r(N) == 10)
_cd_vs_decode "all missing -> all empty" x x_str `ok'

* Test 3.4: First observation missing
clear
set obs 10
gen byte x = _n
replace x = . in 1
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five" ///
    6 "six" 7 "seven" 8 "eight" 9 "nine" 10 "ten"
label values x x_lbl
cdecode x, generate(x_str)
local pass = (x_str[1] == "") & (x_str[2] == "two")
local ok = (`pass')
_cd_vs_decode "first observation missing" x x_str `ok'

* Test 3.5: Last observation missing
clear
set obs 10
gen byte x = _n
replace x = . in 10
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five" ///
    6 "six" 7 "seven" 8 "eight" 9 "nine" 10 "ten"
label values x x_lbl
cdecode x, generate(x_str)
local pass = (x_str[10] == "") & (x_str[9] == "nine")
local ok = (`pass')
_cd_vs_decode "last observation missing" x x_str `ok'

* Test 3.6: Alternating missing/non-missing
clear
set obs 20
gen byte x = cond(mod(_n, 2) == 0, 1, .)
label define x_lbl 1 "value"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == ""
local ok = (r(N) == 10)
_cd_vs_decode "alternating missing" x x_str `ok'

* Test 3.7: Extended missing values (.a, .b, etc.)
clear
set obs 5
gen x = .
replace x = .a in 1
replace x = .b in 2
replace x = .c in 3
replace x = 1 in 4
replace x = 2 in 5
label define x_lbl 1 "one" 2 "two"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == "" in 1/3
local ok = (r(N) == 3)
_cd_vs_decode "extended missing values" x x_str `ok'

* Test 3.8: Compare missing handling with decode
clear
set obs 30
gen byte x = mod(_n, 5) + 1
replace x = . if mod(_n, 6) == 0
label define x_lbl 1 "A" 2 "B" 3 "C" 4 "D" 5 "E"
label values x x_lbl
assert_same_decode x, testname("vs decode: missing values")

* Test 3.9: 90% missing
clear
set obs 100
gen byte x = cond(_n <= 10, mod(_n - 1, 5) + 1, .)
label define x_lbl 1 "a" 2 "b" 3 "c" 4 "d" 5 "e"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == ""
local ok = (r(N) == 90)
_cd_vs_decode "90% missing" x x_str `ok'

* Test 3.10: Only one non-missing
clear
set obs 100
gen byte x = .
replace x = 1 in 50
label define x_lbl 1 "singleton"
label values x x_lbl
cdecode x, generate(x_str)
local pass = (x_str[50] == "singleton") & (x_str[1] == "")
local ok = (`pass')
_cd_vs_decode "only one non-missing" x x_str `ok'

* SECTION 4: Unlabeled values

* Test 4.1: Value without label -> empty string
clear
set obs 5
gen byte x = _n
label define x_lbl 1 "one" 3 "three" 5 "five"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == "" & (x == 2 | x == 4)
local ok = (r(N) == 2)
_cd_vs_decode "unlabeled values -> empty" x x_str `ok'

* Test 4.2: Labeled values decoded
clear
set obs 5
gen byte x = _n
label define x_lbl 1 "one" 3 "three" 5 "five"
label values x x_lbl
cdecode x, generate(x_str)
local pass = (x_str[1] == "one") & (x_str[3] == "three") & (x_str[5] == "five")
local ok = (`pass')
_cd_vs_decode "labeled values decoded" x x_str `ok'

* Test 4.3: Compare unlabeled handling with decode
clear
set obs 10
gen byte x = _n
label define x_lbl 1 "one" 5 "five" 10 "ten"
label values x x_lbl
assert_same_decode x, testname("vs decode: sparse labels")

* Test 4.4: All values unlabeled
clear
set obs 5
gen byte x = _n
label define x_lbl 99 "not used"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == ""
local ok = (r(N) == 5)
_cd_vs_decode "all unlabeled -> all empty" x x_str `ok'

* Test 4.6: Zero labeled
clear
set obs 3
gen byte x = _n - 1  // 0, 1, 2
label define x_lbl 0 "zero" 1 "one" 2 "two"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (x_str[1] == "zero")
_cd_vs_decode "zero labeled" x x_str `ok'

* Test 4.7: Large label values
clear
set obs 3
gen int x = 1000 * _n
label define x_lbl 1000 "thousand" 2000 "two thousand" 3000 "three thousand"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (x_str[1] == "thousand" & x_str[3] == "three thousand")
_cd_vs_decode "large label values" x x_str `ok'

* Test 4.8: Mix of labeled, unlabeled, missing
clear
set obs 10
gen byte x = .
replace x = 1 in 1/3
replace x = 2 in 4/6
replace x = 3 in 7/8
label define x_lbl 1 "labeled_one" 3 "labeled_three"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == "labeled_one"
local n1 = r(N)
count if x_str == "" & x == 2
local n2 = r(N)
count if x_str == "" & missing(x)
local nm = r(N)
local ok = (`n1' == 3 & `n2' == 3 & `nm' == 2)
_cd_vs_decode "mix of labeled/unlabeled/missing" x x_str `ok'

* Test 4.9: Compare mixed with decode
clear
set obs 20
gen byte x = mod(_n, 5)
replace x = . if mod(_n, 7) == 0
label define x_lbl 0 "zero" 2 "two" 4 "four"
label values x x_lbl
assert_same_decode x, testname("vs decode: mixed labels")

* Test 4.10: Float values (non-integer)
clear
set obs 3
gen float x = _n + 0.5
label define x_lbl 1 "one" 2 "two" 3 "three"
label values x x_lbl
cdecode x, generate(x_str)
* Non-integer values won't match integer labels
count if x_str == ""
local ok = (r(N) == 3)
_cd_vs_decode "float values unlabeled" x x_str `ok'

* SECTION 5: if/in conditions

* Test 5.1: if condition subset
sysuse auto, clear
cdecode foreign if price > 10000, generate(foreign_str)
count if foreign_str != "" & price > 10000
local n_dec = r(N)
count if foreign_str == "" & price <= 10000
local n_empty = r(N)
count if price > 10000
local ok = (`n_dec' == r(N) & `n_empty' > 0)
_cd_vs_decode "if condition subset" foreign foreign_str `ok' "if price > 10000"
drop foreign_str

* Test 5.2: in range
cdecode foreign in 1/20, generate(foreign_str)
count if foreign_str != "" in 1/20
local in_range = r(N)
count if foreign_str == "" in 21/74
local out_range = r(N)
local ok = (`in_range' == 20 & `out_range' == 54)
_cd_vs_decode "in range" foreign foreign_str `ok' "in 1/20"
drop foreign_str

* Test 5.3: Empty if result
cdecode foreign if price > 100000, generate(foreign_str)
count if foreign_str != ""
local ok = (r(N) == 0)
_cd_vs_decode "empty if result" foreign foreign_str `ok' "if price > 100000"
drop foreign_str

* Test 5.4: if matches all
cdecode foreign if price > 0, generate(foreign_str)
count if foreign_str != ""
local ok = (r(N) == _N)
_cd_vs_decode "if matches all" foreign foreign_str `ok' "if price > 0"
drop foreign_str

* Test 5.6: Compare if with decode
assert_same_decode foreign, testname("vs decode: if price>8000") if2("price > 8000")

* Test 5.7: Compare in with decode
assert_same_decode foreign, testname("vs decode: in 1/30") in2("1/30")

* Test 5.8: Single observation in
cdecode foreign in 1/1, generate(foreign_str)
count if foreign_str != ""
local ok = (r(N) == 1)
_cd_vs_decode "single observation in" foreign foreign_str `ok' "in 1/1"
drop foreign_str

* Test 5.9: if with condition on another variable
cdecode foreign if price < 10000, generate(foreign_str)
* Should decode foreign where price < 10000
count if foreign_str != "" & price < 10000
local ok = (r(N) > 0)
_cd_vs_decode "if with condition on price" foreign foreign_str `ok' "if price < 10000"
drop foreign_str

* Test 5.10: in from middle
cdecode foreign in 30/50, generate(foreign_str)
count if foreign_str != "" in 30/50
local ok = (r(N) == 21)
_cd_vs_decode "in from middle" foreign foreign_str `ok' "in 30/50"
drop foreign_str

* SECTION 6: maxlength option

* Test 6.1: maxlength truncates long labels
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "this is a very long label" 2 "short" 3 "another long one here"
label values x x_lbl
cdecode x, generate(x_str) maxlength(10)
local ok = (strlen(x_str[1]) <= 10)
_cd_vs_decode "maxlength truncates" x x_str `ok' "" "maxlength(10)"

* Test 6.2: Short labels unaffected by maxlength
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "abc" 2 "de" 3 "f"
label values x x_lbl
cdecode x, generate(x_str) maxlength(100)
local ok = (x_str[1] == "abc" & x_str[2] == "de" & x_str[3] == "f")
_cd_vs_decode "short labels unaffected" x x_str `ok' "" "maxlength(100)"

* Test 6.3: maxlength(1)
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "alpha" 2 "beta" 3 "gamma"
label values x x_lbl
cdecode x, generate(x_str) maxlength(1)
local ok = (strlen(x_str[1]) == 1 & strlen(x_str[2]) == 1)
_cd_vs_decode "maxlength(1)" x x_str `ok' "" "maxlength(1)"

* Test 6.4: Compare maxlength with decode
clear
set obs 5
gen byte x = _n
label define x_lbl 1 "very long label text here" 2 "another long one" ///
    3 "short" 4 "medium length" 5 "x"
label values x x_lbl
assert_same_decode x, testname("vs decode: maxlength(5)") maxlength(5)

* Test 6.5: maxlength with exact length match
clear
set obs 1
gen byte x = 1
label define x_lbl 1 "exact"
label values x x_lbl
cdecode x, generate(x_str) maxlength(5)
local ok = (x_str[1] == "exact")
_cd_vs_decode "maxlength exact match" x x_str `ok' "" "maxlength(5)"

* Test 6.6: maxlength preserves prefix
clear
set obs 1
gen byte x = 1
label define x_lbl 1 "abcdefghij"
label values x x_lbl
cdecode x, generate(x_str) maxlength(5)
local ok = (x_str[1] == "abcde")
_cd_vs_decode "maxlength preserves prefix" x x_str `ok' "" "maxlength(5)"

* Test 6.7: Default determines width from labels
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "short" 2 "this is longer" 3 "x"
label values x x_lbl
cdecode x, generate(x_str)
* Should accommodate longest label
local ok = (strlen(x_str[2]) == strlen("this is longer"))
_cd_vs_decode "default width from labels" x x_str `ok'

* Test 6.8: maxlength larger than any label
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "a" 2 "bb" 3 "ccc"
label values x x_lbl
cdecode x, generate(x_str) maxlength(1000)
local ok = (x_str[1] == "a" & x_str[2] == "bb" & x_str[3] == "ccc")
_cd_vs_decode "maxlength larger than labels" x x_str `ok' "" "maxlength(1000)"

* Test 6.9: Compare various maxlength with decode
clear
set obs 10
gen byte x = mod(_n, 3) + 1
label define x_lbl 1 "category_one" 2 "category_two" 3 "category_three"
label values x x_lbl
assert_same_decode x, testname("vs decode: maxlength(8)") maxlength(8)

* Test 6.10: maxlength with empty strings (missing/unlabeled)
clear
set obs 5
gen byte x = _n
replace x = . in 5
label define x_lbl 1 "label" 3 "another"
label values x x_lbl
cdecode x, generate(x_str) maxlength(3)
* Check empty strings for missing and unlabeled
local ok = (x_str[2] == "" & x_str[4] == "" & x_str[5] == "")
_cd_vs_decode "maxlength with empties" x x_str `ok' "" "maxlength(3)"

* SECTION 7: Large datasets

* Test 7.1: 100k observations
clear
set obs 100000
gen byte category = mod(_n, 5) + 1
label define cat_lbl 1 "Alpha" 2 "Beta" 3 "Gamma" 4 "Delta" 5 "Epsilon"
label values category cat_lbl
capture cdecode category, generate(cat_str)
local ok = (_rc == 0)
if `ok' {
    count if cat_str == "Alpha"
    local ok = (r(N) == 20000)
}
_cd_vs_decode "100k observations" category cat_str `ok'

* Test 7.2: 500k observations - verify correctness on sample
clear
set obs 500000
gen byte category = mod(_n, 10) + 1
forvalues i = 1/10 {
    local lbl = "category_`i'"
    if `i' == 1 label define cat_lbl `i' "`lbl'"
    else label define cat_lbl `i' "`lbl'", add
}
label values category cat_lbl
assert_same_decode category, testname("500k observations")

* Test 7.3: 1M observations - verify correctness on sample
clear
set obs 1000000
gen byte category = mod(_n, 3) + 1
label define cat_lbl 1 "One" 2 "Two" 3 "Three"
label values category cat_lbl
assert_same_decode category, testname("1M observations")

* Test 7.4: Large with if condition
clear
set obs 500000
gen byte category = mod(_n, 5) + 1
gen byte flag = mod(_n, 2)
label define cat_lbl 1 "A" 2 "B" 3 "C" 4 "D" 5 "E"
label values category cat_lbl
cdecode category if flag == 1, generate(cat_str)
count if cat_str != ""
local ok = (r(N) == 250000)
_cd_vs_decode "large with if condition" category cat_str `ok' "if flag == 1"

* Test 7.5: Large with long labels
clear
set obs 100000
gen byte category = mod(_n, 5) + 1
label define cat_lbl 1 "This is a fairly long label for category one" ///
    2 "Another somewhat lengthy label text here" ///
    3 "Short" ///
    4 "Medium length label" ///
    5 "The fifth and final category with long text"
label values category cat_lbl
assert_same_decode category, testname("large with long labels")

* Test 7.6: Large with threads(4)
clear
set obs 500000
gen byte category = mod(_n, 5) + 1
label define cat_lbl 1 "A" 2 "B" 3 "C" 4 "D" 5 "E"
label values category cat_lbl
assert_same_decode category, testname("large with threads(4)") cdecodeopts(threads(4))

* Test 7.7: Large with many missing
clear
set obs 500000
gen byte category = cond(mod(_n, 10) == 0, mod(_n, 5) + 1, .)
label define cat_lbl 1 "A" 2 "B" 3 "C" 4 "D" 5 "E"
label values category cat_lbl
capture cdecode category, generate(cat_str)
local ok = (_rc == 0)
if `ok' {
    count if cat_str == ""
    local ok = (r(N) == 450000)
}
_cd_vs_decode "large with many missing" category cat_str `ok'

* Test 7.8: Large dataset, small sample
clear
set obs 1000000
gen byte category = mod(_n, 5) + 1
label define cat_lbl 1 "A" 2 "B" 3 "C" 4 "D" 5 "E"
label values category cat_lbl
cdecode category in 1/100, generate(cat_str)
count if cat_str != ""
local ok = (r(N) == 100)
_cd_vs_decode "large dataset, small sample" category cat_str `ok' "in 1/100"

* Test 7.9: 50 unique labels
clear
set obs 100000
gen byte category = mod(_n, 50) + 1
forvalues i = 1/50 {
    local lbl = "label_`i'"
    if `i' == 1 label define cat_lbl `i' "`lbl'"
    else label define cat_lbl `i' "`lbl'", add
}
label values category cat_lbl
capture cdecode category, generate(cat_str)
local ok = (_rc == 0)
if `ok' {
    count if cat_str == "label_1"
    local ok = (r(N) == 2000)
}
_cd_vs_decode "50 unique labels" category cat_str `ok'

* Test 7.10: Compare large dataset with decode
clear
set obs 50000
gen byte category = mod(_n, 5) + 1
label define cat_lbl 1 "One" 2 "Two" 3 "Three" 4 "Four" 5 "Five"
label values category cat_lbl
assert_same_decode category, testname("vs decode: 50k obs")

* SECTION 8: Special characters in labels

* Test 8.1: Spaces in labels
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "hello world" 2 "foo bar baz" 3 "a b c"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (x_str[1] == "hello world")
_cd_vs_decode "spaces in labels" x x_str `ok'

* Test 8.2: Leading/trailing spaces
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "  leading" 2 "trailing  " 3 "  both  "
label values x x_lbl
cdecode x, generate(x_str)
* Note: Stata's decode may trim spaces
assert_same_decode x, testname("vs decode: leading/trailing spaces")

* Test 8.3: Commas in labels
clear
set obs 2
gen byte x = _n
label define x_lbl 1 "one, two, three" 2 "a,b"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (strpos(x_str[1], ",") > 0)
_cd_vs_decode "commas in labels" x x_str `ok'

* Test 8.4: Parentheses and brackets
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "(parens)" 2 "[brackets]" 3 "{braces}"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (x_str[1] == "(parens)" & x_str[2] == "[brackets]")
_cd_vs_decode "parentheses and brackets" x x_str `ok'

* Test 8.5: Ampersand and percent
clear
set obs 2
gen byte x = _n
label define x_lbl 1 "A & B" 2 "50%"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (strpos(x_str[1], "&") > 0 & strpos(x_str[2], "%") > 0)
_cd_vs_decode "ampersand and percent" x x_str `ok'

* Test 8.6: Apostrophes
clear
set obs 2
gen byte x = _n
label define x_lbl 1 "don't" 2 "it's"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (strpos(x_str[1], "'") > 0)
_cd_vs_decode "apostrophes" x x_str `ok'

* Test 8.7: Slashes
clear
set obs 2
gen byte x = _n
label define x_lbl 1 "path/to/file" 2 "a\b"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (strpos(x_str[1], "/") > 0)
_cd_vs_decode "forward slashes" x x_str `ok'

* Test 8.8: Compare special chars with decode
clear
set obs 5
gen byte x = _n
label define x_lbl 1 "Hello!" 2 "#hashtag" 3 "$100" 4 "a+b=c" 5 "x*y"
label values x x_lbl
assert_same_decode x, testname("vs decode: special chars")

* Test 8.9: Dashes and underscores
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "with-dash" 2 "with_underscore" 3 "both-and_here"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (x_str[1] == "with-dash" & x_str[2] == "with_underscore")
_cd_vs_decode "dashes and underscores" x x_str `ok'

* Test 8.10: Mixed special characters
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "Item #1 (new)" 2 "50% off - sale!" 3 "A/B test: v2.0"
label values x x_lbl
cdecode x, generate(x_str)
assert_same_decode x, testname("vs decode: mixed special")

* SECTION 9: Real-world datasets

* Test 9.2: citytemp - division
sysuse citytemp, clear
assert_same_decode division, testname("citytemp: division")

* Test 9.3: census - region
sysuse census, clear
assert_same_decode region, testname("census: region")

* Test 9.4: nlswork - race
ctools_fixture nlswork, clear
assert_same_decode race, testname("nlswork: race")

* Test 9.5: nlswork - msp, which carries no value label: r(182)
assert_same_decode msp, testname("nlswork: msp") rc(182)

* Test 9.6: citytemp - region
sysuse citytemp, clear
assert_same_decode region, testname("citytemp: region")

* Test 9.7: pop2000 - agegrp
sysuse pop2000, clear
assert_same_decode agegrp, testname("pop2000: agegrp")

* Test 9.8: voter - candidat
sysuse voter, clear
assert_same_decode candidat, testname("voter: candidat")

* Test 9.9: voter - inc
assert_same_decode inc, testname("voter: inc")

* Test 9.10: bpwide - agegrp
sysuse bpwide, clear
assert_same_decode agegrp, testname("bpwide: agegrp")

* SECTION 10: Pathological data

* Test 10.1: All same value
clear
set obs 1000
gen byte x = 1
label define x_lbl 1 "constant"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == "constant"
local ok = (r(N) == 1000)
_cd_vs_decode "all same value" x x_str `ok'

* Test 10.2: All unique values (up to label limit)
clear
set obs 100
gen byte x = _n
forvalues i = 1/100 {
    local lbl = "val_`i'"
    if `i' == 1 label define x_lbl `i' "`lbl'"
    else label define x_lbl `i' "`lbl'", add
}
label values x x_lbl
cdecode x, generate(x_str)
count if x_str != ""
local ok = (r(N) == 100)
_cd_vs_decode "100 unique values" x x_str `ok'

* Test 10.3: Binary values
clear
set obs 1000
gen byte x = mod(_n, 2)
label define x_lbl 0 "No" 1 "Yes"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == "No"
local n_no = r(N)
count if x_str == "Yes"
local n_yes = r(N)
local ok = (`n_no' == 500 & `n_yes' == 500)
_cd_vs_decode "binary values" x x_str `ok'

* Test 10.4: Very long label text
clear
set obs 3
gen byte x = _n
local longtext = "a" * 200
label define x_lbl 1 "`longtext'" 2 "short" 3 "medium length"
label values x x_lbl
capture cdecode x, generate(x_str)
local ok = (_rc == 0)
if `ok' local ok = (x_str[1] == "`longtext'")
_cd_vs_decode "very long label text" x x_str `ok'

* Test 10.5: Bookend pattern
clear
set obs 100
gen byte x = cond(_n == 1 | _n == 100, 1, 2)
label define x_lbl 1 "bookend" 2 "middle"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (x_str[1] == "bookend" & x_str[100] == "bookend" & x_str[50] == "middle")
_cd_vs_decode "bookend pattern" x x_str `ok'

* Test 10.6: Cyclic pattern
clear
set obs 1000
gen byte x = mod(_n - 1, 7) + 1
forvalues i = 1/7 {
    local lbl = "cycle_`i'"
    if `i' == 1 label define x_lbl `i' "`lbl'"
    else label define x_lbl `i' "`lbl'", add
}
label values x x_lbl
assert_same_decode x, testname("cyclic pattern: every decoded label")

* Test 10.7: Sparse data (mostly missing)
clear
set obs 10000
gen byte x = cond(mod(_n, 100) == 0, 1, .)
label define x_lbl 1 "rare"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == "rare"
local ok = (r(N) == 100)
_cd_vs_decode "sparse data" x x_str `ok'

* Test 10.8: Shuffled data
clear
set obs 100
set seed 12345
gen byte x = mod(_n, 5) + 1
gen double shuffle = runiform()
sort shuffle
drop shuffle
label define x_lbl 1 "A" 2 "B" 3 "C" 4 "D" 5 "E"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == "A"
local ok = (r(N) == 20)
_cd_vs_decode "shuffled data" x x_str `ok'

* Test 10.9: Compare pathological with decode
clear
set obs 50
gen byte x = cond(mod(_n, 10) == 0, 1, cond(mod(_n, 10) == 5, ., 2))
label define x_lbl 1 "rare" 2 "common"
label values x x_lbl
assert_same_decode x, testname("vs decode: pathological")

* Test 10.10: Extreme value range
clear
set obs 5
gen int x = 1
replace x = -1000 in 1
replace x = -1 in 2
replace x = 0 in 3
replace x = 1 in 4
replace x = 1000 in 5
label define x_lbl -1000 "neg thousand" -1 "neg one" 0 "zero" 1 "one" 1000 "thousand"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (x_str[1] == "neg thousand" & x_str[3] == "zero" & x_str[5] == "thousand")
_cd_vs_decode "extreme value range" x x_str `ok'

* SECTION 11: Error handling

* Test 11.1: Generate var exists
sysuse auto, clear
gen foreign_str = "test"
capture cdecode foreign, generate(foreign_str)
if _rc == 110 test_pass "error: generate var exists"
else test_fail "var exists" "expected rc=110, got `=_rc'"

* Test 11.5: Empty dataset - compare with Stata's decode
clear
set obs 0
gen byte x = .
label define x_lbl 1 "one"
label values x x_lbl
assert_same_decode x, testname("empty dataset - matches Stata behavior")

* SECTION 12: Consistency/round-trip

* Test 12.1: Round-trip: encode's codes back through cdecode
sysuse auto, clear
encode make, generate(make_num)
cdecode make_num, generate(make_back)
capture assert make_back == make
local ok = (_rc == 0)
_cd_vs_decode "round-trip encode/decode" make_num make_back `ok'

* Test 12.2: Round-trip cencode then cdecode
sysuse auto, clear
cencode make, generate(make_num)
cdecode make_num, generate(make_back)
capture assert make_back == make
local ok = (_rc == 0)
_cd_vs_decode "round-trip cencode/cdecode" make_num make_back `ok'

* SECTION 13: Comprehensive sysuse/webuse dataset tests

* educ99gdp dataset: it has no labeled variable, so country is encoded first
sysuse educ99gdp, clear
encode country, generate(country_code)
assert_same_decode country_code, testname("educ99gdp: country, encoded")

* nlsw88 dataset - comprehensive labeled variables
ctools_fixture nlsw88, clear
assert_same_decode race, testname("nlsw88: race")
assert_same_decode occupation, testname("nlsw88: occupation")
assert_same_decode industry, testname("nlsw88: industry")
assert_same_decode married, testname("nlsw88: married")
assert_same_decode collgrad, testname("nlsw88: collgrad")
assert_same_decode union, testname("nlsw88: union")
assert_same_decode south, testname("nlsw88: south")
assert_same_decode smsa, testname("nlsw88: smsa")
assert_same_decode c_city, testname("nlsw88: c_city")

* nlswork dataset - panel data with labels
ctools_fixture nlswork, clear
* These carry no value label: both commands must refuse them with r(182)
assert_same_decode nev_mar, testname("nlswork: nev_mar") rc(182)
assert_same_decode collgrad, testname("nlswork: collgrad") rc(182)
assert_same_decode union, testname("nlswork: union") rc(182)
assert_same_decode south, testname("nlswork: south") rc(182)

* grunfeld dataset: company carries no value label, so one is attached
ctools_fixture grunfeld, clear
forvalues i = 1/10 {
    label define company_lbl `i' "Company `i'", add
}
label values company company_lbl
assert_same_decode company, testname("grunfeld: company")

* lifeexp dataset
ctools_fixture lifeexp, clear
assert_same_decode region, testname("lifeexp: region")

* SECTION 14: Pathological label edge cases - Special characters

* Labels with embedded quotes
clear
set obs 3
gen byte x = _n
label define x_lbl 1 `"He said "hello""' 2 `"She's here"' 3 `"It's "fine""'
label values x x_lbl
assert_same_decode x, testname("labels with quotes")

* Labels with commas
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "Smith, John" 2 "Doe, Jane" 3 "one, two, three"
label values x x_lbl
assert_same_decode x, testname("labels with commas")

* Labels with tabs
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "col1	col2" 2 "tab	here" 3 "no tab"
label values x x_lbl
assert_same_decode x, testname("labels with tabs")

* Labels with semicolons and colons
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "time: 12:30" 2 "list; item; another" 3 "a:b;c"
label values x x_lbl
assert_same_decode x, testname("labels with semicolons/colons")

* Labels with special symbols
clear
set obs 5
gen byte x = _n
label define x_lbl 1 "100% done" 2 "A & B" 3 "$500" 4 "#hashtag" 5 "@mention"
label values x x_lbl
assert_same_decode x, testname("labels with special symbols")

* Labels with parentheses and brackets
clear
set obs 4
gen byte x = _n
label define x_lbl 1 "(parentheses)" 2 "[brackets]" 3 "{braces}" 4 "<angles>"
label values x x_lbl
assert_same_decode x, testname("labels with brackets")

* Labels with slashes
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "path/to/file" 2 "a\b\c" 3 "yes/no"
label values x x_lbl
assert_same_decode x, testname("labels with slashes")

* Labels with math operators
clear
set obs 4
gen byte x = _n
label define x_lbl 1 "a+b=c" 2 "x-y" 3 "a*b" 4 "x/y"
label values x x_lbl
assert_same_decode x, testname("labels with math operators")

* SECTION 15: Pathological labels - Leading/trailing spaces

* Labels with leading spaces
clear
set obs 3
gen byte x = _n
label define x_lbl 1 " leading" 2 "  double leading" 3 "   triple leading"
label values x x_lbl
assert_same_decode x, testname("labels with leading spaces")

* Labels with trailing spaces
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "trailing " 2 "trailing  " 3 "trailing   "
label values x x_lbl
assert_same_decode x, testname("labels with trailing spaces")

* Labels with both leading and trailing spaces
clear
set obs 3
gen byte x = _n
label define x_lbl 1 " both " 2 "  both  " 3 "   both   "
label values x x_lbl
assert_same_decode x, testname("labels with both lead/trail spaces")

* Labels with multiple internal spaces
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "hello  world" 2 "a   b   c" 3 "lots    of    space"
label values x x_lbl
assert_same_decode x, testname("labels with internal spaces")

* Labels that are only whitespace
clear
set obs 3
gen byte x = _n
label define x_lbl 1 " " 2 "  " 3 "   "
label values x x_lbl
assert_same_decode x, testname("labels with only whitespace")

* SECTION 16: Pathological labels - Long labels

* Labels near 80 character limit
clear
set obs 3
gen byte x = _n
local lbl75 = "a" * 75
local lbl79 = "b" * 79
local lbl80 = "c" * 80
label define x_lbl 1 "`lbl75'" 2 "`lbl79'" 3 "`lbl80'"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (strlen(x_str[3]) == 80)
_cd_vs_decode "labels at 80 char limit" x x_str `ok'

* Mix of short and long labels
clear
set obs 4
gen byte x = _n
local long70 = "x" * 70
label define x_lbl 1 "a" 2 "`long70'" 3 "bc" 4 "longer label here"
label values x x_lbl
assert_same_decode x, testname("mixed short and long labels")

* Very long labels with special characters
clear
set obs 2
gen byte x = _n
local mixed_long = "a,b c:d;e" * 7
label define x_lbl 1 "`mixed_long'" 2 "short"
label values x x_lbl
assert_same_decode x, testname("long labels with special chars")

* SECTION 17: Pathological labels - Empty and unusual labels

* Empty label text
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "" 2 "not empty" 3 ""
label values x x_lbl
cdecode x, generate(x_str)
local ok = (x_str[1] == "" & x_str[2] == "not empty" & x_str[3] == "")
_cd_vs_decode "empty label text" x x_str `ok'

* Single character labels
clear
set obs 5
gen byte x = _n
label define x_lbl 1 "a" 2 "b" 3 "1" 4 " " 5 "."
label values x x_lbl
assert_same_decode x, testname("single character labels")

* Numeric-looking labels
clear
set obs 4
gen byte x = _n
label define x_lbl 1 "123" 2 "45.67" 3 "-89" 4 "1e10"
label values x x_lbl
assert_same_decode x, testname("numeric-looking labels")

* SECTION 18: Pathological labels - Unicode/international characters

* Basic Latin extended characters
clear
set obs 4
gen byte x = _n
label define x_lbl 1 "José García" 2 "François Müller" 3 "Søren Jensen" 4 "Café Crème"
label values x x_lbl
assert_same_decode x, testname("basic Latin extended")

* German characters
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "München" 2 "Düsseldorf" 3 "Straße"
label values x x_lbl
assert_same_decode x, testname("German characters")

* Mixed ASCII and extended
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "Mix: A-Z and café" 2 "123 straße" 3 "José #1"
label values x x_lbl
assert_same_decode x, testname("mixed ASCII and extended")

* SECTION 19: Pathological labels - Gap values (non-consecutive)

* Simple gaps
clear
set obs 5
gen byte x = 1 in 1
replace x = 2 in 2
replace x = 5 in 3
replace x = 10 in 4
replace x = 20 in 5
label define x_lbl 1 "one" 2 "two" 5 "five" 10 "ten" 20 "twenty"
label values x x_lbl
cdecode x, generate(x_str)
local ok = (x_str[1] == "one" & x_str[3] == "five" & x_str[5] == "twenty")
_cd_vs_decode "labels with gaps (non-consecutive values)" x x_str `ok'

* Large gaps
clear
set obs 4
gen int x = 1 in 1
replace x = 100 in 2
replace x = 1000 in 3
replace x = 10000 in 4
label define x_lbl 1 "tiny" 100 "hundred" 1000 "thousand" 10000 "ten thousand"
label values x x_lbl
assert_same_decode x, testname("large gaps in values")

* Random-looking value assignments
clear
set obs 5
gen int x = 7 in 1
replace x = 23 in 2
replace x = 42 in 3
replace x = 99 in 4
replace x = 137 in 5
label define x_lbl 7 "lucky" 23 "jordan" 42 "answer" 99 "gretzky" 137 "fine structure"
label values x x_lbl
assert_same_decode x, testname("random value assignments")

* SECTION 20: Pathological labels - Negative values

* Simple negative values
clear
set obs 5
gen int x = -2 in 1
replace x = -1 in 2
replace x = 0 in 3
replace x = 1 in 4
replace x = 2 in 5
label define x_lbl -2 "minus two" -1 "minus one" 0 "zero" 1 "one" 2 "two"
label values x x_lbl
assert_same_decode x, testname("negative values labeled")

* Large negative values
clear
set obs 4
gen int x = -1000 in 1
replace x = -100 in 2
replace x = -10 in 3
replace x = -1 in 4
label define x_lbl -1000 "neg thousand" -100 "neg hundred" -10 "neg ten" -1 "neg one"
label values x x_lbl
assert_same_decode x, testname("large negative values")

* Mix of negative and positive
clear
set obs 6
gen int x = -999 in 1
replace x = -1 in 2
replace x = 0 in 3
replace x = 1 in 4
replace x = 999 in 5
replace x = . in 6
label define x_lbl -999 "min" -1 "neg" 0 "zero" 1 "pos" 999 "max"
label values x x_lbl
assert_same_decode x, testname("mixed negative/positive with missing")

* Only negative values
clear
set obs 5
gen int x = -1 * _n
label define x_lbl -1 "one" -2 "two" -3 "three" -4 "four" -5 "five"
label values x x_lbl
assert_same_decode x, testname("only negative values")

* SECTION 21: Pathological labels - Very large number of labels

* 100 unique label values
clear
set obs 100
gen byte x = _n
forvalues i = 1/100 {
    local lbl = "label_`i'"
    if `i' == 1 label define x_lbl `i' "`lbl'"
    else label define x_lbl `i' "`lbl'", add
}
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == "label_1"
local n1 = r(N)
count if x_str == "label_100"
local n100 = r(N)
local ok = (`n1' == 1 & `n100' == 1)
_cd_vs_decode "100 unique labels" x x_str `ok'

* 500 unique label values (using int to hold values)
clear
set obs 500
gen int x = _n
forvalues i = 1/500 {
    local lbl = "cat_`i'"
    if `i' == 1 label define x_lbl `i' "`lbl'"
    else label define x_lbl `i' "`lbl'", add
}
label values x x_lbl
capture cdecode x, generate(x_str)
local ok = (_rc == 0)
if `ok' {
    count if x_str == "cat_1"
    local n1 = r(N)
    count if x_str == "cat_500"
    local ok = (`n1' == 1 & r(N) == 1)
}
_cd_vs_decode "500 unique labels" x x_str `ok'

* Compare 200 labels with decode
clear
set obs 200
gen int x = _n
forvalues i = 1/200 {
    local lbl = "item_`i'"
    if `i' == 1 label define x_lbl `i' "`lbl'"
    else label define x_lbl `i' "`lbl'", add
}
label values x x_lbl
assert_same_decode x, testname("vs decode: 200 unique labels")

* SECTION 22: Missing value handling - Extended missing

* All extended missing values (.a through .z)
clear
set obs 28
gen x = .
replace x = .a in 1
replace x = .b in 2
replace x = .c in 3
replace x = .d in 4
replace x = .e in 5
replace x = .f in 6
replace x = .g in 7
replace x = .h in 8
replace x = .i in 9
replace x = .j in 10
replace x = .k in 11
replace x = .l in 12
replace x = .m in 13
replace x = .n in 14
replace x = .o in 15
replace x = .p in 16
replace x = .q in 17
replace x = .r in 18
replace x = .s in 19
replace x = .t in 20
replace x = .u in 21
replace x = .v in 22
replace x = .w in 23
replace x = .x in 24
replace x = .y in 25
replace x = .z in 26
replace x = 1 in 27
replace x = 2 in 28
label define x_lbl 1 "one" 2 "two"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == "" in 1/26
local n_empty = r(N)
count if x_str != "" in 27/28
local n_filled = r(N)
local ok = (`n_empty' == 26 & `n_filled' == 2)
_cd_vs_decode "all extended missing values (.a-.z)" x x_str `ok'

* Mixed extended missing
clear
set obs 10
gen x = _n
replace x = .a in 2
replace x = .z in 5
replace x = . in 8
label define x_lbl 1 "one" 3 "three" 4 "four" 6 "six" 7 "seven" 9 "nine" 10 "ten"
label values x x_lbl
assert_same_decode x, testname("vs decode: mixed extended missing")

* Alternating missing pattern
clear
set obs 20
gen x = .
forvalues i = 1(2)20 {
    replace x = `i' in `i'
}
forvalues i = 1/10 {
    local lbl = "val_`=`i'*2-1'"
    local val = `i' * 2 - 1
    if `i' == 1 label define x_lbl `val' "`lbl'"
    else label define x_lbl `val' "`lbl'", add
}
label values x x_lbl
assert_same_decode x, testname("alternating missing pattern")

* All missing values (stress test)
clear
set obs 1000
gen x = .
label define x_lbl 1 "one"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == ""
local ok = (r(N) == 1000)
_cd_vs_decode "all missing (1000 obs)" x x_str `ok'

* SECTION 23: Numeric type coverage

* byte variable with labels
clear
set obs 10
gen byte x = mod(_n - 1, 5) + 1
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five"
label values x x_lbl
assert_same_decode x, testname("byte variable")

* int variable with labels
clear
set obs 10
gen int x = mod(_n - 1, 5) + 1000
label define x_lbl 1000 "thousand" 1001 "thousand one" 1002 "thousand two" 1003 "thousand three" 1004 "thousand four"
label values x x_lbl
assert_same_decode x, testname("int variable")

* long variable with labels
clear
set obs 10
gen long x = mod(_n - 1, 5) + 100000
label define x_lbl 100000 "100k" 100001 "100k+1" 100002 "100k+2" 100003 "100k+3" 100004 "100k+4"
label values x x_lbl
assert_same_decode x, testname("long variable")

* float variable (unusual but allowed)
clear
set obs 5
gen float x = _n
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five"
label values x x_lbl
assert_same_decode x, testname("float variable (integer values)")

* double variable (unusual but allowed)
clear
set obs 5
gen double x = _n
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five"
label values x x_lbl
assert_same_decode x, testname("double variable (integer values)")

* byte at boundaries
clear
set obs 3
gen byte x = -127 in 1
replace x = 0 in 2
replace x = 100 in 3
label define x_lbl -127 "min byte" 0 "zero" 100 "hundred"
label values x x_lbl
assert_same_decode x, testname("byte at boundaries")

* int at boundaries
clear
set obs 3
gen int x = -32767 in 1
replace x = 0 in 2
replace x = 32740 in 3
label define x_lbl -32767 "min int" 0 "zero" 32740 "near max int"
label values x x_lbl
assert_same_decode x, testname("int at boundaries")

* SECTION 24: maxlength option comprehensive tests

* maxlength(1) - minimal truncation
clear
set obs 5
gen byte x = _n
label define x_lbl 1 "alpha" 2 "beta" 3 "gamma" 4 "delta" 5 "epsilon"
label values x x_lbl
cdecode x, generate(x_str) maxlength(1)
local ok = (x_str[1] == "a" & x_str[2] == "b" & x_str[3] == "g")
_cd_vs_decode "maxlength(1) on five labels" x x_str `ok' "" "maxlength(1)"

* maxlength(2)
clear
set obs 5
gen byte x = _n
label define x_lbl 1 "alpha" 2 "beta" 3 "gamma" 4 "delta" 5 "epsilon"
label values x x_lbl
assert_same_decode x, testname("vs decode: maxlength(2)") maxlength(2)

* maxlength(3)
clear
set obs 5
gen byte x = _n
label define x_lbl 1 "alpha" 2 "beta" 3 "gamma" 4 "delta" 5 "epsilon"
label values x x_lbl
assert_same_decode x, testname("vs decode: maxlength(3)") maxlength(3)

* maxlength(10)
clear
set obs 5
gen byte x = _n
label define x_lbl 1 "this is very long" 2 "short" 3 "medium text" 4 "another long one" 5 "tiny"
label values x x_lbl
assert_same_decode x, testname("vs decode: maxlength(10)") maxlength(10)

* maxlength(20)
clear
set obs 5
gen byte x = _n
local long30 = "a" * 30
label define x_lbl 1 "`long30'" 2 "short" 3 "medium" 4 "`long30'" 5 "x"
label values x x_lbl
assert_same_decode x, testname("vs decode: maxlength(20)") maxlength(20)

* maxlength(50)
clear
set obs 3
gen byte x = _n
local long70 = "b" * 70
label define x_lbl 1 "`long70'" 2 "short" 3 "`long70'"
label values x x_lbl
assert_same_decode x, testname("vs decode: maxlength(50)") maxlength(50)

* maxlength exactly matching label length
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "exact" 2 "match" 3 "five!"
label values x x_lbl
cdecode x, generate(x_str) maxlength(5)
local ok = (x_str[1] == "exact" & x_str[2] == "match" & x_str[3] == "five!")
_cd_vs_decode "maxlength equal to every label length" x x_str `ok' "" "maxlength(5)"

* maxlength with empty labels
clear
set obs 4
gen byte x = _n
label define x_lbl 1 "" 2 "a" 3 "" 4 "test"
label values x x_lbl
assert_same_decode x, testname("vs decode: maxlength with empty") maxlength(2)

* Large maxlength (no truncation)
clear
set obs 3
gen byte x = _n
label define x_lbl 1 "short" 2 "medium length" 3 "this is a bit longer"
label values x x_lbl
assert_same_decode x, testname("vs decode: maxlength(100) no truncation") maxlength(100)

* SECTION 25: Large datasets

* 10K observations with few unique values
clear
set obs 10000
gen byte category = mod(_n, 5) + 1
label define cat_lbl 1 "Category A" 2 "Category B" 3 "Category C" 4 "Category D" 5 "Category E"
label values category cat_lbl
capture cdecode category, generate(cat_str)
local ok = (_rc == 0)
if `ok' {
    count if cat_str == "Category A"
    local ok = (r(N) == 2000)
}
_cd_vs_decode "10K obs, 5 unique values" category cat_str `ok'

* 50K observations
clear
set obs 50000
gen byte category = mod(_n, 10) + 1
forvalues i = 1/10 {
    local lbl = "item_`i'"
    if `i' == 1 label define cat_lbl `i' "`lbl'"
    else label define cat_lbl `i' "`lbl'", add
}
label values category cat_lbl
capture cdecode category, generate(cat_str)
local ok = (_rc == 0)
_cd_vs_decode "50K observations" category cat_str `ok'

* 100K observations
clear
set obs 100000
gen byte category = mod(_n, 20) + 1
forvalues i = 1/20 {
    local lbl = "label_`i'"
    if `i' == 1 label define cat_lbl `i' "`lbl'"
    else label define cat_lbl `i' "`lbl'", add
}
label values category cat_lbl
capture cdecode category, generate(cat_str)
local ok = (_rc == 0)
if `ok' {
    count if cat_str == "label_1"
    local ok = (r(N) == 5000)
}
_cd_vs_decode "100K observations" category cat_str `ok'

* Large with many unique values (100 labels)
clear
set obs 50000
gen int category = mod(_n, 100) + 1
forvalues i = 1/100 {
    local lbl = "category_`i'"
    if `i' == 1 label define cat_lbl `i' "`lbl'"
    else label define cat_lbl `i' "`lbl'", add
}
label values category cat_lbl
capture cdecode category, generate(cat_str)
local ok = (_rc == 0)
if `ok' {
    count if cat_str == "category_1"
    local ok = (r(N) == 500)
}
_cd_vs_decode "50K obs, 100 unique values" category cat_str `ok'

* Large with missing values
clear
set obs 100000
gen byte category = mod(_n, 10) + 1
replace category = . if mod(_n, 5) == 0
label define cat_lbl 1 "A" 2 "B" 3 "C" 4 "D" 5 "E" 6 "F" 7 "G" 8 "H" 9 "I" 10 "J"
label values category cat_lbl
capture cdecode category, generate(cat_str)
local ok = (_rc == 0)
if `ok' {
    count if cat_str == ""
    local ok = (r(N) == 20000)
}
_cd_vs_decode "100K with 20% missing" category cat_str `ok'

* Large dataset comparison with decode
clear
set obs 20000
gen byte category = mod(_n, 5) + 1
label define cat_lbl 1 "Alpha" 2 "Beta" 3 "Gamma" 4 "Delta" 5 "Epsilon"
label values category cat_lbl
assert_same_decode category, testname("vs decode: 20K observations")

* SECTION 26: if/in conditions comprehensive

* if with numeric comparison
clear
set obs 100
gen byte x = mod(_n - 1, 5) + 1
gen value = runiform()
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five"
label values x x_lbl
cdecode x if value > 0.5, generate(x_str)
count if x_str != "" & value > 0.5
local n_dec = r(N)
count if x_str == "" & value <= 0.5
local n_empty = r(N)
local ok = (`n_dec' > 0 & `n_empty' > 0)
_cd_vs_decode "if with numeric comparison" x x_str `ok' "if value > 0.5"

* if with string comparison (on another variable)
clear
set obs 50
gen byte x = mod(_n - 1, 5) + 1
gen str10 group = cond(mod(_n, 2) == 0, "even", "odd")
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five"
label values x x_lbl
cdecode x if group == "even", generate(x_str)
count if x_str != "" & group == "even"
local ok = (r(N) == 25)
_cd_vs_decode "if with string comparison" x x_str `ok' `"if group == "even""'

* in first 10
clear
set obs 100
gen byte x = mod(_n - 1, 5) + 1
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five"
label values x x_lbl
cdecode x in 1/10, generate(x_str)
count if x_str != ""
local ok = (r(N) == 10)
_cd_vs_decode "in first 10" x x_str `ok' "in 1/10"

* in last 10
clear
set obs 100
gen byte x = mod(_n - 1, 5) + 1
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five"
label values x x_lbl
cdecode x in 91/100, generate(x_str)
count if x_str != "" in 91/100
local ok = (r(N) == 10)
_cd_vs_decode "in last 10" x x_str `ok' "in 91/100"

* in middle range
clear
set obs 100
gen byte x = mod(_n - 1, 5) + 1
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five"
label values x x_lbl
cdecode x in 40/60, generate(x_str)
count if x_str != ""
local ok = (r(N) == 21)
_cd_vs_decode "in middle range" x x_str `ok' "in 40/60"

* Combined if and in - compare with decode
sysuse auto, clear
assert_same_decode foreign, testname("vs decode: if mpg>20 in 1/50") if2("mpg > 20") in2("1/50")

* Complex if condition
sysuse auto, clear
assert_same_decode foreign, testname("vs decode: complex if") if2("price > 5000 & mpg < 25")

* in with single observation
clear
set obs 100
gen byte x = mod(_n - 1, 5) + 1
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five"
label values x x_lbl
cdecode x in 50/50, generate(x_str)
count if x_str != ""
local ok = (r(N) == 1)
_cd_vs_decode "in single observation" x x_str `ok' "in 50/50"

* if that matches no observations
clear
set obs 50
gen byte x = mod(_n - 1, 5) + 1
gen value = _n
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five"
label values x x_lbl
cdecode x if value > 1000, generate(x_str)
count if x_str != ""
local ok = (r(N) == 0)
_cd_vs_decode "if matches no observations" x x_str `ok' "if value > 1000"

* if and in on large dataset
clear
set obs 50000
gen byte x = mod(_n - 1, 10) + 1
gen value = runiform()
forvalues i = 1/10 {
    if `i' == 1 label define x_lbl `i' "cat_`i'"
    else label define x_lbl `i' "cat_`i'", add
}
label values x x_lbl
assert_same_decode x, if2("value > 0.9") in2("1/25000") ///
    testname("if and in on large dataset: exact rows and labels")

* SECTION 27: Replace option tests

* Test 27.1: Replace basic functionality
sysuse auto, clear
capture drop foreign_backup
clonevar foreign_backup = foreign
cdecode foreign, replace
capture confirm string variable foreign
local ok = (_rc == 0)
_cd_vs_decode "replace converts to string" foreign_backup foreign `ok'

* Test 27.2: Replace preserves value label text
sysuse auto, clear
count if foreign == 0
local n_domestic = r(N)
count if foreign == 1
local n_foreign = r(N)
clonevar foreign_backup = foreign
cdecode foreign, replace
count if foreign == "Domestic"
local n_domestic_str = r(N)
count if foreign == "Foreign"
local n_foreign_str = r(N)
local ok = (`n_domestic' == `n_domestic_str' & `n_foreign' == `n_foreign_str')
_cd_vs_decode "replace preserves label text" foreign_backup foreign `ok'

* Test 27.3: Replace vs decode comparison
sysuse auto, clear
clonevar foreign_c = foreign
cdecode foreign_c, replace
_cd_vs_decode "replace matches decode" foreign foreign_c 1
drop foreign_c

* Test 27.4: Replace with missing values
clear
set obs 20
gen byte x = _n
replace x = . in 1/5
label define x_lbl 1 "one" 2 "two" 3 "three" 4 "four" 5 "five" ///
    6 "six" 7 "seven" 8 "eight" 9 "nine" 10 "ten" ///
    11 "eleven" 12 "twelve" 13 "thirteen" 14 "fourteen" 15 "fifteen" ///
    16 "sixteen" 17 "seventeen" 18 "eighteen" 19 "nineteen" 20 "twenty"
label values x x_lbl
clonevar x_backup = x
cdecode x, replace
count if x == "" & missing(x_backup)
local ok = (r(N) == 5)
_cd_vs_decode "replace handles missings" x_backup x `ok'

* Test 27.5: Replace with if condition
sysuse auto, clear
clonevar foreign_backup = foreign
cdecode foreign if price > 10000, replace
capture confirm string variable foreign
local ok = (_rc == 0)
_cd_vs_decode "replace with if condition" foreign_backup foreign `ok' "if price > 10000"

* Test 27.6: Replace with in range
sysuse auto, clear
clonevar foreign_backup = foreign
cdecode foreign in 1/30, replace
capture confirm string variable foreign
local ok = (_rc == 0)
_cd_vs_decode "replace with in range" foreign_backup foreign `ok' "in 1/30"

* Test 27.7: Replace with maxlength
clear
set obs 5
gen byte x = _n
label define x_lbl 1 "very long label text here" 2 "another long one" ///
    3 "short" 4 "medium length" 5 "x"
label values x x_lbl
clonevar x_backup = x
cdecode x, replace maxlength(5)
_cd_vs_decode "replace with maxlength" x_backup x 1 "" "maxlength(5)"

* SECTION 28: Multiple variables (varlist) tests

* Test 28.2: Two variables comparison with decode
sysuse citytemp, clear
cdecode region division, generate(region_c division_c)
decode region, generate(region_s)
decode division, generate(division_s)
count if region_c != region_s
local n1 = r(N)
count if division_c != division_s
local n2 = r(N)
local same = ("`: type region_c'" == "`: type region_s'" & "`: type division_c'" == "`: type division_s'")
if `n1' == 0 & `n2' == 0 & `same' test_pass "two variables match decode"
else test_fail "two vars decode" "region diff=`n1' division diff=`n2'"
drop region_c division_c region_s division_s

* Test 28.3: Synthetic dataset with three labeled variables
clear
set obs 30
gen byte a = mod(_n - 1, 3) + 1
gen byte b = mod(_n - 1, 4) + 1
gen byte c = mod(_n - 1, 5) + 1
label define a_lbl 1 "alpha" 2 "beta" 3 "gamma"
label define b_lbl 1 "one" 2 "two" 3 "three" 4 "four"
label define c_lbl 1 "first" 2 "second" 3 "third" 4 "fourth" 5 "fifth"
label values a a_lbl
label values b b_lbl
label values c c_lbl
cdecode a b c, generate(a_str b_str c_str)
decode a, generate(a_s)
decode b, generate(b_s)
decode c, generate(c_s)
count if a_str != a_s
local n1 = r(N)
count if b_str != b_s
local n2 = r(N)
count if c_str != c_s
local n3 = r(N)
local same = ("`: type a_str'`: type b_str'`: type c_str'" == "`: type a_s'`: type b_s'`: type c_s'")
if `n1' == 0 & `n2' == 0 & `n3' == 0 & `same' test_pass "three variables match decode"
else test_fail "three vars" "a diff=`n1' b diff=`n2' c diff=`n3'"

* Test 28.4: Multiple variables with replace
sysuse citytemp, clear
clonevar region_backup = region
clonevar division_backup = division
decode region, generate(region_expected)
decode division, generate(division_expected)
cdecode region division, replace
count if region != region_expected
local n1 = r(N)
count if division != division_expected
local n2 = r(N)
local same = ("`: type region'`: type division'" == "`: type region_expected'`: type division_expected'")
if `n1' == 0 & `n2' == 0 & `same' test_pass "multiple variables replace"
else test_fail "multi replace" "region diff=`n1' division diff=`n2'"

* Test 28.5: Multiple variables with if condition
sysuse citytemp, clear
cdecode region division if tempjan > 30, generate(region_str division_str)
decode region if tempjan > 30, generate(region_s)
decode division if tempjan > 30, generate(division_s)
capture assert region_str == region_s & division_str == division_s
local same = (_rc == 0)
count if region_str != "" & tempjan > 30
local n_conv = r(N)
count if tempjan > 30 & !missing(region)
if `n_conv' == r(N) & `same' test_pass "multiple vars with if"
else test_fail "multi if" "wrong count"
drop region_str division_str

* Test 28.6: Multiple variables count mismatch error
sysuse citytemp, clear
* decode takes one variable; tostring, which takes a varlist and generate(),
* refuses a count mismatch with r(198)
capture tostring region division, generate(only_one)
local rc_s = _rc
capture cdecode region division, generate(only_one)
if _rc == `rc_s' & `rc_s' == 198 test_pass "error: generate count mismatch"
else test_fail "error: generate count mismatch" "tostring r(`rc_s'), cdecode r(`=_rc')"

* SECTION 29: Extended missing values comprehensive

* Test 29.1: All extended missings with labels defined for them
clear
set obs 30
gen x = .
forvalues i = 1/26 {
    local letter = char(96 + `i')
    replace x = .`letter' in `i'
}
replace x = 1 in 27
replace x = 2 in 28
replace x = . in 29
replace x = . in 30
label define x_lbl 1 "one" 2 "two"
label values x x_lbl
* Compare with decode
clonevar x_c = x
cdecode x_c, replace
_cd_vs_decode "extended missings match decode" x x_c 1

* Test 29.2: Extended missings scattered throughout
clear
set obs 100
gen byte x = mod(_n - 1, 10) + 1
replace x = .a if mod(_n, 11) == 0
replace x = .b if mod(_n, 13) == 0
replace x = .z if mod(_n, 17) == 0
forvalues i = 1/10 {
    local lbl = "label_`i'"
    if `i' == 1 label define x_lbl `i' "`lbl'"
    else label define x_lbl `i' "`lbl'", add
}
label values x x_lbl
assert_same_decode x, testname("scattered extended missings")

* Test 29.3: Only extended missing values
clear
set obs 26
gen x = .
forvalues i = 1/26 {
    local letter = char(96 + `i')
    replace x = .`letter' in `i'
}
label define x_lbl 1 "one"
label values x x_lbl
cdecode x, generate(x_str)
count if x_str == ""
local ok = (r(N) == 26)
_cd_vs_decode "only extended missings -> all empty" x x_str `ok'

* SECTION 30: Combined options tests

* Test 30.1: maxlength with verbose
clear
set obs 10
gen byte x = _n
forvalues i = 1/10 {
    local lbl = "label_" + string(`i')
    if `i' == 1 label define x_lbl `i' "`lbl'"
    else label define x_lbl `i' "`lbl'", add
}
label values x x_lbl
capture cdecode x, generate(x_str) maxlength(5) verbose
local ok = (_rc == 0)
_cd_vs_decode "maxlength with verbose" x x_str `ok' "" "maxlength(5)"

* Test 30.2: maxlength with threads
clear
set obs 1000
gen byte x = mod(_n - 1, 10) + 1
forvalues i = 1/10 {
    local lbl = "category_" + string(`i')
    if `i' == 1 label define x_lbl `i' "`lbl'"
    else label define x_lbl `i' "`lbl'", add
}
label values x x_lbl
capture cdecode x, generate(x_str) maxlength(5) threads(2)
local ok = (_rc == 0)
_cd_vs_decode "maxlength with threads" x x_str `ok' "" "maxlength(5)"

* Test 30.3: if with maxlength
sysuse auto, clear
cdecode foreign if mpg > 20, generate(foreign_str) maxlength(3)
count if foreign_str != "" & mpg > 20
local n_conv = r(N)
count if mpg > 20
local ok = (`n_conv' == r(N))
_cd_vs_decode "if with maxlength" foreign foreign_str `ok' "if mpg > 20" "maxlength(3)"
drop foreign_str

* Test 30.4: in with maxlength
sysuse auto, clear
cdecode foreign in 1/30, generate(foreign_str) maxlength(4)
count if foreign_str != "" in 1/30
local ok = (r(N) == 30)
_cd_vs_decode "in with maxlength" foreign foreign_str `ok' "in 1/30" "maxlength(4)"
drop foreign_str

* Test 30.5: replace with maxlength
clear
set obs 5
gen byte x = _n
label define x_lbl 1 "very long label one" 2 "long label two" 3 "short" 4 "medium" 5 "x"
label values x x_lbl
clonevar x_backup = x
cdecode x, replace maxlength(6)
capture confirm string variable x
local ok = (_rc == 0)
_cd_vs_decode "replace with maxlength(6)" x_backup x `ok' "" "maxlength(6)"

* SECTION 31: Intentional Error Tests
* These tests verify that cdecode returns the same error codes as Stata's decode
* when given invalid inputs or error conditions.

* Variable doesn't exist
sysuse auto, clear
test_error_match, stata_cmd(decode nonexistent_var, generate(test)) ctools_cmd(cdecode nonexistent_var, generate(test)) testname("nonexistent variable")

* Generate variable already exists
test_error_match, stata_cmd(decode foreign, generate(price)) ctools_cmd(cdecode foreign, generate(price)) testname("generate var already exists")

* No generate option (missing required option)
test_error_match, stata_cmd(decode foreign) ctools_cmd(cdecode foreign) testname("missing generate option")

* String variable (decode expects numeric)
test_error_match, stata_cmd(decode make, generate(test)) ctools_cmd(cdecode make, generate(test)) testname("string variable input")

* Variable without value labels
clear
set obs 10
gen x = _n
test_error_match, stata_cmd(decode x, generate(test)) ctools_cmd(cdecode x, generate(test)) testname("numeric var without labels")

* DATA-12: decode's maxlength() range; DATA-11: replace keeps notes and chars
clear
set obs 3
gen s = "a" + string(_n)
encode s, gen(n)
foreach m in 0 32001 -1 {
    capture decode n, gen(d1) maxlength(`m')
    local rc_native = _rc
    capture cdecode n, gen(d2) maxlength(`m')
    if _rc == `rc_native' & `rc_native' == 198 test_pass "DATA-12 maxlength(`m')"
    else test_fail "DATA-12 maxlength(`m')" "decode r(`rc_native'), cdecode r(`=_rc')"
    capture drop d1 d2
}
note n: from source
char n[g3] kept
cdecode n, replace
if "`: char n[note1]'" == "from source" & "`: char n[g3]'" == "kept" test_pass "DATA-11 cdecode replace keeps notes and chars"
else test_fail "DATA-11 cdecode replace keeps notes and chars" "lost"

* DEC-01, DEC-02: decode's messages and return codes; the caller's r() is
* kept (cdecode adds r(N_vars) and r(N_plugin))
sysuse auto, clear
noisily _ct_same_output "DEC-01 string source message" "decode make, gen(bad)" "cdecode make, gen(bad)"
noisily _ct_same_output "DEC-01 unlabeled source message" "decode price, gen(bad)" "cdecode price, gen(bad)"
noisily _ct_same_output "DEC-01 labeled source output" "decode foreign, gen(dec)" "cdecode foreign, gen(dec)"
quietly summarize price
local mean = r(mean)
local sd = r(sd)
decode foreign, gen(native_str)
local native_ok = r(mean) == `mean' & r(sd) == `sd'
quietly summarize price
cdecode foreign, gen(got_str)
if `native_ok' & r(mean) == `mean' & r(sd) == `sd' & r(N_vars) == 1 & !missing(r(N_plugin)) {
    test_pass "DEC-02 caller r() kept after cdecode"
}
else test_fail "DEC-02 caller r() kept after cdecode" "r(mean)=`r(mean)' r(N_vars)=`r(N_vars)'"
quietly summarize price
capture cdecode make, gen(bad)
local rc = _rc
if `rc' == 108 & r(mean) == `mean' & r(sd) == `sd' test_pass "DEC-02 caller r() kept after a failure"
else test_fail "DEC-02 caller r() kept after a failure" "rc=`rc' r(mean)=`r(mean)'"
quietly summarize price
cdecode foreign if price > r(mean), gen(rich)
count if rich != ""
local n_rich = r(N)
count if price > `mean'
local ok = (`n_rich' == r(N))
_cd_vs_decode "DEC-02 if may name the caller's r()" foreign rich `ok' "if price > `mean'"
* SECTION: plugin protocol 3. A label too long for a macro goes to the plugin
* in a file; the outputs are written without initial values even with if or
* in; decode's outputs keep their order among the plugin's.
clear
set obs 50000
generate long k = mod(_n * 7919, 20000) + 1
local L = max(12, ceil(c(macrolen) / 20000) + 8)
generate str`L' t = "text " + string(k, "%05.0f") + (`L' - 12) * "y"
replace t = "" in 3/4
encode t, gen(x) label(XL)
generate byte g = mod(_n, 5)
generate int y = mod(_n, 3)
label define YL 0 "ééé" 1 "plain" 2 "two words"
label values y YL
foreach spec in "" "if g == 2" "in 7/49990" "if g > 0 in 100/40000" "if g == 9" {
    decode x `spec', gen(n_x)
    cdecode x `spec', gen(c_x)
    capture assert n_x == c_x
    local same = !_rc
    if `same' & "`: type n_x'" == "`: type c_x'" test_pass "P3-01 label longer than a macro `spec'"
    else test_fail "P3-01 label longer than a macro `spec'" "values `same' types `: type n_x' `: type c_x'"
    drop n_x c_x
}
* maxlength() cutting multibyte text leaves y to decode, between two plugin outputs
clonevar x2 = x
decode x if g < 4, gen(o_a) maxlength(3)
decode y if g < 4, gen(o_b) maxlength(3)
decode x2 if g < 4, gen(o_c) maxlength(3)
unab before : _all
rename (o_a o_b o_c) (n_a n_b n_c)
cdecode x y x2 if g < 4, gen(o_a o_b o_c) maxlength(3)
capture assert n_a == o_a & n_b == o_b & n_c == o_c
local same = !_rc
drop n_a n_b n_c
unab after : _all
if `same' & "`before'" == "`after'" test_pass "P3-02 decode fallback between plugin outputs"
else test_fail "P3-02 decode fallback between plugin outputs" "values `same' order `after'"
drop o_a o_b o_c
* A variable named like cdecode's diagnostic scalar must not shadow it
clear
set obs 2
gen byte value = _n
label define audit_label 1 "alpha" 2 "beta", replace
label values value audit_label
gen str1 _cdecode_threads_max = "x"
cdecode value, generate(text) verbose
local ok = (text[1] == "alpha" & text[2] == "beta")
_cd_vs_decode "AUDIT-05 decode diagnostic scalar cannot be shadowed" value text `ok'
noi print_summary "cdecode"
}

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
