* csort against Stata's sort, stable, for every algorithm: lsd (the default),
* msd, timsort, sample, counting, merge and ips4o
do "tests/stata/lib/validate_setup.do"

* _csort_fixture sysuse|ctools_fixture dataset label keys ...: load the
* dataset (a failed load fails "required fixture: <dataset>") and compare
* sorts by each list of keys, named "<label>: <keys>"
capture program drop _csort_fixture
program define _csort_fixture
    gettoken load 0 : 0
    gettoken data 0 : 0
    gettoken label 0 : 0
    capture `load' `data', clear
    if _rc {
        test_fail "required fixture: `data'" "dataset could not be loaded"
        exit
    }
    foreach keys of local 0 {
        assert_same_sort `keys', testname("`label': `keys'")
    }
end

quietly {

* Default algorithm - comprehensive tests

* Single numeric variable
sysuse auto, clear
assert_same_sort price, testname("numeric: price")
assert_same_sort mpg, testname("numeric: mpg")
assert_same_sort weight, testname("numeric: weight")

* Single string variable
sysuse auto, clear
assert_same_sort make, testname("string: make")

* Binary/categorical variable
sysuse auto, clear
assert_same_sort foreign, testname("binary: foreign")

* Variable with missing values
sysuse auto, clear
assert_same_sort rep78, testname("with missings: rep78")

* Multiple sort keys
sysuse auto, clear
assert_same_sort foreign price, testname("two keys: foreign price")
assert_same_sort foreign rep78 price, testname("three keys: foreign rep78 price")
assert_same_sort make price, testname("mixed keys: make price")

* SECTION 3: MSD Radix Sort algorithm

sysuse auto, clear
assert_same_sort price, testname("numeric: price") algorithm(msd)

sysuse auto, clear
assert_same_sort make, testname("string: make") algorithm(msd)

sysuse census, clear
assert_same_sort state, testname("string: state") algorithm(msd)

sysuse auto, clear
assert_same_sort foreign make, testname("mixed: foreign make") algorithm(msd)

sysuse auto, clear
assert_same_sort rep78, testname("with missings") algorithm(msd)

* SECTION 4: Timsort algorithm

sysuse auto, clear
assert_same_sort price, testname("numeric: price") algorithm(timsort)

sysuse auto, clear
assert_same_sort mpg weight, testname("multi-numeric") algorithm(timsort)

sysuse auto, clear
assert_same_sort make, testname("string: make") algorithm(timsort)

sysuse auto, clear
assert_same_sort rep78, testname("with missings") algorithm(timsort)

* SECTION 5: Sample Sort algorithm

sysuse auto, clear
assert_same_sort price, testname("numeric: price") algorithm(sample)

sysuse auto, clear
assert_same_sort make, testname("string: make") algorithm(sample)

sysuse census, clear
assert_same_sort state, testname("string: state") algorithm(sample)

sysuse auto, clear
assert_same_sort foreign make, testname("mixed: foreign make") algorithm(sample)

sysuse auto, clear
assert_same_sort rep78, testname("with missings") algorithm(sample)

* SECTION 6: Counting Sort algorithm

sysuse auto, clear
assert_same_sort foreign, testname("binary (0/1)") algorithm(counting)

sysuse auto, clear
assert_same_sort rep78, testname("small int range") algorithm(counting)

clear
set obs 5000
set seed 12345
gen year = runiformint(1990, 2023)
assert_same_sort year, testname("year data") algorithm(counting)

sysuse auto, clear
assert_same_sort foreign rep78, testname("multi-int") algorithm(counting)

* SECTION 7: Parallel Merge Sort algorithm

sysuse auto, clear
assert_same_sort price, testname("numeric: price") algorithm(merge)

sysuse auto, clear
assert_same_sort make, testname("string: make") algorithm(merge)

sysuse census, clear
assert_same_sort state, testname("string: state") algorithm(merge)

sysuse auto, clear
assert_same_sort foreign make, testname("mixed: foreign make") algorithm(merge)

sysuse auto, clear
assert_same_sort rep78, testname("with missings") algorithm(merge)

* SECTION 8: IPS4o algorithm

sysuse auto, clear
assert_same_sort price, testname("numeric: price") algorithm(ips4o)

sysuse auto, clear
assert_same_sort make, testname("string: make") algorithm(ips4o)

sysuse census, clear
assert_same_sort state, testname("string: state") algorithm(ips4o)

sysuse auto, clear
assert_same_sort foreign make, testname("mixed: foreign make") algorithm(ips4o)

sysuse auto, clear
assert_same_sort rep78, testname("with missings") algorithm(ips4o)

* SECTION 9: Sysuse Built-in Datasets

* auto dataset
sysuse auto, clear
assert_same_sort price mpg, testname("auto: price mpg")

_csort_fixture sysuse auto2 auto2 make price
_csort_fixture sysuse bplong bplong patient when "patient when" bp
_csort_fixture sysuse bpwide bpwide patient bp_before
_csort_fixture sysuse cancer cancer studytime age "drug studytime"

* census dataset
sysuse census, clear
assert_same_sort state, testname("census: state")
assert_same_sort region, testname("census: region")
assert_same_sort pop, testname("census: pop")
assert_same_sort region state, testname("census: region state")
assert_same_sort region pop, testname("census: region pop")
assert_same_sort medage, testname("census: medage")

_csort_fixture sysuse citytemp citytemp division region tempjan tempjuly
_csort_fixture sysuse gnp96 gnp96 date gnp96
_csort_fixture sysuse lifeexp lifeexp country region lexp "region lexp"
_csort_fixture sysuse nlsw88 nlsw88 idcode age wage industry occupation "industry occupation"
_csort_fixture sysuse pop2000 pop2000 agegrp total
_csort_fixture sysuse sp500 sp500 date close volume
_csort_fixture sysuse uslifeexp uslifeexp year le
_csort_fixture sysuse voter voter candidat inc pop

* SECTION 10: Webuse Datasets

* lifeexp dataset (webuse version)
ctools_fixture lifeexp, clear
assert_same_sort country, testname("webuse lifeexp: country")
assert_same_sort lexp, testname("webuse lifeexp: life expectancy")

* nlswork dataset (panel data)
ctools_fixture nlswork, clear
assert_same_sort idcode, testname("nlswork: idcode")
assert_same_sort year, testname("nlswork: year")
assert_same_sort idcode year, testname("nlswork: idcode year")
assert_same_sort ln_wage, testname("nlswork: ln_wage")
assert_same_sort age, testname("nlswork: age")
assert_same_sort union, testname("nlswork: union")

_csort_fixture ctools_fixture grunfeld grunfeld company year "company year" invest

* educ99gdp dataset
ctools_fixture educ99gdp, clear
assert_same_sort country, testname("educ99gdp: country")
assert_same_sort public, testname("educ99gdp: public spending")

_csort_fixture ctools_fixture bplong "webuse bplong" "patient when"
_csort_fixture ctools_fixture cancer "webuse cancer" studytime "age drug"

* SECTION 11: Empty/Minimal Dataset Edge Cases

* Empty dataset (0 observations) - compare behavior with Stata's sort
clear
set obs 1
gen x = .
drop in 1

capture sort x
local stata_rc = _rc
capture csort x
local csort_rc = _rc
if `stata_rc' == `csort_rc' test_pass "empty dataset (0 obs) - matches Stata behavior (rc=`csort_rc')"
else test_fail "empty dataset (0 obs)" "csort rc=`csort_rc' but Stata rc=`stata_rc'"

* Single observation - all algorithms
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 1
    gen x = 42
    assert_same_sort x, testname("single obs") algorithm(`alg')
}

* Two observations - all algorithms
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 2
    gen x = 2 - _n
    assert_same_sort x, testname("two obs") algorithm(`alg')
}

* Two observations - reverse order
clear
set obs 2
gen x = 3 - _n
assert_same_sort x, testname("two obs reverse")

* Single observation with string
clear
set obs 1
gen str20 s = "only_value"
assert_same_sort s, testname("single obs string")

* Two observations with strings
clear
set obs 2
gen str10 s = cond(_n == 1, "beta", "alpha")
assert_same_sort s, testname("two obs strings")

* 1x1 dataset (single obs, single var)
clear
set obs 1
gen x = 1
assert_same_sort x, testname("1x1 dataset") nowitness

* Single observation with many variables
clear
set obs 1
forvalues i = 1/20 {
    gen v`i' = `i'
}
assert_same_sort v1 v10 v20, testname("1 obs, 20 vars, 3 keys")

* Many observations, single variable
clear
set obs 1000
gen x = _n
assert_same_sort x, testname("1000 obs, 1 var")

* SECTION 12: Missing Value Patterns

* All missing numeric
clear
set obs 100
gen x = .
assert_same_sort x, testname("all missing numeric")

* All missing with multiple algorithms
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 100
    gen x = .
    assert_same_sort x, testname("all missing") algorithm(`alg')
}

* First observation missing
clear
set obs 20
gen x = _n
replace x = . in 1
assert_same_sort x, testname("first obs missing")

* Last observation missing
clear
set obs 20
gen x = _n
replace x = . in 20
assert_same_sort x, testname("last obs missing")

* First and last missing
clear
set obs 20
gen x = _n
replace x = . in 1
replace x = . in 20
assert_same_sort x, testname("first and last missing")

* Half missing (alternating)
clear
set obs 1000
gen x = cond(mod(_n, 2) == 0, _n, .)
assert_same_sort x, testname("half missing alternating")

* Sparse data (mostly missing, 10% filled)
clear
set obs 1000
gen x = .
replace x = runiform() if runiform() < 0.1
assert_same_sort x, testname("sparse (90% missing)")

* Dense missing (90% missing at start)
clear
set obs 1000
gen x = .
replace x = _n if _n > 900
assert_same_sort x, testname("missing at start (90%)")

* Extended missing values (.a - .z)
clear
set obs 30
gen x = .
replace x = .a in 1
replace x = .b in 2
replace x = .c in 3
replace x = .z in 4
replace x = . in 5/10
replace x = 100 + _n in 11/30
assert_same_sort x, testname("extended missing (.a-.z)")

* Multiple variables with different missing patterns
clear
set obs 100
gen x = _n
gen y = _n * 2
gen z = _n * 3
replace x = . if mod(_n, 2) == 0
replace y = . if mod(_n, 3) == 0
replace z = . if mod(_n, 5) == 0
assert_same_sort x y z, testname("multi-var different missing patterns")

* Checkerboard missing
clear
set obs 50
gen x = .
gen y = .
forvalues i = 1(2)50 {
    replace x = `i' in `i'
}
forvalues i = 2(2)50 {
    replace y = `i' in `i'
}
assert_same_sort x y, testname("checkerboard missing")

* SECTION 13: String Edge Cases

* All empty strings
clear
set obs 100
gen str10 s = ""
assert_same_sort s, testname("all empty strings")

* Empty strings mixed with values
clear
set obs 100
gen str10 s = ""
replace s = "value" + string(_n) if mod(_n, 2) == 0
assert_same_sort s, testname("mixed empty strings")

* Single character strings
clear
set obs 26
gen str1 s = char(64 + _n)
assert_same_sort s, testname("single char strings (A-Z)")

* Variable length strings (1 to 100 chars)
clear
set obs 100
gen str100 s = substr("a" * 100, 1, _n)
assert_same_sort s, testname("variable length strings (1-100 chars)")

* Very long strings (200 chars)
clear
set obs 50
gen str244 s = "x" * 200
replace s = char(65 + mod(_n, 26)) * 200
assert_same_sort s, testname("very long strings (200 chars)")

* Mixed case strings
clear
set obs 50
gen str20 s = "Item" + string(_n)
replace s = "ITEM" + string(_n) if mod(_n, 2) == 0
replace s = "item" + string(_n) if mod(_n, 3) == 0
assert_same_sort s, testname("mixed case strings")

* Strings with special characters
clear
input id str30 text
1 "normal"
2 "with space"
3 "with-dash"
4 "with_underscore"
5 "with.period"
6 "with,comma"
7 "123numeric"
8 "  leading_spaces"
9 "trailing_spaces  "
10 "  both_spaces  "
end
assert_same_sort text, testname("strings with special chars")

* Strings with leading/trailing spaces
clear
set obs 20
gen str20 s = " " * mod(_n, 5) + "text" + " " * mod(_n, 3)
assert_same_sort s, testname("strings with spaces")

* Numeric-looking strings (should sort as strings)
clear
input str10 numstr
"001"
"01"
"1"
"10"
"100"
"2"
"20"
"200"
"3"
"30"
end
assert_same_sort numstr, testname("numeric-looking strings")

* Unicode/international characters (basic Latin)
clear
input id str50 name
1 "Jose Garcia"
2 "Francois Muller"
3 "Soren Jensen"
4 "Cafe Creme"
5 "Naive Resume"
end
assert_same_sort name, testname("basic Latin chars")

* Repeated strings (many duplicates)
clear
set obs 1000
gen str10 s = "cat" + string(mod(_n, 5) + 1)
assert_same_sort s, testname("repeated strings (5 unique)")

* SECTION 14: Numeric Edge Cases

* All zeros
clear
set obs 100
gen x = 0
assert_same_sort x, testname("all zeros")

* Negative zeros
clear
set obs 50
gen double x = -0.0
replace x = 0.0 if _n > 25
assert_same_sort x, testname("negative zeros")

* Very small numbers (near zero)
clear
set obs 100
gen double x = runiform() * 1e-15
assert_same_sort x, testname("very small (1e-15)")

* Very large numbers
clear
set obs 100
gen double x = runiform() * 1e15
assert_same_sort x, testname("very large (1e15)")

* Extreme double values
clear
set obs 10
gen double x = .
replace x = 1e308 in 1
replace x = -1e308 in 2
replace x = 1e-308 in 3
replace x = -1e-308 in 4
replace x = 0 in 5/10
assert_same_sort x, testname("extreme double values (1e308)")

* Scientific notation range
clear
set obs 20
gen double x = .
forvalues i = 1/10 {
    replace x = 1e`i' in `i'
    replace x = -1e`i' in `=`i'+10'
}
assert_same_sort x, testname("scientific notation range")

* Negative numbers only
clear
set obs 100
gen x = -_n
assert_same_sort x, testname("negative numbers only")

* Mixed positive and negative
clear
set obs 100
gen x = _n - 50
assert_same_sort x, testname("mixed positive/negative centered")

* Integer boundary values
clear
set obs 10
gen long x = .
replace x = 2147483647 in 1
replace x = -2147483648 in 2
replace x = 0 in 3
replace x = 1 in 4
replace x = -1 in 5
replace x = 32767 in 6
replace x = -32768 in 7
replace x = 127 in 8
replace x = -128 in 9
replace x = 100 in 10
assert_same_sort x, testname("integer boundary values")

* Byte type
clear
set obs 100
gen byte x = mod(_n, 256) - 128
assert_same_sort x, testname("byte type")

* Int type
clear
set obs 1000
gen int x = mod(_n, 65536) - 32768
assert_same_sort x, testname("int type")

* Long type
clear
set obs 1000
gen long x = _n * 100000
assert_same_sort x, testname("long type")

* Float type
clear
set obs 1000
gen float x = runiform()
assert_same_sort x, testname("float type")

* Double type
clear
set obs 1000
gen double x = runiform() * 1e10
assert_same_sort x, testname("double type")

* All numeric types together
clear
set obs 100
gen byte b = mod(_n, 100) - 50
gen int i = _n * 100 - 5000
gen long l = _n * 100000
gen float f = runiform() - 0.5
gen double d = runiform() * 1e10 - 5e9
assert_same_sort b i l f d, testname("all numeric types (5 keys)")

* SECTION 15: Data Patterns

* Already sorted (ascending)
clear
set obs 10000
gen x = _n
assert_same_sort x, testname("already sorted asc")

* Already sorted (descending = reverse sorted)
clear
set obs 10000
gen x = 10000 - _n
assert_same_sort x, testname("reverse sorted")

* All same values - all algorithms
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 1000
    gen x = 5
    assert_same_sort x, testname("all same values") algorithm(`alg')
}

* Two distinct values only
clear
set obs 10000
gen x = mod(_n, 2)
assert_same_sort x, testname("binary values (0/1)")

* Three distinct values
clear
set obs 10000
gen x = mod(_n, 3)
assert_same_sort x, testname("three values (0/1/2)")

* Alternating pattern
clear
set obs 5000
gen x = mod(_n, 2)
assert_same_sort x, testname("alternating 0/1")

* Saw-tooth pattern
clear
set obs 5000
gen x = mod(_n, 100)
assert_same_sort x, testname("saw-tooth (mod 100)")

* Nearly sorted (1% out of place)
clear
set obs 10000
gen x = _n
replace x = 10000 - _n if runiform() < 0.01
assert_same_sort x, testname("nearly sorted (1% disturbed)")

* Nearly sorted (5% out of place)
clear
set obs 10000
gen x = _n
replace x = 10000 - _n if runiform() < 0.05
assert_same_sort x, testname("nearly sorted (5% disturbed)")

* Pipe organ pattern (1,2,3,...,n,...,3,2,1)
clear
set obs 2000
gen x = cond(_n <= 1000, _n, 2001 - _n)
assert_same_sort x, testname("pipe organ pattern")

* Random shuffle of sequential
clear
set obs 5000
gen x = _n
gen r = runiform()
sort r
drop r
assert_same_sort x, testname("random shuffle of 1:5000")

* Many duplicates (sqrt(n) unique values)
clear
set obs 10000
gen x = runiformint(1, 100)
assert_same_sort x, testname("many duplicates (100 unique/10K)")

* Few duplicates (n/2 unique values)
clear
set obs 10000
gen x = runiformint(1, 5000)
assert_same_sort x, testname("few duplicates (5K unique/10K)")

* Block pattern (runs of same value)
clear
set obs 10000
gen x = ceil(_n / 100)
assert_same_sort x, testname("block pattern (100-run blocks)")

* SECTION 16: Dimension Stress Tests

* Very wide (many sort keys)
clear
set obs 100
forvalues i = 1/10 {
    gen v`i' = runiformint(1, 10)
}
assert_same_sort v1 v2 v3 v4 v5 v6 v7 v8 v9 v10, testname("10 sort keys")

* Wide dataset with mixed types
clear
set obs 100
forvalues i = 1/5 {
    gen n`i' = runiform()
    gen str10 s`i' = "val" + string(runiformint(1, 20))
}
assert_same_sort n1 s1 n2 s2 n3, testname("wide mixed types (5 keys)")

* Square dataset
clear
set obs 100
forvalues i = 1/10 {
    gen v`i' = runiform()
}
assert_same_sort v1 v5 v10, testname("square dataset (100x10)")

* Deep dataset (many rows, few columns)
clear
set obs 50000
gen x = runiform()
gen y = runiformint(1, 1000)
assert_same_sort x, testname("deep: 50K rows single key")

clear
set obs 50000
gen x = runiform()
gen y = runiformint(1, 1000)
assert_same_sort y x, testname("deep: 50K rows two keys")

* SECTION 17: Large Dataset Tests

* 10K observations - random floats
clear
set seed 12345
set obs 10000
gen value = runiform()
assert_same_sort value, testname("10K random floats")

* 10K observations - random integers
clear
set seed 12345
set obs 10000
gen group = runiformint(1, 100)
assert_same_sort group, testname("10K random ints")

* 10K observations - random strings
clear
set seed 12345
set obs 10000
gen str20 label = "item" + string(runiformint(1, 500))
assert_same_sort label, testname("10K random strings")

* 50K observations - random normal
clear
set seed 54321
set obs 50000
gen value = rnormal()
assert_same_sort value, testname("50K random normal")

* 50K observations - group + id
clear
set seed 54321
set obs 50000
gen id = _n
gen group = runiformint(1, 500)
assert_same_sort group id, testname("50K group + id")

* 100K observations - single numeric
clear
set seed 11111
set obs 100000
gen value = runiform()
assert_same_sort value, testname("100K random uniform")

* 100K observations - with groups
clear
set seed 22222
set obs 100000
gen group = runiformint(1, 100)
gen subgroup = runiformint(1, 50)
gen value = runiform()
assert_same_sort group subgroup, testname("100K group + subgroup")

* SECTION 18: Multi-Key Sort Edge Cases

* Four keys mixed
sysuse auto, clear
assert_same_sort foreign rep78 mpg weight, testname("four keys")

* String + multiple numeric
sysuse auto, clear
assert_same_sort make foreign price, testname("string + 2 numeric")

* All same first key, different second
clear
set obs 1000
gen x = 1
gen y = 1000 - _n
assert_same_sort x y, testname("same first key, varying second")

* All same first two keys, different third
clear
set obs 1000
gen x = 1
gen y = 2
gen z = runiform()
assert_same_sort x y z, testname("same first two keys")

* Numeric + string + numeric
clear
set obs 500
gen n1 = runiformint(1, 10)
gen str10 s = "cat" + string(mod(_n, 5))
gen n2 = runiform()
assert_same_sort n1 s n2, testname("numeric + string + numeric")

* String + numeric + string
clear
set obs 500
gen str10 s1 = "grp" + string(mod(_n, 3))
gen n = runiformint(1, 100)
gen str10 s2 = "sub" + string(mod(_n, 7))
assert_same_sort s1 n s2, testname("string + numeric + string")

* Multiple keys with missing values in different columns
clear
set obs 500
gen x = _n
gen y = _n * 2
gen z = _n * 3
replace x = . if mod(_n, 7) == 0
replace y = . if mod(_n, 11) == 0
replace z = . if mod(_n, 13) == 0
assert_same_sort x y z, testname("3 keys with different missing patterns")

* Many keys with some duplicates
clear
set obs 1000
gen a = runiformint(1, 5)
gen b = runiformint(1, 10)
gen c = runiformint(1, 20)
gen d = runiformint(1, 50)
gen e = _n
assert_same_sort a b c d e, testname("5 keys with varying cardinality")

* SECTION 19: Algorithm Comparison on Pathological Cases

* Already sorted - all algorithms
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 5000
    gen x = _n
    assert_same_sort x, testname("already sorted") algorithm(`alg')
}

* Reverse sorted - all algorithms
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 5000
    gen x = 5000 - _n
    assert_same_sort x, testname("reverse sorted") algorithm(`alg')
}

* Many duplicates - all algorithms
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 5000
    gen x = mod(_n, 10)
    assert_same_sort x, testname("many duplicates") algorithm(`alg')
}

* Large strings - key algorithms
foreach alg in lsd msd timsort merge {
    clear
    set obs 500
    gen str100 s = char(65 + mod(_n, 26)) * 50
    assert_same_sort s, testname("large strings") algorithm(`alg')
}

* SECTION 20: Streaming mode (stream option)

* Exercise the actual streaming option and compare the untouched output.
sysuse auto, clear
assert_same_sort price, testname("stream: numeric price") algorithm(lsd) stream(2)
sysuse auto, clear
assert_same_sort make, testname("stream: string make") stream(2)
sysuse auto, clear
assert_same_sort foreign make, testname("stream: mixed foreign make") algorithm(lsd) stream(2)
sysuse auto, clear
assert_same_sort price, testname("stream(4): numeric price") stream(4)

* Streaming with string keys and numeric witnesses
clear
set obs 1000
set seed 42
gen str20 name = char(65 + mod(_n, 26)) + string(int(runiform() * 1000))
gen double val = runiform()
gen int group = mod(_n, 10)

assert_same_sort name, testname("stream(2): string key + numeric witnesses") stream(2)

* Streaming with multiple string variables
clear
set obs 500
set seed 99
gen str10 city = char(65 + mod(_n, 26)) + char(65 + mod(_n * 7, 26))
gen str15 state = char(65 + mod(_n * 3, 26)) + char(65 + mod(_n * 11, 26))
gen double pop = runiform() * 1000000
gen int zipcode = 10000 + mod(_n, 90000)

assert_same_sort pop, testname("stream(2): numeric key + multiple string witnesses") stream(2)

* SECTION 21: verbose option

* Compare verbose output with an independent reference.
sysuse auto, clear
assert_same_sort price, testname("[syntax] verbose option") verbose

* SECTION 21: Stability and Consistency

* csort the same unsorted data twice: both runs go through the plugin
* (nosortedby, from the saved input, so the second cannot take the early
* exit) and give sort's stable order, ties in their original order
clear
set obs 1000
set seed 12345
gen x = round(runiform(), .01)
gen long id = _n
tempfile unsorted1 sorted1 reference1
save `unsorted1'
sort x, stable
save `reference1'
use `unsorted1', clear
csort x, nosortedby
save `sorted1'
use `unsorted1', clear
csort x, nosortedby
capture cf _all using `sorted1'
local rc = _rc
if !`rc' {
    capture cf _all using `reference1'
    local rc = _rc
}
if `rc' == 0 test_pass "double csort identical"
else test_fail "double csort identical" "the runs differ from each other or from sort, stable"

* csort's own order (nosortedby) is sort's
clear
set obs 1000
set seed 54321
gen x = runiform()
gen orig_order = _n
csort x, nosortedby
gen csort_order = _n
sort orig_order
sort x, stable
gen sort_order = _n
count if csort_order != sort_order
if r(N) == 0 test_pass "csort matches sort order"
else test_fail "csort matches sort order" "`=r(N)' positions differ"

* Multiple csorts should be consistent: the same draws sort the same way,
* and that way is sort's stable order (x has ties, y breaks most of them)
clear
set obs 1000
set seed 99999
gen x = runiformint(1, 100)
gen y = runiform()
gen long id = _n
tempfile first reference2
sort x y, stable
save `reference2'
clear
set obs 1000
set seed 99999
gen x = runiformint(1, 100)
gen y = runiform()
gen long id = _n
csort x y, nosortedby
save `first'

clear
set obs 1000
set seed 99999
gen x = runiformint(1, 100)
gen y = runiform()
gen long id = _n
csort x y, nosortedby
capture cf _all using `first'
local rc = _rc
if !`rc' {
    capture cf _all using `reference2'
    local rc = _rc
}
if `rc' == 0 test_pass "csort reproducible with same seed"
else test_fail "csort reproducible with same seed" "the runs differ from each other or from sort, stable"

* SECTION 22: Real-World Synthetic Datasets

* Panel data structure
clear
set obs 5000
gen id = ceil(_n / 10)
bysort id: gen time = _n
gen value = runiform()
assert_same_sort id time, testname("panel structure (500 ids x 10 times)")

* Survey data
clear
set obs 2000
gen respondent_id = _n
gen age = runiformint(18, 85)
gen str10 gender = cond(runiform() < 0.5, "Male", "Female")
gen income = runiformint(20000, 200000)
assert_same_sort age gender, testname("survey: age + gender")

clear
set obs 2000
gen respondent_id = _n
gen age = runiformint(18, 85)
gen income = runiformint(20000, 200000)
assert_same_sort income, testname("survey: income")

* Transaction data
clear
set obs 10000
gen transaction_id = _n
gen customer_id = runiformint(1, 500)
gen amount = round(runiform() * 1000, 0.01)
gen str10 status = cond(runiform() < 0.7, "Complete", cond(runiform() < 0.9, "Pending", "Cancelled"))
assert_same_sort customer_id transaction_id, testname("transactions: customer + id")

clear
set obs 10000
gen transaction_id = _n
gen amount = round(runiform() * 1000, 0.01)
assert_same_sort amount, testname("transactions: amount")

* Time series data
clear
set obs 5000
gen date = _n
gen value = runiform() + sin(_n / 100)
assert_same_sort date, testname("time series: date")

* SECTION 23: Sort Stability Tests (with witness variables)
* These tests include multiple witness variables of mixed types that reveal:
* 1. Whether rows with identical sort keys maintain their relative order
* 2. Whether non-key variables are correctly preserved during sort
* Unstable sorts will show "(stability differs)" instead of "(exact)".

* All same key value - stability should matter here
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 1000
    gen int key = 5
    gen long orig_order = _n
    gen double val_dbl = runiform() * 1000
    gen float val_flt = runiform()
    gen str20 val_str = "row" + string(_n, "%04.0f")
    gen byte val_byte = mod(_n, 100)
    assert_same_sort key, testname("all same key") algorithm(`alg')
}

* Binary key (0/1) with witness
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 5000
    gen int key = mod(_n, 2)
    gen long orig_order = _n
    gen double val_dbl = _n * 1.5
    gen float val_flt = sqrt(_n)
    gen str20 val_str = "item" + string(_n, "%05.0f")
    gen byte val_byte = mod(_n, 127)
    assert_same_sort key, testname("binary key with witness") algorithm(`alg')
}

* Many duplicates (10 unique values) with witness
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 5000
    gen int key = mod(_n, 10)
    gen long orig_order = _n
    gen double val_dbl = ln(_n + 1)
    gen float val_flt = _n / 1000
    gen str20 val_str = char(65 + mod(_n, 26)) + string(_n)
    gen byte val_byte = mod(_n * 7, 100)
    assert_same_sort key, testname("10 unique keys with witness") algorithm(`alg')
}

* String key with duplicates and witness
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 1000
    gen str10 key = "cat" + string(mod(_n, 5))
    gen long orig_order = _n
    gen double val_dbl = _n^2
    gen float val_flt = sin(_n)
    gen str30 val_str = "witness_" + string(_n, "%04.0f") + "_data"
    gen int val_int = _n * 13
    assert_same_sort key, testname("string key with witness") algorithm(`alg')
}

* Multi-key sort: first key has ties, second breaks them
* Stability only matters for remaining ties after all keys applied
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 2000
    gen int key1 = mod(_n, 10)
    gen int key2 = mod(_n, 100)
    gen long orig_order = _n
    gen double val_dbl = runiform() * _n
    gen str25 val_str = "obs" + string(_n, "%04.0f") + "_grp" + string(mod(_n, 10))
    gen float val_flt = exp(-_n/1000)
    assert_same_sort key1 key2, testname("two keys with witness") algorithm(`alg')
}

* SECTION 24: Intentional Error Tests
* These tests verify that csort returns the same error codes as Stata's sort
* when given invalid inputs or error conditions.

* Variable doesn't exist
sysuse auto, clear
test_error_match, stata_cmd(sort nonexistent_var) ctools_cmd(csort nonexistent_var) testname("nonexistent variable")

* No variables specified
sysuse auto, clear
test_error_match, stata_cmd(sort) ctools_cmd(csort) testname("no variables specified")

* Invalid variable name (number)
sysuse auto, clear
test_error_match, stata_cmd(sort 123abc) ctools_cmd(csort 123abc) testname("invalid variable name")

* Constant variable (should succeed but test edge case)
clear
set obs 100
gen x = 1
gen long id = _n
capture sort x
local stata_rc = _rc
sort id
capture csort x
local csort_rc = _rc
* the plugin's own order keeps every tied row where it was
sort id
capture csort x, nosortedby
if _rc local csort_rc = _rc
else {
    capture assert id == _n
    if _rc local csort_rc = 9
}
if `stata_rc' == `csort_rc' test_pass "[error] constant variable (rc=`stata_rc')"
else test_fail "[error] constant variable" "stata rc=`stata_rc', csort rc=`csort_rc'"

* SECTION 25: Extended missing order from the plugin itself
* nosortedby skips the ado's final sort, so the plugin must already produce
* . < .a < ... < .z with ties in their original order, in every engine.

clear
input double x
.b
.a
3
.
.a
1
.z
.
end
gen long id = _n
tempfile ext_order_ref
preserve
sort x, stable
save `ext_order_ref'
restore
foreach alg in auto lsd msd timsort sample counting merge ips4o {
    preserve
    capture csort x, algorithm(`alg') nosortedby
    local rc = _rc
    local cf_rc = 1
    if `rc' == 0 {
        capture cf _all using `ext_order_ref'
        local cf_rc = _rc
    }
    if `rc' == 0 & `cf_rc' == 0 test_pass "extended missing out of order [alg=`alg']"
    else test_fail "extended missing out of order [alg=`alg']" "csort rc=`rc', differs from sort, stable"
    restore
}

* SECTION 26: String keys sorted as 64-bit words (plugin order)
* Strings of up to 16 bytes sort as one or two big-endian words, alone and
* with numeric keys in either order. nosortedby checks the plugin's own
* order; the default path must also leave the sort marker on the key list.
* Values cover the empty string, every length up to the width, bytes above
* 127, spaces and duplicates. 450,000 rows exceed the parallel thresholds;
* there, the empty value of few is a run of more than 200,000 tied rows.

* Strings of length 0 to width: space, a, b, ~ and bytes 128 and 255
capture program drop _csort_word_strings
program define _csort_word_strings
    syntax newvarname, width(integer) [prefix(string)]
    tempvar len
    local free = `width' - strlen(`"`prefix'"')
    quietly gen int `len' = runiformint(0, `free')
    quietly gen str`width' `varlist' = `"`prefix'"'
    forvalues p = 1/`free' {
        quietly replace `varlist' = `varlist' + char(cond(runiform() < .2, 32, ///
            cond(runiform() < .4, 97, cond(runiform() < .5, 98, ///
            cond(runiform() < .4, 126, cond(runiform() < .5, 128, 255)))))) if `len' >= `p'
    }
end

capture program drop _csort_plugin_order
program define _csort_plugin_order
    syntax varlist, testname(string) algs(string)
    tempfile orig ref
    quietly save `orig'
    sort `varlist', stable
    quietly save `ref'
    foreach alg of local algs {
        quietly use `orig', clear
        capture csort `varlist', algorithm(`alg') nosortedby
        local rc = _rc
        if !`rc' {
            capture cf _all using `ref'
            local rc = _rc
        }
        quietly use `orig', clear
        capture csort `varlist', algorithm(`alg')
        local marked_rc = _rc
        local marked : sortedby
        if !`marked_rc' & "`marked'" != "`varlist'" local marked_rc = 9
        if !`marked_rc' {
            capture cf _all using `ref'
            local marked_rc = _rc
        }
        if !`rc' & !`marked_rc' test_pass "`testname' [alg=`alg']"
        else test_fail "`testname' [alg=`alg']" "plugin order rc=`rc', marked rc=`marked_rc'"
    }
    quietly use `orig', clear
end

foreach N in 1000 450000 {
    local algs = cond(`N' < 10000, "auto lsd msd", "auto lsd")
    clear
    set seed `=4021 + `N''
    quietly set obs `N'
    gen long id = _n
    _csort_word_strings s1, width(1)
    _csort_word_strings s7, width(7)
    _csort_word_strings s8, width(8)
    _csort_word_strings s9, width(9)
    _csort_word_strings s16, width(16)
    _csort_word_strings p16, width(16) prefix("ABCDEFGH")
    gen str8 few = cond(mod(id, 3) == 0, "North", cond(mod(id, 7) == 1, "East", ""))
    gen int n = runiformint(1, 4)
    gen double d = cond(runiform() < .1, .a, cond(runiform() < .1, ., round(rnormal(), .5)))
    foreach keys in "s1" "s7" "s8" "s9" "s16" "p16" "few" "s8 n" "n s8" "s16 d" ///
        "d s16" "few d n" "s1 s9 d" {
        _csort_plugin_order `keys', testname("word keys N=`N': `keys'") algs(`algs')
    }
}

* Wider strings: automatic selection sorts them as words too, eight bytes at
* a time, refining only rows that tie. Widths cross word boundaries; prefixes
* shared by every value end inside a word, on a word boundary and one byte
* short of the width, so most values tie on several words; long declared
* widths hold mostly short values.
foreach N in 1000 450000 {
    local algs = cond(`N' < 10000, "auto msd lsd", "auto msd")
    clear
    set seed `=5113 + `N''
    quietly set obs `N'
    gen long id = _n
    _csort_word_strings w17, width(17)
    _csort_word_strings w24, width(24) prefix("ABCDEFGHIJKLMNOP")
    _csort_word_strings w31, width(31) prefix("same prefix of twenty")
    _csort_word_strings w40, width(40) prefix("a prefix shared by all thirty-nine b")
    gen str80 w80 = "row " + string(runiformint(1, 200)) + " of a longer value" * runiformint(0, 3)
    gen str244 w244 = cond(runiform() < .3, "", "x" + string(runiformint(1, 50)))
    gen int n = runiformint(1, 4)
    gen double d = cond(runiform() < .1, .a, cond(runiform() < .1, ., round(rnormal(), .5)))
    foreach keys in "w17" "w24" "w31" "w40" "w80" "w244" "w40 d" "n w24" "w31 w17 n" "w80 id" {
        _csort_plugin_order `keys', testname("wide word keys N=`N': `keys'") algs(`algs')
    }
}

* e(sample) and stored estimation samples follow the observations, as with sort
do "tests/stata/lib/esample_helpers.do"
capture program drop _csort_esample_setup
program define _csort_esample_setup
    clear
    quietly set obs 40
    gen long id = _n
    gen double x = mod(_n * 17, 41) + _n / 100
    gen double y = x + mod(_n * 7, 5)
    gen str3 s = char(65 + mod(_n * 13, 26)) + string(_n)
    gen byte g = mod(_n, 3) != 0
    quietly regress y x if !g
    estimates store m2
    quietly regress y x if g
    estimates store m1
    if "$CTOOLS_esample_unnamed" == "1" quietly regress y x if g & id > 5
end
foreach unnamed in 0 1 {
    global CTOOLS_esample_unnamed `unnamed'
    foreach spec in "x" "s" "g x" "x, stream(1)" "x, algorithm(msd)" "x, nosortedby" {
        local nspec : subinstr local spec ", nosortedby" ""
        local nspec : subinstr local nspec ", stream(1)" ""
        local nspec : subinstr local nspec ", algorithm(msd)" ""
        _ctools_esample_case, setup(_csort_esample_setup) native(sort `nspec') ///
            ctools(csort `spec') testname("e(sample) after csort `spec' (unnamed=`unnamed')")
    }
}
global CTOOLS_esample_unnamed
* Without estimation results nothing changes
clear
quietly set obs 5
gen double x = 6 - _n
csort x
local f : e(functions)
if "`f'" == "" & x[1] == 1 test_pass "csort without estimation results"
else test_fail "csort without estimation results" "functions=[`f']"

* RELEASE-05: wide data, where per-variable lists exceeded the plugin argument.
* Compared in Mata: cf would hold both datasets, twice c(maxvar)'s default.
capture noisily {
    clear
    set obs 50
    set seed 7
    gen double id = runiform()
    forvalues j = 1/2600 {
        gen byte v`j' = mod(_n * `j', 7)
    }
    gen str5 s = string(_n)
    tempfile g3_wide
    save `g3_wide'
    foreach keys in "id" "v1-v1200 id" {
        use `g3_wide', clear
        sort `keys'
        mata: g3_num = st_data(., "id v1-v2600"); g3_str = st_sdata(., "s")
        use `g3_wide', clear
        csort `keys'
        mata: st_local("g3_same", strofreal(g3_num == st_data(., "id v1-v2600") & g3_str == st_sdata(., "s")))
        mata: mata drop g3_num g3_str
        assert `g3_same'
    }
}
if _rc test_fail "RELEASE-05 csort on 2,602 variables and 1,201 keys" "r(`=_rc')"
else test_pass "RELEASE-05 csort on 2,602 variables and 1,201 keys"

* SORT-01, SORT-02, SORT-05, against sort.
* SORT-01: sort varlist in range orders only that range (csort is stable,
* so the result is sort's with stable); sortedby only for the whole data
clear
set obs 12
gen x = mod(_n * 7, 4)
gen str2 s = char(65 + mod(_n, 3))
gen o = _n
tempfile gap_sort
save `gap_sort'
foreach spec in "x in 3/9" "x in 1/12" "x in f/l" "s x in 2/10" "x in 5" "x in -4/l" "x in 1/12, nosortedby" {
    local opts ""
    local nsb 0
    if strpos("`spec'", ", nosortedby") {
        local spec = subinstr("`spec'", ", nosortedby", "", 1)
        local opts ", nosortedby"
        local nsb 1
    }
    use `gap_sort', clear
    sort `spec', stable
    mata: st_local("n_order", invtokens(strofreal(st_data(., "o")')))
    local n_sb : sortedby
    if `nsb' local n_sb ""
    use `gap_sort', clear
    capture csort `spec' `opts'
    local rc = _rc
    mata: st_local("c_order", invtokens(strofreal(st_data(., "o")')))
    local c_sb : sortedby
    if !`rc' & "`n_order'" == "`c_order'" & "`n_sb'" == "`c_sb'" test_pass "SORT-01 csort `spec'`opts'"
    else test_fail "SORT-01 csort `spec'`opts'" "rc=`rc' order [`c_order'] vs [`n_order'], sortedby [`c_sb'] vs [`n_sb']"
}
foreach spec in "x in 13/14" "x if x > 1" "x in 0" {
    use `gap_sort', clear
    capture sort `spec'
    local nrc = _rc
    capture csort `spec'
    if _rc == `nrc' & `nrc' test_pass "SORT-01 csort `spec': r(`nrc')"
    else test_fail "SORT-01 csort `spec'" "csort r(`=_rc'), sort r(`nrc')"
}
* SORT-02: stable is accepted (csort is always stable)
use `gap_sort', clear
sort x, stable
mata: st_local("n_order", invtokens(strofreal(st_data(., "o")')))
use `gap_sort', clear
capture csort x, stable
local rc = _rc
mata: st_local("c_order", invtokens(strofreal(st_data(., "o")')))
if !`rc' & "`n_order'" == "`c_order'" & "`: sortedby'" == "x" test_pass "SORT-02 csort x, stable"
else test_fail "SORT-02 csort x, stable" "rc=`rc'"
* SORT-05: frame alias variables (Stata 18), as keys and as other variables
if c(stata_version) >= 18 {
    capture noisily {
        clear
        set obs 9
        gen id = mod(_n, 3) + 1
        gen v = 10 - _n
        gen o = _n
        capture frame drop gap_other
        frame create gap_other
        frame gap_other {
            set obs 3
            gen id = _n
            gen z = 10 * mod(_n, 2)
        }
        frlink m:1 id, frame(gap_other)
        fralias add z, from(gap_other)
        foreach keys in "v" "z" "z v" "id z" {
            preserve
            csort `keys'
            mata: st_local("c_order", invtokens(strofreal(vec(st_data(., "o z"))')))
            mata: st_local("c_alias", strofreal(st_isalias("z")))
            restore
            preserve
            sort `keys', stable
            mata: st_local("n_full", invtokens(strofreal(vec(st_data(., "o z"))')))
            restore
            if "`c_order'" == "`n_full'" & `c_alias' test_pass "SORT-05 csort `keys' with a frame alias variable"
            else test_fail "SORT-05 csort `keys' with a frame alias variable" "[`c_order'] vs [`n_full'], alias=`c_alias'"
        }
        clear
        frame drop gap_other
    }
    if _rc test_fail "SORT-05 frame alias setup" "r(`=_rc')"
}
clear

* csort keeps no copy of the data. In every mode the sort itself must carry
* each column, the sort marker and the hidden e(sample) to the new order.
capture program drop _csort_modes_case
program define _csort_modes_case
    syntax, MODE(string) THReads(integer) ESTimates(integer)
    clear
    set obs 8
    gen long id = _n
    gen double key = 9 - id
    gen double y = id + mod(id, 2)
    gen str8 payload = "row " + string(id)
    label var payload "original payload"
    if `estimates' quietly regress y id if id <= 5
    gen byte sample_before = e(sample)
    sort id
    local options
    if "`mode'" == "standard" local options nostream
    if "`mode'" == "stream" local options stream(1)
    csort key, `options' threads(`threads')
    assert "`: sortedby'" == "key"
    assert key == _n & id == 9 - _n
    assert payload == "row " + string(id)
    assert "`: variable label payload'" == "original payload"
    assert e(sample) == sample_before
    csort id, `options' threads(`threads') nosortedby
    assert "`: sortedby'" == ""
    assert id == _n & key == 9 - _n
    assert payload == "row " + string(id)
    assert e(sample) == sample_before
end
foreach mode in auto standard stream {
    foreach threads in 1 8 {
        foreach estimates in 0 1 {
            capture noisily _csort_modes_case, mode(`mode') threads(`threads') ///
                estimates(`estimates')
            local rc = _rc
            if `rc' test_fail "csort modes `mode' `threads' `estimates'" "r(`rc')"
            else test_pass "csort modes `mode' `threads' `estimates'"
        }
    }
}
noi print_summary "csort"
}

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
