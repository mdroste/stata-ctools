* csort: named cases share this file, each do-call has its own local scope.
gettoken __case 0 : 0
macro shift
if "`__case'" == "" local __case "csort"

if "`__case'" == "csort" {
* validate_csort.do
* Comprehensive validation tests for csort vs native Stata sort
* Tests all sort algorithms and data type scenarios
* Algorithms tested:
* - lsd (default): LSD radix sort
* - msd: MSD radix sort
* - timsort: Timsort
* - sample: Sample sort
* - counting: Counting sort
* - merge: Parallel merge sort
* - ips4o: In-place parallel super scalar samplesort

* Load setup (works from project root or validation dir)
do "validation/support/validate_setup.do"

quietly {

noi di as text "Running validation tests for csort..."

* Plugin functionality check
sysuse auto, clear
capture csort price
if _rc != 0 {
    test_fail "csort plugin load" "plugin returned error `=_rc'"
    print_summary "csort"
    exit 1
}
test_pass "csort plugin loads and runs"

* Default algorithm (LSD) - comprehensive tests

* Single numeric variable
sysuse auto, clear
benchmark_sort price, testname("numeric: price")

sysuse auto, clear
benchmark_sort mpg, testname("numeric: mpg")

sysuse auto, clear
benchmark_sort weight, testname("numeric: weight")

* Single string variable
sysuse auto, clear
benchmark_sort make, testname("string: make")

* Binary/categorical variable
sysuse auto, clear
benchmark_sort foreign, testname("binary: foreign")

* Variable with missing values
sysuse auto, clear
benchmark_sort rep78, testname("with missings: rep78")

* Multiple sort keys
sysuse auto, clear
benchmark_sort foreign price, testname("two keys: foreign price")

sysuse auto, clear
benchmark_sort foreign rep78 price, testname("three keys: foreign rep78 price")

sysuse auto, clear
benchmark_sort make price, testname("mixed keys: make price")

* SECTION 3: MSD Radix Sort algorithm
print_section "MSD Radix Sort Algorithm"

sysuse auto, clear
benchmark_sort price, testname("numeric: price") algorithm(msd)

sysuse auto, clear
benchmark_sort make, testname("string: make") algorithm(msd)

sysuse census, clear
benchmark_sort state, testname("string: state") algorithm(msd)

sysuse auto, clear
benchmark_sort foreign make, testname("mixed: foreign make") algorithm(msd)

sysuse auto, clear
benchmark_sort rep78, testname("with missings") algorithm(msd)

* SECTION 4: Timsort algorithm
print_section "Timsort Algorithm"

sysuse auto, clear
benchmark_sort price, testname("numeric: price") algorithm(timsort)

sysuse auto, clear
benchmark_sort mpg weight, testname("multi-numeric") algorithm(timsort)

sysuse auto, clear
benchmark_sort make, testname("string: make") algorithm(timsort)

sysuse auto, clear
benchmark_sort rep78, testname("with missings") algorithm(timsort)

* Already sorted (timsort excels here)
clear
set obs 5000
gen x = _n
benchmark_sort x, testname("already sorted") algorithm(timsort)

* Reverse sorted
clear
set obs 5000
gen x = 5000 - _n
benchmark_sort x, testname("reverse sorted") algorithm(timsort)

* SECTION 5: Sample Sort algorithm
print_section "Sample Sort Algorithm"

sysuse auto, clear
benchmark_sort price, testname("numeric: price") algorithm(sample)

sysuse auto, clear
benchmark_sort make, testname("string: make") algorithm(sample)

sysuse census, clear
benchmark_sort state, testname("string: state") algorithm(sample)

sysuse auto, clear
benchmark_sort foreign make, testname("mixed: foreign make") algorithm(sample)

sysuse auto, clear
benchmark_sort rep78, testname("with missings") algorithm(sample)

* SECTION 6: Counting Sort algorithm
print_section "Counting Sort Algorithm"

sysuse auto, clear
benchmark_sort foreign, testname("binary (0/1)") algorithm(counting)

sysuse auto, clear
benchmark_sort rep78, testname("small int range") algorithm(counting)

clear
set obs 5000
set seed 12345
gen year = runiformint(1990, 2023)
benchmark_sort year, testname("year data") algorithm(counting)

sysuse auto, clear
benchmark_sort foreign rep78, testname("multi-int") algorithm(counting)

* SECTION 7: Parallel Merge Sort algorithm
print_section "Parallel Merge Sort Algorithm"

sysuse auto, clear
benchmark_sort price, testname("numeric: price") algorithm(merge)

sysuse auto, clear
benchmark_sort make, testname("string: make") algorithm(merge)

sysuse census, clear
benchmark_sort state, testname("string: state") algorithm(merge)

sysuse auto, clear
benchmark_sort foreign make, testname("mixed: foreign make") algorithm(merge)

sysuse auto, clear
benchmark_sort rep78, testname("with missings") algorithm(merge)

* SECTION 8: IPS4o algorithm
print_section "IPS4o Algorithm"

sysuse auto, clear
benchmark_sort price, testname("numeric: price") algorithm(ips4o)

sysuse auto, clear
benchmark_sort make, testname("string: make") algorithm(ips4o)

sysuse census, clear
benchmark_sort state, testname("string: state") algorithm(ips4o)

sysuse auto, clear
benchmark_sort foreign make, testname("mixed: foreign make") algorithm(ips4o)

sysuse auto, clear
benchmark_sort rep78, testname("with missings") algorithm(ips4o)

* Already sorted
clear
set obs 5000
gen x = _n
benchmark_sort x, testname("already sorted") algorithm(ips4o)

* Reverse sorted
clear
set obs 5000
gen x = 5000 - _n
benchmark_sort x, testname("reverse sorted") algorithm(ips4o)

* SECTION 9: Sysuse Built-in Datasets
print_section "Sysuse Built-in Datasets"

* auto dataset - various keys
sysuse auto, clear
benchmark_sort make, testname("auto: make")

sysuse auto, clear
benchmark_sort price mpg, testname("auto: price mpg")

sysuse auto, clear
benchmark_sort foreign rep78 price, testname("auto: foreign rep78 price")

* auto2 dataset
capture sysuse auto2, clear
if _rc == 0 {
    benchmark_sort make, testname("auto2: make")

    sysuse auto2, clear
    benchmark_sort price, testname("auto2: price")
}
else {
    test_fail "required fixture: auto2" "dataset could not be loaded"
}

* bplong dataset (blood pressure long format)
capture sysuse bplong, clear
if _rc == 0 {
    benchmark_sort patient, testname("bplong: patient")

    sysuse bplong, clear
    benchmark_sort when, testname("bplong: when")

    sysuse bplong, clear
    benchmark_sort patient when, testname("bplong: patient when")

    sysuse bplong, clear
    benchmark_sort bp, testname("bplong: bp")
}
else {
    test_fail "required fixture: bplong" "dataset could not be loaded"
}

* bpwide dataset (blood pressure wide format)
capture sysuse bpwide, clear
if _rc == 0 {
    benchmark_sort patient, testname("bpwide: patient")

    sysuse bpwide, clear
    benchmark_sort bp_before, testname("bpwide: bp_before")
}
else {
    test_fail "required fixture: bpwide" "dataset could not be loaded"
}

* cancer dataset (survival data)
capture sysuse cancer, clear
if _rc == 0 {
    benchmark_sort studytime, testname("cancer: studytime")

    sysuse cancer, clear
    benchmark_sort age, testname("cancer: age")

    sysuse cancer, clear
    benchmark_sort drug studytime, testname("cancer: drug studytime")
}
else {
    test_fail "required fixture: cancer" "dataset could not be loaded"
}

* census dataset
sysuse census, clear
benchmark_sort state, testname("census: state")

sysuse census, clear
benchmark_sort region, testname("census: region")

sysuse census, clear
benchmark_sort pop, testname("census: pop")

sysuse census, clear
benchmark_sort region state, testname("census: region state")

sysuse census, clear
benchmark_sort region pop, testname("census: region pop")

sysuse census, clear
benchmark_sort medage, testname("census: medage")

* citytemp dataset
capture sysuse citytemp, clear
if _rc == 0 {
    benchmark_sort division, testname("citytemp: division")

    sysuse citytemp, clear
    benchmark_sort region, testname("citytemp: region")

    sysuse citytemp, clear
    benchmark_sort tempjan, testname("citytemp: tempjan")

    sysuse citytemp, clear
    benchmark_sort tempjuly, testname("citytemp: tempjuly")
}
else {
    test_fail "required fixture: citytemp" "dataset could not be loaded"
}

* gnp96 dataset
capture sysuse gnp96, clear
if _rc == 0 {
    benchmark_sort date, testname("gnp96: date")

    sysuse gnp96, clear
    benchmark_sort gnp96, testname("gnp96: gnp96")
}
else {
    test_fail "required fixture: gnp96" "dataset could not be loaded"
}

* lifeexp dataset
capture sysuse lifeexp, clear
if _rc == 0 {
    benchmark_sort country, testname("lifeexp: country")

    sysuse lifeexp, clear
    benchmark_sort region, testname("lifeexp: region")

    sysuse lifeexp, clear
    benchmark_sort lexp, testname("lifeexp: lexp")

    sysuse lifeexp, clear
    benchmark_sort region lexp, testname("lifeexp: region lexp")
}
else {
    test_fail "required fixture: lifeexp" "dataset could not be loaded"
}

* nlsw88 dataset
capture sysuse nlsw88, clear
if _rc == 0 {
    benchmark_sort idcode, testname("nlsw88: idcode")

    sysuse nlsw88, clear
    benchmark_sort age, testname("nlsw88: age")

    sysuse nlsw88, clear
    benchmark_sort wage, testname("nlsw88: wage")

    sysuse nlsw88, clear
    benchmark_sort industry, testname("nlsw88: industry")

    sysuse nlsw88, clear
    benchmark_sort occupation, testname("nlsw88: occupation")

    sysuse nlsw88, clear
    benchmark_sort industry occupation, testname("nlsw88: industry occupation")
}
else {
    test_fail "required fixture: nlsw88" "dataset could not be loaded"
}

* pop2000 dataset
capture sysuse pop2000, clear
if _rc == 0 {
    benchmark_sort agegrp, testname("pop2000: agegrp")

    sysuse pop2000, clear
    benchmark_sort total, testname("pop2000: total")
}
else {
    test_fail "required fixture: pop2000" "dataset could not be loaded"
}

* sp500 dataset
capture sysuse sp500, clear
if _rc == 0 {
    benchmark_sort date, testname("sp500: date")

    sysuse sp500, clear
    benchmark_sort close, testname("sp500: close")

    sysuse sp500, clear
    benchmark_sort volume, testname("sp500: volume")
}
else {
    test_fail "required fixture: sp500" "dataset could not be loaded"
}

* uslifeexp dataset
capture sysuse uslifeexp, clear
if _rc == 0 {
    benchmark_sort year, testname("uslifeexp: year")

    sysuse uslifeexp, clear
    benchmark_sort le, testname("uslifeexp: le")
}
else {
    test_fail "required fixture: uslifeexp" "dataset could not be loaded"
}

* voter dataset
capture sysuse voter, clear
if _rc == 0 {
    benchmark_sort candidat, testname("voter: candidat")

    sysuse voter, clear
    benchmark_sort inc, testname("voter: inc")

    sysuse voter, clear
    benchmark_sort pop, testname("voter: pop")
}
else {
    test_fail "required fixture: voter" "dataset could not be loaded"
}

* SECTION 10: Webuse Datasets
print_section "Webuse Datasets"

* lifeexp dataset (webuse version)
ctools_fixture lifeexp, clear
benchmark_sort country, testname("webuse lifeexp: country")

ctools_fixture lifeexp, clear
benchmark_sort lexp, testname("webuse lifeexp: life expectancy")

* nlswork dataset (panel data)
ctools_fixture nlswork, clear
benchmark_sort idcode, testname("nlswork: idcode")

ctools_fixture nlswork, clear
benchmark_sort year, testname("nlswork: year")

ctools_fixture nlswork, clear
benchmark_sort idcode year, testname("nlswork: idcode year")

ctools_fixture nlswork, clear
benchmark_sort ln_wage, testname("nlswork: ln_wage")

ctools_fixture nlswork, clear
benchmark_sort age, testname("nlswork: age")

ctools_fixture nlswork, clear
benchmark_sort union, testname("nlswork: union")

* grunfeld dataset (panel data)
capture ctools_fixture grunfeld, clear
if _rc == 0 {
    benchmark_sort company, testname("grunfeld: company")

    ctools_fixture grunfeld, clear
    benchmark_sort year, testname("grunfeld: year")

    ctools_fixture grunfeld, clear
    benchmark_sort company year, testname("grunfeld: company year")

    ctools_fixture grunfeld, clear
    benchmark_sort invest, testname("grunfeld: invest")
}
else {
    test_fail "required fixture: grunfeld" "dataset could not be loaded"
}

* educ99gdp dataset
ctools_fixture educ99gdp, clear
benchmark_sort country, testname("educ99gdp: country")

ctools_fixture educ99gdp, clear
benchmark_sort public, testname("educ99gdp: public spending")

* bplong webuse
capture ctools_fixture bplong, clear
if _rc == 0 {
    benchmark_sort patient when, testname("webuse bplong: patient when")
}
else {
    test_fail "required fixture: bplong" "dataset could not be loaded"
}

* cancer webuse
capture ctools_fixture cancer, clear
if _rc == 0 {
    benchmark_sort studytime, testname("webuse cancer: studytime")

    ctools_fixture cancer, clear
    benchmark_sort age drug, testname("webuse cancer: age drug")
}
else {
    test_fail "required fixture: cancer" "dataset could not be loaded"
}

* SECTION 11: Empty/Minimal Dataset Edge Cases
print_section "Pathological - Empty/Minimal Datasets"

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
    benchmark_sort x, testname("single obs") algorithm(`alg')
}

* Two observations - all algorithms
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 2
    gen x = 2 - _n
    benchmark_sort x, testname("two obs") algorithm(`alg')
}

* Two observations - reverse order
clear
set obs 2
gen x = 3 - _n
benchmark_sort x, testname("two obs reverse")

* Single observation with string
clear
set obs 1
gen str20 s = "only_value"
benchmark_sort s, testname("single obs string")

* Two observations with strings
clear
set obs 2
gen str10 s = cond(_n == 1, "beta", "alpha")
benchmark_sort s, testname("two obs strings")

* 1x1 dataset (single obs, single var)
clear
set obs 1
gen x = 1
benchmark_sort x, testname("1x1 dataset")

* Single observation with many variables
clear
set obs 1
forvalues i = 1/20 {
    gen v`i' = `i'
}
benchmark_sort v1 v10 v20, testname("1 obs, 20 vars, 3 keys")

* Many observations, single variable
clear
set obs 1000
gen x = _n
benchmark_sort x, testname("1000 obs, 1 var")

* SECTION 12: Missing Value Patterns
print_section "Pathological - Missing Value Patterns"

* All missing numeric
clear
set obs 100
gen x = .
benchmark_sort x, testname("all missing numeric")

* All missing with multiple algorithms
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 100
    gen x = .
    benchmark_sort x, testname("all missing") algorithm(`alg')
}

* First observation missing
clear
set obs 20
gen x = _n
replace x = . in 1
benchmark_sort x, testname("first obs missing")

* Last observation missing
clear
set obs 20
gen x = _n
replace x = . in 20
benchmark_sort x, testname("last obs missing")

* First and last missing
clear
set obs 20
gen x = _n
replace x = . in 1
replace x = . in 20
benchmark_sort x, testname("first and last missing")

* Half missing (alternating)
clear
set obs 1000
gen x = cond(mod(_n, 2) == 0, _n, .)
benchmark_sort x, testname("half missing alternating")

* Sparse data (mostly missing, 10% filled)
clear
set obs 1000
gen x = .
replace x = runiform() if runiform() < 0.1
benchmark_sort x, testname("sparse (90% missing)")

* Dense missing (90% missing at start)
clear
set obs 1000
gen x = .
replace x = _n if _n > 900
benchmark_sort x, testname("missing at start (90%)")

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
benchmark_sort x, testname("extended missing (.a-.z)")

* Multiple variables with different missing patterns
clear
set obs 100
gen x = _n
gen y = _n * 2
gen z = _n * 3
replace x = . if mod(_n, 2) == 0
replace y = . if mod(_n, 3) == 0
replace z = . if mod(_n, 5) == 0
benchmark_sort x y z, testname("multi-var different missing patterns")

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
benchmark_sort x y, testname("checkerboard missing")

* SECTION 13: String Edge Cases
print_section "Pathological - String Edge Cases"

* All empty strings
clear
set obs 100
gen str10 s = ""
benchmark_sort s, testname("all empty strings")

* Empty strings mixed with values
clear
set obs 100
gen str10 s = ""
replace s = "value" + string(_n) if mod(_n, 2) == 0
benchmark_sort s, testname("mixed empty strings")

* Single character strings
clear
set obs 26
gen str1 s = char(64 + _n)
benchmark_sort s, testname("single char strings (A-Z)")

* Variable length strings (1 to 100 chars)
clear
set obs 100
gen str100 s = substr("a" * 100, 1, _n)
benchmark_sort s, testname("variable length strings (1-100 chars)")

* Very long strings (200 chars)
clear
set obs 50
gen str244 s = "x" * 200
replace s = char(65 + mod(_n, 26)) * 200
benchmark_sort s, testname("very long strings (200 chars)")

* Mixed case strings
clear
set obs 50
gen str20 s = "Item" + string(_n)
replace s = "ITEM" + string(_n) if mod(_n, 2) == 0
replace s = "item" + string(_n) if mod(_n, 3) == 0
benchmark_sort s, testname("mixed case strings")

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
benchmark_sort text, testname("strings with special chars")

* Strings with leading/trailing spaces
clear
set obs 20
gen str20 s = " " * mod(_n, 5) + "text" + " " * mod(_n, 3)
benchmark_sort s, testname("strings with spaces")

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
benchmark_sort numstr, testname("numeric-looking strings")

* Unicode/international characters (basic Latin)
clear
input id str50 name
1 "Jose Garcia"
2 "Francois Muller"
3 "Soren Jensen"
4 "Cafe Creme"
5 "Naive Resume"
end
benchmark_sort name, testname("basic Latin chars")

* Repeated strings (many duplicates)
clear
set obs 1000
gen str10 s = "cat" + string(mod(_n, 5) + 1)
benchmark_sort s, testname("repeated strings (5 unique)")

* SECTION 14: Numeric Edge Cases
print_section "Pathological - Numeric Edge Cases"

* All zeros
clear
set obs 100
gen x = 0
benchmark_sort x, testname("all zeros")

* Negative zeros
clear
set obs 50
gen double x = -0.0
replace x = 0.0 if _n > 25
benchmark_sort x, testname("negative zeros")

* Very small numbers (near zero)
clear
set obs 100
gen double x = runiform() * 1e-15
benchmark_sort x, testname("very small (1e-15)")

* Very large numbers
clear
set obs 100
gen double x = runiform() * 1e15
benchmark_sort x, testname("very large (1e15)")

* Extreme double values
clear
set obs 10
gen double x = .
replace x = 1e308 in 1
replace x = -1e308 in 2
replace x = 1e-308 in 3
replace x = -1e-308 in 4
replace x = 0 in 5/10
benchmark_sort x, testname("extreme double values (1e308)")

* Scientific notation range
clear
set obs 20
gen double x = .
forvalues i = 1/10 {
    replace x = 1e`i' in `i'
    replace x = -1e`i' in `=`i'+10'
}
benchmark_sort x, testname("scientific notation range")

* Negative numbers only
clear
set obs 100
gen x = -_n
benchmark_sort x, testname("negative numbers only")

* Mixed positive and negative
clear
set obs 100
gen x = _n - 50
benchmark_sort x, testname("mixed positive/negative centered")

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
benchmark_sort x, testname("integer boundary values")

* Byte type
clear
set obs 100
gen byte x = mod(_n, 256) - 128
benchmark_sort x, testname("byte type")

* Int type
clear
set obs 1000
gen int x = mod(_n, 65536) - 32768
benchmark_sort x, testname("int type")

* Long type
clear
set obs 1000
gen long x = _n * 100000
benchmark_sort x, testname("long type")

* Float type
clear
set obs 1000
gen float x = runiform()
benchmark_sort x, testname("float type")

* Double type
clear
set obs 1000
gen double x = runiform() * 1e10
benchmark_sort x, testname("double type")

* All numeric types together
clear
set obs 100
gen byte b = mod(_n, 100) - 50
gen int i = _n * 100 - 5000
gen long l = _n * 100000
gen float f = runiform() - 0.5
gen double d = runiform() * 1e10 - 5e9
benchmark_sort b i l f d, testname("all numeric types (5 keys)")

* SECTION 15: Data Patterns
print_section "Pathological - Data Patterns"

* Already sorted (ascending)
clear
set obs 10000
gen x = _n
benchmark_sort x, testname("already sorted asc")

* Already sorted (descending = reverse sorted)
clear
set obs 10000
gen x = 10000 - _n
benchmark_sort x, testname("reverse sorted")

* All same values - all algorithms
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 1000
    gen x = 5
    benchmark_sort x, testname("all same values") algorithm(`alg')
}

* Two distinct values only
clear
set obs 10000
gen x = mod(_n, 2)
benchmark_sort x, testname("binary values (0/1)")

* Three distinct values
clear
set obs 10000
gen x = mod(_n, 3)
benchmark_sort x, testname("three values (0/1/2)")

* Alternating pattern
clear
set obs 5000
gen x = mod(_n, 2)
benchmark_sort x, testname("alternating 0/1")

* Saw-tooth pattern
clear
set obs 5000
gen x = mod(_n, 100)
benchmark_sort x, testname("saw-tooth (mod 100)")

* Nearly sorted (1% out of place)
clear
set obs 10000
gen x = _n
replace x = 10000 - _n if runiform() < 0.01
benchmark_sort x, testname("nearly sorted (1% disturbed)")

* Nearly sorted (5% out of place)
clear
set obs 10000
gen x = _n
replace x = 10000 - _n if runiform() < 0.05
benchmark_sort x, testname("nearly sorted (5% disturbed)")

* Pipe organ pattern (1,2,3,...,n,...,3,2,1)
clear
set obs 2000
gen x = cond(_n <= 1000, _n, 2001 - _n)
benchmark_sort x, testname("pipe organ pattern")

* Random shuffle of sequential
clear
set obs 5000
gen x = _n
gen r = runiform()
sort r
drop r
benchmark_sort x, testname("random shuffle of 1:5000")

* Many duplicates (sqrt(n) unique values)
clear
set obs 10000
gen x = runiformint(1, 100)
benchmark_sort x, testname("many duplicates (100 unique/10K)")

* Few duplicates (n/2 unique values)
clear
set obs 10000
gen x = runiformint(1, 5000)
benchmark_sort x, testname("few duplicates (5K unique/10K)")

* Block pattern (runs of same value)
clear
set obs 10000
gen x = ceil(_n / 100)
benchmark_sort x, testname("block pattern (100-run blocks)")

* SECTION 16: Dimension Stress Tests
print_section "Pathological - Dimension Stress Tests"

* Very wide (many sort keys)
clear
set obs 100
forvalues i = 1/10 {
    gen v`i' = runiformint(1, 10)
}
benchmark_sort v1 v2 v3 v4 v5 v6 v7 v8 v9 v10, testname("10 sort keys")

* Wide dataset with mixed types
clear
set obs 100
forvalues i = 1/5 {
    gen n`i' = runiform()
    gen str10 s`i' = "val" + string(runiformint(1, 20))
}
benchmark_sort n1 s1 n2 s2 n3, testname("wide mixed types (5 keys)")

* Square dataset
clear
set obs 100
forvalues i = 1/10 {
    gen v`i' = runiform()
}
benchmark_sort v1 v5 v10, testname("square dataset (100x10)")

* Deep dataset (many rows, few columns)
clear
set obs 50000
gen x = runiform()
gen y = runiformint(1, 1000)
benchmark_sort x, testname("deep: 50K rows single key")

clear
set obs 50000
gen x = runiform()
gen y = runiformint(1, 1000)
benchmark_sort y x, testname("deep: 50K rows two keys")

* SECTION 17: Large Dataset Tests
print_section "Large Dataset Tests"

* 10K observations - random floats
clear
set seed 12345
set obs 10000
gen value = runiform()
benchmark_sort value, testname("10K random floats")

* 10K observations - random integers
clear
set seed 12345
set obs 10000
gen group = runiformint(1, 100)
benchmark_sort group, testname("10K random ints")

* 10K observations - random strings
clear
set seed 12345
set obs 10000
gen str20 label = "item" + string(runiformint(1, 500))
benchmark_sort label, testname("10K random strings")

* 50K observations - random normal
clear
set seed 54321
set obs 50000
gen value = rnormal()
benchmark_sort value, testname("50K random normal")

* 50K observations - group + id
clear
set seed 54321
set obs 50000
gen id = _n
gen group = runiformint(1, 500)
benchmark_sort group id, testname("50K group + id")

* 100K observations - single numeric
clear
set seed 11111
set obs 100000
gen value = runiform()
benchmark_sort value, testname("100K random uniform")

* 100K observations - with groups
clear
set seed 22222
set obs 100000
gen group = runiformint(1, 100)
gen subgroup = runiformint(1, 50)
gen value = runiform()
benchmark_sort group subgroup, testname("100K group + subgroup")

* SECTION 18: Multi-Key Sort Edge Cases
print_section "Multi-Key Sort Edge Cases"

* Three numeric keys
sysuse auto, clear
benchmark_sort foreign rep78 price, testname("three numeric keys")

* Four keys mixed
sysuse auto, clear
benchmark_sort foreign rep78 mpg weight, testname("four keys")

* String + multiple numeric
sysuse auto, clear
benchmark_sort make foreign price, testname("string + 2 numeric")

* All same first key, different second
clear
set obs 1000
gen x = 1
gen y = 1000 - _n
benchmark_sort x y, testname("same first key, varying second")

* All same first two keys, different third
clear
set obs 1000
gen x = 1
gen y = 2
gen z = runiform()
benchmark_sort x y z, testname("same first two keys")

* Numeric + string + numeric
clear
set obs 500
gen n1 = runiformint(1, 10)
gen str10 s = "cat" + string(mod(_n, 5))
gen n2 = runiform()
benchmark_sort n1 s n2, testname("numeric + string + numeric")

* String + numeric + string
clear
set obs 500
gen str10 s1 = "grp" + string(mod(_n, 3))
gen n = runiformint(1, 100)
gen str10 s2 = "sub" + string(mod(_n, 7))
benchmark_sort s1 n s2, testname("string + numeric + string")

* Multiple keys with missing values in different columns
clear
set obs 500
gen x = _n
gen y = _n * 2
gen z = _n * 3
replace x = . if mod(_n, 7) == 0
replace y = . if mod(_n, 11) == 0
replace z = . if mod(_n, 13) == 0
benchmark_sort x y z, testname("3 keys with different missing patterns")

* Many keys with some duplicates
clear
set obs 1000
gen a = runiformint(1, 5)
gen b = runiformint(1, 10)
gen c = runiformint(1, 20)
gen d = runiformint(1, 50)
gen e = _n
benchmark_sort a b c d e, testname("5 keys with varying cardinality")

* SECTION 19: Algorithm Comparison on Pathological Cases
print_section "Algorithm Comparison - Pathological Cases"

* Already sorted - all algorithms
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 5000
    gen x = _n
    benchmark_sort x, testname("already sorted") algorithm(`alg')
}

* Reverse sorted - all algorithms
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 5000
    gen x = 5000 - _n
    benchmark_sort x, testname("reverse sorted") algorithm(`alg')
}

* Many duplicates - all algorithms
foreach alg in lsd msd timsort sample merge ips4o {
    clear
    set obs 5000
    gen x = mod(_n, 10)
    benchmark_sort x, testname("many duplicates") algorithm(`alg')
}

* Large strings - key algorithms
foreach alg in lsd msd timsort merge {
    clear
    set obs 500
    gen str100 s = char(65 + mod(_n, 26)) * 50
    benchmark_sort s, testname("large strings") algorithm(`alg')
}

* SECTION 20: Streaming mode (stream option)
print_section "Streaming Mode"

* Exercise the actual streaming option and compare the untouched output.
sysuse auto, clear
benchmark_sort price, testname("stream: numeric price") algorithm(lsd) stream(2)
sysuse auto, clear
benchmark_sort make, testname("stream: string make") stream(2)
sysuse auto, clear
benchmark_sort foreign make, testname("stream: mixed foreign make") algorithm(lsd) stream(2)
sysuse auto, clear
benchmark_sort price, testname("stream(4): numeric price") stream(4)

* Streaming with string keys and numeric witnesses
clear
set obs 1000
set seed 42
gen str20 name = char(65 + mod(_n, 26)) + string(int(runiform() * 1000))
gen double val = runiform()
gen int group = mod(_n, 10)

benchmark_sort name, testname("stream(2): string key + numeric witnesses") stream(2)

* Streaming with multiple string variables
clear
set obs 500
set seed 99
gen str10 city = char(65 + mod(_n, 26)) + char(65 + mod(_n * 7, 26))
gen str15 state = char(65 + mod(_n * 3, 26)) + char(65 + mod(_n * 11, 26))
gen double pop = runiform() * 1000000
gen int zipcode = 10000 + mod(_n, 90000)

benchmark_sort pop, testname("stream(2): numeric key + multiple string witnesses") stream(2)

* SECTION 21: verbose option
print_section "Option Tests"

* Compare verbose output with an independent reference.
sysuse auto, clear
benchmark_sort price, testname("[syntax] verbose option") verbose

* SECTION 21: Stability and Consistency
print_section "Stability and Consistency"

* csort same data twice - should be identical
clear
set obs 1000
set seed 12345
gen x = runiform()
csort x
tempfile sorted1
save `sorted1', replace
csort x
tempfile sorted2
save `sorted2', replace
use `sorted1', clear
capture cf _all using `sorted2'
if _rc == 0 test_pass "double csort identical"
else test_fail "double csort" "results differ"

* csort then sort should match
clear
set obs 1000
set seed 54321
gen x = runiform()
gen orig_order = _n
csort x
tempfile csorted
save `csorted', replace
use `csorted', clear
gen csort_order = _n
sort orig_order
sort x
gen sort_order = _n
count if csort_order != sort_order
if r(N) == 0 test_pass "csort matches sort order"
else test_fail "order match" "`=r(N)' positions differ"

* Multiple csorts should be consistent
clear
set obs 1000
set seed 99999
gen x = runiformint(1, 100)
gen y = runiform()
csort x y
tempfile first
save `first', replace

clear
set obs 1000
set seed 99999
gen x = runiformint(1, 100)
gen y = runiform()
csort x y
capture cf _all using `first'
if _rc == 0 test_pass "csort reproducible with same seed"
else test_fail "csort reproducible" "results differ"

* SECTION 22: Real-World Synthetic Datasets
print_section "Synthetic Real-World Datasets"

* Panel data structure
clear
set obs 5000
gen id = ceil(_n / 10)
bysort id: gen time = _n
gen value = runiform()
benchmark_sort id time, testname("panel structure (500 ids x 10 times)")

* Survey data
clear
set obs 2000
gen respondent_id = _n
gen age = runiformint(18, 85)
gen str10 gender = cond(runiform() < 0.5, "Male", "Female")
gen income = runiformint(20000, 200000)
benchmark_sort age gender, testname("survey: age + gender")

clear
set obs 2000
gen respondent_id = _n
gen age = runiformint(18, 85)
gen income = runiformint(20000, 200000)
benchmark_sort income, testname("survey: income")

* Transaction data
clear
set obs 10000
gen transaction_id = _n
gen customer_id = runiformint(1, 500)
gen amount = round(runiform() * 1000, 0.01)
gen str10 status = cond(runiform() < 0.7, "Complete", cond(runiform() < 0.9, "Pending", "Cancelled"))
benchmark_sort customer_id transaction_id, testname("transactions: customer + id")

clear
set obs 10000
gen transaction_id = _n
gen amount = round(runiform() * 1000, 0.01)
benchmark_sort amount, testname("transactions: amount")

* Time series data
clear
set obs 5000
gen date = _n
gen value = runiform() + sin(_n / 100)
benchmark_sort date, testname("time series: date")

* SECTION 23: Sort Stability Tests (with witness variables)
* These tests include multiple witness variables of mixed types that reveal:
* 1. Whether rows with identical sort keys maintain their relative order
* 2. Whether non-key variables are correctly preserved during sort
* Unstable sorts will show "(stability differs)" instead of "(exact)".
print_section "Sort Stability Tests (with witness variables)"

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
    benchmark_sort key, testname("all same key") algorithm(`alg')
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
    benchmark_sort key, testname("binary key with witness") algorithm(`alg')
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
    benchmark_sort key, testname("10 unique keys with witness") algorithm(`alg')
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
    benchmark_sort key, testname("string key with witness") algorithm(`alg')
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
    benchmark_sort key1 key2, testname("two keys with witness") algorithm(`alg')
}

* SECTION 24: Intentional Error Tests
* These tests verify that csort returns the same error codes as Stata's sort
* when given invalid inputs or error conditions.
print_section "Intentional Error Tests"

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
capture sort x
local stata_rc = _rc
capture csort x
local csort_rc = _rc
if `stata_rc' == `csort_rc' test_pass "[error] constant variable (rc=`stata_rc')"
else test_fail "[error] constant variable" "stata rc=`stata_rc', csort rc=`csort_rc'"

* SECTION 25: Extended missing order from the plugin itself
* nosortedby skips the ado's final sort, so the plugin must already produce
* . < .a < ... < .z with ties in their original order, in every engine.
print_section "Extended Missing Order (plugin)"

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
print_section "String Keys as Words (plugin)"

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

* e(sample) and stored estimation samples follow the observations, as with sort
do "validation/support/esample_helpers.do"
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

* S3 gaps (FUNCTIONALITY_GAPS SORT-01, SORT-02, SORT-05), against sort.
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

* End of csort validation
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
global CTOOLS_COMPONENT_COMPLETE "csort"
    global CTOOLS_CASE_COMPLETE "csort"
    exit
}

if "`__case'" == "csort_identity" {
/* Already ordered input without a Stata sort marker must retain every payload
   and skip stores. A final-row inversion must still match native stable sort.
   str2045 payloads force the column fallback; other cases use row staging. */
capture do "validation/support/validate_setup.do"
if _rc != 0 do "validate_setup.do"

capture program drop _csort_identity_case
program define _csort_identity_case
    syntax, LAYOUT(string) ALGorithm(string) THReads(integer)
    clear
    quietly set obs 4096
    generate double key = floor((_n - 1) / 16)
    quietly replace key = -0 in 1
    quietly replace key = . in 4094
    quietly replace key = .a in 4095
    quietly replace key = .z in 4096
    generate long row = _n
    generate double payload = sin(_n) * _n
    local keys "key"
    if "`layout'" == "mixed" {
        generate str8 text = string(floor((_n - 1) / 32), "%08.0f")
        local keys "text key"
    }
    if "`layout'" == "fallback" {
        generate str2045 text = "row:" + string(_n)
    }
    local marked : sortedby
    assert `"`marked'"' == ""
    quietly datasignature
    local before `"`r(datasignature)'"'
    quietly csort `keys', algorithm(`algorithm') threads(`threads') nostream nosortedby
    assert r(time_store) == 0
    assert r(stream) == 0
    assert row == _n
    quietly datasignature
    assert `"`r(datasignature)'"' == `"`before'"'

    /* Only the last adjacent pair is inverted. A stable native oracle checks
       both the full key order and row alignment; nosortedby prevents Stata's
       metadata sort from concealing an incorrect plugin order. */
    quietly replace key = -1 in 4096
    tempfile expected
    preserve
    quietly sort `keys', stable
    quietly save `expected'
    restore
    quietly csort `keys', algorithm(`algorithm') threads(`threads') nostream nosortedby
    assert r(time_store) > 0
    quietly cf _all using `expected'
    local marked : sortedby
    assert `"`marked'"' == ""
end

capture program drop _csort_strl_case
program define _csort_strl_case
    syntax, STATE(string) MODE(string) KEY(string) API(string)
    clear
    local n = cond("`state'" == "empty", 0, cond("`state'" == "single", 1, 4))
    quietly set obs `n'
    generate long key = _n
    generate strL text = "payload:" + string(_n)
    generate long row = _n
    if "`state'" == "inverted" quietly replace key = -1 in 4
    if "`state'" == "marked" quietly sort key, stable
    local marked : sortedby
    quietly datasignature
    local before `"`r(datasignature)'"'
    local options ""
    if "`mode'" == "standard" local options "nostream"
    if "`mode'" == "stream" local options "stream(1)"
    if "`api'" == "ado" {
        * csort hands data with strL variables to sort (stable); nosortedby
        * drops the marker, including the already-sorted shortcut.
        preserve
        sort `key', stable
        tempfile expected
        quietly save `expected'
        restore
        csort `key', `options' nosortedby
        cf _all using `expected'
        local after : sortedby
        assert "`after'" == ""
        exit
    }
    * The plugin itself still refuses strL I/O.
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    local index = cond("`key'" == "key", 1, 2)
    capture plugin call ctools_plugin key text row, "csort `index' `options'"
    local rc = _rc
    assert `rc' == 109
    assert row == _n & text == "payload:" + string(_n)
    quietly datasignature
    assert `"`r(datasignature)'"' == `"`before'"'
    local after : sortedby
    assert `"`after'"' == `"`marked'"'
end

quietly {
    foreach threads in 1 8 {
        foreach layout in numeric mixed fallback {
            foreach algorithm in auto lsd msd timsort sample counting merge ips4o {
                capture noisily _csort_identity_case, layout(`layout') ///
                    algorithm(`algorithm') threads(`threads')
                if _rc {
                    test_fail "identity/inversion: `layout' `algorithm' threads(`threads')" "r(`=_rc')"
                }
                else test_pass "identity/inversion: `layout' `algorithm' threads(`threads')"
            }
        }
    }
    foreach state in empty single ordered inverted marked {
        foreach mode in auto standard stream {
            foreach key in key text {
                foreach api in ado plugin {
                    capture noisily _csort_strl_case, state(`state') mode(`mode') key(`key') api(`api')
                    if _rc test_fail "strL: `state' `mode' `key' `api'" "r(`=_rc')"
                    else test_pass "strL: `state' `mode' `key' `api'"
                }
            }
        }
    }
}
/* csort keeps no copy of the data, so a failed store must put every variable
   back itself, in every mode. The plugin's validation hook fault=<var>:<row>
   fails a store once <row> sorted rows are written: in streaming mode only
   the store of plugin variable <var> (any variable of its group when rows
   are staged), otherwise the one store of every variable. str2045 cannot be
   staged, so it forces the column transport (and the column stream). */
capture program drop _csort_fault_case
program define _csort_fault_case
    syntax, MODE(string) LAYOUT(string) VAR(integer) ROW(string) THReads(integer)
    clear
    quietly set obs 3000
    generate long id = _n
    generate double key = mod(_n * 7919, 3001) + (_n == 17) * .5
    generate str8 label = "r" + string(_n)
    generate double y = sin(_n)
    generate int code = mod(_n, 17)
    if "`layout'" == "column" generate str2045 text = "t" + string(_n)
    else generate str12 text = "t" + string(_n)
    generate float z = _n / 3
    sort id
    local marked : sortedby
    tempfile before
    quietly save `before'
    local options
    if "`mode'" == "standard" local options nostream
    if "`mode'" == "stream" local options stream(2)
    if "`row'" == "last" local row = _N - 1
    unab allvars : *
    local strw
    foreach v of local allvars {
        local t : type `v'
        local w = cond(substr("`t'", 1, 3) == "str", substr("`t'", 4, .), "0")
        local strw = cond("`strw'" == "", "`w'", "`strw',`w'")
    }
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture plugin call ctools_plugin `allvars', ///
        "csort threads(`threads') 2 `options' strw:`strw' fault=`var':`row'"
    local rc = _rc
    assert `rc' == 459
    assert id == _n
    cf _all using `before'
    local after : sortedby
    assert `"`after'"' == `"`marked'"'
    * Without the hook the same call sorts
    plugin call ctools_plugin `allvars', "csort threads(`threads') 2 `options' strw:`strw'"
    assert key[_n - 1] <= key if _n > 1
    assert label == "r" + string(id) & code == mod(id, 17) & z == float(id / 3)
end

quietly {
    foreach mode in auto standard stream {
        foreach layout in staged column {
            foreach var in 1 2 4 7 {
                foreach row in 0 1500 last {
                    foreach threads in 1 4 {
                        capture noisily _csort_fault_case, mode(`mode') layout(`layout') ///
                            var(`var') row(`row') threads(`threads')
                        local label "failed store: `mode' `layout' var `var' row `row' threads(`threads')"
                        if _rc test_fail "`label'" "r(`=_rc')"
                        else test_pass "`label'"
                    }
                }
            }
        }
    }
}

/* The sort marker set on zero observations. Where csort.ado's rule takes
   that route, the plugin holds the sorted observations ("hold"), the ado
   drops them, sorts the empty dataset, grows it back with set obs and the
   plugin writes them ("put"). The result must be what sort, stable gives:
   data in the same order, the same marker, e(sample), labels, formats,
   characteristics, notes and xtset settings; and c(sortrngstate) must be
   left alone, as the final sort of ordered data leaves it. */
capture program drop _csort_marker_data
program define _csort_marker_data
    args n
    clear
    set seed 20261127
    quietly set obs `n'
    generate double x = floor(runiform() * 50) / 7
    quietly replace x = .a in 3
    quietly replace x = .b in 5
    quietly replace x = . in 7
    generate str6 s = substr("abcdefghij", 1 + floor(runiform() * 5), 1 + floor(runiform() * 3))
    quietly replace s = "" in 2
    generate byte b = floor(runiform() * 4)
    generate int i = floor(runiform() * 300) - 150
    generate long id = _n
    generate float f = rnormal()
    generate str12 t = "row" + string(floor(runiform() * 1e6))
    label define _csort_bl 0 "zero" 1 "one" 2 "two", replace
    label values b _csort_bl
    label variable x "the x key"
    format f %9.3f
    char x[note] "key char"
    char _dta[who] "marker test"
    notes x: a variable note
    generate int t2 = mod(_n - 1, 20) + 1
    generate long pan = ceil(_n / 20)
end

capture program drop _csort_marker_arm
program define _csort_marker_arm
    syntax, N(integer) KEYS(string) ARM(string) SAVING(string) [ESAMPLE XTSET]
    * (generated in id order, with no marker)
    _csort_marker_data `n'
    if "`xtset'" != "" quietly xtset pan t2
    if "`esample'" != "" quietly regress f i if b > 0
    set sortseed 7
    local rng0 "`c(sortrngstate)'"
    capture scalar drop _csort_held
    if "`arm'" == "sort" sort `keys', stable
    else csort `keys'
    * (sort, stable on unordered data with ties draws from the sort RNG;
    * csort, by either route, sorts only ordered data and draws nothing)
    if "`arm'" == "csort" assert "`c(sortrngstate)'" == "`rng0'"
    local held 0
    capture local held = scalar(_csort_held)
    local marker : sortedby
    if "`esample'" != "" generate byte __es = e(sample)
    * (xtset with no arguments could sort the data again)
    local panel "`_dta[_TSpanel]' `_dta[_TStvar]'"
    c_local marker "`marker'"
    c_local held "`held'"
    c_local panel "`panel'"
    quietly save `"`saving'"', replace
end

capture program drop _csort_marker_case
program define _csort_marker_case
    syntax, N(integer) KEYS(string) EXPect(integer) [ESAMPLE XTSET]
    tempfile ref got
    _csort_marker_arm, n(`n') keys(`keys') arm(sort) saving(`ref') `esample' `xtset'
    local marker0 "`marker'"
    local panel0 "`panel'"
    _csort_marker_arm, n(`n') keys(`keys') arm(csort) saving(`got') `esample' `xtset'
    * the rule chose (or skipped) the route as expected
    assert `held' == `expect'
    assert "`marker'" == "`marker0'" & "`marker'" == "`keys'"
    assert "`panel'" == "`panel0'"
    use `ref', clear
    cf _all using `got'
    use `got', clear
    assert `"`: variable label x'"' == "the x key"
    assert "`: value label b'" == "_csort_bl"
    assert "`: format f'" == "%9.3f"
    assert `"`x[note]'"' == "key char"
    assert `"`x[note1]'"' == "a variable note"
    assert `"`_dta[who]'"' == "marker test"
end

quietly {
    * string key, two numeric keys, a repeated key, one numeric key from 1
    * million observations: held; one numeric key below 1 million, keys
    * already in order: sort, stable. Each case: keys|N|held|options
    foreach spec in "s x|120000|1|" "t|120000|1|esample xtset" "i x|120000|1|" ///
        "x x b|120000|1|esample" "f|1000000|1|xtset" "f|120000|0|" "id|1000000|0|" {
        tokenize "`spec'", parse("|")
        local keys "`1'"
        local n "`3'"
        local expect "`5'"
        local opts "`7'"
        capture noisily _csort_marker_case, n(`n') keys(`keys') expect(`expect') `opts'
        local label "sort marker on zero observations: `keys' N=`n' `opts'"
        if _rc test_fail "`label'" "r(`=_rc')"
        else test_pass "`label'"
    }
}

/* put: writes only what hold kept, into a dataset of the held size. A store
   that fails writes the observations back in their original order. */
capture program drop _csort_put_case
program define _csort_put_case
    syntax, WHAT(string) THReads(integer)
    _csort_marker_data 150000
    tempfile before
    quietly save `before'
    unab allvars : *
    local strw
    foreach v of local allvars {
        local t : type `v'
        local w = cond(substr("`t'", 1, 3) == "str", substr("`t'", 4, .), "0")
        local strw = cond("`strw'" == "", "`w'", "`strw',`w'")
    }
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    if "`what'" == "nothing held" {
        capture plugin call ctools_plugin `allvars', "csort put"
        assert _rc == 198
        cf _all using `before'
        exit
    }
    * key s (plugin variable 2)
    plugin call ctools_plugin `allvars', "csort threads(`threads') hold 2 strw:`strw'"
    assert scalar(_csort_held) == 1
    cf _all using `before'
    if "`what'" == "freed by another call" {
        plugin call ctools_plugin `allvars', "csort threads(`threads') 5 strw:`strw'"
        capture plugin call ctools_plugin `allvars', "csort put"
        assert _rc == 198
        assert id[_n - 1] <= id if _n > 1
        exit
    }
    local N = _N
    quietly drop in 1/l
    sort s, stable
    if "`what'" == "count changed" quietly set obs `=`N' + 1'
    else quietly set obs `N'
    if "`what'" == "count changed" {
        capture plugin call ctools_plugin `allvars', "csort put"
        assert _rc == 198
        exit
    }
    if "`what'" == "write fails" {
        capture plugin call ctools_plugin `allvars', "csort put fault=1:70000"
        assert _rc == 459
        * the original order, every variable
        assert id == _n
        cf _all using `before'
        exit
    }
    plugin call ctools_plugin `allvars', "csort put"
    local marked : sortedby
    assert "`marked'" == "s"
    assert s[_n - 1] <= s if _n > 1
    sort id
    cf _all using `before'
end

quietly {
    foreach what in "nothing held" "freed by another call" "count changed" "write fails" "writes" {
        foreach threads in 1 4 {
            capture noisily _csort_put_case, what(`what') threads(`threads')
            local label "csort put: `what' threads(`threads')"
            if _rc test_fail "`label'" "r(`=_rc')"
            else test_pass "`label'"
        }
    }
}
print_summary "csort_identity"
global CTOOLS_COMPONENT_COMPLETE "csort_identity"
    global CTOOLS_CASE_COMPLETE "csort_identity"
    exit
}

di as error "Unknown csort case: `__case'"
exit 198
