* cdestring against destring: every option, data types, if and in, edge
* cases, return codes and messages.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"

* _cds_values strW name "v1" "v2" ...: new data holding one string variable
* with one observation per value (clear, set obs, generate, replace ... in #)
capture program drop _cds_values
program define _cds_values
    gettoken type 0 : 0
    gettoken name 0 : 0
    clear
    local n : word count `0'
    quietly set obs `n'
    quietly gen `type' `name' = ""
    forvalues i = 1/`n' {
        quietly replace `name' = `"`: word `i' of `0''"' in `i'
    }
end

* _cds_vs_destring "name" rc "outputs" "sources" [, qualifier(if/in) options]:
* the cdestring call that wrote outputs from sources returned rc. It must have
* succeeded, and each output must have the storage type of destring's output
* (same options, with excluded strings blanked) and its values: in every row, or
* with qualifier(), in the rows it selects and system missing in the others.
capture program drop _cds_vs_destring
program define _cds_vs_destring
    gettoken name 0 : 0
    gettoken rc 0 : 0
    gettoken outs 0 : 0
    gettoken srcs 0 : 0
    syntax [, QUALifier(string asis) *]
    if `rc' {
        test_fail "`name'" "cdestring r(`rc')"
        exit
    }
    tempvar sel
    quietly gen byte `sel' = 1
    if `"`qualifier'"' != "" {
        quietly replace `sel' = 0
        quietly replace `sel' = 1 `qualifier'
    }
    local why ""
    local k = 0
    foreach out of local outs {
        local ++k
        local src : word `k' of `srcs'
        tempvar ref selected
        quietly clonevar `selected' = `src'
        quietly replace `selected' = "" if !`sel'
        capture destring `selected', generate(`ref') `options'
        local native_rc = _rc
        capture confirm numeric variable `ref'
        if `native_rc' | _rc {
            local why "`why' destring of `src' made no numeric result (r(`native_rc'))"
            continue
        }
        drop `selected'
        if "`: type `out''" != "`: type `ref''" {
            local why "`why' `out' is `: type `out'', destring makes `: type `ref''"
        }
        quietly count if `out' != cond(`sel', `ref', .)
        if r(N) local why "`why' `out' differs in `r(N)' rows"
        drop `ref'
    }
    if "`why'" == "" test_pass "`name'"
    else test_fail "`name'" "`why'"
end

* Excluded rows cannot affect percent conversion, eligibility or storage.
foreach excluded in 5% 100000 text {
    _cds_values str12 x "4" "`excluded'"
    capture cdestring x in 1, gen(y) percent
    _cds_vs_destring "excluded `excluded' has no effect" `=_rc' "y" "x", qualifier(in 1) percent
}

* _cds_same_run "name" rc : arguments: destring and cdestring with the same
* arguments on the same input both exit with r(rc) and leave the same data
* (variables, order, storage types, values)
capture program drop _cds_same_run
program define _cds_same_run
    gettoken name 0 : 0
    gettoken want 0 : 0
    gettoken colon 0 : 0
    tempfile input ref
    quietly save `"`input'"'
    capture destring `0'
    local rc_s = _rc
    local meta_s ""
    foreach v of varlist _all {
        local meta_s "`meta_s' `v':`: type `v''"
    }
    quietly save `"`ref'"'
    quietly use `"`input'"', clear
    capture cdestring `0'
    local rc_c = _rc
    local meta_c ""
    foreach v of varlist _all {
        local meta_c "`meta_c' `v':`: type `v''"
    }
    local why ""
    if `rc_s' != `want' local why "destring r(`rc_s'), expected r(`want')"
    else if `rc_c' != `rc_s' local why "cdestring r(`rc_c'), destring r(`rc_s')"
    else if "`meta_c'" != "`meta_s'" local why "variables [`meta_c'] vs destring's [`meta_s']"
    else {
        capture cf _all using `"`ref'"'
        if _rc local why "data differ from destring's"
    }
    quietly use `"`input'"', clear
    if "`why'" == "" test_pass "`name'"
    else test_fail "`name'" "`why'"
end

quietly {

* SECTION 2: Basic functionality

* Test 2.1: Basic conversion creates numeric variable
clear
set obs 10
gen str10 x = string(_n)
cdestring x, generate(x_num)
capture confirm numeric variable x_num
if _rc == 0 test_pass "basic conversion creates numeric variable"
else test_fail "basic conversion" "variable not numeric"

* Test 2.2: Compare with destring - simple integers
clear
set obs 100
gen str10 x = string(_n)
assert_same_destring x, testname("vs destring: simple integers") generate(x)

* Test 2.3: Values correctly converted
clear
set obs 5
gen str10 x = string(_n * 10)
cdestring x, generate(x_num)
local pass = 1
forvalues i = 1/5 {
    local expected = `i' * 10
    local actual = x_num[`i']
    if `expected' != `actual' {
        local pass = 0
    }
}
if `pass' test_pass "values correctly converted"
else test_fail "values converted" "mismatch found"

* Test 2.4: Single observation
clear
set obs 1
gen str10 x = "42"
cdestring x, generate(x_num)
if x_num[1] == 42 test_pass "single observation: value 42"
else test_fail "single observation: value 42" "got `=x_num[1]'"

* Test 2.7: Negative numbers
clear
set obs 10
gen str10 x = string(_n - 5)
cdestring x, generate(x_num)
if x_num[1] == -4 & x_num[5] == 0 & x_num[10] == 5 test_pass "negative numbers"
else test_fail "negative numbers" "wrong values"

* Test 2.8: Compare negative numbers with destring
clear
set obs 50
gen str10 x = string(_n - 25)
assert_same_destring x, testname("vs destring: negative integers") generate(x)

* Test 2.9: Decimals
_cds_values str20 x "1.5" "2.25" "3.125" "0.001" "-99.99"
capture cdestring x, generate(x_num)
_cds_vs_destring "decimal numbers" `=_rc' "x_num" "x"

* Test 2.10: Compare decimals with destring
clear
set obs 100
gen str20 x = string(_n / 7, "%20.10f")
assert_same_destring x, testname("vs destring: decimal numbers") generate(x)

* SECTION 3: Replace option

* Test 3.1: Replace converts in place
clear
set obs 10
gen str10 x = string(_n)
cdestring x, replace
capture confirm numeric variable x
if _rc == 0 test_pass "replace converts in place"
else test_fail "replace option" "variable still string"

* Test 3.2: Replace preserves values
clear
set obs 5
gen str10 x = string(_n * 100)
cdestring x, replace
local pass = (x[1] == 100) & (x[3] == 300) & (x[5] == 500)
if `pass' test_pass "replace preserves values"
else test_fail "replace values" "wrong conversion"

* Test 3.3: Compare replace with destring
clear
set obs 50
gen str10 x = string(_n)
assert_same_destring x, testname("vs destring: replace option") replace

* Test 3.4: Replace with negative numbers
clear
set obs 20
gen str10 x = string(_n - 10)
assert_same_destring x, testname("vs destring: replace negative") replace

* Test 3.5: Replace with decimals
clear
set obs 30
gen str20 x = string(_n / 3, "%10.6f")
assert_same_destring x, testname("vs destring: replace decimals") replace

* Test 3.6: Replace multiple variables
clear
set obs 20
gen str10 a = string(_n)
gen str10 b = string(_n * 2)
gen str10 c = string(_n * 3)
assert_same_destring a b c, testname("vs destring: replace multi") replace

* Test 3.7: Replace with if condition
clear
set obs 50
gen str10 x = string(_n)
gen flag = mod(_n, 2)
clonevar x0 = x
capture cdestring x if flag == 1, replace
* Odd observations (flag==1) are converted; even ones become missing
_cds_vs_destring "replace with if condition" `=_rc' "x" "x0", qualifier(if flag == 1)

* Test 3.8: Replace with in range
clear
set obs 100
gen str10 x = string(_n)
clonevar x0 = x
capture cdestring x in 1/50, replace
* The first 50 are converted, the rest become missing
_cds_vs_destring "replace with in range" `=_rc' "x" "x0", qualifier(in 1/50)

* Test 3.9: Replace float option
clear
set obs 10
gen str20 x = string(_n + 0.5)
cdestring x, replace float
local vtype : type x
if "`vtype'" == "float" test_pass "replace with float option"
else test_fail "replace float" "type is `vtype'"

* Test 3.10: Compare replace float with destring
clear
set obs 50
gen str20 x = string(_n / 2)
assert_same_destring x, testname("vs destring: replace float") replace float

* SECTION 4: Ignore option

* Test 4.1: Ignore single character
clear
set obs 5
gen str20 x = "$" + string(_n * 100)
cdestring x, generate(x_num) ignore("$")
if x_num[1] == 100 & x_num[5] == 500 test_pass "ignore single character ($)"
else test_fail "ignore single" "wrong values"

* Test 4.2: Compare ignore with destring
clear
set obs 50
gen str20 x = "$" + string(_n)
assert_same_destring x, testname("vs destring: ignore $") generate(x) ignore("$")

* Test 4.3: Ignore multiple characters
_cds_values str30 x "$1,000" "$2,500" "$10,000" "$25,000" "$100,000"
cdestring x, generate(x_num) ignore("$,")
* Should strip $ and , to get numeric values
local pass = (x_num[1] == 1000) & (x_num[2] == 2500) & (x_num[3] == 10000)
if `pass' test_pass "ignore multiple characters"
else test_fail "ignore multiple" "wrong values"

* Test 4.4: Ignore comma in numbers
_cds_values str20 x "1,000" "2,500" "10,000" "100,000" "1,234,567"
assert_same_destring x, testname("vs destring: ignore comma") generate(x) ignore(",")

* Test 4.5: Ignore space
_cds_values str20 x "1 000" "2 500" "10 000" "100 000" "1 234 567"
assert_same_destring x, testname("vs destring: ignore space") generate(x) ignore(" ")

* Test 4.6: Ignore letters (force may be needed)
_cds_values str20 x "100kg" "200kg" "300kg" "400kg" "500kg"
assert_same_destring x, testname("vs destring: ignore kg") generate(x) ignore("kg")

* Test 4.7: Ignore percent sign
clear
set obs 5
gen str10 x = string(_n * 10) + "%"
assert_same_destring x, testname("vs destring: ignore %") generate(x) ignore("%")

* Test 4.8: Ignore with replace
clear
set obs 50
gen str20 x = "$" + string(_n * 100)
assert_same_destring x, testname("vs destring: ignore $ replace") replace ignore("$")

* Test 4.9: Ignore parentheses (negative numbers)
_cds_values str20 x "(100)" "(200)" "300" "(400)" "500"
* Note: destring doesn't interpret () as negative, just strips them
assert_same_destring x, testname("vs destring: ignore parens") generate(x) ignore("()")

* Test 4.10: Empty ignore string (no effect)
clear
set obs 20
gen str10 x = string(_n)
assert_same_destring x, testname("vs destring: empty ignore") generate(x) ignore("")

* SECTION 5: Force option

* Test 5.1: Force converts non-numeric to missing
_cds_values str20 x "100" "abc" "300" "def" "500"
cdestring x, generate(x_num) force
local pass = (x_num[1] == 100) & missing(x_num[2]) & (x_num[3] == 300) & missing(x_num[4])
if `pass' test_pass "force converts non-numeric to missing"
else test_fail "force option" "wrong values"

* Test 5.2: Compare force with destring
clear
set obs 50
gen str20 x = cond(mod(_n, 3) == 0, "abc", string(_n))
assert_same_destring x, testname("vs destring: force option") generate(x) force

* Test 5.3: Force with all non-numeric
clear
set obs 10
gen str10 x = char(64 + _n)  // A, B, C, ...
cdestring x, generate(x_num) force
count if missing(x_num)
if r(N) == 10 test_pass "force with all non-numeric"
else test_fail "force all non-numeric" "expected 10 missing"

* Test 5.4: Force with mixed content
clear
set obs 20
gen str20 x = ""
replace x = string(_n) if mod(_n, 2) == 1
replace x = "text" + string(_n) if mod(_n, 2) == 0
assert_same_destring x, testname("vs destring: force mixed") generate(x) force

* Test 5.5: Force with leading/trailing spaces
_cds_values str20 x " 100" "200 " " 300 " "  400  " "500"
assert_same_destring x, testname("vs destring: force spaces") generate(x) force

* Test 5.6: Force with replace
clear
set obs 30
gen str20 x = cond(mod(_n, 4) == 0, "NA", string(_n))
assert_same_destring x, testname("vs destring: force replace") replace force

* Test 5.7: Force with ignore
clear
set obs 20
gen str20 x = "$" + cond(mod(_n, 5) == 0, "NA", string(_n))
assert_same_destring x, testname("vs destring: force + ignore") generate(x) force ignore("$")

* Test 5.8: Force preserves valid numbers
clear
set obs 100
gen str10 x = string(_n)
cdestring x, generate(x_num) force
count if x_num == real(x)
if r(N) == 100 test_pass "force preserves valid numbers"
else test_fail "force valid" "some values changed"

* Test 5.10: Force with special characters
_cds_values str20 x "100" "200!" "300" "@400" "500" "600#" "700" "800*" "900" "1000"
assert_same_destring x, testname("vs destring: force special chars") generate(x) force

* SECTION 6: Percent option

* Test 6.1: Percent strips % and divides by 100
clear
set obs 5
gen str10 x = string(_n * 10) + "%"
capture cdestring x, generate(x_num) percent
_cds_vs_destring "percent option basic" `=_rc' "x_num" "x", percent

* Test 6.2: Compare percent with destring
clear
set obs 50
gen str10 x = string(_n) + "%"
assert_same_destring x, testname("vs destring: percent option") generate(x) percent

* Test 6.3: Percent with decimals
_cds_values str10 x "10.5%" "25.25%" "50.125%" "75.0%" "99.99%"
assert_same_destring x, testname("vs destring: percent decimal") generate(x) percent

* Test 6.4: Percent with replace
clear
set obs 30
gen str10 x = string(_n * 3) + "%"
assert_same_destring x, testname("vs destring: percent replace") replace percent

* Test 6.5: Percent without % sign (no transformation)
clear
set obs 10
gen str10 x = string(_n * 10)
cdestring x, generate(x_num) percent
* Values without % should not be divided by 100
if x_num[1] == 10 & x_num[10] == 100 test_pass "percent without % sign"
else test_fail "percent no %" "values changed unexpectedly"

* Test 6.6: Compare percent without % with destring
clear
set obs 50
gen str10 x = string(_n)
assert_same_destring x, testname("vs destring: percent no %") generate(x) percent

* Test 6.7: Percent with negative values
_cds_values str10 x "-10%" "-25%" "0%" "50%" "-100%"
assert_same_destring x, testname("vs destring: percent negative") generate(x) percent

* Test 6.8: Percent with force
clear
set obs 10
gen str10 x = cond(mod(_n, 3) == 0, "NA%", string(_n * 10) + "%")
assert_same_destring x, testname("vs destring: percent force") generate(x) percent force

* Test 6.9: 100% value
clear
set obs 5
gen str10 x = "100%"
capture cdestring x, generate(x_num) percent
if _rc == 0 & x_num[1] == 1 _cds_vs_destring "100% converts to 1.0" 0 "x_num" "x", percent
else test_fail "100% converts to 1.0" "r(`=_rc'), got `=x_num[1]'"

* Test 6.10: Percent with small values
_cds_values str10 x "0.1%" "0.01%" "0.001%" "1%" "0.5%"
assert_same_destring x, testname("vs destring: percent small") generate(x) percent

* SECTION 7: dpcomma option

* Test 7.1: dpcomma uses comma as decimal point
_cds_values str10 x "1,5" "2,25" "3,125" "10,0" "0,5"
capture cdestring x, generate(x_num) dpcomma
_cds_vs_destring "dpcomma basic" `=_rc' "x_num" "x", dpcomma

* Test 7.2: Compare dpcomma with destring
clear
set obs 50
gen str20 x = subinstr(string(_n / 3, "%10.3f"), ".", ",", 1)
assert_same_destring x, testname("vs destring: dpcomma option") generate(x) dpcomma

* Test 7.3: dpcomma with negative numbers
_cds_values str10 x "-1,5" "-2,25" "0,0" "1,5" "-0,5"
assert_same_destring x, testname("vs destring: dpcomma negative") generate(x) dpcomma

* Test 7.4: dpcomma with replace
clear
set obs 30
gen str20 x = subinstr(string(_n / 7, "%10.4f"), ".", ",", 1)
assert_same_destring x, testname("vs destring: dpcomma replace") replace dpcomma

* Test 7.5: dpcomma with integers (no comma)
clear
set obs 20
gen str10 x = string(_n)
cdestring x, generate(x_num) dpcomma
if x_num[1] == 1 & x_num[20] == 20 test_pass "dpcomma with integers"
else test_fail "dpcomma int" "wrong values"

* Test 7.6: dpcomma with force
clear
set obs 10
gen str20 x = cond(mod(_n, 3) == 0, "abc", subinstr(string(_n / 2, "%10.2f"), ".", ",", 1))
assert_same_destring x, testname("vs destring: dpcomma force") generate(x) dpcomma force

* Test 7.7: dpcomma with ignore (period as thousand separator)
_cds_values str20 x "1.000,50" "2.500,25" "10.000,00" "100.000,99" "1.234.567,89"
assert_same_destring x, testname("vs destring: dpcomma + ignore .") generate(x) dpcomma ignore(".")

* Test 7.8: dpcomma zero
_cds_values str10 x "0,0" "0,00" "0,000"
cdestring x, generate(x_num) dpcomma
if x_num[1] == 0 & x_num[2] == 0 & x_num[3] == 0 test_pass "dpcomma zero values"
else test_fail "dpcomma zero" "not zero"

* Test 7.9: dpcomma with percent
_cds_values str10 x "10,5%" "25,25%" "50,0%" "75,75%" "99,99%"
assert_same_destring x, testname("vs destring: dpcomma percent") generate(x) dpcomma percent

* Test 7.10: Compare standard decimal with dpcomma
clear
set obs 30
* Standard decimal
gen str20 x_dot = string(_n / 7, "%10.4f")
* Comma decimal
gen str20 x_comma = subinstr(x_dot, ".", ",", 1)
destring x_dot, generate(x_dot_num)
cdestring x_comma, generate(x_comma_num) dpcomma
count if x_dot_num != x_comma_num
if r(N) == 0 & "`: type x_dot_num'" == "`: type x_comma_num'" test_pass "dpcomma equals standard decimal"
else test_fail "dpcomma equals standard decimal" "`r(N)' values differ; types `: type x_dot_num' and `: type x_comma_num'"

* SECTION 8: if/in conditions

* Test 8.1: if condition subset
clear
set obs 100
gen str10 x = string(_n)
gen flag = (_n > 50)
capture cdestring x if flag == 1, generate(x_num)
_cds_vs_destring "if condition subset" `=_rc' "x_num" "x", qualifier(if flag == 1)

* Test 8.2: in range
clear
set obs 100
gen str10 x = string(_n)
capture cdestring x in 1/30, generate(x_num)
_cds_vs_destring "in range" `=_rc' "x_num" "x", qualifier(in 1/30)

* Test 8.3: if condition works correctly (destring doesn't support if/in)
clear
set seed 12345
set obs 100
gen str10 x = string(_n)
gen value = runiform()
capture cdestring x if value > 0.5, generate(x_num)
_cds_vs_destring "if condition filters observations" `=_rc' "x_num" "x", qualifier(if value > 0.5)

* Test 8.4: in range works correctly
clear
set obs 100
gen str10 x = string(_n)
capture cdestring x in 20/80, generate(x_num)
_cds_vs_destring "in range works correctly" `=_rc' "x_num" "x", qualifier(in 20/80)

* Test 8.5: Combined if and in
clear
set obs 100
gen str10 x = string(_n)
gen flag = mod(_n, 3) == 0
capture cdestring x if flag == 1 in 1/50, generate(x_num)
* Only obs 3,6,9,...,48 (multiples of 3 up to 50) are converted
_cds_vs_destring "combined if and in" `=_rc' "x_num" "x", qualifier(if flag == 1 in 1/50)

* Test 8.6: Single observation in
clear
set obs 100
gen str10 x = string(_n)
capture cdestring x in 50/50, generate(x_num)
_cds_vs_destring "single observation in" `=_rc' "x_num" "x", qualifier(in 50/50)

* Test 8.7: if that matches no observations
clear
set obs 50
gen str10 x = string(_n)
gen value = _n
capture cdestring x if value > 1000, generate(x_num)
_cds_vs_destring "if matches no observations" `=_rc' "x_num" "x", qualifier(if value > 1000)

* Test 8.8: if with string comparison on another variable
clear
set obs 50
gen str10 x = string(_n)
gen str10 group = cond(mod(_n, 2) == 0, "even", "odd")
capture cdestring x if group == "even", generate(x_num)
_cds_vs_destring "if with string comparison" `=_rc' "x_num" "x", qualifier(if group == "even")

* Test 8.9: in first observations
clear
set obs 100
gen str10 x = string(_n)
capture cdestring x in 1/10, generate(x_num)
_cds_vs_destring "in first 10" `=_rc' "x_num" "x", qualifier(in 1/10)

* Test 8.10: in last observations
clear
set obs 100
gen str10 x = string(_n)
capture cdestring x in 91/100, generate(x_num)
_cds_vs_destring "in last 10" `=_rc' "x_num" "x", qualifier(in 91/100)

* SECTION 9: Multiple variables

* Test 9.1: Two variables with generate
clear
set obs 50
gen str10 a = string(_n)
gen str10 b = string(_n * 2)
cdestring a b, generate(a_num b_num)
local pass = (a_num[1] == 1) & (b_num[1] == 2) & (a_num[50] == 50) & (b_num[50] == 100)
if `pass' test_pass "two variables with generate"
else test_fail "two vars gen" "wrong values"

* Test 9.2: Compare two variables with destring
clear
set obs 50
gen str10 a = string(_n)
gen str10 b = string(_n * 3)
assert_same_destring a b, testname("vs destring: two vars") generate(a b)

* Test 9.3: Three variables
clear
set obs 30
gen str10 x = string(_n)
gen str10 y = string(_n * 2)
gen str10 z = string(_n * 3)
assert_same_destring x y z, testname("vs destring: three vars") generate(x y z)

* Test 9.4: Multiple variables with replace
clear
set obs 40
gen str10 a = string(_n)
gen str10 b = string(_n + 100)
gen str10 c = string(_n + 200)
assert_same_destring a b c, testname("vs destring: multi replace") replace

* Test 9.5: Multiple variables with force
clear
set obs 30
gen str20 a = cond(mod(_n, 3) == 0, "NA", string(_n))
gen str20 b = cond(mod(_n, 4) == 0, "NA", string(_n * 2))
assert_same_destring a b, testname("vs destring: multi force") generate(a b) force

* Test 9.6: Multiple variables with ignore
clear
set obs 30
gen str20 a = "$" + string(_n)
gen str20 b = "$" + string(_n * 2)
assert_same_destring a b, testname("vs destring: multi ignore") generate(a b) ignore("$")

* Test 9.7: Multiple variables with percent
clear
set obs 30
gen str10 a = string(_n) + "%"
gen str10 b = string(_n * 2) + "%"
assert_same_destring a b, testname("vs destring: multi percent") generate(a b) percent

* Test 9.8: Multiple variables with dpcomma
clear
set obs 30
gen str20 a = subinstr(string(_n / 3, "%10.2f"), ".", ",", 1)
gen str20 b = subinstr(string(_n / 7, "%10.2f"), ".", ",", 1)
assert_same_destring a b, testname("vs destring: multi dpcomma") generate(a b) dpcomma

* Test 9.9: Five variables
clear
set obs 20
forvalues i = 1/5 {
    gen str10 v`i' = string(_n * `i')
}
assert_same_destring v1 v2 v3 v4 v5, testname("vs destring: five vars") generate(v1 v2 v3 v4 v5)

* Test 9.10: Multiple variables with if condition (destring doesn't support if/in)
clear
set obs 50
gen str10 a = string(_n)
gen str10 b = string(_n * 2)
gen flag = mod(_n, 2)
capture cdestring a b if flag == 1, generate(a_num b_num)
_cds_vs_destring "multiple vars with if condition" `=_rc' "a_num b_num" "a b", qualifier(if flag == 1)

* SECTION 10: Large datasets

* Test 10.1: 10K observations
clear
set obs 10000
gen str10 x = string(_n)
capture cdestring x, generate(x_num)
if _rc == 0 {
    count if x_num == _n
    if r(N) == 10000 test_pass "10K observations"
    else test_fail "10K obs" "wrong count"
}
else {
    test_fail "10K obs" "rc=`=_rc'"
}

* Test 10.2: 50K observations
clear
set obs 50000
gen str10 x = string(_n)
capture cdestring x, generate(x_num)
if _rc == 0 {
    count if x_num == _n
    if r(N) == 50000 test_pass "50K observations"
    else test_fail "50K obs" "only `r(N)' correct"
}
else {
    test_fail "50K obs" "rc=`=_rc'"
}

* Test 10.3: 100K observations
clear
set obs 100000
gen str10 x = string(_n)
capture cdestring x, generate(x_num)
if _rc == 0 {
    count if x_num == _n
    if r(N) == 100000 test_pass "100K observations"
    else test_fail "100K obs" "only `r(N)' correct"
}
else {
    test_fail "100K obs" "rc=`=_rc'"
}

* Test 10.4: Large with decimals
clear
set obs 50000
gen str20 x = string(_n / 7, "%15.8f")
capture cdestring x, generate(x_num)
_cds_vs_destring "50K with decimals" `=_rc' "x_num" "x"

* Test 10.5: Large with force
clear
set obs 50000
gen str20 x = cond(mod(_n, 100) == 0, "NA", string(_n))
capture cdestring x, generate(x_num) force
_cds_vs_destring "50K with force" `=_rc' "x_num" "x", force

* Test 10.6: Large with ignore
clear
set obs 50000
gen str20 x = "$" + string(_n)
capture cdestring x, generate(x_num) ignore("$")
if _rc == 0 {
    count if x_num == _n
    if r(N) == 50000 test_pass "50K with ignore"
    else test_fail "50K ignore" "only `r(N)' correct"
}
else {
    test_fail "50K ignore" "rc=`=_rc'"
}

* Test 10.7: Large with percent
clear
set obs 50000
gen str15 x = string(_n) + "%"
capture cdestring x, generate(x_num) percent
_cds_vs_destring "50K with percent" `=_rc' "x_num" "x", percent

* Test 10.8: Large with threads
clear
set obs 100000
gen str10 x = string(_n)
capture cdestring x, generate(x_num) threads(4)
_cds_vs_destring "100K with threads(4)" `=_rc' "x_num" "x"

* Test 10.9: Large dataset comparison with destring
clear
set obs 10000
gen str10 x = string(_n)
assert_same_destring x, testname("vs destring: 10K obs") generate(x)

* Test 10.10: Large with multiple variables
clear
set obs 20000
gen str10 a = string(_n)
gen str10 b = string(_n * 2)
gen str10 c = string(_n * 3)
capture cdestring a b c, generate(a_num b_num c_num)
_cds_vs_destring "20K with 3 variables" `=_rc' "a_num b_num c_num" "a b c"

* SECTION 11: Edge cases and special values

* Test 11.1: Scientific notation
_cds_values str20 x "1e5" "1E5" "1.5e3" "2.5E-2" "-1e10"
assert_same_destring x, testname("vs destring: scientific notation") generate(x)

* Test 11.2: Leading zeros
_cds_values str10 x "001" "010" "0123" "00001" "000"
assert_same_destring x, testname("vs destring: leading zeros") generate(x)

* Test 11.3: Trailing zeros after decimal
_cds_values str10 x "1.0" "2.00" "3.000" "4.0000" "0.10"
assert_same_destring x, testname("vs destring: trailing zeros") generate(x)

* Test 11.4: Just decimal point
_cds_values str10 x ".5" ".25" ".125" ".0" "-.5"
assert_same_destring x, testname("vs destring: leading decimal") generate(x)

* Test 11.5: Very large numbers
_cds_values str30 x "999999999999" "1234567890123" "9999999999999999" "-999999999999" "123456789012345678"
assert_same_destring x, testname("vs destring: large numbers") generate(x)

* Test 11.6: Very small decimals
_cds_values str30 x "0.000001" "0.0000001" "0.00000001" "1.23e-10" "-0.000001"
assert_same_destring x, testname("vs destring: small decimals") generate(x)

* Test 11.7: Plus sign prefix
_cds_values str10 x "+1" "+100" "+0.5" "+1e5" "5"
assert_same_destring x, testname("vs destring: plus prefix") generate(x)

* Test 11.8: Zero variations
_cds_values str10 x "0" "00" "0.0" "-0" "+0" "0.00"
cdestring x, generate(x_num)
count if x_num == 0
if r(N) == 6 test_pass "zero variations"
else test_fail "zeros" "not all zero"

* Test 11.10: Whitespace only strings
_cds_values str10 x " " "  " "   " " 1 " "2"
assert_same_destring x, testname("vs destring: whitespace") generate(x) force

* SECTION 12: Error handling

* Test 12.2: Source is numeric (match destring behavior - succeed gracefully)
clear
set obs 10
gen x = _n
* destring says "x already numeric; no generate", exits r(0) and creates nothing
_cds_same_run "numeric source handled (matches destring, no var created)" 0 : x, generate(x_new)

* Test 12.4: Both generate and replace
clear
set obs 10
gen str10 x = string(_n)
_cds_same_run "error: both generate and replace" 198 : x, generate(x_num) replace

* Test 12.5: Generate count mismatch
clear
set obs 10
gen str10 a = string(_n)
gen str10 b = string(_n * 2)
_cds_same_run "error: generate count mismatch" 198 : a b, generate(x_num)

* SECTION 13: Float option

* Test 13.1: Float creates float variable
clear
set obs 10
gen str20 x = string(_n + 0.5)
cdestring x, generate(x_num) float
local vtype : type x_num
if "`vtype'" == "float" test_pass "float creates float variable"
else test_fail "float type" "type is `vtype'"

* Test 13.2: Compare float with destring
clear
set obs 50
gen str20 x = string(_n / 3)
assert_same_destring x, testname("vs destring: float option") generate(x) float

* Test 13.3: Float with replace
clear
set obs 30
gen str20 x = string(_n / 7)
assert_same_destring x, testname("vs destring: float replace") replace float

* Test 13.4: Float with integers (note: compress converts to byte)
clear
set obs 30
gen str10 x = string(_n)
* Both cdestring and destring compress integers to byte even with float option
cdestring x, generate(x_c) float
destring x, generate(x_s) float
local vtype_c : type x_c
local vtype_s : type x_s
* Test passes if cdestring matches destring behavior
if "`vtype_c'" == "`vtype_s'" test_pass "float with integers (matches destring)"
else test_fail "float int" "cdestring type `vtype_c' != destring type `vtype_s'"

* Test 13.5: Float precision
_cds_values str30 x "1.23456789" "9.87654321" "0.123456789" "123.456789" "0.000123456789"
assert_same_destring x, testname("vs destring: float precision") generate(x) float

* SECTION 14: Empty dataset and boundary tests

* Test 14.1: Empty dataset with generate - compare with Stata
clear
set obs 0
gen str10 x = ""
_cds_same_run "empty dataset with generate - matches Stata" 0 : x, generate(x_num)

* Test 14.2: Empty dataset with replace - compare with Stata
clear
set obs 0
gen str10 x = ""
_cds_same_run "empty dataset with replace - matches Stata" 0 : x, replace

* Test 14.3: Single observation
clear
set obs 1
gen str10 x = "42"
assert_same_destring x, testname("single observation") generate(x)

* Test 14.4: Single observation with non-numeric
clear
set obs 1
gen str10 x = "abc"
assert_same_destring x, testname("single non-numeric with force") generate(x) force

* Test 14.5: Two observations
clear
set obs 2
gen str10 x = string(_n)
assert_same_destring x, testname("two observations") generate(x)

* SECTION 15: Comprehensive option combinations

* Test 15.1: ignore + force
clear
set obs 20
gen str20 x = "$" + cond(mod(_n, 4) == 0, "NA", string(_n * 10))
assert_same_destring x, testname("ignore + force") generate(x) ignore("$") force

* Test 15.2: ignore + percent
clear
set obs 20
gen str20 x = "$" + string(_n) + "%"
assert_same_destring x, testname("ignore $ + percent") generate(x) ignore("$") percent

* Test 15.3: dpcomma + force
clear
set obs 20
gen str20 x = cond(mod(_n, 5) == 0, "NA", subinstr(string(_n / 3, "%10.2f"), ".", ",", 1))
assert_same_destring x, testname("dpcomma + force") generate(x) dpcomma force

* Test 15.4: dpcomma + ignore + force
clear
set obs 20
gen str20 x = cond(mod(_n, 5) == 0, "NA", "€" + subinstr(string(_n * 100, "%10.2f"), ".", ",", 1))
assert_same_destring x, testname("dpcomma + ignore + force") generate(x) dpcomma ignore("€") force

* Test 15.5: percent + force
clear
set obs 20
gen str15 x = cond(mod(_n, 4) == 0, "N/A%", string(_n * 5) + "%")
assert_same_destring x, testname("percent + force") generate(x) percent force

* Test 15.6: float + force
clear
set obs 30
gen str20 x = cond(mod(_n, 6) == 0, "missing", string(_n / 7, "%10.4f"))
assert_same_destring x, testname("float + force") generate(x) float force

* Test 15.7: float + ignore
clear
set obs 30
gen str20 x = "$" + string(_n / 3, "%10.3f")
assert_same_destring x, testname("float + ignore") generate(x) float ignore("$")

* Test 15.8: float + percent
clear
set obs 30
gen str15 x = string(_n * 2) + "%"
assert_same_destring x, testname("float + percent") generate(x) float percent

* Test 15.9: Multiple ignore characters + force
clear
set obs 30
gen str30 x = cond(mod(_n, 5) == 0, "N/A", "$" + string(_n * 1000, "%15.0gc"))
assert_same_destring x, testname("ignore $, + force") generate(x) ignore("$,") force

* Test 15.10: All options combined (ignore + force + float)
clear
set obs 30
gen str30 x = cond(mod(_n, 7) == 0, "NA", "£" + string(_n / 5, "%10.2f"))
assert_same_destring x, testname("ignore + force + float") generate(x) ignore("£") force float

* SECTION 16: Missing string patterns

* Test 16.1: All empty strings
clear
set obs 20
gen str10 x = ""
cdestring x, generate(x_num) force
count if missing(x_num)
if r(N) == 20 test_pass "all empty -> all missing"
else test_fail "all empty" "not all missing"

* Test 16.2: Mixed empty and numeric
clear
set obs 20
gen str10 x = cond(mod(_n, 2) == 0, "", string(_n))
assert_same_destring x, testname("mixed empty and numeric") generate(x) force

* Test 16.3: First observation empty
clear
set obs 10
gen str10 x = string(_n)
replace x = "" in 1
assert_same_destring x, testname("first observation empty") generate(x) force

* Test 16.4: Last observation empty
clear
set obs 10
gen str10 x = string(_n)
replace x = "" in 10
assert_same_destring x, testname("last observation empty") generate(x) force

* Test 16.5: Consecutive empties
clear
set obs 20
gen str10 x = string(_n)
replace x = "" in 5/10
assert_same_destring x, testname("consecutive empties") generate(x) force

* Test 16.6: Only first non-empty
clear
set obs 20
gen str10 x = ""
replace x = "42" in 1
capture cdestring x, generate(x_num) force
_cds_vs_destring "only first non-empty" `=_rc' "x_num" "x", force

* Test 16.7: Only last non-empty
clear
set obs 20
gen str10 x = ""
replace x = "99" in 20
capture cdestring x, generate(x_num) force
_cds_vs_destring "only last non-empty" `=_rc' "x_num" "x", force

* SECTION 17: Special number formats

* Test 17.1: Hexadecimal-looking strings (treated as non-numeric)
_cds_values str10 x "0x10" "0xFF" "1A2B" "CAFE" "100"
assert_same_destring x, testname("hex-looking strings") generate(x) force

* Test 17.2: Infinity-looking strings
_cds_values str10 x "Inf" "-Inf" "inf" "+Inf" "100"
assert_same_destring x, testname("infinity-looking") generate(x) force

* Test 17.3: NaN-looking strings
_cds_values str10 x "NaN" "nan" "NA" "N/A" "100"
assert_same_destring x, testname("NaN-looking") generate(x) force

* Test 17.4: Currency formats
_cds_values str20 x "$100" "£200" "€300" "¥400" "500 USD" "600" "-$100" "$-100" "($100)" "100$"
assert_same_destring x, testname("currency formats") generate(x) force

* Test 17.5: Accounting format (parentheses for negative)
_cds_values str20 x "(100)" "(200.50)" "300" "(0)" "()"
assert_same_destring x, testname("accounting format") generate(x) ignore("()") force

* Test 17.6: Number with units
_cds_values str20 x "100kg" "200lb" "300m" "400km" "500ml" "600" "1.5kg" "-2.5lb" "0.001m" "1e3km"
assert_same_destring x, testname("numbers with units") generate(x) ignore("kglbmm") force

* SECTION 18: Verbose and threads options

* Test 18.1: verbose verifies correctness
clear
set obs 100
gen str10 x = string(_n)
capture cdestring x, generate(x_c) verbose
_cds_vs_destring "[syntax] verbose option verifies correctness" `=_rc' "x_c" "x"

* Test 18.2: threads(1) matches destring
clear
set obs 1000
gen str10 x = string(_n)
capture cdestring x, generate(x_c) threads(1)
_cds_vs_destring "threads(1) matches destring" `=_rc' "x_c" "x"

* Test 18.3: threads(2) matches destring
clear
set obs 1000
gen str10 x = string(_n)
capture cdestring x, generate(x_c) threads(2)
_cds_vs_destring "threads(2) matches destring" `=_rc' "x_c" "x"

* Test 18.4: threads(4) matches destring
clear
set obs 5000
gen str15 x = string(_n / 3, "%10.5f")
capture cdestring x, generate(x_c) threads(4)
_cds_vs_destring "threads(4) matches destring" `=_rc' "x_c" "x"

* Test 18.5: verbose + threads
clear
set obs 500
gen str10 x = string(_n)
capture cdestring x, generate(x_num) verbose threads(2)
_cds_vs_destring "[syntax] verbose + threads" `=_rc' "x_num" "x"

* SECTION 19: if/in with various options

* Test 19.1: if with force (destring doesn't support if/in, just verify cdestring works)
clear
set obs 50
gen str20 x = cond(mod(_n, 3) == 0, "NA", string(_n))
gen flag = mod(_n, 2)
capture cdestring x if flag == 1, generate(x_num) force
_cds_vs_destring "if with force" `=_rc' "x_num" "x", qualifier(if flag == 1) force

* Test 19.2: if with ignore
clear
set obs 50
gen str20 x = "$" + string(_n)
gen flag = mod(_n, 2)
capture cdestring x if flag == 1, generate(x_num) ignore("$")
_cds_vs_destring "if with ignore" `=_rc' "x_num" "x", qualifier(if flag == 1) ignore("$")

* Test 19.3: if with percent
clear
set obs 50
gen str15 x = string(_n * 2) + "%"
gen flag = mod(_n, 2)
capture cdestring x if flag == 1, generate(x_num) percent
_cds_vs_destring "if with percent" `=_rc' "x_num" "x", qualifier(if flag == 1) percent

* Test 19.4: in with force
clear
set obs 100
gen str20 x = cond(mod(_n, 5) == 0, "NA", string(_n))
capture cdestring x in 1/50, generate(x_num) force
_cds_vs_destring "in with force" `=_rc' "x_num" "x", qualifier(in 1/50) force

* Test 19.5: in with dpcomma
clear
set obs 100
gen str20 x = subinstr(string(_n / 3, "%10.2f"), ".", ",", 1)
capture cdestring x in 20/70, generate(x_num) dpcomma
_cds_vs_destring "in with dpcomma" `=_rc' "x_num" "x", qualifier(in 20/70) dpcomma

* Test 19.6: Combined if and in with options
clear
set obs 100
gen str20 x = "$" + string(_n)
gen flag = mod(_n, 3) == 0
capture cdestring x if flag == 1 in 1/60, generate(x_num) ignore("$")
* Only multiples of 3 up to 60 are converted
_cds_vs_destring "if + in + ignore" `=_rc' "x_num" "x", qualifier(if flag == 1 in 1/60) ignore("$")

* SECTION 20: String variable types

* Test 20.1: str1 variable
clear
set obs 10
gen str1 x = string(mod(_n - 1, 10))
assert_same_destring x, testname("str1 variable") generate(x)

* Test 20.3: str50 variable
clear
set obs 50
gen str50 x = string(_n, "%50.10f")
assert_same_destring x, testname("str50 variable") generate(x)

* Test 20.4: str100 variable
clear
set obs 30
gen str100 x = string(_n / 7, "%100.20f")
assert_same_destring x, testname("str100 variable") generate(x)

* Test 20.5: str244 variable (max fixed string)
clear
set obs 20
gen str244 x = string(_n / 3, "%20.10f")
assert_same_destring x, testname("str244 variable") generate(x)

* Test 20.6: strL variable
clear
set obs 20
gen strL x = string(_n * 100)
assert_same_destring x, testname("strL variable") generate(x)

* SECTION 21: Replace option comprehensive

* Test 21.2: Replace with ignore + force
clear
set obs 30
gen str20 x = "$" + cond(mod(_n, 5) == 0, "NA", string(_n))
assert_same_destring x, testname("replace ignore + force") replace ignore("$") force

* Test 21.3: Replace with percent
clear
set obs 30
gen str15 x = string(_n * 3) + "%"
assert_same_destring x, testname("replace with percent") replace percent

* Test 21.4: Replace with dpcomma
clear
set obs 30
gen str20 x = subinstr(string(_n / 5, "%10.3f"), ".", ",", 1)
assert_same_destring x, testname("replace with dpcomma") replace dpcomma

* Test 21.5: Replace with float
clear
set obs 30
gen str20 x = string(_n / 7, "%10.5f")
assert_same_destring x, testname("replace with float") replace float

* Test 21.6: Replace multiple variables with force
clear
set obs 30
gen str20 a = cond(mod(_n, 3) == 0, "NA", string(_n))
gen str20 b = cond(mod(_n, 4) == 0, "NA", string(_n * 2))
gen str20 c = cond(mod(_n, 5) == 0, "NA", string(_n * 3))
assert_same_destring a b c, testname("replace multi with force") replace force

* SECTION: Intentional Error Tests
* These tests verify that cdestring returns the same error codes as Stata's destring
* when given invalid inputs or error conditions.

* Variable doesn't exist
sysuse auto, clear
test_error_match, stata_cmd(destring nonexistent_var, generate(test)) ctools_cmd(cdestring nonexistent_var, generate(test)) testname("nonexistent variable")

* Already numeric variable
sysuse auto, clear
* destring accepts it: "price already numeric; no generate", r(0)
_cds_same_run "[error] numeric variable input (rc=0)" 0 : price, generate(test)

* Missing generate or replace option
clear
set obs 10
gen str10 x = string(_n)
test_error_match, stata_cmd(destring x) ctools_cmd(cdestring x) testname("missing generate/replace option")

* Generate variable already exists
clear
set obs 10
gen str10 x = string(_n)
gen y = _n
test_error_match, stata_cmd(destring x, generate(y)) ctools_cmd(cdestring x, generate(y)) testname("generate var already exists")

* Non-numeric string without force
clear
set obs 5
gen str10 x = "abc"
* destring accepts it: "x: contains nonnumeric characters; no generate", r(0)
_cds_same_run "[error] non-numeric string without force (rc=0)" 0 : x, generate(test)

* Output staging: name/option/plugin failures must not publish destinations.
clear
set obs 3
gen str2 s = "12"
gen str2 t = "no"
label variable s "source label"
char s[note1] "source note"
capture cdestring s t, generate(x x)
local rc = _rc
assert `rc' == 110
assert c(k) == 2
assert s == "12" & t == "no"
test_pass "duplicate generate names leave no output"
foreach mode in "generate(x)" "replace" {
    capture cdestring s, `mode' threads(257)
    local rc = _rc
    assert `rc' == 198
    assert c(k) == 2
    assert s == "12" & t == "no"
    test_pass "invalid threads preserve data: `mode'"
}
cdestring s t, generate(x y)
assert x == 12
capture confirm variable y
assert _rc == 111
local label : variable label x
local note : char x[note1]
assert "`label'" == "source label" & "`note'" == "source note"
test_pass "staging preserves metadata and skips only nonnumeric columns"
drop x
cdestring s t, replace
assert s == 12 & t == "no"
unab names : _all
assert "`names'" == "s t"
test_pass "replace staging preserves untouched columns and variable order"
clear
set obs 3
generate str3 a = string(_n)
generate str3 b = string(_n + 10)
generate str3 native_a = a
generate str3 native_b = b
destring native_a native_a native_b, replace
cdestring a a b, replace
assert a == native_a & b == native_b
assert "`: type a'" == "`: type native_a'" & "`: type b'" == "`: type native_b'"
test_pass "replace converts a repeated variable once, as destring does"

* strL text the plugin cannot read (over 2,045 bytes) is converted as
* destring converts it, beside a variable the plugin converts; only the
* published outputs remain (a 3,000-digit number is nonnumeric).
clear
set obs 1
gen str2 s = "12"
gen strL t = "1" * 3000
tempfile long_strl
save `long_strl'
foreach mode in "generate(x y)" "replace" {
    use `long_strl', clear
    destring s t, `mode'
    tempfile expected
    save `expected'
    use `long_strl', clear
    cdestring s t, `mode'
    cf _all using `expected'
    assert c(k) == cond("`mode'" == "replace", 2, 3)
    confirm string variable t
    assert t == "1" * 3000
    capture confirm variable y
    assert _rc
}
test_pass "long strL beside a plugin variable: only published outputs remain"

* Control characters in ignore() must survive the ado/plugin wire format.
foreach code in 9 10 13 {
    clear
    set obs 3
    gen str8 s = "1x2y"
    local separator = char(`code')
    destring s, gen(expected) ignore("x`separator'y")
    cdestring s, gen(actual) ignore("x`separator'y")
    assert actual == expected & actual == 12
    drop expected actual
    replace s = "1x2y%"
    destring s, gen(expected) ignore("x`separator'y") percent force
    cdestring s, gen(actual) ignore("x`separator'y") percent force
    assert actual == expected
    drop expected actual
    cdestring s if _n==2 in 1/2, gen(actual) ignore("x`separator'y") percent
    assert actual == .12 if _n==2
    assert missing(actual) if _n!=2
    test_pass "ignore control character `code' with options and selection"
}
clear
set obs 2
local slash = char(92)
local tab = char(9)
gen str20 s = "1`slash't2€y"
destring s, gen(expected) ignore("`slash't€`tab'y")
cdestring s, gen(actual) ignore("`slash't€`tab'y")
assert actual == expected & actual == 12
test_pass "ignore distinguishes literal backslashes, tabs, and Unicode"

* RELEASE-05 / DAT-04: 1,200 string variables in one call
capture noisily {
    clear
    set obs 20
    forvalues j = 1/1200 {
        gen str5 s`j' = string(_n * `j')
    }
    tempfile g3_ref
    preserve
    destring s*, replace
    save `g3_ref'
    restore
    cdestring s*, replace
    cf _all using `g3_ref'
}
if _rc test_fail "RELEASE-05 cdestring on 1,200 string variables" "r(`=_rc')"
else test_pass "RELEASE-05 cdestring on 1,200 string variables"
* DAT-02: positions as destring leaves them; DAT-03/DAT-08: characteristics
clear
input str5 id str5 a str5 b str5 c
"1" "$1" "2" "x"
"2" "$3" "4" "y"
end
mata: st_global("a[note1]", "from " + char(36) + "BLS table 3"); st_global("a[note0]", "1")
char a[keep] one
tempfile g3_src
save `g3_src'
foreach mode in "replace" "generate(an bn cn)" {
    use `g3_src', clear
    destring a b c, `mode' ignore("$")
    quietly ds
    local native_order `r(varlist)'
    local a_out = cond("`mode'" == "replace", "a", "an")
    local n_keep_src : char a[keep]
    local n_keep_out : char `a_out'[keep]
    foreach v in a b {
        local out = cond("`mode'" == "replace", "`v'", "`v'n")
        mata: st_local("n_note", st_global("`out'[note1]")); st_local("n_rem", st_global("`out'[destring]"))
        mata: st_local("n_src", st_global("`v'[destring]"))
        local n_note_`v' `"`macval(n_note)'"'
        local n_rem_`v' `"`n_rem'"'
        local n_src_`v' `"`n_src'"'
    }
    use `g3_src', clear
    cdestring a b c, `mode' ignore("$")
    quietly ds
    if "`r(varlist)'" == "`native_order'" test_pass "DAT-02 variable order: `mode'"
    else test_fail "DAT-02 variable order: `mode'" "cdestring `r(varlist)' vs destring `native_order'"
    foreach v in a b {
        local out = cond("`mode'" == "replace", "`v'", "`v'n")
        mata: st_local("c_note", st_global("`out'[note1]")); st_local("c_rem", st_global("`out'[destring]"))
        mata: st_local("c_cmd", st_global("`out'[destring_cmd]")); st_local("c_src", st_global("`v'[destring]"))
        if `"`macval(c_note)'"' == `"`macval(n_note_`v')'"' test_pass "DAT-03 note text `v': `mode'"
        else test_fail "DAT-03 note text `v': `mode'" "differs from destring"
        if `"`c_rem'"' == `"`n_rem_`v''"' & `"`c_cmd'"' != "" & `"`c_src'"' == `"`n_src_`v''"' ///
            test_pass "DAT-08 destring characteristics `v': `mode'"
        else test_fail "DAT-08 destring characteristics `v': `mode'" `"[`c_rem'] vs [`n_rem_`v''], cmd [`c_cmd']"'
    }
    * The source keeps its characteristic, and the output carries what
    * destring's output carries
    local c_keep_src : char a[keep]
    local c_keep_out : char `a_out'[keep]
    if "`c_keep_src'" == "`n_keep_src'" & "`c_keep_out'" == "`n_keep_out'" & "`n_keep_src'" == "one" ///
        test_pass "DAT-03 characteristic kept: `mode'"
    else test_fail "DAT-03 characteristic kept: `mode'" "a[keep] [`c_keep_src'] `a_out'[keep] [`c_keep_out'], destring [`n_keep_src'] [`n_keep_out']"
}

* S3/S4 (DESTR-02 to DESTR-05, DESTR-07): destring's messages, return codes,
* generate() ranges, no-varlist form and hexadecimal numbers
clear
input str6 p str4 u str4 w str4 v byte num str4 z
"10%" "1" "a" "1$" 5 "1"
"20%" "2" "2" "2" 6 "2"
"x" "." "3" "3" 7 ""
end
local i = 0
foreach pair in ///
    `"p u w v, replace force"' `"p u w v, replace"' `"p u w v, gen(g1-g4)"' ///
    `"p u w v, gen(g1 g2 g3 g4) force"' `"p, replace percent force"' ///
    `"p, replace percent"' `"w v, replace ignore("$") force"' `"w v, replace ignore("$")"' ///
    `"v, replace ignore("$", asbytes)"' `"v, gen(vv) i("$")"' `"num, replace"' ///
    `"num u, gen(n1 n2)"' `"u u, replace"' `"w w, replace"' `"u u, gen(a1 a2)"' ///
    `"w w, replace force"' `"z, replace"' `"z, gen(zz)"' `", gen(h1-h6) force"' ///
    `", replace force"' `", replace"' `", gen(h1-h5)"' `", gen(h1-h7)"' `"u, gen(num)"' ///
    `"u, gen(1bad)"' `"u w, gen(k1 k1)"' `"u"' `"u, gen(k1) replace"' `"u, gen(k1 k2)"' ///
    `"u, replace ignore("a,b")"' `"u, replace ignore("a", asbytes illegal)"' {
    local ++i
    noisily _ct_same_output "DESTR-04 messages `i'" `"destring `pair'"' `"cdestring `pair'"'
}
* Hexadecimal (%21x) numbers: real() reads them and so does destring
clear
input str24 h
"1.8X+004"
"-1.0X-001"
"+1.0000000000000X+000"
"1.abcX+0"
"1.ABCX-3fe"
"1.8x+4"
"1.0X+03"
"1.0X-000"
"1.8X-3ff"
"1.fffffffffffffX-3ff"
"1.0X-3ff"
"0.0X-3ff"
"-0.0000000000000X-3ff"
"00.0X-3ff"
"1.fffffffffffffX+3fe"
"1.0X+3ff"
"1.fffffffffffffX+3ff"
"1.0X+400"
"1.0X-400"
"0.0X+0"
"0.8X-3ff"
"0.0X-3fe"
"2.0X+0"
"1.X+1"
"1X+1"
"1.8X4"
"1.8X+0004"
"1.00000000000000X+0"
"01.8X+004"
"1.8 X+004"
"1.gX+1"
"0x1A"
" 1.8X+004 "
end
gen hn = h
destring h, gen(ref) force
cdestring h, gen(got) force
count if ref != got
if r(N) == 0 test_pass "DESTR-07 hexadecimal values match destring"
else {
    noisily list h ref got if ref != got
    test_fail "DESTR-07 hexadecimal values" "`r(N)' values differ from destring"
}
count if !missing(got)
if r(N) == 16 test_pass "DESTR-07 hexadecimal values read"
else test_fail "DESTR-07 hexadecimal values read" "`r(N)' nonmissing, expected 16"
keep in 1/15
noisily _ct_same_output "DESTR-07 hexadecimal without force" "destring hn, replace" "cdestring hn, replace"
noisily _ct_same_output "DESTR-07 hexadecimal float" "destring hn, replace float force" "cdestring hn, replace float force"
replace hn = subinstr(hn, ".", ",", 1)
noisily _ct_same_output "DESTR-07 hexadecimal dpcomma" "destring hn, replace dpcomma force" "cdestring hn, replace dpcomma force"
* Removing illegal bytes must preserve complete valid UTF-8 whitespace.
clear
set obs 4
gen str40 unicode = uchar(12288) + "12" + uchar(160)
replace unicode = uchar(160) + "1.25" + uchar(8195) in 2
replace unicode = uchar(233) + "12" in 3
replace unicode = uchar(12288) + "12$" + uchar(160) in 4
destring unicode, generate(ref) ignore("$", illegal) force
cdestring unicode, generate(got) ignore("$", illegal) force
assert ref == got
assert got == 12 in 1
assert got == 1.25 in 2
assert missing(got) in 3
assert got == 12 in 4
test_pass "DESTR-08 illegal preserves valid Unicode whitespace"
* The plugin chooses each new variable's storage type and counts its missing
* values and ignore() characters; destring's compress, count and strpos
* passes are the reference. The values sit on every type boundary. (noisily:
* _ct_output captures no text while output is quiet, and here the messages,
* which name the type, the count and the characters, are what is compared.)
clear
set obs 12
gen str20 b_hi = cond(_n == 1, "100", "-127")
gen str20 i_lo = cond(_n == 1, "101", "5")
gen str20 i_neg = cond(_n == 1, "-128", "5")
gen str20 i_hi = cond(_n == 1, "32740", "-32767")
gen str20 l_lo = cond(_n == 1, "32741", "5")
gen str20 l_neg = cond(_n == 1, "-32768", "5")
gen str20 l_hi = cond(_n == 1, "2147483620", "-2147483647")
gen str20 d_hi = cond(_n == 1, "2147483621", "5")
gen str20 d_neg = cond(_n == 1, "-2147483648", "5")
gen str20 frac = cond(_n == 1, "1.5", "5")
gen str20 allmiss = cond(_n == 1, ".", cond(_n == 2, ".a", ""))
gen str20 extmiss = cond(_n == 1, ".z", cond(_n == 2, ".a", string(_n)))
gen str20 negzero = "-0"
gen str20 big = cond(_n == 1, "1e15", "5")
gen str20 f_round = cond(_n == 1, "16777217", cond(_n == 2, "100.0000001", "0.1"))
gen str20 f_int = cond(_n == 1, "100.0000001", "5")
gen str20 money = cond(mod(_n, 3) == 0, "$1,234", cond(mod(_n, 3) == 1, "12", "7%"))
gen str20 tail = string(_n * 1000)
local all b_hi i_lo i_neg i_hi l_lo l_neg l_hi d_hi d_neg frac allmiss extmiss negzero big f_round f_int
noisily _ct_same_output "DESTR-09 storage types: replace" "destring `all', replace" "cdestring `all', replace"
noisily _ct_same_output "DESTR-09 storage types: float" "destring `all', replace float" "cdestring `all', replace float"
noisily _ct_same_output "DESTR-09 storage types: generate" ///
    "destring b_hi l_lo frac allmiss tail, generate(g1 g2 g3 g4 g5)" ///
    "cdestring b_hi l_lo frac allmiss tail, generate(g1 g2 g3 g4 g5)"
noisily _ct_same_output "DESTR-09 last variable: replace" "destring tail, replace" "cdestring tail, replace"
noisily _ct_same_output "DESTR-09 last variable: generate" "destring tail, generate(tail_n)" "cdestring tail, generate(tail_n)"
noisily _ct_same_output "DESTR-09 ignore characters" ///
    `"destring money tail, generate(m t) ignore("%$,x")"' `"cdestring money tail, generate(m t) ignore("%$,x")"'
noisily _ct_same_output "DESTR-09 ignore bytes" ///
    `"destring money, replace ignore("$,%", asbytes)"' `"cdestring money, replace ignore("$,%", asbytes)"'
noisily _ct_same_output "DESTR-09 percent" ///
    `"destring money, generate(m) ignore("$,") percent"' `"cdestring money, generate(m) ignore("$,") percent"'
noisily _ct_same_output "DESTR-09 nonnumeric: no force" "destring money tail, replace" "cdestring money tail, replace"
noisily _ct_same_output "DESTR-09 nonnumeric: force" "destring money tail, replace force" "cdestring money tail, replace force"
* if and in (cdestring only): the observations left out are missing and do
* not affect the type
cdestring i_lo l_lo if _n > 1 in 1/6, generate(p1 p2)
capture noisily {
    assert "`: type p1'" == "byte" & "`: type p2'" == "byte"
    assert p1 == 5 & p2 == 5 if inrange(_n, 2, 6)
    assert missing(p1) & missing(p2) if !inrange(_n, 2, 6)
}
if !_rc test_pass "DESTR-09 if and in: type and values"
else test_fail "DESTR-09 if and in" "wrong type or values"
drop p1 p2
noisily _ct_output cdestring i_lo if _n > 1 in 1/6, generate(p1)
if strpos(`"`r(text)'"', "(7 missing values generated)") test_pass "DESTR-09 if and in: missing values counted"
else test_fail "DESTR-09 if and in: missing values counted" `"`r(text)'"'
* Many observations: the type, counts and characters come from every thread
clear
set obs 200000
gen str12 whole = string(mod(_n * 7919, 60000) - 20000)
gen str12 small = string(mod(_n, 200) - 99)
gen str14 cash = "$" + string(mod(_n * 31, 5000)) + cond(mod(_n, 50000) == 0, ",5", "")
replace small = ".b" in 150000
noisily _ct_same_output "DESTR-09 parallel types and counts" ///
    `"destring whole small cash, replace ignore("$,#")"' `"cdestring whole small cash, replace ignore("$,#") threads(8)"'
* No variables at all: varlist required
clear
noisily _ct_same_output "DESTR-03 empty dataset" "destring, replace" "cdestring, replace"
* ignore() of a literal double quote; variables named like the verbose
* scalars do not shadow them
foreach mode in generate replace force {
    clear
    set obs 3
    gen str20 text = char(34) + "12" + char(34)
    replace text = char(34) + "-2.5" + char(34) in 2
    replace text = char(34) + ".a" + char(34) in 3
    local quote = char(34)
    if "`mode'" == "generate" {
        cdestring text, generate(value) ignore(`"`quote'"')
    }
    else {
        local force = cond("`mode'" == "force", "force", "")
        cdestring text, replace `force' ignore(`"`quote'"')
        rename text value
    }
    assert value == 12 in 1
    assert value == -2.5 in 2
    assert value == .a in 3
    test_pass "AUDIT-01 literal quote ignore: `mode'"
}
clear
set obs 2
gen str20 text = "12"
foreach suffix in n_converted n_failed time_parse time_load time_convert time_store time_total threads_max openmp_enabled {
    gen str1 _cdestring_`suffix' = "x"
}
cdestring text, replace verbose
assert text == 12
assert scalar(_cdestring_n_converted) == 2 & scalar(_cdestring_n_failed) == 0
test_pass "AUDIT-05 destring scalar names cannot be shadowed"
* converted variables keep destring's display format
capture noisily {
    clear
    set obs 3
    generate str3 s1 = string(_n)
    generate str3 s2 = string(_n)
    generate str8 s3 = string(_n * 100000)
    generate str8 s4 = string(_n * 100000)
    quietly destring s1 s3, replace
    quietly cdestring s2 s4, replace
    assert "`: type s1'" == "`: type s2'" & "`: format s1'" == "`: format s2'"
    assert "`: type s3'" == "`: type s4'" & "`: format s3'" == "`: format s4'"
}
if _rc test_fail "converted variables keep destring's display format" "r(`=_rc')"
else test_pass "converted variables keep destring's display format"

* float: Stata stores float subnormals as 0, so they do not make the variable float
_cds_values str8 s "1" "2" "1e-40"
capture cdestring s, generate(n) float
_cds_vs_destring "float subnormal stored as 0 keeps destring's type" `=_rc' "n" "s", float
_cds_values str24 s "1" "2" "9e-39"
capture cdestring s, generate(n) float
_cds_vs_destring "float value between 2^-127 and 2^-126 is kept" `=_rc' "n" "s", float
_cds_values str24 s "1" "2" "5.877471754111438e-39"
capture cdestring s, generate(n) float
_cds_vs_destring "float value 2^-127 is kept" `=_rc' "n" "s", float
_cds_values str24 s "1" "2" "5.87747e-39"
capture cdestring s, generate(n) float
_cds_vs_destring "float value just below 2^-127 is 0" `=_rc' "n" "s", float
_cds_values str8 s "100%" "200%" "1e-37%"
capture cdestring s, generate(n) float percent
_cds_vs_destring "float percent result below FLT_MIN keeps destring's type" `=_rc' "n" "s", float percent

* percent with ignore(, illegal): "%" is listed before illegal Unicode, as destring lists it
clear
set obs 2
gen str8 s = "5%"
replace s = "6" + char(255) in 2
gen str8 s2 = s
capture noisily {
    cdestring s, replace percent ignore("$", illegal)
    destring s2, replace percent ignore("$", illegal)
    assert `"`: char s[destring]'"' == `"`: char s2[destring]'"'
    assert s == s2
}
if _rc test_fail "percent and illegal removed-character order matches destring" "r(`=_rc')"
else test_pass "percent and illegal removed-character order matches destring"

noi print_summary "cdestring"
}

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
