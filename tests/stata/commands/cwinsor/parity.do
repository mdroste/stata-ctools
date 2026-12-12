* cwinsor against winsor2 (documented replacement)
* Tests all options: cuts, p/q, trim, by, suffix/prefix, replace
* VERIFICATION: All tests compare winsorized/trimmed values between
* winsor2 and cwinsor using significant figures comparison. Direct gstats
* checks below are supplementary checks on fixtures where the references agree.

do "tests/stata/lib/validate_setup.do"

quietly {

noi di as text "Running validation tests for cwinsor..."

* SECTION 1: Plugin functionality check

* (assert_same_winsor, below, compares with winsor2)

* _cw_auto varlist, assert_same_winsor options: assert_same_winsor on a
* fresh copy of the auto data
capture program drop _cw_auto
program define _cw_auto
    syntax anything, *
    sysuse auto, clear
    assert_same_winsor `anything', `options'
end
* _cw_data, obs() gen() name() [then() opts()]: assert_same_winsor of x on
* new data: obs observations, gen x, then one more command
capture program drop _cw_data
program define _cw_data
    syntax, obs(integer) gen(string) name(string) [then(string) opts(string)]
    clear
    set obs `obs'
    gen `gen'
    `then'
    assert_same_winsor x, testname(`"`name'"') `opts'
end

* SECTION 2: Basic functionality

_cw_auto price, testname("cwinsor plugin loads and runs") suffix(_w)
_cw_auto price, testname("basic winsorization creates variable") suffix(_w) cuts(5 95)
_cw_auto price, testname("vs winsor2: price default cuts")
_cw_auto price mpg weight, testname("vs winsor2: multiple variables")
set seed 560219
_cw_data, obs(100) gen(x = rnormal()) then(replace x = . in 1/10) name(vs winsor2: variable with missings)

* All missing values
clear
set obs 50
gen x = .
capture cwinsor x, suffix(_w)
local ctools_rc = _rc
capture gstats winsor x, suffix(_g) cuts(1 99)
local gstats_rc = _rc
* both succeed: the new variables exist and are all missing
local ok = `ctools_rc' == `gstats_rc'
if `ok' & !`ctools_rc' {
    capture assert missing(x_w) & missing(x_g)
    if _rc local ok 0
}
if `ok' test_pass "all missing values handled"
else test_fail "all missing values handled" "gstats r(`gstats_rc'), cwinsor r(`ctools_rc'), or values not all missing"
capture drop x_w x_g

* SECTION 3: Percentile options

foreach cuts in "5 95" "10 90" "0.5 99.5" "2 98" "25 75" "0.1 99.9" {
    _cw_auto price, testname("cuts(`cuts')") cuts(`cuts')
}
* p() q() syntax
sysuse auto, clear
cwinsor price, p(5) q(95) suffix(_c)
gstats winsor price, cuts(5 95) suffix(_g)
assert_var_equal price_c price_g $DEFAULT_SIGFIGS "p(5) q(95) syntax"

* SECTION 4: Trim mode

_cw_auto price, testname("trim mode basic") trim
_cw_auto price, testname("trim cuts(5 95)") trim cuts(5 95)
_cw_auto price mpg, testname("trim multiple vars") trim
_cw_data, obs(100) gen(x = rnormal()) then(replace x = . in 1/10) name(trim with missings) opts(trim)

* Verify trim actually replaces with missing
sysuse auto, clear
cwinsor price, suffix(_w) trim cuts(5 95)
gstats winsor price, suffix(_g) trim cuts(5 95)
quietly count if missing(price_w) != missing(price_g)
if r(N) == 0 test_pass "trim missing pattern matches gstats"
else test_fail "trim missing pattern" "`=r(N)' obs differ in missing status"
drop price_w price_g

* SECTION 5: By-group processing

_cw_auto price, testname("by(foreign)") by(foreign)
_cw_auto price, testname("by(foreign rep78)") by(foreign rep78)
_cw_auto price mpg, testname("by(foreign) multiple vars") by(foreign)
_cw_auto price, testname("by(foreign) trim") by(foreign) trim
_cw_auto price, testname("by(foreign) cuts(10 90)") by(foreign) cuts(10 90)

* By-variable with missing values
sysuse auto, clear
replace rep78 = . if _n <= 5
assert_same_winsor price, testname("by(rep78) with missing by-var") by(rep78)

* Many groups; a single observation per group
_cw_data, obs(10000) gen(x = rnormal()) then(gen group = mod(_n, 100)) name(by() with 100 groups) opts(by(group))
_cw_data, obs(50) gen(x = rnormal()) then(gen group = _n) name(by() singleton groups) opts(by(group))

* SECTION 6: Suffix and prefix options

* Test 6.1: Custom suffix
_cw_auto price, testname("custom suffix(_winsor)") suffix(_winsor)

* Test 6.2: Prefix option
_cw_auto price, testname("prefix(w_)") prefix(w_)

* Test 6.3: Suffix with multiple variables
_cw_auto price mpg, testname("suffix with multiple variables") suffix(_w)

* SECTION 7: Replace option

* Test 7.1: Basic replace (use cuts(5 95) so values actually get winsorized)
* Compare against gstats winsor
sysuse auto, clear
gen price_orig = price
gstats winsor price, replace cuts(5 95)
rename price price_gstats
gen price = price_orig
cwinsor price, replace cuts(5 95)
assert_var_equal price price_gstats $DEFAULT_SIGFIGS "replace matches gstats winsor"

* Test 7.2: Replace gives the values winsor2's suffix() variable holds
sysuse auto, clear
gen price_orig = price
winsor2 price, suffix(_w) cuts(5 95)
cwinsor price_orig, replace cuts(5 95)
quietly count if price_w != price_orig
if r(N) == 0 test_pass "replace matches suffix result"
else test_fail "replace matches suffix result" "`=r(N)' values differ from winsor2's suffix(_w)"

* SECTION 8: Edge cases

_cw_data, obs(5) gen(x = _n) name(small dataset (5 obs))
_cw_data, obs(100000) gen(x = rnormal()) name(large dataset (100k obs))
_cw_data, obs(100) gen(x = 5) name(constant values)
_cw_data, obs(100) gen(x = rnormal()) then(replace x = cond(_n == 1, 1e10, -1e10) in 1/2) name(extreme values)
_cw_auto rep78, testname("integer variable")
_cw_data, obs(100) gen(byte x = mod(_n, 10)) name(byte variable)
_cw_data, obs(100) gen(float x = rnormal()) name(float variable)
_cw_data, obs(100) gen(double x = rnormal() * 1e10) name(double variable)

* SECTION 9: If/in conditions

* Test 9.1: if condition
sysuse auto, clear
cwinsor price if foreign == 1, suffix(_c)
gstats winsor price if foreign == 1, suffix(_g)
assert_var_equal price_c price_g $DEFAULT_SIGFIGS "if condition"
capture drop price_c price_g

* Test 9.2: in range
sysuse auto, clear
cwinsor price in 1/50, suffix(_c)
gstats winsor price in 1/50, suffix(_g)
assert_var_equal price_c price_g $DEFAULT_SIGFIGS "in range"
capture drop price_c price_g

* Test 9.3: if and in combined
sysuse auto, clear
cwinsor price if mpg > 20 in 1/50, suffix(_c)
gstats winsor price if mpg > 20 in 1/50, suffix(_g)
assert_var_equal price_c price_g $DEFAULT_SIGFIGS "if and in combined"
capture drop price_c price_g

* SECTION 10: Error handling

* Invalid percentiles, a string or nonexistent variable
* gstats winsor's codes for the same cuts (cwinsor's p() q() are its cuts())
foreach spec in "p > q:price, p(99) q(1):price, cuts(99 1)" ///
    "negative percentile:price, p(-1) q(99):price, cuts(-1 99)" ///
    "percentile > 100:price, p(1) q(101):price, cuts(1 101)" "string variable:make,:make," ///
    "nonexistent variable:nonexistent,:nonexistent," {
    gettoken name spec : spec, parse(":")
    gettoken colon spec : spec, parse(":")
    gettoken call spec : spec, parse(":")
    gettoken colon ref : spec, parse(":")
    sysuse auto, clear
    capture gstats winsor `ref' suffix(_w)
    local rc_ref = _rc
    sysuse auto, clear
    capture cwinsor `call' suffix(_w)
    local rc = _rc
    if `rc' == `rc_ref' & `rc' test_pass "error: `name'"
    else test_fail "error: `name'" "cwinsor r(`rc'), gstats winsor r(`rc_ref')"
}

* Test 10.6: Both suffix and prefix name prefix+var+suffix, as in gstats
* winsor (winsor2 has no prefix())
sysuse auto, clear
gstats winsor price, suffix(_s) prefix(p_)
rename p_price_s g_price_s
capture cwinsor price, suffix(_s) prefix(p_)
local rc = _rc
capture assert p_price_s == g_price_s
if !`rc' & !_rc test_pass "suffix() with prefix() as gstats winsor"
else test_fail "suffix() with prefix() as gstats winsor" "rc=`rc'"
capture drop p_price_s g_price_s

* Test 10.7: Replace with suffix overwrites an existing target, as in gstats
* winsor (WINS-06)
sysuse auto, clear
gen price_w = -1
preserve
gstats winsor price, replace suffix(_w)
tempfile g_replace
quietly save `g_replace'
restore
capture cwinsor price, replace suffix(_w)
local rc = _rc
capture cf _all using `g_replace'
if `rc' == 0 & _rc == 0 test_pass "replace with suffix overwrites the target"
else test_fail "replace with suffix overwrites the target" "cwinsor r(`rc'), data differ from gstats winsor r(`=_rc')"
capture drop price_w

* Test 10.8: Variable already exists
sysuse auto, clear
gen price_w = 0
capture gstats winsor price, suffix(_w)
local rc_ref = _rc
capture cwinsor price, suffix(_w)
local rc = _rc
capture assert price_w == 0
if `rc' == `rc_ref' & `rc' & !_rc test_pass "error: variable already exists"
else test_fail "error: variable already exists" "cwinsor r(`rc'), gstats winsor r(`rc_ref'), or price_w changed"
drop price_w

* SECTION 11: Verbose and threads options

* Test 11.1: Verbose option produces output
_cw_auto price, testname("[syntax] verbose option") suffix(_w) cwinsoropts(verbose)

* verbose (and benchmark) prints the summary line and then one standard
* timing breakdown, and changes nothing else: data, r() and the scalars
do "tests/stata/lib/timing_layout.do"
sysuse auto, clear
foreach call in "price, suffix(_w)" "price mpg, by(foreign) suffix(_w)" ///
    "price weight, cuts(5 95) trim" "price if foreign [fw = rep78], gen(pw)" {
    noisily _ct_timing_layout "[verbose] layout: cwinsor `call'" cwinsor _cwinsor_ "c s threads" ///
        `"cwinsor `call'"' `"cwinsor `call' verbose"'
}
noisily _ct_timing_layout "[verbose] layout: benchmark" cwinsor _cwinsor_ "c s threads" ///
    `"cwinsor price, suffix(_w)"' `"cwinsor price, suffix(_w) benchmark"'

* Test 11.2: Threads option (correctness check), on data large enough to be
* split among threads: three variables, 200 groups, against winsor2 (whose
* suffix() variables are float, as cwinsor's; gstats winsor's are double)
clear
set seed 1102
set obs 400000
gen double x1 = rnormal()
gen double x2 = exp(rnormal())
gen float x3 = runiform()
gen int grp = mod(_n * 7, 200)
winsor2 x1 x2 x3, by(grp) cuts(2 98) suffix(_g)
cwinsor x1 x2 x3, by(grp) cuts(2 98) suffix(_c1) threads(1)
cwinsor x1 x2 x3, by(grp) cuts(2 98) suffix(_c4) threads(4)
local ndiff 0
local nref 0
forvalues j = 1/3 {
    quietly count if x`j'_c1 != x`j'_c4
    local ndiff = `ndiff' + r(N)
    quietly count if x`j'_c4 != x`j'_g
    local nref = `nref' + r(N)
}
if `ndiff' == 0 & `nref' == 0 test_pass "threads(1) vs threads(4) identical results"
else test_fail "threads(1) vs threads(4) identical results" "`ndiff' values differ between thread counts, `nref' from winsor2"

* SECTION 12: Numerical precision

_cw_data, obs(100) gen(x = rnormal() * 1e-10) name(very small values (1e-10))
_cw_data, obs(100) gen(x = rnormal() * 1e10) name(very large values (1e10))
_cw_data, obs(100) gen(x = rnormal()) then(replace x = x * cond(_n <= 25, 1e10, cond(_n > 75, 1e-10, 1))) ///
    name(mixed magnitude values)

* SECTION 13: By-group identity

* Test 13.1: String by-variable
sysuse auto, clear
gen str8 grp = cond(foreign, "foreign", "domestic")
assert_same_winsor price, testname("string by-variable") by(grp) cuts(10 90)

* Test 13.2: . and .a are separate by-groups, interleaved in data order
sysuse auto, clear
gen double g = cond(mod(_n, 3) == 0, ., cond(mod(_n, 3) == 1, .a, 1))
assert_same_winsor price, testname("by-groups . and .a kept distinct") by(g) cuts(10 90)

* winsor2's macro-rounded bounds can trim an observation at a percentile.
* Compare exact missingness and metadata, with no boundary tolerance.
quietly do tests/stata/lib/coverage_helpers.do
foreach scale in 1 1e-6 {
    clear
    set obs 8
    gen double x=.
    local i=0
    foreach value in -4 -1.8189731519126051 -1 0 1 4.387736506821946 9 .a {
        local ++i
        replace x=`value' in `i'
    }
    replace x=x*`scale' if !missing(x)
    label variable x "Boundary fixture"
    foreach output in "suffix(_w)" "replace" {
        coverage_data, reference(winsor2 x, cuts(20 80) trim `output') ///
            candidate(cwinsor x, cuts(20 80) trim `output') ///
            name("winsor2 rounded trim boundary scale `scale' `output'")
    }
    gen byte g=mod(_n,2)
    coverage_data, reference(winsor2 x, cuts(20 80) by(g) suffix(_w)) ///
        candidate(cwinsor x, cuts(20 80) by(g) suffix(_w)) ///
        name("winsor2 grouped output format scale `scale'")
}

* RELEASE-05: 2,000 variables in one call
capture noisily {
    clear
    set seed 11
    set obs 200
    forvalues j = 1/2000 {
        gen double x`j' = rnormal()
    }
    tempfile g3_w
    preserve
    foreach v of varlist x1 x2 x1999 x2000 {
        winsor2 `v', cuts(5 95) replace
    }
    save `g3_w'
    restore
    cwinsor x*, cuts(5 95)
    cf x1 x2 x1999 x2000 using `g3_w'
}
if _rc test_fail "RELEASE-05 cwinsor on 2,000 variables" "r(`=_rc')"
else test_pass "RELEASE-05 cwinsor on 2,000 variables"
* DATA-03: an in-place cwinsor marks the data changed, as winsor2 does
clear
set obs 40
gen double x = _n^2
tempfile g3_saved
save `g3_saved'
foreach call in "x, cuts(5 95)" "x, cuts(5 95) replace" "x, cuts(5 95) replace trim" "x if x > 4, cuts(5 95)" {
    use `g3_saved', clear
    cwinsor `call'
    local changed = c(changed)
    capture use `g3_saved'
    if `changed' == 1 & _rc == 4 test_pass "DATA-03 cwinsor marks the data changed: `call'"
    else test_fail "DATA-03 cwinsor marks the data changed: `call'" "c(changed)=`changed', use r(`=_rc')"
}
* DATA-04: in-place writes to a frame alias are refused (r(109)), as replace does
if c(stata_version) >= 18 {
    capture frame drop g3_alias
    frame create g3_alias
    frame g3_alias {
        set obs 40
        gen id = _n
        gen v = _n * 10
    }
    clear
    set obs 40
    gen id = _n
    gen double x = _n
    frlink 1:1 id, frame(g3_alias)
    fralias add w = v, from(g3_alias)
    quietly datasignature
    local before `r(datasignature)'
    capture replace w = w in 1
    local rc_native = _rc
    foreach call in "w, cuts(10 90)" "w, cuts(10 90) replace" "x w, cuts(10 90) trim" "w if id > 5, cuts(10 90)" {
        capture cwinsor `call'
        local rc_ctools = _rc
        quietly datasignature
        if `rc_ctools' == 109 & `rc_native' == 109 & "`r(datasignature)'" == "`before'" ///
            test_pass "DATA-04 alias target refused: `call'"
        else test_fail "DATA-04 alias target refused: `call'" "replace r(`rc_native'), cwinsor r(`rc_ctools')"
    }
    clear
    frame drop g3_alias
}
* DATA-14: equal percentiles, as winsor2 allows
clear
set obs 11
gen double x = _n^2
gen int k = _n
foreach v in x k {
    foreach mode in replace "replace trim" "suffix(_c)" {
        preserve
        winsor2 `v', cuts(50 50) `mode'
        tempfile g3_ref
        save `g3_ref'
        restore, preserve
        capture cwinsor `v', cuts(50 50) `mode'
        local rc = _rc
        if !`rc' capture cf _all using `g3_ref'
        if `rc' | _rc test_fail "DATA-14 cuts(50 50) `v' `mode'" "rc=`rc'"
        else test_pass "DATA-14 cuts(50 50) `v' `mode'"
        restore
    }
}

* WINS-02: the abbreviations of winsor2 (s() t l) and gstats winsor (p() s()
* c() t l gen()) give the reference's variables, values, labels and formats
capture program drop _cw_abbrev
program define _cw_abbrev
    syntax anything(name=cmds), testname(string)
    gettoken ref cmds : cmds
    gettoken ct cmds : cmds
    sysuse auto, clear
    `ref'
    quietly ds
    local refvars `r(varlist)'
    foreach v of local refvars {
        local lab_`v' : variable label `v'
    }
    tempfile reffile
    quietly save `reffile'
    sysuse auto, clear
    capture `ct'
    local rc = _rc
    local bad
    if !`rc' {
        capture cf _all using `reffile', all
        if _rc local bad cf
        foreach v of local refvars {
            capture local lab : variable label `v'
            if `"`lab'"' != `"`lab_`v''"' local bad `bad' label:`v'
        }
    }
    if `rc' | "`bad'" != "" test_fail "`testname'" "rc=`rc' `bad'"
    else test_pass "`testname'"
end
_cw_abbrev "winsor2 price mpg, s(_q) t l" "cwinsor price mpg, s(_q) t l" , testname("WINS-02 winsor2 s() t l")
_cw_abbrev "winsor2 price, s(_q) c(5 95)" "cwinsor price, s(_q) c(5 95)" , testname("WINS-02 winsor2 s() c()")
_cw_abbrev "gstats winsor price mpg, p(g_) s(_x) c(5 95) t" "cwinsor price mpg, p(g_) s(_x) c(5 95) t" , testname("WINS-02 gstats p() s() c() t")
_cw_abbrev "gstats winsor price mpg, gen(a1 a2) c(10 90)" "cwinsor price mpg, gen(a1 a2) c(10 90)" , testname("WINS-02 gstats gen()")
* p(#) is still cwinsor's lower percentile
sysuse auto, clear
cwinsor price, p(5) q(95) suffix(_a)
winsor2 price, cuts(5 95) suffix(_b)
quietly count if price_a != price_b
if r(N) == 0 test_pass "WINS-02 p(#) is the lower percentile"
else test_fail "WINS-02 p(#) is the lower percentile" "`r(N)' values differ"

* WINS-03: winsor2 stops with r(111) on reversed cuts; cwinsor refuses them
* with r(198), as gstats winsor does
sysuse auto, clear
capture winsor2 price, cuts(99 1)
local rc_w2 = _rc
capture gstats winsor price, cuts(99 1)
local rc_gs = _rc
capture cwinsor price, cuts(99 1) suffix(_r)
local rc_ct = _rc
capture confirm variable price_r
if `rc_w2' == 111 & `rc_gs' == 198 & `rc_ct' == 198 & _rc test_pass "WINS-03 reversed cuts: winsor2 r(111), gstats and cwinsor r(198)"
else test_fail "WINS-03 reversed cuts" "winsor2 r(`rc_w2') gstats r(`rc_gs') cwinsor r(`rc_ct')"

* WINS-09: prefix(), generate() and weights (gstats winsor's) keep the source
* format, as gstats does; suffix() alone gives winsor2's default format
foreach call in "prefix(w_)" "generate(w_price w_mpg)" "suffix(_w) [aw=weight]" "suffix(_w)" {
    sysuse auto, clear
    format price %9.2fc
    format mpg %6.1f
    local wt
    local opts `call'
    if strpos("`call'", "[") {
        local wt = substr("`call'", strpos("`call'", "["), .)
        local opts = substr("`call'", 1, strpos("`call'", "[") - 1)
    }
    if "`call'" == "suffix(_w)" winsor2 price mpg, suffix(_w)
    else gstats winsor price mpg `wt', `opts'
    local targets
    foreach v in price mpg {
        if strpos("`call'", "prefix") local targets `targets' w_`v'
        else if strpos("`call'", "generate") local targets `targets' w_`v'
        else local targets `targets' `v'_w
    }
    local ref_formats
    foreach t of local targets {
        local ref_formats `ref_formats' `: format `t''
    }
    drop `targets'
    cwinsor price mpg `wt', `opts'
    local ct_formats
    foreach t of local targets {
        local ct_formats `ct_formats' `: format `t''
    }
    if "`ref_formats'" == "`ct_formats'" test_pass "WINS-09 format with `call'"
    else test_fail "WINS-09 format with `call'" "reference `ref_formats', cwinsor `ct_formats'"
}

* WINS-10: gstats winsor's gtools options are accepted, as gstats accepts
* them, and do not change the result; bad values exit as there
foreach o in "compress" "forcestrl" "hash(1)" "hashmethod(spooky)" "oncollision(error)" ///
    "bench" "benchmarklevel(2)" "compress forcestrl hash(biject) oncollision(fallback)" {
    sysuse auto, clear
    capture gstats winsor price mpg, gen(g1 g2) `o'
    local rc_gs = _rc
    capture noisily cwinsor price mpg, gen(c1 c2) `o'
    local rc_ct = _rc
    capture assert g1 == c1 & g2 == c2
    if `rc_gs' == 0 & `rc_ct' == 0 & !_rc test_pass "WINS-10 gtools option `o'"
    else test_fail "WINS-10 gtools option `o'" "gstats r(`rc_gs') cwinsor r(`rc_ct')"
}
foreach o in "oncollision(foo)" "hashmethod(foo)" {
    sysuse auto, clear
    capture gstats winsor price, gen(g1) `o'
    local rc_gs = _rc
    capture cwinsor price, gen(c1) `o'
    local rc_ct = _rc
    capture confirm variable c1
    if `rc_gs' == `rc_ct' & `rc_ct' & _rc test_pass "WINS-10 `o' refused"
    else test_fail "WINS-10 `o' refused" "gstats r(`rc_gs') cwinsor r(`rc_ct')"
}

} /* end quietly */

* compat(winsor2) labels the later variables as winsor2 does
capture noisily {
    sysuse auto, clear
    preserve
    quietly winsor2 price mpg weight, cuts(0.5 99.5) label
    local a1 : variable label price_w
    local a2 : variable label mpg_w
    local a3 : variable label weight_w
    restore
    quietly cwinsor price mpg weight, cuts(0.5 99.5) label compat(winsor2)
    assert "`: variable label price_w'" == "`a1'"
    assert "`: variable label mpg_w'" == "`a2'"
    assert "`: variable label weight_w'" == "`a3'"
}
if _rc test_fail "compat(winsor2) labels the later variables as winsor2 does" "r(`=_rc')"
else test_pass "compat(winsor2) labels the later variables as winsor2 does"

print_summary "cwinsor"

* Reached only after the complete component script.
global CTOOLS_TEST_COMPLETE "checks"
