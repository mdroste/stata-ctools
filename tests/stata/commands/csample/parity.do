* csample: random sampling without replacement
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"

quietly {

noi di as text "Running validation tests for csample..."

* Plugin functionality check
* (sample keeps 50 of 100 observations for 50 percent)
clear
set obs 100
gen id = _n
set seed 12345
preserve
sample 50
local want = _N
restore
set seed 12345
capture csample 50
local rc = _rc
if `rc' == 0 & _N == `want' test_pass "csample plugin loads and runs"
else test_fail "csample plugin loads and runs" "r(`rc'), kept `=_N' of 100, sample keeps `want'"

* _cs_differ obs "csample arguments" seed1 seed2 name: on obs observations of
* id, the draws after set seed seed1 and set seed seed2 keep different
* observations (for the draws below, the chance that two seeds keep the same
* set is below 1e-29)
capture program drop _cs_differ
program define _cs_differ
    args obs call seed1 seed2 name
    clear
    set obs `obs'
    gen long id = _n
    set seed `seed1'
    csample `call'
    sort id
    tempfile first
    save `first'
    clear
    set obs `obs'
    gen long id = _n
    set seed `seed2'
    csample `call'
    sort id
    merge 1:1 id using `first'
    count if _merge != 3
    if r(N) > 0 test_pass `"`name'"'
    else test_fail `"`name'"' "seeds `seed1' and `seed2' kept the same observations"
end

* _cs_kept obs "csample arguments" want name [failname]: csample on obs
* observations of id, after set seed 12345, keeps want of them
capture program drop _cs_kept
program define _cs_kept
    args obs call want name failname
    if `"`failname'"' == "" local failname `"`name'"'
    clear
    set obs `obs'
    gen id = _n
    set seed 12345
    csample `call'
    if _N == `want' test_pass `"`name'"'
    else test_fail `"`failname'"' "got `=_N'"
end

* SECTION 2: Basic percentage sampling
_cs_kept 1000 50 500 "50% sample yields exactly 500 obs"
_cs_kept 1000 25 250 "25% sample yields exactly 250 obs"

* SECTION 2b: Self-consistency with set seed

* csample with same seed should produce identical results
clear
set obs 1000
gen id = _n

set seed 54321
preserve
csample 50
local N1 = _N
tempfile csample_result
save `csample_result'
restore

set seed 54321
preserve
csample 50
local N2 = _N

if `N1' == `N2' {
    merge 1:1 id using `csample_result'
    quietly count if _merge != 3
    if r(N) == 0 test_pass "csample reproducible with same seed (50%)"
    else test_fail "csample reproducible with same seed" "`=r(N)' observations differ"
}
else {
    test_fail "csample reproducible with same seed" "N differ: run1=`N1' run2=`N2'"
}
restore
_cs_differ 1000 50 54321 54322 "csample with another seed draws other observations (50%)"

* SECTION 3: Fixed count sampling
_cs_kept 1000 ", count(100)" 100 "count(100) yields exactly 100 obs"
_cs_kept 500 ", count(50)" 50 "count(50) yields exactly 50 obs"

* Deterministic comparison: count(100) csample vs itself
clear
set obs 1000
gen id = _n

set seed 99999
preserve
csample, count(100)
sort id
tempfile csample_result
save `csample_result'
restore

set seed 99999
preserve
csample, count(100)
sort id

merge 1:1 id using `csample_result'
quietly count if _merge != 3
if r(N) == 0 test_pass "count(100) reproducible with same seed"
else test_fail "count(100) reproducible with same seed" "`=r(N)' observations differ"
restore
_cs_differ 1000 ", count(100)" 99999 99998 "count(100) with another seed draws other observations"

* SECTION 4: By-group sampling

* By-group percentage
clear
set obs 1000
gen group = mod(_n, 10)
gen id = _n
set seed 12345
csample 50, by(group)

* The selected identities are random; the sample size in each group is fixed.
local all_ok = 1
forvalues g = 0/9 {
    count if group == `g'
    local n_g = r(N)
    if `n_g' != 50 {
        local all_ok = 0
    }
}
if `all_ok' test_pass "50% by-group sample (exactly 50 per group)"
else test_fail "50% by-group sample" "some groups do not contain exactly 50 observations"

* By-group fixed count
clear
set obs 1000
gen group = mod(_n, 10)
gen id = _n
set seed 12345
csample, count(10) by(group)

local all_ok = 1
forvalues g = 0/9 {
    count if group == `g'
    local n_g = r(N)
    if `n_g' != 10 {
        local all_ok = 0
    }
}
if `all_ok' & _N == 100 test_pass "count(10) by-group yields 10 per group, 100 total"
else test_fail "count(10) by-group" "expected 100 total, got `=_N'"

* SECTION 5: Reproducibility with set seed

clear
set obs 1000
gen id = _n
set seed 99999
csample 30
tempfile sample1
save `sample1'
local N1 = _N

clear
set obs 1000
gen id = _n
set seed 99999
csample 30
tempfile sample2
save `sample2'
local N2 = _N

* Check same count
if `N1' == `N2' test_pass "same seed yields same count"
else test_fail "same seed yields same count" "N1=`N1' N2=`N2'"

* Check same observations
use `sample1', clear
merge 1:1 id using `sample2'
count if _merge != 3
local n_diff = r(N)
if `n_diff' == 0 test_pass "same seed yields identical samples"
else test_fail "same seed yields identical samples" "`n_diff' obs differ"
_cs_differ 1000 30 99999 12345 "another seed yields a different sample"

* SECTION 6: Edge cases
_cs_kept 100 100 100 "100% sample keeps all obs"
_cs_kept 100 0 0 "0% sample drops all obs"
_cs_kept 10 50 5 "small dataset sample (N=10, 50%)" "small dataset sample"

* SECTION 7: if/in conditions

* if condition test
clear
set obs 200
gen id = _n
gen x = runiform()
gen keep_flag = id <= 100

preserve
sample 50 if keep_flag == 1
local expected_N = _N
count if id > 100
local expected_outside = r(N)
restore
set seed 12345
csample 50 if keep_flag == 1

local n_kept = _N
count if id > 100
local n_wrong = r(N)

if `n_wrong' == `expected_outside' & `n_kept' == `expected_N' test_pass "if condition respected"
else test_fail "if condition respected" "n_wrong=`n_wrong', n_kept=`n_kept'"

* in condition test
clear
set obs 200
gen id = _n
preserve
sample 50 in 1/100
local expected_N = _N
count if id > 100
local expected_outside = r(N)
restore
set seed 12345
csample 50 in 1/100

local n_kept = _N
count if id > 100
local n_wrong = r(N)

if `n_wrong' == `expected_outside' & `n_kept' == `expected_N' test_pass "in condition respected"
else test_fail "in condition respected" "n_wrong=`n_wrong', n_kept=`n_kept'"

* Combined if/in test
clear
set obs 300
gen id = _n
gen group = mod(_n, 3)

preserve
sample 50 if group == 1 in 1/200
local expected_N = _N
count if id > 200
local expected_outside_in = r(N)
count if group != 1
local expected_outside_if = r(N)
restore
set seed 12345
csample 50 if group == 1 in 1/200

local n_kept = _N
count if id > 200
local n_wrong_in = r(N)
count if group != 1
local n_wrong_if = r(N)

if `n_wrong_in' == `expected_outside_in' & `n_wrong_if' == `expected_outside_if' & `n_kept' == `expected_N' test_pass "combined if/in conditions"
else test_fail "combined if/in conditions" "n_kept=`n_kept', wrong_in=`n_wrong_in', wrong_if=`n_wrong_if'"

* SECTION 8: Multiple by-variables

clear
set obs 1000
gen group1 = mod(_n, 5)
gen group2 = mod(_n, 4)
gen id = _n
set seed 12345

* There are 20 unique combinations (5*4), each with ~50 obs
csample, count(5) by(group1 group2)

* Check total count is 20 groups * 5 = 100
if _N == 100 test_pass "multiple by-vars: correct total count"
else test_fail "multiple by-vars: correct total count" "expected 100, got `=_N'"

* Verify each combination has exactly 5 obs
local all_ok = 1
forvalues g1 = 0/4 {
    forvalues g2 = 0/3 {
        count if group1 == `g1' & group2 == `g2'
        if r(N) != 5 {
            local all_ok = 0
        }
    }
}
if `all_ok' test_pass "multiple by-vars: 5 per cell"
else test_fail "multiple by-vars: 5 per cell" "some cells don't have 5"

* SECTION 9: Verbose and threads options

* verbose draws what the same call without it draws (its output is checked
* by the layout checks below)
clear
set obs 1000
gen long id = _n
set seed 12345
csample 50
tempfile plain
save `plain'
clear
set obs 1000
gen long id = _n
set seed 12345
capture noisily csample 50, verbose
local rc = _rc
capture cf _all using `plain'
if `rc' == 0 & _rc == 0 & _N == 500 test_pass "verbose option runs without error"
else test_fail "verbose option runs without error" "r(`rc'), kept `=_N', same draw as without verbose r(`=_rc')"

* verbose prints the deletion message and then one standard timing
* breakdown, and changes nothing else (10% of the whole dataset is moved to
* the top by the plugin; by() sorts in the plugin)
do "tests/stata/lib/timing_layout.do"
clear
set obs 3000
gen long id = _n
gen byte g = mod(_n, 7)
foreach call in "50" "10" "30, by(g)" "20 if g < 3, count" "40 in 100/2000" {
    local comma = cond(strpos("`call'", ","), "", ",")
    noisily _ct_timing_layout "verbose layout: csample `call'" csample _csample_ "c s threads" ///
        `"csample `call'"' `"csample `call'`comma' verbose"'
}

* threads(2) draws what the default draws (by groups split the work)
clear
set obs 200000
gen long id = _n
gen int g = mod(_n * 13, 500)
tempfile base
save `base'
set seed 12345
csample 37, by(g)
sort id
tempfile plain
save `plain'
use `base', clear
set seed 12345
capture csample 37, by(g) threads(2)
local rc = _rc
sort id
capture cf _all using `plain'
if `rc' == 0 & _rc == 0 test_pass "threads option runs without error"
else test_fail "threads option runs without error" "r(`rc'), same draw as the default r(`=_rc')"

* SECTION 10: Error handling

* count > N should still work (samples all available)
clear
set obs 50
gen id = _n
set seed 12345
capture csample, count(100) by(id)
* This should succeed but only get 50 (1 per group, 50 groups)
if _rc == 0 & _N == 50 test_pass "count > group size samples all available"
else test_fail "count > group size samples all available" "rc=`=_rc', N=`=_N'"

* Invalid percent should error
* sample keeps everything for a percent above 100 (SAMP-01 compares its
* message): the same return code and data
clear
set obs 100
gen id = _n
capture sample 150
local stata_rc = _rc
local stata_n = _N
clear
set obs 100
gen id = _n
capture csample 150
if _rc == `stata_rc' & _N == `stata_n' test_pass "invalid percent (>100) errors correctly"
else test_fail "invalid percent (>100) errors correctly" "csample r(`=_rc') N=`=_N', sample r(`stata_rc') N=`stata_n'"

* Negative percent should error
clear
set obs 100
gen id = _n
capture sample -10
local stata_rc = _rc
local stata_n = _N
clear
set obs 100
gen id = _n
capture csample -10
if _rc == `stata_rc' & _N == `stata_n' test_pass "negative percent errors correctly"
else test_fail "negative percent errors correctly" "csample r(`=_rc') N=`=_N', sample r(`stata_rc') N=`stata_n'"

* SECTION: Additional Intentional Error Tests
* These tests verify that csample returns the same error codes as Stata's sample
* when given invalid inputs or error conditions.

* Empty dataset
clear
set obs 0
gen id = .
capture sample 50
local stata_rc = _rc
capture csample 50
local ctools_rc = _rc
if `stata_rc' == `ctools_rc' test_pass "[error] empty dataset"
else test_fail "[error] empty dataset" "stata rc=`stata_rc', csample rc=`ctools_rc'"

* Zero percent
clear
set obs 100
gen id = _n
capture sample 0
local stata_rc = _rc
local stata_n = _N
clear
set obs 100
gen id = _n
capture csample 0
local ctools_rc = _rc
local ctools_n = _N
if `stata_rc' == `ctools_rc' & `stata_n' == `ctools_n' test_pass "[error] zero percent"
else test_fail "[error] zero percent" "stata rc=`stata_rc' N=`stata_n', csample rc=`ctools_rc' N=`ctools_n'"

* By variable doesn't exist
* Native sample also supports by(); these cases test csample group sizes.
clear
set obs 100
gen id = _n
capture sample 50, by(nonexistent_var)
local stata_rc = _rc
capture csample 50, by(nonexistent_var)
if _rc == `stata_rc' & _rc test_pass "[error] nonexistent by variable"
else test_fail "[error] nonexistent by variable" "csample r(`=_rc'), sample r(`stata_rc')"

* By-groups . and .a stay distinct: count(1) keeps one observation per group
clear
set obs 30
gen double g = cond(mod(_n, 3) == 0, ., cond(mod(_n, 3) == 1, .a, 1))
set seed 20260927
capture csample, count(1) by(g)
local rc = _rc
if `rc' == 0 & _N == 3 test_pass "count(1) by(g) with . and .a groups"
else test_fail "count(1) by(g) with . and .a groups" "rc=`rc', kept `=_N' obs (expected 3)"

* DATA-07: the by prefix and count(0), as sample
clear
set obs 100
gen g = mod(_n, 4)
sort g
set seed 9
preserve
by g: sample 10
local n_native = _N
restore, preserve
by g: csample 10
if _N == `n_native' test_pass "DATA-07 by: prefix"
else test_fail "DATA-07 by: prefix" "N=`=_N' vs `n_native'"
restore, preserve
sample 0, count
local n_native = _N
restore, preserve
capture csample, count(0)
if !_rc & _N == `n_native' test_pass "DATA-07 count(0)"
else test_fail "DATA-07 count(0)" "rc=`=_rc' N=`=_N' vs `n_native'"
restore
capture by g: csample 10, by(g)
if _rc == 190 test_pass "DATA-07 by: with by() refused (r(190))"
else test_fail "DATA-07 by: with by() refused" "r(`=_rc')"

* SAMP-01 to SAMP-05: sample's syntax (# with count, pduplicates()), its
* messages and return codes, sort order after by(), and version 6 draws
clear
set obs 50
gen long id = _n
gen byte g = mod(_n, 3)
gen double u = runiform()
sort u
drop u
local i = 0
foreach pair in `"3, count"' `"3, c"' `"2, count by(g)"' `"29"' `"29, by(g)"' `"35 if g == 1"' ///
    `"50, pdup(1e-6)"' `"50, pduplicates(.5) by(g)"' `"1, pdup(abc)"' `"100"' `"101"' `"-1"' ///
    `"50, count"' `"60, count"' `"5.5, count"' `"-1, count"' `"0, count by(g)"' `"abc"' ///
    `"10 20"' `"98"' `"0"' {
    local ++i
    noisily _ct_same_output "SAMP-01 output `i'" `"sample `pair'"' `"csample `pair'"' nodata
}
* Observation counts (draws differ by design; the numbers kept do not)
foreach pair in `"3, count"' `"2, count by(g)"' `"29"' `"29, by(g)"' `"35 if g == 1"' `"-1, count"' {
    preserve
    sample `pair'
    local want = _N
    restore, preserve
    csample `pair'
    local got = _N
    restore
    if `got' == `want' test_pass "SAMP-01 kept count: `pair'"
    else test_fail "SAMP-01 kept count: `pair'" "kept `got', sample keeps `want'"
}
* SAMP-03: sample leaves the data sorted by the by() variables
preserve
sample 50, by(g)
local want : sortedby
restore, preserve
csample 50, by(g)
local got : sortedby
local ok = "`got'" == "`want'" & "`got'" == "g"
sort g, stable
restore
if `ok' test_pass "SAMP-03 sorted by by() variables"
else test_fail "SAMP-03 sorted by by() variables" "sortedby [`got'] vs [`want']"
* the kept observations keep their order within each group
preserve
gen long orig = _n
csample 50, by(g)
gen long n = _n
sort g orig
capture assert n == _n
local rc = _rc
restore
if `rc' test_fail "SAMP-03 order within groups" "kept observations reordered within a group"
else test_pass "SAMP-03 order within groups"
* SAMP-05: one observation is singular
clear
set obs 2
noisily _ct_same_output "SAMP-05 one observation deleted" "sample 50" "csample 50" nodata
* SAMP-04: under version 6 sample's old algorithm draws the same sample
clear
set obs 40
gen long id = _n
gen byte g = mod(_n, 4)
sort g
foreach pair in `"50"' `"25 if g < 2"' `"30 in 5/30"' `"50, by(g)"' `"50, count"' `"101"' ///
    `"50, by(g) threads(2) verbose"' {
    tempfile want
    local npair : subinstr local pair " threads(2) verbose" ""
    preserve
    set seed 11
    capture noisily version 6: sample `npair'
    local want_rc = _rc
    quietly save `want'
    restore, preserve
    set seed 11
    capture noisily version 6: csample `pair'
    local got_rc = _rc
    capture cf _all using `want'
    local same = !_rc & _N > 0
    restore
    if `same' & `got_rc' == `want_rc' test_pass "SAMP-04 version 6 draw: `pair'"
    else test_fail "SAMP-04 version 6 draw: `pair'" "rc `got_rc' vs `want_rc', same data `same'"
}
noisily _ct_same_output "SAMP-04 version 6 by prefix" "version 6: by g: sample 50" "version 6: by g: csample 50" nodata
noisily _ct_same_output "SAMP-04 version 6 count" "version 6: sample 50, count" "version 6: csample 50, count" nodata
* Small samples of the whole dataset: the plugin moves the kept observations
* to the top itself and the rest is dropped by range. The result must be the
* one the flag-and-drop path gives (taken here by putting e(sample) in
* memory, which the plugin cannot move), with every observation intact.
capture program drop _csample_compact_case
program define _csample_compact_case
    syntax, cmd(string asis) testname(string) [strl nocompact]
    clear
    set obs 5000
    gen long id = _n
    gen double x = sqrt(id)
    gen float f = id / 7
    gen str8 s = "s" + string(mod(id, 97))
    gen str40 t = "obs " + string(id) + " of the data"
    gen byte g = mod(id, 7)
    if "`strl'" != "" gen strL big = "L" + string(id)
    sort id
    tempfile plain
    quietly save `plain'
    * the flag-and-drop path
    quietly regress x f
    set seed 4711
    `cmd'
    local flagged = scalar(_csample_compacted)
    tempfile want
    quietly save `want'
    * the compacting path
    use `plain', clear
    ereturn clear
    set seed 4711
    `cmd'
    local moved = scalar(_csample_compacted)
    local sorted : sortedby
    capture cf _all using `want'
    local same = !_rc
    capture assert x == sqrt(id) & f == float(id / 7) & s == "s" + string(mod(id, 97)) & ///
        t == "obs " + string(id) + " of the data" & g == mod(id, 7)
    local intact = !_rc
    local expect = cond("`strl'`compact'" != "", 0, 1)
    if `same' & `intact' & `flagged' == 0 & `moved' == `expect' & _N > 0 {
        test_pass "`testname'"
    }
    else test_fail "`testname'" "same=`same' intact=`intact' flagged=`flagged' moved=`moved' N=`=_N' sortedby=`sorted'"
end
_csample_compact_case, cmd(csample 5) testname("compact: 5 percent")
_csample_compact_case, cmd(csample 10) testname("compact: 10 percent")
_csample_compact_case, cmd(csample 11) testname("compact: not above 10 percent") nocompact
_csample_compact_case, cmd(csample 40, count) testname("compact: count")
_csample_compact_case, cmd(csample 10, by(g)) testname("compact: by()")
_csample_compact_case, cmd(csample 60) testname("compact: not for a large sample") nocompact
_csample_compact_case, cmd(csample 5) testname("compact: not with a strL variable") strl
* the sort marker of the data survives the move
clear
set obs 2000
gen long id = _n
gen double x = runiform()
sort id
set seed 99
csample 3
local sorted : sortedby
capture assert id > id[_n - 1] in 2/l
if !_rc & "`sorted'" == "id" & scalar(_csample_compacted) == 1 test_pass "compact: order and sort marker kept"
else test_fail "compact: order and sort marker kept" "sortedby=`sorted' compacted=`=scalar(_csample_compacted)'"

* Variables named like csample's result scalars do not break its reporting.
clear
set obs 20
gen id = _n
foreach suffix in kept dropped ngroups threads time_load time_sort time_sample time_store time_total {
    gen str1 _csample_`suffix' = "x"
}
capture csample 50
local rc1 = _rc
local n1 = _N
capture csample 50, verbose
local rc2 = _rc
capture confirm string variable _csample_kept _csample_time_total
if !`rc1' & !`rc2' & `n1' == 10 & _N == 5 & !_rc test_pass "AUDIT-05 sample reporting succeeds with scalar-name variables"
else test_fail "AUDIT-05 sample reporting succeeds with scalar-name variables" "r(`rc1') N=`n1', verbose r(`rc2') N=`=_N'"
noi print_summary "csample"
}

* Reached only after the complete component script.
global CTOOLS_TEST_COMPLETE "checks"
