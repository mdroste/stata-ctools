* Reference tests require SSC rangejoin 1.1.3 and rangestat.
do "tests/stata/lib/validate_setup.do"
which rangejoin
* _crj_same file: the data in memory equal file: cf on every variable, and
* the same number of variables and observations (cf alone misses a variable
* the data in memory lack)
capture program drop _crj_same
program define _crj_same
    args file
    cf _all using `"`file'"'
    quietly describe using `"`file'"'
    if r(k) != c(k) | r(N) != _N {
        di as error "`=c(k)' variables and `=_N' observations, expected `=r(k)' and `=r(N)'"
        exit 9
    }
end
quietly {
clear
set seed 62083
set obs 700
gen long uid=_n
gen double key=floor(runiform()*25)
replace key=.a if mod(_n,53)==0
gen double g=mod(_n,7)
replace g=.a if mod(_n,17)==0
replace g=.b if mod(_n,19)==0
gen str4 s="g"+string(mod(_n,3))
replace s="" if mod(_n,23)==0
gen str9 text="using"+string(_n)
gen byte flag=mod(_n,2)
label define flaglabel 0 "no" 1 "yes"
label values flag flaglabel
label variable text "Using text label"
format key %9.2f
tempfile u m ref
save `u'
clear
set obs 180
gen long mid=_n
gen double key=floor(runiform()*30)
replace key=.b if mod(_n,37)==0
gen double lo=key-1
gen double hi=key+2
replace lo=.a if mod(_n,11)==0
replace hi=.z if mod(_n,13)==0
replace lo=50 in 1
gen double g=mod(_n,7)
replace g=.a if mod(_n,17)==0
replace g=.b if mod(_n,19)==0
gen str4 s="g"+string(mod(_n,3))
replace s="" if mod(_n,23)==0
gen str9 text="master"+string(_n)
label variable text "Master text label"
save `m'
foreach groups in "" "g" "s" "g s" {
    local byopt
    if "`groups'" != "" local byopt by(`groups')
    foreach bounds in "lo hi" "-2 3" ". ." ". 2" "-1 ." "hi lo" {
        foreach opts in "" "keepusing(uid text flag) prefix(u_)" "all suffix(_other)" {
            use `m', clear
            rangejoin key `bounds' using `u', `byopt' `opts'
            save `ref', replace
            use `m', clear
            capture noisily {
                crangejoin key `bounds' using `u', `byopt' `opts' threads(1)
                _crj_same `ref'
            }
            if _rc test_fail "rangejoin `groups' `bounds' `opts'" "r(`=_rc')"
            else test_pass "rangejoin `groups' `bounds' `opts'"
        }
    }
}
* No key in master: numeric bounds are absolute.
use `m', clear
drop key
save `m', replace
rangejoin key 2 4 using `u', by(g s)
save `ref', replace
use `m', clear
capture noisily {
    crangejoin key 2 4 using `u', by(g s) threads(4) verbose
    _crj_same `ref'
}
local rc = _rc
preserve
use `ref', clear
local want "`: variable label text_U'|`: value label flag'|`: format key'"
restore
local got "`: variable label text_U'|`: value label flag'|`: format key'"
if !`rc' & "`got'" == "`want'" & "`want'" == "Using text label|flaglabel|%9.2f" test_pass "absolute bounds and variable/value labels"
else test_fail "absolute bounds and variable/value labels" "r(`rc'), [`got'] vs rangejoin's [`want']"
* Zero matches retain every master row in order.
use `m', clear
rangejoin key 100 200 using `u'
save `ref', replace
use `m', clear
capture noisily {
    crangejoin key 100 200 using `u'
    _crj_same `ref'
    assert _N==180 & mid==_n & missing(uid)
}
if _rc test_fail "unmatched rows preserved" "r(`=_rc')"
else test_pass "unmatched rows preserved"
* Invalid calls restore the master exactly.
use `m', clear
gen text_U="collision"
save `m', replace
* the codes are rangejoin's
foreach spec in "renaming conflict rolls back:key 0 2" "all reversed intervals:key 5 2" ///
    "missing using key rolls back:absent 0 2" {
    gettoken name call : spec, parse(":")
    gettoken colon call : call, parse(":")
    use `m', clear
    capture rangejoin `call' using `u'
    local rc_ref = _rc
    use `m', clear
    capture crangejoin `call' using `u'
    local rc = _rc
    capture _crj_same `m'
    if `rc' == `rc_ref' & `rc' & !_rc test_pass "`name'"
    else test_fail "`name'" "crangejoin r(`rc'), rangejoin r(`rc_ref'), master changed r(`=_rc')"
}
* Parallel search and output, duplicate using keys retain input tie order.
clear
set obs 21000
gen long mid=_n
gen double key=mod(_n,25)
rangejoin key 0 0 using `u'
save `ref', replace
clear
set obs 21000
gen long mid=_n
gen double key=mod(_n,25)
capture noisily {
    crangejoin key 0 0 using `u', threads(4) verbose
    _crj_same `ref'
}
if _rc test_fail "parallel join and stable tie ordering" "r(`=_rc')"
else test_pass "parallel join and stable tie ordering"
* Rollback of failed joins
* A failed or interrupted crangejoin leaves the master as it was without a
* snapshot of the dataset (Stata 16 or later); option snapshot preserves it
* instead and option fast undoes nothing (see tests/stata/lib/rollback_helpers.do).
* The hook $CTOOLS_crangejoin_fault fails the join:
* schema   with r(1) after the using variables, value labels, notes and
* characteristics were appended and the output rows added
* store    inside the plugin after half the output rows were written, with
* the memory error it simulates, r(920)
* post     with r(1) after the plugin wrote the whole join
do "tests/stata/lib/rollback_helpers.do"

clear
set obs 90
gen int grp = mod(_n, 7) + 1
gen str2 sgrp = "g" + string(mod(_n, 7) + 1)
gen double x = _n * 3
gen double val = _n / 4
gen str5 s = "m" + string(_n)
label define rb_grp 1 "first" 2 "second"
label values grp rb_grp
label data "Using data"
note: using dataset note
note val: using note on val
char _dta[rb_uchar] using characteristic
tempfile rb_using
save `rb_using'
clear
set seed 3141
set obs 400
gen long id = _n
gen int grp = mod(_n * 3, 8) + 1
gen str2 sgrp = "g" + string(grp)
gen double x = runiform() * 270
gen float val = rnormal()
gen str4 tag = "t" + string(mod(_n, 50))
label define rb_tag 1 "one"
label values grp rb_tag
label variable x "master key"
label data "crangejoin rollback master"
note: master dataset note
note x: master note on x
char _dta[rb_char] master characteristic
char val[rb_char] val characteristic
sort grp id
tempfile rb_copy rb_out
save `rb_copy'

foreach fault in schema store post {
    local rc = cond("`fault'" == "store", 920, 1)
    _ctools_rb_case, cmd(crangejoin x -10 10 using `rb_using', by(grp) keepusing(val s)) ///
        global(CTOOLS_crangejoin_fault) fault(`fault') rc(`rc') testname("[rollback] `fault'")
}
_ctools_rb_case, cmd(crangejoin x -5 5 using `rb_using', by(sgrp) all prefix(u_)) ///
    global(CTOOLS_crangejoin_fault) fault(post) testname("[rollback] string by(), all variables")

* Options snapshot and fast give the default's results; together they are refused
use `rb_copy', clear
rangejoin x -10 10 using `rb_using', by(grp)
save `rb_out', replace
foreach mode in snapshot fast {
    use `rb_copy', clear
    crangejoin x -10 10 using `rb_using', by(grp) `mode'
    capture _crj_same `rb_out'
    if !_rc test_pass "[rollback] option `mode' gives the default results"
    else test_fail "[rollback] option `mode' gives the default results" "results differ"
}
use `rb_copy', clear
capture crangejoin x -10 10 using `rb_using', by(grp) snapshot fast
local rc = _rc
capture _crj_same `rb_copy'
if `rc' == 198 & !_rc test_pass "[rollback] snapshot and fast together refused"
else test_fail "[rollback] snapshot and fast together refused" "rc=`rc', data changed=`=_rc!=0'"

* rangejoin replaces the dataset: e(sample) is empty afterwards, the other
* estimation results stay, and stored samples (_est_*) are joined like any
* master variable. A failed join leaves e(sample) as it was.
do "tests/stata/lib/esample_helpers.do"
clear
quietly set obs 6
gen double k = _n
gen double v = 10 * _n
tempfile es_using
quietly save `es_using'
global CTOOLS_esample_using `es_using'
capture program drop _crangejoin_esample_setup
program define _crangejoin_esample_setup
    clear
    quietly set obs 12
    gen long id = _n
    gen double x = mod(_n * 7, 12)
    gen double y = x + mod(_n * 5, 7)
    gen byte g = mod(_n, 3) != 0
    gen double lo = id - 1
    gen double hi = id + 1
    quietly regress y x if !g
    estimates store m2
    quietly regress y x if g
    estimates store m1
end
foreach mode in "" "snapshot" "fast" {
    _ctools_esample_case, setup(_crangejoin_esample_setup) ///
        native(rangejoin k lo hi using $CTOOLS_esample_using) ///
        ctools(crangejoin k lo hi using $CTOOLS_esample_using, `mode') ///
        testname("e(sample) after crangejoin (`mode')")
}
foreach fault in schema post {
    global CTOOLS_crangejoin_fault `fault'
    _ctools_esample_case, setup(_crangejoin_esample_setup) native(error 1) ///
        ctools(crangejoin k lo hi using $CTOOLS_esample_using) ///
        testname("e(sample) after a failed crangejoin (`fault')")
    global CTOOLS_crangejoin_fault
}
global CTOOLS_esample_using

* DATA-13: by() variables take the wider using type, as in rangejoin
foreach pair in "str3 str4" "float double" "byte long" "long float" {
    gettoken mtype pair : pair
    local utype = strtrim("`pair'")
    clear
    set obs 2
    gen double k = _n
    gen double y = 10 * _n
    if substr("`utype'", 1, 3) == "str" gen `utype' g = cond(_n == 1, "ab", "abc")
    else gen `utype' g = _n
    tempfile g3_u
    save `g3_u'
    clear
    set obs 2
    gen double k = _n
    if substr("`mtype'", 1, 3) == "str" gen `mtype' g = cond(_n == 1, "ab", "abc")
    else gen `mtype' g = _n
    preserve
    rangejoin k -1 1 using `g3_u', by(g)
    local native_type : type g
    tempfile g3_ref
    sort k k_U
    save `g3_ref'
    restore
    crangejoin k -1 1 using `g3_u', by(g)
    sort k k_U
    capture _crj_same `g3_ref'
    if !_rc & "`: type g'" == "`native_type'" test_pass "DATA-13 by() type `mtype' with using `utype'"
    else test_fail "DATA-13 by() type `mtype' with using `utype'" "type `: type g' vs `native_type', cf r(`=_rc')"
}
}
* Rejected options say why
do "tests/stata/lib/message_helpers.do"
sysuse auto, clear
tempfile msg_using
save `msg_using'
_ct_says "threads() may not be negative" 198 : crangejoin mpg -1 1 using `msg_using', threads(-1)
_ct_says "the interval must be a key variable and two bounds" 198 : crangejoin mpg -1 using `msg_using'
_ct_says "a bound must be a numeric variable, a number, or ." 198 : crangejoin mpg nosuchbound 1 using `msg_using'
* A using filename with a literal $ or a local macro reference is read as written.
tempfile stem
global CTOOLS_AUDIT_PATH expanded
foreach kind in global local {
    if "`kind'"=="global" {
        mata: st_local("literal", st_local("stem") + "_" + char(36) + "CTOOLS_AUDIT_PATH.dta")
        local expanded `"`stem'_expanded.dta"'
    }
    else {
        mata: st_local("literal", st_local("stem") + "_" + char(96) + "CTOOLS_AUDIT_LOCAL_PATH" + char(39) + ".dta")
        local expanded `"`stem'_.dta"'
    }
    clear
    set obs 1
    generate double key=1
    generate double payload=123
    quietly save `"`macval(literal)'"'
    replace payload=999
    quietly save `"`expanded'"'
    quietly use `"`macval(literal)'"', clear
    local literal_ok = payload[1]==123
    foreach mode in "" "snapshot" "fast" {
        foreach keep in "" "keepusing(payload)" {
            clear
            set obs 1
            generate double key=1
            capture noisily {
                crangejoin key 0 0 using `"`macval(literal)'"', `mode' `keep'
                assert payload==123 & _N==1 & `literal_ok'
            }
            if _rc test_fail "crangejoin literal `kind' filename `mode' `keep'" "r(`=_rc'): read the expanded name, or the fixture is wrong"
            else test_pass "crangejoin literal `kind' filename `mode' `keep'"
        }
    }
    erase `"`macval(literal)'"'
    erase `"`expanded'"'
}
macro drop CTOOLS_AUDIT_PATH

* A rollback after widening a string by() key restores its type and format
clear
set obs 3
generate str5 g = "a"
generate double t = _n
tempfile jn_using
save `jn_using'
clear
set obs 3
generate str2 g = "a"
format g %-2s
generate double t = _n
global CTOOLS_crangejoin_fault widen
capture crangejoin t 0 0 using `jn_using', by(g)
local rc = _rc
global CTOOLS_crangejoin_fault
if `rc' == 1 & "`: type g'" == "str2" & "`: format g'" == "%-2s" & _N == 3 ///
    test_pass "[rollback] widened string by() keeps its format"
else test_fail "[rollback] widened string by() keeps its format" ///
    "rc=`rc', type `: type g', format `: format g', N=`=_N'"

* The key and by() variables are always kept, so keepusing() may name them.
* rangejoin is not run here: it fails, r(103), after a write past the end of
* a list of names in Stata, which can crash the test later.
clear
set obs 40
generate int g = mod(_n, 4)
generate str2 h = "h" + string(mod(_n, 2))
generate double t = ceil(_n/4)
generate double value = _n^2
tempfile jn_using jn_master jn_want
save `jn_using'
drop value
save `jn_master'
foreach by in "g" "g h" {
    use `jn_master', clear
    crangejoin t -1 1 using `jn_using', by(`by')
    save `jn_want', replace
    foreach keepvars in "_all" "*" "`by' g h t value" "value t h g" "g-value" "val g h t" {
        use `jn_master', clear
        capture noisily crangejoin t -1 1 using `jn_using', by(`by') keepusing(`keepvars')
        local rc = _rc
        if !`rc' {
            capture noisily _crj_same `jn_want'
            local rc = _rc
        }
        if `rc' test_fail "keepusing(`keepvars') by(`by')" "r(`rc')"
        else test_pass "keepusing(`keepvars') by(`by')"
    }
}
* a key the file lacks is not taken as an abbreviation
use `jn_using', clear
rename (g t) (group time)
keep group time
save `jn_want', replace
use `jn_master', clear
capture noisily crangejoin t -1 1 using `jn_want', by(g) keepusing(_all)
local rc = _rc
if `rc' == 111 & _N == 40 test_pass "keepusing(_all) without the key in the file"
else test_fail "keepusing(_all) without the key in the file" "r(`rc') instead of r(111), or the data changed"

* Error codes follow rangejoin: string master key, empty master with a
* malformed interval, all-missing using key
sysuse auto, clear
tempfile jn_auto
save `jn_auto'
test_error_match, stata_cmd(rangejoin make 0 1 using `jn_auto') ///
    ctools_cmd(crangejoin make 0 1 using `jn_auto') testname("crangejoin string master key")
clear
set obs 0
generate double t = .
test_error_match, stata_cmd(rangejoin t a b c using `jn_auto') ///
    ctools_cmd(crangejoin t a b c using `jn_auto') testname("crangejoin empty master, malformed interval")
clear
set obs 3
generate double k = .
tempfile jn_miss
save `jn_miss'
replace k = _n
test_error_match, stata_cmd(rangejoin k 0 1 using `jn_miss') ///
    ctools_cmd(crangejoin k 0 1 using `jn_miss') testname("crangejoin all-missing using key")

* a using name that is too long once renamed
clear
set obs 3
generate double k = _n
generate byte longname_abcdefghijklmnopqrstuvw = 1
tempfile jn_long
save `jn_long'
test_error_match, stata_cmd(rangejoin k 0 1 using `jn_long') ///
    ctools_cmd(crangejoin k 0 1 using `jn_long') testname("crangejoin renamed variable too long")

print_summary "crangejoin"
global CTOOLS_TEST_COMPLETE "checks"
