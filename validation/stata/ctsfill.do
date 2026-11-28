* ctsfill: named cases share this file, each do-call has its own local scope.
gettoken __case 0 : 0
macro shift
if "`__case'" == "" local __case "ctsfill"

if "`__case'" == "ctsfill" {
* ctsfill against Stata's tsfill: the same observations, variables, sort
* order, tsset settings and errors, on every route ctsfill takes.
do "validation/support/validate_setup.do"
do "validation/support/message_helpers.do"
set seed 20261127

* _ctsf_sig: what must agree besides the values: observations, variables
* (name, type, format, value label, variable label, characteristics), the
* sort order, the data label and the characteristics of _dta (the tsset
* settings live there).
capture program drop _ctsf_sig
program define _ctsf_sig, rclass
    local s `"N=`=_N' k=`=c(k)' sortedby=`: sortedby' label=`: data label'"'
    foreach v of varlist _all {
        local s `"`s'|`v' `: type `v'' `: format `v'' `: value label `v'' `: variable label `v''"'
        local cl : char `v'[]
        local cl : list sort cl
        foreach c of local cl {
            local s `"`s' `c'=`: char `v'[`c']'"'
        }
    }
    * (sorted: restore can list the characteristics in another order)
    local cl : char _dta[]
    local cl : list sort cl
    foreach c of local cl {
        local s `"`s'|_dta[`c']=`: char _dta[`c']'"'
    }
    return local sig `"`s'"'
end

* _ctsf_same <name>, [opts() route() tie()]: runs tsfill and ctsfill on
* copies of the data in memory. Passes when the return codes, signatures
* and values (cf) agree. route() forces a ctsfill route (medium, tsfill);
* tie() orders observations tsfill leaves in sort-seed order (equal missing
* time values in a panel) before the values are compared.
capture program drop _ctsf_same
program define _ctsf_same
    gettoken name 0 : 0
    syntax [, Opts(string) ROUTE(string) TIE(string) THReads(string)]
    tempfile want
    local tvar : char _dta[_TStvar]
    local pvar : char _dta[_TSpanel]
    preserve
    capture tsfill, `opts'
    local rc_t = _rc
    _ctsf_sig
    local sig_t `"`r(sig)'"'
    if "`tie'" != "" quietly sort `pvar' `tvar' `tie', stable
    quietly save `"`want'"', emptyok
    restore, preserve
    local topt
    if "`threads'" != "" local topt threads(`threads')
    global CTOOLS_ctsfill_route "`route'"
    capture ctsfill, `opts' `topt'
    local rc_c = _rc
    global CTOOLS_ctsfill_route
    _ctsf_sig
    local sig_c `"`r(sig)'"'
    if "`tie'" != "" quietly sort `pvar' `tvar' `tie', stable
    local same 1
    if `rc_t' == 0 & `rc_c' == 0 {
        capture cf _all using `"`want'"'
        local same = _rc == 0
    }
    else if `rc_t' != `rc_c' local same 0
    else {
        * both failed: the data must also agree (tsfill sorts first)
        capture cf _all using `"`want'"'
        local same = _rc == 0
    }
    restore
    if `same' & `rc_t' == `rc_c' & `"`sig_t'"' == `"`sig_c'"' test_pass "`name'"
    else {
        noisily di as error `"`name': rc tsfill `rc_t' ctsfill `rc_c' data same `same'"'
        if `"`sig_t'"' != `"`sig_c'"' {
            noisily di as error `"  tsfill : `sig_t'"'
            noisily di as error `"  ctsfill: `sig_c'"'
        }
        test_fail "`name'" "differs from tsfill"
    }
end

* _ctsf_all <name> [, tie() extra()]: every route, with and without full
capture program drop _ctsf_all
program define _ctsf_all
    gettoken name 0 : 0
    syntax [, TIE(string) THReads(string)]
    foreach f in "" full {
        foreach r in "" stage medium tsfill {
            _ctsf_same "`name' `f' `r'", opts(`f') route(`r') tie(`tie') threads(`threads')
        }
    }
end

* _ctsf_gen <name> [, full]: generate() marks the added observations
capture program drop _ctsf_gen
program define _ctsf_gen
    gettoken name 0 : 0
    syntax [, Full ROUTE(string)]
    preserve
    tempvar orig
    quietly gen byte `orig' = 1
    local n0 = _N
    global CTOOLS_ctsfill_route "`route'"
    capture ctsfill, `full' generate(_added)
    local rc = _rc
    local nadd = r(N_added)
    global CTOOLS_ctsfill_route
    local ok = `rc' == 0
    if `ok' {
        capture assert _added == (`orig' >= .)
        local ok = _rc == 0
        local ok = `ok' & "`: type _added'" == "byte" & `nadd' == _N - `n0'
        * the marker is the last variable
        unab all : _all
        local last : word `: word count `all'' of `all'
        local ok = `ok' & "`last'" == "_added"
    }
    restore
    if `ok' test_pass "`name'"
    else test_fail "`name'" "generate() rc=`rc'"
end

quietly {

* ---------------------------------------------------------------------------
* Pure time series
* ---------------------------------------------------------------------------
clear
input double t float x str3 s
1 10 "a"
2 20 "b"
5 50 "c"
6 . ""
10 100 "d"
end
tsset t
_ctsf_all "time series"
_ctsf_gen "time series generate"
_ctsf_gen "time series generate full" , full
_ctsf_gen "time series generate medium", route(medium)
_ctsf_gen "time series generate stage", route(stage)
_ctsf_gen "time series generate tsfill", route(tsfill)

* unsorted, negative times, delta 3 on its grid
clear
input long t double x
-9 1
6 2
-3 3
0 4
12 5
end
tsset t, delta(3)
gen u = runiform()
sort u
drop u
_ctsf_all "negative times delta 3 unsorted"

* one and two observations
clear
set obs 1
gen t = 5
gen y = 1
tsset t
_ctsf_all "one observation"
set obs 2
replace t = 9 in 2
tsset t
_ctsf_all "two observations"

* no observations, tsset before the drop
drop in 1/l
_ctsf_all "no observations"
_ctsf_gen "no observations generate"

* no observations with a panel variable: tsfill fails, r(111), on a variable
* it could not create; ctsfill sorts and adds nothing (a deliberate
* difference, see help ctsfill)
clear
input id t y
1 1 1
2 3 2
end
xtset id t
drop in 1/l
capture tsfill
local rc_t = _rc
capture ctsfill, generate(g)
local rc = _rc
capture confirm byte variable g
if `rc_t' == 111 & !`rc' & !_rc & _N == 0 & "`: sortedby'" == "id t" test_pass "no observations with panels"
else test_fail "no observations with panels" "tsfill rc=`rc_t' ctsfill rc=`rc'"

* no gaps, data sorted by more variables: tsfill leaves the order panel time
clear
set obs 6
gen id = ceil(_n/3)
gen t = mod(_n - 1, 3)
gen x = -_n
xtset id t
sort id t x
_ctsf_all "no gaps sorted by more variables"
gen u = runiform()
sort u
drop u
_ctsf_all "no gaps unsorted"

* ---------------------------------------------------------------------------
* Panels
* ---------------------------------------------------------------------------
clear
input id t y str5 s
1 1 1 "a"
1 3 2 "b"
1 4 3 "c"
2 2 4 "d"
2 7 5 "e"
3 5 6 "f"
4 1 7 "g"
4 2 8 "h"
end
label variable y "outcome"
label define yl 1 "one" 8 "eight"
label values y yl
format y %6.2f
char y[note1] "a note"
note: dataset note
label data "panel data"
xtset id t
_ctsf_all "unbalanced panels"
_ctsf_gen "panels generate"
_ctsf_gen "panels generate full", full
_ctsf_gen "panels generate full medium", full route(medium)
_ctsf_gen "panels generate full stage", full route(stage)

* the panel and time variables after the others, time before panel
clear
input y t long id
1 3 2
2 1 2
3 9 1
4 6 1
end
xtset id t
_ctsf_all "time before panel, unsorted"

* missing panel values form a panel of their own; extended missing too
clear
input id t y
1 2 1
1 4 2
. 8 3
. 11 4
.a 1 5
.a 3 6
2.5 1 7
2.5 4 8
end
xtset id t
_ctsf_all "missing and non-integer panel values"

* missing time values (allowed without full); one per panel and code
clear
input id t y
1 1 1
1 . 2
1 4 3
2 .a 4
2 2 5
2 5 6
2 .b 7
end
xtset id t
_ctsf_all "missing time values"

* several equal missing times in a panel: tsfill leaves them in sort-seed
* order
clear
input id t y
1 1 1
1 . 2
1 4 3
1 . 4
1 . 5
2 2 6
2 . 7
end
xtset id t
_ctsf_all "repeated missing times", tie(y)

* panels of one observation, full
clear
input id t
1 5
2 1
3 9
4 9
end
xtset id t
_ctsf_all "single-observation panels"

* full on times near 2^53: tsfill's timedif + timevar - r(min) is
* timedif + (timevar - r(min)) in Stata, which differs from
* (timedif + timevar) - r(min) once the sum rounds
clear
input p double t
1 9007199254740984
1 9007199254740992
2 9007199254740987
end
format t %21.0f
xtset p t
_ctsf_all "times near 2^53"
replace t = t - 2^54 + 16
xtset p t
_ctsf_all "times near -2^53"

* fractional times (set after xtset, which wants integers): exact ones take
* the plugin, inexact ones end on tsfill's arithmetic
foreach f in .5 .25 .1 .3 {
    clear
    set obs 5
    gen id = cond(_n <= 2, 1, cond(_n <= 4, 2, 3))
    gen t = cond(_n == 1, 1, cond(_n == 2, 4, cond(_n == 3, 2, cond(_n == 4, 3, 5))))
    gen y = _n
    xtset id t
    replace t = t + `f'
    _ctsf_all "fractional times `f'"
}

* the stage keeps each value at its storage width: extremes and missing
* codes of every type
clear
set obs 12
gen id = ceil(_n/6)
gen t = 3*_n
gen byte b = cond(_n==1,-127,cond(_n==2,100,cond(_n==3,.,cond(_n==4,.a,cond(_n==5,.z,0)))))
gen int i = cond(_n==1,-32767,cond(_n==2,32740,cond(_n==3,.,cond(_n==4,.a,cond(_n==5,.z,-1)))))
gen long l = cond(_n==1,-2147483647,cond(_n==2,2147483620,cond(_n==3,.,cond(_n==4,.b,cond(_n==5,.z,7)))))
gen float f = cond(_n==1,-1.70141173319e38,cond(_n==2,1.70141173319e38,cond(_n==3,.,cond(_n==4,.c,cond(_n==5,.z,1e-44)))))
gen double d = cond(_n==1,-8.988e307,cond(_n==2,8.988e307,cond(_n==3,.,cond(_n==4,.y,cond(_n==5,.z,-0.1)))))
gen str1 s1 = cond(_n==1,"",cond(_n==2,"x","y"))
gen str2044 s2 = cond(_n==1,"",cond(_n==2, 2044*"z", "abc"))
replace f = -0 in 7
replace d = -0 in 8
xtset id t
_ctsf_all "extremes and missing codes"

* wide, short data take the medium route unless staged
clear
set obs 400
gen id = ceil(_n/20)
gen t = 2*_n
forvalues j = 1/300 {
    gen byte v`j' = mod(_n, `j')
}
gen str3 s = "abc"
xtset id t
_ctsf_all "wide short data"

* ---------------------------------------------------------------------------
* Time formats and deltas
* ---------------------------------------------------------------------------
clear
set obs 40
gen id = 1 + (_n > 20)
gen t = tq(1999q1) + 2*_n + id
replace t = t + 3 if mod(_n, 7) == 0
format t %tq
gen x = _n
xtset id t
_ctsf_all "%tq delta 1"

clear
set obs 30
gen id = mod(_n, 3)
gen int t = tm(2000m1) + 3*_n
format t %tm
xtset id t, delta(3)
_ctsf_all "%tm int delta 3"

clear
set obs 30
gen id = mod(_n, 2)
gen long t = td(01jan2020) + 7*floor(_n*1.7)
format t %td
gen y = _n
xtset id t, delta(7)
_ctsf_all "%td long delta 7"

clear
set obs 25
gen double t = clock("2020-01-01 00:00:00", "YMDhms") + 3600000*floor(_n*1.5)
format t %tc
gen y = _n
tsset t, delta(1 hour)
_ctsf_all "%tc double delta 1 hour"

clear
set obs 20
gen byte t = 3*_n - 40
replace t = t + 3 if _n > 10
gen y = _n
tsset t, delta(3)
_ctsf_all "byte time delta 3"

clear
set obs 20
gen float t = 100000 + 2*floor(_n*1.5)
gen y = _n
tsset t, delta(2)
_ctsf_all "float time delta 2"

* float times too large for float steps: fill values tsfill rounds
clear
input float t y
33554432 1
33554440 2
33554460 3
end
tsset t, delta(2)
* (added times collide in float; tsfill orders the collisions by sort seed)
_ctsf_all "float time beyond 2^25", tie(y)

* yearly, weekly, half-yearly, generic
foreach f in ty tw th tg {
    clear
    set obs 12
    gen id = 1 + (_n > 6)
    gen t = 1990 + floor(_n * 1.6)
    format t %`f'
    xtset id t
    _ctsf_all "%`f'"
}

* ---------------------------------------------------------------------------
* Times off the delta grid: tsfill's own arithmetic decides (fallback)
* ---------------------------------------------------------------------------
clear
input t y
1 1
4 2
end
tsset t, delta(2)
_ctsf_all "off grid 1 4 delta 2"
clear
input t y
1 1
6 2
end
tsset t, delta(2)
_ctsf_all "off grid 1 6 delta 2"
clear
input id t y
1 1 1
1 5 2
2 3 3
2 9 4
end
xtset id t, delta(2)
* (xtset refuses times off its grid; tsfill does not check again)
replace t = 2 in 3
replace t = 8 in 4
_ctsf_all "off grid panels, full"
* a first time off the grid of the earliest time, with one step to the next
clear
input id t y
1 0 1
1 4 2
2 2 3
2 4 4
end
xtset id t, delta(2)
replace t = 1 in 3
replace t = 2 in 4
_ctsf_all "off grid first times"

* ---------------------------------------------------------------------------
* Strings, strL, value labels, many variables
* ---------------------------------------------------------------------------
clear
set obs 50
gen id = ceil(_n/10)
gen t = 3*_n + id
gen str20 s = "s" + string(_n)
gen strL L = "long " + string(_n) + 300*"x"
gen str1 e = ""
gen byte b = mod(_n, 5)
label define bl 0 "zero" 1 "one"
label values b bl
gen double d = _n/7
xtset id t
_ctsf_all "strL data"
_ctsf_gen "strL generate"
drop L
_ctsf_all "str data"
gen str2045 w = "w" + string(_n)
_ctsf_all "str2045 data"

clear
set obs 200
gen id = ceil(_n/20)
gen t = 3*_n + mod(_n, 2)
forvalues j = 1/120 {
    gen v`j' = _n * `j'
}
gen str8 s = string(_n)
xtset id t
_ctsf_all "120 variables"

* ---------------------------------------------------------------------------
* Large random panels, the parallel paths, unsorted, threads
* ---------------------------------------------------------------------------
clear
set obs 300000
gen long id = ceil(_n/30)
gen long t = mod(_n - 1, 30) + mod(id, 7)
drop if runiform() < .1
gen double y = rnormal()
gen str4 s = string(mod(_n, 997))
xtset id t
_ctsf_same "large panels", threads(1)
_ctsf_same "large panels threads 4", threads(4)
_ctsf_same "large panels full", opts(full) threads(4)
_ctsf_same "large panels medium", route(medium)
gen u = runiform()
sort u
drop u
_ctsf_same "large panels unsorted", threads(4)
_ctsf_same "large panels unsorted full", opts(full)
_ctsf_gen "large panels generate full", full

* one long time series
clear
set obs 400000
gen double t = _n
drop if runiform() < .2
gen y = _n
tsset t
_ctsf_same "long time series"
_ctsf_same "long time series full", opts(full)

* ---------------------------------------------------------------------------
* Errors: the messages and return codes of tsfill, data left as tsfill
* leaves them
* ---------------------------------------------------------------------------
clear
input id t y
1 1 1
1 3 2
2 2 3
2 5 4
end
xtset id t
replace t = 1 in 2
_ctsf_same "repeated times in panel data", tie(y)
noisily _ct_says "repeated time values in sample" 451 : ctsfill
clear
input t y
1 1
3 2
2 3
5 4
end
tsset t
replace t = 1 in 2
gen u = -_n
sort u
_ctsf_same "repeated times in a time series", tie(y)
noisily _ct_says "repeated time values within panel" 451 : ctsfill

clear
input id t y
1 1 1
1 . 2
2 2 3
end
xtset id t
_ctsf_same "full with missing time", opts(full)
noisily _ct_says "may not contain missing values when option full is specified" 451 : ctsfill, full
replace t = 2 in 3
replace id = 1 in 3
replace t = 1 in 3
* (tsfill's sort leaves the repeated times in sort-seed order)
_ctsf_same "full with missing and repeated time", opts(full) tie(y)

clear
set obs 3
gen t = _n
_ctsf_same "not tsset"
noisily _ct_says "time variable not set" 111 : ctsfill
gen id = 1
xtset id
_ctsf_same "xtset without a time variable"
tsset t
noisily _ct_says "if not allowed" 101 : ctsfill if t > 1
noisily _ct_says "in range not allowed" 101 : ctsfill in 1
noisily _ct_says "varlist not allowed" 101 : ctsfill t
noisily _ct_says "option foo not allowed" 198 : ctsfill, foo
noisily _ct_says "threads() may not be negative" 198 : ctsfill, threads(-1)
noisily _ct_says "variable id already defined" 110 : ctsfill, generate(id)
noisily _ct_says "may not be combined with by" 190 : bysort id: ctsfill
ctsfill, f
test_pass "abbreviation f of full"

* a gap too large to fill: a clear error, the data unchanged
clear
input double t y
0 1
3000000000 2
end
tsset t
tempfile before
save `before'
capture noisily ctsfill
local rc = _rc
capture cf _all using `before'
if `rc' == 901 & _rc == 0 & _N == 2 test_pass "gap too large"
else test_fail "gap too large" "rc=`rc'"
noisily _ct_says "more than 2,147,483,647 observations" 901 : ctsfill

* ---------------------------------------------------------------------------
* A failure after the data were emptied puts them back, sort order included
* (with no sort order the data had none afterwards either), and a failure
* while growing the data changes nothing
* ---------------------------------------------------------------------------
clear
set obs 40
gen id = ceil(_n/10)
gen t = 2*_n
gen str5 s = string(_n)
gen y = _n
gen byte b = mod(_n, 3)
xtset id t
gen u = runiform()
sort u
drop u
tempfile nosort sorted
save `nosort'
gen r = _n
sort r
save `sorted'
foreach base in nosort sorted {
    foreach fault in grow drop setobs write {
        foreach g in "" "generate(g)" {
            use ``base'', clear
            local sb0 : sortedby
            global CTOOLS_ctsfill_fault "`fault'"
            global CTOOLS_ctsfill_route stage
            capture ctsfill, `g'
            local rc = _rc
            global CTOOLS_ctsfill_fault
            global CTOOLS_ctsfill_route
            capture confirm variable g
            local nog = _rc != 0
            local sb : sortedby
            capture cf _all using ``base''
            if `rc' & !_rc & `nog' & _N == 40 & "`sb'" == "`sb0'" test_pass "fault `fault' `g' (`base') restores the data"
            else test_fail "fault `fault' `g' (`base') restores the data" "rc=`rc' sortedby=`sb'"
        }
    }
}
* a failed restore: ctsfill keeps the data, and ctsfill, restore puts them back
use `nosort', clear
global CTOOLS_ctsfill_fault restore
global CTOOLS_ctsfill_route stage
capture ctsfill
local rc = _rc
global CTOOLS_ctsfill_fault
global CTOOLS_ctsfill_route
if `rc' & _N == 0 & "$CTOOLS_ctsfill_held_N" == "40" test_pass "failed restore keeps the data"
else test_fail "failed restore keeps the data" "rc=`rc' N=`=_N'"
capture ctsfill, restore
local rc = _rc
local sb : sortedby
capture cf _all using `nosort'
if !`rc' & !_rc & "`sb'" == "" & "$CTOOLS_ctsfill_held_N" == "" test_pass "ctsfill, restore"
else test_fail "ctsfill, restore" "rc=`rc' sortedby=`sb'"
noisily _ct_says "ctsfill holds no data to restore" 198 : ctsfill, restore
noisily _ct_says "may not be combined" 198 : ctsfill, restore full

* ---------------------------------------------------------------------------
* Nothing to add: tsfill only sorts, which leaves c(changed) alone; data
* sorted by panel and time are left as they are
* ---------------------------------------------------------------------------
clear
input id t y
1 1 1
1 2 2
2 1 3
2 2 4
end
xtset id t
tempfile full0 shuffled
save `full0'
use `full0', clear
ctsfill
if !c(changed) & "`: sortedby'" == "id t" test_pass "nothing to add, sorted: unchanged"
else test_fail "nothing to add, sorted: unchanged" "changed=`c(changed)'"
gen u = -_n
sort u
drop u
save `shuffled'
use `shuffled', clear
ctsfill
local ch = c(changed)
capture cf _all using `full0'
if !`ch' & !_rc & "`: sortedby'" == "id t" test_pass "nothing to add, unsorted: c(changed) as tsfill"
else test_fail "nothing to add, unsorted: c(changed) as tsfill" "changed=`ch'"
use `full0', clear
sort id t y
ctsfill
if !c(changed) & "`: sortedby'" == "id t" test_pass "nothing to add, sorted by more: sort order panel time"
else test_fail "nothing to add, sorted by more: sort order panel time" "sortedby=`: sortedby'"

* ---------------------------------------------------------------------------
* threads() reaches the write calls (verbose shows their thread limit)
* ---------------------------------------------------------------------------
clear
set obs 2000
gen id = ceil(_n/20)
gen t = 2*_n
xtset id t
preserve
global CTOOLS_ctsfill_route stage
noisily _ct_says "Max threads available:         1" 0 : ctsfill, threads(1) verbose
global CTOOLS_ctsfill_route
restore, preserve
global CTOOLS_ctsfill_route medium
noisily _ct_says "Max threads available:         1" 0 : ctsfill, threads(1) verbose
global CTOOLS_ctsfill_route
restore

* ---------------------------------------------------------------------------
* r(N_added), verbose, the tsset settings afterwards
* ---------------------------------------------------------------------------
clear
input id t
1 1
1 4
2 2
2 3
end
xtset id t
ctsfill
if r(N_added) == 2 test_pass "r(N_added)"
else test_fail "r(N_added)" "`r(N_added)'"
ctsfill, full
if r(N_added) == 2 test_pass "r(N_added) full"
else test_fail "r(N_added) full" "`r(N_added)'"
ctsfill
if r(N_added) == 0 test_pass "r(N_added) nothing to add"
else test_fail "r(N_added) nothing to add" "`r(N_added)'"
capture xtset
if _rc == 0 & "`r(panelvar)'" == "id" & "`r(timevar)'" == "t" test_pass "still xtset"
else test_fail "still xtset" "rc=`=_rc'"
clear
input t
1
5
end
tsset t
noisily ctsfill, verbose
noisily ctsfill, verbose full
global CTOOLS_ctsfill_route medium
replace t = 9 in 5
noisily ctsfill, verbose
global CTOOLS_ctsfill_route tsfill
replace t = 15 in 9
noisily ctsfill, verbose
global CTOOLS_ctsfill_route
test_pass "verbose"
}
print_summary "ctsfill"
global CTOOLS_COMPONENT_COMPLETE "ctsfill"
    global CTOOLS_CASE_COMPLETE "ctsfill"
    exit
}

di as error "Unknown ctsfill case: `__case'"
exit 198
