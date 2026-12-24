do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csummarize_compare.do"
set seed 330177

* The output of csummarize is summarize's, line by line, and so is r().

sysuse auto, clear
_csu_same "all variables" text : 
_csu_same "a string variable among others" text : price mpg make
_csu_same "a string variable, detail" text : price make, detail
_csu_same "if and aweights" text : price if foreign [aw=weight]
_csu_same "if and aweights, detail" text : price mpg if foreign [aw=weight], detail
_csu_same "fweights, detail" text : price mpg if foreign [fw=rep78], detail
_csu_same "iweights" text : price mpg [iw=turn / 10]
_csu_same "meanonly" text : price, meanonly
_csu_same "separator(3)" text : price-foreign, separator(3)
_csu_same "separator(0)" text : price-foreign, sep(0)
_csu_same "separator(-2)" text : price-foreign, sep(-2)
_csu_same "in" text : price in 5/10
_csu_same "one observation" text : price in 5
_csu_same "one observation, detail" text : price in 5, detail
_csu_same "in counted from the end" text : price in -5/l
_csu_same "if and in" text : price if mpg > 20 in 10/40
_csu_same "no observations" text : price if price > 1e6
_csu_same "no observations, detail" text : price if price > 1e6, detail
_csu_same "abbreviated options" text : pri, d f
_csu_same "weights of no stated type are aweights" : price [w=mpg]
_csu_same "a repeated variable" text : price price mpg

* titles of detail: label, no label, a long label broken at a blank or inside
* a word, one of exactly 50 characters, accents, braces, blanks
foreach label in "Señor é ünï" "{bf:bold} text" "two  spaces" "       lead" ///
    "A very long label for this price variable that goes on and on for eighty chars" ///
    "aaaa bbbb cccc dddd eeee ffff gggg hhhh iiii jjjjj" ///
    "aaaa bbbb cccc dddd eeee ffff gggg hhhh iiii jjjjjj" ///
    "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa" "" {
    label variable price `"`label'"'
    _csu_same "label [`label']" text : price, detail
}
quietly gen float verylongvariablename_abcdefgh = _n * 1e10
_csu_same "a long name" text : verylong* price
_csu_same "a long name, detail" text : verylong*, detail

local size = c(linesize)
foreach w in 60 120 {
    set linesize `w'
    _csu_same "line size `w'" text : price mpg
    _csu_same "line size `w', detail" text : price, detail
}
set linesize `size'

* display formats
clear
quietly set obs 1200
quietly gen double x = _n
quietly gen double big = _n * 123456.789
quietly gen double day = 20000 + _n
format day %td
quietly gen double clock = clock("1jan2020", "DMY") + _n * 1e6
format clock %tc
quietly gen double hour = clock
format hour %tcHH:MM
quietly gen double month = 600 + _n / 100
format month %tm
quietly gen double year = 2000 + mod(_n, 10)
format year %ty
quietly gen double left = _n
format left %-9.2f
quietly gen double zeros = _n
format zeros %09.2f
quietly gen double e = _n
format e %12.3e
quietly gen double wide = _n * 1000.5
format wide %20.4fc
quietly gen double g3 = _n / 7
format g3 %5.2f
quietly gen double hex = _n / 7
format hex %21x
quietly gen double g16 = _n / 7
format g16 %16.0g
quietly gen double g12 = _n / 7
format g12 %12.4g
quietly gen double g8 = _n * 12.345
format g8 %8.0gc
quietly gen byte whole = mod(_n, 2)
format whole %3.0f
quietly gen double comma = _n * 1e5
format comma %-12.0gc
quietly gen double tenth = _n * 1e5
format tenth %10.1fc
quietly gen double euro = _n * 1e2 / 7
format euro %9,2fc
quietly gen double tiny = -_n * 1.23456e-7
_csu_same "formats" text : 
_csu_same "formats, format" text : , format
_csu_same "formats, detail" text : , detail
_csu_same "formats, detail format" text : , detail format

* numbers of observations and weights too wide for their columns
quietly gen double w = 0
foreach total in 1800 .012 148148147 12345678.91 1.48e13 {
    quietly replace w = `total' / 1200
    _csu_same "aweights of `total'" text : x [aw=w]
    _csu_same "aweights of `total', detail" text : x [aw=w], detail
}
quietly gen double fw = 0
foreach f in 1 1000 20000 1000000 1e10 {
    quietly replace fw = `f'
    _csu_same "fweights of `f'" text : x [fw=fw]
    _csu_same "fweights of `f', detail" text : x [fw=fw], detail
}

* more variables than one window of the result matrix (400) holds
clear
quietly set obs 20
forvalues j = 1/901 {
    quietly gen float v`j' = mod(_n * `j', 97)
}
_csu_same "901 variables" text : 
_csu_same "901 variables, separator(7)" text : _all, separator(7)
_csu_same "401 variables, detail" text : v1-v401, detail

* datasets without variables or observations
clear
_csu_same "no variables" text : 
quietly gen x = .
_csu_same "no observations in the data" text : x
_csu_same "no observations in the data, detail" text : x, detail
quietly set obs 5
_csu_same "missing values only" text : x
quietly replace x = .a in 2
_csu_same "missing values only, detail" text : x, detail

* verbose adds the timing table and changes nothing else
sysuse auto, clear
quietly summarize price, detail
_csu_scalars
local want `"`r(all)'"'
quietly csummarize price, detail verbose threads(2)
_csu_scalars
if `"`r(all)'"' == `"`want'"' test_pass "verbose leaves r() alone"
else test_fail "verbose leaves r() alone" "r() differs"
tempfile log
quietly log using "`log'", text replace name(_csu)
noisily csummarize price, verbose
quietly log close _csu
mata: st_local("timed", strofreal(sum(strpos(cat("`log'"), "csummarize timing breakdown:") :> 0)))
if `timed' == 1 test_pass "verbose shows the timing table"
else test_fail "verbose shows the timing table" "found `timed'"

* the short names
foreach short in csu csum csumm {
    foreach line in "price mpg if foreign [aw=turn], detail" "_all" {
        quietly summarize `line'
        _csu_scalars
        local want `"`r(all)'"'
        quietly `short' `line'
        _csu_scalars
        if `"`r(all)'"' == `"`want'"' test_pass "`short' `line'"
        else test_fail "`short' `line'" "r() differs from summarize"
    }
    quietly by foreign: summarize price
    local want = r(mean)
    quietly by foreign: `short' price
    if r(mean) == `want' test_pass "by: `short'"
    else test_fail "by: `short'" "r(mean) differs"
}

print_summary "csummarize display"
global CTOOLS_TEST_COMPLETE "checks"
