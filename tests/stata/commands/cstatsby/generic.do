do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/cstatsby_helpers.do"

* every dataset below is drawn from this seed
set seed 20261217

* Commands the plugin does not compute run in Stata, one group at a time in
* a work frame. The data: groups of every size, keys with missing values,
* a binary outcome that does not vary in some groups, labels and formats.
capture program drop _csb_gdata
program define _csb_gdata
    args n
    clear
    set obs `n'
    gen long id = _n
    gen int g = ceil(30 * runiform()^2)
    gen byte g2 = floor(3 * runiform())
    replace g2 = . if runiform() < .03
    gen str4 s = substr("abcdef", 1 + floor(4 * runiform()), 2)
    replace s = "" if runiform() < .03
    gen double x = rnormal()
    gen double x2 = runiform()
    gen double y = 1 + x + rnormal()
    replace y = . if runiform() < .02
    gen byte b = runiform() < invlogit(x)
    replace b = 0 if g == 3
    gen double w = 1 + runiform()
    gen byte k = floor(3 * runiform())
    label define gl 1 "first" 2 "second"
    label values g gl
    label variable g "group"
    replace g = 31 in 1
end

* An r-class program that fails on small groups and returns a scalar it
* only sometimes sets
capture program drop _csb_prog
program define _csb_prog, rclass
    syntax varlist(max=1) [if] [in]
    marksample touse
    quietly count if `touse'
    if r(N) < 5 exit 2001
    quietly summarize `varlist' if `touse'
    return scalar m = r(mean)
    return scalar n = r(N)
    if r(N) > 100 return scalar big = 1
end

_csb_gdata 6000

_csb_pair "mean with aweights, default results" generic : , by(g) clear : mean y [aw=w]
_csb_pair "mean with aweights, _b and _se" generic : _b _se, by(g s) clear double : mean y x [aw=w]
_csb_pair "correlate, default results" generic : , by(g) clear : correlate y x
_csb_pair "regress, vce(robust)" generic : _b _se e(N), by(g) clear double : regress y x, vce(robust)
_csb_pair "regress, factor variables" generic : _b, by(s) clear double : regress y x i.k
_csb_pair "logit, failing groups" generic : _b _se e(N) e(ll), by(g) clear double : logit b x
_csb_pair "ci means" generic : r(mean) r(lb) r(ub), by(g) clear double : ci means y
_csb_pair "a program that fails on small groups" generic : m=r(m) n=r(n) big=r(big), by(g) clear double : _csb_prog y
_csb_pair "expressions of results" generic : d=(r(max)-r(min)) q=(r(mean)/2), by(g s) clear double : summarize y
_csb_pair "expressions that fail in some groups" generic : _b[x] z=(_b[x2]/(_b[x2]!=0)), by(g) clear double : regress y x x2 if !(g == 5 & x2 > .5)
_csb_pair "missing keys" generic : _b, by(g2 s, missing) clear double : mean y [aw=w]
_csb_pair "total" generic : _b _se, by(g2) total clear double : mean y [aw=w]
_csb_pair "total, failing command" generic : n=r(n), by(g2) total clear : _csb_prog y if g == 1
_csb_pair "if and in" generic : r(mean) r(ub), by(g) clear double : ci means y if x > 0 in 1/5000
_csb_pair "statsby's weights" generic : _b, by(g) clear double : mean y [aw=k]
_csb_pair "nodots and dots(3)" generic : r(mean), by(g) clear dots(3) : ci means y
_csb_pair "forcedrop" generic : _b, by(s) clear forcedrop double : mean y [aw=w]
_csb_pair "basepop" generic : _b, by(g) clear basepop(x > -1) double : mean y
_csb_pair "string results of a default r-class list" generic : , by(s) clear : tabulate k
_csb_pair "threads(2)" generic threads(2) : _b, by(g) clear double : mean y [aw=w]

* a summarize form the plugin leaves to Stata: factor variables
_csb_pair "summarize of factor variables" generic : , by(g) clear double : summarize y i.k

* xtset data: xtreg in each group
_csb_gdata 3000
gen int t = mod(_n, 10)
gen int pid = ceil(_n / 10)
xtset pid t
_csb_pair "xtreg on xtset data" generic : _b, by(g2) clear double : xtreg y x, fe

* routes to statsby: subscripts, observation numbers, time-series operators
* on tsset data, wildcards, an expression reading a variable, no by()
* (statsby's sort puts tied observations in a random order: the variable
* read by observation number is the same everywhere)
_csb_gdata 2000
gen byte two = 2
_csb_pair "a subscript in the command" statsby : , by(g) clear : summarize y [aw=w*two[1]]
_csb_pair "an expression reading a variable" statsby : m=r(mean) two=two, by(g) clear double : summarize y
_csb_pair "wildcards that reach statsby's variables" statsby : , by(g) clear : summarize _*
_csb_pair "wildcards of the data's variables" generic : , by(g) clear : summarize x*
_csb_pair "no variables" statsby : , by(g) clear : summarize
_csb_pair "no by()" statsby : _b, clear : mean y
_csb_pair "subsets of a generic command" statsby/ties : _b, by(g2 s) subsets clear double : mean y [aw=w]
gen int t = _n
tsset t
_csb_pair "lags on tsset data" statsby : _b, by(g) clear double : regress y L.x
_csb_pair "tsset data without operators" fast : _b, by(g) clear double : regress y x
_csb_pair "compat(statsby)" statsby compat(statsby) : _b, by(g) clear double : regress y x

* The sort order a command finds. With tsset data statsby sorts by panel and
* time for a command that takes in; for a command without in it keeps the
* order of the data, tsset or not.
capture program drop _csb_first
program define _csb_first, rclass
    syntax varname [if] [in]
    marksample touse
    tempvar obs d
    quietly generate long `obs' = _n if `touse'
    quietly summarize `obs', meanonly
    return scalar first = `varlist'[r(min)]
    quietly generate double `d' = `varlist' - `varlist'[_n-1] if `touse' & `touse'[_n-1]
    quietly summarize `d'
    return scalar sd = r(sd)
end
capture program drop _csb_by
program define _csb_by, rclass
    syntax varname [if] [in]
    marksample touse
    tempvar s
    quietly by firm: generate double `s' = sum(cond(`touse', `varlist'*_n, 0))
    quietly summarize `s' if `touse'
    return scalar m = r(mean)
end
capture program drop _csb_byif
program define _csb_byif, rclass
    syntax varname [if]
    marksample touse
    tempvar s
    quietly by firm: generate double `s' = sum(cond(`touse', `varlist'*_n, 0))
    quietly summarize `s' if `touse'
    return scalar m = r(mean)
end
capture program drop _csb_firstif
program define _csb_firstif, rclass
    syntax varname [if]
    marksample touse
    tempvar obs
    quietly generate long `obs' = _n if `touse'
    quietly summarize `obs', meanonly
    return scalar first = `varlist'[r(min)]
end
clear
set obs 160
gen int firm = 1 + mod(_n, 8)
bysort firm: gen int year = 1990 + _n
gen byte g2 = 1 + (firm > 4)
gen double x = rnormal()
gen double y = x + rnormal()
gen double u = runiform()
foreach declared in "xtset firm year" "tsset, clear" {
    if "`declared'" == "tsset, clear" sort firm year
    `declared'
    foreach order in "firm year" "u" {
        sort `order'
        local case "`declared', sorted by `order'"
        * on the data sorted by u the first call of prais and of the program
        * with by firm: fails, in statsby too
        if "`declared'`order'" == "xtset firm yearfirm year" {
            _csb_pair "prais (`case')" generic : _b, by(firm) clear double : prais y x
            _csb_pair "a program with by firm: (`case')" generic : m=r(m), by(g2) clear double : _csb_by x
        }
        if "`declared'" != "tsset, clear" {
            _csb_pair "a program that reads x[_n-1] (`case')" generic : first=r(first) sd=r(sd), by(firm) clear double : _csb_first x
        }
        _csb_pair "a program without in that reads x[_n] (`case')" generic : first=r(first), by(g2) clear double : _csb_firstif x
        if "`order'" == "firm year" {
            _csb_pair "a program without in, with by firm: (`case')" generic : m=r(m), by(g2) clear double : _csb_byif x
        }
    }
}

* A command that narrows the storage types of its variables: the later
* groups' values must still fit
capture program drop _csb_compress
program define _csb_compress, rclass
    syntax varname [if] [in]
    marksample touse
    tempvar len
    capture drop left
    quietly compress `varlist' s
    quietly generate int `len' = strlen(s) if `touse'
    quietly summarize `len'
    return scalar len = r(max)
    quietly summarize `varlist' if `touse'
    return scalar m = r(mean)
    return scalar n = r(N)
    if r(N) == 7 {
        generate byte left = 1
        exit 498
    }
end
clear
set obs 90
gen byte g = 1 + int((_n - 1)/30)
gen double v = cond(g == 1, 3, 1000.12*_n)
gen str7 s = cond(g == 1, "a", "abcdefg")
gen strL ltext = "text" + string(g)
_csb_pair "a program that compresses its variables" generic : m=r(m) n=r(n) len=r(len), by(g) clear double : _csb_compress v
gen byte part = cond(_n <= 7, 0, g)
_csb_pair "a program that compresses, leaves a variable and fails" generic : m=r(m) n=r(n) len=r(len), by(part) clear double : _csb_compress v

* a frame other than default: the result replaces that frame's data and
* leaves default alone
_csb_gdata 1500
frame put _all, into(csb_other)
frame change csb_other
_csb_pair "fast route in another frame" fast : _b _se, by(g) clear double : regress y x
_csb_pair "generic route in another frame" generic : r(mean), by(s) clear double : ci means y
frame change default
frame drop csb_other
capture assert _N == 1500 & c(k) == 10
if !_rc test_pass "the default frame left alone"
else test_fail "the default frame left alone" "N `=_N', k `=c(k)'"

* a long string key with multibyte text
_csb_gdata 1500
gen str200 key = "ключ " * 30 + s
_csb_pair "a long multibyte string key" fast : , by(key) clear : summarize y

print_summary "cstatsby generic route"
global CTOOLS_TEST_COMPLETE "checks"
