* cegen: named cases share this file, each do-call has its own local scope.
gettoken __case 0 : 0
macro shift
if "`__case'" == "" local __case "cegen"

if "`__case'" == "cegen" {
* Reference comparisons of cegen with egen: every function and option, with
* and without by-groups, if and in, on sorted and unsorted data. Each case
* compares the values, the storage type, the display format, the variable
* label and the value label of the new variable, or the return code when
* egen refuses the call.
do "validation/support/validate_setup.do"

* _cegen_cmp [by varlist] [tol(#)] : <egen arguments, NEW for the new
* variable and NEWL for a value label it names>
* tol(0), the default, requires identical values; tol(#) allows that
* relative difference where the order of a sum is not egen's.
capture program drop _cegen_cmp
program define _cegen_cmp
    gettoken head 0 : 0, parse(":")
    if `"`head'"' == ":" local head ""
    else gettoken colon 0 : 0, parse(":")
    local tol 0
    local pre ""
    foreach w of local head {
        if regexm("`w'", "^tol\((.*)\)$") local tol = regexs(1)
        else local pre `pre' `w'
    }
    if "`pre'" != "" local pre "`pre':"
    local a : subinstr local 0 "NEWL" "e_lab", all
    local b : subinstr local 0 "NEWL" "c_lab", all
    local a : subinstr local a "NEW" "e_out", all
    local b : subinstr local b "NEW" "c_out", all
    foreach v in e_out c_out {
        capture drop `v'
        capture label drop `v'
    }
    capture label drop e_lab
    capture label drop c_lab
    capture `pre' egen `a'
    local rc_e = _rc
    capture `pre' cegen `b'
    local rc_c = _rc
    local why ""
    if `rc_e' != `rc_c' local why "rc egen=`rc_e' cegen=`rc_c'"
    else if `rc_e' == 0 {
        if "`: type e_out'" != "`: type c_out'" local why "`why' type `: type e_out'/`: type c_out'"
        if "`: format e_out'" != "`: format c_out'" local why "`why' format"
        if `"`: variable label e_out'"' != `"`: variable label c_out'"' local why "`why' label"
        capture confirm string variable e_out
        if _rc == 0 {
            capture confirm string variable c_out
            if _rc local why "`why' kind"
            else {
                quietly count if e_out != c_out
                if r(N) local why "`why' `r(N)' values"
            }
        }
        else {
            capture confirm numeric variable c_out
            if _rc local why "`why' kind"
            else {
                if `tol' == 0 quietly count if e_out != c_out
                else quietly count if (reldif(e_out, c_out) > `tol' & !missing(e_out) & !missing(c_out)) | (missing(e_out) != missing(c_out))
                if r(N) local why "`why' `r(N)' values"
            }
        }
        local le : value label e_out
        local lc : value label c_out
        if ("`le'" == "") != ("`lc'" == "") local why "`why' value label"
        else if "`le'" != "" {
            capture decode e_out, gen(__de)
            capture decode c_out, gen(__dc)
            capture count if __de != __dc
            if _rc == 0 & r(N) local why "`why' `r(N)' label texts"
            capture drop __de
            capture drop __dc
        }
    }
    local shown : subinstr local 0 `"""' "'", all
    if `"`why'"' == "" test_pass "cegen `pre'`shown'"
    else test_fail "cegen `pre'`shown'" "`why'"
end

* _cegen_data #: the fixture, # observations in id order
capture program drop _cegen_data
program define _cegen_data
    args n
    clear
    set seed 20261126
    set obs `n'
    gen long id = _n
    gen int g = ceil(runiform() * 40)
    gen byte h = mod(_n, 3)
    gen double y = rnormal() * 100
    replace y = . if runiform() < .05
    replace y = .a if runiform() < .01
    gen float yf = y
    gen int k = ceil(runiform() * 6)
    replace k = . if runiform() < .03
    replace k = .b if runiform() < .01
    gen double z = round(runiform() * 10)
    gen str8 s = "s" + string(ceil(runiform() * 12))
    replace s = "" if runiform() < .04
    gen str12 name = word("alpha beta gamma delta", ceil(runiform() * 4)) + " " + word("one two three", h + 1)
    gen double a1 = rnormal()
    gen double a2 = rnormal()
    gen double a3 = rnormal()
    gen float a4 = rnormal()
    replace a1 = . if runiform() < .2
    replace a2 = .b if runiform() < .2
    replace a3 = . if runiform() < .5
    replace a4 = . if runiform() < .7
    gen byte i1 = ceil(runiform() * 5)
    gen byte i2 = ceil(runiform() * 5)
    gen byte i3 = ceil(runiform() * 5)
    replace i2 = . if runiform() < .1
    * one group whose values are all missing
    replace y = . if g == 7
    replace yf = . if g == 7
    label define klab 1 "one" 2 "two" 3 "three"
    label values k klab
end

quietly {
_cegen_data 5000

* ---------------------------------------------------------------- statistics
* Without by, egen takes sums from summarize: equal to rounding error.
foreach f in count mean total sd min max median iqr mad mdev kurt skew pc std {
    _cegen_cmp tol(1e-12) : NEW = `f'(y)
    _cegen_cmp tol(1e-12) : double NEW = `f'(y)
    _cegen_cmp tol(1e-12) : double NEW = `f'(y) if h == 1
    _cegen_cmp tol(1e-12) : double NEW = `f'(y) in 100/3000
    _cegen_cmp tol(1e-12) : double NEW = `f'(y * 2 + 1) if z > 3 in 50/4000
}
_cegen_cmp : NEW = count(s)
_cegen_cmp : NEW = count(s), by(g)
_cegen_cmp : NEW = count(s + "x") if h
_cegen_cmp : double NEW = min(y), missing
_cegen_cmp : double NEW = max(y), missing
_cegen_cmp : double NEW = min(y), missing by(g)
_cegen_cmp : double NEW = max(y), missing by(g)
_cegen_cmp : double NEW = max(y) if h == 2, missing by(g)
_cegen_cmp : double NEW = max(y), by(k)
_cegen_cmp tol(1e-12) : double NEW = total(y), missing
_cegen_cmp tol(1e-12) : double NEW = total(y) if g == 7, missing
_cegen_cmp tol(1e-9) : double NEW = total(y), missing by(g)
_cegen_cmp tol(1e-12) : double NEW = pc(y), prop
_cegen_cmp tol(1e-12) : double NEW = std(y), mean(10) sd(3)
_cegen_cmp : double NEW = std(y), sd(1) std(2)
_cegen_cmp : byte NEW = mean(y)
_cegen_cmp : int NEW = total(z)
_cegen_cmp : str5 NEW = mean(y)
foreach p in 1 5 10 25 33.3 50 66.6 75 90 99 99.9 {
    _cegen_cmp : double NEW = pctile(y), p(`p')
    _cegen_cmp : double NEW = pctile(y), p(`p') by(g)
    _cegen_cmp : double NEW = pctile(z), p(`p') by(g h)
}
_cegen_cmp : double NEW = pctile(y), p(0)
_cegen_cmp : double NEW = pctile(y), p(100)
_cegen_cmp : NEW = median(z), autotype
_cegen_cmp : NEW = median(y), autotype by(g)
_cegen_cmp : NEW = pctile(z), p(30) autotype

* With by on data sorted by the by-variables the values are egen's bit for bit.
sort g id
foreach f in count mean total sd min max median iqr mad mdev kurt skew pc std {
    _cegen_cmp : double NEW = `f'(y), by(g)
    _cegen_cmp : NEW = `f'(yf), by(g)
    _cegen_cmp : double NEW = `f'(y) if h == 1, by(g)
    _cegen_cmp by g : double NEW = `f'(y)
}
_cegen_cmp : double NEW = total(y[_n-1]), by(g)
_cegen_cmp : double NEW = mean(y) if _n <= 5, by(g)
_cegen_cmp by g : double NEW = total(_n)
_cegen_cmp by g (id) : double NEW = mean(y*_N)
_cegen_cmp : NEW = seq() if h == 1, from(1) to(3) by(g)
* Unsorted data: egen sorts first, so its sums run in another order.
sort id
foreach f in count mean total sd min max median iqr mad mdev kurt skew pc std {
    _cegen_cmp tol(1e-9) : double NEW = `f'(y), by(g)
    _cegen_cmp tol(1e-9) : double NEW = `f'(y), by(g h)
    _cegen_cmp tol(1e-9) : double NEW = `f'(y), by(k)
    _cegen_cmp tol(1e-9) : double NEW = `f'(y) if h == 1, by(s)
    _cegen_cmp tol(1e-9) : double NEW = `f'(y) in 200/4500, by(g)
    _cegen_cmp tol(1e-9) : double NEW = `f'(y + z) if h, by(s g)
}

* ---------------------------------------------------------------- rank, mode, seq
foreach o in "" field track {
    _cegen_cmp : NEW = rank(y), `o'
    _cegen_cmp : double NEW = rank(z), `o'
    _cegen_cmp : double NEW = rank(z) if h == 1, `o'
    _cegen_cmp : double NEW = rank(z), `o' by(g)
    _cegen_cmp : double NEW = rank(-z) if h, `o' by(g h)
    _cegen_cmp : double NEW = rank(y) in 10/4000, `o' by(s)
    _cegen_cmp : double NEW = rank(z), `o' by(k)
}
_cegen_cmp : double NEW = rank(id), unique
_cegen_cmp : double NEW = rank(a1), unique by(g)
_cegen_cmp : NEW = rank(y), field track
* unique ranks of tied values: egen breaks ties at random, cegen in order
cegen double u1 = rank(z), unique
cegen double u2 = rank(z), track
sort z id
by z: assert u1 == u2 + _n - 1 if !missing(z)
assert missing(u1) == missing(z)
sort id
test_pass "cegen rank unique: ties in observation order"
drop u1 u2
foreach o in "" minmode maxmode "nummode(1)" "nummode(2)" "nummode(40)" missing "missing minmode" "missing maxmode" {
    _cegen_cmp : NEW = mode(k), `o'
    _cegen_cmp : NEW = mode(z), `o'
    _cegen_cmp : NEW = mode(k), `o' by(g)
    _cegen_cmp : NEW = mode(z) if h == 1, `o' by(g)
    _cegen_cmp : NEW = mode(s), `o'
    _cegen_cmp : NEW = mode(s), `o' by(g)
    _cegen_cmp : NEW = mode(y), `o' by(g)
}
_cegen_cmp : NEW = mode(k), minmode maxmode
_cegen_cmp : NEW = seq()
_cegen_cmp : NEW = seq(), from(5) to(9)
_cegen_cmp : NEW = seq(), from(9) to(5) block(3)
_cegen_cmp : NEW = seq(), by(g)
_cegen_cmp : NEW = seq() in 10/200, from(250) to(700)
_cegen_cmp : NEW = seq(), from(-5) to(40000) block(2)
_cegen_cmp : NEW = seq(), block(0)
_cegen_cmp by g : NEW = seq(), to(4)

* ---------------------------------------------------------------- across variables
foreach f in rowtotal rowmean rowsd rowmin rowmax rowfirst rowlast rowmiss rownonmiss rowmedian {
    _cegen_cmp : NEW = `f'(a1 a2 a3 a4)
    _cegen_cmp : double NEW = `f'(a1 a2 a3 a4)
    _cegen_cmp : double NEW = `f'(a1-a4) if h == 1
    _cegen_cmp : double NEW = `f'(a*) in 5/2000
    _cegen_cmp : double NEW = `f'(a1 i1 a4 i2 y)
}
* Integer types: generate truncates and replace widens, step by step
foreach f in rowtotal rowmax rowmin rowfirst rowlast {
    foreach t in byte int long {
        _cegen_cmp : `t' NEW = `f'(a1 a2 a3 a4)
        _cegen_cmp : `t' NEW = `f'(i1 i2 i3 id)
        _cegen_cmp : `t' NEW = `f'(i1 a1 id y)
        _cegen_cmp : `t' NEW = `f'(i1 i2 i3)
    }
}
_cegen_cmp : NEW = rowtotal(a1 a2 a3 a4), missing
_cegen_cmp : double NEW = rowtotal(a1 a2 a3 a4), missing
_cegen_cmp : byte NEW = rowtotal(a1 a2 a3 a4), missing
_cegen_cmp : int NEW = rowtotal(i1 i2 id y), missing
_cegen_cmp : NEW = rowmiss(a1 s name)
_cegen_cmp : NEW = rownonmiss(a1 s name), strok
_cegen_cmp : NEW = rownonmiss(a1 s name)
_cegen_cmp : NEW = rowsd(a1)
foreach p in 1 10 25 50 60 75 99 {
    _cegen_cmp : double NEW = rowpctile(a1 a2 a3 a4 y z), p(`p')
}
_cegen_cmp : NEW = rowpctile(a1 a2), p(0)
_cegen_cmp : NEW = rowmedian(a1 s)
_cegen_cmp : NEW = anycount(i1 i2 i3), values(1 2)
_cegen_cmp : NEW = anycount(i1 i2 i3), values(1 2 2 5)
_cegen_cmp : NEW = anymatch(i1 i2 i3), values(3)
_cegen_cmp : NEW = anymatch(i1 i2 i3) if h, values(3/5)
_cegen_cmp : NEW = anyvalue(i1), values(2 4)
_cegen_cmp : double NEW = anyvalue(k) if h, values(1/3 6)
_cegen_cmp : NEW = anycount(i1 i2 i3)
_cegen_cmp : NEW = diff(i1 i2 i3)
_cegen_cmp : NEW = diff(i1 i1)
_cegen_cmp : NEW = diff(s name) in 1/1000
_cegen_cmp : NEW = diff(i1)
_cegen_cmp : NEW = rowmean(a1 a2), by(g)
* the names egen kept from before Stata 9
_cegen_cmp : NEW = rsum(a1 a2)
_cegen_cmp : NEW = rmean(a1 a2)
_cegen_cmp : NEW = robs(a1 a2)
_cegen_cmp : NEW = rmiss(a1 a2)
_cegen_cmp : NEW = rmax(a1 a2)
_cegen_cmp : NEW = rmin(a1 a2)
_cegen_cmp : NEW = rsd(a1 a2 a3)
_cegen_cmp : NEW = rfirst(a1 a2)
_cegen_cmp : NEW = rlast(a1 a2)
_cegen_cmp : NEW = neqany(i1 i2), values(1)
_cegen_cmp : NEW = eqany(i1 i2), values(1)
_cegen_cmp : NEW = any(i1), values(1 3)
_cegen_cmp tol(1e-12) : NEW = sum(y)

* ---------------------------------------------------------------- group, tag
_cegen_cmp : NEW = group(g)
_cegen_cmp : NEW = group(g h)
_cegen_cmp : long NEW = group(s g)
_cegen_cmp : NEW = group(k s), missing
_cegen_cmp : NEW = group(k y), missing
_cegen_cmp : NEW = group(k)
_cegen_cmp : NEW = group(g) if h == 1
_cegen_cmp : NEW = group(s) in 100/900
_cegen_cmp : NEW = group(k), label
_cegen_cmp : NEW = group(k s), label
_cegen_cmp : NEW = group(name h), label(NEWL)
_cegen_cmp : NEW = group(name h), label(NEWL, replace truncate(4))
_cegen_cmp : NEW = group(k), lname(NEWL)
_cegen_cmp : NEW = group(k), truncate(3)
_cegen_cmp : NEW = group(g), autotype
_cegen_cmp : NEW = group(id), autotype
_cegen_cmp : byte NEW = group(id)
_cegen_cmp : NEW = group()
_cegen_cmp : NEW = group(y), label
_cegen_cmp : NEW = tag(g)
_cegen_cmp : NEW = tag(g h s)
_cegen_cmp : NEW = tag(k s), missing
_cegen_cmp : NEW = tag(k)
_cegen_cmp : NEW = tag(g) if h == 2
_cegen_cmp : NEW = tag(s) in 1000/1100
_cegen_cmp by g : NEW = tag(g)
sort g h id
_cegen_cmp : NEW = group(g h)
_cegen_cmp : NEW = tag(g h)
sort id

* ---------------------------------------------------------------- cut, fill, ma
_cegen_cmp : NEW = cut(y), at(-300 -100 0 100 300)
_cegen_cmp : NEW = cut(y), at(-300 -100 0 100 300) icodes
_cegen_cmp : NEW = cut(y), at(-300 -100 0 100 300) label
_cegen_cmp : NEW = cut(z), at(0 .7 2.1 5 9.3)
_cegen_cmp : double NEW = cut(z), at(0 .7 2.1 5 9.3)
_cegen_cmp : byte NEW = cut(z), at(0 .7 2.1 5 9.3)
_cegen_cmp : NEW = cut(y), group(4)
_cegen_cmp : NEW = cut(y), group(7) label
_cegen_cmp : NEW = cut(z), group(3)
_cegen_cmp : NEW = cut(z), group(5) icodes
_cegen_cmp : NEW = cut(y) if h == 1, group(5) label
_cegen_cmp : NEW = cut(y) in 1/60, group(10)
_cegen_cmp : NEW = cut(y), group(1)
_cegen_cmp : NEW = cut(y)
_cegen_cmp : NEW = cut(y), at(1 2) group(2)
_cegen_cmp : NEW = cut(y*2), group(2)
forvalues n = 3/40 {
    _cegen_cmp : NEW = cut(id) in 1/`n', group(3)
    _cegen_cmp : NEW = cut(id) in 1/`n', group(4)
}
_cegen_cmp : NEW = fill(1 2)
_cegen_cmp : NEW = fill(10 8 6)
_cegen_cmp : NEW = fill(1 1 2 2)
_cegen_cmp : NEW = fill(0.1 0.2)
_cegen_cmp : double NEW = fill(0.1 0.2)
_cegen_cmp : byte NEW = fill(1 2)
_cegen_cmp : NEW = fill(1 3 5 9 2)
_cegen_cmp : NEW = fill(1)
_cegen_cmp : NEW = ma(z)
_cegen_cmp : NEW = ma(z), t(5)
_cegen_cmp : double NEW = ma(z), t(7) nomiss
_cegen_cmp : NEW = ma(z) in 10/400, t(5)
_cegen_cmp : NEW = ma(z*1.5), nomiss
_cegen_cmp : NEW = ma(y)
_cegen_cmp : NEW = ma(z), t(4)

* ---------------------------------------------------------------- strings
_cegen_cmp : NEW = concat(s name)
_cegen_cmp : NEW = concat(s name), punct(" ")
_cegen_cmp : NEW = concat(s name g), punct(", ")
_cegen_cmp : NEW = concat(g h k)
_cegen_cmp : NEW = concat(g h k), punct(-)
_cegen_cmp : NEW = concat(g k), decode punct(":")
_cegen_cmp : NEW = concat(g k), decode maxlength(2) punct(":")
_cegen_cmp : NEW = concat(y z), punct("|")
_cegen_cmp : NEW = concat(y z), format(%9.2f) punct("|")
_cegen_cmp : NEW = concat(s g) if h == 1, punct("_")
_cegen_cmp : NEW = concat(s id) in 20/300
_cegen_cmp : NEW = concat(id y)
_cegen_cmp : NEW = concat(s), format(%zz)
_cegen_cmp : NEW = ends(name)
_cegen_cmp : NEW = ends(name), head
_cegen_cmp : NEW = ends(name), tail
_cegen_cmp : NEW = ends(name), last
_cegen_cmp : NEW = ends(name), punct(a)
_cegen_cmp : NEW = ends(name), punct(a) tail
_cegen_cmp : NEW = ends(name), punct(a) last
_cegen_cmp : NEW = ends(name), punct(e) trim
_cegen_cmp : NEW = ends(name), punct(e) trim tail
_cegen_cmp : NEW = ends(name) if h == 1, punct("a ") last
_cegen_cmp : NEW = ends(name), head tail
_cegen_cmp : NEW = ends(g)
_cegen_cmp : NEW = ends(s) in 5/50

* ---------------------------------------------------------------- errors, egen's own functions
_cegen_cmp : NEW = nosuchfunction(y)
_cegen_cmp : NEW = mean(y), by(g) nosuchoption
_cegen_cmp : NEW = mtr(1990 y)
_cegen_cmp : NEW = mean(nosuchvar)
_cegen_cmp : g = mean(y)
capture cegen bad = mean(y), threads(-1)
assert _rc == 198
capture confirm variable bad
assert _rc == 111
test_pass "cegen: a refused call creates no variable"

* cegen leaves the order of the data and its sort marker alone
sort g id
cegen double m = mean(y), by(h)
assert "`: sortedby'" == "g id"
sort id
cegen double m2 = median(y), by(g)
assert id == _n
assert "`: sortedby'" == "id"
test_pass "cegen: observation order and sort marker unchanged"
drop m m2

* strL sources the plugin cannot read are egen's
gen strL big = s
replace big = 3000 * "x" in 1
_cegen_cmp : NEW = count(big), by(g)
_cegen_cmp : NEW = group(big)
_cegen_cmp : NEW = concat(big s)
drop big

* An empty dataset
clear
set obs 0
gen double y = .
gen str3 s = ""
cegen m = mean(y)
cegen c = concat(s)
assert _N == 0
confirm float variable m
confirm string variable c
test_pass "cegen: empty dataset"

* ---------------------------------------------------------------- parallel paths
* 250,000 observations run the threaded loops. Results must not depend on
* the number of threads, and must still be egen's.
_cegen_data 250000
foreach spec in "mean(y)" "sd(y)" "median(y)" "std(y)" "rowtotal(a1 a2 a3 a4)" ///
    "rowmedian(a1 a2 a3 a4)" "concat(s name)" "ends(name)" "cut(y), group(7)" "rank(z)" ///
    "tag(g h)" "group(s g)" "group(g h)" "mode(k)" {
    local comma = cond(strpos("`spec'", ","), "", ",")
    _cegen_cmp tol(1e-12) : double NEW = `spec'
    capture drop t1
    capture drop t4
    cegen double t1 = `spec'`comma' threads(1)
    cegen double t4 = `spec'`comma' threads(4)
    capture confirm string variable t1
    if _rc == 0 assert t1 == t4
    else assert t1 == t4
    test_pass "cegen threads(1) and threads(4) identical: `spec'"
}
foreach spec in "mean(y)" "total(y)" "sd(y)" "skew(y)" "median(y)" "pctile(y), p(10)" ///
    "iqr(y)" "mad(y)" "std(y)" "pc(y)" "min(y)" "count(y)" "rank(y)" "rank(z), field" ///
    "mode(k), minmode" "seq(), to(7)" {
    foreach groups in "g" "g h" "k" "s" {
        capture drop t1
        capture drop t4
        local comma = cond(strpos("`spec'", ","), "", ",")
        cegen double t1 = `spec'`comma' by(`groups') threads(1)
        cegen double t4 = `spec'`comma' by(`groups') threads(4)
        assert t1 == t4
        test_pass "cegen threads(1) and threads(4) identical: `spec' by `groups'"
    }
    _cegen_cmp tol(1e-9) : double NEW = `spec'`comma' by(g)
    _cegen_cmp tol(1e-9) : double NEW = `spec'`comma' by(s h)
}
sort g id
foreach spec in "mean(y)" "total(y)" "sd(y)" "skew(y)" "kurt(y)" "mdev(y)" "median(y)" ///
    "pctile(y), p(10)" "iqr(y)" "mad(y)" "std(y)" "pc(y)" "rank(y)" "mode(k), minmode" {
    local comma = cond(strpos("`spec'", ","), "", ",")
    _cegen_cmp : double NEW = `spec'`comma' by(g)
}
}
print_summary "cegen"
global CTOOLS_COMPONENT_COMPLETE "cegen"
    global CTOOLS_CASE_COMPLETE "cegen"
    exit
}

if "`__case'" == "cegen_extra" {
* More comparisons of cegen with egen: expressions as arguments, if with _n
* inside by-groups, if and in with by, string keys (unicode, quotes, empty
* values, strL, str2045), extended missing codes, extreme magnitudes,
* explicit storage types and their overflow, notes, error parity with the
* data left as it was, many groups, tiny and empty samples, abbreviations,
* _all, egen's version control, and results that do not depend on the
* order of the observations.
do "validation/support/validate_setup.do"

* _cegen_xcmp [by varlist] [tol(#)] [keeplab] : <egen arguments, NEW for
* the new variable and NEWL for a value label it names>
* As _cegen_cmp in the cegen case, and also: the sort marker, _N and the
* number of variables after cegen; on an error, no new variable and the
* data unchanged; notes; the number of value-label entries. keeplab leaves
* existing value labels e_lab, c_lab, e_out and c_out in place.
capture program drop _cegen_xcmp
program define _cegen_xcmp
    gettoken head 0 : 0, parse(":")
    if `"`head'"' == ":" local head ""
    else gettoken colon 0 : 0, parse(":")
    local tol 0
    local keeplab 0
    local pre ""
    foreach w of local head {
        if regexm("`w'", "^tol\((.*)\)$") local tol = regexs(1)
        else if "`w'" == "keeplab" local keeplab 1
        else local pre `pre' `w'
    }
    if "`pre'" != "" local pre "`pre':"
    local a : subinstr local 0 "NEWL" "e_lab", all
    local b : subinstr local 0 "NEWL" "c_lab", all
    local a : subinstr local a "NEW" "e_out", all
    local b : subinstr local b "NEW" "c_out", all
    foreach v in e_out c_out {
        capture drop `v'
        if !`keeplab' capture label drop `v'
    }
    if !`keeplab' {
        capture label drop e_lab
        capture label drop c_lab
    }
    capture `pre' egen `a'
    local rc_e = _rc
    quietly datasignature
    local sig1 "`r(datasignature)'"
    local sort1 : sortedby
    local n1 = _N
    local k1 = c(k)
    capture `pre' cegen `b'
    local rc_c = _rc
    local why ""
    if "`: sortedby'" != "`sort1'" local why "sortedby `sort1' to `: sortedby'"
    if _N != `n1' local why "`why' _N"
    if `rc_e' != `rc_c' local why "`why' rc egen=`rc_e' cegen=`rc_c'"
    else if `rc_e' {
        if c(k) != `k1' local why "`why' variables left behind"
        quietly datasignature
        if "`r(datasignature)'" != "`sig1'" local why "`why' data changed"
    }
    else {
        if c(k) != `k1' + 1 local why "`why' `=c(k) - `k1'' variables added"
        if "`: type e_out'" != "`: type c_out'" local why "`why' type `: type e_out'/`: type c_out'"
        if "`: format e_out'" != "`: format c_out'" local why "`why' format `: format e_out'/`: format c_out'"
        if `"`: variable label e_out'"' != `"`: variable label c_out'"' local why "`why' label"
        forvalues j = 0/2 {
            if `"`: char e_out[note`j']'"' != `"`: char c_out[note`j']'"' local why "`why' note`j'"
        }
        capture confirm string variable e_out
        if _rc == 0 {
            capture confirm string variable c_out
            if _rc local why "`why' kind"
            else {
                quietly count if e_out != c_out
                if r(N) local why "`why' `r(N)' values"
            }
        }
        else {
            capture confirm numeric variable c_out
            if _rc local why "`why' kind"
            else {
                if `tol' == 0 quietly count if e_out != c_out
                else quietly count if (reldif(e_out, c_out) > `tol' & !missing(e_out) & !missing(c_out)) | (missing(e_out) != missing(c_out)) | (missing(e_out) & e_out != c_out)
                if r(N) local why "`why' `r(N)' values"
            }
        }
        local le : value label e_out
        local lc : value label c_out
        if ("`le'" == "") != ("`lc'" == "") local why "`why' value label"
        else if "`le'" != "" {
            capture label list `le'
            local ke = r(k)
            capture label list `lc'
            if r(k) != `ke' local why "`why' label entries `ke'/`r(k)'"
            capture drop __de
            capture drop __dc
            capture decode e_out, gen(__de)
            capture decode c_out, gen(__dc)
            capture count if __de != __dc
            if _rc == 0 & r(N) local why "`why' `r(N)' label texts"
            capture drop __de
            capture drop __dc
        }
    }
    local shown : subinstr local 0 `"""' "'", all
    if `"`why'"' == "" test_pass "cegen_extra `pre'`shown'"
    else test_fail "cegen_extra `pre'`shown'" "`why'"
end

* _cegen_xall "fcn(args)[, opts]": egen and cegen with _all or * in the
* arguments, each run while the other's result does not exist
capture program drop _cegen_xall
program define _cegen_xall
    args spec
    capture drop e_out
    capture drop c_out
    tempfile ef
    local k0 = c(k)
    capture egen e_out = `spec'
    local rc_e = _rc
    if `rc_e' == 0 {
        preserve
        keep e_out
        quietly save `ef'
        restore
        drop e_out
    }
    capture cegen c_out = `spec'
    local rc_c = _rc
    local why ""
    if `rc_e' != `rc_c' local why "rc egen=`rc_e' cegen=`rc_c'"
    else if `rc_e' {
        if c(k) != `k0' local why "variables left behind"
    }
    else {
        quietly merge 1:1 _n using `ef', nogenerate
        if "`: type e_out'" != "`: type c_out'" local why "type `: type e_out'/`: type c_out'"
        quietly count if e_out != c_out
        if r(N) local why "`why' `r(N)' values"
    }
    capture drop e_out
    capture drop c_out
    if "`why'" == "" test_pass "cegen_extra `spec'"
    else test_fail "cegen_extra `spec'" "`why'"
end

* _cegen_xdata # seed: the fixture of this case
capture program drop _cegen_xdata
program define _cegen_xdata
    args n seed
    clear
    set seed `seed'
    set obs `n'
    gen long id = _n
    gen int g = ceil(runiform() * 40)
    gen byte h = mod(_n, 3)
    gen double y = rnormal() * 100
    replace y = . if runiform() < .05
    replace y = .a if runiform() < .01
    gen float yf = y
    gen double z = round(runiform() * 10)
    gen byte kx = ceil(runiform() * 6)
    foreach c in a b c d e f g h i j k l m n o p q r s t u v w x y z {
        replace kx = .`c' if runiform() < .003
    }
    replace kx = . if runiform() < .02
    label define kxl 1 "uno" 2 "dos" 6 "seis" .a "falta", replace
    label values kx kxl
    gen str10 s = "s" + string(ceil(runiform() * 15))
    replace s = "" if runiform() < .1
    gen str24 su = word("é ü ñ 東京 Ωmega naïve", ceil(runiform() * 6)) + " " + word("à ß ç", ceil(runiform() * 3))
    replace su = "" if runiform() < .05
    gen str12 sq = "q" + char(34) + string(ceil(runiform() * 3))
    replace sq = char(96) + "t" + char(39) + string(ceil(runiform() * 2)) if runiform() < .3
    gen strL sl = s
    replace sl = sl + " L" if h == 1
    gen str12 name = word("alpha beta gamma", ceil(runiform() * 3)) + " " + word("one two", ceil(runiform() * 2))
    gen double big = rnormal() * 1e306
    gen double tiny = rnormal() * 1e-300
    gen double cst = 5
    gen double shift = 1e9 + rnormal() * 1e-3
    gen byte bl = -127 + floor(runiform() * 228)
    gen int il = -32767 + floor(runiform() * 65508)
    gen long ll = -2147483647 + floor(runiform() * 4294967268)
    gen double bigint = cond(runiform() < .5, 1, -1) * (12345678 + floor(runiform() * 100))
    gen double pm = cond(mod(_n, 2), 1.5, -1.5)
    gen long pair = ceil(_n / 2)
    gen long key = ceil(runiform() * max(1, `n' / 2))
    gen double a1 = rnormal()
    gen double a2 = rnormal()
    gen float a3 = rnormal()
    replace a1 = . if runiform() < .2
    replace a2 = .c if runiform() < .2
    gen byte i1 = ceil(runiform() * 5)
    gen byte i2 = ceil(runiform() * 5)
    gen byte i3 = ceil(runiform() * 5)
    replace i2 = . if runiform() < .1
    gen double yvalue = y
    gen int grp = g
    gen byte a_very_long_variable_name_numb_1 = mod(_n, 2)
    gen byte a_very_long_variable_name_numb_2 = mod(_n, 3)
    gen byte a_very_long_variable_name_numb_3 = mod(_n, 5)
end

quietly {
_cegen_xdata 5000 20261127

* ---------------------------------------------------------------- expressions
* On data sorted by the by-variable the sums run in egen's order
sort g id
foreach f in count mean total sd min max median iqr mad mdev kurt skew pc std {
    _cegen_xcmp : double NEW = `f'(y*2 + z), by(g)
}
* Unsorted, by a unicode string key with empty values, if and in
sort id
foreach f in count mean total sd min max median iqr mad mdev kurt skew pc std {
    _cegen_xcmp tol(1e-9) : double NEW = `f'(abs(y) - z/3) if h in 50/4900, by(su)
}
_cegen_xcmp : double NEW = pctile(y^2 - z), p(17) by(sq)
_cegen_xcmp : NEW = count(cond(h, y, .)), by(s)
_cegen_xcmp : NEW = rank( y + z ), field
_cegen_xcmp : NEW = rank(y + z) if h, track by(g)
_cegen_xcmp : NEW = std( y / 2 ), mean(1) sd(2)
_cegen_xcmp tol(1e-12) : NEW = std((y)), by(g)
_cegen_xcmp : double NEW = rank(-yf), unique

* if with _n is evaluated within each group (sorted by the group)
sort g id
foreach f in count mean total sd min max median pctile iqr mad mdev kurt skew pc std rank {
    _cegen_xcmp : double NEW = `f'(y) if _n > 3 & _n < _N, by(g)
}
_cegen_xcmp : NEW = mode(kx) if _n <= 20, maxmode by(g)
_cegen_xcmp : NEW = seq() if _n > 2, by(g)
_cegen_xcmp by g : double NEW = total(y * _n) if mod(_n, 2)
_cegen_xcmp : double NEW = mean(y[_n+1] - y) in 10/4900, by(g)
_cegen_xcmp : double NEW = max(_n) if _n < 30 in 1/4000, by(g)

* ---------------------------------------------------------------- if and in with by
sort id
_cegen_xcmp tol(1e-9) : double NEW = mean(y) if h in 100/4000, by(s)
_cegen_xcmp : NEW = rank(y) if !h in 1/3000, track by(su s)
_cegen_xcmp : NEW = mode(z) if h in 1/4000, nummode(2) by(s)
_cegen_xcmp : NEW = count(y), by(sl)
_cegen_xcmp tol(1e-9) : double NEW = mean(y), by(sl kx)
_cegen_xcmp : double NEW = median(y), by(kx)
sort s id
_cegen_xcmp : double NEW = sd(y) if h in 100/4000, by(s)
_cegen_xcmp by s : double NEW = median(y) if h in 100/4000
_cegen_xcmp by s : NEW = seq() if h in 30/4000, block(2)
sort kx id
_cegen_xcmp : double NEW = mean(y), by(kx)
_cegen_xcmp by kx : double NEW = sd(y) if h
sort id
_cegen_xcmp by g : NEW = mean(y)

* ---------------------------------------------------------------- strings
_cegen_xcmp : NEW = concat(su s sq), punct(" | ")
_cegen_xcmp : NEW = concat(sq su)
_cegen_xcmp : NEW = concat(bigint il ll bl kx)
_cegen_xcmp : NEW = concat(yf z), punct(;)
_cegen_xcmp : NEW = concat(kx g), decode punct(/)
_cegen_xcmp : NEW = concat(sl s)
_cegen_xcmp : str3 NEW = concat(s name)
_cegen_xcmp : strL NEW = concat(s name)
_cegen_xcmp : double NEW = concat(s name)
_cegen_xcmp : NEW = ends(su)
_cegen_xcmp : NEW = ends(su), tail
_cegen_xcmp : NEW = ends(su), punct("ü") last
_cegen_xcmp : NEW = ends(sq), p(t) tr tail
_cegen_xcmp : str2 NEW = ends(name), last
_cegen_xcmp : NEW = ends(sl)
_cegen_xcmp : NEW = group(s)
_cegen_xcmp : NEW = group(s), missing
_cegen_xcmp : NEW = group(s su), missing label
_cegen_xcmp : NEW = group(su), label truncate(2)
_cegen_xcmp : NEW = group(sq g), label
_cegen_xcmp : NEW = group(sl h), label
_cegen_xcmp : NEW = group(kx), missing label
_cegen_xcmp : NEW = tag(s)
_cegen_xcmp : NEW = tag(s su), missing
_cegen_xcmp : NEW = tag(sl kx), missing
_cegen_xcmp : NEW = tag(kx)
_cegen_xcmp : NEW = mode(su), by(g) minmode
_cegen_xcmp : NEW = mode(sl), missing maxmode
_cegen_xcmp : NEW = mode(kx), missing nummode(3)
_cegen_xcmp : int NEW = mode(s)
_cegen_xcmp : str3 NEW = mode(kx)
_cegen_xcmp : NEW = rank(s)
_cegen_xcmp : NEW = mean(s)
_cegen_xcmp : NEW = mean(s + "1")
_cegen_xcmp : NEW = rowfirst(s su)
_cegen_xcmp : NEW = rowlast(s su sq)
_cegen_xcmp : str2 NEW = rowfirst(s name)
_cegen_xcmp : strL NEW = rowlast(s su)
_cegen_xcmp : NEW = rowfirst(s y)
_cegen_xcmp : NEW = rowmiss(s su sl)
_cegen_xcmp : NEW = rownonmiss(s su sl), strok
_cegen_xcmp : NEW = rownonmiss(s su)
_cegen_xcmp : NEW = rowtotal(s y)
_cegen_xcmp : NEW = diff(s su)
_cegen_xcmp : NEW = diff(kx i1)

* ---------------------------------------------------------------- missing option, missing codes
_cegen_xcmp : NEW = rowtotal(y kx), missing
_cegen_xcmp : NEW = rowtotal(y kx) if h, m
_cegen_xcmp tol(1e-9) : double NEW = total(y) if g == 7, missing by(h)
_cegen_xcmp : NEW = rowmax(kx a2)
_cegen_xcmp : NEW = rowmin(kx a2) in 1/2000
_cegen_xcmp : NEW = anyvalue(kx), values(1/3)
_cegen_xcmp : NEW = anymatch(kx i1), values(-1 0 2)
_cegen_xcmp : NEW = cut(kx), at(0 2 4 7)
_cegen_xcmp : NEW = cut(kx), group(3) label

* ---------------------------------------------------------------- extreme magnitudes
foreach f in mean total sd min max median skew kurt mdev {
    _cegen_xcmp tol(1e-12) : double NEW = `f'(big)
    _cegen_xcmp tol(1e-12) : double NEW = `f'(tiny)
}
_cegen_xcmp tol(1e-12) : double NEW = sd(shift)
sort g id
foreach f in mean total sd {
    if "`f'" != "sd" _cegen_xcmp : double NEW = `f'(big), by(g)
    _cegen_xcmp : double NEW = `f'(shift), by(g)
}
* sd() of values near 1e306 by groups (a documented difference): the
* squares overflow; egen's sum() skips them as missing and gives 0, cegen
* gives missing
capture drop c_out
cegen double c_out = sd(big), by(g)
capture assert missing(c_out)
if _rc == 0 test_pass "cegen_extra double NEW = sd(big), by(g): missing, as documented"
else test_fail "cegen_extra double NEW = sd(big), by(g): missing, as documented" "nonmissing values"
drop c_out
sort id
_cegen_xcmp : NEW = rowtotal(big big big)
_cegen_xcmp : double NEW = rowmean(big big)
_cegen_xcmp : double NEW = rowsd(tiny tiny y)
_cegen_xcmp : NEW = mean(ll)
_cegen_xcmp : long NEW = max(ll)
_cegen_xcmp : NEW = rowtotal(bl il ll)
_cegen_xcmp : long NEW = rowtotal(ll ll)
_cegen_xcmp : double NEW = cut(big), at(-1e307 0 1e307)
_cegen_xcmp : NEW = pc(pm), by(pair)
_cegen_xcmp : NEW = kurt(cst), by(g)
_cegen_xcmp : NEW = std(cst)
_cegen_xcmp : NEW = skew(z) if z == 3, by(g)

* ---------------------------------------------------------------- explicit types and overflow
_cegen_xcmp : byte NEW = count(y)
_cegen_xcmp : int NEW = count(y), by(h)
_cegen_xcmp : byte NEW = max(bl)
_cegen_xcmp : byte NEW = max(il)
_cegen_xcmp : int NEW = mean(y), by(g)
_cegen_xcmp : long NEW = total(big)
_cegen_xcmp : byte NEW = rank(y)
_cegen_xcmp : int NEW = rank(y), field
_cegen_xcmp : byte NEW = seq()
_cegen_xcmp : int NEW = seq(), from(32700)
_cegen_xcmp : byte NEW = tag(g)
_cegen_xcmp : double NEW = tag(g)
_cegen_xcmp : int NEW = group(id)
_cegen_xcmp : float NEW = group(id)
_cegen_xcmp : byte NEW = anycount(il bl), values(100)
_cegen_xcmp : int NEW = fill(0.5 1)
_cegen_xcmp : long NEW = fill(2147483000 2147483300)
_cegen_xcmp : byte NEW = cut(il), group(5)
_cegen_xcmp : byte NEW = pctile(il), p(90)
_cegen_xcmp : int NEW = mode(il), minmode
_cegen_xcmp : byte NEW = ma(il), t(5)
_cegen_xcmp : bogus NEW = mean(y)

* ---------------------------------------------------------------- errors: data left as it was
_cegen_xcmp : y = mean(z)
_cegen_xcmp : double y = mean(z), by(g)
sort g id
_cegen_xcmp by g : id = seq()
sort id
_cegen_xcmp by g : NEW = mean(y)
_cegen_xcmp : NEW = tag(g), by(h)
_cegen_xcmp : NEW = group(g), by(h)
_cegen_xcmp : NEW = rowtotal(y z), by(g)
_cegen_xcmp : NEW = cut(y), group(3) by(g)
_cegen_xcmp : NEW = concat(s su), by(g)
_cegen_xcmp : NEW = fill(1 2), by(g)
_cegen_xcmp : NEW = fill(1 2) in 1/10
_cegen_xcmp : NEW = mean(y), by(nosuch)
_cegen_xcmp : NEW = pctile(y), p(101)
_cegen_xcmp : NEW = cut(y), at(3 1)
_cegen_xcmp : NEW = cut(y), group(2.5)
* egen (pctile) limits group() by _N + 1, not by the size of the sample
_cegen_xcmp : NEW = cut(y) in 1/1, group(3)
_cegen_xcmp : NEW = cut(y) in 1/2, group(5)
_cegen_xcmp : NEW = cut(y) if id <= 3, group(9)
_cegen_xcmp : NEW = ma(z) if h
_cegen_xcmp : NEW = ma(z), t(2)
_cegen_xcmp : NEW = std(y), sd(-1)
_cegen_xcmp : NEW = rank(y), field track
_cegen_xcmp : NEW = mean(y) in 10/5
_cegen_xcmp : NEW = mean(y) in 1/6000
_cegen_xcmp : NEW = group(kx), lname(NEWL) label(NEWL)
_cegen_xcmp : NEW = mean(y y)
_cegen_xcmp : NEW = mean()
_cegen_xcmp : NEW = rowtotal()
_cegen_xcmp : NEW = mean y
sort g id
_cegen_xcmp by g : NEW = mean(y), by(h)
sort id
* value labels that already exist
label define e_lab 1 "old", replace
label define c_lab 1 "old", replace
_cegen_xcmp keeplab : NEW = group(s), label(NEWL)
_cegen_xcmp keeplab : NEW = group(s), label(NEWL, replace)
capture label drop e_out
capture label drop c_out
label define e_out 1 "old"
label define c_out 1 "old"
_cegen_xcmp keeplab : NEW = group(s), label
_cegen_xcmp keeplab : NEW = cut(y), group(3) label
capture label drop e_lab
capture label drop c_lab
capture label drop e_out
capture label drop c_out

* ---------------------------------------------------------------- notes, long labels
_cegen_xcmp : NEW = tag(a_very_long_variable_name_numb_1 a_very_long_variable_name_numb_2 a_very_long_variable_name_numb_3)
_cegen_xcmp : NEW = group(a_very_long_variable_name_numb_1 a_very_long_variable_name_numb_2 a_very_long_variable_name_numb_3)
_cegen_xcmp : NEW = anycount(a_very_long_variable_name_numb_1 a_very_long_variable_name_numb_2 a_very_long_variable_name_numb_3), values(1)
_cegen_xcmp : NEW = anyvalue(a_very_long_variable_name_numb_3), values(0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25)

* ---------------------------------------------------------------- abbreviations
_cegen_xcmp tol(1e-9) : NEW = mean(yval), by(gr)
_cegen_xcmp : NEW = mode(kx), minm
_cegen_xcmp : NEW = mode(z), n(2)
_cegen_xcmp : NEW = rank(y), f
_cegen_xcmp : NEW = rank(y), t by(g)
_cegen_xcmp : NEW = seq(), b(3) f(2) t(9)
_cegen_xcmp : NEW = cut(y), g(4) ic
_cegen_xcmp : NEW = ma(z), t(5) nom
_cegen_xcmp : NEW = rownonmiss(s y), s
_cegen_xcmp : NEW = anycount(i*), v(1 2)
_cegen_xcmp : NEW = concat(s g), p(-) d maxl(3) f(%3.0f)
_cegen_xcmp : NEW = group(s g), l lname(NEWL) t(3)
_cegen_xcmp : NEW = rowtotal(i1-i3), m
_cegen_xcmp : NEW = total(y), m by(h)
_cegen_xcmp : NEW = max(y), miss by(h)

* ---------------------------------------------------------------- _all and *
preserve
keep id g h s y kx
_cegen_xall "rowmiss(_all)"
_cegen_xall "rownonmiss(*), strok"
_cegen_xall "concat(_all), punct(-)"
_cegen_xall "rowmax(*)"
restore

* ---------------------------------------------------------------- version control
_cegen_xcmp : NEW = group(name h), label truncate(3)
version 16: _cegen_xcmp : NEW = group(name h), label
version 16: _cegen_xcmp : NEW = group(su s), label
version 16.1: _cegen_xcmp : byte NEW = group(id)
version 16: _cegen_xcmp : NEW = concat(g kx), decode

* ---------------------------------------------------------------- verbose and threads change nothing
foreach spec in "mean(y), by(su)" "median(y), by(sl)" "group(su s), missing" "concat(su sq)" "rank(y), by(s) field" {
    capture drop v1
    capture drop v2
    capture drop v3
    local comma = cond(strpos("`spec'", ","), "", ",")
    cegen v1 = `spec'
    cegen v2 = `spec'`comma' verbose threads(3)
    cegen v3 = `spec'`comma' threads(1)
    capture assert v1 == v2 & v1 == v3
    if _rc == 0 test_pass "cegen_extra verbose threads(): `spec'"
    else test_fail "cegen_extra verbose threads(): `spec'" "results differ"
    drop v1 v2 v3
}
* verbose prints what cegen prints (the missing values generated) and then
* one standard timing breakdown, and changes nothing else
do "validation/support/timing_layout.do"
foreach spec in "mean(y), by(su)" "max(y) if y > 0" "group(su s), missing" "concat(su sq)" ///
    "rank(y), by(s) field" {
    local comma = cond(strpos("`spec'", ","), "", ",")
    noisily _ct_timing_layout "cegen_extra verbose layout: `spec'" cegen . "c s threads" ///
        `"cegen v1 = `spec'"' `"cegen v1 = `spec'`comma' verbose"'
}

* ---------------------------------------------------------------- long strings
_cegen_xdata 300 20261131
gen str2045 lw = s + 1990 * "w" + string(h)
gen strL lb = lw + lw
_cegen_xcmp : NEW = concat(lw s)
_cegen_xcmp : NEW = concat(lw), punct(x)
_cegen_xcmp : NEW = group(lw h), label
version 16: _cegen_xcmp : NEW = group(lw h), label
_cegen_xcmp : NEW = ends(lw), punct(w) tail
_cegen_xcmp : NEW = tag(lw)
_cegen_xcmp : NEW = mode(lw), maxmode
_cegen_xcmp : NEW = rownonmiss(lw s), strok
_cegen_xcmp tol(1e-12) : double NEW = mean(y), by(lw)
_cegen_xcmp : NEW = group(lb)
_cegen_xcmp : NEW = count(y), by(lb)
drop lw lb

* ---------------------------------------------------------------- samples with no observations
foreach spec in "mean(y)" "total(y), missing" "count(y)" "median(y)" "rank(y)" "mode(z)" ///
    "group(g)" "tag(g)" "seq()" "concat(s)" "rowtotal(a1 a2)" "cut(y), group(3)" "std(y)" ///
    "max(y), by(g)" "pctile(y), by(g)" "anymatch(i1), values(1)" "ends(name)" "sd(y), by(s)" {
    gettoken fn opts : spec, parse(",")
    _cegen_xcmp : NEW = `fn' if h == 99 `opts'
}

* ---------------------------------------------------------------- one and two observations
foreach n in 1 2 {
    _cegen_xdata `n' 2026113`n'
    foreach spec in "mean(y)" "sd(y)" "median(y)" "kurt(y)" "rank(y)" "std(y)" "pc(y)" ///
        "mode(z)" "group(s)" "tag(s)" "seq()" "concat(s su)" "ends(name)" "rowsd(a1 a2)" ///
        "cut(id), group(2)" "ma(z)" "fill(1 2)" "mean(y), by(g)" "iqr(y), by(s)" "group(s), label" {
        _cegen_xcmp : NEW = `spec'
    }
}
clear
set obs 0
gen double y = .
gen int g = .
gen str3 s = ""
_cegen_xcmp : NEW = group(s g), label
* egen itself stops with r(111) on an empty dataset with by(); cegen
* creates the empty variable, as it does without by
foreach spec in "mean(y), by(g)" "rank(y), by(s)" "median(y), by(g s)" {
    capture drop c_out
    capture cegen c_out = `spec'
    local rc = _rc
    capture confirm float variable c_out
    if `rc' == 0 & _rc == 0 & _N == 0 test_pass "cegen_extra empty dataset: `spec'"
    else test_fail "cegen_extra empty dataset: `spec'" "rc `rc'"
}
capture drop c_out

* ---------------------------------------------------------------- many groups
_cegen_xdata 120000 20261128
_cegen_xcmp : NEW = group(key)
_cegen_xcmp : NEW = group(key), label
_cegen_xcmp : int NEW = group(key)
_cegen_xcmp : NEW = tag(key s)
_cegen_xcmp : double NEW = median(y), by(key)
_cegen_xcmp : double NEW = rank(y), by(key)
_cegen_xcmp tol(1e-12) : double NEW = mean(y), by(key)
_cegen_xcmp : double NEW = sd(y), by(id)
_cegen_xcmp : NEW = mode(z), by(key) maxmode
_cegen_xcmp : NEW = count(y), by(key su)
_cegen_xcmp : NEW = group(su key s), missing
_cegen_xcmp : NEW = concat(key s), punct(_)
_cegen_xcmp : int NEW = rank(id)
_cegen_xcmp : NEW = seq(), by(key)
_cegen_xcmp : NEW = cut(y), group(50) label

* ---------------------------------------------------------------- order of the observations
* Order statistics, groups and counts do not depend on it
set seed 20261201
foreach spec in "median(y), by(key)" "rank(y), field by(key)" "pctile(y), p(10) by(g)" ///
    "group(s key)" "count(y), by(su)" "min(y), by(s g)" "mode(z), minmode by(key)" ///
    "iqr(y), by(g h)" "rowmedian(a1 a2 a3)" "cut(y), group(9)" "mad(y), by(sl)" {
    capture drop o1
    capture drop o2
    capture drop u
    sort id
    cegen double o1 = `spec'
    gen double u = runiform()
    sort u
    cegen double o2 = `spec'
    sort id
    capture assert o1 == o2
    if _rc == 0 test_pass "cegen_extra order of observations: `spec'"
    else test_fail "cegen_extra order of observations: `spec'" "results differ"
    drop o1 o2 u
}
}
print_summary "cegen_extra"
global CTOOLS_COMPONENT_COMPLETE "cegen_extra"
    global CTOOLS_CASE_COMPLETE "cegen_extra"
    exit
}

if "`__case'" == "cegen_runs" {
* The rows of each by-group come from a counting sort of the group numbers,
* shared by the threads on large samples: every function that needs a
* group's rows together gives what the serial sort (threads(1)) gives
capture do "validation/support/validate_setup.do"
if _rc do "validate_setup.do"
quietly {
    clear
    set seed 20261127
    set obs 400000
    gen long g = floor(runiform() * 700)
    gen long f = floor(runiform() * 5000)
    gen double y = round(rnormal() * 10, .5)
    replace y = . if runiform() < .03
    replace y = .a if runiform() < .01
    gen byte cat = floor(runiform() * 5)
    foreach by in g f "g cat" {
        foreach fn in "median(y)" "pctile(y), p(90)" "iqr(y)" "mad(y)" "rank(y)" ///
            "rank(y), unique" "mode(cat), maxmode" {
            local opt = cond(strpos("`fn'", ","), "", ",")
            cegen double s1 = `fn'`opt' by(`by') threads(1)
            cegen double s2 = `fn'`opt' by(`by')
            capture assert s1 == s2
            if _rc test_fail "cegen_runs `fn' by(`by')" "threads change the result"
            else test_pass "cegen_runs `fn' by(`by')"
            drop s1 s2
        }
    }
}
print_summary "cegen_runs"
global CTOOLS_COMPONENT_COMPLETE "cegen_runs"
    global CTOOLS_CASE_COMPLETE "cegen_runs"
    exit
}

if "`__case'" == "cegen_xtile" {
* xtile() against its references: egenmore's egen xtile() (_gxtile.ado 2.1,
* SSC egenmore) for every option, with and without by-groups, the by
* prefix, if and in, storage types, weights and errors; Stata's xtile
* command looped over the groups (nquantiles, altdef, weights, cutpoints);
* and pctile() with altdef or weights() against _pctile within each group.
* Ties at the cut points, missing values, groups of 0 to 2 observations,
* string and numeric keys with missing values, byte/int/float sources.
capture do "validation/support/validate_setup.do"
if _rc do "validate_setup.do"
capture findfile _gxtile.ado
if _rc {
    di as error "cegen_xtile: egenmore's _gxtile.ado is not installed:"
    di as error "    ssc install egenmore"
    exit 601
}

* _cegen_tcmp [by varlist] : <egen arguments, NEW for the new variable>
* the return code, and on success the values, storage type, display format
* and variable label
capture program drop _cegen_tcmp
program define _cegen_tcmp
    gettoken head 0 : 0, parse(":")
    if `"`head'"' == ":" local head ""
    else gettoken colon 0 : 0, parse(":")
    if "`head'" != "" local head "`head':"
    local a : subinstr local 0 "NEW" "e_out", all
    local b : subinstr local 0 "NEW" "c_out", all
    capture drop e_out
    capture drop c_out
    capture `head' egen `a'
    local rc_e = _rc
    capture `head' cegen `b'
    local rc_c = _rc
    local why ""
    if `rc_e' != `rc_c' local why "rc egen=`rc_e' cegen=`rc_c'"
    else if `rc_e' == 0 {
        if "`: type e_out'" != "`: type c_out'" local why "`why' type `: type e_out'/`: type c_out'"
        if "`: format e_out'" != "`: format c_out'" local why "`why' format"
        if `"`: variable label e_out'"' != `"`: variable label c_out'"' local why "`why' label"
        quietly count if e_out != c_out
        if r(N) local why "`why' `r(N)' values"
    }
    local shown : subinstr local 0 `"""' "'", all
    if `"`why'"' == "" test_pass "cegen_xtile `head'`shown'"
    else test_fail "cegen_xtile `head'`shown'" "`why'"
    capture drop e_out
    capture drop c_out
end

* _cegen_tloop newvar src by "weight" "options": Stata's xtile within each
* group of by, the categories in double newvar; .z in the groups where
* xtile refuses (no observations, more quantiles than observations + 1)
capture program drop _cegen_tloop
program define _cegen_tloop
    args new src by wt opts
    quietly generate double `new' = .
    quietly levelsof `by', local(levels)
    tempvar t
    foreach l of local levels {
        capture drop `t'
        capture xtile `t' = `src' `wt' if `by' == `l', `opts'
        if _rc == 0 quietly replace `new' = `t' if `by' == `l'
        else quietly replace `new' = .z if `by' == `l'
    }
end

quietly {
    clear
    set seed 20261127
    set obs 4000
    gen long id = _n
    * 60 groups, then groups of 1 and 2 observations, and a group whose
    * values are all missing
    gen int g = ceil(runiform() * 60)
    replace g = 100 + _n in 1/30
    replace g = 200 + ceil(_n / 2) in 31/60
    replace g = 300 in 61/70
    gen byte h = mod(_n, 3)
    gen double y = round(rnormal() * 20) / 4
    replace y = . if runiform() < .06
    replace y = .a if runiform() < .01
    replace y = . if g == 300
    gen float yf = rnormal() * 10
    replace yf = . if runiform() < .05
    gen byte yb = floor(runiform() * 6)
    replace yb = .b if runiform() < .03
    gen int yi = floor(runiform() * 400) - 200
    gen str6 s = "k" + string(mod(g, 13))
    replace s = "" if mod(g, 13) == 4
    gen gm = g
    replace gm = . if mod(id, 17) == 0
    replace gm = .c if mod(id, 23) == 0
    gen double wi = ceil(runiform() * 4)
    gen double wt = 0.1 * ceil(runiform() * 7)
    gen float wf = runiform()
    gen double w0 = cond(runiform() < .25, 0, ceil(runiform() * 3))
    replace w0 = . if runiform() < .05
    * group 7's weights are zero or missing
    replace w0 = cond(mod(id, 2), 0, .) if g == 7

    * ------------------------------------------------------------ egenmore
    foreach o in "" "nq(2)" "nq(3)" "nq(4)" "nq(10)" "nq(150)" "p(50)" "p(10 50 90)" ///
        "p(33.3 66.6)" "p(25 25 50)" "p(10(10)90)" "p(1 99)" "p(12.5(25)87.5)" ///
        "altdef" "nq(4) altdef" "p(33.3 66.6) altdef" "nq(5) w(wi)" "p(20 50) w(wt)" ///
        "nq(4) w(wf)" "nq(3) w(w0)" "p(10 90) w(w0)" {
        local c = cond(`"`o'"' != "", ",", "")
        _cegen_tcmp : NEW = xtile(y)`c' `o'
        _cegen_tcmp : NEW = xtile(y) if h == 1`c' `o'
        _cegen_tcmp : NEW = xtile(y) in 100/3000`c' `o'
        _cegen_tcmp : NEW = xtile(y), by(g) `o'
        _cegen_tcmp : NEW = xtile(y) if h != 2, by(s) `o'
        _cegen_tcmp : NEW = xtile(y), by(gm h) `o'
        _cegen_tcmp by g : NEW = xtile(y)`c' `o'
        _cegen_tcmp by s h : NEW = xtile(y) if id > 300`c' `o'
        _cegen_tcmp : NEW = xtile(yf), by(g) `o'
        _cegen_tcmp : NEW = xtile(yb), by(s) `o'
        _cegen_tcmp : NEW = xtile(yi)`c' `o'
    }
    * storage types: replace widens byte and int
    foreach t in byte int long float double {
        _cegen_tcmp : `t' NEW = xtile(y), nq(4) by(g)
        _cegen_tcmp : `t' NEW = xtile(id), nq(150)
        _cegen_tcmp : `t' NEW = xtile(id), nq(1601) by(h)
    }
    * data sorted by the groups take runs without a permutation
    sort g y
    foreach o in "nq(4)" "p(10 50 90) w(wi)" "nq(3) altdef" {
        _cegen_tcmp : NEW = xtile(y), by(g) `o'
        _cegen_tcmp by g : NEW = xtile(yf), `o'
    }
    sort id
    * empty and one-observation samples
    _cegen_tcmp : NEW = xtile(y) if y > 1e9
    _cegen_tcmp : NEW = xtile(y) if y > 1e9, by(g)
    _cegen_tcmp : NEW = xtile(y) in 5, nq(10)
    _cegen_tcmp : NEW = xtile(y) in 5/6, nq(10) w(wi)
    * errors, and the option forms egenmore takes
    foreach o in "nq(1)" "nq(0)" "nq(-3)" "nq(2.5)" "nq(abc)" "p(75 25)" "p(0 50)" ///
        "p(50 100)" "p(abc)" "nq(3) p(50)" "w(wi) altdef" "w(s)" "nq(1e1)" "p() nq()" ///
        "nq( 3 )" "w(wi/2)" "w(wi*(id > 1500))" "percentiles(30 60) weights(wi)" ///
        "nquantiles(6) altdef" "n(3)" "pc(50)" {
        _cegen_tcmp : NEW = xtile(y), `o'
    }
    _cegen_tcmp : NEW = xtile(s)
    _cegen_tcmp : str5 NEW = xtile(y)
    gen double wn = wi
    replace wn = -1 in 2000
    _cegen_tcmp : NEW = xtile(y), w(wn)
    _cegen_tcmp : NEW = xtile(y), w(wn) by(g)
    * a negative weight where the value is missing is not used
    replace wn = cond(y >= ., -1, wi)
    _cegen_tcmp : NEW = xtile(y), w(wn) by(g)
    drop wn

    * percentiles() as _pctile reads it: every digit of a number (numlist
    * shows 13) and ranges expanded as Stata expands them
    local t1 = 100/3
    local t2 = 200/3
    local s1 = 100/7
    local s3 = 500/7
    foreach o in "p(`t1' `t2')" "p(`t1' `t2') altdef" "p(`s1', 50 `s3')" "p(10(3.3)90)" ///
        "p(1(0.7)30) altdef" "p(5 10 (3.3) 40, 60)" "p(0.1[0.1]0.9)" "p(50(0.05)55)" ///
        "p(12.34567890123456 50)" "p(2.5/7.5 33.3)" {
        _cegen_tcmp : NEW = xtile(y), `o'
        _cegen_tcmp : NEW = xtile(y), by(g) `o'
        _cegen_tcmp : NEW = xtile(yf), by(s) `o'
    }
    preserve
    * x = 1..32 with x[11] just above 11: the cut point 100/3 (altdef) is
    * within 2 units in the last place of it
    clear
    set obs 32
    gen double x = _n
    replace x = 11 + 1e-13 in 11
    _cegen_tcmp : NEW = xtile(x), p(`t1') altdef
    * terciles in groups of 30: n*p/100 is 10 to within 1e-15
    clear
    set obs 300
    gen int gg = ceil(_n / 30)
    gen double x = rnormal()
    _cegen_tcmp : NEW = xtile(x), p(`t1' `t2') by(gg)
    _cegen_tcmp : NEW = xtile(x) in 1/30, p(`t1' `t2')
    restore

    * many more cut points than values: the cut points kept as runs
    _cegen_tcmp : NEW = xtile(y) if id <= 150, nq(400) by(h)
    _cegen_tcmp : NEW = xtile(yi) in 1/100, nq(1601)
    _cegen_tcmp : NEW = xtile(y) if id <= 300, nq(1000) by(s)
    * the limit of nquantiles(): 2^24, egenmore's error code above it
    foreach q in 16777217 3000000000 1e20 {
        capture cegen xc = xtile(y), nq(`q')
        if _rc == 198 test_pass "cegen_xtile nq(`q') refused"
        else test_fail "cegen_xtile nq(`q') refused" "rc `=_rc'"
        capture drop xc
    }
    capture drop xc
    capture cegen double xc = xtile(y), nq(16777216) by(g)
    local rc_c = _rc
    local bad 0
    if `rc_c' == 0 {
        sort g y id
        by g: gen byte __dec = xc < xc[_n-1] if _n > 1 & y < .
        count if __dec == 1
        local bad = r(N)
        count if xc > 16777216 & xc < .
        local bad = `bad' + r(N)
        drop __dec
        sort id
    }
    if `rc_c' == 0 & `bad' == 0 test_pass "cegen_xtile nq(16777216) by(g)"
    else test_fail "cegen_xtile nq(16777216) by(g)" "rc `rc_c', `bad' values"
    capture drop xc

    * one large group: parallel selection, the weighted parallel sort
    preserve
    clear
    set obs 300000
    gen double x = rnormal()
    replace x = . in 1/1000
    gen float xf = round(rnormal() * 8)
    gen double w = runiform() * 2
    replace w = 0 if mod(_n, 20) == 0
    gen byte gg = mod(_n, 7)
    foreach o in "nq(10)" "p(1 33.3 50 99)" "nq(7) altdef" "nq(10) w(w)" "p(10 50 90) w(w)" {
        _cegen_tcmp : NEW = xtile(x), `o'
        _cegen_tcmp : NEW = xtile(xf), `o'
    }
    _cegen_tcmp : NEW = xtile(x), nq(4) w(w) by(gg)
    foreach a in "w(w)" "altdef" {
        local wt = cond("`a'" == "w(w)", "[aw=w]", "")
        local alt = cond("`a'" == "altdef", "altdef", "")
        cegen double pc = pctile(x), p(37) `a'
        _pctile x `wt', p(37) `alt'
        scalar __cegen_r1 = r(r1)
        count if pc != scalar(__cegen_r1)
        if r(N) == 0 test_pass "cegen_xtile pctile(), one large group, `a'"
        else test_fail "cegen_xtile pctile(), one large group, `a'" "`r(N)' values"
        cegen double pt = pctile(x), p(37) `a' threads(1)
        count if pc != pt
        if r(N) == 0 test_pass "cegen_xtile pctile(), one large group, `a', threads(1)"
        else test_fail "cegen_xtile pctile(), one large group, `a', threads(1)" "`r(N)' values"
        drop pc pt
    }
    restore

    * expressions (egenmore takes only a variable name)
    gen double e1 = y * 2 + 1
    cegen double c1 = xtile(y * 2 + 1), nq(5) by(g)
    egen double r1 = xtile(e1), nq(5) by(g)
    count if c1 != r1
    if r(N) == 0 test_pass "cegen_xtile expression source"
    else test_fail "cegen_xtile expression source" "`r(N)' values"
    drop e1 c1 r1

    * threads do not change the categories
    foreach o in "nq(4)" "p(10 50 90) w(wt)" "nq(3) altdef" {
        cegen double t1 = xtile(y), by(g) `o' threads(1)
        cegen double t4 = xtile(y), by(g) `o' threads(4)
        count if t1 != t4
        if r(N) == 0 test_pass "cegen_xtile threads(1) and threads(4): `o'"
        else test_fail "cegen_xtile threads(1) and threads(4): `o'" "`r(N)' values"
        drop t1 t4
    }

    * ----------------------------------------------- Stata's xtile command
    * xtile drops observations with zero or missing weights from the
    * sample; egenmore keeps them, so they are compared where w0 > 0
    foreach spec in "y|nq(2)|" "y|nq(5)|" "y|nq(7) altdef|" "yf|nq(4)|" "yb|nq(3)|" ///
        "yi|nq(10)|" "y|nq(4)|[aw=wi]" "y|nq(3)|[aw=wt]" "y|nq(6)|[fw=wi]" "y|nq(4)|[aw=w0]" {
        gettoken v spec : spec, parse("|")
        gettoken bar spec : spec, parse("|")
        gettoken o spec : spec, parse("|")
        gettoken bar wt : spec, parse("|")
        local copt "`o'"
        if "`wt'" != "" {
            local wv = regexr(regexr("`wt'", "^\[[a-z]+=", ""), "\]$", "")
            local copt "`o' w(`wv')"
        }
        foreach by in g s h {
            capture drop xr xc
            if "`by'" == "s" {
                egen int sg = group(s), missing
                _cegen_tloop xr `v' sg "`wt'" "`o'"
                drop sg
            }
            else _cegen_tloop xr `v' `by' "`wt'" "`o'"
            cegen double xc = xtile(`v'), by(`by') `copt'
            if "`wt'" != "" count if xr != xc & !missing(`wv') & `wv' > 0 & xr != .z
            else count if xr != xc & xr != .z
            if r(N) == 0 test_pass "cegen_xtile xtile command `v' `o' `wt' by `by'"
            else test_fail "cegen_xtile xtile command `v' `o' `wt' by `by'" "`r(N)' values"
        }
        capture drop xr xc
        xtile xr = `v' `wt', `o'
        cegen double xc = xtile(`v'), `copt'
        if "`wt'" != "" count if xr != xc & !missing(`wv') & `wv' > 0
        else count if xr != xc
        if r(N) == 0 test_pass "cegen_xtile xtile command `v' `o' `wt'"
        else test_fail "cegen_xtile xtile command `v' `o' `wt'" "`r(N)' values"
        drop xr xc
    }

    * cutpoints(): the nonmissing values of a variable over all observations,
    * repeated values and values below the smallest one included
    gen double cp = .
    replace cp = -3 in 3900
    replace cp = 0 in 3950
    replace cp = 0 in 3951
    replace cp = 4.25 in 3999
    replace cp = .a in 3998
    replace cp = -100 in 4000
    foreach src in y yf yb yi {
        foreach sample in "" "in 10/400" "if h == 2" {
            capture drop xr xc
            xtile xr = `src' `sample', cutpoints(cp)
            cegen xc = xtile(`src') `sample', cutpoints(cp)
            count if xr != xc
            local bad = r(N)
            if "`: type xc'" != "float" local bad = `bad' + 1
            if `bad' == 0 test_pass "cegen_xtile cutpoints `src' `sample'"
            else test_fail "cegen_xtile cutpoints `src' `sample'" "`bad' values"
            capture drop xb
            cegen xb = xtile(`src') `sample', cutpoints(cp) by(g)
            count if xr != xb
            if r(N) == 0 test_pass "cegen_xtile cutpoints `src' `sample' by(g)"
            else test_fail "cegen_xtile cutpoints `src' `sample' by(g)" "`r(N)' values"
        }
    }
    capture drop xr xc xb
    gen double cp2 = yi in 1/300
    xtile xr = y, cutpoints(cp2)
    cegen byte xc = xtile(y), cutpoints(cp2)
    count if xr != xc
    if r(N) == 0 & "`: type xc'" == "int" test_pass "cegen_xtile cutpoints, many"
    else test_fail "cegen_xtile cutpoints, many" "`r(N)' values, type `: type xc'"
    drop xr xc
    foreach o in "nq(3)" "p(50)" "w(wi)" "altdef" {
        capture cegen xc = xtile(y), cutpoints(cp) `o'
        if _rc == 198 test_pass "cegen_xtile cutpoints with `o' refused"
        else test_fail "cegen_xtile cutpoints with `o' refused" "rc `=_rc'"
        capture drop xc
    }
    * a sample without a nonmissing value: xtile's "no observations"
    capture drop xc
    capture drop xr
    capture cegen xc = xtile(y) if y > 1e9, cutpoints(cp)
    local rc_c = _rc
    capture xtile xr = y if y > 1e9, cutpoints(cp)
    if `rc_c' == _rc & `rc_c' == 2000 test_pass "cegen_xtile cutpoints, no observations"
    else test_fail "cegen_xtile cutpoints, no observations" "rc cegen `rc_c' xtile `=_rc'"
    capture drop xc
    capture drop xr
    capture cegen xc = xtile(y) if y > 1e9, cutpoints(cp) by(g)
    if _rc == 2000 test_pass "cegen_xtile cutpoints, no observations, by(g)"
    else test_fail "cegen_xtile cutpoints, no observations, by(g)" "rc `=_rc'"
    capture drop xc
    replace cp = .
    capture cegen xc = xtile(y), cutpoints(cp)
    local rc_c = _rc
    capture xtile xr = y, cutpoints(cp)
    if `rc_c' == _rc & `rc_c' == 2000 test_pass "cegen_xtile cutpoints all missing"
    else test_fail "cegen_xtile cutpoints all missing" "rc cegen `rc_c' xtile `=_rc'"
    capture drop xc xr
    capture cegen xc = xtile(y), cutpoints(s)
    if _rc == 109 test_pass "cegen_xtile string cutpoints refused"
    else test_fail "cegen_xtile string cutpoints refused" "rc `=_rc'"
    capture drop xc

    * ------------------------------- pctile() with altdef or weights()
    foreach a in "altdef" "w(wi)" "w(wt)" "w(w0)" {
        local wt = cond(substr("`a'", 1, 2) == "w(", "[aw=" + substr("`a'", 3, length("`a'") - 3) + "]", "")
        local alt = cond("`a'" == "altdef", "altdef", "")
        foreach p in 10 25 50 66.6 90 {
            capture drop pc pr
            cegen double pc = pctile(y), p(`p') `a' by(g)
            gen double pr = .
            levelsof g, local(levels)
            foreach l of local levels {
                capture _pctile y `wt' if g == `l', p(`p') `alt'
                if _rc == 0 replace pr = r(r1) if g == `l'
            }
            count if pr != pc & !(missing(pr) & missing(pc))
            if r(N) == 0 test_pass "cegen_xtile pctile(), p(`p') `a' by(g)"
            else test_fail "cegen_xtile pctile(), p(`p') `a' by(g)" "`r(N)' values"
            capture drop pc
            cegen double pc = pctile(y) if h, p(`p') `a'
            _pctile y `wt' if h, p(`p') `alt'
            scalar __cegen_r1 = r(r1)
            count if (pc != scalar(__cegen_r1)) & h
            if r(N) == 0 test_pass "cegen_xtile pctile(), p(`p') `a'"
            else test_fail "cegen_xtile pctile(), p(`p') `a'" "`r(N)' values"
        }
    }
    capture drop pc pr
    capture cegen pc = pctile(y), w(wi) altdef
    if _rc == 111 test_pass "cegen_xtile pctile weights with altdef refused"
    else test_fail "cegen_xtile pctile weights with altdef refused" "rc `=_rc'"
    capture drop pc
    * without the options, pctile() is egen's
    _cegen_tcmp : double NEW = pctile(y), p(33.3) by(g)
}
print_summary "cegen_xtile"
global CTOOLS_COMPONENT_COMPLETE "cegen_xtile"
    global CTOOLS_CASE_COMPLETE "cegen_xtile"
    exit
}

di as error "Unknown cegen case: `__case'"
exit 198
