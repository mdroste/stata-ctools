/* Statements creplace runs in C against replace: output text, return code, data,
   storage types, metadata, sort marker and c(changed). Integer results that do
   and do not fit (undone, then replace widens the variable), missing and extreme
   values, references to the target's own rows with and without by, sort keys,
   strings, syntax, abbreviations, scalars and e(sample). The global
   CTOOLS_creplace_min lowers the size from which C runs, and
   CTOOLS_creplace_used says which of the two ran. */
do "tests/stata/lib/validate_setup.do"
capture program drop _outtext
program define _outtext, rclass
    tempfile f
    tempname fh
    capture log close _rc
    quietly log using `"`f'"', text replace name(_rc)
    capture noisily `0'
    local rc = _rc
    quietly log close _rc
    mata: _rtext(st_local("f"))
    return local text `"`macval(text)'"'
    return scalar rc = `rc'
end
capture mata: mata drop _rtext()
mata:
void _rtext(string scalar f)
{
    string colvector l
    l = cat(f)
    l = select(l, l :!= "")
    st_local("text", rows(l) ? invtokens(l', "|") : "")
}
end
* the data and metadata, whatever order Stata lists characteristics in (restore reverses it)
capture program drop rsig
program define rsig, rclass
    quietly _datasignature
    local sig "`r(datasignature)'"
    local sorted : sortedby
    local meta "`c(rngstate)'"
    foreach v of varlist _all {
        local lab : variable label `v'
        local chars : char `v'[]
        local chars : list sort chars
        foreach c of local chars {
            local value : char `v'[`c']
            local meta `"`meta'|`c'=`value'"'
        }
        local meta `"`meta'|`v' `: type `v'' `: format `v'' `: value label `v'' `lab'"'
    }
    mata: st_local("h", strofreal(hash1(st_local("meta")), "%12.0f"))
    return local sig "`sig' N=`=_N' k=`c(k)' sorted=(`sorted') meta=`h'"
end
global RCHECKS 0
global RFAILS 0
global RROUTEC 0
capture program drop rcheck
program define rcheck
    args stmt prefix route
    if "`route'" == "" local route "any"
    local state = c(rngstate)
    foreach cmd in replace creplace {
        quietly set rngstate `state'
        preserve
        mata: st_updata(0)
        _outtext `prefix' `cmd' `stmt'
        local text_`cmd' `"`r(text)'"'
        local rc_`cmd' = r(rc)
        local ch_`cmd' = c(changed)
        quietly rsig
        local sig_`cmd' `"`r(sig)'"'
        restore
    }
    global RCHECKS = $RCHECKS + 1
    local used "$CTOOLS_creplace_used"
    if "`used'" == "c" global RROUTEC = $RROUTEC + 1
    local bad ""
    if `"`macval(text_replace)'"' != `"`macval(text_creplace)'"' local bad "`bad' output"
    if `rc_replace' != `rc_creplace' local bad "`bad' rc"
    if `ch_replace' != `ch_creplace' local bad "`bad' changed"
    if `"`sig_replace'"' != `"`sig_creplace'"' local bad "`bad' data"
    if "`route'" == "c" & "`used'" != "c" local bad "`bad' route"
    if "`bad'" != "" {
        global RFAILS = $RFAILS + 1
        if $RFAILS <= 10 noisily di as error `"RFAIL `prefix' `stmt' :`bad'"'
        if $RFAILS <= 10 noisily di as error `"   replace  [`macval(text_replace)'] rc `rc_replace' changed `ch_replace' `sig_replace'"'
        if $RFAILS <= 10 noisily di as error `"   creplace [`macval(text_creplace)'] rc `rc_creplace' changed `ch_creplace' `sig_creplace' route `used'"'
    }
end
global CTOOLS_creplace_min 1
set seed 7
clear
quietly set obs 9000
gen long id = _n
gen int g = ceil(_n/37)
gen byte b = mod(_n, 100)
gen int i = mod(_n, 32000)
gen long l = _n
gen float f = rnormal()
gen double d = rnormal()
gen double m = cond(runiform() < .4, ., rnormal())
gen str5 s = cond(mod(_n,3)==0, "", "ab" + string(mod(_n,50)))
gen str12 t = "x" + string(mod(_n,7))
gen strL big = "long"
gen byte flag = runiform() < .5
gen double bigv = 8e307*2
gen double tiny = 1e-42
* integers that fit, integers that do not (undo, then replace promotes)
foreach v in b i l {
    foreach e in "`v' + 1" "`v' * 2" "`v' * 1000" "`v' + .5" "`v' * 1e10" "id" "-`v'" "d > 0" "m" "bigv" "." ".c" "floor(d)" "round(d*10)" "cond(flag, 1, 2)" "cond(flag, 1, 200)" "min(`v', 5)" "max(b, i)" "strlen(s)" "strpos(t, "x")" "_n" "_N" "abs(`v')" "int(d)" "mod(`v', 7)" "sign(d)" {
        rcheck `"`v' = `e'"'
        rcheck `"`v' = `e' if flag"'
        rcheck `"`v' = `e' if d > 1, nopromote"'
    }
}
foreach v in f d {
    foreach e in "d" "f" "l" "d*1e300" "d*1e39" "tiny" "-tiny" "bigv" "-bigv" "m" ".z" "1/0" "f*1.1" "0" "-0" "-d" "exp(d)" "ln(d)" "d^2" "d^.5" "sum(d)" "round(d, .1)" "d[_n-1]" "d[_N]" "d[1]" "m[_n+1]" {
        rcheck `"`v' = `e'"'
        rcheck `"`v' = `e' if m < 0"'
    }
}
* self references without by
foreach v in m f s b {
    foreach c in "missing(m)" "flag" "mod(id, 5)" "id > 1" "m[_n-1] < 0" "missing(`v'[_n-1])" {
        rcheck `"`v' = `v'[_n-1] if `c'"'
        rcheck `"`v' = `v'[_n-2] if `c'"'
        rcheck `"`v' = `v'[_n+1] if `c'"'
        rcheck `"`v' = `v'[1] if `c'"'
    }
}
rcheck "m = m[_n-1] + 1 if missing(m)"
rcheck "m = m[_n-1]*.5 + m[_n-3] if missing(m)"
rcheck "m = m[_n-1]"
rcheck "m = m[_n-1] if missing(m) in 500/8000"
rcheck "m = m[_n-1] if missing(m) in 5"
rcheck "b = b[_n-1] + 1 if missing(m)"
rcheck "m = sum(m)"
rcheck "m = m - m[_n-1]"
* by
foreach p in "by g:" "by g (id):" {
    quietly sort g id
    foreach v in m d b f l {
        foreach e in "`v'[_n-1]" "`v'[_n+1]" "`v'[1]" "`v'[_N]" "`v' - `v'[1]" "`v'[_n-1] + 1" "_n" "_N" "sum(`v')" "sum(d)" "d[_n-1]" "d[1]" "id - id[1]" "`v'[_n-1] + `v'[_n+1]" {
            rcheck `"`v' = `e'"' "`p'"
            rcheck `"`v' = `e' if missing(m)"' "`p'"
            rcheck `"`v' = `e' if _n > 1"' "`p'"
            rcheck `"`v' = `e' if `v'[_n-1] < `v'"' "`p'"
        }
    }
    rcheck "s = s[_n-1] if s == """ "`p'"
    rcheck `"s = s[_n-1] if s == """' "`p'"
    rcheck `"s = s[1] + "z""' "`p'"
    rcheck `"s = s[_n-1] + "z" if _n > 1"' "`p'"
    rcheck "g = 5" "`p'"
    rcheck "d = 1 in 1/5" "`p'"
}
rcheck "d = 1" "by id:"
rcheck "d = 1" "by d:"
* sort keys: the marker
sort g id
rcheck "g = g + 1"
rcheck "id = id + 1"
rcheck "id = id"
rcheck "id = . if id == 1"
rcheck "g = 0 if g < 0"
sort s id
rcheck `"s = "zz" if id == 5"'
rcheck `"s = upper(s)"'
rcheck `"id = 5 if id == 7"'
sort id
* strings
foreach e in `""""' `""abc""' `""abcdef""' `""abcdefghijklmnop""' "upper(s)" "s + s" "s + t" "t" "substr(t, 1, 3)" "substr(s, 2, .)" "trim(s)" `"cond(flag, "a", "b")"' `"cond(flag, "a", "toolong")"' "s[_n-1]" "big" "string(id)" `"subinstr(s, "a", "b", .)"' "s*2" "1" {
    rcheck `"s = `e'"'
    rcheck `"s = `e' if flag"'
    rcheck `"s = `e' if s == "ab4", nopromote"'
    rcheck `"t = `e' if missing(s)"'
}
rcheck `"big = "a""'
rcheck `"d = 1 if big == "long""'
* syntax
foreach st in "d=1" "d = 1 if flag==1 in 1/100" "d = 1 in 1/100 if flag==1" "d = 1 in f/l" "d = 1 in -5/l" "d = 1 in 5" "d = 1 in 0" "d = 1 in 5/2" "d = 1 in 1/99999999" "d == 1" "d = " "d" "= 1" "d = 1," "d = 1, nopromote" "d = 1, nop" "d = 1, foo" "d = (1" "d = 1)" "d = 1 if" "d = 1 in" "d = 1 if flag if flag" "d = nosuch" "nosuch = 1" "d = L.d" "d = d.x" "d = 1e" "d = 1e5" "d = 1.5e-3" "d = 0x10" "d = 1.0x+3" "d = 12345678901234567890" "d = .5" "d = 5." "d = ..a" "d = .ab" "d = _pi" "d = c(pi)" "d = _rc" "d = runiform()" "d = normal(d)" "d = d if s" "d = s" "s = d" "d = d[" "d = [1]" "d = f(d)" "d = 1 if(flag)" "d=1if flag" "d = -d" "d = --d" "d = !d" "d = ~d" "d = d~=1" "d = d!=1" "d = 3 - -2" "d = 2^-1" "d = 1 // x" "f = f" "d = cond(d > 0, d, ., 5)" "d = missing(s, d)" "d = inlist(s, "ab1", "ab2")" "d = inlist(id, 1, 2, 3)" {
    rcheck `"`st'"'
}
quietly summarize d
rcheck "d = d - r(mean)" "" c
rcheck "d = r(nothing)"
rcheck "d = r( mean )"
scalar num = 3
scalar str = "a"
rcheck "d = num"
rcheck "d = str"
rcheck "d = scalar(num)"
rcheck `"s = scalar(str)"'
rcheck "d = nu"
* metadata, estimates, versions
label define L 1 "one" 2 "two"
label values b L
label variable b "my b"
char b[note] "keep"
notes d: a note
quietly regress d f if flag
rcheck "b = 1"
rcheck "d = 5 if e(sample)"
rcheck "d = e(N)"
assert e(N) < .
quietly count if e(sample)
assert r(N) == e(N)
quietly creplace d = d + 1
quietly count if e(sample)
assert r(N) == e(N)
version 12: rcheck "d = 1.5"
rcheck "d = 1.5" "version 12:"
rcheck "d = 1.5" "quietly"
* dollar signs and left quotes in the text reach the data unexpanded
foreach text in "a\$b" "it's" {
    rcheck `"s = "`macval(text)'""'
}
global CTOOLS_creplace_min
global CTOOLS_creplace_used
if $RFAILS == 0 & $RCHECKS > 1100 test_pass "$RCHECKS statements give replace's results"
else test_fail "statements give replace's results" "$RFAILS of $RCHECKS differ"
if $RROUTEC > 700 test_pass "$RROUTEC of them ran in C"
else test_fail "statements ran in C" "only $RROUTEC"
macro drop RCHECKS RFAILS RROUTEC
print_summary "creplace in C"
global CTOOLS_TEST_COMPLETE "checks"
