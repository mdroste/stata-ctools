* c() qualifiers must see the original data, before output/sample columns exist.
do tests/stata/lib/validate_setup.do
set seed 20261201

foreach command in cencode cdecode {
    foreach kind in ordinary fallback {
        foreach mode in generate replace {
            foreach predicate in columns width changed false quoted {
                clear
                set obs 6
                if "`command'"=="cencode" {
                    generate strL a=cond(mod(_n,2),"a","b")
                    generate strL b=a
                    if "`kind'"=="fallback" {
                        replace a=a*2100
                        replace b=b*2100
                    }
                    else recast str1 a b
                }
                else {
                    generate byte a=cond(mod(_n,2),1,2)
                    generate byte b=a
                    local one "a"
                    local two "b"
                    if "`kind'"=="fallback" {
                        local one = "a"*2100
                        local two = "b"*2100
                    }
                    label define states 1 "`one'" 2 "`two'", replace
                    label values a b states
                }
                local k=c(k)
                local width=c(width)
                tempfile original
                quietly save `original', replace
                local condition "c(k)==`k'"
                if "`predicate'"=="width" local condition "c(width)==`width'"
                if "`predicate'"=="changed" local condition "c(changed)==0"
                if "`predicate'"=="false" local condition "c(k)==`k'+3"
                if "`predicate'"=="quoted" local condition `"c(k)==`k' & "c(k)"=="c(k)""'
                local options "generate(aa bb)"
                if "`mode'"=="replace" local options "replace"
                * Both sources use the same original sample; in excludes rows 1/6.
                capture noisily {
                    `command' a b if (`condition') & mod(_n,2) in 2/5, `options'
                    local x=cond("`mode'"=="replace","a","aa")
                    local y=cond("`mode'"=="replace","b","bb")
                    if "`predicate'"=="false" assert missing(`x') & missing(`y')
                    else {
                        assert missing(`x') & missing(`y') if !inlist(_n,3,5)
                        if "`command'"=="cencode" assert `x'==1 & `y'==1 if inlist(_n,3,5)
                        else {
                            assert `x'=="`one'" & `y'=="`one'" if inlist(_n,3,5)
                        }
                    }
                }
                if _rc test_fail "`command' `kind' `mode' if `predicate': original state" "r(`=_rc')"
                else test_pass "`command' `kind' `mode' if `predicate': original state"
            }
        }
    }
}

* The optional-decoder fallback also evaluates all sources before publishing.
tempfile scratch
local folder "`scratch'_decode"
mkdir "`folder'"
findfile cdecode.ado
filefilter `"`r(fn)'"' "`folder'/cdecode.ado", ///
    from("capture _ctools_load") to("capture error 601")
assert r(occurrences)==1
adopath ++ "`folder'"
discard
foreach width in 3 2100 {
    foreach sources in "a" "a b" {
        foreach mode in generate replace {
            clear
            set obs 4
            generate byte a=1
            generate byte b=2
            local one="o"*`width'
            local two="t"*`width'
            label define states 1 "`one'" 2 "`two'", replace
            label values a b states
            tempfile original
            quietly save `original', replace
            local out "aa"
            if "`sources'"=="a b" local out "aa bb"
            local options "generate(`out')"
            if "`mode'"=="replace" local options "replace"
            capture noisily {
                cdecode `sources' if c(k)==2 & c(width)==2 & c(changed)==0, `options'
                assert r(N_plugin)==0
                local x=cond("`mode'"=="replace","a","aa")
                local y=cond("`mode'"=="replace","b","bb")
                assert `x'=="`one'"
                if "`sources'"=="a b" assert `y'=="`two'"
            }
            if _rc test_fail "cdecode without plugin: `sources', `mode', width `width', original state" "r(`=_rc')"
            else test_pass "cdecode without plugin: `sources', `mode', width `width', original state"
        }
    }
}
adopath - "`folder'"
discard

* A failure after the first encoded source still restores data/value labels.
clear
set obs 70000
generate str1 a="x"
generate str8 b="x"+string(_n)
quietly datasignature
local before "`r(datasignature)'"
capture noisily {
    capture cencode a b if c(k)==2, generate(first second)
    assert _rc==134
    quietly datasignature
    assert "`before'"=="`r(datasignature)'"
    capture confirm variable first
    assert _rc==111
    mata: assert(!st_vlexists("first"))
}
if _rc test_fail "state-sensitive encode: later error rolls back data and labels" "r(`=_rc')"
else test_pass "state-sensitive encode: later error rolls back data and labels"

* Captured masks are single-use and cannot survive another command or an error.
clear
set obs 6
generate byte x=1
_ctools_load
capture program _state_plugin, plugin using("`__ctools_plugin'")
capture noisily {
    plugin call _state_plugin if c(k)==1 & mod(_n,2) in 2/5, "cencode sample"
    generate byte marker=.
    plugin call _state_plugin marker, "cencode sample_store"
    assert marker==inlist(_n,3,5)
    capture plugin call _state_plugin marker, "cencode sample_store"
    assert _rc==198
    plugin call _state_plugin if x, "cencode sample"
    plugin call _state_plugin if x, "cdecode sample"
    capture plugin call _state_plugin marker, "cencode sample_store"
    assert _rc==198
    plugin call _state_plugin if x, "cdecode sample"
    drop in 6
    capture plugin call _state_plugin marker, "cdecode sample_store"
    assert _rc==198
    plugin call _state_plugin if x, "cdecode sample"
    plugin call _state_plugin marker, "cdecode sample_store"
    assert marker==1
}
if _rc test_fail "selection lifecycle: one use, owner changes, row-count changes, retry" "r(`=_rc')"
else test_pass "selection lifecycle: one use, owner changes, row-count changes, retry"

* Freezing constants must leave literal text and other identifiers intact.
do src/ado/_ctools_data_if.ado
mata:
_dsq_ok = 1
q = char(34)
op = char(96) + q
cl = q + char(39)
kk = strtrim(strofreal(c("k"), "%21.0f"))
ww = strtrim(strofreal(c("width"), "%21.0f"))
literal = q + "c(k) c(width) c(changed)" + q
_dsq_ok = _dsq_ok & (_ctools_data_if_expression(literal + " == " + literal + " & c( k )>0") == literal + " == " + literal + " & " + kk + ">0")
literal = op + "outer " + op + "c(k)" + cl + " c(width)" + cl
_dsq_ok = _dsq_ok & (_ctools_data_if_expression(literal + " + c(width)") == literal + " + " + ww)
_dsq_ok = _dsq_ok & (_ctools_data_if_expression("notc(k) + _c(width) + r(mean) + e(N) + c(stata_version)") == "notc(k) + _c(width) + r(mean) + e(N) + c(stata_version)")
_dsq_ok = _dsq_ok & (_ctools_data_if_expression("c(" + q + "k" + q + ")") == "c(" + q + "k" + q + ")")
_dsq_ok = _dsq_ok & (_ctools_data_if_expression(q + "c(k)") == q + "c(k)")
st_local("dsq_ok", strofreal(_dsq_ok))
end
if `dsq_ok' test_pass "constant freezing respects quoted text, identifiers, and malformed syntax"
else test_fail "constant freezing respects quoted text, identifiers, and malformed syntax" "an expression came back changed"

clear
input str8 source
"c(k)"
"other"
end
cencode source if source=="c(k)" & c( k )==1, generate(code)
local ok = (code[1] == 1 & missing(code[2]))
if `ok' test_pass "quoted c(k) remains literal while the unquoted constant is frozen"
else test_fail "quoted c(k) remains literal while the unquoted constant is frozen" "code `=code[1]' `=code[2]'"

drop code
cencode source if source==`"c(k)"' & c(k)==1, generate(code)
local ok = (code[1] == 1 & missing(code[2]))
if `ok' test_pass "compound-quoted c(k) remains literal through the ado helper"
else test_fail "compound-quoted c(k) remains literal through the ado helper" "code `=code[1]' `=code[2]'"
drop code
mata: st_local("literal", char(96)+char(34)+"outer "+char(96)+char(34)+"c(k)"+char(34)+char(39)+" c(width)"+char(34)+char(39))
cencode source if `literal'==`literal' & c(k)==1, generate(code)
capture assert !missing(code)
if !_rc test_pass "nested compound quotes pass unchanged through constant freezing"
else test_fail "nested compound quotes pass unchanged through constant freezing" "rows left missing"
drop code
capture encode source if c("k"), generate(bad)
local rc_native = _rc
capture cencode source if c("k"), generate(bad)
local rc = _rc
capture confirm variable bad
if `rc' == `rc_native' & `rc_native' == 133 & _rc == 111 test_pass "malformed c() retains native errors and leaves no output"
else test_fail "malformed c() retains native errors and leaves no output" "encode r(`rc_native'), cencode r(`rc'), output left: `=_rc != 111'"

print_summary "data-state qualifiers"
global CTOOLS_TEST_COMPLETE "checks"
