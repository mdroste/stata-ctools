* Reference comparisons for C string tokenization and result metadata.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"
quietly {
clear
input str100 s
"a b c"
"  d  e  "
"one"
""
" "
",a,,b,"
"a::b:c:::d"
" a , b , c "
"école 東京 café"
"x|y||z|"
"a,,"
end
local test = 0
foreach opts in "" `"parse(",")"' `"parse("::" ":")"' `"parse(":" "::")"' ///
    `"parse("|") notrim"' `"parse(",") notrim"' `"parse(" ")"' ///
    `"parse(" " ",")"' `"parse(",") limit(2)"' "limit(1)" {
    foreach sample in "" "if mod(_n,2)==0" "in 2/8" {
        split s `sample', gen(ref) `opts'
        local k = r(k_new)
        csplit s `sample', gen(got) `opts'
        local k_got = r(k_new)
        forvalues j=1/`k' {
            local ++test
            capture confirm variable got`j'
            if _rc | `k_got' != `k' {
                test_fail "split `test' field `j'" "r(k_new)=`k_got', split's `k'"
            }
            else if "`: type got`j''" != "`: type ref`j''" {
                test_fail "split `test' field `j'" "type `: type got`j'' vs split's `: type ref`j''"
            }
            else assert_strvar_equal got`j' ref`j' "split `test' field `j'"
        }
        drop ref* got*
    }
}
* Number conversion options retain native destring behavior.
clear
input str30 s
"1,2,3"
"4,.,6"
"7,x,9"
"10%,20%,30%"
end
foreach opts in `"parse(",") destring"' `"parse(",") destring force float"' ///
    `"parse(",") destring force percent"' `"parse(",") destring ignore("%" "x")"' {
    split s, gen(ref) `opts'
    csplit s, gen(got) `opts'
    capture {
        forvalues j=1/3 {
            assert got`j'==ref`j'
            assert "`: type got`j''" == "`: type ref`j''"
        }
    }
    if _rc test_fail "destring `opts'" "values or types differ from split"
    else test_pass "destring `opts'"
    drop ref* got*
}
* Repeated calls after a naming conflict cannot reuse stale cached strings.
gen got2=123
capture split s, gen(got) parse(",")
local rc_ref = _rc
capture drop got1 got3
capture csplit s, gen(got) parse(",")
local rc = _rc
capture {
    assert `rc'==110 & `rc_ref'==110
    capture confirm variable got1
    assert _rc==111
    assert got2==123
}
if _rc test_fail "name conflict is atomic" "csplit r(`rc'), split r(`rc_ref'), or variables changed"
else test_pass "name conflict is atomic"
drop got2
split s, gen(ref) parse(",")
capture noisily {
    csplit s, gen(got) parse(",")
    forvalues j=1/3 {
        assert got`j'==ref`j'
    }
}
if _rc test_fail "recovery after error" "r(`=_rc')"
else test_pass "recovery after error"
drop got* ref*
* Long strings use the documented native path, without truncation.
recast strL s
replace s = 2500*"x" + ",end" in 1
split s, gen(ref) parse(",")
capture noisily {
    csplit s, gen(got) parse(",") verbose
    assert ref1==got1 & ref2==got2 & ref3==got3
    assert strlen(got1[1]) == 2500
}
if _rc test_fail "strL fallback preserves long fields" "r(`=_rc')"
else test_pass "strL fallback preserves long fields"
clear
set obs 25000
gen str80 s=" first :: second :: 東京 ::last "
split s, gen(ref) parse("::")
csplit s, gen(got) parse("::") threads(4) verbose
forvalues j=1/4 {
    assert_strvar_equal got`j' ref`j' "parallel split field `j'"
}
capture split s if 0, gen(none)
local rc_ref = _rc
capture csplit s if 0, gen(none)
if _rc==2000 & `rc_ref'==2000 test_pass "empty selected sample"
else test_fail "empty selected sample" "csplit r(`=_rc'), split r(`rc_ref')"
capture split s, gen(none) force
local rc_ref = _rc
capture csplit s, gen(none) force
if _rc==198 & `rc_ref'==198 test_pass "destring options require destring"
else test_fail "destring options require destring" "csplit r(`=_rc'), split r(`rc_ref')"
* DAT-07: parse("") is the default space parsing, as in split
clear
input str20 name
"a b c"
"d  e"
end
split name, parse("") generate(ref)
local k = r(k_new)
capture csplit name, parse("") generate(got)
if _rc test_fail "DAT-07 empty parse()" "r(`=_rc')"
else if r(k_new) != `k' test_fail "DAT-07 empty parse()" "r(k_new)=`r(k_new)', split's `k'"
else {
    forvalues j = 1/`k' {
        assert_strvar_equal got`j' ref`j' "DAT-07 empty parse() field `j'"
    }
}
* DATA-10: destring_cmd names the final variables
clear
input str20 s
"1,2,3"
"4,5,6"
end
split s, parse(",") destring generate(r)
csplit s, parse(",") destring generate(c)
mata: st_local("same", strofreal(subinstr(st_global("r1[destring_cmd]"), "r1 r2 r3", "c1 c2 c3") == st_global("c1[destring_cmd]")))
if `same' test_pass "DATA-10 destring_cmd characteristic"
else test_fail "DATA-10 destring_cmd characteristic" "differs from split"
* SPLIT-01, SPLIT-02: split's report (variables created or born as string,
* the ds listing, destring's messages) and r(varlist)
clear
input str20 s str10 one
"1,2,a" "a b"
"3,4,b" "c d"
"5,,c" "e"
end
local i = 0
foreach pair in `"s, parse(,) destring"' `"s, parse(,) gen(t)"' `"s, parse(,) gen(u) destring force"' ///
    `"s, parse(,) gen(f) destring float force"' `"one, gen(q) limit(1)"' `"one, gen(q) destring"' ///
    `"s, parse(,) gen(v) destring ignore("a" "b")"' `"s, parse(,) gen(w) destring ignore("a,b")"' ///
    `"s, parse(,) gen(x) destring percent"' `"s, parse(,) gen(y) force"' `"s, parse(,) gen(y) float"' ///
    `"s, parse(,) gen(y) ignore("a")"' `"s, parse(,) gen(y) percent"' ///
    `"s, parse(,) gen(z) destring ignore(a,b)"' `"s, parse(,) gen(z) destring ignore("a", asbytes illegal)"' {
    local ++i
    noisily _ct_same_output "SPLIT-01/02 output `i'" `"split `pair'"' `"csplit `pair'"'
}
split one, gen(ref) limit(1)
local want `"`r(varlist)'"'
local want_k = r(k_new)
csplit one, gen(got) limit(1)
if `"`r(varlist)'"' == subinstr(`"`want'"', "ref", "got", .) & r(k_new) == `want_k' {
    test_pass "SPLIT-02 r(varlist) as split"
}
else test_fail "SPLIT-02 r(varlist) as split" `"[`r(varlist)'] vs [`want']"'
* A name clash with the stub reports split's message and return code
clear
set obs 2
generate s1 = 1
generate s = "a b"
noisily _ct_same_output "PNL-04 name clash message as split" "split s" "csplit s"
}
print_summary "csplit"
global CTOOLS_TEST_COMPLETE "checks"
