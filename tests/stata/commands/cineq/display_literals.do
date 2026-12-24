/* cineq displays by() group values literally: a $ in a group value is not
   expanded as a global macro. */
do "tests/stata/lib/validate_setup.do"
tempfile logfile
clear
set obs 4
gen double income=_n
gen str40 g=""
mata: st_sstore(.,"g",J(4,1,"literal"+char(36)+"AUDIT_LITERAL"))
global AUDIT_LITERAL EXPANDED
log using `logfile', text replace name(auditliteral)
cineq income, by(g) stats(mean)
log close auditliteral
tempname captured
scalar `captured'=fileread("`logfile'")
capture noisily {
    mata: assert(strpos(st_strscalar(st_local("captured")),"literal"+char(36)+"AUDIT_LITERAL")>0)
    mata: assert(strpos(st_strscalar(st_local("captured")),"literalEXPANDED")==0)
}
if _rc test_fail "by() values with $ displayed literally" "r(`=_rc')"
else test_pass "by() values with $ displayed literally"
global AUDIT_LITERAL

* key texts with quotes: value labels and strings of by() and bygroup()
clear
set obs 40
gen double income = _n
gen byte g = mod(_n, 2) + 1
mata: st_vlmodify("quoted", (1 \ 2), ("The " + char(34) + "firm" + char(34) + "'s size" \ "plain"))
label values g quoted
decode g, gen(s)
log using `logfile', text replace name(auditliteral)
capture noisily {
    cineq income, by(g) stats(mean gini)
    cineq income, by(s) stats(mean gini)
    cineq income, bygroup(g) summarize
    cineq income, by(g) stats(mean) reps(5) seed(1)
}
local rc = _rc
log close auditliteral
if `rc' test_fail "key texts with quotes" "r(`rc')"
else {
    scalar `captured' = fileread("`logfile'")
    mata: st_local("shown", strofreal(strpos(st_strscalar(st_local("captured")), "The " + char(34) + "firm" + char(34) + "'s size") > 0))
    if `shown' test_pass "key texts with quotes"
    else test_fail "key texts with quotes" "the label is not displayed as it is"
}

* by() with clear keeps formats, labels and characteristics as they are
global AUDIT_LITERAL EXPANDED
label define quoted 1 "a label longer than the format", modify
format g %8.0g
mata: st_varlabel("g", "group " + char(36) + "AUDIT_LITERAL")
mata: st_global("g[source]", "char " + char(36) + "AUDIT_LITERAL")
mata: stata("label data " + char(34) + "data " + char(92) + char(36) + "AUDIT_LITERAL" + char(34))
local before : data label
capture noisily {
    assert "`: format g'" == "%8.0g"
    quietly cineq income, by(g) stats(mean) clear
    assert "`: format g'" == "%8.0g"
    mata: assert(st_varlabel("g") == "group " + char(36) + "AUDIT_LITERAL")
    mata: assert(st_global("g[source]") == "char " + char(36) + "AUDIT_LITERAL")
    local after : data label
    mata: assert(st_local("after") == st_local("before") & strpos(st_local("after"), char(36)))
}
if _rc test_fail "by() metadata kept literally with clear" "r(`=_rc')"
else test_pass "by() metadata kept literally with clear"
global AUDIT_LITERAL
print_summary "cineq display literals"
global CTOOLS_TEST_COMPLETE "checks"
