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
print_summary "cineq display literals"
global CTOOLS_TEST_COMPLETE "checks"
