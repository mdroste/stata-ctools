/* A late overflow must reject the entire direct-format column. Check
   mixed fields and variable ordering when workers share a write wave. */
do tests/stata/lib/validate_setup.do
do "tests/stata/lib/byte_files.do"

clear
set obs 60011
gen long id = _n
gen str20 text = cond(mod(id,2), "comma,field", "say " + char(34) + "yes" + char(34))
gen double x = (mod(id, 8000) - 4000) / 100
format x %08.2f
gen double y = id / 65536
format y %22.16f
replace x = .a in 4097
replace x = -9999.999 in 60010
replace y = 1e-20 in 60011
tempfile native candidate
local eol = cond(c(os) == "Windows", "crlf", "")
foreach limit in 60009 60010 60011 {
    quietly export delimited y text x id in 1/`limit' using "`native'", datafmt replace
    foreach opt in "threads(1)" "threads(4)" "noparallel" {
        capture noisily {
            cexport delimited y text x id in 1/`limit' using "`candidate'", datafmt replace `eol' `opt'
            mata: assert(cio_same_file(st_local("native"), st_local("candidate")))
        }
        if _rc test_fail "late decimal overflow `limit' `opt'" "r(`=_rc')"
        else test_pass "late decimal overflow `limit' `opt'"
    }
}
print_summary "CSV decimal boundaries"
global CTOOLS_TEST_COMPLETE "checks"
