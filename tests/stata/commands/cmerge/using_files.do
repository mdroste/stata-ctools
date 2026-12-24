/* cmerge reads format 118 and 119 files itself and leaves other files to use.
   Whatever the file is, the result is merge's: file formats, keepusing() in
   another order or with a pattern, a name without extension or with a relative
   path, keys of another storage type, a master in key order that gains rows,
   and keep(). A file cut short fails and leaves the master as it was. */
do "tests/stata/lib/validate_setup.do"
tempfile base
local dir "`c(tmpdir)'/cm_using_files"
capture mkdir "`dir'"
clear
quietly set obs 3000
gen long id = 2 * _n
gen double a = cond(mod(_n, 11), _n / 7, .b)
gen float ab = -_n
gen str9 s = "text " + string(mod(_n, 400))
gen byte c = mod(_n, 90)
label define c 1 "one" 2 "two"
label values c c
format a %9.3f
notes a: a note
quietly save "`dir'/new.dta", replace
quietly saveold "`dir'/old13.dta", version(13) replace
quietly saveold "`dir'/old12.dta", version(12) replace
quietly saveold "`dir'/old11.dta", version(11) replace
quietly compress
recast double id
quietly save "`dir'/doublekey.dta", replace
clear
quietly set obs 4000
gen long id = _n
gen str3 m = "m" + string(mod(_n, 50))
gen byte c = 1
quietly save `base'

local here "`c(pwd)'"
quietly cd "`dir'"
foreach order in sorted shuffled {
    foreach spec in "new.dta" "new" "./new.dta" "old13.dta" "old12.dta" "old11.dta" "doublekey.dta" ///
        "new.dta, keepusing(s a)" "new.dta, keepusing(a*)" "old12.dta, keepusing(c)" ///
        "new.dta, keep(match)" "new.dta, keep(match master) nogenerate" "new.dta, keep(using)" ///
        "new.dta, nolabel nonotes" "new.dta, update replace" {
        gettoken file options : spec, parse(",")
        local file = strtrim("`file'")
        if `"`options'"' == "" local options ,
        foreach cmd in merge cmerge {
            quietly use `base', clear
            if "`order'" == "shuffled" {
                gen double u = mod(id * 7919, 4001)
                sort u
                drop u
            }
            capture `cmd' 1:1 id using "`file'" `options' noreport
            local rc_`cmd' = _rc
            sort id
            quietly describe, varlist
            quietly datasignature
            local r_`cmd' "`rc_`cmd'' `r(datasignature)' `: format a' `: value label c' `: char a[note1]'"
            capture local r_`cmd' "`r_`cmd'' `: type c' `: type id'"
        }
        if "`r_merge'" == "`r_cmerge'" test_pass "using file `spec', `order' master"
        else test_fail "using file `spec', `order' master" "`r_merge' | `r_cmerge'"
    }
}
* the first 20,000 bytes of the file: its data end too early
mata:
h = fopen("new.dta", "r")
part = fread(h, 20000)
fclose(h)
(void) _unlink("cut.dta")
h = fopen("cut.dta", "rw")
fwrite(h, part)
fclose(h)
end
quietly use `base', clear
quietly datasignature
local before `r(datasignature)'
capture cmerge 1:1 id using "cut.dta", noreport
local rc = _rc
quietly datasignature
if `rc' & "`r(datasignature)'" == "`before'" test_pass "a file cut short leaves the master as it was"
else test_fail "a file cut short leaves the master as it was" "rc `rc'"
foreach f in new old13 old12 old11 doublekey cut {
    capture erase "`f'.dta"
}
quietly cd "`here'"
capture rmdir "`dir'"
print_summary "cmerge using files"
global CTOOLS_TEST_COMPLETE "checks"
