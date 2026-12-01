do tests/stata/lib/validate_setup.do
clear
input long uid str12 name
10 "same"
20 "other"
end
tempfile usingdata master
quietly save `usingdata'
clear
input long id str12 name
2 "same"
1 "unmatched"
end
sort id
label variable name "Master label"
char name[origin] "master"
quietly save `master'
quietly datasignature
local original `"`r(datasignature)'"'

* A dotted parent directory must not suppress the default .dta suffix.
tempfile directory
local folder `"`directory'.files with spaces"'
mkdir `"`folder'"'
local base `"`folder'/existing data"'
preserve
clear
set obs 1
generate long sentinel=123456
quietly save `"`base'.dta"'
restore
foreach path in `"`base'"' `"`base'.dta"' {
    capture cfuzzyjoin link name using `usingdata', idmaster(id) idusing(uid) gen(score) debug(`"`path'"')
    assert _rc==602
    quietly datasignature
    assert `"`r(datasignature)'"'==`"`original'"'
    assert `"`: sortedby'"'=="id"
    assert `"`: variable label name'"'=="Master label"
    assert `"`: char name[origin]'"'=="master"
    preserve
    use `"`base'.dta"', clear
    assert _N==1 & sentinel==123456
    restore
}

* The using dataset is protected too, including its extensionless name.
preserve
use `usingdata', clear
quietly save `"`folder'/using data.dta"'
restore
capture cfuzzyjoin link name using `"`folder'/using data.dta"', ///
    idmaster(id) idusing(uid) gen(score) debug(`"`folder'/using data"')
assert _rc==602
quietly cf _all using `master'

* Successful saves retain their columns and sort order.
quietly cfuzzyjoin link name using `usingdata', idmaster(id) idusing(uid) ///
    gen(score) debug(`"`folder'/new data"')
assert _N==2
use `"`folder'/new data.dta"', clear
unab columns : _all
assert "`columns'"=="id score uid"
assert _N==1 & id==2 & uid==10 & score==1
assert `"`: sortedby'"'=="id"

* Inject a late writer failure, after matching and data publication, without
* changing filesystem permissions or requiring a full disk.
use `master', clear
global CTOOLS_cfuzzyjoin_fault debug_save
capture cfuzzyjoin link name using `usingdata', idmaster(id) idusing(uid) ///
    gen(score) debug(`"`folder'/failed data"')
local failed_rc=_rc
global CTOOLS_cfuzzyjoin_fault
assert `failed_rc'==603
quietly cf _all using `master'
assert `"`: sortedby'"'=="id"
assert `"`: variable label name'"'=="Master label"
assert `"`: char name[origin]'"'=="master"
capture confirm file `"`folder'/failed data.dta"'
assert _rc==601

erase `"`base'.dta"'
erase `"`folder'/using data.dta"'
erase `"`folder'/new data.dta"'
rmdir `"`folder'"'
global CTOOLS_TEST_COMPLETE "asserts"
