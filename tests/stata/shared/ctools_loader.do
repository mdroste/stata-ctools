/* Ado/plugin handshake and load failures. A copy of _ctools_load that expects
   another protocol, or that reads no protocol, stands in for a plugin from
   another release; a file that is not a plugin stands in for a damaged one. */
do tests/stata/lib/validate_setup.do
tempfile scratch
local root "`scratch'_loader"
foreach sub in "" /mismatch /none /damaged {
    capture mkdir "`root'`sub'"
}
* Each command carries _ctools_load as its own subprogram
* (scripts/ado_helpers.py), so the mocks are copies of the commands tested,
* edited in their own loader.
local mocked 1
local mocked_cmds csort cexport cimport creplace
foreach cmd of local mocked_cmds {
    findfile `cmd'.ado
    local source `"`r(fn)'"'
    filefilter `"`source'"' "`root'/mismatch/`cmd'.ado", from("__ado_protocol \Q") to("__ado_protocol \Q0")
    local mocked = `mocked' & r(occurrences) == cond("`cmd'"=="creplace", 2, 1)
    filefilter `"`source'"' "`root'/none/`cmd'.ado", from("ctools_plugin, \Qversion\Q") to("ctools_plugin, \Qclock\Q")
    local mocked = `mocked' & r(occurrences) == cond("`cmd'"=="creplace", 2, 1)
}
if `mocked' test_pass "loader mocks built from the commands' own _ctools_load"
else test_fail "loader mocks" "the protocol stamp or the identity call was not found"

_ctools_load
local plugin "`__ctools_plugin'"
local protocol "`__ctools_plugin_protocol'"
quietly ctools, version
if "`protocol'" != "" & "`r(plugin_protocol)'" == "`protocol'" test_pass "plugin reports its protocol"
else test_fail "plugin protocol" "loader=`protocol' ctools=`r(plugin_protocol)'"

clear
set obs 5
gen double x = 6 - _n
gen str4 s = "v" + string(_n)
tempfile original
quietly save "`original'"
quietly export delimited using "`root'/in.csv", replace
if c(stata_version) >= 16 quietly export sasxport5 * using "`root'/in.xpt", replace vallabfile(none)

foreach mock in mismatch none {
    adopath ++ "`root'/`mock'"
    * the next call of each command loads its mock from the adopath
    discard
    capture csort x
    local rc_sort = _rc
    capture cf _all using "`original'"
    local same_sort = !_rc
    capture erase "`root'/out.csv"
    capture cexport delimited using "`root'/out.csv", delimiter(";") replace
    local rc_export = _rc
    capture confirm file "`root'/out.csv"
    local wrote = !_rc
    capture cimport delimited using "`root'/in.csv", clear
    local rc_import = _rc
    capture cf _all using "`original'"
    local same_import = !_rc
    local rc_xpt = 9
    local same_xpt = 1
    if c(stata_version) >= 16 {
        capture cimport sasxport5 using "`root'/in.xpt", clear
        local rc_xpt = _rc
        capture cf _all using "`original'"
        local same_xpt = !_rc
    }
    preserve
    clear
    quietly set obs 1000000
    generate double x=1
    capture creplace x=2
    local rc_replace=_rc
    assert x==1
    restore
    if `rc_replace'==9 test_pass "`mock' protocol: accelerated creplace refuses before writing"
    else test_fail "`mock' protocol: creplace" "rc=`rc_replace'"
    adopath - "`root'/`mock'"
    discard
    use "`original'", clear
    if `rc_sort' == 9 & `same_sort' test_pass "`mock' protocol: csort stops before changing data"
    else test_fail "`mock' protocol: csort" "rc=`rc_sort' unchanged=`same_sort'"
    if `rc_export' == 9 & !`wrote' test_pass "`mock' protocol: cexport stops before writing"
    else test_fail "`mock' protocol: cexport" "rc=`rc_export' wrote=`wrote'"
    if `rc_import' == 9 & `same_import' test_pass "`mock' protocol: cimport keeps the data"
    else test_fail "`mock' protocol: cimport" "rc=`rc_import' unchanged=`same_import'"
    if `rc_xpt' == 9 & `same_xpt' test_pass "`mock' protocol: cimport sasxport5 keeps the data"
    else test_fail "`mock' protocol: cimport sasxport5" "rc=`rc_xpt' unchanged=`same_xpt'"
}

* A damaged plugin exits with the loader's own return code, not r(601).
tempname fh
file open `fh' using "`root'/damaged/`plugin'", write replace
file write `fh' "not a plugin"
file close `fh'
capture program loader_damaged_plugin, plugin using("`root'/damaged/`plugin'")
local expected = _rc
adopath ++ "`root'/damaged"
capture program drop _ctools_load
capture _ctools_load
local rc_damaged = _rc
adopath - "`root'/damaged"
capture program drop _ctools_load
if `expected' & `rc_damaged' == `expected' test_pass "damaged plugin returns the loader's code (`expected')"
else test_fail "damaged plugin" "loader rc=`expected' _ctools_load rc=`rc_damaged'"

csort x
if x[1] == 1 & x[5] == 5 test_pass "commands run after the mocks are removed"
else test_fail "commands after mocks" "csort did not sort"

* ctools, update fails with copy's code when GitHub's release API cannot be
* reached.
capture mkdir "`root'/update"
findfile ctools.ado
filefilter `"`r(fn)'"' "`root'/update/ctools.ado", from("api.github.com/repos/mdroste/stata-ctools/releases/latest") to("ctools-update.invalid/releases/latest")
local mocked = r(occurrences) == 1
adopath ++ "`root'/update"
capture program drop ctools
findfile ctools.ado
local mocked = `mocked' & `"`r(fn)'"' == "`root'/update/ctools.ado"
local rc_update = 0
if `mocked' {
    local timeouts "`c(timeout1)' `c(timeout2)'"
    set timeout1 5
    set timeout2 5
    capture ctools, update
    local rc_update = _rc
    set timeout1 `: word 1 of `timeouts''
    set timeout2 `: word 2 of `timeouts''
}
adopath - "`root'/update"
capture program drop ctools
if `mocked' & `rc_update' != 0 test_pass "ctools, update reports an unreachable host (r(`rc_update'))"
else test_fail "ctools, update offline" "mocked=`mocked' rc=`rc_update'"

* Package records after an update. net records a package once per source, so
* the update removes the records of earlier installs from GitHub (a tag, main)
* once its own record exists; ado uninstall keeps files the new record lists.
* A ctools from elsewhere stays. When net finds every file up to date it
* records nothing, and the only record must then stay. A copy of ctools reads
* a local release reply and installs from a local folder whose path names the
* repository; PLUS points at scratch folders.
local fwd = subinstr("`root'", "\", "/", .)
local site "`fwd'/site/mdroste/stata-ctools"
foreach sub in site site/mdroste site/mdroste/stata-ctools elsewhere_src records plus plus2 {
    capture mkdir "`fwd'/`sub'"
}
capture program drop update_fixture
program define update_fixture
    args dir label files
    capture mkdir "`dir'"
    tempname fh
    file open `fh' using "`dir'/stata.toc", write text replace
    file write `fh' "v 3" _n
    file close `fh'
    file open `fh' using "`dir'/ctools.pkg", write text replace
    file write `fh' "v 3" _n "d ctools test record with quotes " _char(34) _char(39) _char(96) _char(34) _n
    foreach f of local files {
        file write `fh' "f `f'.ado" _n
    }
    file close `fh'
    foreach f of local files {
        file open `fh' using "`dir'/`f'.ado", write text replace
        file write `fh' "* `f' `label'" _n
        file close `fh'
    }
end
foreach tag in v1.0.0 branch_main v9.9.9 same_files {
    capture mkdir "`site'/`tag'"
}
update_fixture "`site'/v1.0.0/build" old "zupd_old zupd_shared"
update_fixture "`site'/branch_main/build" main "zupd_shared"
update_fixture "`site'/v9.9.9/build" new "zupd_shared zupd_new"
update_fixture "`site'/same_files/build" new "zupd_shared zupd_new"
update_fixture "`fwd'/elsewhere_src" other "zupd_elsewhere"
tempname fh
file open `fh' using "`fwd'/release.json", write text replace
file write `fh' `"{"url":"x","tag_name":"v9.9.9"}"' _n
file close `fh'
findfile ctools.ado
filefilter `"`r(fn)'"' "`fwd'/step.ado", from("https://api.github.com/repos/mdroste/stata-ctools/releases/latest") to("`fwd'/release.json") replace
local mocked = r(occurrences) == 1
* the update's site only: the loader that ctools.ado carries names the same
* repository in its reinstall hint
filefilter "`fwd'/step.ado" "`fwd'/records/ctools.ado", from("local __site \Qhttps://raw.githubusercontent.com/mdroste/stata-ctools\Q") to("local __site \Q`site'\Q") replace
local mocked = `mocked' & r(occurrences) == 1
local plus_saved "`c(sysdir_plus)'"
local counts
local rc_records = 0
local rc_same = 0
if `mocked' {
    sysdir set PLUS "`fwd'/plus"
    quietly net install ctools, from("`site'/v1.0.0/build")
    quietly net install ctools, from("`fwd'/elsewhere_src") replace
    quietly net install ctools, from("`site'/branch_main/build") replace
    adopath ++ "`fwd'/records"
    capture program drop ctools
    capture noisily ctools, update
    local rc_records = _rc
    foreach key in v1.0.0 branch_main elsewhere_src v9.9.9 {
        filefilter "`fwd'/plus/stata.trk" "`fwd'/trk.txt", from("`key'") to("`key'") replace
        local counts `counts' `r(occurrences)'
    }
    filefilter "`fwd'/plus/z/zupd_shared.ado" "`fwd'/trk.txt", from("new") to("new") replace
    local counts `counts' `r(occurrences)'
    foreach file in z/zupd_new z/zupd_elsewhere z/zupd_old {
        capture confirm file "`fwd'/plus/`file'.ado"
        local counts `counts' `=_rc == 0'
    }

    sysdir set PLUS "`fwd'/plus2"
    quietly net install ctools, from("`site'/same_files/build")
    capture noisily ctools, update
    local rc_same = _rc
    foreach key in same_files v9.9.9 {
        filefilter "`fwd'/plus2/stata.trk" "`fwd'/trk.txt", from("`key'") to("`key'") replace
        local counts `counts' `r(occurrences)'
    }
    foreach file in z/zupd_shared z/zupd_new {
        capture confirm file "`fwd'/plus2/`file'.ado"
        local counts `counts' `=_rc == 0'
    }
    sysdir set PLUS "`plus_saved'"
    adopath - "`fwd'/records"
    capture program drop ctools
}
* Records: old, main, elsewhere, new; shared file from the new release; new,
* elsewhere and the dropped old file present. Then: the only record kept,
* none added, its files present.
* This fixture deliberately keeps the old mocked ctools.ado first on adopath;
* the post-install shadow check must report498 after records/files update.
if `mocked' & `rc_records' == 498 & "`: word 1 of `counts''`: word 2 of `counts''`: word 3 of `counts''`: word 4 of `counts''`: word 5 of `counts''`: word 6 of `counts''`: word 7 of `counts''`: word 8 of `counts''" == "00111110" {
    test_pass "ctools update removes records of earlier GitHub installs"
}
else test_fail "ctools update records" "mocked=`mocked' rc=`rc_records' counts=`counts'"
if `mocked' & `rc_same' == 498 & "`: word 9 of `counts''`: word 10 of `counts''`: word 11 of `counts''`: word 12 of `counts''" == "1011" {
    test_pass "ctools update keeps the only record when net records nothing"
}
else test_fail "ctools update without a new record" "mocked=`mocked' rc=`rc_same' counts=`counts'"
capture program drop update_fixture

foreach cmd of local mocked_cmds {
    capture erase "`root'/mismatch/`cmd'.ado"
    capture erase "`root'/none/`cmd'.ado"
}
foreach file in damaged/`plugin' update/ctools.ado records/ctools.ado step.ado trk.txt release.json in.csv in.xpt out.csv {
    capture erase "`root'/`file'"
}
print_summary "loader"
    global CTOOLS_TEST_COMPLETE "checks"
