/* ctools, update without network or a real installation. One copy of the
   ctools.ado found first (_upd_copy) points GitHub's addresses at local files
   or at an unreachable host; PLUS points at scratch folders, so no installed
   package record is touched.
   On Windows ctools, update refuses to install while the plugin is loaded
   (Windows cannot replace a loaded plugin file), and this session has loaded
   it. The mocked updates below replace no plugin file (the plugin under test
   is not in the scratch PLUS folders), so they run with the session's
   $CTOOLS_PLUGIN_LOADED cleared; the guard itself has its own check. */
do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do
quietly ctools, version
local loaded_saved "$CTOOLS_PLUGIN_LOADED"
local version "`r(version)'"
tempfile scratch
local root "`scratch'_update"
capture mkdir "`root'"

* _upd_copy target, api() [site() name() net]: copies the ctools.ado found
* first to target, with GitHub's release address replaced by api(), the
* package site by site(), the program renamed to name() and its net install
* replaced by the stub coverage_net (net). r(ok) is 1 when each replacement
* was made exactly once.
capture program drop _upd_copy
program define _upd_copy, rclass
    syntax anything(name=target), api(string) [site(string) name(name) net]
    quietly findfile ctools.ado
    local source `"`r(fn)'"'
    tempfile copy step
    local ok 1
    filefilter `"`source'"' "`copy'", from("https://api.github.com/repos/mdroste/stata-ctools/releases/latest") to("`api'") replace
    local ok = `ok' & r(occurrences) == 1
    * the update's site only: the loader that ctools.ado carries names the
    * same repository in its reinstall hint
    if `"`site'"' != "" {
        filefilter "`copy'" "`step'", from("local __site \Qhttps://raw.githubusercontent.com/mdroste/stata-ctools\Q") to("local __site \Q`site'\Q") replace
        local ok = `ok' & r(occurrences) == 1
        copy "`step'" "`copy'", replace
    }
    if "`name'" != "" {
        filefilter "`copy'" "`step'", from("program define ctools,") to("program define `name',") replace
        local ok = `ok' & r(occurrences) == 1
        copy "`step'" "`copy'", replace
    }
    if "`net'" != "" {
        filefilter "`copy'" "`step'", from("capture noisily net install ctools,") to("capture noisily coverage_net install ctools,") replace
        local ok = `ok' & r(occurrences) == 1
        copy "`step'" "`copy'", replace
    }
    copy "`copy'" `target', replace
    return scalar ok = `ok'
end

* update combines only with force
capture ctools, update verbose
if _rc == 198 test_pass "ctools update rejects verbose"
else test_fail "ctools update rejects verbose" "rc=`=_rc'"
capture ctools, update threads(2)
if _rc == 198 test_pass "ctools update rejects threads()"
else test_fail "ctools update rejects threads()" "rc=`=_rc'"

* ctools, update fails with copy's code when GitHub's release API cannot be
* reached: an .invalid host never resolves, r(631).
capture mkdir "`root'/update"
_upd_copy "`root'/update/ctools.ado", api("https://ctools-update.invalid/releases/latest")
local mocked = r(ok)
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
if `mocked' & `rc_update' == 631 test_pass "ctools, update reports an unreachable host"
else test_fail "ctools, update reports an unreachable host" "mocked=`mocked' rc=`rc_update', expected 631"

* Package records after an update. net records a package once per source, so
* the update removes the records of earlier installs from GitHub (a tag, main)
* once its own record exists; ado uninstall keeps files the new record lists.
* A ctools from elsewhere stays. When net finds every file up to date it
* records nothing, and the only record must then stay. The copy reads a local
* release reply and installs from a local folder whose path names the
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
_upd_copy "`fwd'/records/ctools.ado", api("`fwd'/release.json") site("`site'")
local mocked = r(ok)
local plus_saved "`c(sysdir_plus)'"
local counts
local rc_records = 0
local rc_same = 0
local shadow_records 0
local shadow_same 0
if `mocked' {
    global CTOOLS_PLUGIN_LOADED
    sysdir set PLUS "`fwd'/plus"
    quietly net install ctools, from("`site'/v1.0.0/build")
    quietly net install ctools, from("`fwd'/elsewhere_src") replace
    quietly net install ctools, from("`site'/branch_main/build") replace
    adopath ++ "`fwd'/records"
    capture program drop ctools
    capture noisily run_logged "`fwd'/update_log.txt" : ctools, update
    local rc_records = _rc
    log_lines "`fwd'/update_log.txt" "another ctools.ado still takes precedence"
    local shadow_records = r(n) == 1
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
    capture noisily run_logged "`fwd'/update_log.txt" : ctools, update
    local rc_same = _rc
    log_lines "`fwd'/update_log.txt" "another ctools.ado still takes precedence"
    local shadow_same = r(n) == 1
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
    global CTOOLS_PLUGIN_LOADED `loaded_saved'
}
* Records: old, main, elsewhere, new; shared file from the new release; new,
* elsewhere and the dropped old file present. Then: the only record kept,
* none added, its files present.
* This fixture deliberately keeps the old mocked ctools.ado first on adopath:
* after installing, the shadow check must stop with r(498) and say so.
if `mocked' & `rc_records' == 498 & `shadow_records' & "`: word 1 of `counts''`: word 2 of `counts''`: word 3 of `counts''`: word 4 of `counts''`: word 5 of `counts''`: word 6 of `counts''`: word 7 of `counts''`: word 8 of `counts''" == "00111110" {
    test_pass "ctools update removes records of earlier GitHub installs"
}
else test_fail "ctools update removes records of earlier GitHub installs" "mocked=`mocked' rc=`rc_records' shadow message=`shadow_records' counts=`counts'"
if `mocked' & `rc_same' == 498 & `shadow_same' & "`: word 9 of `counts''`: word 10 of `counts''`: word 11 of `counts''`: word 12 of `counts''" == "1011" {
    test_pass "ctools update keeps the only record when net records nothing"
}
else test_fail "ctools update keeps the only record when net records nothing" "mocked=`mocked' rc=`rc_same' shadow message=`shadow_same' counts=`counts'"
capture program drop update_fixture
foreach file in update/ctools.ado records/ctools.ado trk.txt release.json update_log.txt {
    capture erase "`root'/`file'"
}

/* Update dispatch without network or installation. The copy coverage_ctools
   reads GitHub's release reply from a local file and calls the net stub
   coverage_net; PLUS points at an empty folder so no installed package record
   is touched. The stub "installs" by writing a ctools.ado of the release's
   version into a folder at the front of the adopath, where ctools looks after
   installing. */
tempfile release_reply anchor
local update_plus "`anchor'_plus"
local installed "`anchor'_installed"
local mock "`anchor'_mock"
capture mkdir "`mock'"
* filefilter reads backslashes in to() as escapes
local reply_fwd = subinstr("`release_reply'", "\", "/", .)
_upd_copy "`mock'/coverage_ctools.ado", api("`reply_fwd'") name(coverage_ctools) net
local mock_ok = r(ok)
if `mock_ok' test_pass "ctools update dispatch mock built"
else test_fail "ctools update dispatch mock built" "a replacement in the ctools.ado copy was not made exactly once"
adopath ++ "`mock'"
* coverage_net checks the command it receives: it fails with r(9) when ctools
* passes net install anything but the release's build folder with replace
capture program drop coverage_net
program define coverage_net
    if `"`0'"'=="__coverage_probe" {
        global COVERAGE_NET_PROBED 1
        exit
    }
    if !(strpos(`"`0'"',"install ctools,")==1 & strpos(`"`0'"',"https://raw.githubusercontent.com/mdroste/stata-ctools/$COVERAGE_NET_TAG/build")>0 & strpos(`"`0'"',"replace")>0) {
        di as error `"coverage_net: unexpected command: `0'"'
        exit 9
    }
    global COVERAGE_NET_CALLED 1
    if $COVERAGE_NET_RC == 0 & "$COVERAGE_NET_DIR" != "" {
        local version = substr("$COVERAGE_NET_TAG", 2, .)
        tempname fh
        file open `fh' using "$COVERAGE_NET_DIR/ctools.ado", write text replace
        file write `fh' "*! version `version' written by the update test" _n
        file close `fh'
    }
    exit $COVERAGE_NET_RC
end
* The reply names the release after an escaped "tag_name" in the notes, which
* must not be read as the release's own tag. No tag writes a reply without one.
capture program drop coverage_release
program define coverage_release
    args tag
    tempname fh
    file open `fh' using "$COVERAGE_RELEASE_REPLY", write text replace
    if "`tag'"=="" file write `fh' `"{"message":"Not Found"}"' _n
    else file write `fh' `"{"body":"not \"tag_name\": \"v0.0.1\"","tag_name":"`tag'"}"' _n
    file close `fh'
end
global COVERAGE_RELEASE_REPLY "`release_reply'"
local plus_saved "`c(sysdir_plus)'"
capture mkdir "`update_plus'"
sysdir set PLUS "`update_plus'"
capture mkdir "`installed'"
adopath ++ "`installed'"
global COVERAGE_NET_DIR "`installed'"
global CTOOLS_PLUGIN_LOADED
global COVERAGE_NET_PROBED 0
coverage_net __coverage_probe
if $COVERAGE_NET_PROBED==1 test_pass "ctools update net stub answers"
else test_fail "ctools update net stub answers" "the probe did not reach coverage_net"
global COVERAGE_NET_TAG "v9.9.9"
coverage_release v9.9.9
foreach rc in 0 631 198 {
    global COVERAGE_NET_CALLED 0
    global COVERAGE_NET_RC `rc'
    * A failed update exits with net's return code
    capture coverage_ctools, update
    local got = _rc
    local ok = `got'==`rc' & $COVERAGE_NET_CALLED==1
    if `rc'==0 local ok = `ok' & r(updated)==1 & "`r(latest_version)'"=="9.9.9" & "`r(version)'"=="`version'"
    if `ok' test_pass "ctools update dispatch mocked status `rc'"
    else test_fail "ctools update dispatch mocked status `rc'" "rc=`got', net called=$COVERAGE_NET_CALLED"
}
* Installed, but the copy found first is still the old one
global COVERAGE_NET_RC 0
global COVERAGE_NET_DIR ""
capture erase "`installed'/ctools.ado"
capture noisily run_logged "`anchor'_log.txt" : coverage_ctools, update
local got = _rc
log_lines "`anchor'_log.txt" "another ctools.ado still takes precedence"
if `got'==498 & r(n)==1 test_pass "ctools update reports an older copy that takes precedence"
else test_fail "ctools update reports an older copy that takes precedence" "rc=`got', message lines=`r(n)'"
* With the plugin loaded, Windows cannot replace it: the update stops before
* net install. Elsewhere the loaded plugin does not stop it.
global COVERAGE_NET_DIR "`installed'"
global COVERAGE_NET_CALLED 0
global CTOOLS_PLUGIN_LOADED 1
capture noisily run_logged "`anchor'_log.txt" : coverage_ctools, update
local got = _rc
global CTOOLS_PLUGIN_LOADED
log_lines "`anchor'_log.txt" "the plugin is loaded in this Stata session"
if c(os) == "Windows" local ok = `got'==498 & $COVERAGE_NET_CALLED==0 & r(n)==1
else local ok = `got'==0 & $COVERAGE_NET_CALLED==1 & r(n)==0
if `ok' test_pass "ctools update stops for a loaded plugin on Windows only"
else test_fail "ctools update stops for a loaded plugin on Windows only" "os=`c(os)' rc=`got', net called=$COVERAGE_NET_CALLED, message lines=`r(n)'"
global COVERAGE_NET_RC 0
global COVERAGE_NET_TAG "v`version'"
coverage_release v`version'
global COVERAGE_NET_CALLED 0
capture coverage_ctools, update
local got = _rc
if `got'==0 & $COVERAGE_NET_CALLED==0 & r(updated)==0 & "`r(latest_version)'"=="`version'" test_pass "ctools update installs nothing when up to date"
else test_fail "ctools update installs nothing when up to date" "rc=`got', net called=$COVERAGE_NET_CALLED"
capture coverage_ctools, update force
local got = _rc
if `got'==0 & $COVERAGE_NET_CALLED==1 & r(updated)==1 test_pass "ctools update force reinstalls the latest release"
else test_fail "ctools update force reinstalls the latest release" "rc=`got', net called=$COVERAGE_NET_CALLED"
global COVERAGE_NET_TAG "v0.0.1"
coverage_release v0.0.1
global COVERAGE_NET_CALLED 0
capture coverage_ctools, update
local got = _rc
if `got'==0 & $COVERAGE_NET_CALLED==0 & r(updated)==0 & "`r(latest_version)'"=="0.0.1" test_pass "ctools update keeps a newer installed version"
else test_fail "ctools update keeps a newer installed version" "rc=`got', net called=$COVERAGE_NET_CALLED"
* A reply without a release, no reply file (copy's r(601)), and force alone
coverage_release
capture coverage_ctools, update
local rc1 = _rc
capture erase "`release_reply'"
capture coverage_ctools, update
local rc2 = _rc
capture coverage_ctools, force
local rc3 = _rc
if `rc1'==672 & `rc2'==601 & `rc3'==198 & $COVERAGE_NET_CALLED==0 test_pass "ctools update stops without a release in GitHub's reply"
else test_fail "ctools update stops without a release in GitHub's reply" "rc=`rc1' `rc2' `rc3' (672 601 198), net called=$COVERAGE_NET_CALLED"
global CTOOLS_PLUGIN_LOADED `loaded_saved'
capture adopath - "`installed'"
capture erase "`installed'/ctools.ado"
capture erase "`anchor'_log.txt"
sysdir set PLUS "`plus_saved'"
capture rmdir "`installed'"
capture rmdir "`update_plus'"
capture adopath - "`mock'"
capture erase "`mock'/coverage_ctools.ado"
capture rmdir "`mock'"
capture program drop coverage_net coverage_ctools coverage_release
macro drop COVERAGE_NET_PROBED COVERAGE_NET_CALLED COVERAGE_NET_RC COVERAGE_NET_TAG COVERAGE_NET_DIR COVERAGE_RELEASE_REPLY
print_summary "ctools update"
global CTOOLS_TEST_COMPLETE "checks"
