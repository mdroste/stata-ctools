/* _ct_says "<text>" <rc> : <command>
   Runs the command and passes when it fails with return code <rc> and its
   output contains <text>: a rejected call must say why, not stop with a bare
   return code. */
capture program drop _ct_says
program define _ct_says
    gettoken want 0 : 0
    gettoken code 0 : 0
    gettoken colon 0 : 0
    tempfile f
    tempname fh
    capture log close _ctsays
    quietly log using `"`f'"', text replace name(_ctsays)
    capture noisily `0'
    local rc = _rc
    quietly log close _ctsays
    local found 0
    file open `fh' using `"`f'"', read text
    file read `fh' line
    while !r(eof) {
        if strpos(`"`macval(line)'"', `"`want'"') & substr(`"`macval(line)'"', 1, 2) != ". " local found 1
        file read `fh' line
    }
    file close `fh'
    if `rc' == `code' & `found' test_pass `"rejected with a message: `want'"'
    else test_fail `"rejected with a message: `want'"' "rc=`rc', message found=`found'"
end
