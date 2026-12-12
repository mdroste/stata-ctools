* fingerprint.do: when the global CTOOLS_TEST_FINGERPRINT names a file, append
* one line per recorded check: kind|case|name, kind P (pass), F (fail) or
* S (skip). Two runs can then be shown to make the same checks, not only the
* same number of them. The runner sets CTOOLS_TEST_CASE before each case.
capture program drop _ct_check_record
program define _ct_check_record
    args kind name
    if `"$CTOOLS_TEST_FINGERPRINT"' == "" exit
    tempname fh
    file open `fh' using `"$CTOOLS_TEST_FINGERPRINT"', write text append
    file write `fh' `"`kind'|$CTOOLS_TEST_CASE|`macval(name)'"' _n
    file close `fh'
end
