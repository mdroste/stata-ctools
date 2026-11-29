capture program drop _cr_output
program define _cr_output, rclass
    _ct_loud _cr_output
    tempfile output
    tempname handle
    quietly log using "`output'", text replace name(cr_output)
    capture noisily `0'
    local rc = _rc
    quietly log close cr_output
    local text
    file open `handle' using "`output'", read text
    file read `handle' line
    while !r(eof) {
        if `"`macval(line)'"' != "" & substr(`"`macval(line)'"', 1, 5) != "r; t=" {
            local text `"`macval(text)'`macval(line)'|"'
        }
        file read `handle' line
    }
    file close `handle'
    return local text `"`macval(text)'"'
    return scalar rc = `rc'
end

capture program drop _cr_compare
program define _cr_compare
    args statement prefix allowerror
    di as text `"CHECK N=`=_N': `prefix' replace `statement'"'
    tempfile expected
    local state `c(rngstate)'
    preserve
    _cr_output `prefix' replace `statement'
    local native_rc = r(rc)
    local native_output `"`r(text)'"'
    if "`allowerror'" == "" assert `native_rc' == 0
    local native_types
    foreach v of varlist _all {
        local native_types "`native_types' `: type `v''"
    }
    local native_sort : sortedby
    local native_state `c(rngstate)'
    quietly save "`expected'"
    restore
    quietly set rngstate `state'
    _cr_output `prefix' creplace `statement'
    local candidate_rc = r(rc)
    local candidate_output `"`r(text)'"'
    local candidate_types
    foreach v of varlist _all {
        local candidate_types "`candidate_types' `: type `v''"
    }
    local candidate_sort : sortedby
    assert `native_rc' == `candidate_rc'
    assert `"`macval(native_output)'"' == `"`macval(candidate_output)'"'
    assert "`native_types'" == "`candidate_types'"
    assert "`native_sort'" == "`candidate_sort'"
    assert "`native_state'" == "`c(rngstate)'"
    quietly cf _all using "`expected'", all
    test_pass `"`prefix' replace `statement'"'
end

