* Comparisons of csummarize with summarize. Load with do, after
* validate_setup.do, which defines _ct_loud and test_pass.
*
* _csu_same "name" [text] : [prefix:] <statement after the command name>
*   runs summarize and csummarize on the statement and passes when the return
*   codes agree and every r() scalar has the same name, place and bits
*   (compared as %21x). With text, the output must also be the same, line by
*   line, blank lines included; the call must then not be quiet. A by prefix
*   goes in by(): _csu_same "name" text by(g) : x y, detail
capture program drop _csu_scalars
program define _csu_scalars, rclass
    * r() of the command before, as "name=bits ..."
    local names : r(scalars)
    local all
    foreach s of local names {
        local all `all' `s'=`=string(r(`s'), "%21x")'
    }
    return local all `"`all'"'
    return local macros `"`: r(macros)'`: r(matrices)'"'
end

capture mata: mata drop _csu_same_lines()
mata:
void _csu_same_lines(string scalar a, string scalar b)
{
    string colvector x, y
    real scalar i, n
    x = cat(a)
    y = cat(b)
    // set rmsg on adds a line with the time
    if (rows(x)) x = select(x, substr(x, 1, 5) :!= "r; t=")
    if (rows(y)) y = select(y, substr(y, 1, 5) :!= "r; t=")
    st_local("same", strofreal(rows(x) == rows(y) ? x == y : 0))
    if (st_local("same") == "0") {
        n = min((rows(x), rows(y)))
        for (i = 1; i <= n; i++) if (x[i] != y[i]) break
        st_local("first", strofreal(i))
        st_local("want", i <= rows(x) ? x[i] : "(end)")
        st_local("got", i <= rows(y) ? y[i] : "(end)")
    }
}
end

capture program drop _csu_same
program define _csu_same
    gettoken name 0 : 0
    local colon = strpos(`"`macval(0)'"', ":")
    local statement = substr(`"`macval(0)'"', `colon' + 1, .)
    local options = substr(`"`macval(0)'"', 1, `colon' - 1)
    local 0 `", `options'"'
    syntax [, text by(string)]
    if "`by'" != "" local by by `by':
    if "`text'" != "" _ct_loud _csu_same
    foreach c in summarize csummarize {
        tempfile out_`c'
        if "`text'" != "" quietly log using `"`out_`c''"', text replace name(_csu)
        if "`text'" != "" capture noisily `by' `c' `macval(statement)'
        else capture `by' `c' `macval(statement)'
        local rc_`c' = _rc
        if "`text'" != "" quietly log close _csu
        local r_`c'
        local m_`c'
        if !`rc_`c'' {
            _csu_scalars
            local r_`c' `"`r(all)'"'
            local m_`c' `"`r(macros)'"'
        }
    }
    local same 1
    if "`text'" != "" mata: _csu_same_lines("`out_summarize'", "`out_csummarize'")
    if `rc_summarize' != `rc_csummarize' {
        test_fail `"`name'"' "summarize r(`rc_summarize'), csummarize r(`rc_csummarize')"
    }
    else if `"`r_summarize'"' != `"`r_csummarize'"' | `"`m_summarize'"' != `"`m_csummarize'"' {
        noisily di as error `"`name': summarize  `r_summarize' `m_summarize'"'
        noisily di as error `"`name': csummarize `r_csummarize' `m_csummarize'"'
        test_fail `"`name'"' "r() differs"
    }
    else if !`same' {
        noisily di as error `"`name', line `first': summarize  [`macval(want)']"'
        noisily di as error `"`name', line `first': csummarize [`macval(got)']"'
        test_fail `"`name'"' "the output differs at line `first'"
    }
    else test_pass `"`name'"'
end
