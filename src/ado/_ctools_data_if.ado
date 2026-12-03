*! version 1.5.2 20261202 github.com/mdroste/stata-ctools
*! Freeze dataset constants before temporary columns are added.
capture mata: mata drop _ctools_data_if_expression()
mata:
string scalar _ctools_data_if_expression(string scalar expression)
{
    string scalar result, ch, pair, quote, open, close, name, previous
    string rowvector names, values
    real scalar i, n, simple, compound, stop, j, word

    quote = char(34)
    open = char(96) + quote
    close = quote + char(39)
    names = ("k", "width", "changed", "memory")
    values = strtrim(strofreal((c("k"), c("width"), c("changed"), c("memory")), "%21.0f"))
    result = ""
    n = strlen(expression)
    simple = compound = 0
    for (i = 1; i <= n; i++) {
        ch = substr(expression, i, 1)
        pair = substr(expression, i, 2)
        if (compound) {
            if (pair == open | pair == close) {
                compound = compound + (pair == open) - (pair == close)
                result = result + pair
                i++
            }
            else result = result + ch
            continue
        }
        if (simple) {
            result = result + ch
            if (ch == quote) simple = 0
            continue
        }
        if (pair == open) {
            compound = 1
            result = result + pair
            i++
            continue
        }
        if (ch == quote) {
            simple = 1
            result = result + ch
            continue
        }
        word = 0
        if (pair == "c(" & i > 1) {
            previous = substr(expression, i-1, 1)
            word = regexm(previous, "[a-zA-Z0-9_]") | ascii(previous) >= 128
        }
        if (pair == "c(" & !word) {
            stop = strpos(substr(expression, i+2, .), ")")
            if (stop) {
                name = strtrim(substr(expression, i+2, stop-1))
                for (j = 1; j <= cols(names); j++) {
                    if (name == names[j]) {
                        result = result + values[j]
                        i = i + stop + 1
                        break
                    }
                }
                if (j <= cols(names)) continue
            }
        }
        result = result + ch
    }
    st_local("safe", strofreal(simple == 0 & compound == 0))
    if (simple | compound) return(expression)
    return(result)
}
end

program define _ctools_data_if
    version 14.1
    args target expression
    * Only constants that temporary columns can change are substituted.
    * Strings (including nested compound quotes) and other expressions stay
    * intact. Stata still evaluates the qualifier in its usual fast loop.
    mata: st_local("frozen", _ctools_data_if_expression(st_local("expression")))
    c_local `target' `"`macval(frozen)'"'
    c_local __ctools_data_if_safe `safe'
end
