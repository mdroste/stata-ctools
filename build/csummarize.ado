*! version 1.7.1 20261227 github.com/mdroste/stata-ctools
*! original: Stata's summarize (built in)
*! original: see help csummarize for details

* summarize in C. The plugin (src/csummarize) reads the variables, evaluates
* the if condition and computes every statistic; this file parses the
* statement, turns factor variables and time-series operators into columns
* for the plugin, returns r() and draws summarize's output.
*
* Plugin contract: src/csummarize/csummarize_impl.h. The plugin varlist holds
* the variables of the if condition, then the variables summarized (from
* position first=), the weight, the marker and the by-variables. Results come
* back in the matrix named in __cs_matrix, a row for each by-group and
* column, in the order of _csummarize_return; r() is the last row's, as in
* summarize. Only that row is asked for when nothing is displayed.
*
* The if condition goes to the plugin when its form is in the C grammar
* (src/ctools_expr.h) and the dataset is not tiny; otherwise Stata evaluates
* it into a marker variable.

* _csummarize_scan(): what the C grammar needs to know about the condition in
* local __cs_if. Sets __cs_scan (0: not for the C grammar), __cs_sources (the
* variables named, each an exact name), __cs_strings (one is a string) and
* __cs_literals (texts of decimal, exponent and 16-digit or longer
* literals, which Stata itself then turns into numbers).
capture mata: mata drop _csummarize_scan()
capture mata: mata drop _csummarize_format()
capture mata: mata drop _csummarize_cell()
capture mata: mata drop _csummarize_count()
capture mata: mata drop _csummarize_center()
capture mata: mata drop _csummarize_counts()
capture mata: mata drop _csummarize_values()
capture mata: mata drop _csummarize_table()
capture mata: mata drop _csummarize_detail()
capture mata: mata drop _csummarize_columns()
mata:
void _csummarize_scan()
{
    string rowvector sources, literals
    string scalar s, token, vtype, functions
    real rowvector c
    real scalar i, j, k, n, scan, strings, fraction, exponent
    functions = " abs sqrt floor ceil int sign exp ln log log10 logit " +
        "invlogit upper strupper lower strlower trim strtrim ltrim strltrim rtrim " +
        "strrtrim strlen length missing min max inrange cond round mod inlist " +
        "substr strpos sin cos atan atan2 sinh cosh ln1p log1p ln1m log1m expm1 " +
        "invcloglog "
    s = st_local("__cs_if")
    n = strlen(s)
    c = ascii(s)
    sources = J(1, 0, "")
    literals = J(1, 0, "")
    scan = n > 0 & n <= 8000
    strings = 0
    i = 1
    while (i <= n & scan) {
        if (c[i] == 34) {
            for (j = i + 1; j <= n; j++) if (c[j] == 34) break
            if (j > n) scan = 0
            else if (j < n) if (c[j + 1] == 39) scan = 0
            i = j + 1
        }
        else if (c[i] == 96 | c[i] == 36 | c[i] >= 128) scan = 0
        else if ((c[i] >= 65 & c[i] <= 90) | (c[i] >= 97 & c[i] <= 122) | c[i] == 95) {
            for (j = i; j <= n; j++) {
                if (!((c[j] >= 65 & c[j] <= 90) | (c[j] >= 97 & c[j] <= 122) |
                    (c[j] >= 48 & c[j] <= 57) | c[j] == 95)) break
            }
            token = substr(s, i, j - i)
            for (k = j; k <= n; k++) if (c[k] != 32) break
            if (k <= n & c[min((k, n))] == 40) {
                if (!strpos(functions, " " + token + " ")) scan = 0
            }
            else if (token != "_n" & token != "_N" & token != "_pi" & !anyof(sources, token)) {
                if (_stata("confirm variable " + token + ", exact", 1)) scan = 0
                else {
                    vtype = st_vartype(token)
                    if (vtype == "strL") scan = 0
                    else {
                        if (substr(vtype, 1, 3) == "str") strings = 1
                        sources = sources, token
                    }
                }
            }
            i = j
        }
        else if ((c[i] >= 48 & c[i] <= 57) |
            (c[i] == 46 & i < n & c[min((i + 1, n))] >= 48 & c[min((i + 1, n))] <= 57)) {
            for (j = i; j <= n; j++) if (c[j] < 48 | c[j] > 57) break
            fraction = 0
            exponent = 0
            if (j <= n) {
                if (c[j] == 46) {
                    fraction = 1
                    for (j++; j <= n; j++) if (c[j] < 48 | c[j] > 57) break
                }
            }
            if (j <= n) {
                if (c[j] == 101 | c[j] == 69) {
                    k = j + 1
                    if (k <= n) if (c[k] == 43 | c[k] == 45) k++
                    if (k <= n) {
                        if (c[k] >= 48 & c[k] <= 57) {
                            exponent = 1
                            for (j = k; j <= n; j++) if (c[j] < 48 | c[j] > 57) break
                        }
                    }
                }
            }
            if (j <= n) {
                if ((c[j] >= 65 & c[j] <= 90) | (c[j] >= 97 & c[j] <= 122) |
                    c[j] == 95 | c[j] == 46) scan = 0
            }
            token = substr(s, i, j - i)
            if (fraction | exponent | j - i >= 16) {
                if (!anyof(literals, token)) literals = literals, token
            }
            i = j
        }
        else if (c[i] == 46 & i < n) {
            if (c[i + 1] >= 97 & c[i + 1] <= 122) i = i + 2
            else i++
        }
        else i++
    }
    st_local("__cs_scan", strofreal(scan))
    st_local("__cs_sources", invtokens(sources))
    st_local("__cs_strings", strofreal(strings))
    st_local("__cs_literals", invtokens(literals))
}

// The display format option format gives a statistic of a variable whose
// format is fmt: 9 columns wide with the variable's decimals, or a date.
// spread: a statistic that is not a value of the variable (sd, ...), never
// shown as a date. %9.0g for every other format.
string scalar _csummarize_format(string scalar fmt, real scalar spread)
{
    if (regexm(fmt, "^%-?(t|d)")) {
        if (spread) return("%9.0g")
        return(subinstr(fmt, "-", "", 1))
    }
    if (regexm(fmt, "^%-?0?[0-9]+[.,]([0-9]+)(f|fc|g|gc)$"))
        return("%9." + regexs(1) + regexs(2))
    return("%9.0g")
}

string scalar _csummarize_cell(real scalar value, string scalar fmt, real scalar width)
{
    string scalar s
    s = strtrim(strofreal(value, fmt))
    return((width > strlen(s) ? (width - strlen(s)) * " " : "") + s)
}

// A number of observations: with commas where they fit, then without
string scalar _csummarize_count(real scalar value, real scalar width)
{
    string scalar s
    s = strofreal(value, "%20.0fc")
    if (strlen(s) > width) s = strofreal(value, "%20.0f")
    if (strlen(s) > width) s = strofreal(value, "%" + strofreal(width) + ".0g")
    return((width > strlen(s) ? (width - strlen(s)) * " " : "") + s)
}

// A row of the table after its vertical bar: the number of observations and,
// with weighted, their weight; then the statistics
string scalar _csummarize_counts(real rowvector r, real scalar weighted)
{
    if (!weighted) return(_csummarize_count(r[1], 11))
    return(_csummarize_count(r[1], 8) + " " + _csummarize_cell(r[2], "%11.0g", 11))
}
string scalar _csummarize_values(real rowvector r, real scalar weighted, string scalar fmt)
{
    string scalar f, g
    if (r[1] == 0) return(_csummarize_counts(r, weighted))
    f = "%9.0g"
    g = "%9.0g"
    if (fmt != "") {
        f = _csummarize_format(fmt, 0)
        g = _csummarize_format(fmt, 1)
    }
    return(_csummarize_counts(r, weighted) + "   " +
        _csummarize_cell(r[3], f, 9) + (weighted ? "  " : "   ") +
        _csummarize_cell(r[5], g, 9) + "  " + _csummarize_cell(r[6], f, 9) + "  " +
        _csummarize_cell(r[7], f, 9))
}

// Rows of the table: the caller's local columns names the variables, and
// matrix rows from .. to hold results shown + 1 on
void _csummarize_table(string scalar results, real scalar from, real scalar to,
    real scalar shown, real scalar weighted, real scalar separator, real scalar format)
{
    real matrix M
    string rowvector names
    string scalar line
    real scalar i, k
    M = st_matrix(results)
    names = tokens(st_local("columns"))
    line = "{txt}{hline 13}{c +}{hline " + (weighted ? "65" : "57") + "}\n"
    for (i = from; i <= to; i++) {
        k = shown + i - from + 1
        if (separator > 0) if (k > 1 & mod(k - 1, separator) == 0) printf(line)
        printf("{txt}%12s {c |}{res}%s\n", abbrev(names[k], 12),
            _csummarize_values(M[i, .], weighted, format ? st_varformat(names[k]) : ""))
    }
}

// A line of a title: centered in the 61 columns of the table by its bytes,
// braces shown as typed
void _csummarize_center(string scalar s)
{
    string scalar t
    real scalar pad
    pad = floor((61 - strlen(s)) / 2)
    t = subinstr(subinstr(s, "{", char(1)), "}", "{c )-}")
    t = subinstr(t, char(1), "{c -(}")
    printf("{txt}%s%s\n", (pad > 0 ? pad * " " : ""), t)
}

// summarize, detail's table of one column. name is the column's name, var
// the variable it comes from.
void _csummarize_detail(string scalar results, real scalar row, string scalar name,
    string scalar var, real scalar format)
{
    real rowvector r
    string scalar f, g, label, part, fmt, sd
    string rowvector left, right
    real scalar i, j
    r = st_matrix(results)[row, .]
    printf("\n")
    // (var is "." for a product of variables, which has no label or format)
    label = var == "." ? "" : st_varlabel(var)
    if (name != var | label == "") _csummarize_center(name)
    label = strtrim(label)
    if (label != "") {
        do {
            part = label
            label = ""
            if (ustrlen(part) > 50) {
                // break at the last blank that leaves at most 50 characters
                for (i = 51; i > 1; i--) if (usubstr(part, i, 1) == " ") break
                if (i > 1) {
                    label = strtrim(usubstr(part, i + 1, .))
                    part = strtrim(usubstr(part, 1, i - 1))
                }
                else {
                    label = usubstr(part, 51, .)
                    part = usubstr(part, 1, 50)
                }
            }
            _csummarize_center(part)
        } while (label != "")
    }
    printf("{txt}{hline 61}\n")
    if (r[1] == 0) {
        printf("{txt}no observations\n")
        return
    }
    f = "%9.0g"
    g = "%9.0g"
    if (format & var != ".") {
        fmt = st_varformat(var)
        f = _csummarize_format(fmt, 0)
        g = _csummarize_format(fmt, 1)
    }
    sd = (st_numscalar("c(stata_version)") < 17 ? "Std. Dev.    " : "Std. dev.    ")
    left = J(1, 0, "")
    for (i = 1; i <= 9; i++) {
        left = left, ("{txt}" + _csummarize_cell((1, 5, 10, 25, 50, 75, 90, 95, 99)[i], "%9.0g", 2) +
            "%%{res}    " + _csummarize_cell(r[10 + i], f, 9))
        if (i != 5) {
            j = i < 5 ? i : i - 1
            left[i] = left[i] + "      " + _csummarize_cell(r[19 + j], f, 9)
        }
    }
    right = ("Obs         {res}" + _csummarize_count(r[1], 11),
        "Sum of wgt. {res}" + (r[1] == r[2] ? _csummarize_count(r[2], 11) :
            _csummarize_cell(r[2], "%11.0gc", 11)),
        "Mean          {res}" + _csummarize_cell(r[3], f, 9),
        sd + " {res}" + _csummarize_cell(r[5], g, 9),
        "Variance      {res}" + _csummarize_cell(r[4], g, 9),
        "Skewness      {res}" + _csummarize_cell(r[9], g, 9),
        "Kurtosis      {res}" + _csummarize_cell(r[10], g, 9))
    printf("{txt}      Percentiles      Smallest\n")
    printf(left[1] + "\n")
    printf(left[2] + "\n")
    printf(left[3] + "{txt}       " + right[1] + "\n")
    printf(left[4] + "{txt}       " + right[2] + "\n\n")
    printf(left[5] + "{txt}                      " + right[3] + "\n")
    printf("{txt}                        Largest       " + right[4] + "\n")
    printf(left[6] + "\n")
    printf(left[7] + "{txt}       " + right[5] + "\n")
    printf(left[8] + "{txt}       " + right[6] + "\n")
    printf(left[9] + "{txt}       " + right[7] + "\n")
}

// The columns of the terms in local terms (fvexpand's names), for the
// plugin: local columns has a word for each, "p", "p=level" or a
// "*"-separated product, where p is a position in the plugin varlist; local
// sources holds the variables from position first on; local parents the
// variable whose label and format each term has, "." for a product.
void _csummarize_columns(real scalar first)
{
    string rowvector terms, parts, sources, columns, parents
    string scalar part, op, name, level, word
    real scalar i, j, k, dot, marked
    terms = tokens(st_local("terms"))
    sources = J(1, 0, "")
    columns = J(1, cols(terms), "")
    parents = J(1, cols(terms), "")
    for (i = 1; i <= cols(terms); i++) {
        parts = tokens(subinstr(terms[i], "#", " "))
        // a base or omitted term (every part marked) is 0 in the sample: the
        // indicator of a value no variable has
        marked = 0
        for (j = 1; j <= cols(parts); j++) {
            marked = marked + regexm(parts[j], "^([0-9]+b[^n.]*|[0-9]*c?o[^.]*)[.]")
        }
        marked = marked == cols(parts)
        for (j = 1; j <= cols(parts); j++) {
            part = parts[j]
            dot = strpos(part, ".")
            op = dot ? substr(part, 1, dot - 1) : ""
            name = dot ? substr(part, dot + 1, .) : part
            level = ""
            if (regexm(op, "^([0-9]+)(bn|b|n|o)?(.*)$")) {
                level = regexs(1)
                op = regexs(3)
            }
            // c. and o. mark a term and change no value; the rest are
            // time-series operators
            op = subinstr(subinstr(op, "co", ""), "c", "")
            if (regexm(op, "^o?(.*)$")) op = regexs(1)
            op = subinstr(op, "o", "")
            word = op == "" ? name : op + "." + name
            for (k = 1; k <= cols(sources); k++) if (sources[k] == word) break
            if (k > cols(sources)) sources = sources, word
            columns[i] = columns[i] + (j > 1 ? "*" : "") + strofreal(first + k - 1) +
                (marked ? "=8e307" : (level == "" ? "" : "=" + level))
        }
        parents[i] = cols(parts) == 1 ? name : "."
    }
    st_local("columns", invtokens(columns))
    st_local("sources", invtokens(sources))
    st_local("parents", invtokens(parents))
}
end

program define csummarize, rclass byable(onecall)
    * Evaluate _caller() before setting this program's implementation version.
    local caller = _caller()
    version 14.1
    * Factor variables are parsed only when the plain syntax fails: that also
    * leaves s() alone, which syntax changes when it allows them.
    * (macval() throughout: text typed with an escaped macro is not expanded again)
    local original `"`macval(0)'"'
    local operators 0
    capture syntax [varlist] [if] [in] [aw fw iw] [, Detail MEANonly Format ///
        SEParator(integer 5) vsquish noEMPTYcells BASElevels ALLBASElevels ///
        noFVLABel fvwrap(passthru) fvwrapon(passthru) Verbose THReads(integer 0)]
    if _rc {
        local operators 1
        local 0 `"`macval(original)'"'
        syntax [varlist(fv ts)] [if] [in] [aw fw iw] [, Detail MEANonly Format ///
            SEParator(integer 5) vsquish noEMPTYcells BASElevels ALLBASElevels ///
            noFVLABel fvwrap(passthru) fvwrapon(passthru) Verbose THReads(integer 0)]
        if "`s(fvops)'`s(tsops)'" == "" local operators 0
    }
    else if "`weight'" == "aweight" {
        * (syntax's own note, which capture swallowed)
        if regexm(`"`macval(original)'"', "\[ *w(e|ei|eig|eigh|eight)? *=") {
            di as txt "(analytic weights assumed)"
        }
    }
    if !inrange(`threads', 0, 256) {
        di as error "threads() must be between 0 and 256"
        exit 198
    }
    if "`detail'" != "" & "`meanonly'" != "" {
        di as error "only one of meanonly or detail may be specified"
        exit 198
    }
    if "`detail'" != "" & "`weight'" == "iweight" {
        di as error "iweights not allowed"
        exit 101
    }
    if _N > 2147483647 {
        di as error "csummarize: the plugin interface holds at most 2,147,483,647 observations"
        exit 920
    }
    local separator = abs(`separator')
    local timing = "`verbose'" != ""
    if `timing' quietly _ctools_clock __cs_c0
    local by
    if _by() {
        if `"`in'"' != "" {
            di as error "in may not be combined with by"
            exit 190
        }
        local by "by `_byvars'`_byrc0':"
    }
    if _by() & "`meanonly'" != "" & c(noisily) {
        * summarize still draws each group's header
        `by' _csummarize_header
        di
    }
    * quietly and capture also suppress the display: nothing is then drawn
    local show = "`meanonly'" == "" & c(noisily)
    if "`varlist'" == "" {
        * a dataset without variables: nothing happens, r() included
        return add
        exit
    }

    * ---- the sample
    local __cs_if
    local __cs_scan 0
    if `"`macval(if)'"' != "" {
        * (a command on the same line as its if is expanded again)
        local __cs_if = substr(`"`macval(if)'"', 4, .)
    }
    local in1 1
    local in2 = _N
    if "`in'" != "" {
        local range = substr("`in'", 4, .)
        gettoken in1 in2 : range, parse("/")
        local in2 = substr("`in2'", 2, .)
        if "`in2'" == "" local in2 "`in1'"
        foreach bound in in1 in2 {
            if inlist("``bound''", "f", "F") local `bound' 1
            else if inlist("``bound''", "l", "L") local `bound' = _N
            else if ``bound'' < 0 local `bound' = _N + ``bound'' + 1
        }
    }
    * (a marker costs less than the scan on small data)
    if `"`macval(__cs_if)'"' != "" & _N >= 5000 & `caller' >= 14.1 mata: _csummarize_scan()
    * Stata parses each literal once, into a temporary scalar that the plugin
    * reads exactly.
    local __cs_scalars
    if `__cs_scan' {
        foreach literal of local __cs_literals {
            tempname s
            capture version `caller': scalar `s' = `literal'
            if _rc {
                local __cs_scan 0
                continue, break
            }
            local __cs_scalars `__cs_scalars' `s'
        }
    }
    local marker
    if `"`macval(__cs_if)'"' != "" & !`__cs_scan' {
        tempvar marker
        _csummarize_mark `marker' `caller' `"`by'"' `"`in'"' `macval(__cs_if)'
        local __cs_if
        local __cs_sources
        local __cs_strings 0
    }
    if `"`macval(__cs_if)'"' == "" {
        local __cs_sources
        local __cs_strings 0
    }
    * ---- the weight: a numeric variable as it is, otherwise evaluated
    local wvar
    if "`weight'" != "" {
        local wexp = strtrim(substr(strtrim(`"`macval(exp)'"'), 2, .))
        if `: word count `macval(wexp)'' == 1 {
            capture confirm numeric variable `macval(wexp)', exact
            if !_rc local wvar `wexp'
        }
        if "`wvar'" == "" {
            * Running sums and random draws must advance only on selected rows.
            if `"`macval(__cs_if)'"' != "" {
                tempvar marker
                _csummarize_mark `marker' `caller' `"`by'"' `"`in'"' `macval(__cs_if)'
                local __cs_if
                local __cs_sources
                local __cs_strings 0
                local __cs_scan 0
            }
            local restriction
            if "`marker'" != "" local restriction if `marker'
            tempvar wvar
            quietly version `caller': `by' generate double `wvar' `macval(exp)' `restriction' `in'
        }
    }
    * Which levels a factor variable has depends on the by-group, so with
    * factor variables each group is a call of its own.
    if `operators' & _by() {
        if `"`macval(__cs_if)'"' != "" {
            tempvar marker
            _csummarize_mark `marker' `caller' `"`by'"' "" `macval(__cs_if)'
        }
        if "`marker'" != "" local marker if `marker'
        if "`weight'" != "" local wexp [`weight'=`wvar']
        foreach option in separator threads {
            local group_opts `group_opts' `option'(``option'')
        }
        `by' _csummarize_each `varlist' `marker' `wexp', `detail' `meanonly' `format' ///
            `vsquish' `emptycells' `baselevels' `allbaselevels' `fvlabel' `fvwrap' ///
            `fvwrapon' `verbose' `group_opts'
        return add
        if `show' di
        exit
    }
    * ---- the columns
    local first : word count `__cs_sources'
    local ++first
    local __cs_columns
    local terms
    local sources `varlist'
    if `operators' {
        * a level's term counts observations of the sample only
        local select `"`macval(if)'"'
        if "`marker'" != "" local select if `marker'
        * (no level is a base unless ib. names it, as in summarize)
        local fvbase = c(fvbase)
        nobreak {
            capture set fvbase off
            capture noisily break fvexpand `varlist' `macval(select)' `in'
            local rc = _rc
            local terms `r(varlist)'
            capture set fvbase `fvbase'
        }
        if `rc' exit `rc'
        mata: _csummarize_columns(`first')
        local __cs_columns `columns'
        if strpos("`sources'", ".") {
            quietly tsrevar `sources'
            local sources `r(varlist)'
        }
        local varlist `terms'
    }
    local cols : word count `varlist'

    * ---- by-variables: the plugin compares str# and numeric keys
    local bykeys
    if _by() {
        foreach v of local _byvars {
            local vtype : type `v'
            if "`vtype'" == "strL" {
                tempvar key
                quietly `by' generate byte `key' = _n == 1
                quietly replace `key' = sum(`key')
                local bykeys `key'
                continue, break
            }
            local bykeys `bykeys' `v'
        }
    }
    local position = `first' + `: word count `sources''
    local where
    if "`wvar'" != "" {
        local where weight=`position'
        local ++position
    }
    if "`marker'" != "" {
        local where `where' marker=`position'
        local ++position
    }
    if "`bykeys'" != "" {
        local where `where' by=`: word count `bykeys'' bypos=
        local comma
        foreach v of local bykeys {
            local where `where'`comma'`position'
            local ++position
            local comma ,
        }
    }
    local plugvars `__cs_sources' `sources' `wvar' `marker' `bykeys'

    * ---- compute
    capture plugin call ctools_plugin, "version"
    local __ado_protocol "11"
    if _rc | "`ctools_plugin_protocol'" != "`__ado_protocol'" _ctools_load
    local wtype = cond("`weight'" == "", "none", "`weight'")
    local width = cond("`detail'" != "", 27, 8)
    local rows 1
    if `show' {
        local rows = cond("`by'" != "", 400, min(`cols', 400))
    }
    tempname results
    matrix `results' = J(`rows', `width', .)
    local __cs_matrix `results'
    local __cs_vars `__cs_sources'
    local __cs_done
    if `__cs_strings' {
        _ctools_strw `__cs_sources'
        * one width for every plugin variable: numeric ones have 0
        local __ctools_strw `__ctools_strw'`=",0" * (`position' - `first')'
    }
    local threadopt
    if `threads' local threadopt "threads(`threads')"
    if `timing' quietly _ctools_clock __cs_c1
    local call "csummarize `threadopt' run cols=`cols' first=`first' wtype=`wtype' `where'"
    local call "`call' in1=`in1' in2=`in2' rows=`rows' `detail' `meanonly' `verbose'"
    if "`__cs_columns'" != "" local call "`call' columns=`: length local __cs_columns'"
    plugin call ctools_plugin `plugvars', "`call'"
    if "`__cs_done'" == "" {
        * the condition is outside the C grammar after all: Stata's marker
        tempvar marker
        _csummarize_mark `marker' `caller' `"`by'"' `"`in'"' `macval(__cs_if)'
        local __cs_if
        local plugvars `plugvars' `marker'
        local call "`call' marker=`position'"
        plugin call ctools_plugin `plugvars', "`call'"
    }
    if `timing' quietly _ctools_clock __cs_c2

    * ---- display
    if `show' {
        tempname window
        scalar `window' = 0
        local options window(`window') total(`__cs_results') ///
            weighted(`=inlist("`weight'", "aweight", "iweight")') separator(`separator') ///
            format(`="`format'" != ""') results(`results') `detail' `vsquish' ///
            `emptycells' `baselevels' `allbaselevels' `fvlabel' `fvwrap' `fvwrapon'
        if `operators' {
            tempname stripe
            matrix `stripe' = J(1, `cols', 0)
            matrix colnames `stripe' = `terms'
            capture _ms_build_info `stripe' `macval(select)' `in'
            _csummarize_factors `varlist', group(1) `options' stripe(`stripe') parents(`parents')
        }
        else if "`by'" == "" _csummarize_show `varlist', group(1) `options'
        else {
            `by' _csummarize_group `varlist', `options'
            di
        }
    }
    * ---- r(): the last variable's, of the last group
    if !`__cs_results' exit
    if `show' {
        if `__cs_results' > `rows' {
            plugin call ctools_plugin, "csummarize fetch from=`__cs_results' rows=1"
            plugin call ctools_plugin, "csummarize clear"
            local rows 1
        }
        else local rows `__cs_results'
    }
    local row `rows'
    * (return list shows the last one set first: summarize's order)
    if `results'[`row', 1] == 0 return scalar sum = 0
    else if "`meanonly'" != "" {
        return scalar max = `results'[`row', 7]
        return scalar min = `results'[`row', 6]
        return scalar mean = `results'[`row', 3]
        return scalar sum = `results'[`row', 8]
    }
    else {
        if "`detail'" == "" return scalar sum = `results'[`row', 8]
        else {
            local k 20
            foreach p in 99 95 90 75 50 25 10 5 1 {
                local --k
                return scalar p`p' = `results'[`row', `k']
            }
        }
        return scalar max = `results'[`row', 7]
        return scalar min = `results'[`row', 6]
        if "`detail'" != "" {
            return scalar sum = `results'[`row', 8]
            return scalar kurtosis = `results'[`row', 10]
            return scalar skewness = `results'[`row', 9]
        }
        return scalar sd = `results'[`row', 5]
        return scalar Var = `results'[`row', 4]
        return scalar mean = `results'[`row', 3]
    }
    return scalar sum_w = `results'[`row', 2]
    return scalar N = `results'[`row', 1]
    if `timing' {
        quietly _ctools_clock __cs_c3
        local groups
        if "`by'" != "" local groups `""Find by-groups" `__cs_t_groups'"'
        local second = cond("`detail'" != "", "Moments and percentiles", "Sums of squares")
        _ctools_timing csummarize, c(`groups' "Read and add up" `__cs_t_read' ///
            "`second'" `__cs_t_moments' "Setup and cleanup" `__cs_t_other') ///
            ctotal(`__cs_t_total') ///
            stata("Parse statement" `=`__cs_c1' - `__cs_c0'' ///
            "Plugin call overhead" `=`__cs_c2' - `__cs_c1' - `__cs_t_total'' ///
            "Display and r()" `=`__cs_c3' - `__cs_c2'') ///
            wall(`=`__cs_c3' - `__cs_c0'') threads(`__cs_threads') openmp(`__cs_openmp')
    }
end

* _csummarize_mark <marker> <caller> <by prefix> <in> <condition>: Stata's
* evaluation of the condition, 1 where it is true (missing counts as true).
* Errors are Stata's.
program define _csummarize_mark
    version 14.1
    gettoken marker 0 : 0
    gettoken caller 0 : 0
    gettoken by 0 : 0
    gettoken in 0 : 0
    quietly version `caller': `by' generate byte `marker' = (`macval(0)') != 0 `in'
end

* A by-group of its own, for factor variables and time-series operators
program define _csummarize_each, rclass byable(recall)
    version 14.1
    local range in `=_byn1()'/`=_byn2()'
    syntax varlist(fv ts) [if] [aw fw iw] [, *]
    local weights
    if "`weight'" != "" local weights [`weight'`exp']
    csummarize `varlist' `if' `range' `weights', `options'
    return add
end

* One by-group. Stata's by prefix draws the header before it calls this
* program, whose own statistics were computed beforehand.
program define _csummarize_group, byable(recall)
    version 14.1
    local group = _byindex()
    _csummarize_show `0' group(`group')
end

program define _csummarize_header, byable(recall)
    version 14.1
end

* The output with factor variables or time-series operators. Stata's own
* _ms_display draws the names of the rows; it shows value labels only for the
* terms of e(b), so the terms are posted there while the table is drawn.
program define _csummarize_factors, eclass
    version 14.1
    syntax anything, stripe(name) [*]
    tempname held posted
    matrix `posted' = `stripe'
    _estimates hold `held', nullok restore
    ereturn post `posted'
    _csummarize_show `anything', `options' stripe(`stripe')
end

* The output of one group: a table of all variables, or detail's table for
* each. The matrix holds a window of at most 400 rows of the results.
program define _csummarize_show
    version 14.1
    * (syntax would clear a local varlist)
    gettoken columns 0 : 0, parse(",")
    syntax, group(integer) weighted(integer) separator(integer) format(integer) ///
        results(name) window(name) total(integer) [detail vsquish noemptycells baselevels allbaselevels ///
        nofvlabel fvwrap(passthru) fvwrapon(passthru) stripe(name) parents(string)]
    local cols : word count `columns'
    local rows = rowsof(`results')
    local start = (`group' - 1) * `cols'
    if "`detail'" == "" {
        local sd = cond(c(stata_version) < 17, "Std. Dev.", "Std. dev.")
        di
        if `weighted' {
            di as txt "    Variable {c |}     Obs      Weight        Mean   `sd'       Min        Max"
            di as txt "{hline 13}{c +}{hline 65}"
        }
        else {
            di as txt "    Variable {c |}        Obs        Mean    `sd'       Min        Max"
            di as txt "{hline 13}{c +}{hline 57}"
        }
    }
    local diopts `vsquish' `emptycells' `baselevels' `allbaselevels' `fvlabel' `fvwrap' `fvwrapon'
    local done 0
    while `done' < `cols' {
        * the window that holds the next result
        local next = `start' + `done' + 1
        local low = floor((`next' - 1) / `rows') * `rows'
        _csummarize_window `results' `window' `low' `total'
        local from = `next' - `low'
        local to = min(`from' + `cols' - `done' - 1, `rows')
        if "`detail'" != "" {
            forvalues i = `from'/`to' {
                local k = `done' + `i' - `from' + 1
                local name : word `k' of `columns'
                local parent `name'
                if "`stripe'" != "" local parent : word `k' of `parents'
                mata: _csummarize_detail("`results'", `i', "`name'", "`parent'", `format')
            }
        }
        else if "`stripe'" == "" {
            mata: _csummarize_table("`results'", `from', `to', `done', `weighted', `separator', `format')
        }
        else {
            forvalues i = `from'/`to' {
                local k = `done' + `i' - `from' + 1
                quietly _ms_display, element(`k') `diopts'
                if !r(output) continue
                * (counting the rows not shown, as summarize does)
                if `separator' > 0 & `k' > 1 & mod(`k' - 1, `separator') == 0 {
                    di as txt "{hline 13}{c +}{hline `=cond(`weighted', 65, 57)'}"
                }
                _ms_display, element(`k') `diopts'
                local note `r(note)'
                local fmt
                local parent : word `k' of `parents'
                if `format' & "`parent'" != "." local fmt : format `parent'
                if "`note'" == "" {
                    mata: printf("{res}%s\n", _csummarize_values( ///
                        st_matrix("`results'")[`i', .], `weighted', "`fmt'"))
                }
                else {
                    mata: printf("{res}%s{txt}   `note'\n", _csummarize_counts( ///
                        st_matrix("`results'")[`i', .], `weighted'))
                }
            }
        }
        local done = `done' + `to' - `from' + 1
    }
end

* _csummarize_window <matrix> <scalar> <low> <results>: make the matrix hold the
* results from low + 1 on. The scalar is the low it holds now.
program define _csummarize_window
    version 14.1
    args matrix window low total
    if `low' == scalar(`window') exit
    local __cs_matrix `matrix'
    local rows = min(rowsof(`matrix'), `total' - `low')
    plugin call ctools_plugin, "csummarize fetch from=`=`low' + 1' rows=`rows'"
    scalar `window' = `low'
end

* ctools-helpers:begin (generated by scripts/sync_release.py from src/ado; edit those files)
* Private monotonic timestamp in seconds; no public Stata timer IDs.
program define _ctools_clock
    version 14.1
    args target
    tempname held
    _return hold `held'
    capture noisily {
        * Once registered, this plugin stays loaded for the Stata session.
        * Resolve its path and check its protocol only on first use (or
        * after discard), rather than searching the ado-path at every lap.
        capture plugin call ctools_clock_plugin, "clock"
        if _rc {
            _ctools_load
            capture program ctools_clock_plugin, plugin using("`__ctools_plugin'")
            if _rc != 0 & _rc != 110 exit _rc
            plugin call ctools_clock_plugin, "clock"
        }
    }
    local rc = _rc
    _return restore `held'
    if `rc' exit `rc'
    c_local `target' `ctools_clock_value'
end

* Shared plugin loader and identity contract
program define _ctools_load
    version 14.1
    * Not rclass, and findfile's r() is undone, so the caller's r() survives;
    * identity comes back through c_local.
    local __os = c(os)
    local __machine = c(machine_type)
    local __is_mac = 0
    if "`__os'" == "MacOSX" {
        local __is_mac = 1
    }
    else if strpos(lower("`__machine'"), "mac") > 0 {
        local __is_mac = 1
    }

    local __plugin = ""
    if "`__os'" == "Windows" {
        local __plugin "ctools_windows.plugin"
    }
    else if `__is_mac' {
        local __is_arm = 0
        if strpos(lower("`__machine'"), "apple") > 0 | strpos(lower("`__machine'"), "arm") > 0 | strpos(lower("`__machine'"), "silicon") > 0 {
            local __is_arm = 1
        }
        if `__is_arm' == 0 & !strpos(lower("`__machine'"), "intel") & !strpos(lower("`__machine'"), "x86") {
            tempfile __archfile
            quietly shell uname -m > "`__archfile'" 2>&1
            tempname __fh
            file open `__fh' using "`__archfile'", read text
            file read `__fh' __archline
            file close `__fh'
            capture erase "`__archfile'"
            if strpos("`__archline'", "arm64") > 0 {
                local __is_arm = 1
            }
        }
        if `__is_arm' {
            local __plugin "ctools_mac_arm.plugin"
        }
        else {
            local __plugin "ctools_mac_x86.plugin"
        }
    }
    else if "`__os'" == "Unix" {
        local __plugin "ctools_linux.plugin"
    }
    else {
        local __plugin "ctools.plugin"
    }

    * The ado/plugin argument protocol, stamped from config/release.json.
    local __ado_protocol "11"
    local __reinstall `"net install ctools, from("https://raw.githubusercontent.com/mdroste/stata-ctools/main/build") replace"'

    tempname __rhold
    _return hold `__rhold'
    capture findfile `__plugin'
    local __found = (_rc == 0)
    local __path `"`r(fn)'"'
    _return restore `__rhold'
    local __wanted "`__plugin'"
    if !`__found' & "`__plugin'" != "ctools.plugin" local __plugin "ctools.plugin"
    capture program ctools_plugin, plugin using("`__plugin'")
    local __load_rc = _rc
    if `__load_rc' != 0 & `__load_rc' != 110 {
        di as error "ctools: could not load the plugin `__plugin'"
        di as error `"  Stata reports c(os) "`__os'" and c(machine_type) "`__machine'"; ctools selected `__wanted'."'
        if `__found' di as error `"  The plugin file is `__path'."'
        else di as error "  `__wanted' was not found on the ado-path; reinstall ctools."
        di as error "  Stata's plugin loader reported:"
        capture noisily program ctools_plugin, plugin using("`__plugin'")
        if "`__os'" == "Unix" & !`__is_mac' {
            di as error "  The distribution Linux plugin needs x86-64 and glibc 2.17 or later; OpenMP is linked statically."
            di as error "  Run ldd -r on the plugin to inspect missing libraries or symbols."
        }
        else if `__is_mac' {
            di as error "  On macOS, check that the plugin is the notarized ctools release and is not quarantined."
        }
        di as error "  See https://github.com/mdroste/stata-ctools/blob/main/docs/INSTALLATION.md#troubleshooting"
        exit `__load_rc'
    }
    local ctools_plugin_hdfe_screen
    local ctools_plugin_hdfe_markout
    local ctools_plugin_hdfe_fvlevels
    capture plugin call ctools_plugin, "version"
    local __id_rc = _rc
    if `__id_rc' | "`ctools_plugin_protocol'" != "`__ado_protocol'" {
        local __has = cond("`ctools_plugin_protocol'" == "", "none", "`ctools_plugin_protocol'")
        di as error "ctools: the plugin `__plugin' does not match the installed ado files."
        local __ident = cond("`ctools_plugin_version'" == "", "", " (plugin version `ctools_plugin_version', revision `ctools_plugin_revision')")
        di as error "  The ado files need plugin protocol `__ado_protocol'; the loaded plugin reports `__has'`__ident'."
        di as error "  Reinstall ctools so its ado files and plugins come from the same release:"
        di as error `"    `__reinstall'"'
        di as error "  Then restart Stata, because a plugin stays loaded until Stata exits."
        exit 9
    }
    * Stata keeps a loaded plugin until it exits: ctools, update checks this
    * (Windows cannot replace a loaded plugin file)
    global CTOOLS_PLUGIN_LOADED 1
    c_local __ctools_plugin "`__plugin'"
    c_local __ctools_plugin_version "`ctools_plugin_version'"
    c_local __ctools_plugin_revision "`ctools_plugin_revision'"
    c_local __ctools_plugin_protocol "`ctools_plugin_protocol'"
    c_local __ctools_plugin_hdfe_screen = ("`ctools_plugin_hdfe_screen'" == "1")
    c_local __ctools_plugin_hdfe_markout = ("`ctools_plugin_hdfe_markout'" == "1")
    c_local __ctools_plugin_hdfe_fvlevels = ("`ctools_plugin_hdfe_fvlevels'" == "1")
    capture confirm number 0
end

* _ctools_strw — set string width metadata for ctools flat buffer optimization
* 
* Usage:  _ctools_strw varlist
* 
* Sets local __ctools_strw in CALLER's scope containing comma-separated
* string variable widths (0 = numeric or strL, >0 = str width e.g. 17 for str17).
* The ctools C plugin reads this local automatically via SF_macro_use
* to enable flat buffer string I/O (eliminates per-string strlen, memcpy,
* and arena atomic CAS overhead).
* 
* Example:
* _ctools_strw `allvars'
* plugin call ctools_plugin `allvars', "mycommand args"
* * C plugin automatically detects __ctools_strw local

capture mata: mata drop _ctools_strw_list()
mata:
void _ctools_strw_list()
{
    string rowvector names, widths
    string scalar type
    real scalar j

    names = tokens(st_local("varlist"))
    widths = J(1, cols(names), "0")
    for (j = 1; j <= cols(names); j++) {
        type = st_vartype(names[j])
        if (substr(type, 1, 3) == "str" & type != "strL")
            widths[j] = substr(type, 4, .)
    }
    st_local("__strw", invtokens(widths, ","))
}
end

program define _ctools_strw
    syntax varlist
    mata: _ctools_strw_list()
    c_local __ctools_strw `__strw'
end

* ctools: the timing breakdown that verbose displays
* _ctools_timing <title> [, C(rows) CTOTal(#) STata(rows) WALL(#) INFO(rows)
*     THReads(#) OPENmp(#)]
* draws the layout every ctools command uses for verbose:
*
*     -------------------------------------------------------
*     <title> timing breakdown:
*     -------------------------------------------------------
*       C plugin internals:
*         Data load:                0.0012 sec
*       -----------------------------------------------------
*         C plugin total:           0.0012 sec
*
*       Stata overhead:
*         Pre-plugin setup:         0.0010 sec
*       -----------------------------------------------------
*         Stata overhead total:     0.0010 sec
*     -------------------------------------------------------
*         Wall clock total:         0.0022 sec
*     -------------------------------------------------------
*
*       Observations:             2000
*
*       Thread diagnostics:
*         OpenMP enabled:                1
*         Max threads available:        16
*     -------------------------------------------------------
*
* c() and stata() hold "label" seconds pairs; each seconds is one number
* (empty or missing shows as 0), optionally followed by a note in
* parentheses shown after it, as in "IRLS loop" 0.31 "(5 iterations)". A
* label that starts with spaces is part of the row above it: it is indented
* by those spaces and left out of the section total. ctotal() defaults to the sum of the C rows and wall() to the
* two totals; give them when the rows do not add up to the measured total.
* The C section is shown when c() or ctotal() is given, the Stata section
* when stata() is. info() holds "label" "value" pairs shown below the totals,
* and threads() (with openmp()) adds the thread diagnostics. Display only:
* r(), s() and e() are left alone.
program define _ctools_timing
    version 14.1
    syntax anything(name=title) [, C(string asis) CTOTal(string) STata(string asis) ///
        WALL(string) INFO(string asis) THReads(string) OPENmp(string)]
    local csum 0
    local ssum 0
    di as text ""
    di as text "{hline 55}"
    di as text `"`title' timing breakdown:"'
    di as text "{hline 55}"
    local hasc = `"`c'"' != "" | "`ctotal'" != ""
    if `hasc' {
        di as text "  C plugin internals:"
        _ctools_timing_rows csum `c'
        if "`ctotal'" == "" local ctotal `csum'
        di as text "  {hline 53}"
        _ctools_timing_rows csum "C plugin total" `ctotal'
    }
    if `"`stata'"' != "" {
        if `hasc' di as text ""
        di as text "  Stata overhead:"
        _ctools_timing_rows ssum `stata'
        di as text "  {hline 53}"
        _ctools_timing_rows ssum "Stata overhead total" `ssum'
    }
    if "`wall'" == "" local wall = `csum' + `ssum'
    di as text "{hline 55}"
    _ctools_timing_rows wall "Wall clock total" `wall'
    di as text "{hline 55}"
    if `"`info'"' != "" {
        di as text ""
        while `"`info'"' != "" {
            gettoken label info : info
            gettoken value info : info
            di as text `"  `label':"' _col(29) as result `"`value'"'
        }
    }
    if "`threads'" != "" {
        di as text ""
        di as text "  Thread diagnostics:"
        if "`openmp'" != "" di as text "    OpenMP enabled:" _col(29) as result %8.0f `openmp'
        di as text "    Max threads available:" _col(29) as result %8.0f `threads'
        di as text "{hline 55}"
    }
end

* _ctools_timing_rows <total> ["label" seconds ["(note)"] ...] shows the rows
* of one section and puts the sum of its top-level seconds in the caller's
* <total>.
program define _ctools_timing_rows
    version 14.1
    gettoken total 0 : 0
    local sum 0
    while `"`0'"' != "" {
        gettoken label 0 : 0
        gettoken value 0 : 0
        if "`value'" == "" | "`value'" == "." local value 0
        local note
        gettoken next rest : 0
        if substr(`"`next'"', 1, 1) == "(" {
            local note `"  `next'"'
            local 0 `"`rest'"'
        }
        local name = strltrim(`"`label'"')
        local indent = strlen(`"`label'"') - strlen(`"`name'"')
        if !`indent' local sum = `sum' + `value'
        di as text _col(`=5 + `indent'') `"`name':"' _col(29) as result %8.4f `value' ///
            " sec" as text `"`note'"'
    }
    c_local `total' `sum'
end
* ctools-helpers:end
