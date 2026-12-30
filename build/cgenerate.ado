*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! original: Stata's generate (built in)
*! original: see help cgenerate for details

* generate in C. The plugin (src/cgenerate, with the expression engine of
* src/ctools_expr.c that creplace shares) evaluates the expression and fills
* the new variable; this file parses the statement, creates the variable,
* attaches the value label, moves the variable for before()/after() and
* prints generate's message.
*
* Routes to Stata's generate, silently, as creplace does: datasets below the
* size crossover, expressions outside the C grammar (other functions,
* abbreviated variable names, user scalars, strL), by: with in, version
* control before 14.1, compat(generate), and e(sample) set in a dataset
* without variables (_cgenerate_undo). A refused expression is refused
* before anything is written; a numeric statement whose new variable already
* exists is dropped again (data and c(changed) as before) and generate runs.
*
* Plugin contract (src/cgenerate/cgenerate_impl.h): numeric results are one
* call ("fill") into the new variable (with strings involved and no storage
* type, a parse-only "probe" first says whether the result is numeric); a
* string result is "eval" (values kept in the plugin), then the variable is
* created with its final width, then "store". Random-number functions
* continue c(rngstate) (mt64 only), which the plugin returns in
* __cg_rngstate for set rngstate once the variable is in place. __cg_exact
* selects the math mode: 1 is exact (generate's bits), 0 is fast (ctools'
* kernels for exp(), ln(), sin() and the like; __cg_lanes reports their
* lane width).
* _cgenerate_parse(): one Mata pass over the caller's locals anything
* ([type] newvar[:lblname] = exp) and if. Sets type, name, lbl, strtype,
* __cg_expr, __cg_if, __cg_ok (the statement's form is one the plugin takes)
* and, from the expression and condition, __cg_scan (0: not for the C
* grammar), __cg_sources (the variables named, once each, every one an
* exact name), __cg_strings (one is a string), __cg_quotes (a string
* literal), __cg_rng (a random-number function), __cg_normal (a call to
* rnormal()) and __cg_literals (the
* texts of decimal, exponent and 16-digit or longer literals, once each).
* Names followed by "(" must be functions of the C grammar; compound quotes,
* macro characters, abbreviations, scalars and strL variables are refused.
* _cgenerate_minimum(): the size crossover of the caller's command line
* (local 0) in local minimum, whether it has a comma in __cg_comma, and
* whether it can skip splitting qualifiers and options in __cg_simple.
* For a simple in qualifier it also sets anything, __cg_in1 and __cg_in2.
* _cgenerate_native(): the caller's local native, the statement without
* cgenerate's own options, from what syntax left in its locals.
* These read the statement through st_local(): its string literals can hold a
* dollar sign or left quote, which would be expanded again, or start with an
* apostrophe, which would end a compound-quoted copy. For the same reason the
* ado code copies it with : copy local and passes it on through macval().
* _cgenerate_strvar(): __cg_hasstr is 1 when a name in the caller's
* right-hand side (outside string literals and not followed by "(")
* is a string variable. Cheaper than the full parse, for statements below
* their minimum size that only strings would put in C.
capture mata: mata drop _cgenerate_minimum()
capture mata: mata drop _cgenerate_native()
capture mata: mata drop _cgenerate_strvar()
capture mata: mata drop _cgenerate_parse()
capture mata: mata drop _cgenerate_isvar()
mata:
// Whether name is a variable, unabbreviated. Not _st_varindex() or st_nvar():
// where a variable was created after e(sample), which Stata keeps as a hidden
// variable, those first move e(sample) to the end and so rewrite every
// observation.
real scalar _cgenerate_isvar(string scalar name)
{
    return(!_stata("confirm variable " + name + ", exact", 1))
}
void _cgenerate_minimum(real scalar by)
{
    string scalar s, bounds, lower, upper
    real scalar minimum, pos, slash, first, last, n, simple
    s = st_local("0")
    simple = !sum(strpos(s, (",", "if", "in", char(34))))
    minimum = 100000
    if (sum(strpos(s, ("rnormal", "runiformint", "rexponential", "rlogistic", char(34)))))
        minimum = 20000
    else if (strpos(s, "runiform")) minimum = 30000
    else if (by) minimum = 150000
    else if (sum(strpos(s, ("[", "sum(", " if ")))) minimum = 35000
    else if (strpos(s, "(")) minimum = 50000
    else if ((pos = strpos(s, " in "))) {
        minimum = 120000
        // The unqualified expression and an ordinary in range can be
        // split here. Leave options, other bounds and errors to syntax.
        bounds = strtrim(substr(s, pos + 4, .))
        if (!strpos(s, ",") & regexm(bounds, "^([1-9][0-9]*|f|l)(/([1-9][0-9]*|l))?$")) {
            n = st_nobs()
            slash = strpos(bounds, "/")
            lower = slash ? substr(bounds, 1, slash - 1) : bounds
            upper = slash ? substr(bounds, slash + 1, .) : lower
            first = lower == "f" ? 1 : (lower == "l" ? n : strtoreal(lower))
            last = slash ? (upper == "l" ? n : strtoreal(upper)) : first
            if (first >= 1 & first <= last & last <= n) {
                simple = 1
                st_local("anything", substr(s, 1, pos - 1))
                st_local("__cg_in1", strtrim(strofreal(first, "%12.0f")))
                st_local("__cg_in2", strtrim(strofreal(last, "%12.0f")))
                if (n < 135000 & last - first < 20000) st_local("__cg_short", "1")
            }
        }
    }
    st_local("minimum", strofreal(minimum))
    st_local("__cg_comma", strofreal(strpos(s, ",") > 0))
    st_local("__cg_simple", strofreal(simple))
}
void _cgenerate_native()
{
    string scalar options
    options = st_local("options")
    st_local("native", st_local("anything") + " " + st_local("if") + " " +
        st_local("in") + (options == "" ? "" : ", " + options))
}
void _cgenerate_strvar()
{
    string scalar s, token
    real rowvector c
    real scalar i, j, k, n, found
    s = st_local("0")
    n = strlen(s)
    c = ascii(s)
    found = 0
    i = strpos(s, "=") + 1
    while (i <= n & !found) {
        if (c[i] == 34) {
            for (j = i + 1; j <= n; j++) if (c[j] == 34) break
            i = j + 1
        }
        else if ((c[i] >= 65 & c[i] <= 90) | (c[i] >= 97 & c[i] <= 122) | c[i] == 95) {
            for (j = i; j <= n; j++) {
                if (!((c[j] >= 65 & c[j] <= 90) | (c[j] >= 97 & c[j] <= 122) |
                    (c[j] >= 48 & c[j] <= 57) | c[j] == 95)) break
            }
            for (k = j; k <= n; k++) if (c[k] != 32) break
            if (k > n | c[min((k, n))] != 40) {
                token = substr(s, i, j - i)
                if (token != "_n" & token != "_N" & token != "_pi")
                    if (_cgenerate_isvar(token)) found = st_isstrvar(token)
            }
            i = j
        }
        else i++
    }
    st_local("__cg_hasstr", strofreal(found))
}
void _cgenerate_parse()
{
    string rowvector sources, literals, lhs, fields
    string scalar all, s, token, type, name, lbl, vtype, functions, random
    real rowvector c
    real scalar eq, colon, f, i, j, k, n, ok, scan, strings, quotes, rng
    real scalar fraction, exponent, strtype, hasnormal
    all = st_local("anything")
    eq = strpos(all, "=")
    lhs = tokens(strtrim(substr(all, 1, eq - 1)))
    type = ""
    name = ""
    lbl = ""
    if (cols(lhs)) name = lhs[cols(lhs)]
    if (cols(lhs) == 2) type = lhs[1]
    colon = strpos(name, ":")
    if (colon) {
        lbl = substr(name, colon + 1, .)
        name = substr(name, 1, colon - 1)
    }
    fields = (strtrim(substr(all, eq + 1, .)), substr(st_local("if"), 4, .))
    ok = eq > 1 & (cols(lhs) == 1 | cols(lhs) == 2) & fields[1] != "" &
        regexm(name, "^[A-Za-z_][A-Za-z_0-9]*$") &
        strlen(fields[1]) + strlen(fields[2]) <= 8000
    if (ok & colon) ok = regexm(lbl, "^[A-Za-z_][A-Za-z_0-9]*$")
    // str# is read as bytes; strL results are generate's (the plugin
    // interface cannot write strL values)
    strtype = 0
    if (ok & type != "") {
        if (regexm(type, "^str([0-9]+)$")) {
            strtype = 1
            ok = strtoreal(regexs(1)) >= 1 & strtoreal(regexs(1)) <= 2045
        }
        else if (type == "str") strtype = 1
        else ok = anyof(("byte", "int", "long", "float", "double"), type)
    }
    // a storage type alone is not a name (generate: too few variables), and
    // generate refuses _all and _se, which st_addvar would create
    if (ok) ok = !regexm(name, "^(byte|int|long|float|double|str[0-9]*|strL|_all|_se)$")
    st_local("type", type)
    st_local("name", name)
    st_local("lbl", lbl)
    st_local("strtype", strofreal(strtype))
    st_local("__cg_expr", fields[1])
    st_local("__cg_if", fields[2])
    st_local("__cg_ok", strofreal(ok))
    random = " runiform runiformint rnormal rexponential rlogistic "
    functions = random + "abs sqrt floor ceil int sign exp ln log log10 logit " +
        "invlogit upper strupper lower strlower trim strtrim ltrim strltrim rtrim " +
        "strrtrim strlen length missing min max inrange cond round mod inlist sum " +
        "substr strpos sin cos atan atan2 sinh cosh ln1p log1p ln1m log1m expm1 " +
        "invcloglog "
    sources = J(1, 0, "")
    literals = J(1, 0, "")
    scan = ok
    strings = 0
    quotes = 0
    rng = 0
    hasnormal = 0
    for (f = 1; f <= 2 & scan; f++) {
        s = fields[f]
        n = strlen(s)
        if (!n) continue
        c = ascii(s)
        i = 1
        while (i <= n & scan) {
            if (c[i] == 34) {
                quotes = 1
                for (j = i + 1; j <= n; j++) if (c[j] == 34) break
                if (j > n) scan = 0
                else if (j < n) if (c[j + 1] == 39) scan = 0
                i = j + 1
            }
            else if (c[i] == 96 | c[i] == 36) scan = 0
            else if ((c[i] >= 65 & c[i] <= 90) | (c[i] >= 97 & c[i] <= 122) | c[i] == 95) {
                for (j = i; j <= n; j++) {
                    if (!((c[j] >= 65 & c[j] <= 90) | (c[j] >= 97 & c[j] <= 122) |
                        (c[j] >= 48 & c[j] <= 57) | c[j] == 95)) break
                }
                token = substr(s, i, j - i)
                // (a blank before the parenthesis is an error in generate)
                if (j <= n & c[min((j, n))] == 40) {
                    if (!strpos(functions, " " + token + " ")) scan = 0
                    else if (strpos(random, " " + token + " ")) {
                        rng = 1
                        if (token == "rnormal") hasnormal = 1
                    }
                }
                else if (token != "_n" & token != "_N" & token != "_pi" &
                    !anyof(sources, token)) {
                    if (!_cgenerate_isvar(token)) scan = 0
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
                        (c[j] >= 48 & c[j] <= 57) | c[j] == 95 | c[j] == 46) scan = 0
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
    }
    st_local("__cg_scan", strofreal(scan))
    st_local("__cg_sources", invtokens(sources))
    st_local("__cg_strings", strofreal(strings))
    st_local("__cg_quotes", strofreal(quotes))
    st_local("__cg_rng", strofreal(rng))
    st_local("__cg_normal", strofreal(hasnormal))
    st_local("__cg_literals", invtokens(literals))
}
end

program define cgenerate, byable(onecall)
    * Evaluate _caller() before setting this program's implementation version.
    local caller = _caller()
    version 14.1
    local by
    if _by() local by "by `_byvars'`_byrc0':"
    if !inlist("$CTOOLS_EXACT", "", "on", "off") {
        di as error "global CTOOLS_EXACT must be on or off; run ctools, exact(on) or ctools, exact(off)"
        exit 198
    }
    * The size crossover, from benchmarks/cgenerate.do (route c, 12 ctools
    * threads): plain numeric statements break even with generate near
    * 100,000 observations (120,000 with in), by-groups near 150,000.
    * Functions win from
    * 50,000, conditions, subscripts and running sums from 35,000, runiform()
    * from 30,000, the other random-number functions and anything with
    * strings from 20,000. String variables show only in the scan, so every
    * statement of 20,000 observations or more is scanned, and one below
    * its minimum then runs generate. Below 20,000, generate runs without
    * parsing unless options must be removed.
    local route "$CTOOLS_cgenerate_route"
    mata: _cgenerate_minimum(`=_by()')
    if "`route'" == "" & !`__cg_comma' & (_N < min(`minimum', 20000) | `caller' < 14.1 | "`__cg_short'" == "1") {
        version `caller': `by' generate `macval(0)'
        exit
    }
    * With a hidden e(sample), creating an empty column already costs
    * about as much as generate's plain arithmetic (benchmarks/cgenerate.do,
    * esample). Leave that single pass to generate.
    local postest 0
    if inlist(`minimum', 100000, 120000) & "`route'" == "" {
        local functions : e(functions)
        local postest = `: list posof "sample" in functions' > 0
    }
    if "`route'" == "" & !`__cg_comma' & (_N < `minimum' | `postest') {
        mata: _cgenerate_strvar()
        if !`__cg_hasstr' {
            version `caller': `by' generate `macval(0)'
            exit
        }
        local minimum 20000
    }
    * (CTOOLS_cgenerate_route: validation hook. "c" skips the size crossover
    * and records the route taken in CTOOLS_cgenerate_used; "native" runs
    * generate.)
    if "`route'" != "" global CTOOLS_cgenerate_used generate
    * No remaining qualifiers or options to split. The expression parser still
    * checks every name and literal before the plugin runs.
    local native : copy local 0
    if `__cg_simple' {
        if "`__cg_in1'" == "" local anything : copy local 0
        local threads 0
    }
    else {
        capture syntax anything(equalok) [if] [in] ///
            [, Verbose THReads(integer 0) COMPat(string) EXact *]
        if _rc {
            version `caller': `by' generate `macval(native)'
            exit
        }
        if !inlist(`"`macval(compat)'"', "", "generate") {
            di as error "cgenerate: compat() must be compat(generate)"
            exit 198
        }
        if !inrange(`threads', 0, 256) {
            di as error "cgenerate: threads() must be between 0 and 256"
            exit 198
        }
        mata: _cgenerate_native()
    }
    * exact (or global CTOOLS_EXACT on, from ctools, exact(on)): the C
    * library's math functions, as generate calls them, for generate's bits.
    * Otherwise ctools' own kernels compute exp(), ln(), sin() and the like
    * within 2 ulp (src/ctools_fastmath.h).
    local __cg_exact = "`exact'" != "" | "$CTOOLS_EXACT" == "on"
    local timing = "`verbose'" != ""
    if `timing' quietly _ctools_clock __cg_c0
    if `"`compat'"' != "" | "`route'" == "native" | `caller' < 14.1 | _N > 2147483647 | ///
        _N == 0 | ("`route'" != "c" & _N < min(`minimum', 20000)) | ///
        ("`by'" != "" & `"`in'"' != "") | (c(k) == 0 & "`: e(functions)'" != "") {
        if `timing' quietly _ctools_clock __cg_c1
        version `caller': `by' generate `macval(native)'
        if `timing' _cgenerate_timing, start(`__cg_c0') parsed(`__cg_c1')
        exit
    }

    * [type] newvar[:lblname] = exp, its form checked and the expression
    * and condition scanned in one Mata pass (_cgenerate_parse): the
    * variables named, each exactly; decimal, exponent and long integer
    * literals; string literals and function names, all outside the C
    * grammar refused.
    mata: _cgenerate_parse()
    if `__cg_ok' {
        capture confirm new variable `name'
        local __cg_ok = !_rc
    }
    * (the second syntax resets if and in: keep them first)
    local inrange `"`in'"'
    local before
    local after
    if `__cg_ok' & `"`macval(options)'"' != "" {
        local 0 `", `macval(options)'"'
        capture syntax [, Before(varname) After(varname)]
        local __cg_ok = !_rc & ("`before'" == "" | "`after'" == "")
    }
    local in `"`inrange'"'
    if `__cg_strings' {
        local minimum = min(`minimum', 20000)
        local postest 0
    }
    local __cg_rngstate
    local native_normal 0
    if `__cg_rng' & "`c(rng_current)'" == "mt64" {
        local __cg_rngstate `"`c(rngstate)'"'
        * A legacy versioned seed can change the normal acceptance test
        * while leaving rng_current and rngstate identical. The first
        * draw at seed 986843 distinguishes the two rules. Probe only a
        * seeded mt64 stream (index 0139 means uninitialized) and always
        * restore it, including on an error or Break, before dispatch.
        if `__cg_normal' & "`route'" != "c" & `__cg_scan' {
            local native_normal 1
            if strlen("`__cg_rngstate'") == 5011 & substr("`__cg_rngstate'", 1, 3) == "XAA" & ///
                substr("`__cg_rngstate'", -8, 4) != "0139" {
                nobreak {
                    capture quietly set seed 986843
                    if !_rc capture local native_normal = rnormal() != -1.46550863f5d39X+000
                    quietly set rngstate `__cg_rngstate'
                }
            }
        }
    }
    if !`__cg_ok' | !`__cg_scan' | `postest' | `native_normal' | (`__cg_rng' & "`c(rng_current)'" != "mt64") | ///
        ("`route'" != "c" & _N < `minimum') {
        if `timing' quietly _ctools_clock __cg_c1
        version `caller': `by' generate `macval(native)'
        if `timing' _cgenerate_timing, start(`__cg_c0') parsed(`__cg_c1')
        exit
    }
    * Stata parses each literal once, into a temporary scalar that the
    * plugin reads exactly, so no second decimal-to-binary parser is needed.
    local __cg_scalars
    foreach literal of local __cg_literals {
        tempname s
        capture version `caller': scalar `s' = `literal'
        if _rc {
            if `timing' quietly _ctools_clock __cg_c1
            version `caller': `by' generate `macval(native)'
            if `timing' _cgenerate_timing, start(`__cg_c0') parsed(`__cg_c1')
            exit
        }
        local __cg_scalars `__cg_scalars' `s'
    }
    local sources `__cg_sources'
    local strings `__cg_strings'
    local hasquote `__cg_quotes'
    local bypos
    local strby 0
    local plugvars `sources'
    if "`by'" != "" {
        foreach v of local _byvars {
            local vtype : type `v'
            if "`vtype'" == "strL" {
                if `timing' quietly _ctools_clock __cg_c1
                version `caller': `by' generate `macval(native)'
                if `timing' _cgenerate_timing, start(`__cg_c0') parsed(`__cg_c1')
                exit
            }
            if substr("`vtype'", 1, 3) == "str" local strby 1
            local plugvars : list plugvars | v
        }
    }
    if "`__cg_in1'" == "" {
        local __cg_in1 1
        local __cg_in2 = _N
    }
    if `"`in'"' != "" {
        local range = substr("`in'", 4, .)
        gettoken first last : range, parse("/")
        local last = substr("`last'", 2, .)
        if "`last'" == "" local last "`first'"
        foreach bound in first last {
            if "``bound''" == "f" local `bound' 1
            else if "``bound''" == "l" local `bound' = _N
            else local `bound' = real("``bound''")
            if ``bound'' < 0 local `bound' = _N + ``bound'' + 1
        }
        if missing(`first', `last') | `first' < 1 | `last' > _N | `first' > `last' {
            if `timing' quietly _ctools_clock __cg_c1
            version `caller': `by' generate `macval(native)'
            if `timing' _cgenerate_timing, start(`__cg_c0') parsed(`__cg_c1')
            exit
        }
        local __cg_in1 `first'
        local __cg_in2 `last'
    }
    local numeric = !`hasquote' & !`strings' & !`strtype'
    local threadopt
    if `threads' local threadopt "threads(`threads')"
    local verb
    if `timing' local verb verbose
    * (CTOOLS_cgenerate_fault: validation hook. "write" fails the plugin call
    * after it has written every row; "break" stops, as Break would, after
    * the variable is created.)
    local fault "$CTOOLS_cgenerate_fault"
    local faultopt = cond("`fault'" == "write", "fault", "")
    local __ado_protocol "12"
    capture plugin call ctools_plugin, "version"
    if _rc | "`ctools_plugin_protocol'" != "`__ado_protocol'" {
        _ctools_load
    }
    * A numeric result of string inputs is filled in one pass too: a numeric
    * storage type says so, otherwise the plugin's parse does (probe).
    if !`numeric' & !`strtype' {
        if "`type'" != "" local numeric 1
        else {
            local __cg_vars `plugvars'
            local __cg_bypos
            local __cg_type auto
            local __cg_kind
            capture plugin call ctools_plugin `plugvars', "cgenerate probe"
            if _rc | "`__cg_kind'" == "" {
                if `timing' quietly _ctools_clock __cg_c1
                version `caller': `by' generate `macval(native)'
                if `timing' _cgenerate_timing, start(`__cg_c0') parsed(`__cg_c1')
                exit
            }
            local numeric = "`__cg_kind'" == "num"
        }
    }
    local changed0 = c(changed)
    local __cg_done 0

    if `numeric' {
        if "`type'" == "" local type = c(type)
        local __cg_type `type'
        local __cg_vars "1 `plugvars'"
        if "`by'" != "" {
            foreach v of local _byvars {
                local p : list posof "`v'" in plugvars
                local bypos `bypos' `=`p' + 1'
            }
        }
        local __cg_bypos `bypos'
        if `strings' | `strby' {
            _ctools_strw `plugvars'
            local __ctools_strw "0,`__ctools_strw'"
        }
        if `timing' quietly _ctools_clock __cg_c1
        local rc 0
        nobreak {
            _cgenerate_create `type' `name' `timing'
            if `created' {
                capture noisily plugin call ctools_plugin `name' `plugvars', ///
                    "cgenerate `threadopt' fill `verb' `faultopt'"
                local rc = _rc
                if "`fault'" == "break" local rc 1
                if `rc' | !`__cg_done' _cgenerate_undo `name' `changed0'
                else if `__cg_rng' set rngstate `__cg_rngstate'
            }
            else mata: st_updata(`changed0')
        }
        if `rc' exit `rc'
        if !`__cg_done' {
            if `timing' quietly _ctools_clock __cg_c1
            version `caller': `by' generate `macval(native)'
            if `timing' _cgenerate_timing, start(`__cg_c0') parsed(`__cg_c1')
            exit
        }
    }
    else {
        local __cg_type = cond("`type'" == "", "auto", "`type'")
        local __cg_vars `plugvars'
        if "`by'" != "" {
            foreach v of local _byvars {
                local p : list posof "`v'" in plugvars
                local bypos `bypos' `p'
            }
        }
        local __cg_bypos `bypos'
        if (`strings' | `strby') & "`plugvars'" != "" _ctools_strw `plugvars'
        if `timing' quietly _ctools_clock __cg_c1
        capture noisily plugin call ctools_plugin `plugvars', "cgenerate `threadopt' eval `verb'"
        if _rc exit _rc
        if !`__cg_done' {
            if `timing' quietly _ctools_clock __cg_c1
            version `caller': `by' generate `macval(native)'
            if `timing' _cgenerate_timing, start(`__cg_c0') parsed(`__cg_c1')
            exit
        }
        if "`__cg_kind'" == "str" {
            if "`type'" == "" | "`type'" == "str" local type str`=max(`__cg_width', 1)'
        }
        else if "`type'" == "" local type = c(type)
        local __cg_type `type'
        local __cg_done 0
        local rc 0
        nobreak {
            _cgenerate_create `type' `name' `timing'
            if `created' {
                capture noisily plugin call ctools_plugin `name', ///
                    "cgenerate `threadopt' store `verb' `faultopt'"
                local rc = _rc
                if "`fault'" == "break" local rc 1
                if `rc' | !`__cg_done' _cgenerate_undo `name' `changed0'
                else if `__cg_rng' set rngstate `__cg_rngstate'
                if !`rc' & !`__cg_done' local rc 198
            }
            else mata: st_updata(`changed0')
        }
        if `rc' {
            capture plugin call ctools_plugin, "cgenerate discard"
            exit `rc'
        }
        if !`__cg_done' {
            capture plugin call ctools_plugin, "cgenerate discard"
            if `timing' quietly _ctools_clock __cg_c1
            version `caller': `by' generate `macval(native)'
            if `timing' _cgenerate_timing, start(`__cg_c0') parsed(`__cg_c1')
            exit
        }
    }
    if "`lbl'" != "" & "`__cg_kind'" != "str" label values `name' `lbl', nofix
    if "`before'`after'" != "" {
        if `timing' quietly _ctools_clock __cg_c2
        if "`before'" != "" order `name', before(`before')
        else order `name', after(`after')
        if `timing' {
            quietly _ctools_clock __cg_c3
            local __cg_t_order = `__cg_c3' - `__cg_c2'
        }
    }
    if `__cg_nmiss' & c(noisily) {
        local count : display %20.0gc `__cg_nmiss'
        local count = strtrim("`count'")
        local plural = cond(`__cg_nmiss' == 1, "value", "values")
        di as text "(`count' missing `plural' generated)"
    }
    if "`route'" != "" global CTOOLS_cgenerate_used c
    if `timing' {
        local math = cond(`__cg_exact', "exact", "fast, `__cg_lanes' lanes")
        if "`__cg_t_free'" != "" local __cg_t_setup = `__cg_t_setup' + `__cg_t_free'
        if "`sources'" == "" local __cg_t_load
        _cgenerate_timing, start(`__cg_c0') parsed(`__cg_c1') ///
            setup(`__cg_t_setup') groups(`__cg_t_groups') load(`__cg_t_load') ///
            rand(`__cg_t_rand') sums(`__cg_t_sums') eval(`__cg_t_eval') ///
            store(`__cg_t_store') create(`__cg_t_create') order(`__cg_t_order') ///
            threads(`__cg_threads') math(`math')
    }
end

* Create the variable for the plugin to fill; the caller's local created says
* whether Stata did. st_addvar leaves the new variable unfilled, which costs
* next to nothing. But Stata keeps e(sample) as a hidden variable behind the
* others, and st_addvar rewrites every observation to put the new variable
* before it. generate leaves e(sample) where it is; with in 1 it evaluates one
* observation and only fills the others. At 1 million observations that takes
* 2 ms with 5 doubles and 5 with 40, the rewrite 5 and up to 25
* (benchmarks/cgenerate.do, case esample, times the command). The last
* argument asks for the seconds verbose shows. Called inside nobreak.
program define _cgenerate_create
    version 14.1
    args type name timing
    local esample : e(functions)
    if `timing' quietly _ctools_clock t0
    local created 0
    if `: list posof "sample" in esample' {
        if substr("`type'", 1, 3) == "str" capture generate `type' `name' = "" in 1
        else capture generate `type' `name' = . in 1
        local created = !_rc
    }
    if !`created' {
        capture mata: (void) st_addvar(st_local("type"), st_local("name"), 1)
        local created = !_rc
    }
    c_local created `created'
    if `timing' {
        quietly _ctools_clock t1
        c_local __cg_t_create = `t1' - `t0'
    }
end

* Drop the variable _cgenerate_create made and put c(changed) back. Stata
* discards the observations, the data label and the dataset's characteristics
* (its notes) along with the last variable, so a dataset that had none gets
* them back here. e(sample) goes too and is not restored: with it, cgenerate
* leaves such a dataset to generate. Called inside nobreak.
program define _cgenerate_undo
    version 14.1
    args name changed
    if c(k) > 1 drop `name'
    else {
        local n = _N
        local label : data label
        local chars : char _dta[]
        local i 0
        foreach c of local chars {
            local ++i
            mata: st_local("char`i'", st_global("_dta[`c']"))
        }
        drop `name'
        quietly set obs `n'
        label data `"`macval(label)'"'
        * Stata lists the characteristic set last first
        forvalues j = `i'(-1)1 {
            local c : word `j' of `chars'
            mata: st_global("_dta[`c']", st_local("char`j'"))
        }
    }
    mata: st_updata(`changed')
end

* verbose: the timing breakdown (_ctools_timing). start() and parsed() are
* clock readings, before and after the statement is parsed; the others are
* seconds, empty for a step this statement does not have, which is not shown;
* nor are setup and creating the variable when they round to 0.0000. Without
* setup() Stata's generate ran the statement. The plugin loads, evaluates and
* stores in one pass and divides that pass's wall time in proportion to its
* threads' work (cg_share in src/cgenerate). The last Stata row is what the
* others leave of the wall clock. Display only.
program define _cgenerate_timing
    version 14.1
    quietly _ctools_clock now
    syntax, start(real) parsed(real) [setup(string) groups(string) ///
        load(string) rand(string) sums(string) eval(string) store(string) ///
        create(string) order(string) threads(string) math(string)]
    local wall = `now' - `start'
    local parse = `parsed' - `start'
    local stata `""Parse statement" `parse'"'
    if "`setup'" == "" {
        _ctools_timing cgenerate, stata(`stata' "Stata's generate" `=`now' - `parsed'') ///
            wall(`wall') info("Route" "generate")
        exit
    }
    local rows
    local total 0
    foreach row in `""Setup and cleanup" setup"' `""Find by-groups" groups"' ///
        `""Data load" load"' `""Random draws" rand"' `""Running sums" sums"' ///
        `""Evaluate" eval"' `""Data store" store"' {
        gettoken label step : row
        local step = strtrim("`step'")
        if "``step''" == "" continue
        local total = `total' + ``step''
        if "`step'" != "setup" | ``step'' >= .00005 local rows `"`rows' "`label'" ``step''"'
    }
    local rest = `wall' - `parse' - `total' - `create'
    if `create' >= .00005 local stata `"`stata' "Create variable" `create'"'
    if "`order'" != "" {
        local rest = `rest' - `order'
        local stata `"`stata' "Order variables" `order'"'
    }
    _ctools_timing cgenerate, c(`rows') ctotal(`total') ///
        stata(`stata' "Plugin call, message" `=max(`rest', 0)') wall(`wall') ///
        info("Route" "C" "Math" "`math'") threads(`threads')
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
    local __ado_protocol "12"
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
