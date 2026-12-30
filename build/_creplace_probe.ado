*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! Private helper for a data-dependent integer promotion.
program define _creplace_probe
    version 14.1
    args type caller first end seed copy expr condition
    local functions : e(functions)
    if `: list posof "sample" in functions' exit
    local last = min(`first' + 255, `end')
    if `copy' {
        local source `expr'
        local kind : type `source'
        if substr("`kind'", 1, 3) == "str" exit
    }
    else {
        * Evaluate only the prefix. Unselected rows cannot cause widening.
        tempvar source
        local kind double
        local changed = c(changed)
        capture mata: (void) st_addvar("double", st_local("source"), 1)
        if _rc exit
        if "`condition'" != "" local selection "if `condition'"
        quietly replace `source' = . in `first'/`last'
        capture quietly version `caller': replace `source' = `expr' `selection' in `first'/`last'
        if _rc {
            drop `source'
            mata: st_updata(`changed')
            exit
        }
    }

    * Check the first observation directly. Only the earliest value
    * outside the current type can settle promotion.
    local lo = cond("`type'" == "byte", -127, cond("`type'" == "int", -32767, -2147483647))
    local hi = cond("`type'" == "byte", 100, cond("`type'" == "int", 32740, 2147483620))
    local row `first'
    scalar `seed' = `source'[`row']
    if `seed' >= . | (inrange(`seed', `lo', `hi') & `seed' == int(`seed')) {
        * The running sum is zero until the first value that does not fit.
        * Count preceding rows, including missing values and gaps.
        tempname held
        _return hold `held'
        capture count if sum(`source' < . & (!inrange(`source', `lo', `hi') | ///
            `source' != int(`source'))) == 0 in `first'/`last'
        if _rc local row = `last' + 1
        else local row = `first' + r(N)
        _return restore `held'
        if `row' <= `last' scalar `seed' = `source'[`row']
    }
    if !`copy' {
        drop `source'
        mata: st_updata(`changed')
    }
    if `row' > `last' exit
    * An integer step must cover the entire source type. A later
    * fraction could otherwise widen an intermediate long to double.
    if `seed' == int(`seed') & inrange(`seed', -2147483647, 2147483620) {
        if "`kind'" != "int" & ("`kind'" != "long" | inrange(`seed', -32767, 32740)) exit
    }
    c_local widen `row'
end
