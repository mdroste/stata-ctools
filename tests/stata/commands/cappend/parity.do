* cappend against Stata's append: every storage-type pairing, strings of
* every width, extended missing values, several files, empty datasets, wide
* and long data, and thread counts. Each case compares the whole resulting
* dataset with append's (values bit for bit, types, formats, labels, notes,
* characteristics, sort marker, c(changed), r()); see cappend_helpers.do.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/rollback_helpers.do"
do "tests/stata/lib/cappend_helpers.do"
which append
set seed 20261216

tempfile m u u2 u3

* Every numeric storage type against every other: the result takes the
* wider type (long and float give double) and every value and missing value
* of the using file arrives exactly.
local numeric byte int long float double
foreach mt of local numeric {
    foreach ut of local numeric {
        quietly {
            clear
            set obs 3000
            _cappend_var x `ut', ext
            gen long id = _n
            save `u', replace
            clear
            set obs 400
            _cappend_var x `mt', ext
            save `m', replace
        }
        _cappend_parity, files(`u') master(`m') testname("numeric: master `mt', using `ut'")
    }
}

* The route each pairing takes: without the template when the master's type
* is at least as wide (no variable changes), else after append of the template
quietly {
    clear
    set obs 3000
    gen byte b = mod(_n, 50)
    gen float f = _n / 3
    gen str4 s = "abcd"
    save `u', replace
    clear
    set obs 10
    gen double b = 1
    gen double f = 2
    gen str9 s = "m"
    save `m', replace
}
_cappend_parity, files(`u') master(`m') route(same) testname("wider master: no template")
_cappend_parity, files(`u') master(`m') opts(nolabel nonotes force) route(same) ///
    testname("wider master, nolabel nonotes force: no template")
_cappend_parity, files(`u') master(`m') opts(keep(b f s)) route(template) ///
    testname("wider master, keep(): template")
_cappend_parity, files(`m') master(`u') route(template) testname("narrower master: template")

* Several variables widen at once, in another order in the file than in the
* master, one of them the sort key, with labels, notes and characteristics
quietly {
    clear
    set obs 2500
    gen double c = runiform()
    gen str30 s = "widened " + string(_n)
    gen long b = _n * 1000
    gen float a = _n / 4
    gen int k = mod(_n, 300)
    save `u', replace
    clear
    set obs 600
    gen byte a = mod(_n, 100)
    gen int k = _n
    gen str4 s = "m"
    gen byte b = 1
    gen x = _n
    gen float c = _n
    label define la 1 "one"
    label values a la
    label variable a "the master's a"
    note a: a note on a
    char a[c] "a char"
    format a %4.0f
    format s %-6s
    sort k
    save `m', replace
}
_cappend_parity, files(`u') master(`m') route(template) testname("five variables widen at once")
* (the second file widens nothing more: no template)
_cappend_parity, files(`u' `u') master(`m') opts(generate(g)) ///
    testname("five variables widen, two files, generate()")
* A file that widens variables and adds new ones: the plugin copies the
* widened ones, then the template's append adds the new ones (labels,
* notes, characteristics and formats on them, a sort order in the file)
tempfile unew
quietly {
    use `u', clear
    gen byte nb = mod(_n, 3)
    gen str7 ns = "new " + string(mod(_n, 99))
    gen double nd = _n / 3
    replace nd = .z in 7
    label define lnb 0 "zero" 1 "one" 2 "two"
    label values nb lnb
    label variable ns "a new string"
    format nd %10.3f
    note nd: a note on nd
    char ns[origin] "the file"
    sort ns nb
    save `unew', replace
}
_cappend_parity, files(`unew') master(`m') route(template) ///
    testname("widened and new variables")
_cappend_parity, files(`unew' `u' `unew') master(`m') route(any) opts(generate(g)) ///
    testname("widened and new variables, generate()")
_cappend_parity, files(`unew') master(`m') route(template) opts(nolabel nonotes) ///
    testname("widened and new variables, nolabel nonotes")

* Strings: widening str#, str# of full width (no terminator in the file),
* empty values, UTF-8, and the formats append gives a widened variable.
foreach pair in "str3 str5" "str5 str3" "str1 str2045" "str2045 str1" "str10 str10" ///
    "str20 str244" "str244 str2045" {
    gettoken mt ut : pair
    local ut = strtrim("`ut'")
    quietly {
        clear
        set obs 2500
        _cappend_var s `ut'
        save `u', replace
        clear
        set obs 300
        _cappend_var s `mt'
        format s %-12s
        save `m', replace
    }
    _cappend_parity, files(`u') master(`m') testname("strings: master `mt', using `ut'")
}

* A variable the master lacks, of every type, comes after the master's
* variables in the file's order, missing (or empty) on the master's rows.
quietly {
    clear
    set obs 5000
    foreach t in byte int long float double str7 str300 {
        _cappend_var v_`t' `t', ext
    }
    gen double shared = runiform()
    save `u', replace
    clear
    set obs 777
    gen double shared = -_n
    gen str4 own = "m"
    save `m', replace
}
_cappend_parity, files(`u') master(`m') testname("new variables of every type")

* Several files: promotions build on each other (byte, then int, then
* double), variables appear file by file, and each file's rows follow.
quietly {
    clear
    set obs 2000
    gen int x = _n - 1000
    gen str2 s = "u1"
    gen a = 1
    save `u', replace
    clear
    set obs 1500
    gen double x = _n / 7
    gen str12 s = "second file"
    gen b = 2
    save `u2', replace
    clear
    set obs 1
    gen byte x = 5
    gen str1 s = "m"
    save `u3', replace
    clear
    set obs 900
    gen byte x = mod(_n, 100)
    gen str1 s = "m"
    save `m', replace
}
_cappend_parity, files(`u' `u2' `u3') master(`m') testname("three files, promotions build up")
_cappend_parity, files(`u3' `u' `u3' `u2') master(`m') testname("four files, one repeated")

* Small files (under 100,000 values) go to append itself
quietly {
    clear
    set obs 900
    gen double x = runiform()
    gen str3 s = "abc"
    save `u2', replace
}
_cappend_parity, files(`u2' `u' `u2') master(`m') route(auto) testname("small files, by size")
_cappend_parity, files(`u2' `u2') master(`m') opts(generate(g)) route(auto) ///
    testname("small files, by size, generate()")
* The small-file rules (fewer than 80,000 values): a file that changes no
* variable goes to the plugin, except below 20,000 values onto fewer than
* 10,000 observations; one that needs the template goes to append, unless
* the plugin copies the variables it widens
tempfile big mid msmall usame uwide unote u40k
quietly {
    clear
    set obs 300000
    gen double x = runiform()
    gen str3 s = "abc"
    save `big', replace
    keep in 1/50000
    save `mid', replace
    keep in 1/20000
    save `u40k', replace
    keep in 1/900
    save `msmall', replace
    keep in 1/500
    replace x = -_n
    save `usame', replace
    note: a note
    save `unote', replace
    clear
    set obs 500
    gen double x = _n
    gen str3 s = "w"
    recast str5 s
    replace s = "wider"
    save `uwide', replace
}
_cappend_parity, files(`usame') master(`msmall') route(auto:native) testname("small file, small master")
_cappend_parity, files(`u40k') master(`msmall') route(auto:same) ///
    testname("file of 40,000 values, no change, small master")
_cappend_parity, files(`usame') master(`mid') route(auto:same) ///
    testname("small file, no change, master of 50,000")
_cappend_parity, files(`usame' `usame') master(`big') route(auto:same) ///
    testname("small files, no change, master of 300,000")
_cappend_parity, files(`usame' `usame') master(`big') route(auto:same) opts(generate(g)) ///
    testname("small files, no change, master of 300,000, generate()")
_cappend_parity, files(`unote') master(`big') route(auto:native) ///
    testname("small file with a note: append")
_cappend_parity, files(`uwide') master(`mid') route(auto:template) ///
    testname("small file that widens a variable: the plugin")
_cappend_parity, files(`uwide' `usame' `unote') master(`mid') route(auto) ///
    testname("small files, mixed routes")
* Files that change no variable and hold the same variables are filled by
* one plugin call: each file's own storage types (narrower than the
* master's), a different variable list or order, or a file that changes a
* variable ends the group
tempfile unarrow usub uorder
quietly {
    use `usame', clear
    recast float x
    replace x = _n
    save `unarrow', replace
    keep x
    save `usub', replace
    use `usame', clear
    order s x
    save `uorder', replace
}
_cappend_parity, files(`usame' `unarrow' `usame') master(`mid') route(same) ///
    testname("files waiting: narrower types")
_cappend_parity, files(`usame' `usub' `usub' `usame') master(`mid') route(same) ///
    opts(generate(g)) testname("files waiting: variable lists differ")
_cappend_parity, files(`usame' `uorder' `usame') master(`mid') route(same) ///
    testname("files waiting: variable order differs")
_cappend_parity, files(`usame' `usame' `uwide' `usame' `unote' `usame') master(`mid') ///
    route(any) opts(generate(g)) testname("files waiting, then a template, then append")

* Empty datasets: an empty master (no variables), a master with variables and
* no observations, a file without observations (it still adds variables and
* promotions), and both empty.
quietly {
    clear
    set obs 0
    gen double x = .
    gen str9 s = ""
    gen newv = .
    save `u2', replace
    clear
    save `u3', emptyok replace
}
* (append loads a file into an empty dataset as use does: append itself)
tempfile empty
quietly {
    clear
    save `empty', emptyok
}
_cappend_parity, files(`u') master(`empty') route(native) testname("empty master")
_cappend_parity, files(`u' `u') master(`empty') route(any) testname("empty master, two files")
quietly {
    clear
    set obs 0
    gen byte x = .
    gen str1 s = ""
    save `m', replace
}
_cappend_parity, files(`u') master(`m') testname("master without observations")
_cappend_parity, files(`u2') master(`m') testname("both without observations")
quietly {
    clear
    set obs 40
    gen byte x = _n
    gen str1 s = "m"
    save `m', replace
}
_cappend_parity, files(`u2') master(`m') testname("using without observations")
* (a file without variables goes to append)
_cappend_parity, files(`u3') master(`m') route(native) testname("using without variables")
_cappend_parity, files(`u2' `u' `u2') master(`m') testname("empty file between others")
* observations without variables: they stay, missing in the file's variables
quietly {
    clear
    set obs 25
    save `m', replace emptyok
}
_cappend_parity, files(`u') master(`m') testname("master with observations, no variables")

* Long data, through every worker: 200,000 rows of every type
quietly {
    clear
    set obs 200000
    foreach t in byte int long float double str3 str18 {
        _cappend_var w_`t' `t', ext
    }
    save `u', replace
    keep in 1/20000
    foreach t in byte int long float {
        recast double w_`t'
    }
    save `m', replace
}
_cappend_parity, files(`u') master(`m') testname("200,000 rows, default threads")
_cappend_parity, files(`u') master(`m') copts(threads(1)) testname("200,000 rows, threads(1)")
_cappend_parity, files(`u') master(`m') copts(threads(3)) testname("200,000 rows, threads(3)")
_cappend_parity, files(`u' `u') master(`m') opts(gen(src)) copts(threads(2)) ///
    testname("200,000 rows twice, generate(), threads(2)")

* Wide data: 80 variables of mixed types, half of them new to the master
quietly {
    clear
    set obs 30000
    forvalues j = 1/80 {
        local t : word `=mod(`j', 6) + 1' of byte int long float double str11
        _cappend_var z`j' `t'
    }
    save `u', replace
    keep in 1/500
    keep z1-z40
    save `m', replace
}
_cappend_parity, files(`u') master(`m') testname("80 variables, 40 new")

* Variables in another order than the master's, and names that differ only
* in case
quietly {
    clear
    set obs 1000
    gen c = _n
    gen B = -_n
    gen b = _n * 2
    gen a = 3
    save `u', replace
    clear
    set obs 10
    gen a = 1
    gen b = 2
    gen c = 3
    save `m', replace
}
_cappend_parity, files(`u') master(`m') testname("another variable order, names by case")

* File names: without the .dta extension, with spaces in the path, quoted
quietly {
    clear
    set obs 3000
    gen double x = runiform()
    gen str5 s = "q"
    local dir = c(tmpdir)
    save `"`dir'/cappend test file.dta"', replace
    save `"`dir'/cappend_noext.dta"', replace
    clear
    set obs 5
    gen double x = 1
    save `m', replace
}
_cappend_parity, files("`dir'/cappend test file.dta") master(`m') testname("path with spaces")
_cappend_parity, files("`dir'/cappend_noext") master(`m') testname("name without .dta")
_cappend_parity, files("`dir'/cappend_noext" `"`dir'/cappend test file"') master(`m') ///
    testname("two quoted names")
* a leading ~ is the home directory (reached here through .. up to the root)
local home : environment HOME
if c(os) != "Windows" & substr(`"`home'"', 1, 1) == "/" & substr(`"`dir'"', 1, 1) == "/" {
    local up = "~" + (length(`"`home'"') - length(subinstr(`"`home'"', "/", "", .))) * "/.."
    _cappend_parity, files(`"`up'`dir'/cappend_noext"') master(`m') testname("name from ~")
}
capture erase `"`dir'/cappend test file.dta"'
capture erase `"`dir'/cappend_noext.dta"'

* e(sample): the master's observations keep theirs, appended ones are out
do "tests/stata/lib/esample_helpers.do"
quietly {
    sysuse auto, clear
    keep in 1/30
    save `u', replace
}
capture program drop _cappend_es_setup
program define _cappend_es_setup
    quietly sysuse auto, clear
    quietly regress price weight if foreign == 0
    quietly estimates store m2
    quietly regress price mpg weight if rep78 > 2
    quietly estimates store m1
end
_ctools_esample_case, setup(_cappend_es_setup) native(append using `u') ///
    ctools(cappend using `u') testname("e(sample) after cappend")

print_summary "cappend parity"
global CTOOLS_TEST_COMPLETE "checks"
