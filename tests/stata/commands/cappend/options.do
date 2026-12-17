* cappend's options against append's: keep() as append parses it (wildcards,
* abbreviations, ranges), force, generate() (with a file variable of the
* same name, and past 100 files), compat(append), threads() and verbose.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/rollback_helpers.do"
do "tests/stata/lib/cappend_helpers.do"
set seed 20261216

tempfile m u u2

quietly {
    clear
    set obs 2500
    gen a1 = _n
    gen bb = -_n
    gen Bb = 2 * _n
    gen c_x = runiform()
    gen c_y = runiform()
    gen str6 d = "d" + string(mod(_n, 99))
    gen byte e = mod(_n, 3)
    save `u', replace
    clear
    set obs 40
    gen bb = 1
    gen c_x = 2
    gen str2 d = "m"
    gen z = 9
    save `m', replace
}
* keep() is parsed against the file as a varlist: wildcards, abbreviations,
* ranges and parentheses; the kept variables come in the file's order
foreach k in "a1" "a" "b" "bb Bb" "c*" "c_?" "*b" "?" "_all" "*" "a1-c_x" "(a1) e" ///
    "c_x a*" "d e a1" "e-e" {
    _cappend_parity, files(`u') master(`m') opts(keep(`k')) testname("keep(`k')")
}
_cappend_parity, files(`u' `u') master(`m') opts(keep(c* d)) testname("keep(), two files")
* abbreviations follow set varabbrev
set varabbrev off
_cappend_parity, files(`u') master(`m') opts(keep(a)) rc(111) testname("keep(a), varabbrev off")
set varabbrev on

* force: a string variable meets a numeric one (both ways), and the values
* of the other kind are missing or empty; later files still promote
quietly {
    use `u', clear
    tostring bb, replace force
    gen double d2 = 1
    save `u2', replace
    clear
    set obs 30
    gen bb = _n
    gen d = _n
    gen str1 d2 = "m"
    save `m', replace
}
_cappend_parity, files(`u2') master(`m') opts(force) testname("force, both directions")
_cappend_parity, files(`u2' `u') master(`m') opts(force) testname("force, two files")
_cappend_parity, files(`u2') master(`m') rc(106) testname("string and numeric without force")

* generate(): the file's own variable of that name is overwritten by the
* file numbers (append's replace), after its type has promoted the marker
quietly {
    use `u', clear
    keep in 1/40
    keep bb c_x d
    save `m', replace
    use `u', clear
    gen double src = 3.5
    save `u2', replace
}
_cappend_parity, files(`u2' `u') master(`m') opts(generate(src)) testname("generate(), file has src")
_cappend_parity, files(`u' `u2') master(`m') opts(generate(src)) testname("generate(), second file has src")
quietly {
    use `u', clear
    gen str3 src = "abc"
    save `u2', replace
}
_cappend_parity, files(`u2') master(`m') opts(generate(src) force) ///
    testname("generate(), file has string src, force")
* (append's error, after which append drops the marker and goes on; see
* errors.do)
_cappend_parity, files(`u2') master(`m') opts(generate(src)) route(any) ///
    testname("generate(), file has string src")
_cappend_parity, files(`u' `u2' `u') master(`m') opts(generate(src)) rc(111) route(any) ///
    testname("generate(), file with string src between others")
* generate() with a file without observations: append's replace in the empty
* range after the last observation fails (r(198))
quietly {
    use `u', clear
    drop if 1
    save `u2', replace
}
_cappend_parity, files(`u2') master(`m') opts(generate(src)) rc(198) ///
    testname("generate(), file without observations")
_cappend_parity, files(`u' `u2' `u') master(`m') opts(generate(src)) rc(198) ///
    testname("generate(), a file without observations between others")
_cappend_parity, files(`u2') master(`m') testname("file without observations, no generate()")

* generate() past 100 files: the marker widens from byte to int
quietly {
    clear
    set obs 3
    gen x = _n
    save `u2', replace
    clear
    set obs 2
    gen x = 0
    save `m', replace
}
local many
forvalues j = 1/101 {
    local many `"`many' "`u2'""'
}
_cappend_parity, files(`many') master(`m') opts(generate(src)) testname("generate(), 101 files")

* compat(append) runs append itself; threads() and verbose change nothing
quietly use `u', clear
quietly keep in 1/10
quietly save `m', replace
_cappend_parity, files(`u') master(`m') copts(compat(append)) route(any) testname("compat(append)")
_cappend_parity, files(`u') master(`m') opts(gen(g)) copts(compat(append)) route(any) ///
    testname("compat(append) generate()")
_cappend_parity, files(`u') master(`m') copts(threads(1)) testname("threads(1)")
_cappend_parity, files(`u') master(`m') copts(threads(4) verbose) testname("threads(4) verbose")
_cappend_parity, files(`u') master(`m') copts(snapshot) testname("snapshot")
_cappend_parity, files(`u') master(`m') copts(fast) testname("fast")

* abbreviations of the options
_cappend_parity, files(`u') master(`m') opts(gen(src) nol nonote) testname("option abbreviations")

print_summary "cappend options"
global CTOOLS_TEST_COMPLETE "checks"
