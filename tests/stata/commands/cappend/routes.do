* What the plugin does not write goes to append itself, file by file, with
* the same result: files with strL variables, string variables the master
* holds as strL, datasets in formats before 118 (Stata 13 and older), frame
* alias variables (Stata 18), and files mixed with ones the plugin appends.
* Also cappend in a frame other than the default.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/rollback_helpers.do"
do "tests/stata/lib/cappend_helpers.do"
set seed 20261216

tempfile m u ustrl uold
quietly {
    clear
    set obs 3000
    gen double x = runiform()
    gen str12 s = "u" + string(_n)
    gen byte b = mod(_n, 7)
    save `u', replace
    gen strL big = s * 3
    replace big = "" in 1/10
    save `ustrl', replace
    clear
    set obs 60
    gen float x = _n
    gen str2 s = "m"
    save `m', replace
}
* a file with a strL variable
_cappend_parity, files(`ustrl') master(`m') route(native) testname("file with a strL")
_cappend_parity, files(`ustrl') master(`m') opts(keep(x s)) route(native) ///
    testname("file with a strL, not kept")
* the master holds the string variable as a strL
quietly {
    use `m', clear
    recast strL s
    save `m', replace
}
_cappend_parity, files(`u') master(`m') route(native) testname("master's strL meets a str#")
* files mixed: the plugin, append, the plugin
quietly {
    use `m', clear
    recast str2 s
    save `m', replace
}
_cappend_parity, files(`u' `ustrl' `u') master(`m') route(any) opts(generate(src)) ///
    testname("plugin, append, plugin")
* after a strL arrives, a later file's str# of that name goes to append
_cappend_parity, files(`ustrl' `u') master(`m') route(any) testname("strL, then str#")

* datasets in older formats
foreach v in 13 12 11 {
    quietly {
        use `u', clear
        saveold `uold', version(`v') replace
    }
    _cappend_parity, files(`uold') master(`m') route(native) testname("format of Stata `v'")
    _cappend_parity, files(`u' `uold') master(`m') route(any) ///
        testname("format of Stata `v' after a current file")
}

* frames: cappend appends to the current frame only
if c(stata_version) >= 16 {
    capture frame drop cappend_other
    frame create cappend_other
    frame cappend_other {
        quietly use `m', clear
        _cappend_parity, files(`u') testname("in another frame")
    }
    frame drop cappend_other
}

* frame alias variables (Stata 18): the master's alias of a file's variable
if c(stata_version) >= 18 {
    capture frame drop cappend_link
    frame create cappend_link
    frame cappend_link {
        quietly set obs 60
        quietly gen long id = _n
        quietly gen double b = _n * 10
    }
    quietly use `m', clear
    quietly gen long id = _n
    quietly frlink m:1 id, frame(cappend_link)
    quietly fralias add b, from(cappend_link)
    _cappend_parity, files(`u') route(native) rc(-3) testname("master has an alias variable")
    frame drop cappend_link
}

print_summary "cappend routes"
global CTOOLS_TEST_COMPLETE "checks"
