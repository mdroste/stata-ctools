* cappend against append: what besides the values a file brings or does not
* bring into the master. Value-label definitions (the master's win, labels
* of variables the file keeps are copied, nolabel), variable labels and
* formats (the master's win, widened strings), notes (those the master
* already has are left out, nonotes), characteristics, the data label, the
* sort marker and c(changed). Each case compares the whole dataset and its
* metadata with append's (cappend_helpers.do).
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/rollback_helpers.do"
do "tests/stata/lib/cappend_helpers.do"
set seed 20261216

tempfile m u u2

* A file with labels, notes and characteristics on shared and new variables
quietly {
    clear
    set obs 3000
    gen x = mod(_n, 4)
    gen y = mod(_n, 3)
    gen z = runiform()
    gen w = mod(_n, 2)
    gen int d = 20000 + _n
    gen str8 s = "u" + string(_n)
    replace x = .a in 5
    label define lx 1 "one (using)" 2 "two (using)" 3 "three (using)" .a "refused (using)"
    label define ly 1 "y one" 2 "y two"
    label define lw 0 "zéro" 1 "un"
    label define unattached 1 "nobody uses this"
    label values x lx
    label values y ly
    label values w lw
    label variable x "x in the using file"
    label variable z "z in the using file"
    label variable w "w, new to the master"
    format z %9.3f
    format w %4.0f
    format d %td
    char x[source] "using x"
    char w[source] "using w"
    char _dta[source] "using data"
    char _dta[onlyusing] "only in the using file"
    note: using note one
    note: a note both have
    note: using note one
    note x: using note on x
    note w: using note on w
    label data "the using file"
    sort y x
    save `u', replace
}
quietly {
    clear
    set obs 250
    gen byte x = mod(_n, 5)
    gen y = 1
    gen float z = -_n
    gen str3 s = "m"
    gen int d = _n
    label define lx 1 "one (master)" 4 "four (master)"
    label values x lx
    label variable x "x in the master"
    format z %6.1f
    format d %8.0g
    char x[source] "master x"
    char _dta[source] "master data"
    note: master note
    note: a note both have
    note x: master note on x
    label data "the master"
    save `m', replace
}
_cappend_parity, files(`u') master(`m') testname("labels, notes, characteristics")
_cappend_parity, files(`u') master(`m') opts(nolabel) testname("nolabel")
_cappend_parity, files(`u') master(`m') opts(nonotes) testname("nonotes")
_cappend_parity, files(`u') master(`m') opts(nolabel nonotes) testname("nolabel nonotes")
_cappend_parity, files(`u' `u') master(`m') testname("the same file twice: notes not repeated")
_cappend_parity, files(`u') master(`m') opts(keep(s d)) testname("keep(): labels of unkept variables")

* Two files that define the same new label differently: the first stays
quietly {
    use `u', clear
    label define lw 0 "second file zero" 7 "seven", replace
    label define lnew 1 "new in file two"
    gen v = 1
    label values v lnew
    note: second file note
    char _dta[source] "second file data"
    save `u2', replace
}
_cappend_parity, files(`u' `u2') master(`m') testname("two files define a label")
_cappend_parity, files(`u2' `u') master(`m') opts(nolabel) testname("two files, nolabel")

* An empty master takes the file's labels, notes and characteristics but not
* its data label or sort order
tempfile empty
quietly {
    clear
    save `empty', emptyok
}
_cappend_parity, files(`u') master(`empty') route(native) testname("empty master: metadata")
_cappend_parity, files(`u' `u2') master(`empty') route(any) testname("empty master: two files")
_cappend_parity, files(`u' `u2') master(`empty') opts(generate(g)) ///
    testname("empty master, generate()")

* The master's label name is attached but not defined; the file defines it
* (append copies the definition and leaves the master's display format)
quietly {
    clear
    set obs 20
    gen x = 1
    label values x ly
    format x %9.0g
    save `m', replace
}
_cappend_parity, files(`u') master(`m') testname("master attaches a label the file defines")

* A file's variable attaches a label the master defines with long texts
quietly {
    clear
    set obs 20
    gen q = 1
    label define lw 0 "a long label text from the master" 1 "x"
    save `m', replace
}
_cappend_parity, files(`u') master(`m') testname("file's new variable, master's label")

* String formats when a string variable widens: the alignment stays, the
* width follows the new type (strL: %9s)
foreach fmt in "%9s" "%-9s" "%3s" "%-3s" "%30s" "%~12s" {
    quietly {
        clear
        set obs 5
        gen str3 s = "abc"
        format s `fmt'
        save `m', replace
    }
    _cappend_parity, files(`u') master(`m') testname("str3 `fmt' widened to str8")
}
* numeric promotion keeps the master's format
quietly {
    clear
    set obs 5
    gen byte z = 1
    format z %5.0f
    gen byte d = 2
    save `m', replace
}
_cappend_parity, files(`u') master(`m') testname("promoted numerics keep their formats")

* The sort marker: append drops it, even for a file without observations;
* c(changed) is 1 afterwards
quietly {
    clear
    set obs 0
    gen x = .
    gen y = .
    save `u2', replace
    clear
    set obs 100
    gen x = _n
    gen y = -_n
    sort x
    save `m', replace
}
_cappend_parity, files(`u') master(`m') route(template) testname("sorted master")
_cappend_parity, files(`u2') master(`m') testname("sorted master, file without observations")
* a file that changes no variable skips the template; the marker still goes
quietly {
    use `m', clear
    keep in 1/50
    save `u2', replace
}
_cappend_parity, files(`u2') master(`m') route(same) testname("sorted master, same variables")
_cappend_parity, files(`u2' `u2') master(`m') route(same) copts(threads(2)) ///
    testname("sorted master, same variables, two files")
quietly {
    use `m', clear
    sort y x
    save `m', replace
}
_cappend_parity, files(`u2') master(`m') route(same) testname("sorted by two, same variables")
* a note, a characteristic or a value label attached to a variable in the
* file needs the template; a label attached to none append does not copy
foreach extra in "note: a note" "char x[c] one" "label values x l" "label define l 1 one" {
    quietly {
        use `u2', clear
        if "`extra'" == "label values x l" label define l 1 "one"
        `extra'
        save `u', replace
    }
    local how = cond("`extra'" == "label define l 1 one", "same", "template")
    _cappend_parity, files(`u') master(`m') route(`how') testname("sorted master, file has `extra'")
}
* value labels the master defines already: append keeps the master's
* definitions and copies nothing, so the template is left out; a label the
* master lacks needs it (unless nolabel), as does a variable attaching a
* label the file does not define (save keeps only attached labels)
tempfile m2 m3 u3
quietly {
    use `u2', clear
    label define lx 1 "file one" 2 "file two"
    label define ly 1 "file y"
    label define lunused 3 "attached to none"
    label values x lx
    label values y ly
    save `u3', replace
    use `m', clear
    label define ly 9 "master y"
    label values y ly
    save `m2', replace
    label define lx 1 "master one"
    label values x lx
    save `m3', replace
}
_cappend_parity, files(`u3') master(`m3') route(same) testname("labels the master defines: no template")
_cappend_parity, files(`u3' `u3') master(`m3') route(same) copts(threads(2)) ///
    testname("labels the master defines, two files")
_cappend_parity, files(`u3') master(`m3') route(same) opts(generate(src)) ///
    testname("labels the master defines, generate()")
_cappend_parity, files(`u3') master(`m2') route(template) testname("a label the master lacks: template")
_cappend_parity, files(`u3') master(`m2') opts(nolabel) route(same) ///
    testname("a label the master lacks, nolabel")
_cappend_parity, files(`u3' `u3') master(`m2') route(any) testname("a label the first file copies")
quietly {
    use `u2', clear
    label values x lnone
    save `u3', replace
}
_cappend_parity, files(`u3') master(`m3') route(template) testname("a label the file does not define")

* generate(): its value label, also when _append is taken (by the master or
* by the file)
quietly {
    clear
    set obs 10
    gen x = 1
    label define _append 0 "taken"
    label values x _append
    save `m', replace
    use `u', clear
    label define __append1 5 "taken by the file"
    label values y __append1
    save `u2', replace
}
_cappend_parity, files(`u' `u2') master(`m') opts(generate(src)) testname("generate(), label names taken")
_cappend_parity, files(`u2') master(`m') opts(generate(src) nolabel) testname("generate() nolabel")

* Many entries, extended missing values and UTF-8 in a label
quietly {
    clear
    set obs 5000
    gen long code = _n
    forvalues j = 1(7)5000 {
        label define big `j' "valeur `j' é", add
    }
    label define big .z "manquant", add
    label values code big
    save `u', replace
    clear
    set obs 3
    gen long code = _n
    save `m', replace
}
_cappend_parity, files(`u') master(`m') testname("a label of 715 entries")

* generate() and a file that fails: the sort marker stays only when no file
* was appended before it
quietly {
    clear
    set obs 4
    gen z = _n
    gen w = 1
    save `m', replace
    rename w q
    save `u', replace
}
foreach case in "`u'|nope" "`m'|z w" "`m' `u'|w" {
    gettoken files keep : case, parse("|")
    gettoken bar keep : keep, parse("|")
    foreach cmd in append cappend {
        use `m', clear
        sort z
        capture `cmd' using `files', generate(src) keep(`keep')
        local seen_`cmd' "`=_rc' `=_N' `=c(k)' [`: sortedby']"
    }
    if "`seen_append'" == "`seen_cappend'" test_pass "sort marker after generate() keep(`keep')"
    else test_fail "sort marker after generate() keep(`keep')" "`seen_cappend' instead of `seen_append'"
}

print_summary "cappend metadata"
global CTOOLS_TEST_COMPLETE "checks"
