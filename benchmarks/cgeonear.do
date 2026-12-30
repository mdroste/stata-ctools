* Run once per build in a fresh Stata session.
*     do benchmarks/cgeonear.do [package_directory] [repetitions] [threads]
* The untimed verbose run checks the same search with tie diagnostics enabled.
clear all
set more off
args package reps threads
if `"`package'"' == "" local package "build"
if "`reps'" == "" local reps 5
if "`threads'" == "" local threads 0
adopath ++ `"`package'"'
which cgeonear
ctools, version

tempfile bases neighbors small shuffled reference
foreach seed in 21 22 {
    clear
    set seed `seed'
    quietly set obs `=cond(`seed' == 21, 100000, 150000)'
    generate long id = _n
    generate double lat = 30 + runiform() * 15
    generate double lon = -120 + runiform() * 40
    if `seed' == 21 {
        rename id nid
        quietly save `neighbors'
        quietly keep in 1/750
        quietly save `small'
    }
    else {
        quietly save `bases'
        generate double u = runiform()
        sort u
        quietly save `shuffled'
    }
}

foreach case in nearest small shuffled wide5 ellipsoid long radius {
    local master `bases'
    local using `neighbors'
    local opts
    if "`case'" == "small" local using `small'
    if "`case'" == "shuffled" local master `shuffled'
    if "`case'" == "wide5" local opts nearcount(5)
    if "`case'" == "ellipsoid" local opts nearcount(5) ellipsoid
    if "`case'" == "long" local opts long nearcount(3)
    if "`case'" == "radius" local opts long nearcount(0) within(100) limit(5)
    local cmd cgeonear id lat lon using "`using'", neighbors(nid lat lon) `opts' threads(`threads')
    quietly use "`master'", clear
    `cmd' verbose
    quietly save `reference', replace
    forvalues i = 1/`reps' {
        quietly use "`master'", clear
        timer clear 99
        timer on 99
        quietly `cmd'
        timer off 99
        quietly timer list 99
        display "GEONEAR_PERF,`case',`i'," r(t99) "," _N
        quietly cf _all using `reference'
    }
}
exit, clear
