do "tests/stata/lib/validate_setup.do"
set seed 614
clear
set obs 30
gen double x = _n
gen double y = 2*x+mod(_n,3)
gen double q = cond(_n<=10, 2147483648, cond(_n<=20, 2^40, 2^50))
cbinscatter y x, xq(q) nograph linetype(none)
matrix bins=e(bindata)
assert bins[1,2]==2147483648 & bins[2,2]==2^40 & bins[3,2]==2^50
test_pass "ASTRA-22 exact external bin labels above INT_MAX"
* Covariate adjustment must still index bins by their internal dense IDs.
gen double z = mod(_n,7)
cbinscatter y x, xq(q) controls(z) nograph linetype(none)
matrix bins=e(bindata)
assert bins[1,2]==2147483648 & bins[2,2]==2^40 & bins[3,2]==2^50
test_pass "ASTRA-22 external labels with controls"
clear
set obs 5
gen byte treated = _n==5
gen double score = cond(_n==1,.1,cond(_n==2,.2,cond(_n==3,.8,cond(_n==4,.9,.85))))
gen double outcome = cond(_n==1,1e100,cond(_n==2,1e50,cond(_n==3,1,cond(_n==4,2,3))))
cpsmatch treated, pscore(score) outcome(outcome) radius caliper(.06)
assert _outcome[5]==1.5
test_pass "ASTRA-24 unrelated huge outcomes do not erase local mean"
clear
set obs 3
gen str8 s = "$12"
local ignore ""
forvalues j=1/255 {
    local ignore "`ignore'a"
}
local ignore "`ignore'$"
cdestring s, gen(n) ignore("`ignore'")
assert n==12
test_pass "ASTRA-36 complete ignore list beyond 255 bytes"
drop n
cdestring s if 0, gen(n) verbose
assert missing(n)
assert _cdestring_n_converted==0
test_pass "ASTRA-37 empty verbose conversion"
* Export literal text safely, including a quote in the transport path.
gen byte code = 1
label define ASTRA 1 "O'Brien; sample"
label values code ASTRA
tempfile out
foreach kind in sasxport5 sasxport8 {
    local opts "vallabfile"
    if "`kind'"=="sasxport5" local opts "vallabfile(sascode)"
    cexport `kind' code using "`out'O'Brien.xpt", `opts' replace
    tempname fh
    file open `fh' using "`out'O'Brien.sas", read text
    local found_label 0
    local found_path 0
    file read `fh' line
    while !r(eof) {
        if strpos(`"`line'"', "O''Brien; sample") local found_label 1
        if strpos(`"`line'"', "O''Brien.xpt") local found_path 1
        file read `fh' line
    }
    file close `fh'
    assert `found_label' & `found_path'
    test_pass "ASTRA-11 SAS sidecar escaped `kind'"
    erase "`out'O'Brien.xpt"
    erase "`out'O'Brien.sas"
}
* The fit has raw K >= N, but only two independent columns including constant.
clear
set obs 10
gen double x = _n
gen double y = 2*x + mod(_n,3)
forvalues j=1/10 {
    gen double x`j' = x
}
qreg y x1-x10
matrix ref=e(b)
cqreg y x1-x10
assert abs(_b[x1]-ref[1,1])<1e-6
assert e(N)==10
test_pass "ASTRA-20 rank screen precedes sample-size rejection"
print_summary "astra_nov6_numerics"
if $TESTS_FAILED exit 9
global CTOOLS_TEST_COMPLETE "asserts"
