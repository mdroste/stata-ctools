do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do
do tests/stata/lib/cgenerate_compare.do
quietly ctools, threads(4)
set seed 47113
quietly set obs 65539
gen long id = _n
gen long group = ceil(id/113)
gen double x = runiform()
gen double scale = cond(mod(id, 13), x, .z)
quietly replace scale = 0 if mod(id, 7) == 0
gen byte keep = x > .8 & !inrange(id, 7000, 25000)
sort group id

* Full, empty and partial segments. Check mt64 after rejections, skipped
* draws, a partially consumed first block and a truncated last block.
foreach rhs in "runiform() if 0" "runiform() if keep" "rnormal() if keep" ///
    "runiformint(2,7) if keep in 513/57000" "rlogistic(2) if x>.99" ///
    "runiform(x,x+scale) if keep" "rnormal(x,scale) in 9000/57447" ///
    "rnormal(x,1) if keep" "runiform(0,scale) if keep" "rnormal(0,scale)" ///
    "rexponential(scale)" "runiformint(id,id+6) if keep" ///
    "sum(runiform()) if keep" "x + runiform() if keep" ///
    "rnormal(x,scale) if keep in 8193/57344" {
    _cg_compare "double v = `rhs'" "" "" c
}
_cg_compare "double v = sum(runiform()) if _n>1 & keep" "by group:" "" c
_cg_compare "double v = runiform(_n,_N) if keep" "by group:" "" c
_cg_compare "double v = rnormal(x[_n-1],scale) if _n<_N" "by group:" "" c
print_summary "selected random draws and variable arguments"
global CTOOLS_TEST_COMPLETE "checks"
