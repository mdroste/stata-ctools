do tests/stata/lib/validate_setup.do
do tests/stata/lib/creplace_compare.do
quietly ctools, threads(4)
set obs 1000001
gen double y = cond(mod(_n,3), _n/13, -_n/13)
gen byte flag = mod(_n,4)==0
local row 0
foreach missing in . .a .b .c .d .e .f .g .h .i .j .k .l .m .n .o .p .q .r .s .t .u .v .w .x .y .z {
    local ++row
    replace y = `missing' in `row'
}
replace y = 0 in 28
replace y = 8e307 in 29
replace y = -8e307 in 30
replace y = 1e-300 in 31
foreach type in double float {
    gen `type' x = 0
    foreach expr in "2+y" "17-y" "2*y" "17/y" "1+2*y" "1+y*2" "2*y+1" "y*2+1" ".25+1.1*y" "1+2*x" "17/x" {
        _cr_compare "x = `expr'"
        _cr_compare "x = `expr' if flag"
    }
    drop x
}
global CTOOLS_TEST_COMPLETE "asserts"
