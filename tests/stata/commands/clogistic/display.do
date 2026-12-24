* clogistic prints what logit prints: _rmcoll's notes, the iteration log,
* the header, the coefficient table and the footnotes, compared line by
* line from a log, and replay with display options.
do tests/stata/lib/validate_setup.do
do tests/stata/lib/binary_helpers.do
do tests/stata/lib/logged_output.do
set seed 20261220

sysuse auto, clear
generate byte d = foreign & mpg > 25
generate mpg2 = 2 * mpg
generate q3 = cond(foreign, 3, 1)
replace q3 = 2 in 1/6
replace q3 = 2 in 60/64
generate sep = foreign * 10 + mpg / 100
generate double off = 0.1 * headroom
local i 0
foreach spec in "foreign mpg weight" "foreign mpg weight, nolog" "foreign mpg weight, or" ///
    "foreign mpg weight [pw=gear_ratio]" "foreign mpg weight, vce(cluster rep78)" ///
    "foreign mpg weight, vce(opg)" "foreign mpg weight [fw=rep78]" "foreign mpg weight, offset(off)" ///
    "foreign mpg weight, noconstant" "foreign mpg i.rep78" "foreign mpg ib3.rep78, vce(robust)" "foreign mpg ib9.rep78" ///
    "foreign d mpg" "foreign d mpg, nolog" "foreign d mpg mpg2" "foreign q3 mpg" "foreign mpg mpg2 weight" ///
    "foreign mpg weight, iterate(2)" "foreign mpg weight, iterate(2) nowarning" ///
    "foreign mpg weight, nocoef" "foreign mpg weight, noheader" "foreign mpg weight, notable" ///
    "foreign mpg weight, level(90) cformat(%9.3f)" "foreign mpg i.rep78, baselevels" ///
    "foreign mpg weight, coeflegend" "foreign mpg weight, grouped" "foreign" "foreign sep" ///
    "foreign mpg if foreign" "foreign mpg weight, asis" "foreign c.mpg##i.rep78 weight" ///
    "foreign c.mpg##i.rep78 weight, nolog" "foreign i.rep78#i.foreign mpg" {
    local ++i
    noisily _ct_same_output "output `i': `spec'" "logit `spec'" "clogistic `spec'" nodata
}
* replay
quietly clogistic foreign mpg i.rep78
local i 0
foreach r in "" ", or" ", level(80)" ", nocoef" ", noheader" ", coeflegend" ", baselevels" {
    local ++i
    quietly logit foreign mpg i.rep78
    noisily _ct_same_output "replay `i': `r'" "logit `r'" "clogistic `r'" nodata
}

print_summary "clogistic display"
global CTOOLS_TEST_COMPLETE "checks"
