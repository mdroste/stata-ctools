* With factor variables cppmlhdfe posts buildfvinfo's information (H, the
* empty cells) from rows of the final sample the plugin picks
* (_ctools_fvpost): it must be what buildfvinfo gives on the whole sample.
do tests/stata/lib/validate_setup.do
do tests/stata/lib/fvinfo_helpers.do
_ctools_fvinfo_data
foreach spec in "yc x1 i.g" "yc x1 i.g, absorb(fe) vce(cluster cl)" "yc x1 i.a##i.bb, absorb(fe)" ///
    "yc x1 i.g#c.x1, absorb(fe)" "yc x1 i.g i.nest, absorb(fe)" "yc x1 x1c i.h, absorb(fe)" ///
    "yc x1 ib(last).g, absorb(fe)" "yc x1 i.h [pw=w], absorb(fe)" "yc x1 x2 x3c i.h, absorb(fe)" ///
    "yc x1 i.gb if x3 > 0, absorb(fe)" {
    quietly cppmlhdfe `spec'
    _ctools_fvinfo_case "whole-sample factor-variable information: `spec'"
}
print_summary "cppmlhdfe factor-variable information"
global CTOOLS_TEST_COMPLETE "checks"
