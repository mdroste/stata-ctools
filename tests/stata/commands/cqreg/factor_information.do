* With factor variables cqreg posts buildfvinfo's information (H, the empty
* cells) from rows the plugin picks (_ctools_fvpost): it must be what
* buildfvinfo gives on the whole sample.
do tests/stata/lib/validate_setup.do
do tests/stata/lib/fvinfo_helpers.do
_ctools_fvinfo_data
foreach spec in "y x1 x2 i.g" "y x1 i.g i.h" "y x1 ib(last).g" "y x1 ib(freq).h i.a" ///
    "y x1 i.a#i.bb" "y x1 i.a##i.bb, vce(robust)" "y x1 i.g#c.x1" "y i.a##c.x1" ///
    "y c.x1#c.x2 i.h" "y x1 i.g i.nest" "y x1 x1c i.g" "y x1 x2 x3c i.h" "y x1 i.gb" ///
    "y x1 ibn.h i.a" "y x1 i.g if x3 > 0, vce(cluster cl)" "y x1 i.h [pw=w]" ///
    "y x1 i.a#i.bb#c.x2" "y x1 i.g in 1/3000" {
    quietly cqreg `spec'
    _ctools_fvinfo_case "whole-sample factor-variable information: `spec'"
}
print_summary "cqreg factor-variable information"
global CTOOLS_TEST_COMPLETE "checks"
