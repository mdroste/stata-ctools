do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do
do tests/stata/lib/creplace_compare.do

* Another test in this batch may already have used the plugin.
discard
global CTOOLS_PLUGIN_LOADED
quietly set obs 1000
gen double x = 0
gen double y = _n / 13
_cr_compare "x = y + 1" "version 13:"
_cr_compare "x = y + 2" "version 14.1:"
assert "$CTOOLS_PLUGIN_LOADED" == ""
quietly set obs 100037
quietly replace y = _n / 13
gen byte b = 0
gen str20 s = ""
foreach bounds in "l" "f/20" "50001/50020" "-20/l" "-200/-100" "2/10000" {
    _cr_compare "x = y / 2 if _n == 2 | _n > 7 in `bounds'"
}
_cr_compare "x = y + 1 in -20/l" "version 13:"
_cr_compare "b = 200 in 1/20, nopromote"
_cr_compare `"s = " in 1/3 " in 2/20"'
assert "$CTOOLS_PLUGIN_LOADED" == ""
test_pass "Short updates before plugin registration"

* The first eligible range loads the scanner. A constant promotion
* still needs no Mata probe, whereas a copy has to inspect the source.
_cr_compare "b = 5 in 2/10001"
assert "$CTOOLS_PLUGIN_LOADED" == "1"
_cr_compare "b = 200"
capture program list _creplace_probe
assert _rc == 111
_cr_compare "b = y"
quietly program list _creplace_probe
_cr_compare "x = y * 2 + 1 in -20/l"
test_pass "Promotion probe loads on demand"
print_summary "creplace startup"
global CTOOLS_TEST_COMPLETE "checks"
