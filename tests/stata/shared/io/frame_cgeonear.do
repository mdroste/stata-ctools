do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/frame_import.do" cgeonear "`1'"
print_summary "native SPSS import after cgeonear"
global CTOOLS_TEST_COMPLETE "checks"
