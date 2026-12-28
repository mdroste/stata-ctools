do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/frame_import.do" native "`1'"
print_summary "native SPSS import after native"
global CTOOLS_TEST_COMPLETE "checks"
