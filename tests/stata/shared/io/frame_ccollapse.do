do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/frame_import.do" ccollapse "`1'"
print_summary "native SPSS import after ccollapse"
global CTOOLS_TEST_COMPLETE "checks"
