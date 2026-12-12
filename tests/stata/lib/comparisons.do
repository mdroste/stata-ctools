* comparisons.do: loads the assert_same_* helpers, which run a ctools command
* and the command it replaces and compare the results. Loaded by
* validate_setup.do; the tolerance policy is described there.
do "tests/stata/lib/assert_same_data.do"
do "tests/stata/lib/assert_same_estimates.do"
do "tests/stata/lib/assert_same_files.do"
do "tests/stata/lib/assert_same_errors.do"
