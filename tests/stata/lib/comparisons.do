/*******************************************************************************
 * comparisons.do
 *
 * Comparison helpers of the ctools tests
 * Each program runs both ctools and Stata native commands, compares results,
 * and reports [PASS] or [FAIL] with detailed error descriptions
 *
 * TOLERANCE POLICY:
 *   - All comparisons use SIGNIFICANT FIGURES, not absolute differences
 *   - sigfigs = -log10(|a - b| / max(|a|, |b|))
 *   - Default threshold is 7 significant figures ($DEFAULT_SIGFIGS)
 *   - This applies to all scalars, coefficients e(b), and VCE e(V)
 *   - Scale-invariant: 1000000 vs 1000001 and 0.001 vs 0.001000001 both have ~6 sigfigs
 *   - Missing values in ctools when Stata has a value is treated as a FAILURE
 *
 ******************************************************************************/

capture do "tests/stata/lib/assert_same_data.do"
if _rc do "stata/lib/assert_same_data.do"
capture do "tests/stata/lib/assert_same_estimates.do"
if _rc do "stata/lib/assert_same_estimates.do"
capture do "tests/stata/lib/assert_same_files.do"
if _rc do "stata/lib/assert_same_files.do"
capture do "tests/stata/lib/assert_same_errors.do"
if _rc do "stata/lib/assert_same_errors.do"
