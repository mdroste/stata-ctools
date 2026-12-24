/* ctools_mark.h - the sample marker of an if condition, filled in parallel
 * (src/ado/_ctools_mark.ado) */
#ifndef CTOOLS_MARK_H
#define CTOOLS_MARK_H
#include "stplugin.h"

/* "scan": splits local 0 ("if exp [in range]") for the wrapper; see
 * creplace_scan_condition(). "fill": writes 1 into the last plugin variable for
 * the observations of the range that satisfy the condition and 0 into the
 * others; the other variables are those the condition names. Sets local
 * _ctm_done to 1; without it the wrapper runs Stata's mark. */
ST_retcode ctools_mark_main(const char *args);
#endif
