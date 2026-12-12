/* cexport delimited's format switches change the bytes written, not just
   what reads back; noquoteif writes string fields raw. */
do tests/stata/lib/validate_setup.do
do tests/stata/lib/coverage_helpers.do
quietly {
/* Format switches must affect file bytes, not just equivalent read-back. */
forvalues variant=1/3 {
    coverage_fixture `variant'
    replace y=id-300
    replace s="two,fields" if mod(id,11)==0
    replace s=char(34)+"quoted"+char(34) if mod(id,13)==0
    format y %12.2f
    foreach opt in "quote" "novarnames" "nolabel" "delimiter(;)" "datafmt" {
        coverage_export_bytes, name("CSV formatting `opt' `variant'") opts(`opt')
    }
    coverage_export_bytes, name("CSV CRLF `variant'") crlf
    // The documented noquoteif extension deliberately emits raw string fields.
    preserve
    clear
    set obs 1
    gen str20 raw="has,comma"
    tempfile raw_csv
    cexport delimited raw using "`raw_csv'", novarnames noquoteif replace
    mata: fh=fopen(st_local("raw_csv"),"r"); raw_bytes=fread(fh,1000); fclose(fh)
    mata: st_local("raw_correct",strofreal(raw_bytes=="has,comma"+char(10)))
    if !`raw_correct' test_fail "noquoteif raw CSV `variant'" "field was quoted or escaped"
    else test_pass "noquoteif raw CSV `variant'"
    restore
}
}
print_summary "cexport csv bytes"
global CTOOLS_TEST_COMPLETE "checks"
