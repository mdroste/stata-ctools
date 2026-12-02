/* Exact native output for direct numeric formatting and bounded strL batches. */
do tests/stata/lib/validate_setup.do

mata:
void io_assert_files(string scalar a, string scalar b)
{
    real scalar f, i
    string scalar x, y
    f=fopen(a,"r"); x=fread(f,100000000); fclose(f)
    f=fopen(b,"r"); y=fread(f,100000000); fclose(f)
    if (x != y) {
        for (i=1; i<=min((strlen(x),strlen(y))); i++)
            if (substr(x,i,1)!=substr(y,i,1)) break
        printf("Native at byte %g: %s\nCandidate: %s\n", i, substr(x,max((1,i-30)),80), substr(y,max((1,i-30)),80))
    }
    assert(x==y)
}
end

capture program drop io_same_export
program define io_same_export
    syntax [varlist] [if] [in], [OPTS(string) COpts(string)]
    tempfile reference candidate
    local eol = cond(c(os) == "Windows", "crlf", "")
    export delimited `varlist' `if' `in' using "`reference'", replace `opts'
    cexport delimited `varlist' `if' `in' using "`candidate'", replace `eol' `opts' `copts'
    mata: io_assert_files(st_local("reference"), st_local("candidate"))
end

clear
set seed 782914
set obs 20000
gen double value = (runiform() - .5) * 200000
replace value = (_n - 100) / 200 in 1/200
replace value = 2.55 in 201
replace value = -.145 in 202
replace value = . in 203
replace value = .a in 204
replace value = .z in 205
replace value = -0 in 206
gen float single = value
foreach f in %12.3f %12.2f %12.0f %09.2f %-12.3f %-08.2f %12.3fc %12.3g %12.3e {
    di "Checking datafmt `f'"
    format value single `f'
    io_same_export, opts(datafmt) copts(threads(4))
    io_same_export in 1/1000, opts(datafmt) copts(mmap)
    io_same_export if mod(_n, 3) == 0 in 10/19000, opts(datafmt quote) copts(threads(1))
}
* A single overflow/tiny value requires the original Stata formatting path.
foreach v in 1e30 -1e30 1e-30 -1e-30 {
    replace value = `v' in 1
    format value %12.3f
    io_same_export, opts(datafmt) copts(threads(4))
}
* Fractional precision and integer magnitudes vary independently; keep the
* values inside each format's supported range so fallback cannot hide errors.
forvalues decimals = 0/16 {
    replace value = (runiform() - .5) * 100
    format value %32.`decimals'f
    io_same_export value, opts(datafmt) copts(threads(4))
}
forvalues exponent = -5/15 {
    replace value = (1 + runiform()) * 10^`exponent'
    replace value = -value if mod(_n, 2)
    format value %32.2f
    io_same_export value, opts(datafmt) copts(threads(4))
}

clear
set obs 70001
gen long id = _n
gen strL text = cond(mod(_n, 2), "alpha", "a,b")
replace text = char(34) + "quoted" + char(34) if mod(_n, 7) == 0
replace text = "" if mod(_n, 11) == 0
replace text = "é" + char(9) + "中" if mod(_n, 13) == 0
replace text = "before" + char(13) + char(10) + "after" in 17
mata: st_sstore(18,"text",invtokens(J(1,2045,"x"),""))
mata: st_sstore(19,"text",invtokens(J(1,4097,char(34)),""))
gen strL second = text + string(id)
gen str32 fixed = substr(text, 1, 30)
gen double amount = _n / 8
format amount %12.3f
foreach threads in 1 4 {
    io_same_export, copts(threads(`threads'))
    io_same_export, opts(quote datafmt) copts(threads(`threads'))
    io_same_export if mod(id, 3) == 0 in 2/70000, opts(delimiter(";") novarnames) copts(threads(`threads'))
}
io_same_export in 65530/65540, copts(mmap)
io_same_export in 1/50, copts(noparallel)
* A row may exceed the batch text budget. It must still be written once.
mata: st_sstore(1,"text",invtokens(J(1,2200000,"abc,"),""))
io_same_export in 1/2, copts(threads(4))
global CTOOLS_TEST_COMPLETE "asserts"
