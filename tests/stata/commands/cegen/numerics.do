do tests/stata/lib/validate_setup.do
set seed 20261201

* An overflowing sum/deviation must not destroy a representable mdev.
* Both contiguous and numbered (interleaved numeric) groups are exercised.
clear
set obs 24
generate byte g = ceil(_n/4)
generate byte row = mod(_n-1,4)+1
generate double x = cond(g==1,8e307,cond(g==2,-8e307, ///
    cond(g==3,cond(row<=2,8e307,-8e307),cond(g==4,1e306*row, ///
    cond(g==5,.,row)))))
generate double expected = cond(inlist(g,1,2),0,cond(g==3,8e307, ///
    cond(g==4,1e306,cond(g==5,.,1))))
foreach layout in sorted interleaved {
    if "`layout'"=="sorted" sort g row
    else sort row g
    foreach threads in 1 4 {
        cegen double got = mdev(x), by(g) threads(`threads')
        assert got==expected | reldif(got,expected)<1e-14
        drop got
    }
}
foreach group in 1 2 3 4 5 6 {
    preserve
    keep if g==`group'
    cegen double got = mdev(x)
    assert got==expected | reldif(got,expected)<1e-14
    restore
}
* Cross the worker threshold as well: normal and overflowing groups share
* the result arrays, and the final scatter may run on several threads.
expand 10000
foreach layout in sorted interleaved {
    if "`layout'"=="sorted" sort g row
    else sort row g
    foreach threads in 1 4 {
        cegen double got = mdev(x), by(g) threads(`threads')
        assert got==expected | reldif(got,expected)<1e-14
        drop got
    }
}

* Retain finite quantiles when native by-group expressions lose their
* intermediate sum to Stata missing-value conversion. sd's exception stays.
clear
set obs 8
generate byte g = mod(_n,2)
generate double x = cond(g,8e307,-8e307)
foreach layout in interleaved sorted {
    if "`layout'"=="sorted" sort g
    foreach type in float double {
        cegen `type' med = median(x), by(g)
        cegen `type' mad = mad(x), by(g)
        cegen `type' iqr = iqr(x), by(g)
        cegen `type' sd = sd(x), by(g)
        if "`type'"=="double" assert med==x
        else assert missing(med)
        assert mad==0 & iqr==0 & missing(sd)
        drop med mad iqr sd
    }
}

* The current wrapper delegates r()-dependent qualifiers to native egen.
* Compare each call with the same incoming r(), including fixed local cutoffs.
clear
set obs 10
generate double x=_n
foreach fn in mean total {
    quietly summarize x, meanonly
    egen double ref=`fn'(x) if x<r(mean) & x>=sqrt(r(min))
    quietly summarize x, meanonly
    cegen double got=`fn'(x) if x<r(mean) & x>=sqrt(r(min))
    assert got==ref
    drop got ref
    quietly summarize x, meanonly
    local cutoff=r(mean)
    egen double ref=`fn'(x) if x<`cutoff'
    cegen double got=`fn'(x) if x<`cutoff'
    assert got==ref
    if "`fn'"=="mean" assert got==3 in 1/5
    else assert got==15 in 1/5
    assert missing(got) in 6/10
    drop got ref
}

* Row functions and ungrouped MAD also retain representable results when
* an intermediate is finite in C but outside Stata's nonmissing range.
clear
set obs 4
generate double a=8e307
generate double b=8e307
foreach type in float double {
    egen `type' native_mean=rowmean(a b)
    egen `type' native_sd=rowsd(a b)
    egen `type' native_mad=mad(a)
    cegen `type' got_mean=rowmean(a b)
    cegen `type' got_sd=rowsd(a b)
    cegen `type' got_mad=mad(a)
    assert missing(native_mean) & missing(native_sd) & missing(native_mad)
    if "`type'"=="double" assert got_mean==8e307
    else assert missing(got_mean)
    assert got_sd==0 & got_mad==0
    drop native_* got_*
}
replace b=-8e307
cegen double got=rowmean(a b)
assert got==0
drop got
replace b=.
cegen double got=rowmean(a b)
cegen double sd=rowsd(a b)
assert got==a & missing(sd)
drop got sd
replace a=.
cegen double got=rowmean(a b)
assert missing(got)
drop got
replace a=8e307
replace b=8e307
generate double c=8e307
cegen double got=rowmean(a b c)
assert missing(got) // true IEEE overflow is not promised a finite result

global CTOOLS_TEST_COMPLETE "asserts"
