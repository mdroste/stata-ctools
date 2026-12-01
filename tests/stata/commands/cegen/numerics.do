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

* Accelerated functions freeze the qualifier before computation. The
* caller's r(mean) must survive helpers; native egen re-evaluates it later.
clear
set obs 10
generate double x = _n
quietly summarize x, meanonly
cegen double got = mean(x) if x<r(mean)
assert got==3 in 1/5
assert missing(got) in 6/10
assert r(mean)==5.5
drop got
quietly summarize x, meanonly
local cutoff = r(mean)
egen double ref = mean(x) if x<`cutoff'
cegen double got = mean(x) if x<`cutoff'
assert got==ref
drop got ref
* Nested result references use the same frozen sample for other functions.
quietly summarize x, meanonly
cegen double got = total(x) if (x<r(mean) & x>=sqrt(r(min)))
assert got==15 in 1/5
assert missing(got) in 6/10
global CTOOLS_TEST_COMPLETE "asserts"
