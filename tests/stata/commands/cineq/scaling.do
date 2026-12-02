do tests/stata/lib/validate_setup.do
clear
set obs 4
generate double income=mod(_n-1,2)+1
generate byte group=ceil(_n/2)
generate double w=1
foreach weights in 1e-300 1e-160 1 1e160 1e300 {
    foreach scale in 1e-200 1 1e200 {
        replace w=`weights'
        replace income=(mod(_n-1,2)+1)*`scale'
        quietly cineq income [aw=w], stats(gini ge2 mean) bygroup(group) noprint
        assert abs(r(gini)-1/6)<1e-12 & abs(r(ge2)-1/18)<1e-12
        assert abs(r(mean)/`scale'-1.5)<1e-12
        assert abs(r(within_ge2)-1/18)<1e-12 & abs(r(between_ge2))<1e-12
        assert abs(r(within_gini)-1/12)<1e-12 & abs(r(between_gini))<1e-12
    }
}
keep in 1/2
replace income=_n*4e307
quietly cineq income, stats(gini ge2 mean total sd) noprint
assert abs(r(gini)-1/6)<1e-12 & abs(r(ge2)-1/18)<1e-12
assert abs(r(mean)/4e307-1.5)<1e-12
assert abs(r(sd)/4e307-1/sqrt(2))<1e-12
assert missing(r(total))
replace income=_n
quietly cineq income, stats(gini ge2) reps(100) seed(42) noprint
matrix expected=r(se)
replace income=_n*4e307
replace w=1e160
quietly cineq income [aw=w], stats(gini ge2) reps(100) seed(42) noprint
matrix actual=r(se)
assert mreldif(actual,expected)<1e-10

* Nonuniform weights, ties and source components must retain the unscaled
* indices and source shares. Only each source's dimensional mean changes.
clear
input double (income a w) byte group
1 .2 1 1
2 1.5 3 1
2 .5 2 1
4 2 4 1
1 .2 1 2
2 1.5 3 2
2 .5 2 2
4 2 4 2
end
generate double b=income-a
foreach v in income a b w {
    clonevar raw_`v'=`v'
}
quietly cineq income [aw=w], by(group) sources(a b) stats(gini ge2) noprint
matrix reference=r(stats)
matrix src_reference=r(sources)
foreach scale in 1e-200 1 1e200 {
    foreach weight in 1e-300 1 1e300 {
        foreach v in income a b {
            replace `v'=raw_`v'*`scale'
        }
        replace w=raw_w*`weight'
        quietly cineq income [aw=w], by(group) sources(a b) stats(gini ge2) noprint
        assert mreldif(reference,r(stats))<1e-12
        matrix src=r(sources)
        forvalues row=1/6 {
            matrix src[`row',1]=src[`row',1]/`scale'
        }
        assert mreldif(src_reference,src)<1e-12
    }
}
* A large group must not force another by() group into underflow.
foreach v in income a b {
    replace `v'=raw_`v'*cond(group==1,1e-200,1e200)
}
replace w=raw_w
quietly cineq income [aw=w], by(group) sources(a b) stats(gini ge2) noprint
assert mreldif(reference,r(stats))<1e-12
matrix src=r(sources)
forvalues row=1/6 {
    matrix src[`row',1]=src[`row',1]/cond(`row'<=3,1e-200,1e200)
}
assert mreldif(src_reference,src)<1e-12
global CTOOLS_TEST_COMPLETE "asserts"
