do tests/stata/lib/validate_setup.do
clear
set obs 2
generate double income=.
generate byte unit=_n
generate byte stratum=1
generate byte frequency=2
foreach spread in 1e-4 1e-6 1e-9 {
    foreach scale in 1e-100 1 1e100 {
        replace income=(1+cond(_n==1,-`spread',`spread'))*`scale'
        scalar maximum=((income[2]-income[1])/(income[2]+income[1]))^2/2
        foreach mode in ordinary cluster strata frequency subgroup {
            di "bootstrap spread `spread' scale `scale' mode `mode'"
            local options
            local weight
            if "`mode'"=="cluster" local options cluster(unit)
            if "`mode'"=="strata" local options strata(stratum)
            if "`mode'"=="frequency" local weight [fw=frequency]
            if "`mode'"=="subgroup" local options bygroup(unit)
            quietly cineq income `weight', stats(ge0 ge1 ge2 a1 a2 gini) ///
                reps(200) seed(42) percentile threads(1) noprint `options'
            matrix se=r(se)
            matrix lo=r(lb)
            matrix hi=r(ub)
            matrix nr=r(nreps)
            * Every size-two draw has GE(2) equal to 0 or maximum. With four
            * expanded observations its intermediate values also lie here.
            assert abs(r(ge2)/maximum-1)<1e-10
            assert r(se_ge2)>0 & r(se_ge2)<=maximum/2*sqrt(200/199)*(1+1e-9)
            assert lo[1,3]>=0 & hi[1,3]<=maximum*(1+1e-9)
            assert r(se_a1)>0 & r(se_a2)>0
            forvalues j=1/6 {
                assert lo[1,`j']>=0 & nr[1,`j']==200
            }
            if "`mode'"=="subgroup" {
                assert r(se_within_ge2)==0
                assert abs(r(se_between_ge2)/r(se_ge2)-1)<1e-9
                assert abs(r(se_between_a1)/r(se_a1)-1)<1e-9
                assert abs(r(se_between_a2)/r(se_a2)-1)<1e-9
            }
            quietly cineq income `weight', stats(ge0 ge1 ge2 a1 a2 gini) ///
                reps(200) seed(42) percentile threads(4) noprint `options'
            assert mreldif(se,r(se))==0
            * vlog forces actual logarithms even when entropy uses its
            * series. Eliding those unused logs must change no bootstrap SE.
            quietly cineq income `weight', stats(ge0 ge1 ge2 a1 a2 gini vlog) ///
                reps(200) seed(42) percentile threads(4) noprint `options'
            matrix logged=r(se)
            forvalues j=1/6 {
                assert logged[1,`j']==se[1,`j']
            }
        }
    }
}
global CTOOLS_TEST_COMPLETE "asserts"
