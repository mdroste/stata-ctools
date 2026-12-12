/* bsample and cbsample draw 5 of 20 observations under 300 seeds: exactly 5 each
   time, and every observation included about equally often. */
do tests/stata/lib/validate_setup.do
quietly {
/* Finite sampling distributions: the bound is a predeclared chi-square
   significance level, not a numerical tolerance or a same-seed draw comparison. */
foreach cmd in bsample cbsample {
    mata: inclusion=J(20,1,0)
    forvalues rep=1/300 {
        clear
        set obs 20
        gen id=_n
        set seed `=84302+`rep''
        if "`cmd'"=="sample" sample 5, count
        else if "`cmd'"=="csample" csample, count(5)
        else `cmd' 5
        assert _N==5
        assert inrange(id,1,20) & id==floor(id)
        if inlist("`cmd'","sample","csample") isid id
        mata: ids=st_data(.,"id"); for(j=1;j<=rows(ids);j++) inclusion[ids[j]]=inclusion[ids[j]]+1
    }
    mata: st_numscalar("coverage_chisq",sum((inclusion:-75):^2:/75))
    assert scalar(coverage_chisq)<invchi2(19,.999999)
    test_pass "`cmd' repeated-seed inclusion distribution and exact counts"
}
}
print_summary "cbsample inclusion distribution"
global CTOOLS_TEST_COMPLETE "checks"
