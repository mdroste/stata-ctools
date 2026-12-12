* cpsmatch's nearest-neighbor matches and weights on small designs worked
* by hand, with and without replacement, and its outputs on a larger one.
do tests/stata/lib/validate_setup.do
set seed 530467
program p1_matching
    foreach option in "" "noreplacement" "noreplacement descending" {
        clear
        set obs 3
        gen byte treat = _n==3
        gen double ps = cond(_n==1,.1,cond(_n==2,.51,.5))
        gen double y = cond(_n==1,10,cond(_n==2,20,100))
        cpsmatch treat, pscore(ps) outcome(y) `option'
        assert r(att) == 80
        assert _weight[2] == 1 & _weight[3] == 1
        assert _support == 1
        assert _n1[3] == _id[2]
    }
    clear
    set obs 4
    gen byte treat = _n>=3
    gen double ps = cond(_n==1,.1,cond(_n==2,.51,cond(_n==3,.11,.5)))
    gen double y = cond(_n==1,10,cond(_n==2,20,cond(_n==3,100,200)))
    cpsmatch treat, pscore(ps) outcome(y) noreplacement
    assert _n1[3] == _id[1] & _n1[4] == _id[2]
    assert _weight == 1
    assert r(att) == 135
    cpsmatch treat, pscore(ps) outcome(y) noreplacement caliper(.001)
    assert _support == 0 if treat
    capture cpsmatch treat, pscore(ps) noreplacement neighbor(2)
    assert _rc == 198
    capture cpsmatch treat, pscore(ps) noreplacement kernel
    assert _rc == 198
    * psmatch2 accepts radius with noreplacement and ignores noreplacement:
    * psmatch2's weights and support, and cpsmatch's radius without it
    drop _*
    psmatch2 treat, pscore(ps) noreplacement radius
    gen double ref_w = _weight
    gen double ref_s = _support
    drop _*
    cpsmatch treat, pscore(ps) radius
    gen double plain_w = _weight
    cpsmatch treat, pscore(ps) noreplacement radius
    assert _weight == ref_w | reldif(_weight, ref_w) < 1e-12
    assert _support == ref_s
    assert _weight == plain_w
    drop ref_w ref_s plain_w
    clear
    set obs 5
    gen byte treat = _n>2
    gen double ps = cond(_n==1,.25,cond(_n==2,.75,.5))
    cpsmatch treat, pscore(ps) noreplacement
    assert _n1[3]==_id[1] & _n1[4]==_id[2]
    assert _support[5]==0
    assert r(n_matched)==2
    clear
    set seed 12345
    set obs 500
    gen x1 = rnormal()
    gen x2 = rnormal()
    gen byte treat = runiform() < normal(.3*x1+.2*x2)
    gen double y = 2*treat+x1+x2+rnormal()
    gen double saved_y = y
    quietly psmatch2 treat x1 x2, outcome(y)
    local ref_att = r(att)
    local ref_seatt = r(seatt)
    foreach v in _pscore _weight _support _n1 _nn {
        gen double ref`v' = `v'
    }
    drop _*
    cpsmatch treat x1 x2, outcome(y)
    assert y == saved_y
    assert inrange(_pscore,0,1)
    assert _support == 1
    * As psmatch2, unused controls have a missing weight; used rows a positive one
    assert !missing(r(att))
    assert !missing(_weight) if _treated == 1
    assert missing(_weight) | _weight > 0
    * and the score, weights, support, matches and ATT are psmatch2's
    assert reldif(r(att), `ref_att') < 1e-10 & reldif(r(seatt), `ref_seatt') < 1e-10
    foreach v in _pscore _weight _support _n1 _nn {
        assert `v' == ref`v' | reldif(`v', ref`v') < 1e-10
    }
end

capture noisily p1_matching
if _rc test_fail "P1 matching" "r(`=_rc')"
else test_pass "P1 matching"
print_summary "matching_weights"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
