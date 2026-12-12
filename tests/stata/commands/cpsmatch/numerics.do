* cpsmatch with 150 outcomes (z_j = y + j): the last outcome's ATT is
* psmatch2's, every matched outcome keeps the same offset for each method,
* and user variables named like the matching outputs are left alone.
do "tests/stata/lib/validate_setup.do"
set seed 281102
set obs 400
gen double x=rnormal()
gen byte d=runiform()<invlogit(x)
gen double y=x+rnormal()+d
forvalues j=1/150 {
    gen double z`j'=y+`j'
}
quietly psmatch2 d, outcome(z150) mahalanobis(x)
scalar expected=r(att)
capture noisily {
    quietly cpsmatch d, outcome(z1-z150) mahalanobis(x) threads(1)
    assert reldif(r(att_z150),expected)<1e-10
    assert reldif(_z150,_z1+149)<1e-12 if _treated==1 & _support==1
}
if _rc test_fail "cpsmatch 150 outcomes, mahalanobis(): psmatch2's ATT, matched outcomes consistent" "r(`=_rc')"
else test_pass "cpsmatch 150 outcomes, mahalanobis(): psmatch2's ATT, matched outcomes consistent"
capture noisily {
    quietly cpsmatch d, outcome(z1-z150) mahalanobis(x) neighbor(150) threads(2)
    assert reldif(_z150,_z1+149)<1e-12 if _treated==1 & _support==1
}
if _rc test_fail "cpsmatch 150 outcomes, neighbor(150): matched outcomes consistent" "r(`=_rc')"
else test_pass "cpsmatch 150 outcomes, neighbor(150): matched outcomes consistent"
foreach method in kernel "llr kerneltype(normal)" {
    capture noisily {
        quietly cpsmatch d x, outcome(z1-z150) `method' threads(1)
        assert reldif(_z150,_z1+149)<1e-10 if _treated==1 & _support==1
    }
    if _rc test_fail "cpsmatch 150 outcomes, `method': matched outcomes consistent" "r(`=_rc')"
    else test_pass "cpsmatch 150 outcomes, `method': matched outcomes consistent"
}
gen byte _self_y_run1=42
gen byte _s_y_keep=43
capture noisily {
    quietly cpsmatch d x, outcome(y) ai(1) threads(1)
    assert _self_y_run1==42
}
if _rc test_fail "cpsmatch ai(1) leaves a user variable _self_y_run1 alone" "r(`=_rc')"
else test_pass "cpsmatch ai(1) leaves a user variable _self_y_run1 alone"
capture noisily {
    quietly cpsmatch d x, outcome(y) llr kerneltype(normal) threads(1)
    assert _s_y_keep==43
}
if _rc test_fail "cpsmatch llr leaves a user variable _s_y_keep alone" "r(`=_rc')"
else test_pass "cpsmatch llr leaves a user variable _s_y_keep alone"
* kernel ignores neighbor(), so neighbor(0) is accepted as in psmatch2: its
* ATT and weights, the same bits as cpsmatch kernel without it
drop _*
quietly psmatch2 d x, outcome(y) kernel neighbor(0)
scalar expected=r(att)
gen double ref_w=_weight
drop _*
quietly cpsmatch d x, outcome(y) kernel
scalar plain=r(att)
gen double plain_w=_weight
capture noisily {
    quietly cpsmatch d x, outcome(y) kernel neighbor(0)
    assert reldif(r(att),expected)<1e-10
    assert r(att)==scalar(plain)
    assert _weight==ref_w | reldif(_weight,ref_w)<1e-10
    assert _weight==plain_w
}
if _rc test_fail "cpsmatch kernel runs with neighbor(0)" "r(`=_rc')"
else test_pass "cpsmatch kernel runs with neighbor(0)"
print_summary "cpsmatch_numerics"
    global CTOOLS_TEST_COMPLETE "checks"
