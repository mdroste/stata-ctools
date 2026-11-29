    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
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
    quietly cpsmatch d, outcome(z1-z150) mahalanobis(x) threads(1)
    assert reldif(r(att_z150),expected)<1e-10
    assert reldif(_z150,_z1+149)<1e-12 if _treated==1 & _support==1
    quietly cpsmatch d, outcome(z1-z150) mahalanobis(x) neighbor(150) threads(2)
    assert reldif(_z150,_z1+149)<1e-12 if _treated==1 & _support==1
    foreach method in kernel "llr kerneltype(normal)" {
        quietly cpsmatch d x, outcome(z1-z150) `method' threads(1)
        assert reldif(_z150,_z1+149)<1e-10 if _treated==1 & _support==1
    }
    gen byte _self_y_run1=42
    gen byte _s_y_keep=43
    quietly cpsmatch d x, outcome(y) ai(1) threads(1)
    assert _self_y_run1==42
    quietly cpsmatch d x, outcome(y) llr kerneltype(normal) threads(1)
    assert _s_y_keep==43
    quietly cpsmatch d x, outcome(y) kernel neighbor(0)
    global CTOOLS_TEST_COMPLETE "asserts"
