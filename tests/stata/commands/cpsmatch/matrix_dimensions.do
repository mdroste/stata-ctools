    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
    set seed 281107
    set obs 1000
    gen byte d=mod(_n,2)
    gen double y=d+rnormal()
    forvalues j=1/129 {
        gen double x`j'=rnormal()
    }
    quietly psmatch2 d, outcome(y) mahalanobis(x1-x65)
    scalar expected=r(att)
    quietly cpsmatch d, outcome(y) mahalanobis(x1-x65) threads(2)
    assert reldif(r(att),expected)<1e-10
    quietly cpsmatch d x1-x129, outcome(y) ai(1) threads(2)
    assert r(att)<. & r(seatt)<.
    global CTOOLS_TEST_COMPLETE "asserts"
