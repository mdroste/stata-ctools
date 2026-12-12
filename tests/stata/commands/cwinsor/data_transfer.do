* Combined target/by loading: index spaces, selection and exact grouping.
do "tests/stata/lib/validate_setup.do"
quietly {
    foreach n in 1 2 3 1000 20000 {
        clear
        set seed 981723
        set obs `n'
        gen long id = _n
        gen double x = rnormal()*50
        gen double y = rnormal()*2
        gen double z = mod(_n,13)
        replace x = .a if mod(_n,17)==0
        replace y = .z if mod(_n,31)==0
        gen double g = mod(_n,7) + 1e-9*mod(_n,3)
        replace g = .b if mod(_n,23)==0
        gen str20 s = cond(mod(_n,3)==0,"",cond(mod(_n,2),"prefix_a","prefix_b"))
        gen double shuffle=runiform()
        sort shuffle
        drop shuffle
        local sample
        if `n' > 3 local sample if mod(id,5)<2 in 2/`n'
        foreach byopt in "" "by(g)" "by(s)" "by(g s)" {
            foreach threads in 1 8 {
                foreach trimopt in "" trim {
                    foreach vars in "x" "x y z" {
                        cwinsor `vars' `sample', `byopt' `trimopt' cuts(5 95) suffix(_got) threads(`threads')
                        * Ungrouped trimming follows winsor2, which rounds the
                        * bounds through macros (see cwinsor/parity.do), so
                        * gstats can keep an observed extreme that both trim.
                        if "`trimopt'" == "trim" & "`byopt'" == "" {
                            winsor2 `vars' `sample', trim cuts(5 95) suffix(_ref)
                        }
                        else gstats winsor `vars' `sample', `byopt' `trimopt' cuts(5 95) suffix(_ref)
                        capture {
                            foreach v of local vars {
                                assert missing(`v'_got) == missing(`v'_ref)
                                assert `v'_got == `v'_ref | abs(`v'_got-`v'_ref)/max(abs(`v'_got),abs(`v'_ref)) < $DEFAULT_TOL if !missing(`v'_got)
                            }
                        }
                        local rc = _rc
                        drop *_got *_ref
                        if `rc' test_fail "winsor combined transport matches gstats" "`vars' `sample' `byopt' `trimopt' threads(`threads') differ"
                        else test_pass "winsor combined transport matches gstats"
                    }
                }
            }
        }
    }
}
print_summary "winsor_transport"
global CTOOLS_TEST_COMPLETE "checks"
