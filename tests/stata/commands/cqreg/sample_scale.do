do tests/stata/lib/validate_setup.do
clear
set seed 1122
set obs 300
generate double x = rnormal()
generate double y = 1 + 2*x + rnormal()
generate long category = cond(_n<=240, _n, mod(_n,3))
generate long cluster = ceil(_n/10) if _n>240
generate str8 string_cluster = string(cluster) if !missing(cluster)
foreach cl in cluster string_cluster {
    quietly cqreg y x i.category if !missing(`cl'), vce(cluster `cl')
    matrix sample_b = e(b)
    matrix sample_V = e(V)
    local sample_names : colfullnames sample_b
    generate byte sample_explicit = e(sample)
    quietly cqreg y x i.category, vce(cluster `cl')
    assert e(N) == 60 & e(N_clust) == 6
    assert e(sample) == sample_explicit
    matrix sample_actual = e(b)
    local sample_actual_names : colfullnames sample_actual
    assert "`sample_names'" == "`sample_actual_names'"
    assert mreldif(e(b),sample_b) == 0 & mreldif(e(V),sample_V) == 0
    drop sample_explicit
    test_pass "cluster sample precedes factors: `cl'"
}

clear
set seed 1122
set obs 100
generate double x = rnormal()
generate double y = 1 + 2*x + rnormal()
generate double scaled_y = y
generate int scale_cluster = ceil(_n/10)
foreach vce in iid robust "cluster scale_cluster" {
    foreach density in fitted residual kernel {
        if "`vce'" != "iid" & "`density'" == "residual" continue
        * Use qreg in ordinary response units as the reference. Its own
        * robust VCE and numerical rank can change at extreme response scales.
        if "`vce'" != "cluster scale_cluster" ///
            benchmark_qreg y x, vce(`vce') denmethod(`density') ///
                testname("scale reference `vce' `density'")
        quietly cqreg y x, vce(`vce') denmethod(`density')
        matrix scale_b = e(b)
        matrix scale_V = e(V)
        foreach stat in sum_adev sum_rdev q_v sparsity kbwidth {
            scalar scale_`stat' = e(`stat')
        }
        quietly predict double unit_prediction, xb
        foreach factor in 1 1e-8 1e-14 1e8 1e-50 1e50 1e100 {
            replace scaled_y = y * `factor'
            quietly cqreg scaled_y x, vce(`vce') denmethod(`density')
            matrix restored_b = e(b) / `factor'
            matrix restored_V = e(V) / (`factor'^2)
            assert_matrix_equal restored_b scale_b $DEFAULT_SIGFIGS "scale b `vce' `density' `factor'"
            assert_matrix_equal restored_V scale_V $DEFAULT_SIGFIGS "scale V `vce' `density' `factor'"
            foreach stat in sum_adev sum_rdev q_v sparsity kbwidth {
                if !missing(scale_`stat') {
                    local restored = e(`stat') / `factor'
                    assert_scalar_equal `restored' `=scale_`stat'' $DEFAULT_SIGFIGS "scale `stat' `vce' `density' `factor'"
                }
                else assert missing(e(`stat'))
            }
            quietly predict double scaled_prediction, xb
            replace scaled_prediction = scaled_prediction / `factor'
            assert_var_equal scaled_prediction unit_prediction $DEFAULT_SIGFIGS "scale predictions `vce' `density' `factor'"
            drop scaled_prediction
            assert e(df_r) == 98 & e(N) == 100 & e(convcode) == 0 & e(rank) == 2
        }
        drop unit_prediction
    }
}

* Dynamic range: one large response, or a large level, must not turn qreg's
* absolute density and residual cutoffs into cutoffs relative to max|y|.
preserve
clear
set seed 20261102
set obs 500
generate double x = rnormal()
generate int range_cluster = ceil(_n/25)
generate double wage = exp(3 + .1*x + .5*rnormal())
generate double range_y = .
foreach case in "outlier 999999999" "outlier 1e13" "level 1e9" {
    gettoken kind value : case
    replace range_y = wage
    if "`kind'" == "outlier" replace range_y = `value' in 1
    else replace range_y = `value' + wage
    foreach vce in iid robust {
        benchmark_qreg range_y x, vce(`vce') testname("dynamic range `kind'`value' `vce'")
    }
    * At a level of 1e9, qreg's own excluster VCE is wrong in its leading
    * digit (up to 20%), while its iid and robust VCEs keep seven figures.
    * The level case therefore takes the cluster reference from qreg on the
    * exactly shifted response: the same model with the intercept moved.
    if "`kind'" == "outlier" quietly qreg range_y x, vce(excluster range_cluster)
    else {
        generate double range_shifted = range_y - `value'
        quietly qreg range_shifted x, vce(excluster range_cluster)
        drop range_shifted
    }
    matrix range_reference_b = e(b)
    matrix range_reference_V = e(V)
    if "`kind'" == "level" matrix range_reference_b[1,2] = range_reference_b[1,2] + `value'
    quietly cqreg range_y x, vce(cluster range_cluster)
    matrix range_b = e(b)
    matrix range_V = e(V)
    assert_matrix_equal range_b range_reference_b $DEFAULT_SIGFIGS "dynamic range b `kind'`value' cluster"
    assert_matrix_equal range_V range_reference_V $DEFAULT_SIGFIGS "dynamic range V `kind'`value' cluster"
}
* Above N=1000 the auxiliary fits skip crossover, so their gap tolerance
* alone sets the density accuracy; a large level must not loosen it.
clear
set obs 1200
generate double x = rnormal()
generate double range_y = 1e4 + x + rnormal()
foreach vce in iid robust {
    benchmark_qreg range_y x, vce(`vce') testname("auxiliary accuracy at level 1e4 `vce'")
}
restore

* A one-cluster covariance is undefined: qreg posts a zero e(V) with rank 0
* (df_r = N) and displays no uncertainty; cqreg posts the same at every scale.
replace scale_cluster = 1
foreach density in fitted kernel {
    quietly qreg y x, vce(excluster scale_cluster, `density')
    matrix single_cluster_reference = r(table)
    matrix single_cluster_reference_V = e(V)
    local single_cluster_rank = e(rank)
    local single_cluster_df_r = e(df_r)
    foreach factor in 1e-14 1 1e100 {
        replace scaled_y = y * `factor'
        quietly cqreg scaled_y x, vce(cluster scale_cluster) denmethod(`density')
        matrix single_cluster_table = r(table)
        matrix single_cluster_V = e(V)
        assert mreldif(single_cluster_V, single_cluster_reference_V) == 0
        assert e(rank) == `single_cluster_rank' & e(df_r) == `single_cluster_df_r'
        assert e(N) == 100 & e(N_clust) == 1 & e(convcode) == 0
        forvalues row = 2/6 {
            scalar reference_uncertainty = single_cluster_reference[`row',1]
            scalar actual_uncertainty = single_cluster_table[`row',1]
            assert missing(reference_uncertainty) & missing(actual_uncertainty)
        }
        test_pass "undefined one-cluster VCE `density' scale `factor'"
    }
}

* Host posting at tiny scales can discard V. Either preserve the covariance
* of the equivalent unit-scale fit or reject the post; never publish zero V.
foreach factor in 1e-100 {
    quietly cqreg y x
    matrix posting_reference=e(V)
    replace scaled_y = y * `factor'
    capture cqreg scaled_y x
    local postrc=_rc
    if `postrc'==0 {
        matrix posting_actual=e(V)/(`factor'^2)
        assert mreldif(posting_actual,posting_reference)<1e-7
        assert posting_actual[1,1]>0
    }
    else {
        assert `postrc'==498
        capture matrix discarded_V = e(V)
        assert _rc == 301
    }
    test_pass "preserve or reject covariance at host posting scale `factor'"
}
replace scaled_y = 1e-14
capture cqreg scaled_y x
assert _rc == 198
test_pass "truly constant response remains rejected"
* A covariance that underflows to subnormal values or zero, or overflows
* Stata's largest double, in the units of y is refused with r(498) before
* anything is posted (it would otherwise post a zero matrix, or stop with
* r(504) after posting); the previous e() is kept, as for other plugin errors
foreach vce in iid robust {
    foreach factor in 1e-160 1e-165 1e155 {
        replace scaled_y = y * `factor'
        quietly cqreg y x
        matrix unrepresentable_prior = e(b)
        capture cqreg scaled_y x, vce(`vce')
        local scale_rc = _rc
        matrix unrepresentable_after = e(b)
        if `scale_rc' == 498 & mreldif(unrepresentable_after, unrepresentable_prior) == 0 ///
            & "`e(depvar)'" == "y" test_pass "reject unrepresentable covariance `vce' `factor'"
        else test_fail "reject unrepresentable covariance `vce' `factor'" "rc `scale_rc'"
    }
}
do "tests/stata/lib/audit_four_regressions.do" cqreg
print_summary "cqreg sample and response scales"
global CTOOLS_TEST_COMPLETE "checks"
