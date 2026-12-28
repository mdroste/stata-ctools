* Fixed-name plugin scalars can share a name, or a name prefix, with data.
do "tests/stata/lib/validate_setup.do"
set obs 100
generate double x=101-_n
generate double y=2*x+sin(x)
generate byte g=mod(_n,10)
tempname baseline bins V b
capture noisily {
    quietly cbinscatter y x, nograph
    matrix `bins'=e(bindata)
    generate double __cbinscatter_N_touse=72
    quietly cbinscatter y x, nograph
    assert e(N)==100 & e(N_dropped)==0
    generate double __cbinscatter_N=17
    generate byte __cbinscatter_discrete_used=1
    generate byte __cbinscatter_bins_used=2
    generate byte __cbinscatter_num_groups=3
    quietly cbinscatter y x, nograph genxq(bin)
    assert e(N)==100 & e(N_dropped)==0 & e(num_groups)==1 & e(discrete)==0
    assert !missing(bin)
    matrix `baseline'=e(bindata)
    assert mreldif(`baseline',`bins')==0
    assert __cbinscatter_N_touse==72 & __cbinscatter_N==17
}
if _rc test_fail "cbinscatter reads sample and bin counts from scalars" "r(`=_rc')"
else test_pass "cbinscatter reads sample and bin counts from scalars"

foreach mode in standard cluster constant {
    local spec "y x"
    local stats N df_m df_r sum_adev sum_rdev q_v sparsity bwidth iterations convcode nonunique r2_p
    if "`mode'"=="cluster" {
        local spec "y x, vce(cluster g) denmethod(kernel(gaussian))"
        local stats `stats' N_clust kbwidth
    }
    if "`mode'"=="constant" local spec "y"
    preserve
    capture noisily {
        quietly cqreg `spec'
        matrix `b'=e(b)
        matrix `V'=e(V)
        foreach stat of local stats {
            tempname ref_`stat'
            scalar `ref_`stat''=e(`stat')
        }
        foreach name in N K_keep sum_adev sum_rdev q_v sparsity bandwidth iterations ///
            converged nonunique singular N_clust kbwidth cons {
            generate double __cqreg_`name'=10300
        }
        quietly cqreg `spec'
        foreach stat of local stats {
            assert e(`stat')==scalar(`ref_`stat'')
        }
        matrix `baseline'=e(b)
        assert mreldif(`baseline',`b')==0
        matrix `baseline'=e(V)
        assert mreldif(`baseline',`V')==0
        assert __cqreg_sum_adev==10300
    }
    local rc=_rc
    restore
    if `rc' test_fail "cqreg scalar names with `mode' model" "r(`rc')"
    else test_pass "cqreg scalar names with `mode' model"
}

clear
set obs 100
generate long id=_n
generate double y1=id
generate double y2=2*id
generate double _creshape_threads_max=-99
local times load plan levels sort groups schema store
foreach t of local times {
    generate double _creshape_time_`t'=-99
}
foreach shape in long wide {
    capture noisily {
        quietly creshape `shape' y, i(id) j(wave) threads(1) verbose
        assert r(threads_max)==1
        foreach t of local times {
            assert r(time_`t')>=0 & r(time_`t')<.
            assert _creshape_time_`t'==-99
        }
        assert _creshape_threads_max==-99
        if "`shape'"=="long" assert _N==200 & y==wave*id
        else assert _N==100 & y1==id & y2==2*id
    }
    if _rc test_fail "creshape `shape' reads plugin timing and thread scalars" "r(`=_rc')"
    else test_pass "creshape `shape' reads plugin timing and thread scalars"
}
print_summary "table command scalar names"
global CTOOLS_TEST_COMPLETE "checks"
