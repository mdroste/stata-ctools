do "tests/stata/lib/validate_setup.do"
quietly {
clear
set seed 74629
set obs 3000
gen long order=_n
gen int a=ceil(runiform()*50)
gen int b=ceil(runiform()*30)
gen double t=rnormal()
gen double u=rnormal()
gen double y=2*a-b+t+rnormal()
gen double x=a+2*b+rnormal()
gen double w=1+mod(_n,4)
gen str8 s="a"+string(a)
replace y=. if mod(_n,53)==0
replace a=. if mod(_n,59)==0
replace a=999 if _n==7
foreach mode in "gen(h_)" "clear" {
    foreach effects in "a" "a#c.t" "a#c.t b" "a##c.t" {
        preserve
        capture noisily {
            char _dta[has_intercept] stale
            hdfe y, absorb(`effects') `mode'
            local expected : char _dta[has_intercept]
            assert inlist("`expected'", "0", "1")
            restore, preserve
            char _dta[has_intercept] stale
            chdfe y, absorb(`effects') `mode'
            assert "`: char _dta[has_intercept]'" == "`expected'"
        }
        local rc = _rc
        restore
        if `rc' test_fail "has_intercept with `effects' and `mode'" "r(`rc')"
        else test_pass "has_intercept with `effects' and `mode'"
    }
}
capture noisily {
    foreach absorb in "a" "a b" "a#b" "a##c.t b" "a#c.t b" "a##c.(t u) b" {
        foreach wt in "" "[aw=w]" "[fw=w]" "[pw=w]" {
            * The hdfe 3 default CG can stagnate above its requested tolerance.
            * Plain projections agree with explicit dummy-variable OLS here.
            hdfe y x if order>5 `wt', absorb(`absorb') gen(ref_) sample(refsample) tol(1e-12) accel(none)
            local df=e(df_a)
            local nh=e(N_hdfe)
            local ne=e(N_hdfe_extended)
            assert `ne'<.
            forvalues j=1/`ne' {
                foreach field in K`j' M`j' M`j'_exact M`j'_nested G`j' {
                    local ref_`field'=e(`field')
                    assert `ref_`field''<.
                }
            }
            chdfe y x if order>5 `wt', absorb(`absorb') gen(got_) sample(gotsample) tol(1e-12)
            assert e(df_a)==`df' & e(N_hdfe)==`nh' & e(N_hdfe_extended)==`ne'
            forvalues j=1/`ne' {
                foreach field in K`j' M`j' M`j'_exact M`j'_nested G`j' {
                    assert e(`field')==`ref_`field''
                }
            }
            assert refsample==gotsample
            assert_var_equal got_y ref_y $DEFAULT_SIGFIGS "hdfe `absorb' `wt' y"
            assert_var_equal got_x ref_x $DEFAULT_SIGFIGS "hdfe `absorb' `wt' x"
            assert order==_n
            drop got_* ref_* refsample gotsample
        }
    }
}
if _rc test_fail "weighted projections, interactions, slopes, singleton samples, and degrees of freedom" "r(`=_rc')"
else test_pass "weighted projections, interactions, slopes, singleton samples, and degrees of freedom"
capture noisily {
    foreach dof in "all" "none" "firstpair" "pairwise" "clusters" "continuous" {
        * hdfe 3.2.9 parses firstpair but its Mata routine expects firstpairs.
        * With two effects, pairwise is the same adjustment and is a usable oracle.
        local refdof = cond("`dof'"=="firstpair","pairwise","`dof'")
        hdfe y x, absorb(a b) gen(ref_) clustervars(a) dof(`refdof') keepsingletons tol(1e-12) accel(none)
        local df=e(df_a)
        local m=e(mobility)
        local ne=e(N_hdfe_extended)
        forvalues j=1/`ne' {
            foreach field in K`j' M`j' M`j'_exact M`j'_nested G`j' {
                local ref_`field'=e(`field')
                assert `ref_`field''<.
            }
        }
        chdfe y x, absorb(a b) gen(got_) clustervars(a) dof(`dof') keepsingletons tol(1e-12)
        assert e(df_a)==`df' & e(mobility)==`m'
        assert e(N_hdfe_extended)==`ne'
        forvalues j=1/`ne' {
            foreach field in K`j' M`j' M`j'_exact M`j'_nested G`j' {
                assert e(`field')==`ref_`field''
            }
        }
        assert_var_equal got_y ref_y $DEFAULT_SIGFIGS "cluster nesting and dof(`dof')"
        drop got_* ref_*
    }
}
if _rc test_fail "cluster nesting and degrees-of-freedom options" "r(`=_rc')"
else test_pass "cluster nesting and degrees-of-freedom options"
* hdfe refuses string effects (r(109)); its reference absorbs their group
* numbers, the same partition
capture noisily {
    egen long s_group = group(s)
    hdfe y x, absorb(s_group b) gen(ref_) tol(1e-12) keepsingletons accel(none)
    drop s_group
    foreach trans in sym kac cim {
        foreach accel in none cg sd aitken {
            if "`trans'"=="kac" & "`accel'"=="cg" continue
            chdfe y x, absorb(s b) gen(got_) tol(1e-12) keepsingletons ///
                transform(`trans') acceleration(`accel') threads(4) pool(1) verbose
            assert_var_equal got_y ref_y $DEFAULT_SIGFIGS "transform `trans' acceleration `accel'"
            drop got_*
        }
    }
    drop ref_*
}
if _rc test_fail "solver choices, strings, pool size and threads" "r(`=_rc')"
else test_pass "solver choices, strings, pool size and threads"
capture noisily {
    chdfe y x, absorb(a b) gen(ref_) sample(refsample) groupvar(mobility) tol(1e-12)
    * Clear retains only requested variables, so compare through saved data below.
    preserve
    keep if refsample
    keep order ref_y ref_x
    tempfile expected
    save `expected'
    restore
    preserve
    chdfe y x, absorb(a b) clear keepvars(order) keepids tol(1e-12)
    confirm variable __ID1__ __ID2__
    merge 1:1 order using `expected', assert(match) nogen
    assert_var_equal y ref_y $DEFAULT_SIGFIGS "clear sample and values"
    restore
    drop ref_* refsample mobility
    * Failure must leave all user variables and observations unchanged.
    capture chdfe y x, absorb(a b) clear maxit(1) tol(1e-16)
    assert _rc==430
    assert order==_n
    confirm variable y x a b t u w s
    gen double xy = 1
    capture chdfe y, absorb(a) gen(x)
    assert _rc==110
    assert xy==1
    drop xy
    capture chdfe y if 0, absorb(a) gen(z_)
    assert _rc==2000
    capture confirm variable z_y
    assert _rc==111
}
if _rc test_fail "clear output, saved IDs, empty sample and rollback" "r(`=_rc')"
else test_pass "clear output, saved IDs, empty sample and rollback"
* Factor variables and time-series operators have the reference output names.
capture noisily {
    replace y=1 if missing(y)
    tsset order
    hdfe y i.b L.x, absorb(a) gen(ref_) keepsingletons tol(1e-12)
    chdfe y i.b L.x, absorb(a) gen(got_) keepsingletons tol(1e-12)
    unab refvars : ref_*
    foreach v of local refvars {
        local dest : subinstr local v "ref_" "got_"
        assert_var_equal `v' `dest' $DEFAULT_SIGFIGS "factor and time-series expansion"
    }
}
if _rc test_fail "factor and time-series varlist" "r(`=_rc')"
else test_pass "factor and time-series varlist"
drop ref_* got_*
capture noisily {
    chdfe y x, absorb(a b) gen(base_) tol(1e-12)
    foreach diagnostic in "verbose(1)" "v(0)" "verbosity(1)" "timeit" {
        chdfe y x, absorb(a b) gen(test_) tol(1e-12) `diagnostic' maxit(.)
        assert test_y==base_y & test_x==base_x
        drop test_*
    }
    * the package version: ctools, version and the ado file's header
    chdfe, version
    local chdfe_version `"`e(version)'"'
    ctools, version
    assert `"`chdfe_version'"' == `"`r(version)'"'
    tempname fh
    findfile chdfe.ado
    file open `fh' using `"`r(fn)'"', read text
    file read `fh' header
    file close `fh'
    assert word(`"`header'"', 3) == `"`chdfe_version'"'
}
if _rc test_fail "diagnostics, unlimited iterations, and version" "r(`=_rc')"
else test_pass "diagnostics, unlimited iterations, and version"
clear
input double(a b y expected)
20 4 1 2
20 5 2 2
10 1 3 1
10 2 4 1
21 5 5 2
21 4 6 2
11 2 7 1
11 1 8 1
end
capture noisily {
    hdfe y, absorb(a b) gen(ref_) groupvar(refgroup) accel(none)
    local df=e(df_a)
    chdfe y, absorb(a b) gen(got_) groupvar(gotgroup)
    assert e(df_a)==`df'
    assert gotgroup==expected & refgroup==expected
    assert_var_equal got_y ref_y $DEFAULT_SIGFIGS "disconnected mobility groups"
    chdfe y, absorb(a) gen(one_) groupvar(no_pair)
    capture confirm variable no_pair
    assert _rc==111
}
if _rc test_fail "mobility group numbering and absent eligible pair" "r(`=_rc')"
else test_pass "mobility group numbering and absent eligible pair"
clear
set seed 68481
set obs 1000
gen int a=mod(_n,11)
gen int b=mod(_n,13)
gen double t=rnormal()
gen double y=rnormal()+a+b
gen double w=1+runiform()
capture noisily {
    hdfe y [aw=w], absorb(a##c.t b) gen(base_) tol(1e-12) accel(none)
    foreach scale in 1e-200 1e200 {
        gen double z=y*`scale'
        gen double scaled_t=t*`scale'
        gen double scaled_w=w*`scale'
        chdfe z [aw=scaled_w], absorb(a##c.scaled_t b) gen(out_) tol(1e-12)
        replace out_z=out_z/`scale'
        assert_var_equal out_z base_y $DEFAULT_SIGFIGS "outcome, slope and weight scaling"
        drop z scaled_t scaled_w out_z
    }
}
if _rc test_fail "extreme finite scales" "r(`=_rc')"
else test_pass "extreme finite scales"
* Clear keeps source variables used by expanded terms and simple weights.
* against hdfe's clear keepids: the same variables in the same order, the
* same rows and residuals
capture noisily {
    gen long id=_n
    tsset id
    preserve
    hdfe y L.t i.b [aw=w], absorb(a) clear keepids
    unab want : *
    tempfile clear_ref
    save `clear_ref'
    restore
    preserve
    chdfe y L.t i.b [aw=w], absorb(a) clear keepids
    unab got : *
    assert "`got'" == "`want'"
    assert _N==999
    foreach v of local got {
        rename `v' got`v'
    }
    merge 1:1 _n using `clear_ref', assert(match) nogen
    foreach v of local want {
        assert reldif(got`v', `v') < 1e-7
    }
}
if _rc test_fail "clear factor/time sources and weight retention" "r(`=_rc')"
else test_pass "clear factor/time sources and weight retention"
capture restore
* Option abbreviations and if expressions containing "v(" are parsed as hdfe
* parses them (verbose(#) is a separate option, not a text rewrite)
clear
set seed 3
set obs 500
gen long id = ceil(_n/5)
gen int t = mod(_n,7)
gen str4 sid = "s" + string(mod(id,3))
gen double x = rnormal()
gen double y = x + rnormal()
gen int cl = ceil(id/10)
foreach o in "v(1)" "verbose(1)" "clusterv(cl)" "groupv(gg)" {
    hdfe y x, absorb(id t) gen(ref_) `o'
    capture drop gg
    capture chdfe y x, absorb(id t) gen(got_) `o'
    if _rc test_fail "option `o'" "rc=`=_rc'"
    else {
        assert_var_equal got_y ref_y $DEFAULT_SIGFIGS "option `o'"
        drop got_*
    }
    drop ref_*
    capture drop gg
}
hdfe y x if abbrev(sid,4)=="s1", absorb(id) gen(ref_)
capture chdfe y x if abbrev(sid,4)=="s1", absorb(id) gen(got_)
if _rc test_fail "if abbrev()" "rc=`=_rc'"
else assert_var_equal got_y ref_y $DEFAULT_SIGFIGS "if abbrev()"
drop ref_* got_*
* hdfe's clear keepvars(): the same variables in the same order, values
preserve
hdfe y x, absorb(id t) clear keepv(t)
gen long kv_order = _n
tempfile kv_ref
save `kv_ref'
restore
preserve
capture noisily {
    chdfe y x, absorb(id t) clear keepv(t)
    unab got : *
    assert "`got'" == "t y x"
    gen long kv_order = _n
    rename (t y x) (got_t got_y got_x)
    merge 1:1 kv_order using `kv_ref', assert(match) nogen
    assert got_t == t
    assert reldif(got_y, y) < 1e-7 & reldif(got_x, x) < 1e-7
}
if _rc test_fail "clear keepv()" "r(`=_rc')"
else test_pass "clear keepv()"
restore

}
* CHDFE-01 to CHDFE-06: hdfe's abbreviations g() and tra(), its
* experimental transform and acceleration, Kaczmarz with conjugate gradient,
* slopes with time-series operators, and the variables clear keeps
capture noisily {
    sysuse auto, clear
    quietly hdfe price weight, absorb(turn foreign) g(ref_) tol(1e-12) accel(none)
    quietly chdfe price weight, absorb(turn foreign) g(got_) tol(1e-12)
    assert_var_equal got_price ref_price $DEFAULT_SIGFIGS "CHDFE-01 g() abbreviation"
    drop got_*
    foreach o in "tra(cim)" "transform(random_kaczmarz)" "transform(rand)" ///
        "acceleration(hybrid)" "tra(rand) accel(hybrid)" {
        quietly chdfe price weight, absorb(turn foreign) gen(got_) tol(1e-12) `o'
        assert_var_equal got_price ref_price $DEFAULT_SIGFIGS "CHDFE-02/03/04 `o'"
        assert_var_equal got_weight ref_weight $DEFAULT_SIGFIGS "CHDFE-02/03/04 `o' weight"
        drop got_*
    }
    * Nonsymmetric forward CG: hdfe converges here (6854 iterations), and
    * chdfe must reach the same answer
    capture quietly chdfe price weight, absorb(turn foreign) gen(got_) tol(1e-12) transform(kaczmarz) acceleration(cg)
    local kac_rc = _rc
    if `kac_rc' test_fail "CHDFE-04 transform(kaczmarz) acceleration(cg)" "r(`kac_rc'); hdfe converges"
    else {
        assert_var_equal got_price ref_price $DEFAULT_SIGFIGS "CHDFE-04 transform(kaczmarz) acceleration(cg)"
        assert_var_equal got_weight ref_weight $DEFAULT_SIGFIGS "CHDFE-04 transform(kaczmarz) acceleration(cg) weight"
        drop got_*
    }
    drop ref_*
    * hdfe and chdfe both refuse a slope variable with a time-series operator
    generate t = _n
    tsset t
    capture hdfe price weight, absorb(turn foreign#c.L.length) gen(ref_)
    local rc = _rc
    capture chdfe price weight, absorb(turn foreign#c.L.length) gen(got_)
    assert _rc == 101 & `rc' == 101
}
if _rc test_fail "CHDFE-01 to 05 abbreviations, solvers and slopes" "r(`=_rc')"
else test_pass "CHDFE-01 to 05 abbreviations, solvers and slopes"
* clear keeps what hdfe keeps: no absorbed or cluster variables
local fails
foreach c in "price weight, absorb(turn foreign##c.length) clear" ///
    "price weight, absorb(turn foreign##c.length) clear keepids" ///
    "price weight, absorb(turn foreign##c.length) clear keepvars(make) clustervars(rep78)" ///
    "price weight [aw=mpg], absorb(turn) clear keepids clustervars(rep78)" ///
    "price weight [fw=rep78], absorb(turn) clear keepvars(mpg make)" ///
    "price i.rep78 weight, absorb(turn) clear" {
    sysuse auto, clear
    capture noisily {
        quietly hdfe `c'
        quietly describe, varlist
        local ref `r(varlist)'
        sysuse auto, clear
        quietly chdfe `c'
        quietly describe, varlist
        assert "`r(varlist)'" == "`ref'"
    }
    if _rc local fails `"`fails' [`c']"'
}
if `"`fails'"' == "" test_pass "CHDFE-06 variables kept by clear"
else test_fail "CHDFE-06 variables kept by clear" `"`fails'"'
* A group-constant slope remains redundant at extreme scale.
clear
set obs 96
gen int group=mod(floor((_n-1)/2),3)
gen double slope=(group+1)*1e200
gen double y=3*group+cond(mod(_n,2),1,-1)
gen double w=cond(mod(_n,2),1,2)
capture noisily {
    foreach wt in "" "[aw=w]" {
        chdfe y `wt', absorb(group##c.slope) gen(got_) tol(1e-12)
        assert e(K1)==3 & e(K2)==3 & e(M1)==0 & e(M2)==3 & e(df_a)==3
        assert e(N_hdfe)==1 & e(N_hdfe_extended)==2 & e(G1)==1 & e(G2)==1
        if "`wt'"=="" assert abs(got_y-cond(mod(_n,2),1,-1))<1e-12
        else assert abs(got_y-cond(mod(_n,2),4/3,-2/3))<1e-12
        drop got_*
    }
}
if _rc test_fail "constant slopes retain exact redundancy at extreme scale" "r(`=_rc')"
else test_pass "constant slopes retain exact redundancy at extreme scale"
* Extreme scales that erase groups, slopes or the response are refused, and
* the data are left as they were
clear
set obs 8
generate g=ceil(_n/2)
generate double y=_n
generate double w=cond(_n<=4,1e-200,1e200)
capture noisily {
    capture chdfe y [aw=w], absorb(g) gen(r_)
    assert _rc==498
    capture confirm variable r_y
    assert _rc==111
    assert y==_n
}
if _rc test_fail "chdfe rejects weights that erase small groups" "r(`=_rc')"
else test_pass "chdfe rejects weights that erase small groups"
clear
set obs 12
generate g=ceil(_n/3)
generate double x=cond(g<=2,1e-200,1e200)*mod(_n,3)
generate double y=mod(_n,3)
capture noisily {
    capture chdfe y, absorb(g#c.x) gen(r_) keepsingletons
    assert _rc==498
    capture confirm variable r_y
    assert _rc==111
    assert y==mod(_n,3)
}
if _rc test_fail "chdfe rejects slopes that erase small groups" "r(`=_rc')"
else test_pass "chdfe rejects slopes that erase small groups"
generate double w=cond(g<=2,1e-150,1)
replace x=cond(g<=2,1e-150,1)*mod(_n,3)
capture noisily {
    capture chdfe y [aw=w], absorb(g#c.x) gen(r_) keepsingletons
    assert _rc==498
}
if _rc test_fail "chdfe rejects weighted slope norm underflow" "r(`=_rc')"
else test_pass "chdfe rejects weighted slope norm underflow"
replace x=mod(_n,3)
replace y=cond(g<=2,1e-200,1e200)*mod(_n,3)
capture noisily {
    capture chdfe y, absorb(g) clear
    assert _rc==498
    assert _N==12
    assert y==cond(g<=2,1e-200,1e200)*mod(_n,3)
}
if _rc test_fail "chdfe rejects response underflow before clear publication" "r(`=_rc')"
else test_pass "chdfe rejects response underflow before clear publication"
* A slope named twice is one slope
clear
set obs 400
set seed 12
generate pid=ceil(_n/8)
generate double x1=rnormal()
generate double x2=rnormal()
generate double y=rnormal()
foreach a in "pid##c.(x1 x1)" "pid#c.(x1 x1)" "pid##c.(x1 x2 x1)" {
    capture noisily {
        quietly hdfe y, absorb(`a') gen(h_)
        local df=e(df_a)
        local ext `e(extended_absvars)'
        quietly chdfe y, absorb(`a') gen(c_)
        assert e(df_a)==`df' & "`e(extended_absvars)'"=="`ext'"
        assert reldif(c_y,h_y)<1e-6
    }
    if _rc test_fail "chdfe repeated slope: `a'" "r(`=_rc')"
    else test_pass "chdfe repeated slope: `a'"
    capture drop h_* c_*
}
* The base level of a lagged factor variable is left out, as in hdfe
clear
set obs 400
set seed 12
generate id=ceil(_n/20)
bysort id: generate t=_n
xtset id t
generate g=mod(_n+floor(_n/7),3)
generate double y=rnormal()
foreach v in "L.i.g" "ib2L.g" "L(0/1).i.g" "L2.ib1.g" "i.g#L.i.g" "L.ibn.g" {
    capture noisily {
        quietly hdfe y `v', absorb(id) gen(q_)
        quietly ds q_*
        local expected `r(varlist)'
        drop q_*
        quietly chdfe y `v', absorb(id) gen(q_)
        quietly ds q_*
        assert "`r(varlist)'"=="`expected'"
    }
    if _rc test_fail "chdfe base levels of `v'" "r(`=_rc')"
    else test_pass "chdfe base levels of `v'"
    capture drop q_*
}
* Rejected options say why
do "tests/stata/lib/message_helpers.do"
sysuse auto, clear
_ct_says "options clear and sample() may not be combined" 198 : chdfe price, absorb(rep78) clear sample(used)
_ct_says "options keepids and keepvars() require clear" 198 : chdfe price, absorb(rep78) generate(r_) keepids
_ct_says "threads() must be between 0 and 256" 198 : chdfe price, absorb(rep78) generate(r_) threads(999)
_ct_says "transform() must be" 198 : chdfe price, absorb(rep78) generate(r_) transform(foo)
_ct_says "acceleration() must be" 198 : chdfe price, absorb(rep78) generate(r_) acceleration(foo)
_ct_says "tolerance() must be" 198 : chdfe price, absorb(rep78) generate(r_) tolerance(2)
_ct_says "needs a categorical variable" 198 : chdfe price, absorb(c.weight) generate(r_)
_ct_says "no observations" 2000 : chdfe price if price<0, absorb(rep78) generate(r_)
generate long __alone = _n
_ct_says "no observations left after dropping singletons" 2000 : chdfe price, absorb(__alone) generate(r_)
* A projection that stops at maxiter() says so, as hdfe does, not a generic failure
_ct_says "convergence not achieved in 2 iterations" 430 : chdfe price weight, absorb(rep78 turn foreign) generate(r_) maxiter(2)
noisily print_summary "chdfe"
global CTOOLS_TEST_COMPLETE "checks"
