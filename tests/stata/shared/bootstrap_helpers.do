* The shared bootstrap helper (build/_ctools_hdfe_boot.ado): option parsing,
* seeds, and the Stata-RNG uniforms behind draws(stata). The uniforms are
* mapped to multiplicities with the reference mapping, which the plugin's
* C mapping matches (tests/c/hdfe/boot_engine.c).

do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/bootstrap_reference.do"

quietly {

noi di as text "Running bootstrap helper checks..."

print_section "Option parsing"

_ctools_hdfe_boot parse, spec(bootstrap)
if "`r(kind)'" == "bootstrap" & r(reps) == 50 & "`r(draws)'" == "stata" & r(dots) == 1 & ///
    r(level) == c(level) & r(mse) == 0 & r(designopts) == 0 ///
    test_pass "parse: defaults (50 reps, draws(stata))"
else test_fail "parse defaults" "kind=`r(kind)' reps=`r(reps)' draws=`r(draws)' designopts=`r(designopts)'"

sysuse auto, clear
_ctools_hdfe_boot parse, spec(`"bootstrap, reps(200) seed(12) cluster(foreign) strata(rep78) mse level(90) nodots draws(stata)"')
if r(reps) == 200 & "`r(seed)'" == "12" & "`r(cluster)'" == "foreign" & "`r(strata)'" == "rep78" & ///
    r(mse) == 1 & r(level) == 90 & r(dots) == 0 & "`r(draws)'" == "stata" & r(designopts) == 1 ///
    test_pass "parse: every bootstrap option"
else test_fail "parse options" "reps=`r(reps)' seed=`r(seed)' cluster=`r(cluster)' strata=`r(strata)' draws=`r(draws)'"

_ctools_hdfe_boot parse, spec(robust)
if "`r(kind)'" == "robust" test_pass "parse: other vce() kinds pass through"
else test_fail "parse robust" "kind=`r(kind)'"

_ctools_hdfe_boot parse, spec(`"boot, sestub(se_) ci nreps dse(dse)"') fe
if "`r(sestub)'" == "se_" & r(ci) == 1 & r(nreps) == 1 & "`r(dse)'" == "dse" ///
    test_pass "parse: fixed-effect options with fe"
else test_fail "parse fe options" "sestub=`r(sestub)' ci=`r(ci)' dse=`r(dse)'"

foreach bad in "bootstrap, reps(1)" "bootstrap, cluster(foreign rep78)" "bootstrap, draws(slow)" ///
    "bootstrap, sestub(se_)" "bootstrap, nodots dots(5)" "bootstrap reps(5)" {
    capture _ctools_hdfe_boot parse, spec(`"`bad'"')
    if _rc == 198 test_pass "parse refuses: `bad'"
    else test_fail "parse refuses: `bad'" "rc=`=_rc'"
}

print_section "Seeds and Stata-RNG uniforms"

* seed() sets the seed before r(rngstate) is taken; fast takes two draws
set seed 5
local after_seed = c(rngstate)
scalar x1 = runiform()
scalar x2 = runiform()
local after_two = c(rngstate)
set seed 999
_ctools_hdfe_boot seed, seed(5) fast
if `"`r(rngstate)'"' == `"`after_seed'"' & `"`c(rngstate)'"' == `"`after_two'"' & ///
    "`r(seedhi)'" == string(floor(scalar(x1) * 2147483647), "%10.0f") & ///
    "`r(seedlo)'" == string(floor(scalar(x2) * 2147483647), "%10.0f") ///
    test_pass "seed: seed() first, r(rngstate) before draws, master seed from two draws"
else test_fail "seed" "rngstate or master seed differs"

* The uniforms, mapped as bsample maps them, give bsample's draws and leave
* the generator where bsample leaves it
foreach design in obs cluster {
    sysuse auto, clear
    keep price mpg foreign
    gen long id = _n
    gen cl = mod(_n * 7, 11)
    local opts = cond("`design'" == "cluster", "cluster(cl)", "")
    if "`design'" == "cluster" {
        sort cl, stable
        by cl: gen double cidx = (_n == 1)
        quietly count if cidx
        local units = r(N)
        replace cidx = sum(cidx)
    }
    else local units = _N
    gen double one = 1
    set seed 6161
    _ctools_hdfe_boot uniforms, units(`units') reps(3) generate(u)
    local state_helper = c(rngstate)
    * packed: replicate r's draws from position 2 (r - 1) units, then its
    * tie-breaks (in the cluster design, both in u1; for observations, one
    * variable each)
    forvalues r = 1/3 {
        local qd = 2 * (`r' - 1) * `units'
        local qt = `qd' + `units'
        if "`design'" == "cluster" {
            mata: st_store(., st_addvar("double", "hm`r'"), _bsref_clust(st_data(., "one"), ///
                st_data(., "cidx"), _bsref_packed("u", `qd', `units'), _bsref_packed("u", `qt', `units')))
        }
        else {
            mata: st_store(., st_addvar("double", "hm`r'"), _bsref_obs(st_data(., "one"), ///
                _bsref_packed("u", `qd', `units'), _bsref_packed("u", `qt', `units')))
        }
    }
    set seed 6161
    forvalues r = 1/3 {
        gen double bw`r' = .
        sort id
        if "`design'" == "cluster" sort cl, stable
        bsample, `opts' weight(bw`r')
    }
    local state_bsample = c(rngstate)
    local differ = 0
    forvalues r = 1/3 {
        count if hm`r' != bw`r'
        local differ = `differ' + r(N)
    }
    if `differ' == 0 & "`state_helper'" == "`state_bsample'" ///
        test_pass "uniforms: `design' bootstrap reproduces bsample and its RNG state"
    else test_fail "uniforms `design'" "`differ' weights differ"
}

noi print_summary "bootstrap_helpers"
}

    global CTOOLS_TEST_COMPLETE "checks"
