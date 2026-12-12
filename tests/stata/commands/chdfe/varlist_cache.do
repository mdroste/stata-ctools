* hdfe's Mata map points from original terms to actual residual variables.
do tests/stata/lib/validate_setup.do
set seed 4851
set obs 220
gen g = mod(_n,11)
gen time = _n
tsset time
gen double y = runiform()
gen a = mod(_n,3)
gen b = mod(_n,4)
gen double w = rnormal()
tempfile input
save `input'
local terms y i.a i.b#c.w L.w
quietly hdfe `terms', absorb(g) clear
local i = 0
foreach key of local terms {
    local ++i
    mata: st_local("want`i'", asarray(varlist_cache,"`key'"))
}
use `input', clear
mata: varlist_cache = asarray_create()
mata: asarray(varlist_cache,"stale","old")
quietly chdfe `terms', absorb(g) clear
local i = 0
foreach key of local terms {
    local ++i
    mata: assert(asarray(varlist_cache,"`key'") == st_local("want`i'"))
    mata: st_local("outputs", asarray(varlist_cache,"`key'"))
    confirm numeric variable `outputs'
}
mata: assert(asarray(varlist_cache,"stale")=="")
test_pass "clear publishes hdfe expansion keys for interactions, factors and lags"

use `input', clear
capture chdfe y y, absorb(g) clear
assert _rc==198
mata: assert(asarray(varlist_cache,"L.w")==st_local("want4"))
quietly chdfe w, absorb(g) generate(r_)
mata: assert(asarray(varlist_cache,"i.a")==st_local("want2"))
gen __1__a = 0
quietly chdfe i.a, absorb(g) clear
mata: st_local("outputs", asarray(varlist_cache,"i.a"))
assert "`outputs'" != "" & "`outputs'" != " __1__a __2__a"
confirm numeric variable `outputs'
mata: assert(asarray(varlist_cache,"L.w")=="")
mata: mata drop varlist_cache
test_pass "reruns, failed calls, generated variables and output name collisions"

print_summary "chdfe clear varlist cache"
global CTOOLS_TEST_COMPLETE "checks"
