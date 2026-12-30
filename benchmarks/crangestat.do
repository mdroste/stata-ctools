* Run once per build in a fresh session from the project root.
* do benchmarks/crangestat.do [package_directory] [repetitions] [threads] [groups|all]
* Each case has an untimed warm-up. Record wall and plugin times in seconds.
clear all
set more off
args package reps threads suite
if `"`package'"' == "" local package "build"
if "`reps'" == "" local reps 5
if "`threads'" == "" local threads 0
adopath ++ "src/ado"
adopath ++ `"`package'"'
which crangestat
ctools, version
set seed 148913
set sortseed 48913
quietly _ctools_clock now

program define timecase
    gettoken name 0 : 0
    gettoken reps 0 : 0
    gettoken threads 0 : 0
    forvalues i = 0/`reps' {
        quietly _ctools_clock t0
        quietly crangestat `0' threads(`threads') verbose
        quietly _ctools_clock t1
        local out `r(newvars)'
        if `i' {
            display "TIME `name' " _N " `i' " %12.9f (`t1'-`t0') " " ///
                %12.9f scalar(_crangestat_time_compute) " " %12.9f scalar(_crangestat_time_total)
        }
        else {
            quietly _datasignature `out'
            display "CHECK `name' `r(datasignature)'"
        }
        drop `out'
    }
end

quietly {
    set obs 200000
    generate long t = _n
    generate long g = ceil(t/1000)
    generate long small = ceil(t/25)
    generate long tied = ceil(t/16)
    generate int firm = mod(t, 37)
    generate double x = cond(mod(t,13), rnormal(), .a)
    generate float y = rnormal()
    generate double z = rnormal()
    generate double w = cond(mod(t,29), .1 + runiform(), 0)
    generate int f = mod(t,5) + 1
    generate double sparse = cond(mod(t,127), ., x)
    generate long lo = t - 100 - mod(t,7)
    generate long hi = t + mod(t,3)
    generate long jump = floor(runiform()*_N)
    generate long stop = jump + 120
    generate long low = 64 * floor(t/64) - 149
    generate long high = low + 255
    generate str8 sector = "S" + string(g,"%04.0f")
    generate double u = runiform()
}
local rt `reps' `threads'
local sums (mean) x (sd) x (count) x (sum) y
local ends (firstnm) sparse (lastnm) x
local range (min) x (max) x
local pct (p25) x (median) x (p75) x (iqr) x

* The optional panel suite varies group count at fixed N, including the
* switch from scans to prefix sums. Leave the original suite's data intact.
if inlist("`suite'", "groups", "all") {
    quietly generate long id = .
    foreach size in 1 5 10 25 63 64 100 250 1000 {
        quietly replace id = ceil(t/`size')
        timecase size`size' `rt' `sums', interval(t -5 0) by(id)
    }
    quietly replace id = cond(t<=100000,1,1+small)
    timecase skewed `rt' `sums', interval(t -30 0) by(id)
    quietly replace id = cond(t<=100000,ceil(t/2500),small)
    timecase clustered `rt' `sums', interval(t -30 0) by(id)
    quietly replace id = cond(mod(small,17)==0, .a, small)
    timecase missid `rt' (count) x (missing) x, interval(t -5 0) by(id) excludeself
    timecase shortvar `rt' `sums', interval(t lo hi) by(small) excludeself
    timecase shortpct `rt' `pct', interval(t -8 0) by(small)
    timecase shortaw `rt' (mean) x (sd) x [aw=w], interval(t -5 0) by(small)
    timecase shortex `rt' (mean) x (count) x, interval(t -5 0) by(small) excludeby(f)
    timecase shortcorr `rt' (corr) x y, interval(t -5 0) by(small)
    timecase shortreg `rt' (reg) y x z, interval(t -10 0) by(small)
    timecase shortties `rt' (median) x, interval(tied -1 0) by(small)
    quietly sort u
    timecase shortshuffle `rt' `sums', interval(t -5 0) by(small)
    quietly sort t
    drop id
    if "`suite'" == "groups" {
        display "CRANGESTAT_COMPLETE"
        exit, clear
    }
}

timecase mean `rt' (mean) x, interval(t -10 0)
timecase counts `rt' (obs) x (missing) x (count) x, interval(t -90 10) excludeself
timecase panel `rt' `sums', interval(t -30 0) by(g)
timecase tiny `rt' `sums', interval(t -5 0) by(small)
timecase bounds `rt' `sums', interval(t lo hi) excludeself
timecase jumps `rt' (mean) x (count) x, interval(t jump stop)
timecase narrow `rt' `range', interval(t -10 0)
timecase wide `rt' `range', interval(t -1024 0) excludeself
timecase extrema `rt' `range', interval(t -250 100) by(g)
timecase whole `rt' `range', interval(t . .)
timecase endpoints `rt' `ends', interval(t -2048 200)
timecase aw `rt' `sums' [aw=w], interval(t -60 0)
timecase fw `rt' `range' [fw=f], interval(t lo hi) by(g)
timecase peers `rt' (mean) x (sd) x, interval(tied -3 0) by(g) excludeby(firm)
timecase corr `rt' (corr) x y, interval(t -90 0) by(g)
timecase reg `rt' (reg) y x z, interval(t -90 0) by(g)
timecase tied `rt' (median) x, interval(tied -5 0)
timecase casewise `rt' (mean) x (first) y (sum) z, interval(t -30 0) by(g) casewise
timecase sample `rt' (mean) x if f==2 in 101/l, interval(t -30 0) by(g)
timecase filtering `rt' (mean) x y if mod(t,4)==0, interval(t -30 0) by(g) casewise
quietly sort u
timecase shuffled `rt' `sums', interval(t -60 0) by(g)
timecase strings `rt' `range', interval(t -120 0) by(sector)
quietly sort t
quietly keep in 1/40000
timecase medshort `rt' (median) x, interval(t -9 0)
timecase median `rt' (median) x, interval(t -511 0)
timecase quantiles `rt' `pct', interval(t -90 10) by(g) excludeself
timecase repeated `rt' `pct', interval(t low high)
timecase awmedian `rt' (median) x [aw=w], interval(t -251 0)
timecase fwquant `rt' `pct' [fw=f], interval(t -90 0) by(g) excludeself
timecase allweighted `rt' (median) x [aw=w], interval(t . .)
timecase oscillating `rt' (median) x, interval(t lo hi) excludeself
timecase densepeers `rt' (median) x [aw=w], interval(t -60 0) by(g) excludeby(f)
timecase peerpct `rt' (median) x [aw=w], interval(t -60 0) by(g) excludeby(firm)
display "CRANGESTAT_COMPLETE"
exit, clear
