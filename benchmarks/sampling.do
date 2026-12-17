* csample and cbsample timings, and the Stata steps their wrappers choose
* between. Run from the ctools folder:
*
*   do benchmarks/sampling.do <build folder> <N> <reps> <out.csv> [cases]
*
* The build folder holds the plugin and the ado files to time (build, or a
* frozen copy). The data are 20 variables (16 numeric of all five storage
* types, four strings), the shape of the README comparisons. Each timed
* command runs once on a freshly loaded copy; loading is outside the clock.
* Rows "<case>,<N>,<rep>,<seconds>" are appended to out.csv. Compare two
* builds by running this in separate Stata sessions, alternating them.
*
* The case "steps" times the Stata steps themselves on the same data:
* removing a 1%, 10% or 50% sample's complement with drop if and with
* st_keepobsif(), truncating with drop in, adding observations with set obs,
* and expand on bootstrap-like counts.
args buildpath N reps outcsv cases
if "`N'" == "" local N 1000000
if "`reps'" == "" local reps 3
if `"`cases'"' == "" {
    local cases "s1 s10 s25 s50 sby sif b bstrata bcl bw bid bif steps"
}
clear all
set more off
adopath ++ "`buildpath'"
which csample
which cbsample

local c_s1      "csample 1"
local c_s10     "csample 10"
local c_s25     "csample 25"
local c_s50     "csample 50"
local c_s90     "csample 90"
local c_scount  "csample 1000, count"
local c_sby     "csample 10, by(group)"
local c_sif     "csample 10 if flag"
local c_b       "cbsample"
local c_bn      "cbsample 1000"
local c_bstrata "cbsample, strata(group)"
local c_bcl     "cbsample, cluster(firm)"
local c_bw      "cbsample, weight(w)"
local c_bid     "cbsample, cluster(firm) idcluster(newid)"
local c_bif     "cbsample if flag"

tempfile data small
foreach size in 10000 `N' {
    clear
    set seed 95183
    set sortseed 95183
    quietly set obs `size'
    quietly gen long id = _n
    quietly gen long firm = mod(id-1,`size'/200)+1
    quietly gen int month = floor((id-1)/(`size'/200))
    quietly gen int group = floor(runiform()*100)+1
    quietly gen double z = rnormal()
    quietly gen double x1 = .7*z + rnormal()
    quietly gen float x2 = rnormal()
    quietly gen float x3 = rnormal()
    quietly gen double y = 1 + x1 + .5*x2 - .2*x3 + .1*sin(firm) + rnormal()
    quietly gen double yi = cond(runiform()<.3,.,y)
    quietly gen long count = rpoisson(exp(.3+.1*x1+.1*x2+.1*sin(firm)))
    quietly gen byte treat = runiform()<invlogit(.2*x1-.1*x2)
    quietly gen byte category = mod(id,4)+1
    quietly gen str8 region = cond(category==1,"North",cond(category==2,"South",cond(category==3,"East","West")))
    quietly gen str8 sector = "S" + string(mod(id*73,1000),"%04.0f")
    quietly gen str16 number = string(mod(id*37,1000000)/100,"%12.2f")
    quietly gen str40 code = region + "|" + sector + "|" + strtrim(number)
    quietly gen float noise = rnormal()
    quietly gen int year = 2000 + mod(month,20)
    quietly gen byte flag = mod(id,2)
    if `size' == 10000 quietly save `small'
    else quietly save `data'
}

* Compile the ado files, load the plugin and start its threads
foreach c of local cases {
    if "`c'" == "steps" continue
    quietly use `small', clear
    quietly gen double w = .
    set seed 1
    quietly `c_`c''
}

capture program drop _sampling_step
program define _sampling_step
    * _sampling_step <handle> <case> <N> <rep> : <command>
    gettoken fh 0 : 0
    gettoken case 0 : 0
    gettoken N 0 : 0
    gettoken rep 0 : 0
    gettoken colon 0 : 0
    timer clear 1
    timer on 1
    `0'
    timer off 1
    quietly timer list 1
    file write `fh' "`case',`N',`rep',`r(t1)'" _n
    di as result "TIME `case' `N' rep`rep' " %9.4f r(t1)
end

tempname fh
file open `fh' using "`outcsv'", write append
forvalues r = 1/`reps' {
    foreach c of local cases {
        if "`c'" != "steps" {
            quietly use `data', clear
            quietly gen double w = .
            set seed `r'
            _sampling_step `fh' `c' `N' `r' : quietly `c_`c''
            continue
        }
        foreach pct in 1 10 50 {
            quietly use `data', clear
            set seed `r'
            quietly gen byte k = runiform() < `pct'/100
            _sampling_step `fh' drop_if_`pct' `N' `r' : quietly drop if k == 0
            quietly use `data', clear
            set seed `r'
            quietly gen byte k = runiform() < `pct'/100
            _sampling_step `fh' keepobsif_`pct' `N' `r' : mata: st_keepobsif(st_data(., "k"))
            quietly use `data', clear
            _sampling_step `fh' drop_in_`pct' `N' `r' : quietly drop in `=floor(_N*`pct'/100)+1'/l
        }
        quietly use `data', clear
        quietly drop in `=floor(_N*.6)+1'/l
        _sampling_step `fh' set_obs_40 `N' `r' : quietly set obs `N'
        quietly use `data', clear
        set seed `r'
        quietly gen double w = rpoisson(1)
        quietly drop if w == 0
        _sampling_step `fh' expand `N' `r' : quietly expand w
    }
}
file close `fh'
