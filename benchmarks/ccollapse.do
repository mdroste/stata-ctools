* Run once per build in a fresh session from the repository root.
* do benchmarks/ccollapse.do [package_directory] [repetitions] [threads] [operations|sd]
* Time the whole command. Data generation, the input copy and one warm-up
* per case are outside the timed interval. Times are in seconds.
clear all
set more off
args package reps threads suite
if `"`package'"' == "" local package "build"
if "`reps'" == "" local reps 7
if "`threads'" == "" local threads 0
adopath ++ "src/ado"
adopath ++ `"`package'"'
which ccollapse
set seed 95183

local mean "(mean) x y z, by(firm)"
local stats "(mean) y (sd) x (p50) z (count) obs=partial, by(g)"
local strings "(sum) x (max) y, by(region sector)"
local weighted "(mean) x y (sum) z [fw=freq], by(g)"
local casewise "(mean) x y z, by(firm) cw"
local pct "(p25) low=x (median) mid=x (p75) high=x [aw=w]"
local pooled "`pct',"
local grouped "`pct', by(g)"
local small "`pct', by(firm)"
local ties "(median) g [aw=w], by(firm)"
local ordered "`pct', by(block)"
local cases mean stats strings weighted casewise pooled grouped small ties ordered
if inlist("`suite'", "operations", "sd") {
    local total "(sum) partial,"
    local spread "(sd) partial,"
    local observations "(count) partial,"
    local counts "(count) partial, by(g)"
    local percent "(percent) partial [fw=freq], by(g)"
    local raw "(rawsum) partial [aw=w], by(g)"
    local sums "(sum) s=partial (rawsum) r=partial (count) n=partial [fw=freq], by(g)"
    local limits "(min) lo=partial (max) hi=partial,"
    local extrema "(min) lo=partial (max) hi=partial, by(g)"
    local clean "(min) lo=x (max) hi=x, by(g)"
    local sd "(sd) partial, by(firm)"
    local se "(semean) partial (sepoisson) freq, by(g)"
    local ends "(first) a=x (last) b=x (firstnm) c=region (lastnm) d=region,"
    local rows "(first) a=x (last) b=x, by(firm)"
    local nm "(firstnm) a=partial (lastnm) b=partial, by(g)"
    local missing "`nm'"
    local stringnm "(firstnm) a=region (lastnm) b=region, by(g)"
    local several "(sum) s=partial (count) n=partial (sd) d=partial (min) lo=partial (max) hi=partial"
    local mixed "`several' (firstnm) a=partial (lastnm) b=partial, by(g)"
    local dense "`several', by(firm)"
    local sorted "`several', by(block)"
    local cases total spread observations counts percent raw sums limits extrema clean sd se ///
        ends rows nm stringnm mixed dense sorted missing
}
if "`suite'" == "sd" {
    local random "(sd) partial, by(g)"
    local scattered "(sd) partial, by(id)"
    local complete "(sd) x, by(firm)"
    local analytic "(sd) partial [aw=w], by(firm)"
    local multiple "(sd) partial x y z, by(firm)"
    local ordered_sd "(sd) partial, by(block)"
    local combined "(sd) d=partial (mean) a=partial (count) n=partial, by(firm)"
    local semean "(semean) partial, by(firm)"
    local cases sd random scattered complete analytic multiple ordered_sd combined semean ///
        sorted dense counts observations total spread
}

foreach n in 20000 40000 200000 1000000 {
    clear
    quietly set obs `n'
    quietly generate long firm = mod(_n - 1, `n'/200) + 1
    quietly generate int g = floor(100*runiform()) + 1
    quietly generate int block = ceil(_n/5000)
    quietly generate double x = rnormal()
    quietly generate double y = x + rnormal()
    quietly generate float z = rnormal()
    quietly generate double partial = cond(runiform() < .3, ., y)
    quietly generate byte freq = mod(_n, 4) + 1
    quietly generate double w = .5 + runiform()
    quietly generate str8 region = word("North South East West", freq)
    quietly generate str8 sector = "S" + string(mod(_n*73, 1000), "%04.0f")
    if "`suite'" == "sd" quietly generate long id = floor(5000*runiform()) + 1
    foreach case of local cases {
        forvalues rep = 0/`reps' {
            frame copy default input_copy
            frame change input_copy
            if "`case'" == "missing" quietly replace partial = .
            quietly _ctools_clock t0
            quietly ccollapse ``case'' fast threads(`threads')
            quietly _ctools_clock t1
            if `rep' display "TIME `n' `case' `rep' " %12.9f (`t1' - `t0')
            frame change default
            frame drop input_copy
        }
    }
}
exit, clear
