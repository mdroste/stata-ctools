* Isolate the retained undo buffer: otherwise identical plugins, alternating
* order in one Stata process. Reloads and value checks are outside the clock.
args control candidate n reps percentages
if "`n'"=="" local n 1000000
if "`reps'"=="" local reps 11
if "`percentages'"=="" local percentages "1 25 50"
set more off
set processors 4
local plugin "ctools_windows.plugin"
if c(os)=="Unix" local plugin "ctools_linux.plugin"
if c(os)=="MacOSX" {
    local plugin "ctools_mac_x86.plugin"
    if strpos(lower(c(machine_type)),"apple") | strpos(lower(c(machine_type)),"arm") local plugin "ctools_mac_arm.plugin"
}
program sample_control, plugin using(`"`control'/`plugin'"')
program sample_candidate, plugin using(`"`candidate'/`plugin'"')
clear
quietly set obs `n'
generate long id=_n
generate double x=mod(id,1000)/7
generate float f=mod(id,100)/11
generate byte k=mod(id,20)+1
generate str8 s="v"+string(k)
generate double a=x+1
generate double b=x-1
generate byte keep=0
tempfile original
quietly save `original', replace
foreach pct of local percentages {
    forvalues rep=0/`reps' {
        local order "control candidate"
        if mod(`rep',2) local order "candidate control"
        foreach build of local order {
            quietly use `original', clear
            local __ctools_strw "0,0,0,0,8,0,0,0"
            plugin call sample_candidate, "clock"
            local start=real("`ctools_clock_value'")
            plugin call sample_`build' id x f k s a b keep, ///
                "csample threads(4) 8 0 percent=`pct' seedhi=12345 seedlo=67890 skipif compact"
            plugin call sample_candidate, "clock"
            local seconds=real("`ctools_clock_value'")-`start'
            if `rep'>0 di "LIFETIME,`build',`pct',`n',`rep'," %12.7f `seconds'
            assert scalar(_csample_kept)==floor(`n'*`pct'/100+.5)
            assert scalar(_csample_compacted)==(`pct'<=25)
            if `rep'==1 {
                if scalar(_csample_compacted) quietly keep in 1/`=scalar(_csample_kept)'
                else quietly keep if keep
                assert id>id[_n-1] if _n>1
                assert x==mod(id,1000)/7 & a==x+1 & b==x-1
                assert f==float(mod(id,100)/11) & k==mod(id,20)+1 & s=="v"+string(k)
                drop keep
                quietly datasignature
                di "SIGNATURE,`build',`pct',`n',`r(datasignature)'"
            }
        }
    }
}
di "CSAMPLE_LIFETIME_DONE"
