* Alternate wrapper versions over one identical plugin to isolate ado cost.
* Each timed call has a fresh reload and an untimed warmup after discard.
args before after plugin n reps
set more off
set processors 4
if "`reps'"=="" local reps 11
foreach case in encode_all encode_state decode_all decode_state {
    clear
    quietly set obs `n'
    generate long id=_n
    generate byte k=mod(id,20)+1
    generate str8 s="v"+string(k)
    generate double x=id/7
    forvalues value=1/20 {
        label define numbers `value' "v`value'", add
    }
    label values k numbers
    tempfile original
    quietly save `original', replace
    local cmd "cencode s"
    if substr("`case'",1,6)=="decode" local cmd "cdecode k"
    local qualifier
    if strpos("`case'","state") local qualifier "if c(k)>0 & mod(id,2)"
    forvalues rep=1/`reps' {
        local order "before after"
        if mod(`rep',2) local order "after before"
        foreach version of local order {
            capture adopath - `"`before'"'
            capture adopath - `"`after'"'
            * The old wrappers use the same plugin, found in after's folder.
            adopath ++ `"`after'"'
            if "`version'"=="before" adopath ++ `"`before'"'
            discard
            capture program drop wrapper_clock
            program wrapper_clock, plugin using(`"`plugin'"')
            quietly use `original', clear
            quietly `cmd' `qualifier', generate(result) threads(4)
            quietly use `original', clear
            plugin call wrapper_clock, "clock"
            local start=real("`ctools_clock_value'")
            quietly `cmd' `qualifier', generate(result) threads(4)
            plugin call wrapper_clock, "clock"
            local seconds=real("`ctools_clock_value'")-`start'
            di "WRAPPER,`version',`case',`n',`rep'," %12.7f `seconds'
            if `rep'==1 {
                if substr("`case'",1,6)=="encode" {
                    decode result, generate(roundtrip)
                    assert roundtrip==s `qualifier'
                    drop roundtrip
                }
                else assert result==s `qualifier'
                if "`qualifier'"!="" assert missing(result) if !mod(id,2)
                quietly datasignature
                di "SIGNATURE,`version',`case',`n',`r(datasignature)'"
            }
        }
    }
}
di "CORE_RELEASE_ADO_PATHS_DONE"
