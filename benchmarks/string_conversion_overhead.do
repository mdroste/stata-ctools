* Compare frozen builds in separate Stata processes. Checks are outside timing.
args build run n reps commands modes samples nvars
if `"`build'"' == "" local build "build"
if "`run'" == "" local run "candidate"
if "`n'" == "" local n 25000000
if "`reps'" == "" local reps 3
if "`commands'" == "" local commands "cdestring cencode cdecode"
if "`modes'" == "" local modes "generate replace"
if "`samples'" == "" local samples "all half"
if "`nvars'" == "" local nvars 1
adopath ++ `"`build'"'
set more off
set processors 4
set seed 82041
* A private clock registration avoids helpers from an installed ctools copy.
local plugin "ctools_windows.plugin"
if c(os) == "Unix" local plugin "ctools_linux.plugin"
if c(os) == "MacOSX" | strpos(lower(c(machine_type)), "mac") {
    local plugin "ctools_mac_x86.plugin"
    if strpos(lower(c(machine_type)), "apple") | strpos(lower(c(machine_type)), "arm") | ///
        strpos(lower(c(machine_type)), "silicon") ///
        local plugin "ctools_mac_arm.plugin"
}
program conversion_clock, plugin using(`"`build'/`plugin'"')

foreach command of local commands {
    foreach mode of local modes {
        foreach sample of local samples {
            clear
            set obs `n'
            if "`command'" == "cdecode" {
                generate byte source = mod(_n, 20) + 1
                forvalues j = 1/20 {
                    label define source `j' "`j'", add
                }
                label values source source
            }
            else generate str2 source = string(mod(_n, 20) + 1)
            * A trailing column makes result publication move data.
            generate long id = _n
            local inputs source
            local outputs result
            forvalues v = 2/`nvars' {
                clonevar source`v' = source
                local inputs `inputs' source`v'
                local outputs `outputs' result`v'
            }
            local qualifier ""
            if "`sample'" == "half" local qualifier "if mod(id, 2)"
            local option "generate(`outputs')"
            if "`mode'" == "replace" local option "replace"
            tempfile original
            quietly save `original'
            forvalues rep = 0/`reps' {
                * Reload before timing: preserve can defer its copy until a
                * command changes the data, contaminating that command's time.
                quietly use `original', clear
                plugin call conversion_clock, "clock"
                local started = real("`ctools_clock_value'")
                `command' `inputs' `qualifier', `option' verbose
                plugin call conversion_clock, "clock"
                local stopped = real("`ctools_clock_value'")
                local seconds = `stopped' - `started'
                if `rep' > 0 di "CONVERSION,`run',`command',`mode',`sample',`rep',`n'," %12.6f `seconds'
                local output = cond("`mode'" == "replace", "source", "result")
                assert id == _n
                if "`command'" == "cencode" {
                    decode `output', generate(roundtrip)
                    assert roundtrip == string(mod(id, 20) + 1) `qualifier'
                }
                else if "`command'" == "cdecode" {
                    assert `output' == string(mod(id, 20) + 1) `qualifier'
                }
                else assert `output' == mod(id, 20) + 1 `qualifier'
                if "`sample'" == "half" assert missing(`output') if !mod(id, 2)
                forvalues v = 2/`nvars' {
                    local other = cond("`mode'" == "replace", "source`v'", "result`v'")
                    assert `other' == `output'
                }
            }
        }
    }
}
di "CONVERSION_COMPLETE `run'"
