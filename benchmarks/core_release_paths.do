* Repeated frozen-build timings; setup, reloads and value checks are untimed.
* args: build label N repeats case-list thread-limit
args build label n reps cases workers
if `"`build'"'=="" local build "build"
if "`label'"=="" local label "candidate"
if "`n'"=="" local n 1000000
if "`reps'"=="" local reps 7
if "`workers'"=="" local workers 4
if "`cases'"=="" local cases "sample1 sample25 sample50 replace_double replace_float replace_int replace_string encode_all encode_if encode_state decode_all decode_if decode_state egen_rowmean"
set more off
set processors 4
set seed 632091
adopath ++ `"`build'"'
local plugin "ctools_windows.plugin"
if c(os)=="Unix" local plugin "ctools_linux.plugin"
if c(os)=="MacOSX" {
    local plugin "ctools_mac_x86.plugin"
    if strpos(lower(c(machine_type)),"apple") | strpos(lower(c(machine_type)),"arm") local plugin "ctools_mac_arm.plugin"
}
program release_clock, plugin using(`"`build'/`plugin'"')
quietly ctools, threads(`workers')
foreach case of local cases {
    clear
    quietly set obs `n'
    generate long id=_n
    generate double x=mod(id,1000)/7
    generate float f=mod(id,100)/11
    generate byte k=mod(id,20)+1
    generate str8 s="v"+string(k)
    generate double a=x+1
    generate double b=x-1
    local command
    local options
    if substr("`case'",1,6)=="sample" {
        local pct=real(substr("`case'",7,.))
        local command "csample `pct'"
    }
    if "`case'"=="replace_double" local command "creplace x=x*1.01+1"
    if "`case'"=="replace_float" local command "creplace f=f*1.01+1"
    if "`case'"=="replace_int" local command "creplace k=3"
    if "`case'"=="replace_string" local command `"creplace s="changed""'
    if substr("`case'",1,6)=="encode" {
        local command "cencode s"
        local options ", generate(result)"
    }
    if substr("`case'",1,6)=="decode" {
        forvalues value=1/20 {
            label define numbers `value' "v`value'", add
        }
        label values k numbers
        local command "cdecode k"
        local options ", generate(result)"
    }
    local qualifier
    if strpos("`case'","_if") local qualifier "if mod(id,2)"
    if strpos("`case'","_state") local qualifier "if c(k)>0 & mod(id,2)"
    if "`case'"=="egen_rowmean" local command "cegen double result=rowmean(a b)"
    tempfile original
    quietly save `original', replace
    forvalues rep=0/`reps' {
        quietly use `original', clear
        set seed 79251
        plugin call release_clock, "clock"
        local started=real("`ctools_clock_value'")
        quietly `command' `qualifier' `options'
        plugin call release_clock, "clock"
        local seconds=real("`ctools_clock_value'")-`started'
        if `rep'>0 di "PERF,`label',`case',`n',`rep',`workers'," %12.7f `seconds'
        if `rep'==1 {
            if substr("`case'",1,6)=="sample" {
                assert _N==floor(`n'*`pct'/100+.5)
                assert id>id[_n-1] if _n>1
                assert x==mod(id,1000)/7 & a==x+1 & b==x-1
                assert f==float(mod(id,100)/11) & k==mod(id,20)+1 & s=="v"+string(k)
            }
            else {
                assert id==_n
                if "`case'"=="replace_double" assert x==(mod(id,1000)/7)*1.01+1
                if "`case'"=="replace_float" assert f==float(float(mod(id,100)/11)*1.01+1)
                if "`case'"=="replace_int" assert k==3
                if "`case'"=="replace_string" assert s=="changed"
                if substr("`case'",1,6)=="encode" {
                    decode result, generate(roundtrip)
                    assert roundtrip==s `qualifier'
                    if "`qualifier'"!="" assert missing(result) if !mod(id,2)
                    drop roundtrip
                }
                if substr("`case'",1,6)=="decode" {
                    assert result==s `qualifier'
                    if "`qualifier'"!="" assert missing(result) if !mod(id,2)
                }
                if "`case'"=="egen_rowmean" assert result==(a+b)/2
            }
            quietly datasignature
            di "SIGNATURE,`label',`case',`n',`r(datasignature)'"
        }
    }
}
di "CORE_RELEASE_PATHS_DONE"
