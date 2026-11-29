*! version 1.4.0 20261127 github.com/mdroste/stata-ctools
*! vce(conley) of the HDFE estimators.
* _ctools_conley_vce, spec(string) touse(varname) cmd(name) prefix(name)
*
* spec is what follows vce(: conley # [, options] or conley, distcutoff(#)
* [options], with the options
*   latitude(varname) longitude(varname)   coordinates in degrees (required)
*   distcutoff(#)       cutoff in km (or the number after conley)
*   time(varname)       period variable, in its own units; default the
*                       tsset/xtset time divided by its delta (periods)
*   panel(varname)      panel unit (also id()); default the xtset panel
*   notime nopanel      do not take them from tsset/xtset
*   lagcutoff(#)        serial correlation within a unit up to # periods
*   bartlett            Bartlett (conical) spatial kernel; default uniform
*   acreg               acreg's conventions instead of ols_spatial_HAC's
*   lagdistcutoff(#)    acreg: spatial pairs up to # periods apart
*   hac                 acreg: Bartlett weights in time
* Marks out touse for missing coordinates, time and panel values, leaves
* the specification in the scalars <prefix>conley_* (_tscale: the delta the
* times are divided by) that
* ctools_conley_read_spec() reads, and returns r(vars) (latitude
* longitude [time] [panel], the plugin's order), r(nvars), r(lat), r(lon),
* r(time), r(panel), r(kernel), r(method), r(cutoff), r(lag), r(lagdist).
program define _ctools_conley_vce, rclass
    version 14.1
    syntax, TOUSE(varname) CMD(name) PREFIX(name) [SPEC(string)]
    gettoken word rest : spec, parse(" ,")
    if lower(substr(`"`word'"', 1, 4)) != "conl" {
        di as error "`cmd': vce(conley) expected"
        exit 198
    }
    local rest = strtrim(`"`rest'"')
    local dist
    if substr(`"`rest'"', 1, 1) != "," & `"`rest'"' != "" {
        gettoken dist rest : rest, parse(" ,")
    }
    local 0 `"`rest'"'
    capture noisily syntax [, LATitude(varname numeric) LONgitude(varname numeric) ///
        DISTcutoff(string) Time(varname numeric) Panel(varname numeric) ID(varname numeric) ///
        NOTIME NOPANEL LAGcutoff(string) BARTlett UNIform ACReg LAGDISTcutoff(string) HAC]
    if _rc {
        di as error "`cmd': vce(conley #, latitude(varname) longitude(varname) [options])"
        exit 198
    }
    if `"`distcutoff'"' != "" {
        if `"`dist'"' != "" {
            di as error "`cmd': vce(conley): give the cutoff once, after conley or in distcutoff()"
            exit 198
        }
        local dist `"`distcutoff'"'
    }
    capture confirm number `dist'
    if _rc | `"`dist'"' == "" {
        di as error "`cmd': vce(conley #, ...): # must be a distance cutoff in kilometers"
        exit 198
    }
    if !(`dist' > 0) {
        di as error "`cmd': vce(conley #): the distance cutoff must be positive"
        exit 198
    }
    if "`latitude'" == "" | "`longitude'" == "" {
        di as error "`cmd': vce(conley) requires latitude() and longitude()"
        exit 198
    }
    if "`bartlett'" != "" & "`uniform'" != "" {
        di as error "`cmd': vce(conley): choose one of bartlett and uniform"
        exit 198
    }
    if "`panel'" != "" & "`id'" != "" {
        di as error "`cmd': vce(conley): panel() and id() are the same option"
        exit 198
    }
    if "`id'" != "" local panel `id'
    if "`panel'" != "" & "`nopanel'" != "" {
        di as error "`cmd': vce(conley): panel() and nopanel cannot be combined"
        exit 198
    }
    foreach o in lagcutoff lagdistcutoff {
        if `"``o''"' == "" local `o' 0
        capture confirm integer number ``o''
        if _rc | !(``o'' >= 0) {
            di as error "`cmd': vce(conley): `o'() must be a nonnegative integer"
            exit 198
        }
    }
    if "`time'" != "" & "`notime'" != "" {
        di as error "`cmd': vce(conley): time() and notime cannot be combined"
        exit 198
    }
    * time and panel from tsset/xtset unless given or refused; the tsset
    * time counts periods: divided by its delta
    local tsdelta
    if "`time'" == "" & "`notime'" == "" {
        local time `_dta[_TStvar]'
        if "`time'" != "" local tsdelta `"`_dta[_TSdelta]'"'
    }
    if "`panel'" == "" & "`nopanel'" == "" local panel `_dta[_TSpanel]'
    if "`acreg'" == "" {
        foreach o in lagdistcutoff {
            if ``o'' > 0 {
                di as error "`cmd': vce(conley): `o'() needs the acreg option"
                exit 198
            }
        }
        if "`hac'" != "" {
            di as error "`cmd': vce(conley): hac needs the acreg option (the serial kernel is Bartlett already)"
            exit 198
        }
        if `lagcutoff' > 0 & ("`panel'" == "" | "`time'" == "") {
            di as error "`cmd': vce(conley): lagcutoff() needs a panel and a time variable (xtset, or panel() and time())"
            exit 198
        }
    }
    else {
        if (`lagcutoff' > 0 | `lagdistcutoff' > 0 | "`hac'" != "") & "`time'" == "" {
            di as error "`cmd': vce(conley, acreg): lagcutoff(), lagdistcutoff() and hac need a time variable"
            exit 198
        }
        if `lagcutoff' > 0 & "`panel'" == "" {
            di as error "`cmd': vce(conley, acreg): lagcutoff() needs a panel variable"
            exit 198
        }
        if "`hac'" != "" & `lagcutoff' == 0 {
            di as error "`cmd': vce(conley, acreg): hac requires lagcutoff()"
            exit 198
        }
    }
    markout `touse' `latitude' `longitude' `time' `panel'
    quietly count if `touse' & abs(`latitude') > 90
    if r(N) {
        di as error "`cmd': latitude() must be between -90 and 90 in the estimation sample"
        exit 198
    }
    scalar `prefix'conley_cutoff = `dist'
    scalar `prefix'conley_bartlett = ("`bartlett'" != "")
    scalar `prefix'conley_lag = `lagcutoff'
    scalar `prefix'conley_acreg = ("`acreg'" != "")
    scalar `prefix'conley_lagdist = `lagdistcutoff'
    scalar `prefix'conley_hac = ("`hac'" != "")
    scalar `prefix'conley_tscale = 1
    if `"`tsdelta'"' != "" {
        capture scalar `prefix'conley_tscale = `tsdelta'
        if _rc | !(scalar(`prefix'conley_tscale) > 0 & scalar(`prefix'conley_tscale) < .) {
            scalar `prefix'conley_tscale = 1
        }
    }
    scalar `prefix'conley_has_time = ("`time'" != "")
    scalar `prefix'conley_has_panel = ("`panel'" != "")
    local vars `latitude' `longitude' `time' `panel'
    return local vars `vars'
    return scalar nvars = `: word count `vars''
    return local lat `latitude'
    return local lon `longitude'
    return local time `time'
    return local panel `panel'
    return local kernel = cond("`bartlett'" != "", "bartlett", "uniform")
    return local method = cond("`acreg'" != "", "acreg", "hsiang")
    return scalar cutoff = `dist'
    return scalar lag = `lagcutoff'
    return scalar lagdist = `lagdistcutoff'
    return scalar hac = ("`hac'" != "")
end
