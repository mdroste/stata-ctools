do "tests/stata/lib/validate_setup.do"
* A reserved target name is refused before the data change, and value labels
* come through byte for byte, including ones attached to nothing
sysuse auto, clear
local N = _N
local K = c(k)
capture ccollapse (mean) _cons=price, by(foreign)
local rc = _rc
capture assert `rc' != 0 & _N == `N' & c(k) == `K' & price[1] == 4099
if _rc test_fail "(mean) _cons=price is refused and leaves the data" "r(`=_rc')"
else test_pass "(mean) _cons=price is refused and leaves the data"

* Staged output preserves orphan label bytes, without parsing source text.
clear
set obs 4
gen byte g=mod(_n,2)
gen double x=_n
mata: st_vlmodify("unused_audit",-1,"literal "+char(36)+"USD "+char(96)+char(34)+"quoted"+char(34)+char(39)+char(10)+"line2")
label define empty_orphan 1 ""
label define empty_attached 0 "" 1 "one"
label values g empty_attached
mata: st_local("literal","literal "+char(36)+"USD "+char(96)+char(34)+"q"+char(34)+char(39))
label define missing_label .a `"`macval(literal)'"'
capture noisily {
    quietly ccollapse (mean) x, by(g)
    mata: st_vlload("empty_orphan",v=.,t=""); assert(rows(v)==1 & v[1]==1 & t[1]=="")
    mata: st_vlload("empty_attached",v=.,t=""); assert(rows(v)==2 & v[1]==0 & t[1]=="")
    mata: st_vlload("missing_label",v=.,t=""); assert(rows(v)==1 & v[1]==.a & t[1]==st_local("literal"))
    mata: assert(st_vlmap("unused_audit",-1)=="literal "+char(36)+"USD "+char(96)+char(34)+"quoted"+char(34)+char(39)+char(10)+"line2")
}
if _rc test_fail "value labels kept byte for byte: unattached, empty and .a texts" "r(`=_rc')"
else test_pass "value labels kept byte for byte: unattached, empty and .a texts"

* A labeled by() variable keeps its display format, however long its labels
local wrong
foreach type in byte long float {
    foreach format in %4.0g %8.0g %5.2f {
        foreach cmd in collapse ccollapse {
            clear
            quietly set obs 20
            gen `type' g = 1 + mod(_n, 2)
            gen double x = _n
            label define wide 1 "a label much wider than the format" 2 "b"
            label values g wide
            format g `format'
            quietly `cmd' (mean) x, by(g)
            local `cmd' : format g
        }
        if "`collapse'" != "`ccollapse'" local wrong "`wrong' `type' `format': `ccollapse'"
    }
}
if "`wrong'" != "" test_fail "a labeled by() variable keeps its format, as in collapse" "`wrong'"
else test_pass "a labeled by() variable keeps its format, as in collapse"

* Macro characters in the data label stay as they are
global ctools_label_probe 7
foreach cmd in collapse ccollapse {
    clear
    quietly set obs 4
    gen byte g = mod(_n, 2)
    gen double x = _n
    label data "Prices in \$ctools_label_probe and \`x'"
    quietly `cmd' (mean) x, by(g)
    local kept_`cmd' : data label
}
global ctools_label_probe
mata: st_local("same", strofreal(st_local("kept_collapse") == st_local("kept_ccollapse") & strpos(st_local("kept_ccollapse"), char(36) + "ctools_label_probe and " + char(96)) > 0))
if `same' test_pass "macro characters in the data label"
else test_fail "macro characters in the data label" "label differs"
print_summary "ccollapse reserved names and labels"
global CTOOLS_TEST_COMPLETE "checks"
