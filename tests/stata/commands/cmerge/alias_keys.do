do tests/stata/lib/validate_setup.do
set seed 15213


capture noisily {
    if c(stata_version)>=18 {
        tempname keys
        frame create `keys'
        frame `keys' {
            set obs 2
            gen id = _n
            gen a = 2*id
            gen b = 3*id
        }
        foreach field in a b {
            clear
            set obs 2
            gen id=_n
            frlink 1:1 id, frame(`keys')
            fralias add key=`field', from(`keys')
            gen fromusing=1
            tempfile u
            save `u'
            foreach cmd in merge joinby {
                local how
                if "`cmd'"=="merge" local how 1:1
                clear
                set obs 2
                gen id=_n
                frlink 1:1 id, frame(`keys')
                fralias add key=a, from(`keys')
                preserve
                capture `cmd' `how' key using `u'
                local rc=_rc
                local n=_N
                restore
                capture c`cmd' `how' key using `u', compat(`cmd')
                assert _rc==`rc' & _N==`n'
                if "`field'"=="a" & "`cmd'"=="merge" {
                    assert `rc'==0 & _merge==3 & key==2*id
                    frame `keys': replace a=7
                    assert key==7
                    frame `keys': replace a=2*id
                }
            }
        }
        clear
        set obs 2
        gen id = _n
        gen payload = 10 * id
        quietly save `u', replace
        drop payload
        frlink 1:1 id, frame(`keys')
        fralias add key = a, from(`keys')
        sort key
        cmerge m:1 id using `u'
        assert _N == 2 & key == 2 * id & payload == 10 * id & _merge == 3
        assert "`: sortedby'" == ""
        clear
        frame drop `keys'
    }
}
if _rc test_fail "same-source and incompatible alias keys follow merge and joinby" "r(`=_rc')"
else test_pass "same-source and incompatible alias keys follow merge and joinby"

print_summary "alias keys"
global CTOOLS_TEST_COMPLETE "checks"
