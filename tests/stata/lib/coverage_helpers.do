/* Success-path option tests compare the commands' observable results.
   Error compatibility is tested separately by exact return-code equality. */
capture program drop coverage_fixture
program define coverage_fixture
    args variant
    clear
    set seed `=71431+`variant''
    set obs 600
    gen long id = _n
    gen byte g = mod(_n,20)
    gen byte h = mod(floor((_n-1)/20),15)
    gen byte group = mod(_n,3)
    gen double x = rnormal()
    gen double z = rnormal()
    gen double z2 = rnormal()
    gen double endog = .8*z+.5*z2+rnormal()
    gen double y = 1+.7*x+.4*endog+.03*g+rnormal()
    gen double count_y = rpoisson(exp(.3+.2*x+.1*z+.01*g))
    gen double w = .5+runiform()
    gen byte fw = 1+mod(_n,3)
    gen double ps = .05+.9*runiform()
    gen byte treat = runiform()<ps
    gen double time = mod(_n,31)
    gen double lo = time-2
    gen double hi = time+2
    gen str12 s = cond(mod(_n,5)==0,"",cond(mod(_n,2),"café","東京"))
    gen str30 tokens = cond(mod(_n,7)==0,""," 1, 2%,3x ")
    gen str30 number = string(y,"%21.12g")
    label define groups 0 "zero" 1 "one" 2 "two" 99 "unused"
    label values group groups
    if `variant' == 2 {
        replace x = exp(x/2)
        replace y = 1e6*y
        replace g = mod(_n,7)
        replace number = string(y,"%21.12g")
        replace tokens = "東京::café::" if mod(_n,7)==0
    }
    if `variant' == 3 {
        replace y = 1e-6*y
        replace y = .a if mod(_n,37)==0
        replace x = . if mod(_n,53)==0
        replace s = " quote " + char(34) + " x " if mod(_n,11)==0
        replace number = string(y,"%21.12g")
        replace group = .b if mod(_n,41)==0
    }
end

mata:
struct coverage_snapshot {
    string rowvector names, labels, formats, types, attachments
    string matrix value_labels, chars
    string matrix strings
    real matrix numbers
    real rowvector isnumeric
}
struct coverage_snapshot scalar coverage_snapshot_data() {
    struct coverage_snapshot scalar s
    real scalar j,k
    real colvector label_values
    string colvector label_text
    string scalar label_name
    string colvector attrs
    string scalar owner
    s.names=J(1,st_nvar(),""); s.labels=s.names; s.formats=s.names
    s.types=s.names; s.attachments=s.names
    s.value_labels=J(0,3,"")
    s.chars=J(0,3,"")
    for(j=0;j<=st_nvar();j++) {
        owner=j ? st_varname(j) : "_dta"
        attrs=sort(st_dir("char",owner,"*"),1)
        for(k=1;k<=rows(attrs);k++) s.chars=s.chars\(owner,attrs[k],st_global(owner+"["+attrs[k]+"]"))
    }
    s.isnumeric=J(1,st_nvar(),0)
    s.numbers=J(st_nobs(),st_nvar(),.)
    s.strings=J(st_nobs(),st_nvar(),"")
    for(j=1;j<=st_nvar();j++) {
        s.names[j]=st_varname(j); s.labels[j]=st_varlabel(j); s.formats[j]=st_varformat(j)
        s.types[j]=st_vartype(j)
        s.attachments[j]=label_name=st_varvaluelabel(j)
        if(label_name!="") if(st_vlexists(label_name)) {
            st_vlload(label_name,label_values,label_text)
            for(k=1;k<=rows(label_values);k++) s.value_labels=s.value_labels\(s.names[j],strofreal(label_values[k],"%21x"),label_text[k])
        }
        s.isnumeric[j]=st_isnumvar(j)
        if(s.isnumeric[j]) s.numbers[,j]=st_data(.,j)
        else s.strings[,j]=st_sdata(.,j)
    }
    return(s)
}
real scalar coverage_isnumeric_equal(real matrix a, real matrix b) {
    real matrix scale, ok
    if(rows(a)!=rows(b) | cols(a)!=cols(b)) return(0)
    if(!rows(a) | !cols(a)) return(1)
    scale=rowmax((abs(vec(a)),abs(vec(b))))
    ok=(vec(a):==vec(b)) :| ((vec(a):<.):&(vec(b):<.):&
        (abs(vec(a)-vec(b)):<=1e-7:*scale))
    return(all(ok))
}
/* Predictions are sums and differences (xb = sum x*b, residuals = y - xbd), so
   their rounding and solver error scales with the column, not with an element
   that cancels to near zero: compare at 1e-7 of the column's largest value.
   Missingness must still match exactly. */
real scalar coverage_prediction_equal(real colvector a, real colvector b) {
    real colvector present
    real scalar scale
    if(rows(a)!=rows(b)) return(0)
    if(!rows(a)) return(1)
    present=(a:<.):&(b:<.)
    if(any((a:<.):!=(b:<.))) return(0)
    if(any((!present):&(a:!=b))) return(0)
    if(!any(present)) return(1)
    scale=max(abs(select(a,present))\abs(select(b,present)))
    return(all((!present) :| (abs(a-b):<=1e-7*scale)))
}
string scalar coverage_read_bytes(string scalar path) {
    real scalar fh
    string scalar text, chunk
    fh=fopen(path,"r")
    text=""
    while ((chunk=fread(fh,1048576)) != J(0,0,"")) text=text+chunk
    fclose(fh)
    return(text)
}
/* Numeric values are exact unless a case identifies a computed output
   that can differ by rounding. In particular, never infer tolerance from
   storage width: a double can hold an identifier, a group code or a count. */
void coverage_compare_data(struct coverage_snapshot scalar ref, | string scalar approximate) {
    struct coverage_snapshot scalar got
    real scalar same, j, k, tolerant, equal
    string rowvector patterns
    got=coverage_snapshot_data()
    if(args()==1) approximate=""
    patterns=tokens(approximate)
    same=cols(got.names)==cols(ref.names) & rows(got.numbers)==rows(ref.numbers)
    if(same) {
        same=all(got.names:==ref.names) & all(ref.labels:==got.labels) &
             all(ref.formats:==got.formats) & all(ref.types:==got.types) &
             all(ref.attachments:==got.attachments)
        for(j=1;j<=cols(ref.names);j++) {
            if(ref.names[j]!=got.names[j]) printf("DATA_NAME %s got=%s\n",ref.names[j],got.names[j])
            if(ref.types[j]!=got.types[j]) printf("DATA_TYPE %s ref=%s got=%s\n",ref.names[j],ref.types[j],got.types[j])
            if(ref.formats[j]!=got.formats[j]) printf("DATA_FORMAT %s ref=%s got=%s\n",ref.names[j],ref.formats[j],got.formats[j])
            if(ref.labels[j]!=got.labels[j]) printf("DATA_LABEL %s ref=%s got=%s\n",ref.names[j],ref.labels[j],got.labels[j])
            if(ref.attachments[j]!=got.attachments[j]) printf("DATA_ATTACHMENT %s ref=%s got=%s\n",ref.names[j],ref.attachments[j],got.attachments[j])
            if(!rows(ref.numbers)) continue
            if(ref.isnumeric[j]) {
                tolerant=0
                for(k=1;k<=cols(patterns);k++) if(strmatch(ref.names[j],patterns[k])) tolerant=1
                equal=tolerant ? coverage_isnumeric_equal(ref.numbers[,j],got.numbers[,j]) :
                    all(ref.numbers[,j]:==got.numbers[,j])
            }
            else equal=all(ref.strings[,j]:==got.strings[,j])
            if(!equal) {
                same=0
                printf("DATA_VALUES %s tolerant=%g\n",ref.names[j],tolerant)
            }
        }
        if(ref.value_labels!=got.value_labels) {
            same=0
            printf("DATA_VALUE_LABELS ref=%g got=%g\n",rows(ref.value_labels),rows(got.value_labels))
        }
        if(ref.chars!=got.chars) {
            same=0
            printf("DATA_CHARACTERISTICS ref=%g got=%g\n",rows(ref.chars),rows(got.chars))
            if(rows(ref.chars)==rows(got.chars)) {
                for(j=1;j<=rows(ref.chars);j++) if(ref.chars[j,]!=got.chars[j,])
                    printf("DATA_CHARACTERISTIC %s[%s] got=%s[%s]\n",ref.chars[j,1],ref.chars[j,2],got.chars[j,1],got.chars[j,2])
            }
        }
    }
    st_local("same",strofreal(same))
}
end

capture program drop coverage_data
program define coverage_data
    syntax, REFerence(string asis) CANDidate(string asis) NAME(string) [SORTby(varlist) REFAFTER(string) APPROXIMATE(string)]
    preserve
    tempfile original
    quietly save `original'
    capture quietly `reference'
    local nr = _rc
    if !`nr' & `"`refafter'"' != "" {
        capture quietly `refafter'
        local nr = _rc
    }
    if !`nr' {
        if "`sortby'" != "" sort `sortby', stable
        * The provenance characteristic records the invocation, including
        * each implementation's own command name, qualifiers and options.
        if word(`"`candidate'"',1)=="cdestring" {
            local output = cond(strpos(`"`candidate'"',", replace"),"number","out")
            assert word(`"`: char `output'[destring_cmd]'"',1)=="destring"
            char `output'[destring_cmd] `"`candidate'"'
        }
        mata: coverage_ref=coverage_snapshot_data()
    }
    quietly use `original', clear
    capture quietly `candidate'
    local cr = _rc
    local same = 0
    if !`cr' & !`nr' {
        if "`sortby'" != "" sort `sortby', stable
        mata: coverage_compare_data(coverage_ref,st_local("approximate"))
    }
    restore
    if `nr' | `cr' | !`same' {
        coverage_failure "`name'" "reference rc=`nr'; candidate rc=`cr'; data equal=`same'"
    }
    else test_pass "`name'"
end

* SORT-05: a rejected in/by request must return exactly 190 and preserve data.
* Successful sampling has a different oracle; equal arbitrary errors never pass.
capture program drop coverage_byin_rejection
program define coverage_byin_rejection
    syntax, REFerence(string asis) CANDidate(string asis) NAME(string)
    preserve
    mata: coverage_rejected_input=coverage_snapshot_data()
    capture quietly `reference'
    local nr=_rc
    mata: coverage_compare_data(coverage_rejected_input)
    local reference_same=`same'
    restore, preserve
    capture quietly `candidate'
    local cr=_rc
    mata: coverage_compare_data(coverage_rejected_input)
    local candidate_same=`same'
    restore
    if `nr'==190 & `cr'==190 & `reference_same' & `candidate_same' test_pass "`name' rejects in/by with intact data"
    else coverage_failure "`name'" "expected190; reference=`nr' candidate=`cr' reference unchanged=`reference_same' candidate unchanged=`candidate_same'"
end

capture program drop coverage_estimate
program define coverage_estimate
    syntax, REFerence(string asis) CANDidate(string asis) NAME(string) ///
        [PREDict(string) SCAlars(string) REQUIRED(string)]
    preserve
    tempname rb rV cb cV
    tempfile original
    quietly save `original'
    local before = $TESTS_FAILED
    ereturn clear
    capture quietly `reference'
    local nr = _rc
    if `nr' {
        restore
        coverage_failure "`name'" "reference rc=`nr'"
        exit
    }
    matrix `rb'=e(b)
    matrix `rV'=e(V)
    local names : colnames `rb'
    local vrows : rownames `rV'
    local vcols : colnames `rV'
    local reference_N = e(N)
    tempvar esample
    gen byte `esample'=e(sample)
    mata: coverage_sample=st_data(.,st_local("esample"))
    local scalar_items `scalars' `required'
    local scalar_index=0
    foreach item of local scalar_items {
        local ++scalar_index
        local mapped : subinstr local item ":" " ", all
        local refkey : word 1 of `mapped'
        local ref_scalar_`scalar_index'=e(`refkey')
    }
    foreach item of local predict {
        tempvar p
        capture quietly predict double `p', `item'
        local prc_`item' = _rc
        if !`prc_`item'' mata: coverage_pred_`item'=st_data(.,st_local("p"))
    }
    quietly use `original', clear
    ereturn clear
    capture quietly `candidate'
    local cr = _rc
    if `cr' {
        restore
        coverage_failure "`name'" "candidate rc=`cr'"
        exit
    }
    foreach m in b V {
        capture confirm matrix e(`m')
        if _rc {
            restore
            coverage_failure "`name'" "candidate posted no e(`m')"
            exit
        }
    }
    matrix `cb'=e(b)
    matrix `cV'=e(V)
    local cnames : colnames `cb'
    local cvrows : rownames `cV'
    local cvcols : colnames `cV'
    if "`vrows'" != "`cvrows'" | "`vcols'" != "`cvcols'" coverage_failure "`name' V names" "covariance names/order differ"
    if "`names'" != "`cnames'" coverage_failure "`name' names" "coefficient names/order differ"
    if `reference_N' != e(N) coverage_failure "`name' N" "e(N) differs"
    gen byte `esample'=e(sample)
    mata: st_local("same",strofreal(all(coverage_sample:==st_data(.,st_local("esample")))))
    if !`same' coverage_failure "`name' sample" "e(sample) differs"
    assert_matrix_equal `rb' `cb' $DEFAULT_SIGFIGS "`name' b"
    assert_matrix_equal `rV' `cV' $DEFAULT_SIGFIGS "`name' V"
    local scalar_index=0
    foreach item of local scalar_items {
        local ++scalar_index
        local mapped : subinstr local item ":" " ", all
        local refkey : word 1 of `mapped'
        local candkey : word 2 of `mapped'
        if "`candkey'"=="" local candkey `refkey'
        local expected=`ref_scalar_`scalar_index''
        local actual=e(`candkey')
        local must_exist : list item in required
        if missing(`expected') | missing(`actual') {
            if `must_exist' | `expected'!=`actual' coverage_failure "`name' `item'" "required statistic missing or missingness differs"
        }
        else {
            sigfigs `expected' `actual'
            if r(sigfigs)<$DEFAULT_SIGFIGS coverage_failure "`name' `item'" "less than 7 significant digits"
        }
    }
    foreach item of local predict {
        tempvar p
        capture quietly predict double `p', `item'
        local crc = _rc
        if `prc_`item'' | `crc' coverage_failure "`name' predict `item'" "prediction failed"
        else {
            mata: st_local("same",strofreal(coverage_prediction_equal(coverage_pred_`item',st_data(.,st_local("p")))))
            if !`same' coverage_failure "`name' predict `item'" "prediction values/missingness differ"
        }
    }
    restore
    if $TESTS_FAILED == `before' test_pass "`name' results and predictions"
end

capture program drop coverage_failure
program define coverage_failure
    args name reason
    noi di as error "OPTION_FAILURE: `name': `reason'"
    test_fail "`name'" "`reason'"
end

capture program drop coverage_matching
program define coverage_matching
    syntax, REFerence(string asis) CANDidate(string asis) NAME(string)
    preserve
    tempfile original
    quietly save `original'
    capture quietly `reference'
    local nr=_rc
    if `nr' {
        restore
        coverage_failure "`name'" "reference rc=`nr'"
        exit
    }
    local att=r(att)
    local se=r(seatt)
    sort id
    mata: coverage_matches=st_data(.,tokens("_pscore _weight _support _treated"))
    quietly use `original', clear
    capture quietly `candidate'
    local cr=_rc
    if `cr' {
        restore
        coverage_failure "`name'" "candidate rc=`cr'"
        exit
    }
    local actual=r(att)
    assert_psmatch_inference `=r(att_se)' `=r(att_t)' `se' `att' $DEFAULT_SIGFIGS "`name'"
    sigfigs `att' `actual'
    if r(sigfigs)<$DEFAULT_SIGFIGS coverage_failure "`name'" "ATT differs"
    sort id
    mata: st_local("same",strofreal(coverage_isnumeric_equal(coverage_matches,st_data(.,tokens("_pscore _weight _support _treated")))))
    if !`same' coverage_failure "`name'" "scores, weights, or support differ"
    else test_pass "`name' scores weights support"
    restore
end

* psmatch2 duplicates donors for neighbor(k>1) ties. Enumerate distances
* independently for this option case instead of using that reference defect.
capture program drop coverage_tied_matching
program define coverage_tied_matching
    syntax, REFerence(string asis) CANDidate(string asis) NAME(string)
    preserve
    sort id
    mata: coverage_tied_expected = coverage_tied_oracle(st_data(., tokens("treat ps y")), 3)
    capture quietly `candidate'
    local rc=_rc
    if `rc' {
        restore
        coverage_failure "`name'" "candidate rc=`rc'"
        exit
    }
    local att=r(att)
    sort id
    mata: st_local("same", strofreal(coverage_tied_check(coverage_tied_expected, `att')))
    if !`same' coverage_failure "`name'" "unique donors, boundary ties, weights, or effect differ"
    else test_pass "`name' analytic tied matches"
    restore
end

mata:
real matrix coverage_tied_oracle(real matrix data, real scalar k)
{
    real matrix expected
    real colvector controls, treated, distances, ordered, pick
    real scalar i, row, cutoff
    expected=J(rows(data),3,.)
    controls=selectindex((data[,1]:==0):&(data[,2]:<.):&(data[,3]:<.))
    treated=selectindex((data[,1]:==1):&(data[,2]:<.):&(data[,3]:<.))
    expected[controls,3]=J(rows(controls),1,0)
    expected[treated,3]=J(rows(treated),1,1)
    for(i=1;i<=rows(treated);i++) {
        row=treated[i]
        distances=abs(data[controls,2]:-data[row,2])
        ordered=sort(distances,1)
        cutoff=ordered[min((k,rows(ordered)))]
        pick=controls[selectindex(distances:<=cutoff)]
        expected[row,1]=mean(data[pick,3])
        expected[row,2]=rows(pick)
        expected[pick,3]=expected[pick,3]:+1/rows(pick)
    }
    for(i=1;i<=rows(expected);i++) if(expected[i,3]==0) expected[i,3]=.
    return(expected)
}
real scalar coverage_tied_check(real matrix expected, real scalar att)
{
    real colvector treated
    real matrix actual
    treated=selectindex(expected[,2]:<.)
    actual=st_data(.,tokens("_y _nn _weight"))
    return(coverage_isnumeric_equal(expected[treated,1..2],actual[treated,1..2]) &
        coverage_isnumeric_equal(expected[,3],actual[,3]) &
        reldif(att,mean(st_data(treated,"y"):-expected[treated,1]))<1e-7)
}
end

* A draw must carry the original row with its ID. With replacement all
* draws must be eligible. Without replacement keep excluded rows once.
mata:
real scalar coverage_sample_rows(struct coverage_snapshot scalar source,
    real colvector eligible, real scalar replace)
{
    real colvector ids, freq
    real scalar i, j
    ids=st_data(.,"id")
    if(any(ids:<1) | any(ids:>rows(eligible)) | any(ids:!=floor(ids))) return(0)
    freq=J(rows(eligible),1,0)
    for(i=1;i<=rows(ids);i++) freq[ids[i]]=freq[ids[i]]+1
    if(replace) {
        if(any((freq:>0):&(!eligible))) return(0)
    }
    else if(any(freq:>1) | any((freq:!=1):&(!eligible))) return(0)
    for(j=1;j<=cols(source.names);j++) {
        if(missing(_st_varindex(source.names[j],1))) return(0)
        if(source.types[j]!=st_vartype(source.names[j])) return(0)
        if(!rows(ids)) continue
        if(source.isnumeric[j]) {
            if(source.numbers[ids,j]!=st_data(.,source.names[j])) return(0)
        }
        else if(source.strings[ids,j]!=st_sdata(.,source.names[j])) return(0)
    }
    return(1)
}
end

capture program drop coverage_sampling
program define coverage_sampling
    syntax, REFerence(string asis) CANDidate(string asis) NAME(string) [ELIGIBLE(string)]
    local stratified = strpos(`"`reference'"',"strata(group)") | strpos(`"`reference'"',"by(group)")
    local idcluster = strpos(`"`reference'"',"idcluster(newid)")
    local ids_ref
    local replacement = word(`"`reference'"',1)!="sample"
    preserve
    tempfile original
    quietly save `original'
    * Mark in original order before sorting the lookup by its fixture ID.
    tempvar selected
    quietly gen byte `selected'=0
    quietly replace `selected'=1 `eligible'
    sort id
    assert id==_n
    mata: coverage_eligible=st_data(.,st_local("selected"))
    drop `selected'
    mata: coverage_source=coverage_snapshot_data()
    quietly use `original', clear
    capture quietly `reference'
    local nr=_rc
    if !`nr' {
        if `idcluster' {
            coverage_idcluster
            local ids_ref `"`r(ids)'"'
        }
        if !`stratified' replace group=0
        * Compare exact draws per group, and the eligibility of retained rows.
        if _N {
            contract group, freq(draws)
            sort group
            mata: coverage_draws=st_data(.,tokens("group draws"))
        }
        else mata: coverage_draws=J(0,2,.)
    }
    quietly use `original', clear
    capture quietly `candidate'
    local cr=_rc
    local same=0
    if !`cr' {
        if strpos(`"`reference'"',"cluster(g)") & _N {
            tempfile sampled
            quietly save `sampled'
            contract g id, freq(copies)
            bysort g: gen members=_N
            bysort g: gen equal_copies=(copies==copies[1])
            capture assert members==3 & equal_copies
            local cluster_rc=_rc
            quietly use `sampled', clear
            if `cluster_rc' local cr=9
        }
        if `idcluster' {
            coverage_idcluster
            if `"`r(ids)'"' != `"`ids_ref'"' local cr=9
        }
        mata: st_local("valid",strofreal(coverage_sample_rows(coverage_source,coverage_eligible,`replacement')))
        if !`valid' local cr=9
        if !`stratified' replace group=0
        if _N {
            contract group, freq(draws)
            sort group
            if !`nr' mata: st_local("same",strofreal(coverage_draws==st_data(.,tokens("group draws"))))
        }
        else if !`nr' mata: st_local("same",strofreal(rows(coverage_draws)==0))
    }
    restore
    if `nr' | `cr' | !`same' coverage_failure "`name'" "reference rc=`nr'; candidate rc=`cr'; group counts equal=`same'; eligible source rows=`valid'"
    else test_pass "`name' sampling counts"
end

* idcluster(newid): each id one whole cluster g (3 rows), ids 1..K, and the
* id's storage type, label and the sort order
capture program drop coverage_idcluster
program define coverage_idcluster, rclass
    local meta "`: type newid' `: variable label newid' [`: sortedby']"
    tempvar n
    bysort newid: gen `n' = _N
    capture by newid: assert `n' == 3 & g == g[1]
    local ok = !_rc
    by newid: replace `n' = _n == 1
    summarize `n', meanonly
    local k = r(sum)
    summarize newid, meanonly
    return local ids "`ok' `k' `r(min)' `r(max)' `meta'"
end

* cegen, autotype documents exact float storage for fractional medians
* where egen keeps doubles. Apply that rule to the reference result only.
capture program drop coverage_median_autotype
program define coverage_median_autotype
    if "`: type out'"=="double" {
        quietly count if out!=float(out)
        if !r(N) recast float out
    }
end

capture program drop coverage_destring_reference
program define coverage_destring_reference
    syntax varname [if] [in], GENerate(name) [*]
    marksample selected, novarlist
    tempvar original
    clonevar `original'=`varlist'
    quietly replace `varlist'="" if !`selected'
    destring `varlist', gen(`generate') `options'
    quietly replace `varlist'=`original'
end

/* RAWfields: the native file with every quoted field unquoted, the raw fields
   that cexport's documented noquoteif extension writes (native export has no
   such option; commands/cexport/csv_bytes.do checks the raw fields). */
capture program drop coverage_export_readback
program define coverage_export_readback
    syntax, CTOOLS(integer) KIND(string) [OPTS(string asis) RAWfields]
    tempfile output
    local extension=cond("`kind'"=="excel","xlsx","csv")
    local path "`output'.`extension'"
    local command=cond(`ctools',"cexport","export")
    `command' `kind' id y s group using "`path'", replace `opts'
    if "`rawfields'"!="" mata: coverage_csv_rawfields(st_local("path"))
    if "`kind'"=="excel" import excel using "`path'", clear
    else import delimited using "`path'", clear varnames(nonames) asdouble
    erase "`path'"
end

mata:
void coverage_csv_rawfields(string scalar path) {
    real scalar fh, p, quoted
    string scalar text, out, q
    text=coverage_read_bytes(path)
    q=char(34); out=""; quoted=0
    // Outside a field's quotes every quote opens one; inside, a doubled quote
    // is a literal quote and a single quote closes the field.
    while((p=strpos(text,q))>0) {
        out=out+substr(text,1,p-1)
        text=substr(text,p+1,.)
        if(quoted & substr(text,1,1)==q) {
            out=out+q
            text=substr(text,2,.)
        }
        else quoted=!quoted
    }
    out=out+text
    unlink(path)
    fh=fopen(path,"w"); fwrite(fh,out); fclose(fh)
}
end

capture program drop coverage_bins
program define coverage_bins
    syntax, REFerence(string asis) CANDidate(string asis) NAME(string)
    preserve
    tempfile original
    quietly save `original'
    coverage_prepare_bins_reference
    local precise_reference : subinstr local reference "binscatter " "coverage_binscatter ", all
    ereturn clear
    capture quietly `precise_reference'
    local nr=_rc
    if !`nr' {
        mata: raw_bins=st_matrix("e(coverage_bindata)"); coverage_bins_ref=J(0,3,.)
        mata: for(j=1;j<=cols(raw_bins)/2;j++) coverage_bins_ref=coverage_bins_ref\(J(rows(raw_bins),1,j),raw_bins[,(2*j-1,2*j)])
        mata: coverage_bins_ref=select(coverage_bins_ref,coverage_bins_ref[,2]:<.)
        mata: coverage_bins_ref=sort(coverage_bins_ref,(1,2))
    }
    quietly use `original', clear
    ereturn clear
    capture quietly `candidate'
    local cr=_rc
    local same=0
    if !`cr' & !`nr' {
        mata: coverage_bins_got=st_matrix("e(bindata)")
        mata: coverage_bins_got=select(coverage_bins_got,coverage_bins_got[,2]:<.)
        mata: coverage_bins_got=sort(coverage_bins_got[,(1,3,4)],(1,2))
        * binscatter stores controls()/absorb() residuals with predict's default
        * float type, so its bin coordinates carry rounding of 6e-8 of the
        * column's scale: groups compare exactly, coordinates column-wise
        mata: st_local("same",strofreal(rows(coverage_bins_ref)==rows(coverage_bins_got)))
        if `same' mata: st_local("same",strofreal(all(coverage_bins_ref[,1]:==coverage_bins_got[,1]) & coverage_prediction_equal(coverage_bins_ref[,2],coverage_bins_got[,2]) & coverage_prediction_equal(coverage_bins_ref[,3],coverage_bins_got[,3])))
    }
    restore
    if `nr' | `cr' | !`same' coverage_failure "`name'" "reference rc=`nr'; candidate rc=`cr'; bins equal=`same'"
    else test_pass "`name' bin coordinates"
end

capture program drop coverage_weighted_bootstrap
program define coverage_weighted_bootstrap
    syntax, CTOOLS(integer) [*]
    gen double draw_weight=.
    local cmd=cond(`ctools',"cbsample","bsample")
    `cmd', weight(draw_weight) `options'
    assert draw_weight>=0 & draw_weight<. & draw_weight==floor(draw_weight)
    drop if draw_weight==0
    expand draw_weight
end

capture program drop coverage_graph
program define coverage_graph
    syntax, REFerence(string asis) CANDidate(string asis) NAME(string) [TEXT(string)]
    tempfile native_svg candidate_svg
    capture graph drop _all
    capture quietly {
        `reference'
        quietly graph dir
        if trim("`r(list)'") == "" error 111
        graph export "`native_svg'.svg", as(svg) replace
    }
    local nr=_rc
    capture graph drop _all
    capture quietly {
        `candidate'
        quietly graph dir
        if trim("`r(list)'") == "" error 111
        graph export "`candidate_svg'.svg", as(svg) replace
    }
    local cr=_rc
    local same=0
    if !`nr' & !`cr' {
        mata: coverage_svg_ref=coverage_read_bytes(st_local("native_svg")+".svg")
        mata: coverage_svg_got=coverage_read_bytes(st_local("candidate_svg")+".svg")
        * Equal marker counts cannot prove coordinates, labels, lines, or
        * styles. Stata's deterministic SVG export permits exact comparison.
        mata: st_local("same",strofreal(coverage_svg_ref==coverage_svg_got))
        foreach token of local text {
            mata: st_local("present",strofreal(strpos(coverage_svg_ref,st_local("token"))>0 & strpos(coverage_svg_got,st_local("token"))>0))
            if !`present' local same=0
        }
    }
    capture erase "`native_svg'.svg"
    capture erase "`candidate_svg'.svg"
    if `nr' | `cr' | !`same' coverage_failure "`name'" "reference rc=`nr'; candidate rc=`cr'; rendered properties equal=`same'"
    else test_pass "`name' rendered properties"
end

/* Restore the named first-stage/reduced-form estimate, never the main IV fit.
   Clear previous estimates so a stale native result cannot mask a missing one. */
capture program drop coverage_saved_iv
program define coverage_saved_iv, eclass
    syntax, CTOOLS(integer) STAGE(string)
    estimates clear
    local command=cond(`ctools',"civreghdfe","ivreghdfe")
    tempvar main_sample
    if "`stage'"=="first" {
        `command' y x (endog=z z2), absorb(g) savefirst savefprefix(coverage_)
        if !`ctools' quietly gen byte `main_sample' = e(sample)
        estimates restore coverage_endog
    }
    else {
        `command' y x (endog=z z2), absorb(g) saverf saverfprefix(coverage_)
        if !`ctools' quietly gen byte `main_sample' = e(sample)
        estimates restore coverage_y
    }
    // Some ivreghdfe versions omit the sample marker on stored equations.
    // These equations use the IV sample. The candidate must post it itself.
    if !`ctools' {
        quietly count if e(sample)
        if r(N) == 0 & e(N) > 0 ereturn repost, esample(`main_sample')
    }
end

capture program drop coverage_iv_firstref
program define coverage_iv_firstref, eclass
    ivreghdfe `0'
    tempname first
    matrix `first'=e(first)
    ereturn scalar F_first1=`first'[rownumb(`first',"F"),1]
    ereturn scalar partial_r2_1=`first'[rownumb(`first',"pr2"),1]
end

/* Reference estimators lose accuracy when y is far from unit scale:
   ivreg2's CUE optimize() tests convergence with mreldif(), which is absolute
   for coefficients far below one, and reghdfe's saved residuals are off by
   1e-7 of their range for y ~ 1e-6 (an explicit-dummy regress agrees with
   creghdfe to 1e-13). Both estimators are equivariant to the units of y:
   estimate with y in units of its standard deviation, then rescale b, V, the
   scale-dependent scalars and the saved residuals. */
capture program drop coverage_unitscale
program define coverage_unitscale, eclass
    gettoken command 0 : 0
    gettoken depvar : 0
    quietly summarize `depvar'
    local s = r(sd)
    tempvar original
    quietly clonevar `original' = `depvar'
    quietly replace `depvar' = `depvar'/`s'
    capture noisily `command' `0'
    local rc = _rc
    quietly replace `depvar' = `original'
    if `rc' exit `rc'
    tempname b V
    matrix `b' = e(b)*`s'
    matrix `V' = e(V)*(`s'^2)
    ereturn repost b=`b' V=`V'
    foreach stat in rss mss tss tss_within {
        if !missing(e(`stat')) ereturn scalar `stat' = e(`stat')*`s'^2
    }
    if !missing(e(rmse)) ereturn scalar rmse = e(rmse)*`s'
    foreach stat in ll ll_0 {
        if !missing(e(`stat')) ereturn scalar `stat' = e(`stat') - e(N)*ln(`s')
    }
    if "`e(resid)'" != "" quietly replace `e(resid)' = `e(resid)'*`s'
end

/* ivreghdfe 1.1.4 prints its main table with mata _coef_table(), which reads
   only the plus and level locals of DispMain: the eform() and factor display
   options it parses and passes in as dispopt are dropped (its commented-out
   ereturn display call, and ivreg2's DispMain, apply them). The reference is
   that intended display: the reference estimates, then ereturn display. */
capture program drop coverage_iv_replay
program define coverage_iv_replay
    syntax, ESTimate(string asis) [DISPlay(string asis)]
    quietly `estimate'
    ereturn display, `display'
end

/* Inspect option-specific output. Numerical estimands are checked separately;
   this catches options that are accepted but ignored by the display layer. */
capture program drop coverage_display
program define coverage_display
    syntax, REFerence(string asis) CANDidate(string asis) NAME(string) ///
        [HAS(string) ABSENT(string) TABLE]
    tempfile reference_log candidate_log
    tempname reference_handle candidate_handle
    log using "`reference_log'.log", text replace name(`reference_handle')
    capture noisily `reference'
    local nr=_rc
    log close `reference_handle'
    log using "`candidate_log'.log", text replace name(`candidate_handle')
    capture noisily `candidate'
    local cr=_rc
    log close `candidate_handle'
    mata: ref_display=coverage_read_bytes(st_local("reference_log")+".log")
    mata: got_display=coverage_read_bytes(st_local("candidate_log")+".log")
    mata: st_local("logs_present",strofreal(strlen(ref_display)>0 & strlen(got_display)>0))
    if !`logs_present' {
        capture erase "`reference_log'.log"
        capture erase "`candidate_log'.log"
        coverage_failure "`name'" "empty display capture; invoke this helper outside quietly blocks"
        exit
    }
    local same=1
    if "`has'"!="" {
        mata: st_local("present",strofreal(regexm(strlower(ref_display),strlower(st_local("has"))) & regexm(strlower(got_display),strlower(st_local("has")))))
        if !`present' local same=0
    }
    if "`absent'"!="" {
        mata: st_local("missing",strofreal(!regexm(strlower(ref_display),strlower(st_local("absent"))) & !regexm(strlower(got_display),strlower(st_local("absent")))))
        if !`missing' local same=0
    }
    if "`table'"!="" {
        mata: reference_table=coverage_display_table(ref_display); candidate_table=coverage_display_table(got_display)
        mata: st_local("table_same",strofreal(strlen(reference_table)>0 & reference_table==candidate_table))
        if !`table_same' {
            local same=0
            noi di "REFERENCE_TABLE:"
            mata: printf("%s\n",reference_table)
            noi di "CANDIDATE_TABLE:"
            mata: printf("%s\n",candidate_table)
        }
    }
    capture erase "`reference_log'.log"
    capture erase "`candidate_log'.log"
    if `nr' | `cr' | !`same' coverage_failure "`name'" "reference rc=`nr'; candidate rc=`cr'; displayed properties equal=`same'"
    else test_pass "`name' displayed properties"
end
mata:
string scalar coverage_display_table(string scalar text) {
    string rowvector lines
    string scalar result,line
    real scalar active,i
    lines=tokens(text,char(10)); active=0; result=""
    for(i=1;i<=cols(lines);i++) {
        line=strtrim(stritrim(lines[i]))
        if(strpos(line,"Std. err.") | strpos(line,"Std. Err.")) active=1
        if(active) {
            if(regexm(line,"^[-]+$")) break
            if(strpos(line,"|")) result=result+line+char(10)
        }
    }
    return(result)
}
end

capture program drop coverage_export_bytes
program define coverage_export_bytes
    syntax, NAME(string) [OPTS(string) CRLF]
    tempfile refcsv gotcsv
    capture quietly export delimited id y s group using "`refcsv'", replace `opts'
    local nr=_rc
    capture quietly cexport delimited id y s group using "`gotcsv'", replace `opts' `crlf'
    local cr=_rc
    local same=0
    if !`nr' & !`cr' {
        mata: ref_bytes=coverage_read_bytes(st_local("refcsv"))
        mata: got_bytes=coverage_read_bytes(st_local("gotcsv"))
        // Stata's native export uses CRLF on Windows. These fixtures have no
        // embedded newlines, so adapt the reference to cexport's requested line endings.
        mata: ref_bytes=subinstr(ref_bytes,char(13)+char(10),char(10))
        if "`crlf'"!="" {
            mata: ref_bytes=subinstr(ref_bytes,char(10),char(13)+char(10))
        }
        mata: st_local("same",strofreal(ref_bytes==got_bytes))
    }
    if `nr' | `cr' | !`same' coverage_failure "`name'" "reference rc=`nr'; candidate rc=`cr'; CSV bytes equal=`same'"
    else test_pass "`name' CSV bytes"
end

/* Native encode/decode have no replace option: implement that extension by
   generating, dropping, and renaming, preserving original variable order. */
capture program drop coverage_codec_replace
program define coverage_codec_replace
    syntax varname, COMMAND(string)
    unab original_order : _all
    tempvar encoded
    if "`command'"=="encode" encode `varlist', gen(`encoded') label(`varlist')
    else decode `varlist', gen(`encoded')
    drop `varlist'
    rename `encoded' `varlist'
    order `original_order'
end

capture program drop coverage_merge_preserved
program define coverage_merge_preserved
    syntax using/
    tempvar original_order
    gen long `original_order'=_n
    merge 1:1 id using "`using'"
    sort `original_order', stable
    drop `original_order'
end

/* coverage_fuzzy <varlist> : <command> runs a command, then sorts its result
   by varlist: variables the command creates, which coverage_data's sortby()
   cannot name because it checks them before the command runs. cfuzzyjoin's
   comparisons with matchit and reclink, whose pairs within one master
   observation come in another order, use it. */
capture program drop coverage_fuzzy
program define coverage_fuzzy
    gettoken vars 0 : 0, parse(":")
    gettoken colon 0 : 0, parse(":")
    `0'
    sort `vars', stable
end

/* joinby leaves observations that tie in an order that depends on the sort
   seed: order the result of either command by the master and using
   observation numbers. coverage_joinby <joinby|cjoinby> <its arguments> */
capture program drop coverage_joinby
program define coverage_joinby
    gettoken command 0 : 0
    `command' `0'
    sort id uid, stable
end

/* binscatter's CSV uses file write's short numeric format. Expose its original
   in-memory matrix in a namespaced test copy, without changing any computation.
   Exact anchors make reference-source changes fail instead of silently adapting. */
capture program drop coverage_prepare_bins_reference
program define coverage_prepare_bins_reference
    capture program list coverage_binscatter
    if !_rc exit
    quietly findfile binscatter.ado
    local source_path `"`r(fn)'"'
    tempfile reference_copy
    tempname src dst
    file open `src' using `"`source_path'"', read text
    file open `dst' using "`reference_copy'", write text replace
    file read `src' line
    local declarations=0
    local exposures=0
    while r(eof)==0 {
        if strpos(`"`macval(line)'"',"program define binscatter,") local ++declarations
        foreach identifier in binscatter means_in_boundaries fastxtile characterize_unique_vals_sorted {
            local replacement "coverage_`identifier'"
            if "`identifier'"=="characterize_unique_vals_sorted" local replacement "coverage_unique_vals"
            local line : subinstr local line "`identifier'" "`replacement'", all
        }
        file write `dst' `"`macval(line)'"' _n
        if strpos(`"`macval(line)'"',"ereturn scalar N =") {
            local expose="ereturn matrix coverage_bindata = "+char(96)+"y1_scatterpts"+char(39)
            file write `dst' `"`macval(expose)'"' _n
            local ++exposures
        }
        file read `src' line
    }
    file close `src'
    file close `dst'
    assert `declarations'==1 & `exposures'==1
    quietly run "`reference_copy'"
end

* Capture the table as printed, with the timing block removed as in
* commands/cdistinct/parity.do. Empty logs must never compare equal.
capture program drop coverage_count_output
program define coverage_count_output, rclass
    _ct_loud coverage_count_output
    tempfile output
    tempname logname handle
    quietly log using "`output'", text replace name(`logname')
    capture noisily `0'
    local rc=_rc
    local n=r(N)
    local d=r(ndistinct)
    quietly log close `logname'
    local text
    local previous 0
    local before_rule 0
    file open `handle' using "`output'", read text
    file read `handle' line
    while !r(eof) {
        if `"`macval(line)'"'=="cdistinct timing breakdown:" {
            * The preceding blank line and horizontal rule are timing too.
            local text=substr(`"`macval(text)'"',1,`before_rule')
            continue, break
        }
        if substr(`"`macval(line)'"',1,5)!="r; t=" {
            local before_rule `previous'
            local previous=strlen(`"`macval(text)'"')
            local text `"`macval(text)'`macval(line)';"'
        }
        file read `handle' line
    }
    file close `handle'
    return local text `"`macval(text)'"'
    return scalar rc=`rc'
    return scalar N=`n'
    return scalar ndistinct=`d'
end

capture program drop coverage_count
program define coverage_count
    syntax, REFerence(string asis) CANDidate(string asis) NAME(string)
    preserve
    tempfile original
    quietly save `original'
    mata: coverage_original=coverage_snapshot_data()
    coverage_count_output `reference'
    local nr=r(rc)
    local n=r(N)
    local d=r(ndistinct)
    local expected `"`r(text)'"'
    quietly use `original', clear
    coverage_count_output `candidate'
    local cr=r(rc)
    local counts=r(N)==`n' & r(ndistinct)==`d'
    local table=`"`expected'"'!="" & `"`expected'"'==`"`r(text)'"'
    capture cf _all using `original'
    local intact=!_rc
    mata: coverage_compare_data(coverage_original)
    restore
    if `nr' | `cr' | !`counts' | !`table' | !`intact' | !`same' {
        coverage_failure "`name'" "reference rc=`nr'; candidate rc=`cr'; counts=`counts'; table=`table'; data=`same'"
    }
    else test_pass "`name'"
end

* Inequality measures: every scalar the reference stores, to 7 significant
* figures, in the candidate's r(). These are positive cases, so both
* commands must succeed and the input data and metadata must be unchanged.
capture program drop coverage_inequality
program define coverage_inequality
    syntax, REFerence(string asis) CANDidate(string asis) NAME(string)
    preserve
    tempfile original
    quietly save `original'
    mata: coverage_ineq_input=coverage_snapshot_data()
    return clear
    capture quietly `reference'
    local nr = _rc
    local names
    if !`nr' {
        local names : r(scalars)
        foreach s of local names {
            tempname r_`s'
            scalar `r_`s'' = r(`s')
        }
    }
    quietly use `original', clear
    return clear
    capture quietly `candidate'
    local cr = _rc
    local got : r(scalars)
    local required gini ge2
    local missing_ref : list required - names
    local absent : list names - got
    local why
    if `nr' | `cr' local why "reference rc=`nr'; candidate rc=`cr'"
    else if "`missing_ref'" != "" local why "reference missing `missing_ref'"
    else if "`absent'" != "" local why "candidate missing `absent'"
    else {
        foreach s of local names {
            local a = r(`s')
            local b = scalar(`r_`s'')
            local d = abs(`a' - `b') / max(abs(`a'), abs(`b'), 1e-300)
            if missing(`a') & missing(`b') local d 0
            if !(`d' <= 1e-7) & "`why'" == "" local why "r(`s'): candidate `a', reference `b'"
        }
        capture cf _all using `original'
        if _rc & "`why'" == "" local why "the candidate changed the data"
        mata: coverage_compare_data(coverage_ineq_input)
        if !`same' & "`why'" == "" local why "the candidate changed the data or metadata"
    }
    restore
    if "`why'" != "" coverage_failure "`name'" "`why'"
    else test_pass "`name'"
end
