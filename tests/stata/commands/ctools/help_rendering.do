/* Every help file renders in Stata without a directive left in the text: an
   {opt } with one parenthesis, or a brace typed as text, shows as typed. The
   Licenses section of ctools.sthlp quotes other texts and is left out. */
do "tests/stata/lib/validate_setup.do"

capture mata: mata drop _hr_leftover()
mata:
/* The first line of a rendered page that still shows a SMCL directive */
string scalar _hr_leftover(string scalar file)
{
    string colvector text
    real scalar i

    text = cat(file)
    for (i = 1; i <= rows(text); i++) {
        if (strtrim(text[i]) == "Licenses") return("")
        if (regexm(text[i], "{(cmd|cmdab|opt|it|bf|help|helpb|p_end|marker|synopt|phang|pmore|pstd|p2col|txt|res|hline|c)[ :}]")) {
            return("line " + strofreal(i) + ": " + subinstr(substr(strtrim(text[i]), 1, 80), char(34), "'"))
        }
    }
    return("")
}
end

tempfile page
local folder : environment CTOOLS_TEST_PLUGIN_DIR
if "`folder'" == "" local folder build
local pages : dir "build" files "*.sthlp"
local supplied : dir "`folder'" files "*.sthlp"
if !`: word count `supplied'' local folder build
else local pages : list pages | supplied
local linesize = c(linesize)
set linesize 100
foreach file of local pages {
    capture translate "`folder'/`file'" "`page'.txt", translator(smcl2txt) replace
    if _rc {
        test_fail "`file' renders" "translate: r(`=_rc')"
        continue
    }
    mata: st_local("left", _hr_leftover("`page'.txt"))
    if `"`left'"' == "" test_pass "`file' renders"
    else test_fail "`file' renders" `"`left'"'
}

set linesize `linesize'
print_summary "help rendering"
global CTOOLS_TEST_COMPLETE "checks"
