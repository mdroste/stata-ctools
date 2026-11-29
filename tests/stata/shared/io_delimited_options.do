do "tests/stata/lib/io_test_helpers.do"
args root
if `"`root'"' == "" local root "`c(pwd)'/temp/io_delimited_options"
foreach opt in `"delimiters("|;",collapse)"' `"delimiters("||",asstring)"' `"delimiters("|;")"' `"delimiters("|;") collapsedelimiters"' {
    cio_import_test using "`root'/multidelim.txt", kind(delimited) name("delimiter case") opts(varnames(nonames) `macval(opt)')
}
cio_import_test using "`root'/long.csv", kind(delimited) name("CSV long Unicode strL") opts(encoding(utf8))
cio_import_test using "`root'/long.csv", kind(delimited) name("CSV long Unicode favorstrfixed") opts(encoding(utf8) favorstrfixed)
foreach names in "one" "one two" {
    cio_import_test using "`root'/multiline.csv", kind(delimited) name("CSV explicit names `names'") select(`names')
}
foreach limit in 1 2 3 20 unlimited {
    capture noisily import delimited using "`root'/multiline.csv", bindquotes(strict) maxquotedrows(`limit') clear
    local nr=_rc
    capture noisily cimport delimited using "`root'/multiline.csv", bindquotes(strict) maxquotedrows(`limit') clear
    local cr=_rc
    local rc=cond(`nr'==`cr',0,9)
    cio_record "maxquotedrows(`limit') error" `rc'
}

foreach opt in "varnames(1) rowrange(3:4)" "varnames(1) rowrange(2:3)" "rowrange(3:4)" "varnames(1) rowrange(4)" "varnames(1) rowrange(1:1)" {
    cio_import_test using "`root'/range.csv", kind(delimited) name("CSV range inference `opt'") opts(`opt')
}
import delimited using "`root'/long.csv", encoding(utf8) clear
cio_export_test, kind(delimited) ext(csv) name("CSV long Unicode writer") opts(quote) iopts(encoding(utf8))
import delimited using "`root'/long.csv", encoding(utf8) clear
cio_export_test, kind(delimited) ext(csv) name("CSV long Unicode filtered writer") select(text if id==1) iopts(encoding(utf8))
foreach enc in utf-32le UTF-32BE utf-16be utf16 windows-1251 cp1251 SHIFT-JIS shift_jis sjis ISO-8859-2 latin2 {
    local f cp1251
    if strpos(lower("`enc'"),"32le") local f utf32le
    if strpos(lower("`enc'"),"32be") local f utf32be
    if strpos(lower("`enc'"),"16") local f utf16be
    if strpos(lower("`enc'"),"jis") | "`enc'"=="sjis" local f sjis
    if strpos(lower("`enc'"),"8859") | "`enc'"=="latin2" local f latin2
    cio_import_test using "`root'/`f'.csv", kind(delimited) name("CSV encoding `enc'") opts(encoding(`enc'))
}
cio_import_test using "`root'/utf32bom.csv", kind(delimited) name("CSV UTF-32 BOM detection")
foreach opt in "encoding(bogus)" "encoding(utf32le)" "encoding(utf16be)" "locale(bogus)" "charset(cp1252) encoding(utf8)" {
    capture noisily import delimited using "`root'/range.csv", `opt' clear
    local nr=_rc
    capture noisily cimport delimited using "`root'/range.csv", `opt' clear
    local cr=_rc
    cio_record "CSV option error `opt'" `=cond(`nr'==`cr',0,9)'
}
foreach width in 20 40 50 100 200 1000 {
    foreach pct in 1 28 29 34 35 50 63 64 65 66 67 70 90 93 94 95 {
        cio_import_test using "`root'/storagew`width'p`pct'.csv", kind(delimited) name("CSV storage width `width' fraction `pct'")
    }
    cio_import_test using "`root'/storagew`width'p1.csv", kind(delimited) name("CSV favorstrfixed width `width'") opts(favorstrfixed)
}
foreach pair in "us en_US" "german de" "german de_DE" "french fr_FR" "french_nbsp fr_FR" "russian ru_RU" "swiss de_CH" "arabic ar_EG" "arabic_minus ar_EG" "persian fa_IR" "persian_minus fa_IR" "hindi hi_IN" "bad_sign en_US" "scientific en_US" "infinity en_US" "bad_groups en_US" "groups en_US" "trailing_group en_US" {
    gettoken file locale : pair
    local locale=strtrim("`locale'")
    cio_import_test using "`root'/`file'.csv", kind(delimited) name("CSV locale `file' `locale'") opts(delimiters(";") parselocale(`locale') encoding(utf8))
}
foreach opt in "stripquotes(yes)" "stripquotes(no)" "stripquotes(default)" "bindquotes(nobind)" "rowrange(f:l)" "colrange(f:l)" {
    cio_import_test using "`root'/quotes.csv", kind(delimited) name("CSV quotes/ranges `opt'") opts(`opt')
}
foreach opt in "maxquotedrows(1.5)" "maxquotedrows(bogus)" "rowrange(0)" "rowrange(4:2)" "rowrange(:)" "colrange(0)" "colrange(4:2)" "parselocale(bogus)" "parselocale(en_XX)" {
    capture noisily import delimited using "`root'/range.csv", `opt' clear
    local nr=_rc
    capture noisily cimport delimited using "`root'/range.csv", `opt' clear
    local cr=_rc
    cio_record "CSV invalid range/locale `opt'" `=cond(`nr'==`cr',0,9)'
}
foreach opt in "stripquotes(yes)" "stripquotes(no)" "stripquotes(default)" "bindquotes(nobind)" "bindquotes(nobind) stripquotes(yes)" "numericcols(2) stripquotes(no)" {
    cio_import_test using "`root'/quote_numbers.csv", kind(delimited) name("CSV numeric quotes `opt'") opts(`opt')
}
foreach enc in utf8 UTF-8 windows-1252 cp1252 latin1 Latin1 LATIN1 latin2 latin9 ascii US-ASCII {
    cio_import_test using "`root'/range.csv", kind(delimited) name("CSV returned encoding `enc'") opts(encoding(`enc'))
}
foreach opt in "" "encoding(utf8)" "encoding(latin1)" {
    cio_import_test using "`root'/empty.csv", kind(delimited) name("CSV empty returned results `opt'") opts(`opt')
}
foreach opt in `"delimiters("tab")"' "delimiters(tab)" `"delimiters("comma")"' "delimiters(comma)" `"delimiters("space")"' "delimiters(space)" "delimiters(whitespace)" {
    cio_import_test using "`root'/words.txt", kind(delimited) name("CSV literal and shortcut delimiter") opts(`opt')
}
foreach kind in tab semi pipe colon space {
    cio_import_test using "`root'/autodelim_`kind'.csv", kind(delimited) name("CSV automatic delimiter `kind'")
}
foreach kind in western central cyrillic koi8 arabic greek hebrew turkish japanese eucjp korean chinese traditional iso2022 {
    cio_import_test using "`root'/detect_`kind'.csv", kind(delimited) name("CSV automatic regional encoding `kind'")
}
foreach kind in utf32le utf32be utf16be cp1251 sjis latin2 {
    cio_import_test using "`root'/`kind'.csv", kind(delimited) name("CSV automatic short encoding `kind'")
}
foreach opt in "encoding(bogus)" "delimiters(foo)" "delimiters(|)" {
    capture noisily import delimited using "`root'/empty.csv", `opt' clear
    local nr=_rc
    capture noisily cimport delimited using "`root'/empty.csv", `opt' clear
    local cr=_rc
    cio_record "CSV empty option error `opt'" `=cond(`nr'==`cr',0,9)'
}
* Lone CR line endings end rows as in native: classic Mac files, mixed CR and
* LF, CR inside quotes, blank CR lines and CR before CRLF.
foreach pair in `"cr_only id,value<CR>1,100<CR>2,200<CR>"' `"cr_mixed id,value<CR>1,100<LF>2,200<CR>3,300<LF>"' `"cr_quoted id,text<CR>1,"a<CR>b"<CR>2,"c"<CR>"' `"cr_blank id,value<CR><CR>1,100<CR><CR>2,200<CR>"' `"cr_crlf id,value<CR><CR><LF>1,100<CR><CR><LF>2,200<CR><CR><LF>"' `"cr_noend id<TAB>value<CR>1<TAB>100<CR>2<TAB>200"' {
    gettoken file text : pair
    mata: _p = st_local("root") + "/`file'.csv"; _t = subinstr(subinstr(subinstr(strtrim(st_local("text")), "<CR>", char(13)), "<LF>", char(10)), "<TAB>", char(9)); if (fileexists(_p)) unlink(_p); _f = fopen(_p, "w"); fwrite(_f, _t); fclose(_f)
    foreach opt in "" "bindquotes(strict)" "rowrange(2:3)" "varnames(nonames)" "bindquotes(nobind)" {
        cio_import_test using "`root'/`file'.csv", kind(delimited) name("CSV lone CR `file' `opt'") opts(`opt')
    }
}
* colrange() selects columns before header detection, naming and
* numericcols()/stringcols() numbering, as in native.
foreach pair in "cr_dup id,x,x<LF>1,2,3<LF>4,5,6<LF>" "cr_hdr a,b<LF>1,x<LF>2,y<LF>" "cr_force a,b,c<LF>1,2,3<LF>4,x,6<LF>" "cr_force2 a,b,c<LF>q,2,3<LF>4,5,6<LF>" "cr_ragged a,b<LF>1,2,3<LF>4,5<LF>" "cr_nohdr 1,2,3<LF>4,5,6<LF>" "cr_emptyhdr a,,c<LF>1,2,3<LF>" {
    gettoken file text : pair
    mata: _p = st_local("root") + "/`file'.csv"; _t = subinstr(subinstr(subinstr(strtrim(st_local("text")), "<CR>", char(13)), "<LF>", char(10)), "<TAB>", char(9)); if (fileexists(_p)) unlink(_p); _f = fopen(_p, "w"); fwrite(_f, _t); fclose(_f)
}
foreach case in "dup colrange(3)" "dup colrange(2:3)" "dup colrange(2:3) varnames(1)" "hdr colrange(2)" "hdr colrange(2) varnames(1)" "hdr colrange(3:4)" "hdr colrange(5)" "force colrange(2:3) numericcols(1)" "force colrange(2:3) stringcols(3)" "force2 colrange(2:3) stringcols(1)" "ragged colrange(2)" "ragged colrange(3)" "nohdr colrange(2:3)" "nohdr colrange(2:3) varnames(nonames)" "emptyhdr colrange(2:3)" {
    gettoken file opt : case
    cio_import_test using "`root'/cr_`file'.csv", kind(delimited) name("CSV colrange `file' `opt'") opts(`opt')
}
* A file wider than maxvar imports with a narrow colrange().
local file cr_wide
mata: st_local("text", invtokens(strofreal(1..(c("maxvar") + 10)), ",") + "<LF>" + invtokens(strofreal(1..(c("maxvar") + 10)), ",") + "<LF>")
mata: _p = st_local("root") + "/`file'.csv"; _t = subinstr(subinstr(subinstr(strtrim(st_local("text")), "<CR>", char(13)), "<LF>", char(10)), "<TAB>", char(9)); if (fileexists(_p)) unlink(_p); _f = fopen(_p, "w"); fwrite(_f, _t); fclose(_f)
cio_import_test using "`root'/cr_wide.csv", kind(delimited) name("CSV colrange on a file wider than maxvar") opts(colrange(1:10) varnames(nonames))
mata: mata drop _p _t _f
* Quotes as native reads them: only a quote at a field's first byte opens it
* and is dropped (with a closing quote in its last byte); "" is one quote
* inside quotes only; without binding a run of quotes is one; under
* bindquotes(strict) a CRLF inside quotes keeps only the CR.
foreach opt in "" "bindquotes(nobind)" "stripquotes(yes)" "stripquotes(no)" {
    cio_import_test using "`root'/quote_forms.csv", kind(delimited) name("CSV quote forms `opt'") opts(stringcols(2) `opt')
}
foreach opt in "" "bindquotes(strict)" "bindquotes(nobind)" {
    cio_import_test using "`root'/quote_numbers_padded.csv", kind(delimited) name("CSV space-padded quoted numbers `opt'") opts(`opt')
    cio_import_test using "`root'/quote_runs.csv", kind(delimited) name("CSV doubled and run quotes `opt'") opts(`opt')
}
foreach opt in "bindquotes(strict)" "bindquotes(strict) stripquotes(yes)" "bindquotes(strict) stripquotes(no)" {
    cio_import_test using "`root'/quote_crlf.csv", kind(delimited) name("CSV CRLF inside quotes `opt'") opts(`opt')
}
* Under bindquotes(strict) a quote still open at the end of the file keeps
* the line ends after it (CRLF as CR).
forvalues i = 0/10 {
    foreach opt in "bindquotes(strict)" "bindquotes(strict) stripquotes(yes)" "bindquotes(strict) stripquotes(no)" "bindquotes(strict) stringcols(_all)" {
        cio_import_test using "`root'/quote_eof_`i'.csv", kind(delimited) name("CSV quote open at end of file `i' `opt'") opts(`opt')
    }
}
* NaN and Infinity (exact case, signed or not) are missing values, and d/D
* exponents read as e; nan, NA and malformed exponents stay text.
cio_import_test using "`root'/number_tokens.csv", kind(delimited) name("CSV NaN, Infinity and d exponents")
cio_import_test using "`root'/number_strings.csv", kind(delimited) name("CSV nan, NA and malformed exponents stay text")
* numericcols() wins over stringcols(), including _all.
foreach opt in "stringcols(2 3) numericcols(3)" "stringcols(_all) numericcols(2)" "numericcols(_all) stringcols(2)" "stringcols(2) numericcols(_all)" {
    cio_import_test using "`root'/force.csv", kind(delimited) name("CSV overlapping overrides `opt'") opts(`opt')
}
* rowrange(): variables come from the first row (unless nonames), the
* selected rows and the row that seeds an explicit header's inference.
foreach file in a b c d {
    foreach opt in "rowrange(3:4)" "rowrange(2:2)" "rowrange(4)" "rowrange(3:4) varnames(1)" "rowrange(2:3) varnames(nonames)" "rowrange(1:2) varnames(nonames)" "rowrange(:2)" "rowrange(10:12)" "rowrange(2:3)" "rowrange(3:3) varnames(nonames)" {
        cio_import_test using "`root'/ragged_`file'.csv", kind(delimited) name("CSV ragged rows under `opt' (`file')") opts(`opt')
    }
}
cio_import_test using "`root'/long_ids.csv", kind(delimited) name("CSV long variables display as %12.0g")
* Display formats follow the type native infers from its first 513 lines.
foreach tag in long int double float {
    foreach row in 100 512 513 5000 {
        cio_import_test using "`root'/sample_`tag'_`row'.csv", kind(delimited) name("CSV format from the first 513 lines, `tag' outlier at row `row'")
    }
}
* Header names: Unicode letters, decimal digits and underscores, no leading
* digits, 32 characters, then the case (a case-changed name over 32
* characters falls back to v#/V#).
foreach case in preserve lower upper {
    cio_import_test using "`root'/unicode_headers.csv", kind(delimited) name("CSV Unicode header names `case'") opts(case(`case') encoding(utf8))
}
cio_import_test using "`root'/wide_names.csv", kind(delimited) name("CSV 2,000 columns with 32-character names")
* Display formats also follow native's later sample: groups of 512 lines
* from line 1,026, 2,050, 4,098, ... and a last group that is not full.
foreach file in 10000_1023_h 10000_1024_h 10000_1535_h 10000_1536_h 10000_6000_h 10000_9728_h 5120_5119_h 5121_5120_h 10000_1024_nh 10000_1025_nh 10000_9729_nh {
    cio_import_test using "`root'/window_`file'.csv", kind(delimited) name("CSV format sample window `file'")
}
* Rows wider than 32,767 fields load whole when maxvar allows them (a later
* row wider still adds columns); more columns than maxvar fail r(900).
* set maxvar needs Mata cleared, so the helpers are reloaded around it.
local maxvar = c(maxvar)
local passed = $IO_FORMATS_PASSED
local failed = $IO_FORMATS_FAILED
clear all
set maxvar 33000
do "tests/stata/lib/io_test_helpers.do"
global IO_FORMATS_PASSED `passed'
global IO_FORMATS_FAILED `failed'
mata: _p = st_local("root") + "/wide_32770.csv"; if (fileexists(_p)) unlink(_p); _f = fopen(_p, "w"); fput(_f, invtokens("v" :+ strofreal(1..32770), ",")); for (_r = 1; _r <= 3; _r++) { _t = strofreal((1..(32768 + _r)) :* _r); _t[32769] = "x" + strofreal(_r); fput(_f, invtokens(_t, ",")); }; fclose(_f)
cio_import_test using "`root'/wide_32770.csv", kind(delimited) name("CSV rows of 32,769 to 32,771 fields")
mata: _p = st_local("root") + "/wide_33010.csv"; if (fileexists(_p)) unlink(_p); _f = fopen(_p, "w"); fput(_f, invtokens(strofreal(1..33010), ",")); fclose(_f)
capture noisily import delimited using "`root'/wide_33010.csv", clear
local nr=_rc
capture noisily cimport delimited using "`root'/wide_33010.csv", clear
local cr=_rc
cio_record "CSV more columns than maxvar error" `=cond(`nr'==900 & `cr'==900,0,9)'
cio_import_test using "`root'/wide_33010.csv", kind(delimited) name("CSV colrange() within maxvar of a wider file") opts(colrange(33001:33010))
local passed = $IO_FORMATS_PASSED
local failed = $IO_FORMATS_FAILED
clear all
set maxvar `maxvar'
do "tests/stata/lib/io_test_helpers.do"
global IO_FORMATS_PASSED `passed'
global IO_FORMATS_FAILED `failed'
* numericcols() on a column of text only: the type follows the column's
* string width (1 byte, 2 int, 3 long, 4 float, 5 double, wider byte).
mata: _p = st_local("root") + "/forced_text.csv"; if (fileexists(_p)) unlink(_p); _f = fopen(_p, "w"); fput(_f, "w1,w2,w3,w4,w5,w6,w8,blank,quoted,mixed"); _q = char(34); fput(_f, "a,ab,abc,abcd,abcde,abcdef,abcdefgh,," + _q + "q,r" + _q + ",x"); fput(_f, "b,c,de,fg,hi,jk,lm,," + _q + "s" + _q + ",abcd"); fclose(_f)
mata: mata drop _p _f _q
foreach opt in "numericcols(_all)" "numericcols(1 3 5 7 9)" "numericcols(2 4 6 8 10) bindquotes(strict)" {
    cio_import_test using "`root'/forced_text.csv", kind(delimited) name("CSV text forced numeric `opt'") opts(`opt')
}
di "CSV_OPTIONS_PASSED=$IO_FORMATS_PASSED FAILED=$IO_FORMATS_FAILED"
if $IO_FORMATS_FAILED exit 9
    global CTOOLS_TEST_COMPLETE "asserts"
