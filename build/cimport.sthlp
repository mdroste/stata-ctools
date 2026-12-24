{smcl}
{* *! version 1.7.0 20261216}{...}
{viewerjumpto "Syntax" "cimport##syntax"}{...}
{viewerjumpto "Description" "cimport##description"}{...}
{viewerjumpto "Replacing and recovering data" "cimport##recovery"}{...}
{viewerjumpto "Options for delimited text" "cimport##options"}{...}
{viewerjumpto "Options for Excel" "cimport##exceloptions"}{...}
{viewerjumpto "Parquet" "cimport##parquet"}{...}
{viewerjumpto "Other file formats" "cimport##formats"}{...}
{viewerjumpto "FRED and Haver" "cimport##fred"}{...}
{viewerjumpto "Excel values and dates" "cimport##remarks"}{...}
{viewerjumpto "Examples" "cimport##examples"}{...}
{viewerjumpto "Stored results" "cimport##results"}{...}
{viewerjumpto "Acknowledgments" "cimport##acknowledgments"}{...}
{title:Title}

{phang}
{bf:cimport} {hline 2} C-accelerated text, Excel, Parquet, and statistical file import


{marker syntax}{...}
{title:Syntax}

{pstd}
Some readers clear the data in memory before parsing the file. See
{help cimport##recovery:Replacing and recovering data} for when to use
{opt clear} and {opt snapshot}.

{p 8 17 2}
{cmdab:cimport}
{cmd:delimited}
[{cmd:using}]
{it:filename}
[{cmd:,} {it:options}]

{p 8 17 2}
{cmdab:cimport}
{cmd:delimited}
{it:extvarlist}
{cmd:using}
{it:filename}
[{cmd:,} {it:options}]

{pstd}
As with {cmd:import delimited}, {it:extvarlist} renames the first imported
variables, in order and exactly as typed, after the import; variable names are
still read from the file as usual. Specifying more names than imported
variables is an error.

{synoptset 32 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Main}
{synopt:{opt clear}}required to replace any observations or variables, even if saved{p_end}
{synopt:{opt d:elimiters(chars[, collapse|asstring])}}specify field delimiter; default is automatic detection{p_end}
{synopt:{opt compat(import)}}run Stata's {cmd:import delimited} with its own options and storage rules{p_end}

{syntab:Variable names}
{synopt:{opt varn:ames(rule)}}header row number or {opt nonames}; default is automatic detection{p_end}
{synopt:{opt case(option)}}variable name case; {opt preserve}, {opt lower}, or {opt upper}{p_end}

{syntab:Variable types}
{synopt:{opt asfloat}}use float for noninteger numeric columns{p_end}
{synopt:{opt asdouble}}import noninteger numeric variables as double{p_end}
{synopt:{opt numeric:cols(numlist)}}force specified columns to be numeric; {cmd:_all} selects all columns{p_end}
{synopt:{opt string:cols(numlist)}}force specified columns to be string; {cmd:_all} selects all columns{p_end}
{synopt:{opt favorstrfixed}}prefer fixed-width strings when values fit in 2,045 bytes{p_end}

{syntab:Parsing}
{synopt:{opt bindq:uotes(option)}}quote binding rule; {opt strict}, {opt loose}, or {opt nobind}{p_end}
{synopt:{opt stripq:uotes(default|yes|no)}}control removal of surrounding quotes{p_end}
{synopt:{opt enc:oding(encoding)}}file encoding; default is automatic detection; UTF-8/16/32 and named system encodings{p_end}
{synopt:{opt rowr:ange([start][:end])}}range of rows to import{p_end}
{synopt:{opt colr:ange([start][:end])}}range of columns to import{p_end}
{synopt:{opt emptyl:ines(option)}}empty line handling; {opt skip} or {opt include}{p_end}

{syntab:Number formats}
{synopt:{opt decimals:eparator(char)}}decimal point character; default is period{p_end}
{synopt:{opt groups:eparator(char)}}thousands grouping character; default is none{p_end}
{synopt:{opt parsel:ocale(name)}}locale for numeric parsing{p_end}
{synopt:{opt maxquoted:rows(#)}}limit on lines in a strict quoted field{p_end}

{syntab:Data recovery}
{synopt:{opt snap:shot}}use {help preserve} to restore data after an error or interruption{p_end}
{synopt:{opt fast}}skip data recovery after an error or interruption{p_end}

{syntab:Speed}
{synopt:{opt tempdta}}load strL-heavy data through a temporary .dta file{p_end}

{syntab:Reporting}
{synopt:{opt v:erbose}}display a timing breakdown{p_end}
{synopt:{opt thr:eads(#)}}maximum number of threads to use{p_end}
{synoptline}

{pstd}Import Excel (.xls or .xlsx) file:

{p 8 17 2}
{cmdab:cimport}
{cmd:excel}
[{cmd:using}]
{it:filename}
[{cmd:,} {it:excel_options}]

{p 8 17 2}
{cmdab:cimport}
{cmd:excel}
{it:extvarlist}
{cmd:using}
{it:filename}
[{cmd:,} {it:excel_options}]

{p 8 17 2}
{cmdab:cimport}
{cmd:excel}
[{cmd:using}]
{it:filename}{cmd:,}
{opt desc:ribe}

{pstd}
{it:extvarlist} selects and names columns: {cmd:id=A amount=C} imports columns
A and C as {cmd:id} and {cmd:amount}. Names alone take the imported columns in
order, starting with the first column of the data on the sheet or of
{opt cellrange()}. The list cannot be combined with {opt firstrow} or
{opt case()}.

{synoptset 32 tabbed}{...}
{synopthdr:excel options}
{synoptline}
{syntab:Main}
{synopt:{opt sh:eet(name)}}worksheet name to import{p_end}
{synopt:{opt compat(import)}}use the first tab if {opt sheet()} is omitted. With {opt locale()}, run {cmd:import excel}.{p_end}
{synopt:{opt locale(name)}}select Stata's locale with {opt compat(import)}{p_end}
{synopt:{opt cellr:ange(range)}}cell range to import (e.g., A1:F100){p_end}
{synopt:{opt first:row}}treat first row as variable names{p_end}
{synopt:{opt allstring}[{cmd:(}{it:format}{cmd:)}]}import all columns as string, optionally using a numeric format{p_end}
{synopt:{opt case(option)}}variable name case; {opt preserve}, {opt lower}, or {opt upper}{p_end}
{synopt:{opt clear}}required to replace any observations or variables, even if saved{p_end}
{synopt:{opt v:erbose}}accepted; Excel import displays no timing details{p_end}
{synopt:{opt snap:shot}}use {help preserve} to restore data after an error or interruption{p_end}
{synopt:{opt fast}}skip data recovery after an error or interruption{p_end}
{synoptline}

{pstd}Import or describe a Parquet file (see {help cimport##parquet:Parquet}):

{p 8 17 2}
{cmdab:cimport}
{cmd:parquet}
[{cmd:using}]
{it:filename}
[{cmd:,} {it:parquet_options}]

{p 8 17 2}
{cmdab:cimport}
{cmd:parquet}
{it:columnlist}
{cmd:using}
{it:filename}
[{cmd:,} {it:parquet_options}]

{p 8 17 2}
{cmdab:cimport}
{cmd:parquet}
[{cmd:using}]
{it:filename}{cmd:,}
{opt desc:ribe}

{synoptset 32 tabbed}{...}
{synopthdr:parquet options}
{synoptline}
{synopt:{opt clear}}required to replace data with unsaved changes{p_end}
{synopt:{opt rowr:ange([start][:end])}}row range of data to load{p_end}
{synopt:{opt favormemory}}retain parallel decoding unless combined with {opt compat(import)}{p_end}
{synopt:{opt compat(import)}}with {opt favormemory}, decode one selected column at a time{p_end}
{synopt:{opt snap:shot}}use {help preserve} to restore data after an error or interruption{p_end}
{synopt:{opt fast}}skip data recovery after an error or interruption{p_end}
{synoptline}

{pstd}Import from FRED or Haver Analytics with Stata's own commands (see
{help cimport##fred:FRED and Haver}):

{p 8 17 2}
{cmdab:cimport}
{cmd:fred}|{cmd:haver}|{cmd:haverdirect}
{it:...}


{marker description}{...}
{title:Description}

{pstd}
{cmd:cimport} reads delimited text, Excel (.xls, .xlsx, .xlsm, .xltx), Parquet,
dBase, SAS7BDAT, SAS XPORT5/8, SPSS SAV/ZSAV, and ESRI shapefiles into Stata.
As with {cmd:import excel}, the workbook type is taken from the file's content,
whatever its extension. Text longer than 2,045 bytes is stored as
{cmd:strL}. {cmd:cimport fred}, {cmd:cimport haver} and {cmd:cimport haverdirect}
run Stata's {help import fred} and {help import haver}.

{* ctools-credit:begin (generated by scripts/sync_attribution.py; edit config/attribution.json)}{...}
{pstd}
See {help cimport##acknowledgments:Acknowledgments} for the authors and
versions of {cmd:import delimited}, {cmd:import excel}, and
{cmd:import (other formats)}.
{* ctools-credit:end}{...}

{pstd}
A {it:filename} without an extension gets the usual one: {cmd:.csv} for delimited
text, {cmd:.parquet}, {cmd:.dbf}, {cmd:.sas7bdat}, {cmd:.sav}, {cmd:.xpt} (XPORT5),
{cmd:.v8xpt} (XPORT8), {cmd:.shp}, and for Excel {cmd:.xls} if that file exists and
{cmd:.xlsx} otherwise. A name that starts with {cmd:~} names a file in your home
directory. A delimited or Excel file may also be a URL ({cmd:http://},
{cmd:https://} or {cmd:ftp://}).

{pstd}
The plugin can load at most 2,147,483,647 observations. For delimited
text and Parquet, the limit applies to the observations imported after
{opt rowrange()} (error 920).

{marker recovery}{...}
{title:Replacing and recovering data}

{pstd}
{opt clear} allows the import to replace the data in memory. The rules
below apply when loading data with the compiled readers. {opt describe},
where available, leaves the data in memory alone.

{synoptset 34}{...}
{synopthdr:Format}
{synoptline}
{synopt:Delimited text, Excel}Use {opt clear} if there are any observations
or variables, even if saved. The default restores the original data on
a failed load.{p_end}
{synopt:Parquet}Use {opt clear} if {cmd:c(changed)} is 1. The default
restores the original data on a failed load.{p_end}
{synopt:dBase, SAS, SPSS, XPORT8, shapefile}Use {opt clear} if there are
any observations or variables, even if saved. Add {opt snapshot} to
recover the original data on failure.{p_end}
{synopt:XPORT5}Use {opt clear} if {cmd:c(changed)} is 1. Specify
{opt snapshot} to recover the original data on failure, even when
{opt clear} is unnecessary.{p_end}
{synoptline}

{pstd}
For delimited text, Excel and Parquet, the default usually keeps an
in-memory copy until loading finishes on Stata 16 or later. Earlier
versions use {help preserve}.

{phang}
{opt snapshot} uses {help preserve} to copy the original data before the
import can discard them. Stata may write the copy to disk when it exceeds
{cmd:c(max_preservemem)}. After a successful import, only the imported
data remain in memory. Save the original first if you will need it again.

{phang}
{opt fast} skips recovery and reduces memory use. An error or interruption can
leave an empty or incomplete import. It cannot be combined with {opt snapshot}.

{pstd}
Stata's own recovery rules apply to {help cimport##fred:FRED and Haver},
delimited text with {opt compat(import)} and Excel with both
{opt locale()} and {opt compat(import)}. Use only native options in
these cases. If a required encoding converter is unavailable,
{cmd:cimport} drops {opt snapshot} and {opt fast} and calls
{cmd:import delimited}, which also handles its own recovery.

{marker options}{...}
{title:Options for delimited text}

{dlgtab:Main}

{phang}
{opt clear} is required if the dataset has observations or variables,
even if you just saved it. See
{help cimport##recovery:Replacing and recovering data} for {opt snapshot}
and {opt fast}.

{phang}
{opt delimiters(chars)} specifies the delimiter used in the file. Put the
characters in quotes, as in {cmd:delimiters(";")}. The names {cmd:comma},
{cmd:tab} (or {cmd:\t}), {cmd:space} and {cmd:whitespace} (tab and space) need no
quotes. The default is automatic detection: as in {cmd:import delimited}, the most
frequent of tab, comma, semicolon, colon, and pipe outside quotes in the first 50
nonempty lines, including the variable-names line. In a tie,
a delimiter that had the largest count after an earlier line is used; otherwise,
or if several had, the order is comma, tab, pipe, colon, and semicolon.

{pmore}
With several characters, each character is a delimiter. The suboption
{opt collapse} treats consecutive delimiters as one; {opt asstring} treats the
entire string as one delimiter. These suboptions cannot be combined. For
example, {cmd:delimiters("::", asstring)} splits at a pair of colons.
{opt collapsedelimiters} is accepted and has no effect; use the {opt collapse}
suboption instead.

{dlgtab:Variable names}

{phang}
{opt varnames(rule)} specifies how variable names are determined.
By default, headers are inferred: the first row is a header when one of its
cells can name a variable and the data below that cell are numbers. A marker
such as {cmd:-}, {cmd:(5)} or a date is data, and so is a reserved word.
{opt varnames(1)} explicitly treats the first row as variable names.
{opt varnames(nonames)} treats the first row as data and generates default
variable names (v1, v2, ...). You can also specify {cmd:varnames(}{it:N}{cmd:)}
to use row {it:N} as variable names (e.g., {opt varnames(3)} uses the third row).
As in {cmd:import delimited}, a name keeps the header's Unicode letters,
decimal digits and underscores, drops leading digits and is cut to 32
characters; a header that leaves no valid name gives {cmd:v}{it:#}.

{phang}
{opt case(option)} specifies the case of variable names. Delimited import defaults
to {opt lower}; Excel defaults to {opt preserve}. {opt lower} converts to lowercase.
{opt upper} converts to uppercase. Both also convert Unicode letters. Case is
converted after the name is cut to 32 characters; if the converted name is
longer than 32 characters, the variable is named {cmd:v}{it:#} ({cmd:V}{it:#}
with {opt upper}).

{dlgtab:Variable types}

{pstd}
By default, noninteger numeric columns take the type set by {helpb set type},
which is {cmd:float} unless you change it.

{phang}
{opt asfloat} uses Stata {help data types:float} for noninteger numeric
columns where possible. Integer columns retain their inferred byte, int, or
long storage. Cannot be combined with {opt asdouble}.

{pmore}
A mixed column with integers outside the long range uses double. When the
input extends beyond the initial 513 lines, {cmd:cimport} also uses double
for mixed columns with integers outside -16,777,216 to 16,777,216. This
protects large integers when a fraction appears late, even with {opt asfloat}.

{phang}
{opt asdouble} uses Stata {help data types:double} for noninteger numeric
columns. Integer columns retain their inferred byte, int, or long storage.
Cannot be combined with {opt asfloat}.

{phang}
{opt numericcols(numlist)} forces the specified columns to be imported as
numeric. Column numbers are 1-based. Use {cmd:numericcols(_all)} for all columns,
but not together with {cmd:stringcols(_all)}. Values that cannot be parsed as
numbers become missing. That includes hexadecimal floating-point text such as
{cmd:0x1p3} and numbers with a type suffix such as {cmd:1f}, which
{cmd:import delimited} reads as numbers; without {opt numericcols()},
{cmd:cimport} imports {cmd:0x1p3} as text. As in {cmd:import delimited}, {opt numericcols()} takes
precedence over {opt stringcols()} for a column named in both, and a column
that holds only text gets a type set by its string width: {cmd:byte} for width
1, {cmd:int} for 2, {cmd:long} for 3, {cmd:float} for 4, {cmd:double} for 5,
and {cmd:byte} for anything wider. A column with numbers gets the type its
numbers need.

{phang}
{opt stringcols(numlist)} forces the specified columns to be imported as
string, even if they contain only numeric values. Column numbers are 1-based.
Use {cmd:stringcols(_all)} for all columns.

{phang}
{opt favorstrfixed} uses fixed-width strings whenever the longest value fits
in 2,045 bytes. Without it, columns with highly variable text lengths may use
{cmd:strL} even when their longest value is shorter.

{dlgtab:Parsing}

{marker bindquotes}{...}
{phang}
{opt bindquotes(option)} specifies how quoted fields are handled.
{opt loose} (the default) binds quoted fields within a line, but every newline
ends a row. {opt strict} allows quoted fields to span lines. {opt nobind}
ignores quotes when locating field and row boundaries.

{phang}
{opt stripquotes(default)} removes enclosing quotes when they bind a field.
As in {cmd:import delimited}, only a quote that is the field's first character
opens it, so {cmd: "x"} after a delimiter and a space is read as typed.
{opt stripquotes(yes)} removes all quotation marks; {opt stripquotes(no)} retains them.
Under {cmd:bindquotes(strict)}, a CRLF line ending inside quotes is kept as CR.

{pmore}
For multiline strings, use {help cexport##quoting:quote} when exporting
and {cmd:bindquotes(strict)} when importing. Increase {opt maxquotedrows()}
if a field spans more than 20 lines. {opt strict} cannot join lines that
were written without enclosing quotes.

{pmore}
{cmd:NaN} and {cmd:Infinity}, with that capitalization and an optional sign,
are read as numeric missing values, and {cmd:d} or {cmd:D} is accepted as the
exponent marker ({cmd:1d3} is 1000), as in {cmd:import delimited}; {cmd:nan}
and {cmd:NA} are read as text. Display formats are set from the storage types
needed by a sample of lines, the same sample {cmd:import delimited} uses: the
first 513 lines, blocks of 512 lines beginning at lines 1,026, 2,050, 4,098,
and so on, and the final incomplete block.

{phang}
{opt encoding(encoding)} overrides automatic encoding detection. As in
{cmd:import delimited}, it accepts Java charset names and aliases, in any case:
{cmd:latin1}, {cmd:cyrillic}, {cmd:windows-1251}, {cmd:cp1252}, {cmd:KOI8-U},
{cmd:x-MacCyrillic}, {cmd:IBM037}, {cmd:windows-31j}, {cmd:Shift_JIS},
{cmd:GB18030}, {cmd:UTF-16} and so on. An unknown name is error 198.
{opt charset()} is a synonym for {opt encoding()}.

{pmore}
{cmd:cimport} runs {cmd:import delimited}, before changing the data in memory,
for a charset that has no exact converter on your computer. On Windows these
include {cmd:Big5-HKSCS}, {cmd:x-EUC-TW}, {cmd:x-ISCII91} and {cmd:ISO-2022-JP-2}.

{pmore}
A byte that a single-byte charset does not map is dropped, as in
{cmd:import delimited}. In multibyte charsets, the converter may replace an
invalid sequence that {cmd:import delimited} drops. An invalid UTF-16 surrogate
stops the import with error 459, and the data in memory are kept;
{cmd:import delimited} may drop the delimiter that follows it. In UTF-32 files,
out-of-range words and an incomplete last word are dropped, and an isolated
surrogate becomes {cmd:?}.

{phang}
{opt rowr:ange([start][:end])} specifies a range of rows to import. As in
{cmd:import delimited}, rows are lines of the file: the variable-names line,
blank lines, and lines inside quoted fields all count. Lines end at LF, CRLF,
or a lone CR. Use
{cmd:rowrange(100:200)} to import lines 100 through 200, and
{cmd:rowrange(100:)} or {cmd:rowrange(100)} to import from line 100 to the end.

{phang}
{opt colr:ange([start][:end])} specifies a range of columns to import.
Use {cmd:colrange(2:5)} to import columns 2 through 5, or {cmd:colrange(3:)}
to import from column 3 to the last column. As in {cmd:import delimited},
columns outside the range are ignored: the header is detected and generated
names are numbered within the range, and {opt numericcols()} and
{opt stringcols()} count columns within the range. If the selected columns
exceed {cmd:c(maxvar)}, {cmd:cimport} exits with error 900.

{phang}
{opt emptylines(option)} specifies how empty lines in the file are handled:
{opt skip} (the default) ignores them, and {opt include} imports each one as an
observation with all values missing. As in {cmd:import delimited},
{opt include} acts as {opt skip} under {help version} 16 or earlier.

{pstd}
Automatic delimiter and header detection can differ from {cmd:import delimited}
when a file mixes several potential separators. Header detection reads the first
100 data rows: if text first appears in a column after them, {cmd:cimport} can
take the first line as variable names where {cmd:import delimited} takes it as
data. Specify {opt delimiters()} and {opt varnames()} for an unambiguous
interpretation. To reproduce Stata's detection, rounding, and type promotion,
specify {opt compat(import)}. This runs {cmd:import delimited} and uses its
stored results, recovery behavior and speed. Use only native options with it.

{dlgtab:Number formats}

{phang}
{opt decimalseparator(char)} specifies the character used as the decimal
point in numeric values. The default is period ({cmd:.}). For European-format
files that use comma as the decimal separator, specify {opt decimalseparator(,)}.

{phang}
{opt groupseparator(char)} specifies the character used as a thousands
grouping separator in numeric values. The default is no grouping separator.
For files with numbers like "1,234,567" use {opt groupseparator(,)}, or for
European formats like "1.234.567" use {opt groupseparator(.)}.

{phang}
{opt parselocale(name)} selects a supported numeric locale, for example
{cmd:parselocale(de_DE)}. Explicit decimal/group separator options take precedence.
Use {opt parselocale()} for delimited text; {opt locale()} is not accepted.

{phang}
{opt maxquotedrows(#)} limits the number of file lines that one quoted field
may span with {cmd:bindquotes(strict)}. It accepts an integer or
{cmd:unlimited}. The default is 20; zero, a negative number and {cmd:unlimited}
remove the limit, as in {cmd:import delimited}.
When a field exceeds the limit, {cmd:cimport} exits with error 5101.

{dlgtab:Speed}

{phang}
{opt tempdta} speeds up files whose strL text outweighs their other data, such
as job postings with long descriptions. The imported data are written to a
temporary .dta file in {cmd:c(tmpdir)}, about the size of the imported data,
which is loaded with {help use} and then erased. Because the file may be
written to disk, the option is off by default; repeated imports of large files
add writes to the drive holding {cmd:c(tmpdir)}. Without the option, strL
values are passed to Stata in memory on Stata 16 or later; Stata 14 and 15, and
input that {cmd:cimport} has to rewrite (re-encoded text, for example), use a
short-lived temporary file. The result, including {cmd:c(filename)},
{cmd:c(filedate)} and {cmd:c(changed)}, is the same as without the option. The
option is ignored when the file has no strL column, when the other variables
outweigh the strL text, when a column is named {cmd:_all} or {cmd:_skip}, and
when {opt clear} is not specified and the empty dataset in memory has value
labels, a data label or characteristics.


{dlgtab:Reporting}

{phang}
{opt verbose} displays a timing breakdown after the import.

{phang}
{opt threads(#)} sets the maximum number of threads (1–256).
{cmd:threads(0)}, the default, uses the {help ctools##threads:ctools setting}.


{marker exceloptions}{...}
{title:Options for Excel}

{phang}
{opt sheet(name)} selects a worksheet. By default, the first worksheet is used.
If chart, dialog, or macro tabs precede it, a note identifies the selected
worksheet. With {opt compat(import)} and no {opt sheet()}, the first tab is
used even if it contains no worksheet data. A leading chart then gives an
empty dataset. Specify {opt sheet()} to choose the worksheet explicitly.

{phang}
{opt cellrange(range)} selects a rectangular range, for example {cmd:A1:F100}.
A single cell such as {cmd:B5} sets the upper-left corner and reads through
the worksheet's remaining used range. As with {cmd:import excel}, a range that
extends beyond the worksheet's data area, a corner that is not a cell, or
corners in reverse order is an error. The used range includes cells without a
value (styled blanks, error cells, formulas without a saved result).

{phang}
{opt firstrow} uses the first imported row as variable names. Without it, names
are Excel column letters. As in {cmd:import excel}, a name keeps the Unicode
letters, decimal digits and underscores of the header's first 32 characters
and drops leading digits; a header that leaves no valid name is replaced with
its column letter. A name that {opt case()} makes invalid, such as {cmd:IF} with
{cmd:case(lower)}, is error 198, as in {cmd:import excel}. Header text is retained
as variable labels; a numeric header cell's label is its {cmd:%18.0g} text.
{opt case(preserve)} is the default; {opt case(lower)} and {opt case(upper)}
change variable-name case, including Unicode letters.

{phang}
{opt allstring} imports every column as text ({cmd:all} is enough, as in
{cmd:import excel}). {cmd:allstring(%12.2f)}, for example, converts numeric
cells to strings with that format. As in {cmd:import excel}, the format is used
only when the option name is spelled out in full: {cmd:all(%12.2f)} applies
neither the format nor {opt allstring}. Without a format, a number in a text
column is converted with {cmd:%18.0g}, as in {cmd:import excel}.

{phang}
{opt describe} lists sheet names and used ranges without changing the data.
It cannot be combined with a column list or with options that load data. Empty
worksheets and non-worksheet tabs have no reported range.

{phang}
For {opt clear}, {opt snapshot} and {opt fast}, see
{help cimport##recovery:Replacing and recovering data}.
With {opt locale()} and {opt compat(import)} together, {cmd:cimport} calls
{cmd:import excel} and uses Stata's locale diagnostics and recovery rules.
Otherwise {opt locale()} produces a note. The compiled reader uses the
workbook's code page for .xls files.

{phang}
The compiled reader accepts {opt verbose} and {opt detail} without
changing its output. A successful load always returns {cmd:r(N)} and
{cmd:r(k)}. The reader does not accept {opt threads()} and uses the
{help ctools##threads:ctools thread setting}.

{marker parquet}{...}
{title:Parquet}

{pstd}
{cmd:cimport parquet} reads Apache Parquet files without Java or the Arrow
library. It has the syntax, messages, and stored results of StataNow's
{cmd:import parquet} and creates the same variables, except for some decimals
(see the table below).

{pstd}
{it:columnlist} names the columns to import, exactly as they are named in the
file; an unknown name is noted and skipped, and a name given twice is read
once. Without {opt clear}, the command exits with an error if the data in
memory have changed since they were last saved. {opt describe} lists the
columns and their types and stores the numbers of rows and columns; like
{cmd:import parquet}, it reads the data and reports -1 rows for a file whose
data cannot be read.

{pstd}
{opt rowr:ange(start:end)} loads rows {it:start} to {it:end}. {it:start} may be
{cmd:f} (the first row) and {it:end} may be {cmd:l} (the last row) or omitted;
a negative number counts from the end, so {cmd:rowrange(-10)} loads the last
10 rows.

{pstd}
Column types are converted as {cmd:import parquet} converts them:

{p2colset 9 40 42 2}{...}
{p2col:Parquet type}Stata variable{p_end}
{p2line}
{p2col:boolean}{cmd:byte} 0/1{p_end}
{p2col:int8, uint8}{cmd:byte}, or {cmd:int} when a value in the row range exceeds 100{p_end}
{p2col:int16, uint16}{cmd:int}, or {cmd:long} past 32,740{p_end}
{p2col:int32, uint32}{cmd:long}, or {cmd:double} past 2,147,483,620{p_end}
{p2col:int64, uint64}{cmd:long}; when a value in the row range lies outside
{cmd:long}'s range, {cmd:str16} holding each value's 64 bits in lowercase
hexadecimal{p_end}
{p2col:float, float16}{cmd:float}, or {cmd:double} past {cmd:c(maxfloat)}{p_end}
{p2col:double}{cmd:double}{p_end}
{p2col:date}{cmd:long}, {cmd:%td}{p_end}
{p2col:time}{cmd:double}, milliseconds since midnight (finer units truncated){p_end}
{p2col:timestamp, INT96}{cmd:double}, {cmd:%tc}, milliseconds (finer units
truncated; UTC adjustment is ignored){p_end}
{p2col:decimal}{cmd:str}{it:#} text, {it:#} the precision plus 2, or plus 3 when
the scale equals the precision ({cmd:import parquet} then cuts the last digit of
negative values){p_end}
{p2col:string, JSON}{cmd:str}{it:#}, {it:#} the longest value in the file
(in bytes), or {cmd:strL} past 2,045{p_end}
{p2col:binary, enum, BSON, fixed-length}{cmd:strL}{p_end}
{p2col:Arrow dictionary}{cmd:byte}, {cmd:int} or {cmd:long} codes 0, 1, ...,
labeled with the dictionary's entries{p_end}
{p2line}

{pstd}
A value a type cannot hold is missing. Null values are missing ({cmd:.} or
empty text). Nested columns (structs, lists, maps, repeated fields), null-type
columns and Arrow durations are skipped with a note. Column names become valid
Stata names: characters other than letters, digits and underscores are
removed, leading digits are dropped and names are cut to 32 characters; an
empty name becomes {cmd:v}{it:#}, {it:#} the column's position among the
imported columns counting from 0, and if two names would be the same, every
variable is named that way. A variable whose name differs from its column is
labeled with the column's name.

{pstd}
Data page versions 1 and 2 and the PLAIN, dictionary, RLE, BIT_PACKED,
DELTA_BINARY_PACKED, DELTA_LENGTH_BYTE_ARRAY, DELTA_BYTE_ARRAY and
BYTE_STREAM_SPLIT encodings are read, uncompressed or compressed with Snappy,
Gzip, Brotli, Zstandard, LZ4 or LZ4_RAW. Like {cmd:import parquet},
{cmd:cimport parquet} cannot read LZO. Only selected columns are read.

{pstd}
Use {cmd:favormemory compat(import)} together to decode and load one selected
column at a time. This reduces peak memory on wide inputs and can take
longer. Each selected column still needs room for its selected rows, in
addition to the Stata dataset. {opt favormemory} alone keeps parallel decoding.

{pstd}
By default, a failed Parquet load restores the original data.
See {help cimport##recovery:Replacing and recovering data} for
{opt fast} and {opt snapshot}.


{marker formats}{...}
{title:Other file formats}

{pstd}
{bf:These six readers clear the data in memory before parsing the file.}
A malformed file can therefore leave you with an empty dataset. Use
{opt snapshot} to restore the original on error, including the XPORT8
companion-file error below. See
{help cimport##recovery:Replacing and recovering data} for when you also
need {opt clear}.

{p 8 12 2}
{cmd:cimport} {it:format} {cmd:using} {it:filename}
[{cmd:,} {opt clear} {opt snapshot} {opt fast} {it:format_options}]

{pstd}
The following formats and options are available:

{synoptset 22}{...}
{synopt:{cmd:dbase}}.dbf files with at most 255 fields, {opt case(preserve|lower|upper)}{p_end}
{synopt:{cmd:sas}}.sas7bdat files; {opt bcat(filename)}, {opt encoding(name)}, {opt case()}{p_end}
{synopt:{cmd:spss}}.sav or .zsav files; {opt zsav}, {opt encoding(name)}, {opt case()}{p_end}
{synopt:{cmd:sasxport5}}.xpt files; {opt member(name)}, {opt novallabels}, {opt describe}{p_end}
{synopt:{cmd:sasxport8}}.v8xpt files; {opt vlabfile(filename)}, {opt case()}{p_end}
{synopt:{cmd:shp}}.shp geometry files{p_end}

{pstd}
{cmd:sas} and {cmd:spss} also accept a list of variable names and
{cmd:if} and {cmd:in} before {cmd:using}. As in {cmd:import sas} and
{cmd:import spss}, the names are case sensitive, a hyphen separates names as a
space does ({cmd:a-b} means {cmd:a} and {cmd:b}), and names not in the file
are ignored; if no name matches, the import exits with error 111 ("no matching
names found in data"). The variables and the {cmd:in} range are selected while
the file is read, so only the selection is held in memory; {cmd:if} is applied
afterward to the selected variables. With {cmd:if _n==1 in 5/l}, the first
observation of the selected range is the file's fifth observation.
The other formats in this table import
the whole file. Variable names keep their case by default
({cmd:case(preserve)}), except in XPORT5, which uses lowercase names.

{pstd}
{opt bcat(filename)} supplies a SAS7BCAT catalog containing value labels.
{opt encoding(name)} supplies the source character encoding.
{opt zsav} selects the .zsav extension when the SPSS filename has no extension.

{pstd}
For XPORT5, {opt member(name)} selects a member of the transport file.
{opt describe} lists members and variables without importing; it cannot be
combined with {opt clear} or {opt novallabels}. By default, value labels are
read from {cmd:formats.xpf} in the input directory. {opt novallabels} skips
that companion file.

{pstd}
For XPORT8, {opt vlabfile(filename)} reads a companion transport file first.
If it contains data, the command stops with error 4 and leaves those data in
memory; use {opt snapshot} to retain the original dataset on this error.
As in {cmd:import sasxport8}, numbers keep the units of the file. Stata's XPORT8
exports hold daily dates in milliseconds, so a date {cmd:d} exported from Stata
needs {cmd:replace d = dofc(d)} after the import. Files from SAS hold days and
need no conversion.

{pstd}
For dBase, records marked as deleted are skipped, with a note that counts them;
{cmd:import dbase} loads them.

{pstd}
SAS and SPSS strings longer than 2,045 bytes are stored as {cmd:strL}
with display format {cmd:%9s}. Numeric SPSS Z variables use {cmd:%10.0g}.
A note identifies each affected column.

{pstd}
Shapefile import reads geometry into {cmd:_ID}, {cmd:_X}, {cmd:_Y},
{cmd:rec_header}, and, for shapes that use them, {cmd:_Z} and {cmd:_M}.
The dataset retains shape metadata needed by {help cexport}. Import associated
dBase attributes separately with {cmd:cimport dbase}.

{marker fred}{...}
{title:FRED and Haver}

{pstd}
{cmd:cimport fred}, {cmd:cimport haver} and {cmd:cimport haverdirect} (and
their abbreviations) pass their arguments to Stata's {help import fred},
{help import haver} and {help import haverdirect}, so the results, messages,
stored results and the data left in memory after an error are those of
Stata's commands. Options {opt snapshot} and {opt fast} do not apply.


{marker remarks}{...}
{title:Excel values and dates}

{pstd}
Excel dates are converted from the workbook's 1900 or 1904 date system to
Stata dates. If all date or time formats in a numeric column specify dates
only, the column uses Stata daily dates. If any specifies a time, the column
uses Stata datetime values in milliseconds. All numeric cells in that column,
including cells with General formatting, are converted to the same unit. In
the 1900 system, serial 60 maps to 28 February 1900.

{pstd}
When all numeric cells share a Stata display format, it is retained where
supported: built-in date and time formats map to their Stata formats, and a
custom format maps to {cmd:%td} (a date), {cmd:%tc} (a date with a time, or an
elapsed time such as {cmd:[h]:mm}) or {cmd:%tcHH:MM:SS} (a time of day). Mixed
date formats use {cmd:%td} or {cmd:%tc}, or {cmd:%tcHH:MM:SS} when every date
or time cell is a time; other unsupported numeric formats use {cmd:%10.0g}. A
cell without a style takes the workbook's first cell style. With
{opt allstring}, and in text columns and header labels, date and time cells use
their formatted Stata values, truncated to whole seconds; a value Stata cannot
show as a date (beyond year 9999) reads as Stata displays it.

{pstd}
Boolean cells become 1 or 0, except in date/datetime columns, where they become
missing. Error cells become missing. Formula cells use the results saved in
the workbook; the importer does not recalculate formulas. Unicode text and
cell text longer than 32,766 bytes are retained. A numeric cell whose stored
value is not a number reads as 0, or as the number it begins with, as in
{cmd:import excel}. Values cached inside a chart embedded in an .xls worksheet
are not read as cells. In .xlsx files, a carriage return, or a carriage return
followed by a line feed, is read as a line feed, as in {cmd:import excel}; a
carriage return written as {cmd:_x000D_} or {cmd:&#13;} is kept.

{pstd}
As in {cmd:import excel}, {cmd:cimport} exits with error 603 when a
compressed part of an .xlsx file reports an impossible size. When a part is
larger than half of physical memory, or than {cmd:c(max_memory)} when that is
set, it exits with error 909. In either case, the data in memory are kept.

{marker examples}{...}
{title:Examples}

{pstd}Save any data you want to keep and run the examples in order in an
empty working directory. They replace the data in memory and overwrite
{cmd:auto.csv}, {cmd:auto.tsv}, {cmd:mydata.xlsx} and {cmd:auto.parquet}.{p_end}

{pstd}Create a CSV file to import.{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}
{phang2}{cmd:. export delimited using auto.csv, replace}{p_end}

{pstd}Import the CSV file:{p_end}
{phang2}{cmd:. cimport delimited using auto.csv, clear}{p_end}

{pstd}Import with verbose output and lowercase variable names:{p_end}
{phang2}{cmd:. cimport delimited using auto.csv, clear case(lower) verbose}{p_end}

{pstd}Import only the first 20 lines (the variable names and 19 observations):{p_end}
{phang2}{cmd:. cimport delimited using auto.csv, clear rowrange(1:20)}{p_end}

{pstd}Import only columns 1-3:{p_end}
{phang2}{cmd:. cimport delimited using auto.csv, clear colrange(1:3)}{p_end}

{pstd}Import noninteger numeric columns as doubles:{p_end}
{phang2}{cmd:. cimport delimited using auto.csv, clear asdouble}{p_end}

{pstd}Import column 1 as a string:{p_end}
{phang2}{cmd:. cimport delimited using auto.csv, clear stringcols(1)}{p_end}

{pstd}Create and import a tab-delimited file:{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}
{phang2}{cmd:. export delimited using auto.tsv, delimiter(tab) replace}{p_end}
{phang2}{cmd:. cimport delimited using auto.tsv, clear delimiters(tab)}{p_end}

{pstd}Import with multi-threading:{p_end}
{phang2}{cmd:. cimport delimited using auto.csv, clear threads(4)}{p_end}

{pstd}{ul:Excel import examples}

{pstd}Setup: a workbook with two sheets, made with Stata's {cmd:export excel}:{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}
{phang2}{cmd:. export excel using mydata.xlsx, firstrow(variables) replace}{p_end}
{phang2}{cmd:. export excel make price using mydata.xlsx, sheet("Sheet2") sheetmodify}{p_end}

{pstd}Import an Excel file:{p_end}
{phang2}{cmd:. cimport excel using mydata.xlsx, clear}{p_end}

{pstd}Import a specific sheet:{p_end}
{phang2}{cmd:. cimport excel using mydata.xlsx, clear sheet("Sheet2")}{p_end}

{pstd}Import with first row as variable names:{p_end}
{phang2}{cmd:. cimport excel using mydata.xlsx, clear firstrow}{p_end}

{pstd}Import all columns as string:{p_end}
{phang2}{cmd:. cimport excel using mydata.xlsx, clear allstring}{p_end}

{pstd}{ul:Parquet import examples}

{pstd}Setup: write the auto data as a Parquet file:{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}
{phang2}{cmd:. cexport parquet using auto, replace}{p_end}

{pstd}Describe the columns of a Parquet file:{p_end}
{phang2}{cmd:. cimport parquet using auto, describe}{p_end}

{pstd}Import rows 64 through 74 of columns make and price:{p_end}
{phang2}{cmd:. cimport parquet make price using auto, rowrange(64:74) clear}{p_end}

{pstd}{ul:Protect the original data during a dBase import}{p_end}

{pstd}Run this block together. Create a temporary dBase file from the
auto data. If the import fails, {opt snapshot} restores the full dataset.
On success, only the two imported variables remain.{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}
{phang2}{cmd:. tempfile cars}{p_end}
{phang2}{cmd:. cexport dbase make price using "`cars'"}{p_end}
{phang2}{cmd:. cimport dbase using "`cars'", clear snapshot}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:cimport delimited} stores the following in {cmd:r()}:

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Scalars}{p_end}
{synopt:{cmd:r(N)}}number of observations imported{p_end}
{synopt:{cmd:r(k)}}number of variables created{p_end}
{synopt:{cmd:r(time)}}elapsed time in seconds{p_end}

{p2col 5 20 24 2: Macros}{p_end}
{synopt:{cmd:r(filename)}}name of the imported file, with its extension, or the URL{p_end}
{synopt:{cmd:r(encoding)}}source encoding selected or supplied{p_end}
{synopt:{cmd:r(delimiters)}}field delimiters used; tabs reported as {cmd:\t}{p_end}


{pstd}
Excel and the other file formats return {cmd:r(N)}, {cmd:r(k)}, {cmd:r(width)}
(bytes per observation), {cmd:r(changed)}, {cmd:r(filename)}, and, for a file
with a data label, {cmd:r(datalabel)}. They do not return {cmd:r(time)}.

{pstd}
{cmd:cimport parquet} returns {cmd:r(N)} and {cmd:r(k)}, and
{cmd:cimport parquet, describe} returns {cmd:r(N_rows)} and
{cmd:r(n_columns)}, as {cmd:import parquet} does. {cmd:cimport fred} and
{cmd:cimport haver} return what Stata's commands return.

{pstd}
{cmd:cimport excel, describe} returns {cmd:r(N_worksheet)} and the macros
{cmd:r(filename)}, {cmd:r(worksheet_1)}, {cmd:r(range_1)}, and corresponding names
and ranges for subsequent tabs. XPORT5 {opt describe} returns {cmd:r(N)}, {cmd:r(k)}, and
{cmd:r(size)} for the last member listed; without {opt member()}, it also returns
{cmd:r(n_members)} and {cmd:r(members)}.

{title:Author}

{pstd}
Michael Droste{break}
{browse "https://github.com/mdroste/stata-ctools":github.com/mdroste/stata-ctools}


{* ctools-attribution:begin (generated by scripts/sync_attribution.py; edit config/attribution.json)}{...}
{marker acknowledgments}{...}
{title:Acknowledgments}

{pstd}
{cmd:cimport} reimplements Stata's official {cmd:import} commands:
{cmd:import delimited}, {cmd:import excel}, {cmd:import parquet},
{cmd:import dbase}, {cmd:import sas}, {cmd:import spss},
{cmd:import sasxport5}, {cmd:import sasxport8}, and {cmd:import shp}.

{pstd}
{cmd:cimport} is pinned to these versions:

{p2colset 9 27 29 2}{...}
{p2col:Command}{cmd:import delimited} (official Stata){p_end}
{p2col:Authors}StataCorp LLC{p_end}
{p2col:Version}{cmd:import_delimited.ado} 1.3.5{p_end}
{p2col:Date}April 18, 2022{p_end}
{p2col:Header line}{cmd:*! version 1.3.5  18apr2022}{p_end}
{p2col:Shipped with}StataNow 19.5 (revision 14 Oct 2026){p_end}
{p2colreset}{...}

{p2colset 9 27 29 2}{...}
{p2col:Command}{cmd:import excel} (official Stata){p_end}
{p2col:Authors}StataCorp LLC{p_end}
{p2col:Version}{cmd:import_excel.ado} 1.0.15{p_end}
{p2col:Date}September 20, 2019{p_end}
{p2col:Header line}{cmd:*! version 1.0.15  20sep2019}{p_end}
{p2col:Shipped with}StataNow 19.5 (revision 14 Oct 2026){p_end}
{p2colreset}{...}

{p2colset 9 27 29 2}{...}
{p2col:Commands}Other official {cmd:import} commands{p_end}
{p2col:Authors}StataCorp LLC{p_end}
{p2col:Versions}import.ado 1.1.5 (14oct2025); import_parquet.ado 1.0.0
(14oct2025); import_dbase.ado 1.0.7 (01sep2019); import_sas.ado 1.0.5
(01sep2019); import_spss.ado 1.0.4 (01sep2019); import_sasxport8.ado 1.0.4
(01sep2019); import_shp.ado 1.0.8 (01jan2019){p_end}
{p2col:Shipped with}StataNow 19.5 (revision 14 Oct 2026){p_end}
{p2colreset}{...}

{pstd}
Use {cmd:which} to check the installed versions of the original ado-files.
{help ctools##acknowledgments:help ctools} lists the reference versions for
the package.

{pstd}
Please report bugs and questions about {cmd:cimport} at
{browse "https://github.com/mdroste/stata-ctools/issues":github.com/mdroste/stata-ctools/issues}.
StataCorp does not support {cmd:cimport}. Undocumented differences between
{cmd:cimport} and the original commands are bugs in {cmd:cimport}.
{* ctools-attribution:end}{...}


{title:Also see}

{psee}
Manual: {bf:[D] import delimited}, {bf:[D] import excel}, {bf:[D] import parquet}

{psee}
Online: {help import delimited}, {help import excel}, {help import parquet}, {help insheet}, {help cexport}, {help ctools}
{p_end}
