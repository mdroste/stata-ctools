{smcl}
{* *! version 1.5.3 20261203}{...}
{viewerjumpto "Syntax" "cexport##syntax"}{...}
{viewerjumpto "Description" "cexport##description"}{...}
{viewerjumpto "Options for delimited" "cexport##options"}{...}
{viewerjumpto "Options for excel" "cexport##exceloptions"}{...}
{viewerjumpto "Options for parquet" "cexport##parquetoptions"}{...}
{viewerjumpto "Other file formats" "cexport##formats"}{...}
{viewerjumpto "Remarks" "cexport##remarks"}{...}
{viewerjumpto "Examples" "cexport##examples"}{...}
{viewerjumpto "Stored results" "cexport##results"}{...}
{viewerjumpto "Acknowledgments" "cexport##acknowledgments"}{...}
{title:Title}

{phang}
{bf:cexport} {hline 2} C-accelerated text, Excel, Parquet, and statistical file export


{marker syntax}{...}
{title:Syntax}

{pstd}Export to delimited text file (CSV, TSV, etc.):

{p 8 17 2}
{cmdab:cexport}
{cmd:delimited}
[{varlist}]
{cmd:using}
{it:filename}
{ifin}
[{cmd:,} {it:options}]

{pstd}Export to Excel (.xls or .xlsx) file:

{p 8 17 2}
{cmdab:cexport}
{cmd:excel}
[{varlist}]
{cmd:using}
{it:filename}
{ifin}
[{cmd:,} {it:excel_options}]

{pstd}Export to an Apache Parquet (.parquet) file:

{p 8 17 2}
{cmdab:cexport}
{cmd:parquet}
[{varlist}]
{cmd:using}
{it:filename}
{ifin}
[{cmd:,} {it:parquet_options}]

{synoptset 24 tabbed}{...}
{synopthdr:delimited options}
{synoptline}
{syntab:Main}
{synopt:{opt d:elimiter(char)}}field delimiter; default is comma{p_end}
{synopt:{opt replace}}overwrite existing file{p_end}

{syntab:Formatting}
{synopt:{opt novar:names}}do not write variable names as header row{p_end}
{synopt:{opt q:uote}}quote all string fields{p_end}
{synopt:{opt noquoteif}}do not automatically quote strings containing delimiters{p_end}
{synopt:{opt nolabel}}export values instead of value labels{p_end}
{synopt:{opt datafmt}}export numeric variables using their display formats{p_end}
{synopt:{opt datestring(fmt)}}custom format for date/time variables{p_end}

{syntab:Reporting}
{synopt:{opt verbose}}display progress and elapsed times{p_end}
{synopt:{opt thr:eads(#)}}maximum number of threads to use{p_end}

{syntab:I/O options}
{synopt:{opt mmap}}format output directly in memory mapped to the file{p_end}
{synopt:{opt nofsync}}accepted for compatibility; has no effect{p_end}
{synopt:{opt direct}}request write-through I/O on Windows{p_end}
{synopt:{opt prefault}}prepare mapped memory before writing{p_end}
{synopt:{opt crlf}}use Windows-style CRLF line endings{p_end}
{synopt:{opt noparallel}}disable parallel I/O{p_end}
{synoptline}

{synoptset 24 tabbed}{...}
{synopthdr:excel options}
{synoptline}
{syntab:Main}
{synopt:{opt sh:eet(name[, modify|replace])}}worksheet name and update mode; default is "Sheet1"{p_end}
{synopt:{opt cell(start)}}starting cell for export; default is "A1"{p_end}
{synopt:{opt replace}}overwrite existing file{p_end}

{syntab:Formatting}
{synopt:{opt firstrow(variables|varlabels)}}write column headers; default writes data in the first row{p_end}
{synopt:{opt nolabel}}export values instead of value labels{p_end}
{synopt:{opt datafmt}}export date/time variables using their display formats{p_end}
{synopt:{opt date:string(fmt)}}custom format for date/time variables{p_end}
{synopt:{opt miss:ing(string)}}replacement value for missing data; default is empty cell{p_end}
{synopt:{opt keepcellfmt}}retain existing cell formats when modifying a worksheet{p_end}

{syntab:Reporting}
{synopt:{opt verbose}}display progress information{p_end}
{synopt:{opt threads(#)}}maximum number of threads to use{p_end}
{synoptline}

{synoptset 24 tabbed}{...}
{synopthdr:parquet options}
{synoptline}
{syntab:Main}
{synopt:{opt replace}}overwrite existing file{p_end}
{synopt:{opt comp:ression(codec)}}{cmd:snappy} (the default), {cmd:gzip} or {cmd:uncompressed}{p_end}
{synopt:{opt rowg:roupsize(#)}}rows per row group; default is 1,048,576{p_end}

{syntab:Stata metadata}
{synopt:{opt nolabel}}do not write value labels into the file's metadata{p_end}
{synopt:{opt nometa:data}}write no Stata metadata (labels, formats, types){p_end}

{syntab:Reporting}
{synopt:{opt verbose}}display a timing breakdown after the export{p_end}
{synopt:{opt thr:eads(#)}}maximum number of threads to use{p_end}
{synoptline}


{marker description}{...}
{title:Description}

{pstd}
{cmd:cexport} writes delimited text, Excel (.xls and .xlsx), Apache Parquet,
dBase, SAS7BDAT, SAS XPORT5/8, SPSS SAV, and ESRI shapefiles. Stata has no
{cmd:export parquet}; {cmd:cexport parquet} writes files that
{help cimport:cimport parquet}, {cmd:import parquet}, {help csql}, Apache Arrow
(pandas, Polars, R's arrow) and DuckDB read. As with {cmd:export excel}, an
Excel file name without an extension gets .xlsx, a name ending in .xls gets a
binary workbook, and any other name, such as .xlsm or .xltx, is kept and gets
an .xlsx workbook. Unless a variable list or {cmd:if}/{cmd:in} is
specified, all variables and observations are exported. Shapefile export
requires the variables and dataset characteristics described below.

{* ctools-credit:begin (generated by scripts/sync_attribution.py; edit config/attribution.json)}{...}
{pstd}
See {help cexport##acknowledgments:Acknowledgments} for the authors and
versions of {cmd:export delimited}, {cmd:export excel}, and
{cmd:export (other formats)}.
{* ctools-credit:end}{...}

{marker options}{...}
{title:Options for delimited}

{dlgtab:Main}

{phang}
{opt delimiter(char)} specifies the delimiter to use between fields. The
default is comma ({cmd:,}). Use {cmd:delimiter(tab)} or {cmd:delimiter(\t)}
for tab-delimited output.

{phang}
{opt replace} specifies that {it:filename} be replaced if it already exists.

{dlgtab:Formatting}

{phang}
{opt novarnames} specifies that variable names should not be written as the
first row of the file.

{phang}
{opt quote} specifies that all string fields should be enclosed in double
quotes, regardless of content.

{phang}
{opt noquoteif} specifies that strings should never be quoted, even if they
contain the delimiter character.

{phang}
{opt nolabel} specifies that numeric values should be exported as raw values
instead of their value labels.

{phang}
{opt datafmt} writes numeric and date/time values using their Stata display
formats. Without it, delimited export writes numeric values without applying
display formats. As with {cmd:export delimited}, a comma format such as
{cmd:%12.0gc} is written without thousands separators, and a decimal-comma
format such as {cmd:%9,2f} is written with a decimal point.


{phang}
{opt datestring(fmt)} specifies a custom format to use for all date/time
variables. This overrides the variables' display formats. Common formats
include:

{p 12 16 2}{cmd:datestring("%tdCCYY-NN-DD")} for ISO 8601 dates (2024-01-15){p_end}
{p 12 16 2}{cmd:datestring("%tdNN/DD/CCYY")} for US format (01/15/2024){p_end}
{p 12 16 2}{cmd:datestring("%tdDD-Mon-CCYY")} for European format (15-Jan-2024){p_end}
{p 12 16 2}{cmd:datestring("%tcCCYY-NN-DD!THH:MM:SS")} for ISO 8601 datetime{p_end}

{dlgtab:Reporting}

{phang}
{opt verbose} displays progress and elapsed times.

{phang}
{opt threads(#)} sets the maximum number of threads (1–256).
{cmd:threads(0)}, the default, uses the {help ctools##threads:ctools setting}.

{dlgtab:I/O options}

{phang}
{opt mmap} formats output directly in memory mapped to the destination file,
avoiding an intermediate copy.

{phang}
{opt nofsync} is accepted for compatibility and has no effect. {cmd:cexport}
returns once the operating system has the output and does not wait for it to
be written to disk, so a power failure immediately after an export can leave
the file incomplete.

{phang}
On Windows, {opt direct} requests that writes reach disk through the operating
system's cache. Windows may ignore the request. The option has no effect on
other platforms.

{phang}
{opt prefault} prepares the memory used by {opt mmap} before writing begins,
reducing delays while the file is written.

{phang}
{opt crlf} uses Windows-style CRLF ({cmd:\r\n}) line endings instead of the
default Unix-style LF ({cmd:\n}).

{phang}
{opt noparallel} disables parallel I/O.


{marker exceloptions}{...}
{title:Options for excel}

{dlgtab:Main}

{phang}
{opt sheet(name)} specifies the worksheet name. The default is "Sheet1".
As in Excel, the name is limited to 31 characters, may not contain
{cmd::} {cmd:\} {cmd:/} {cmd:?} {cmd:*} {cmd:[} or {cmd:]}, and may not begin or end with
an apostrophe; as with {cmd:export excel}, {cmd:cexport} exits with error 9901
for any other name. If the file exists and is not a workbook, {opt sheet()}
exits with error 603. With an existing workbook, {cmd:sheet(name, modify)}
writes into that worksheet while retaining cells outside the exported
rectangle. {cmd:sheet(name, replace)} replaces the entire
worksheet and retains other sheets; if both are given, the first applies.
The top-level options {opt sheetmodify} and {opt sheetreplace} select the same
modes, take precedence over a mode in {opt sheet()}, and may not be combined
with each other. Without {opt sheet()}, a mode applies to the first worksheet.
Neither mode may be combined with {opt replace}, which replaces the entire
workbook.

{phang}
{opt cell(start)} specifies the starting cell for the data export. The default
is "A1". For example, {cmd:cell(B5)} starts the export at column B, row 5.

{phang}
{opt replace} specifies that {it:filename} be replaced if it already exists.

{dlgtab:Formatting}

{phang}
By default, Excel export writes data starting in the first row.
{cmd:firstrow(variables)} writes variable names as column headers.
{cmd:firstrow(varlabels)} writes variable labels, falling back to names.
{cmd:firstrow(nonames)} omits column headers.

{phang}
{opt nolabel} specifies that numeric values should be exported as raw values
instead of their value labels.

{phang}
{opt missing(string)} specifies a string value to use for missing data.
By default, missing values are exported as empty cells. For example,
{cmd:missing("NA")} exports all missing values as "NA", and {cmd:missing(".")}
exports them as periods. As with {cmd:export excel}, the string holds at most
16 bytes, and it is written as a number when it is a decimal number
({cmd:missing("99")}), otherwise as text.

{pstd}
Text is written as {cmd:export excel} writes it. Carriage returns are written
as is; Excel and {cmd:import excel} read a carriage return, or a carriage
return followed by a line feed, as a line feed. Other control characters are
written as {cmd:_x}{it:HHHH}{cmd:_} escapes.

{phang}
{opt keepcellfmt} keeps the existing formats of cells overwritten by
{cmd:sheet(name, modify)}. As with {cmd:export excel}, variables with {cmd:%t}
formats still receive their formats, and other numbers receive no number
format, also in a new workbook. Without {opt keepcellfmt}, overwritten cells
receive the export's formats. With {opt replace}, the whole workbook is
replaced, including its formats and other worksheets, as with
{cmd:export excel}; use {cmd:sheet(name, modify)} to keep an existing layout.

{phang}
{opt datafmt} writes date/time variables as strings in their Stata display
formats. {opt datestring(fmt)} supplies a common date/time format instead.
These options do not format ordinary numeric variables for Excel.
Without them, dates are converted to Excel date values and assigned date
formats; see {help cexport##remarks:Remarks}.

{phang}
{opt locale(name)} is accepted and has no effect; {cmd:cexport} writes text as
Unicode (UTF-8 in .xlsx files, UTF-16 in .xls files).


{dlgtab:Reporting}

{phang}
{opt verbose} displays detailed progress information.


{phang}
{opt threads(#)} sets the maximum number of threads (1–256).
{cmd:threads(0)}, the default, uses the {help ctools##threads:ctools setting}.

{marker parquetoptions}{...}
{title:Options for parquet}

{phang}
{opt replace} permits {cmd:cexport parquet} to overwrite an existing file.
A file name without an extension gets {cmd:.parquet}.

{phang}
{opt compression(codec)} sets how the pages are compressed: {cmd:snappy} (the
default, as in Arrow and DuckDB), {cmd:gzip} (smaller files, several times
slower to write) or {cmd:uncompressed} (also {cmd:none}). Zstandard, LZ4 and
Brotli files can be written with {help csql}'s {opt saving()}; {cmd:cimport parquet}
reads all of them.

{phang}
{opt rowgroupsize(#)} sets the number of rows in each row group, the unit
that readers such as Arrow and DuckDB read in parallel and skip with the
column statistics; the default is 1,048,576 rows, as in Arrow.

{phang}
{opt nolabel} leaves the value labels out of the file's Stata metadata.
Values are always written as numbers.

{phang}
{opt nometadata} writes no Stata metadata into the file (see Remarks).

{phang}
{opt verbose} displays a timing breakdown after the export.

{phang}
{opt threads(#)} sets the most threads the export uses.
The default follows the {help ctools##threads:ctools thread setting}.

{pstd}
{it:Types.} Variables are written as Parquet columns of these types:
{cmd:byte} as INT8, {cmd:int} as INT16, {cmd:long} as INT32, {cmd:float} as
FLOAT, {cmd:double} as DOUBLE, {cmd:str}{it:#} and {cmd:strL} as UTF-8
STRING. A variable with a {cmd:%td} format is written as DATE (whole days, as
{cmd:%td} displays them) and a {cmd:double} with a {cmd:%tc} format as a
TIMESTAMP in milliseconds, not adjusted to UTC (rounded to the nearest
millisecond). Other dates ({cmd:%tC}, {cmd:%tm}, {cmd:%tq}, ...) are written
as their numeric values with their format in the metadata.

{pstd}
{it:Missing values.} Numeric missing values, including the extended missing
values {cmd:.a} to {cmd:.z}, are written as nulls; Parquet has a single null.
Strings are never null: an empty string is written as an empty string.

{pstd}
{it:Encoding.} Every column chunk is split into pages of about 1 MiB, which are
encoded and compressed in parallel; text columns whose values repeat are
dictionary-encoded. Each column chunk carries its minimum, maximum and null
count. The file does not depend on the number of threads.

{marker formats}{...}
{title:Other file formats}

{p 8 12 2}
{cmd:cexport} {it:format} [{varlist}] {ifin} {cmd:using} {it:filename}
[{cmd:,} {opt replace} {it:format_options}]

{synoptset 22}{...}
{synopt:{cmd:dbase}}.dbf files; {opt version(3)}, {opt datafmt}, {opt origdbfdate}{p_end}
{synopt:{cmd:sas}}.sas7bdat files{p_end}
{synopt:{cmd:spss}}.sav files; {opt novallabels}{p_end}
{synopt:{cmd:sasxport5}}.xpt files; {opt rename}, {opt val:labfile(xpf|sascode|both|none)}{p_end}
{synopt:{cmd:sasxport8}}.v8xpt files; {opt vallabfile}{p_end}

{pstd}
{opt novallabels} omits SPSS value labels. XPORT5 uses {cmd:vallabfile(xpf)} by
default, writing labels to {cmd:formats.xpf} in the destination directory.
{cmd:sascode} writes a .sas program, {cmd:both} writes both files, and
{cmd:none} writes neither. XPORT8 {opt vallabfile} writes a .sas label program.

{pstd}
As with {cmd:export sasxport5}, XPORT5 names are upper case and at most eight
bytes, and only value labels that variables use are written. A variable name
that collides takes a numeric suffix ({cmd:ABCDEFG2}); a value-label name drops
trailing digits ({cmd:lab1} is written as {cmd:LAB}), one that collides takes
letters counting with A-J as digits ({cmd:a2} and {cmd:a3} are {cmd:A} and
{cmd:AA}), and a SAS format name such as {cmd:date} becomes {cmd:USER}. Any
other name change requires {opt rename}. Without it, {cmd:cexport} lists the
suggested names, variables first, and exits with error 110; with it, the names
are changed and listed.

{pstd}
dBase export defaults to version IV; {cmd:version(3)} selects version III.
{opt datafmt} applies numeric display formats. {opt origdbfdate} uses the date
retained in dataset characteristics by a prior dBase import.

{pstd}
As with {cmd:export spss} and {cmd:export sasxport8}, SPSS and XPORT8 exports
write {cmd:%tC} values with {cmd:cofC()}, and write monthly, quarterly, weekly
and half-yearly dates as the first day of the period with the matching SPSS or
SAS date format. SAS ({cmd:.sas7bdat}) exports also write {cmd:%tC} values
with {cmd:cofC()}, since SAS datetimes have no leap seconds; their other
period dates keep Stata's units. Business-calendar ({cmd:%tb}) values are
written as numbers. Each converted date variable needs one temporary variable, which counts toward
the {help maxvar} limit.

{pstd}
XPORT5 names the member after the file name, up to its first period and eight
bytes, as {cmd:export sasxport5} does; XPORT8 names it {cmd:DATASET}.
SPSS numeric formats are set from the display format: the width is the display
width plus 3, comma formats become COMMA, and {cmd:%e} formats become E. dBase
export allows 255 variables and an observation width ({cmd:c(width)}) of 4,000
bytes.

{p 8 12 2}
{cmd:cexport shp using} {it:filename}
[{cmd:,} {opt replace} {opt shx} {opt id(varname)}]

{pstd}
Shapefile export requires the geometry variables and dataset characteristics
from a shapefile import: {cmd:_ID}, {cmd:_X}, {cmd:_Y}, {cmd:rec_header}, and
{cmd:_Z}/{cmd:_M} where used by the shape type. {opt id()} names an alternative
numeric identifier. {opt shx} also writes the .shx index. This syntax exports
the whole geometry dataset and does not accept a variable list or {cmd:if}/{cmd:in}.

{marker remarks}{...}
{title:Remarks}

{pstd}
Delimited, Excel and Parquet exports first write a temporary file. The
destination file is created or replaced only after the export succeeds. Without {opt replace}
or a sheet-update option, an existing destination is an error.

{pstd}
New Excel workbooks use the 1900 date system. Daily dates retain their calendar
date; datetimes retain fractional days, including milliseconds. {cmd:%tC}
values are converted with {cmd:cofC()} because Excel has no leap-second
representation. Other Stata period dates use the first day of the period;
{cmd:%tb} dates are converted through their business calendar, and {cmd:%tg}
values are written as numbers. As with {cmd:export excel}, {cmd:cexport} exits
with error 2000 when the dataset is empty.

{pstd}
Excel cell formats follow {cmd:export excel}: dates receive {cmd:m/d/yy},
datetimes {cmd:m/d/yy h:mm}, and {cmd:%tc} formats that begin with an hour,
minute or am/pm code {cmd:h:mm:ss AM/PM}. Numbers receive {cmd:0.00} for
{cmd:%}{it:w}{cmd:.2f}, {cmd:#,##0.00} for {cmd:%}{it:w}{cmd:.2fc}, {cmd:#,##0}
for any {cmd:%gc} format, {cmd:0.00E+00} for {cmd:%}{it:w}{cmd:.2e}, and {cmd:0}
otherwise, so {cmd:%9.0g} shows 1234.57 as 1235; the values are written in
full. Text is General. Blank missing cells keep their column's format; with a
numeric {opt missing()}, only {cmd:%t} columns do. A {cmd:%tc} format that shows
seconds with {cmd:s} ({cmd:%tcHH:MM:SS.sss}, for example) is written with
{cmd:yyyy-mm-dd hh:mm:ss.000} in .xlsx and {cmd:m/d/yy h:mm} in .xls;
{cmd:export excel} writes empty text. An Excel cell holds at most 32,767
characters, so with longer strL text, {cmd:cexport} exits with error 109;
{cmd:export excel} truncates it.

{pstd}
With {opt replace}, a destination that is a symbolic link is replaced by a
regular file and its target is left unchanged; {cmd:sheet(name, modify)} writes
through the link to its target. A write-protected destination is not replaced.

{pstd}
Parquet files carry the Stata metadata that a column type cannot hold in the
file's key-value metadata, under the keys {cmd:parqit.schema} (each variable's
storage type, display format, variable label and value label name, and the
sort order), {cmd:parqit.vallabs} (the value labels the variables use) and
{cmd:parqit.dtalabel} (the data label), the layout the {cmd:parqit} package
uses. {help csql} restores the labels and formats from them; other readers
ignore them. Characteristics and notes are not written.

{pstd}
dBase numeric fields use widths of 3, 5, and 10 for {cmd:byte}, {cmd:int}, and
{cmd:long}, widened by one when a negative value needs it. Other numeric
variables use 20 columns with {cmd:%20.0g} formatting unless {opt datafmt}
is specified.

{marker examples}{...}
{title:Examples}

{pstd}Setup:{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}

{pstd}{ul:Delimited export examples}

{pstd}Export all variables to a CSV file:{p_end}
{phang2}{cmd:. cexport delimited using auto.csv, replace}{p_end}

{pstd}Export selected variables:{p_end}
{phang2}{cmd:. cexport delimited make price mpg using auto_subset.csv, replace}{p_end}

{pstd}Export to tab-delimited file:{p_end}
{phang2}{cmd:. cexport delimited using auto.tsv, delimiter(tab) replace}{p_end}

{pstd}Export without header row:{p_end}
{phang2}{cmd:. cexport delimited using auto_noheader.csv, novarnames replace}{p_end}

{pstd}Export with verbose output:{p_end}
{phang2}{cmd:. cexport delimited using auto.csv, replace verbose}{p_end}

{pstd}Export subset of observations:{p_end}
{phang2}{cmd:. cexport delimited using foreign_cars.csv if foreign == 1, replace}{p_end}

{pstd}Export with date formatting (using variable display formats):{p_end}
{phang2}{cmd:. cexport delimited using auto.csv, datafmt replace}{p_end}

{pstd}{ul:Excel export examples}

{pstd}Export all variables to an Excel file:{p_end}
{phang2}{cmd:. cexport excel using auto.xlsx, replace}{p_end}

{pstd}Export with custom sheet name:{p_end}
{phang2}{cmd:. cexport excel using auto.xlsx, sheet("AutoData") replace}{p_end}

{pstd}Export variable names in the first row:{p_end}
{phang2}{cmd:. cexport excel using auto.xlsx, firstrow(variables) replace}{p_end}

{pstd}Update cells in an existing worksheet:{p_end}
{phang2}{cmd:. cexport excel price mpg using auto.xlsx, sheet("Sheet1", modify) cell(B2) keepcellfmt}{p_end}

{pstd}Export selected variables:{p_end}
{phang2}{cmd:. cexport excel make price mpg weight using auto_subset.xlsx, replace}{p_end}

{pstd}Export subset of observations:{p_end}
{phang2}{cmd:. cexport excel using domestic.xlsx if foreign == 0, replace}{p_end}

{pstd}Export starting at cell B5:{p_end}
{phang2}{cmd:. cexport excel using auto.xlsx, cell(B5) replace}{p_end}

{pstd}Export with custom missing value:{p_end}
{phang2}{cmd:. cexport excel using auto.xlsx, missing("NA") replace}{p_end}

{pstd}{ul:Parquet export examples}

{pstd}Export all variables to a Parquet file, and read it back:{p_end}
{phang2}{cmd:. cexport parquet using auto.parquet, replace}{p_end}
{phang2}{cmd:. cimport parquet using auto.parquet, clear}{p_end}

{pstd}Export selected variables and observations with Gzip compression:{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}
{phang2}{cmd:. cexport parquet make price mpg using foreign.parquet if foreign == 1, compression(gzip) replace}{p_end}

{pstd}Query the file with SQL, with its labels restored:{p_end}
{phang2}{cmd:. csql, query("SELECT rep78, avg(price) AS price FROM 'auto.parquet' GROUP BY rep78 ORDER BY rep78") clear}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:cexport delimited} and {cmd:cexport excel} store the following in {cmd:r()}:

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Scalars}{p_end}
{synopt:{cmd:r(N)}}number of observations exported{p_end}
{synopt:{cmd:r(k)}}number of variables exported{p_end}
{synopt:{cmd:r(time)}}elapsed time in seconds{p_end}

{p2col 5 20 24 2: Macros}{p_end}
{synopt:{cmd:r(filename)}}name of the output file{p_end}


{pstd}
Parquet, other statistical and dBase exports return {cmd:r(N)}, {cmd:r(k)}, and
{cmd:r(filename)}. Shapefile export returns {cmd:r(filename)} only.

{title:Author}

{pstd}
Michael Droste{break}
{browse "https://github.com/mdroste/stata-ctools":github.com/mdroste/stata-ctools}


{* ctools-attribution:begin (generated by scripts/sync_attribution.py; edit config/attribution.json)}{...}
{marker acknowledgments}{...}
{title:Acknowledgments}

{pstd}
{cmd:cexport} reimplements Stata's official {cmd:export} commands:
{cmd:export delimited}, {cmd:export excel}, {cmd:export dbase},
{cmd:export spss}, {cmd:export sasxport5}, {cmd:export sasxport8}, and
{cmd:export shp}.

{pstd}
{cmd:cexport} is pinned to these versions:

{p2colset 9 27 29 2}{...}
{p2col:Command}{cmd:export delimited} (official Stata){p_end}
{p2col:Authors}StataCorp LLC{p_end}
{p2col:Version}{cmd:export_delimited.ado} 1.0.9{p_end}
{p2col:Date}June 13, 2020{p_end}
{p2col:Header line}{cmd:*! version 1.0.9  13jun2020}{p_end}
{p2col:Shipped with}StataNow 19.5 (revision 14 Oct 2026){p_end}
{p2colreset}{...}

{p2colset 9 27 29 2}{...}
{p2col:Command}{cmd:export excel} (official Stata){p_end}
{p2col:Authors}StataCorp LLC{p_end}
{p2col:Version}{cmd:export_excel.ado} 1.1.1{p_end}
{p2col:Date}July 30, 2018{p_end}
{p2col:Header line}{cmd:*! version 1.1.1  30jul2018}{p_end}
{p2col:Shipped with}StataNow 19.5 (revision 14 Oct 2026){p_end}
{p2colreset}{...}

{p2colset 9 27 29 2}{...}
{p2col:Commands}Other official {cmd:export} commands{p_end}
{p2col:Authors}StataCorp LLC{p_end}
{p2col:Versions}export.ado 1.0.13 (11jul2022); export_dbase.ado 1.0.9
(02jul2022); export_spss.ado 1.0.1 (05sep2022); export_sasxport8.ado 1.0.5
(01jul2022); export_shp.ado 1.0.6 (14mar2017){p_end}
{p2col:Shipped with}StataNow 19.5 (revision 14 Oct 2026){p_end}
{p2colreset}{...}

{pstd}
{cmd:cexport} follows these commands as they behave in this Stata release.
{help ctools##acknowledgments:help ctools} lists the pinned versions of all
ctools commands.

{pstd}
Please report bugs and questions about {cmd:cexport} at
{browse "https://github.com/mdroste/stata-ctools/issues":github.com/mdroste/stata-ctools/issues}.
StataCorp does not support {cmd:cexport}. Undocumented differences between
{cmd:cexport} and the original commands are bugs in {cmd:cexport}.
{* ctools-attribution:end}{...}


{title:Also see}

{psee}
Manual: {bf:[D] export delimited}, {bf:[D] export excel}

{psee}
Online: {help export delimited}, {help export excel}, {help cimport}, {help ctools}
{p_end}
