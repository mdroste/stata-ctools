# cexport

C writers for delimited text, Excel (.xls/.xlsx), Apache Parquet, dBase,
SAS7BDAT, SAS XPORT5/8, SPSS SAV, and ESRI shapefiles. See
[import and export formats](../IO_PARITY.md) for what's supported and how it differs from `export`.

A file name without an extension gets the format's usual one: `.csv` for delimited
text, `.xlsx`, `.parquet`, `.dbf`, `.sas7bdat`, `.sav`, `.xpt`, `.v8xpt` or `.shp`.

## Format examples

These templates use your own files and variables. The examples with
`replace` overwrite the named files. Use an empty directory to try them.

```stata template
cexport excel using "output.xls", firstrow(variables) replace
cexport spss id amount using "output.sav", replace
cexport sasxport5 using "output.xpt", rename vallabfile(both) replace
cexport sasxport8 using "output.v8xpt", vallabfile replace
cexport dbase using "output.dbf", datafmt replace
cexport shp using "boundaries.shp", shx replace
cexport sas using "output.sas7bdat", replace
```

The statistical writers accept a varlist, `if` and `in`. XLS and XLSX export
support text longer than 2,045 bytes, up to Excel's cell-length limit. Both
Excel writers support `sheet(..., modify)`, `sheet(..., replace)`, adding
worksheets, and `keepcellfmt` (see [Excel export](#excel-export) below). When
an XLSX edit overwrites part of a shared formula, the other cells keep their
formulas; Excel recalculates formulas when the workbook is next opened.

## Dataset size

For more than 2,147,483,647 observations in memory, the default is error
920 even if `if` or `in` selects fewer rows. Above the limit, `compat(export)`
uses Stata's writer for delimited text, Excel, dBase, SPSS, XPORT5, XPORT8,
shapefiles and SAS (if `export_sas` is installed). Parquet has no fallback.
XPORT5 still returns error 920 above the limit if you combine `if` and
`replace`. See [observation limits](../IO_PARITY.md#observation-limits).

At or below the limit, `compat(export)` calls Stata's writer for
[Excel](#excel-export). The compiled [XPORT writers](#statistical-format-selections)
use it to change how they handle empty selections (XPORT5) or choose
observations (XPORT8). Other formats do
not accept it at these sizes. The selection and quoting rules below
describe plugin exports. Stata's writer can copy data and uses its own
options, quoting, file handling, size limits and stored results.

## Statistical format selections

With a filename alone, `cexport` writes the source variables in order.
In dBase exports, variable names may have at most 10 characters (error 693), and
`%td` is the only `%t` format that can be written; convert other dates first (error
120). `datafmt` takes only formats such as `%9.2f` and `%8.0g`: comma, left-justified
and decimal-comma formats are error 120.

In dBase, `if` applies to the range selected by `in`, so `if _n<=2 in 5/10`
writes observations 5 and 6. The 255-variable limit counts source variables.
The 1,000,000,000-row limit counts selected records. A larger selection
returns error 901 before publication.

SPSS and XPORT8 keep business dates as numeric indexes. A note identifies
each `%tb` column. Retain the original calendar to interpret the indexes.

SAS (`.sas7bdat`) exports write variable labels but no value labels. To keep value
labels, use `spss` or `sasxport5`, or `decode` the variables first.

XPORT5 strings may have at most 200 bytes, and nonzero numbers must lie between
about 5e-79 and 9e74 in magnitude. Other values stop the export with error 459.

As in `export sasxport8`, XPORT8 daily dates (and the first days that stand for
monthly, quarterly, weekly and half-yearly dates) are written in milliseconds,
so they come back as such under a `%td` format. After importing the file, use
`replace d = dofc(d)`.

XPORT5 value labels go to `formats.xpf` in the destination folder, which all
XPORT5 files there share. A second export with `replace` overwrites the first
one's labels, so give each file its own folder or use `vallabfile(sascode)`.

An empty XPORT5 selection writes no files and returns `r(N)=0`. Use
`compat(export)` to stop with error 2000 instead. Both modes leave any
existing transport file and companion files intact, even with `replace`. An empty
selection is error 198 in Excel; the other formats write a file without
observations, which `cimport parquet` cannot load (error 3900) if it is Parquet.

XPORT8 keeps all selected rows by default. Use `compat(export)` to reproduce
Stata's sample rules with `if` or `in`. That mode omits rows with missing
selected numeric values and drops every row if any selected variable is a
string. With no qualifier, both modes keep all rows.

SAS, SPSS and XPORT8 can convert dates while writing when variable slots are
scarce. An `if` qualifier still needs a slot for the sample marker.

## Parquet

Stata has no `export parquet`. `cexport parquet` writes files that
`cimport parquet`, StataNow's `import parquet`, `csql`, Apache Arrow (pandas,
Polars, R's arrow) and DuckDB read.

```text
cexport parquet [varlist] using filename [if] [in] [, options]
```

| Option | Description |
|--------|-------------|
| `replace` | Overwrite an existing file |
| `compression(codec)` | `snappy` (default), `gzip` or `uncompressed` (`none`) |
| `rowgroupsize(#)` | Rows per row group (default 1,048,576, as in Arrow) |
| `nolabel` | Leave the value labels out of the file's Stata metadata |
| `nometadata` | Write no Stata metadata |
| `verbose` | Display a timing breakdown after the export |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |

```stata
sysuse auto, clear
cexport parquet using auto.parquet, replace
cexport parquet make price mpg using foreign.parquet if foreign == 1, compression(gzip) replace
cimport parquet using auto.parquet, clear
```

`cimport parquet` reads the values but does not restore Stata labels and
formats. Use `csql` when you need those metadata. Extended numeric missing
values (`.a`–`.z`) become ordinary missing values on this round trip.

Column types: `byte` INT8, `int` INT16, `long` INT32, `float` FLOAT, `double`
DOUBLE, `str#` and `strL` UTF-8 STRING (strL values of any length, NUL bytes
kept). `%td` variables are written as DATE (whole days, as `%td` displays
them) and `%tc` doubles as TIMESTAMP in milliseconds, not adjusted to UTC
(rounded to the nearest millisecond); other date formats are written as their
numbers. Numeric missing values, `.a`–`.z` included, become nulls (Parquet has
one null); strings are never null. Text that is not valid UTF-8, or a `%td` value too
large for DATE, stops the export with error 459 and leaves an existing file
unchanged.

Each column chunk is split into pages of about 1 MiB that are encoded and
compressed in parallel, and is written by a helper thread while the next row
group is loaded and encoded. Repeating text columns are dictionary-encoded
(falling back to plain pages past 1 MiB of dictionary, as Arrow does), and
every chunk carries min/max/null-count statistics with the column orders that
let Arrow and DuckDB use them. The file does not depend on the thread count.
The file is written under a temporary name and renamed when complete.

Stata metadata go into the file's key-value metadata in the layout of the
`parqit` package: `parqit.schema` (storage type, format, variable label and
value label name of each variable, and the exported part of the sort order),
`parqit.vallabs` and `parqit.dtalabel`. `csql` restores labels and formats from
them; `cimport parquet` reads the file as `import parquet` does and ignores
them. Characteristics and notes are not written.

Gzip files are smaller than Snappy files and take several times longer to write.

## Delimited text

`cexport delimited` writes the data in memory to a delimited text file, like `export delimited`.

### Syntax

```text
cexport delimited [varlist] using filename [if] [in] [, options]
```

### Options

#### Main options

| Option | Description |
|--------|-------------|
| `delimiter(char)` | Field delimiter (default: comma). Use `tab` for tab-delimited |
| `replace` | Overwrite existing file |

#### Formatting options

| Option | Description |
|--------|-------------|
| `novarnames` | Do not write variable names as header row (`novar`, as with `export delimited`) |
| `quote` | Quote all string fields (`q`) |
| `noquoteif` | Disable automatic quoting for delimiters and double quotes. An explicit `quote` still applies. |
| `datafmt` | Apply numeric and date/time display formats |
| `nolabel` | Write numeric codes instead of value-label text |
| `datestring(fmt)` | Write date/time variables as strings using a common Stata format |

#### Reporting options

| Option | Description |
|--------|-------------|
| `verbose` | Display a timing breakdown after the export |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |

See `help cexport` for every option of each format.

### Examples

```stata template
* Export all variables to a CSV file
cexport delimited using output.csv, replace

* Export selected variables
cexport delimited id name value using output.csv, replace

* Export to tab-delimited file
cexport delimited using output.tsv, delimiter(tab) replace

* Export without header row
cexport delimited using output.csv, novarnames replace

* Export with verbose timing output
cexport delimited using output.csv, replace verbose

* Export subset of observations
cexport delimited using subset.csv if year > 2020, replace

* Export a specific range
cexport delimited using sample.csv in 1/1000, replace

* Quote all string fields
cexport delimited using output.csv, quote replace
```

### Stored results

`cexport delimited` stores the following in `r()`:

#### Scalars

| Result | Description |
|--------|-------------|
| `r(N)` | Number of observations exported |
| `r(k)` | Number of variables exported |
| `r(time)` | Elapsed time in seconds |

#### Macros

| Result | Description |
|--------|-------------|
| `r(filename)` | Name of the output file |

### Quoting behavior

| Mode | Behavior |
|------|----------|
| Default | Quote strings containing the delimiter or a double quote. A line break or padding alone does not trigger quoting. |
| `quote` | Quote all string fields unconditionally |
| `noquoteif` | Disable automatic quoting. Delimiters within a string can create extra columns. |
| `quote noquoteif` | Quote every string field |

Inside quoted fields, double quotes are doubled (`"` becomes `""`).
The rules apply to strings and value label text. Display-formatted
numeric values are unquoted.

A variable name, or a value without a label in a labeled variable, is also
quoted if it contains the delimiter, as in `delimiter(_)` or `delimiter(-)`,
so that the file can be read back. `export delimited` writes both without
quotes.

**Multiline text can split one observation into several rows.** Use
`quote` when exporting and `bindquotes(strict)` when
[importing](cimport.md#delimited-text). Increase `maxquotedrows()`
on import for fields that span more than 20 lines.

Run this example as one do-file. It checks that the two-line note
survives the round trip and restores the data originally in memory.

```stata
preserve
sysuse auto, clear
tempfile notes
generate note = "first" + char(10) + "second" in 1
cexport delimited make note using "`notes'" in 1, quote
cimport delimited using "`notes'", clear varnames(1) bindquotes(strict)
assert _N == 1 & note == "first" + char(10) + "second"
restore
```

### Output format

- Ordinary numeric missing values are written as empty fields; `.a`–`.z` retain their codes
- String missing values are written as empty strings
- Lines end with LF on every platform; the `crlf` option writes CRLF instead
- UTF-8 encoding is used for output

### Technical notes

- Value labels can be decoded to their text representation
- `cexport delimited` writes value-label text and the usual `%t` date and time formats (`%td`, `%tc`, `%tw`, `%tm`, `%tq`, `%th`, `%ty` with the documented display codes) and, with `datafmt`, fixed-decimal formats such as `%9.2f` straight from the numeric variable. Other formats (other numeric formats, fractions of a second, `%tC`, `%tb`, legacy `%d` codes), dates outside the years 100 to 9999, and labels longer than 2,045 bytes are formatted by Stata into a temporary string variable first, which costs one pass over the data per variable
- Variables are exported in the order specified (or dataset order if `varlist` is omitted)
- `cexport` does not wait for the file to reach the disk, so a system crash or power loss right after an export can leave the file incomplete. `nofsync` is accepted and has no effect.
- `direct` opens the file with write-through on Windows; it does not bypass the page cache. It is ignored on macOS and Linux.

## Excel export

`cexport excel using "output file.xlsx", firstrow(variables) replace` writes an
XLSX workbook. `cell(start)` sets the upper-left cell the data are written to
(default `A1`), as with `export excel`. As with `export excel`, a name ending in
`.xls` gets a binary workbook, and any other name (`.xlsm`, `.xltx`, `.dat`, `.csv`...) is kept and holds an
XLSX workbook. Sheet names and filenames may contain spaces. As in Stata, `sh()`, `date()` and `miss()` abbreviate `sheet()`, `datestring()` and `missing()`, and `val()` abbreviates `vallabfile()` (XPORT5). `threads(#)` also limits the threads used for Excel export.

The compiled writers of every format use a temporary file in
the destination directory and rename it when done. The directory must allow
new files. A failed export leaves an existing file unchanged. Without
`replace` or a worksheet update, an existing file is an error even if
another process creates it during the export. As with `export`,
`replace` replaces a symbolic link with a regular file
(its target is not changed), `sheet(..., modify)` writes through the link, and a
write-protected file is not replaced.

Use `compat(export)` for Stata's Excel date representations and `locale()`
handling when creating a workbook or replacing one in full. In this mode,
an existing workbook without `replace` gives error 602 even when adding,
modifying or replacing a single worksheet. The compiled writer uses
Unicode and reports differences in date representations.
See the [Excel mapping](../IO_PARITY.md#export). Only the compiled writer
edits existing sheets. It refuses BIFF5 edits (610) and chart targets (601).

New Excel workbooks use the 1900 date system; edits preserve the existing workbook's date system. Daily dates retain their calendar day;
`%tc` retains milliseconds as fractional days, and `%tC` is converted to `%tc`
with `cofC()` first. Leap seconds cannot be represented in Excel. Monthly,
quarterly, weekly, half-yearly, and yearly dates use the first day of the period;
`%tb` dates are converted through their business calendar and `%tg` values are
written as numbers.
`datafmt` and `datestring()` instead export date/time values as text.

Cell formats follow `export excel`: `m/d/yy` for dates, `m/d/yy h:mm` for datetimes (`h:mm:ss AM/PM` when a `%tc` format begins with an hour, minute or am/pm code), and for numbers `0.00` (`%9.2f`), `#,##0.00` (`%9.2fc`), `#,##0` (any `%gc`), `0.00E+00` (`%9.2e`) or `0` (any other format, so `%9.0g` shows 1234.57 as 1235). See [import and export formats](../IO_PARITY.md) for the remaining differences.

`keepcellfmt` keeps the existing cell formats in the written rectangle when a worksheet is modified; variables with `%t` formats still get their formats, and other numbers get none, as with `export excel`. Use `sheet(..., modify)` to edit a worksheet and `sheet(..., replace)` to replace it. With `replace` the whole workbook is replaced, including its formats and other sheets.

### Workbook behavior

Excel export writes data in the first row by default, matching Stata. Use `firstrow(variables)` for variable names or `firstrow(varlabels)` for labels.

## See also

- [ctools Overview](../../README.md)
- [cimport](cimport.md) - Import from the same formats
- [csql](csql.md) - Query Parquet, CSV, JSON and `.dta` files with SQL
