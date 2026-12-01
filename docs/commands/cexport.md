# cexport

C writers for delimited text, Excel (.xls/.xlsx), Apache Parquet, dBase,
SAS7BDAT, SAS XPORT5/8, SPSS SAV, and ESRI shapefiles. See
[import and export formats](../IO_PARITY.md) for what's supported and how it differs from `export`.

## Format examples

These templates use your own files and variables.

```stata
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

## Parquet

Stata has no `export parquet`. `cexport parquet` writes files that
`cimport parquet`, StataNow's `import parquet`, `csql`, Apache Arrow (pandas,
Polars, R's arrow) and DuckDB read.

```stata
cexport parquet [varlist] using filename [if] [in] [, options]
```

| Option | Description |
|--------|-------------|
| `replace` | Overwrite an existing file; a name without an extension gets `.parquet` |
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
one null); strings are never null.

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

With 16 threads, 5 million rows of 11 mixed variables
(280 MB of Snappy Parquet) take about 0.35 s, against 1.4 s for `csql`'s
DuckDB writer; Gzip takes about 1.6 s.

## Delimited text

`cexport delimited` writes the data in memory to a delimited text file, like `export delimited`.

### Syntax

```stata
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
| `noquoteif` | Never quote strings, even if they contain delimiters |
| `datafmt` | Apply numeric and date/time display formats |
| `nolabel` | Write numeric codes instead of value-label text |
| `datestring(fmt)` | Write date/time variables as strings using a common Stata format |

#### Reporting options

| Option | Description |
|--------|-------------|
| `verbose` | Display a timing breakdown after the export |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |

### Examples

```stata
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
| Default | Quote strings containing the delimiter or a quotation mark; as with `export delimited`, a line break or leading or trailing spaces alone do not quote a field |
| `quote` | Quote all string fields unconditionally |
| `noquoteif` | Never quote fields. Delimiters or newlines within a value may then be read as field or row boundaries |

Embedded quotes within strings are escaped by doubling them (`"` becomes `""`).

### Output format

- Ordinary numeric missing values are written as empty fields; `.a`–`.z` retain their codes
- String missing values are written as empty strings
- Lines end with LF on every platform; the `crlf` option writes CRLF instead
- UTF-8 encoding is used for output

### Technical notes

- Value labels can be decoded to their text representation
- `cexport delimited` writes value-label text and the usual `%t` date and time formats (`%td`, `%tc`, `%tw`, `%tm`, `%tq`, `%th`, `%ty` with the documented display codes) straight from the numeric variable. Other formats (`datafmt` on plain numbers, fractions of a second, `%tC`, `%tb`, legacy `%d` codes), dates outside the years 100 to 9999, and labels longer than 2,045 bytes are formatted by Stata into a temporary string variable first, which costs one pass over the data per variable
- Variables are exported in the order specified (or dataset order if `varlist` is omitted)
- `cexport` does not wait for the file to reach the disk, so a system crash or power loss right after an export can leave the file incomplete. `nofsync` is accepted and has no effect.
- `direct` opens the file with write-through on Windows; it does not bypass the page cache. It is ignored on macOS and Linux.

## Excel export

`cexport excel using "output file.xlsx", firstrow(variables) replace` writes an
XLSX workbook. `cell(start)` sets the upper-left cell the data are written to
(default `A1`), as with `export excel`. As with `export excel`, a file name without an extension gets `.xlsx`, a name ending in
`.xls` gets a binary workbook, and any other name (`.xlsm`, `.xltx`, `.dat`, `.csv`...) is kept and holds an
XLSX workbook. Sheet names and filenames may contain spaces. As in Stata, `sh()`, `date()` and `miss()` abbreviate `sheet()`, `datestring()` and `missing()`, and `val()` abbreviates `vallabfile()` (XPORT5). `threads(#)` also limits the threads used for Excel export.

Delimited, Excel and Parquet exports write a temporary file in the destination directory
and rename it when done, so the directory must allow new files, and a failed
export leaves an existing file unchanged. Without `replace`, `cexport` exits
with an error if the file exists, even if another process creates it during the
export. As with `export`, `replace` replaces a symbolic link with a regular file
(its target is not changed), `sheet(..., modify)` writes through the link, and a
write-protected file is not replaced.

New Excel workbooks use the 1900 date system; edits preserve the existing workbook's date system. Daily dates retain their calendar day;
`%tc` retains milliseconds as fractional days, and `%tC` is converted to `%tc`
with `cofC()` first. Leap seconds cannot be represented in Excel. Monthly,
quarterly, weekly, half-yearly, and yearly dates use the first day of the period;
`%tb` dates are converted through their business calendar and `%tg` values are
written as numbers.
`datafmt` and `datestring()` instead export date/time values as text.

Cell formats follow `export excel`: `m/d/yy` for dates, `m/d/yy h:mm` for datetimes (`h:mm:ss AM/PM` when a `%tc` format begins with an hour, minute or am/pm code), and for numbers `0.00` (`%9.2f`), `#,##0.00` (`%9.2fc`), `#,##0` (any `%gc`), `0.00E+00` (`%9.2e`) or `0` (any other format, so `%9.0g` shows 1234.57 as 1235). See [import and export formats](../IO_PARITY.md) for the remaining differences.

`keepcellfmt` keeps the existing cell formats in the written rectangle when a worksheet is modified; variables with `%t` formats still get their formats, and other numbers get none, as with `export excel`. Use `sheet(..., modify)` to edit a worksheet and `sheet(..., replace)` to replace it. With `replace` (the whole workbook), `keepcellfmt` keeps only the style definitions; the old cells and other sheets are not kept.

### Workbook behavior

Excel export writes data in the first row by default, matching Stata. Use `firstrow(variables)` for variable names or `firstrow(varlabels)` for labels.

## See also

- [ctools Overview](../../README.md)
- [cimport](cimport.md) - Fast CSV import
