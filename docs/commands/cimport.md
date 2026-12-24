# cimport

C readers for delimited text, Excel (.xls/.xlsx), Apache Parquet, dBase,
SAS7BDAT and catalogs, SAS XPORT5/8, SPSS SAV/ZSAV, and ESRI shapefiles; FRED
and Haver imports run Stata's own commands. See
[import and export formats](../IO_PARITY.md) for what's supported and how it differs from `import`.

A file name without an extension gets the format's usual one: `.csv` for delimited
text, `.parquet`, `.dbf`, `.sas7bdat`, `.sav`, `.xpt`, `.v8xpt` or `.shp`; for
Excel, `.xls` if that file exists and `.xlsx` otherwise. `~` at the start names
your home directory. Delimited and Excel files may also be URLs.

## Data recovery

`clear` permits replacement of the data in memory. The compiled readers
apply the following rules when loading data. Where supported, `describe`
leaves the current data in place.

| Format | When `clear` is required | Recovery after a failed load |
| --- | --- | --- |
| Delimited text, Excel | Any observations or variables, even if saved | Automatic by default |
| Parquet | `c(changed)` is 1 | Automatic by default |
| dBase, SAS, SPSS, XPORT8, shapefile | Any observations or variables, even if saved | Specify `snapshot` |
| XPORT5 | `c(changed)` is 1 | Specify `snapshot` even if `clear` is unnecessary |

The last two groups clear the data before parsing. A malformed file can
leave an empty dataset. If the XPORT8 companion file in `vlabfile()`
contains data, error 4 can leave those data in memory. Use `snapshot`
to restore the original on error or interruption in either case.

Automatic recovery usually uses a frame on Stata 16 or later and
`preserve` on earlier releases. `snapshot` always uses `preserve`.
`fast` skips recovery and cannot be combined with `snapshot`. If you will
need the original data after a successful import, save them before you start.

Stata's own recovery rules apply to FRED and Haver, delimited text with
`compat(import)` and Excel with both `locale()` and `compat(import)`.
Use only native options in these cases. If a required encoding converter
is unavailable, `cimport` drops `snapshot` and `fast` and calls
`import delimited`, which also handles its own recovery.

For SAS and SPSS strings over 2,045 bytes, `cimport` reports the full width
and uses `strL` with `%9s`. SPSS numeric Z formats remain numeric with
`%10.0g`. The note identifies the affected column.

## Format examples

The first examples are independent templates for your own files.
With `clear`, the imported data replace the current dataset.

```stata template
cimport excel using "data.xls", firstrow clear
cimport excel identifier=A note=C using "data.xlsx", clear
cimport excel using "data.xlsx", describe
cimport sas using "data.sas7bdat", bcat("labels.sas7bcat") clear snapshot
cimport spss id amount if amount>0 using "data.sav", clear snapshot
cimport spss using "data.zsav", zsav clear snapshot
cimport sasxport5 using "data.xpt", member(TABLE) clear snapshot
cimport sasxport8 using "data.v8xpt", clear snapshot
cimport dbase using "data.dbf", clear snapshot
cimport shp using "boundaries.shp", clear snapshot
cimport parquet using "data.parquet", describe
```

This example creates its own input. Run it in an empty directory because
it overwrites `auto.parquet` and replaces the data in memory.

```stata
sysuse auto, clear
cexport parquet using "auto.parquet", replace
cimport parquet make price using "auto.parquet", rowrange(64:74) clear
```

## Parquet

`cimport parquet` has the syntax of StataNow's `import parquet`:

```text
cimport parquet [using] filename [, clear rowrange([start][:end]) favormemory compat(import) snapshot fast]
cimport parquet columnlist using filename [, options]
cimport parquet [using] filename, describe
```

It gives the same variables, notes and errors as `import parquet`, except for the
text width of some [decimals](../IO_PARITY.md#parquet), and stores `r(N)` and
`r(k)` (`r(N_rows)` and `r(n_columns)` with `describe`). It reads
every Parquet type, row groups, data pages v1 and v2, every encoding, and
Snappy, Gzip, Brotli, Zstandard, LZ4 and LZ4_RAW compression; nested columns
are skipped with a note, as in Stata. Dictionary (categorical)
columns written by pandas or pyarrow become labeled numeric variables, as in
Stata. See [Parquet](../IO_PARITY.md#parquet) for the type mapping.
Stata labels and formats stored by `cexport parquet` are ignored; use `csql`
to restore those metadata. Extended missing codes return as ordinary missing.

Use `favormemory compat(import)` together to limit decoding to one selected
column at a time. This can reduce peak memory on wide inputs and take longer
than parallel decoding. The Stata dataset and one column of selected rows
must still fit in memory. `favormemory` alone keeps the parallel reader.

## FRED and Haver

`cimport fred`, `cimport haver` and `cimport haverdirect` run `import fred`,
`import haver` and `import haverdirect`; `snapshot` and `fast` do not apply.

## Excel

```text
cimport excel [using] filename [, sheet(name) cellrange(range) firstrow clear options]
cimport excel columnlist using filename [, sheet(name) cellrange(range) clear options]
cimport excel [using] filename, describe
```

A column list such as `id=A amount=C` selects and names columns. Names alone
take the imported columns in order, starting with the first column of the data
on the sheet or of `cellrange()`. A column list cannot be combined with
`firstrow` or `case()`.

`cimport excel` supports sheet names (`sheet("Sheet2")`; the first
worksheet by default), cell ranges (`cellrange(A1:F100)`), `firstrow`,
`allstring` with an optional numeric format, column lists, and `describe`. As
with `import excel`, `all` abbreviates `allstring` (only the full name takes a
format, `allstring(format)`), and the workbook type (.xlsx or binary .xls) is
determined from the file's content, so files named `.xlsm`, `.xltx` or anything
else can be read. `describe` cannot be combined with options that load data.

If the workbook starts with a chart or another non-data tab, the default
reader reports which worksheet it selected. Use `compat(import)` to follow
Stata's first-tab rule, which can give an empty dataset. An explicit
`sheet()` overrides both defaults.

The compiled reader uses Unicode and the workbook code page for legacy XLS strings. It reports that choice if you supply `locale()`. With `locale() compat(import)` together, Stata's own `import excel` handles the conversion and any missing-locale diagnostic.

### Excel dates

Excel import supports the 1900 and 1904 date systems. As in `import excel`,
daily dates become Stata dates (after its rounding to milliseconds) and
timestamps become Stata datetimes in milliseconds. Built-in Excel formats, and
built-in and custom date and time formats, get the Stata display formats and
`allstring` text that `import excel` gives them. As in `import excel`, serial
60 in the 1900 system is read as 28 February 1900. Other Excel display formats
are not all mapped to Stata formats.

## Statistical formats and shapefiles

For SAS and SPSS, a varlist, `if` and `in` select variables and observations
as in `import sas` and `import spss`. Names are exact and case-sensitive, a hyphen
separates names (`a-b` is `a` and `b`), and names not in the file are ignored;
if no name matches, the command exits with error 111 ("no matching names found
in data"). Variables and the `in` range are selected while the file is read, so
only the selection is held in memory; `if` is applied afterwards to the
selected variables. For example, `if _n==1 in 5/l` selects observation 5 of
the file. SAS supports catalogs and an explicit encoding. XPORT5
reads `formats.xpf` from the transport file's directory unless `novallabels` is
specified.

As in `import sasxport8`, numbers keep the units of the file. Stata's XPORT8
exports hold daily dates in milliseconds, so a date `d` exported from Stata
needs `replace d = dofc(d)` after the import. Files from SAS hold days and need
no conversion.

For dBase, records marked as deleted are skipped, with a note that counts them;
`import dbase` loads them.

Long text in delimited, Excel and statistical files, and SHP binary headers,
are stored as strL.

## Delimited text

`cimport delimited` reads delimited files in C using Stata's `import delimited` syntax.

### Syntax

```text
cimport delimited [using] filename [, options]
cimport delimited extvarlist using filename [, options]
```

As in `import delimited`, an `extvarlist` renames the first variables in order after the import, keeping the case as typed; it does not affect header detection.

When delimiter or header detection is ambiguous, specify `delimiters()` and
`varnames()` explicitly. Automatic detection uses sampled text and can choose a
different interpretation than Stata for files mixing several potential
separators. The first row is a header when one of its cells can name a variable
and the data below that cell are numbers; a marker such as `-`, `(5)` or a date
is data, and so is a reserved word. This decision reads the first 100 data
rows: if text first appears in a column after them, `cimport` can take the first
line as variable names where `import delimited` takes it as data. To use Stata's own
detection and rounding, specify `compat(import)`. This invokes
`import delimited` with its own options, speed, recovery behavior and stored results.

The C reader rejects malformed UTF-16 surrogate sequences with r(459)
before the data in memory change. Native Stata may consume the following
delimiter in those files. For UTF-32, the reader discards out-of-range
words and partial tails and maps isolated surrogates to `?`. An actual
replacement character U+FFFD survives the conversion.

### Options

#### Main options

| Option | Description |
|--------|-------------|
| `clear` | Required by the compiled reader if any observations or variables exist, even if saved |
| `delimiters(chars)` | Delimiters; by default detected as `import delimited` detects them (the most frequent of tab, comma, semicolon, colon and pipe outside quotes in the first 50 nonempty lines, including the header). `asstring` treats the characters as one delimiter; `collapse` treats consecutive delimiters as one. Quote the characters; only `comma`, `tab`, `space` and `whitespace` go without quotes |

#### Variable name options

| Option | Description |
|--------|-------------|
| `varnames(rule)` | How to read variable names: automatic detection by default; `1` forces the first row, `nonames` disables headers |
| `case(option)` | Variable name case: `lower` (default), `preserve`, or `upper` |

#### Parsing options

| Option | Description |
|--------|-------------|
| `bindquotes(option)` | Quote handling: `loose` (default), `strict`, or `nobind` |
| `stripquotes(default\|yes\|no)` | Control quote removal; `no` retains literal quotes |
| `encoding(encoding)` | Automatic detection, or a Java charset name or alias as `import delimited` takes them (`latin1`, `cyrillic`, `KOI8-U`, `x-MacCyrillic`, `IBM037`, `windows-31j`...); `charset()` is a synonym |
| `rowrange([start][:end])` / `colrange([start][:end])` | Select rows and columns before determining variable types. Row numbers count file lines, including headers, blank lines, and line breaks within quoted fields |
| `maxquotedrows(#)` | Maximum lines per quoted field under `bindquotes(strict)`. The default is 20. Accepts `unlimited`. |
| `emptylines(skip \| include)` | Ignore empty lines (default), or import each as an observation of missing values |
| `decimalseparator(char)`, `groupseparator(char)` | Decimal point (default `.`) and thousands separator (default none) |
| `parselocale(locale)` | Locale for reading numbers, as in `import delimited`; Java is not required |
| `favorstrfixed` | Prefer fixed strings up to Stata's 2,045-byte limit |
| `stringcols(numlist \| _all)` | Force selected columns to string |
| `numericcols(numlist \| _all)` | Force selected columns to numeric. Hexadecimal floating-point text (`0x1p3`) and numbers with a type suffix (`1f`) become missing, where `import delimited` reads them as numbers; without this option `0x1p3` is imported as text |
| `asdouble`, `asfloat` | Store noninteger columns as `double` or `float`; the default follows `set type`. Large integers mixed with fractions can require double even with `asfloat`. See [numeric storage](../IO_PARITY.md#delimited-text) |
| `compat(import)` | Run Stata's `import delimited` using native options |

#### Reporting options

| Option | Description |
|--------|-------------|
| `verbose` | Display a timing breakdown after the import |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `snapshot`, `fast` | Use a whole-dataset recovery snapshot, or skip recovery; mutually exclusive |
| `tempdta` | Load strL-heavy data through a temporary `.dta` file (faster, but the file may be written to disk) |

See `help cimport` for every option.

### Examples

```stata template
* Import a CSV file
cimport delimited using data.csv, clear

* Import a tab-delimited file
cimport delimited using data.tsv, clear delimiters(tab)

* Import with verbose output and lowercase variable names
cimport delimited using data.csv, clear case(lower) verbose

* Import only lines 1000-2000
cimport delimited using bigdata.csv, clear rowrange(1000:2000)

* Import from line 500 to end
cimport delimited using bigdata.csv, clear rowrange(500:)

* Import with timing output
cimport delimited using bigdata.csv, clear verbose

* First row is data, not variable names
cimport delimited using data.csv, clear varnames(nonames)
```

### Performance

For delimited files of 256 MiB or more, `cimport` caches the parsed columns in
compact blocks, using at most a quarter of installed RAM (512 MiB if that
cannot be determined). When the cache is full, the remaining rows are parsed
again during loading. The budget covers only this cache, not total memory use.

On Stata 16 and later, strL values are passed to Stata in memory by default;
Stata 14 and 15, and input that `cimport` has to rewrite (re-encoded text, for
example), use a short-lived temporary file.
`tempdta` loads strL-heavy data through a temporary `.dta` file about the size
of the imported data, which is faster but may be written to disk.

### Stored results

`cimport delimited` stores the following in `r()`:

#### Scalars

| Result | Description |
|--------|-------------|
| `r(N)` | Number of observations imported |
| `r(k)` | Number of variables created |
| `r(time)` | Elapsed time in seconds |

#### Macros

| Result | Description |
|--------|-------------|
| `r(filename)` | Name of the imported file |
| `r(encoding)` | Source encoding selected or supplied |
| `r(delimiters)` | Field delimiters used, with tabs reported as `\t` |

### Supported delimiters

| Delimiter | Syntax |
|-----------|--------|
| Comma | `delimiters(",")` |
| Tab | `delimiters(tab)` or `delimiters("\t")` |
| Semicolon | `delimiters(";")` |
| Pipe | `delimiters("\|")` |
| Custom | `delimiters("X")` for any character X |

### Variable type inference

`cimport` automatically determines variable types:
- If all values are numeric, creates a numeric variable
- If any value contains non-numeric characters, creates a string variable

### Technical notes

- Automatic encoding detection uses a C adaptation of ICU 67.1's statistical recognizers and its 8,000-byte sample.
- `encoding()` takes the names and aliases of the Java charsets that `import delimited` uses (StataNow 19's Java 21 runtime), in any case. The 104 single-byte charsets (ISO-8859-x, windows-125x, KOI8-R/U, the Mac and IBM PC code pages, EBCDIC pages, TIS-620...) decode as in `import delimited` on every platform; bytes the charset does not map are dropped. Multi-byte charsets (Shift_JIS, windows-31j, GBK, GB18030, Big5, EUC-JP/KR, x-windows-949, the UTF encodings...) are decoded by the system converter (iconv, or Windows code pages on Windows). Recognized encodings without an exact platform converter use `import delimited` before data mutation, including Windows `Big5-HKSCS`, `x-EUC-TW`, `x-ISCII91` and `ISO-2022-JP-2`. Unknown names and malformed-input errors are not retried. Some compiled platform converters replace invalid multi-byte sequences where native import drops them; that behavior is separate from converter availability.
- Fields exceeding 2,045 UTF-8 bytes use strL. For shorter text, storage type follows `import delimited`'s rules based on maximum and average text length, unless `favorstrfixed` is specified.
- Empty cells are imported as missing (`.` for numeric, `""` for string)
- For multiline fields, [export with `quote`](cexport.md#quoting-behavior) and import with `bindquotes(strict)`. Without enclosing quotes, a line break can split a single observation into two.
- Variable names are sanitized to be valid Stata names

## See also

- [ctools Overview](../../README.md)
- [cexport](cexport.md) - Export to the same formats
- [csql](csql.md) - Query Parquet, CSV, JSON and `.dta` files with SQL
