# File-format compatibility

The C readers and writers work without Java. `cimport` uses Stata's own commands for FRED and Haver, for delimited text with `compat(import)` or without an exact converter for a recognized encoding, and for Excel with both `locale()` and `compat(import)`. Those calls follow Stata's recovery rules.

Option abbreviations work as in Stata's commands, for example `sh()`, `all`, `date()` and `miss()` for Excel, `decimals()`, `groups()`, `q` and `novar` for delimited text, and `val()` for XPORT v5.

## Supported formats

| Format | `cimport` | `cexport` |
|---|---|---|
| Delimited text (`delimited`) | Yes | Yes |
| Excel XLSX (`excel`) | Yes | Yes, including edits to existing workbooks |
| Excel XLS, Excel 97–2003 (`excel`) | Yes | Yes, including edits to existing workbooks |
| dBase (`dbase`) | dBase III and IV | dBase IV, or III with `version(3)` |
| SAS (`sas`) | .sas7bdat, with .sas7bcat catalogs | .sas7bdat |
| SAS XPORT v5 (`sasxport5`) | Yes | Yes |
| SAS XPORT v8 (`sasxport8`) | Yes | Yes |
| SPSS (`spss`) | .sav and .zsav | .sav |
| ESRI shapefiles (`shp`) | Yes | Yes |
| Apache Parquet (`parquet`) | Yes | Yes (Snappy, Gzip or uncompressed) |
| FRED (`fred`), Haver (`haver`, `haverdirect`) | Through Stata's `import` | No |

Commands like `odbc`, `jdbc`, `infile`, and `infix` are separate from `import` and have no ctools versions. Stata ships no `export parquet` or `export sas`. `cexport parquet` writes files that `cimport parquet` and `import parquet` read (see [cexport](commands/cexport.md#parquet)).

On import, text longer than 2,045 bytes and shapefile binary headers are stored as strL.

A file name without an extension gets `.csv` (delimited text), `.xlsx`, `.parquet`, `.dbf`, `.sas7bdat`, `.sav`, `.xpt` (XPORT v5), `.v8xpt` (XPORT v8) or `.shp`; Excel import takes an existing `.xls` first. `cimport` reads `~` at the start of a name as the home directory, and delimited and Excel files may be URLs.

## Observation limits

The plugin cannot index an in-memory dataset above 2,147,483,647 rows, even with `in`. On those datasets `cexport` defaults to error 920. Use `compat(export)` to invoke Stata's own writer for delimited text, Excel, dBase, SPSS, XPORT5, XPORT8 or shapefiles, or for SAS if `export_sas` is installed. The native writer handles qualifiers, return values, file publication and any preservation of data. It may need substantial memory or disk even for a small selection. Only native options apply. On that route XPORT5 rejects `if` with `replace` to protect existing files on an empty selection. There is no native Parquet writer.

## Delimited text

`cimport delimited` supports:

- `delimiters()` with several characters, a multi-character string, or `collapse`
- explicit variable names, row and column ranges, `favorstrfixed`, and `maxquotedrows()`
- UTF-8, UTF-16, UTF-32, and every charset name and alias that `import delimited` accepts, with single-byte charsets decoded as `import delimited` decodes them; recognized encodings without an exact platform converter use native import, including Windows Big5-HKSCS, x-EUC-TW, x-ISCII91 and ISO-2022-JP-2
- automatic encoding detection, using the same ICU detectors as Stata
- `parselocale()` with 1,016 locale names and their conventions for digits, decimal and grouping separators, and signs

The main differences from `import delimited` concern numeric storage and
platform-specific encoding support:

- **Forced numeric text.** With `numericcols()`, text that is not a number becomes missing as in Stata. A column with only text gets the type Stata gives it, based on its string width. When a column mixes text and numbers, `import delimited` can choose a different storage type on different runs; `cimport` always uses the type the numbers need.

The UTF-32 reader drops out-of-range words and incomplete final words, maps isolated surrogates to `?`, and preserves literal U+FFFD. A malformed UTF-16 surrogate can cause Stata to discard the following field separator. The plugin rejects malformed UTF-16 with error 459 before replacing the data. For platform-specific multibyte decoding, use `compat(import)` only if Stata's interpretation of damaged records is intended.

Display formats follow `import delimited`: each numeric variable takes the format of the type that a sample of the file's lines needs.

`cimport` chooses storage types from every row. Columns with fractions take the type of `set type` (`float` unless you changed it), as in `import delimited`, with these exceptions. A column containing fractions and an integer outside the `long` range uses `double`. When the data extend beyond the first 513 lines, counting the header, mixed columns also use `double` if an integer is outside the consecutive `float` range of −16,777,216 through 16,777,216. This rule applies even with `asfloat` and protects exact integers in either order. It uses extrema from the existing scan. `asdouble` requests double precision for all noninteger columns.

`import delimited` starts from the type of its sample and widens it line by line. A sampled `float` can stay `float` when a later integer exceeds the `long` range and lose precision. A sampled `long` can become `double` at a later fraction. Use `compat(import)` to invoke Stata's own reader, including these storage rules and its automatic header and separator detection. This mode uses native options, recovery behavior, speed and results. To keep the C reader on ambiguous files, set `varnames()` and `delimiters()` explicitly.

`cexport delimited` handles strL variables. With `datafmt`, a comma format such as `%12.0gc` is written without thousands separators and a decimal-comma format such as `%9,2f` with a decimal point, as `export delimited` writes them.

For multiline text, specify `quote` on `cexport delimited` and `bindquotes(strict)` on `cimport delimited`. A line break alone does not trigger automatic quoting, so an unquoted field can split one observation into several records. Increase `maxquotedrows()` on import if a field spans more lines than the limit.

## Excel

### Import

The plugin reads Unicode directly and uses the workbook code page for old XLS strings. Specifying `locale()` alone produces a note. Use `locale() compat(import)` for the installed `import excel` reader, including its locale diagnostics, platform rules, options and recovery behavior.

`cimport excel` supports `sheet()`, `cellrange()`, `firstrow`, column lists (including renames like `identifier=A`), `allstring` with an optional numeric format, and `describe`, which reports on the workbook without touching the data in memory.

As with `import excel`, the workbook type is taken from the file's content, so a file named `.xlsm`, `.xltx`, or anything else can be read. `cexport excel` keeps any file name, adding `.xlsx` only when there is no extension; a name ending in `.xls` gets a binary workbook.

Dates and numbers are handled as in `import excel`:

- Both the 1900 and 1904 date systems work.
- Each column is a date or a datetime column. A single cell with a time of day makes the whole column datetime.
- Built-in date/time formats receive their Stata display formats; a custom format displays as `%td` (a date), `%tc` (a date with a time, or an elapsed time such as `[h]:mm`) or `%tcHH:MM:SS` (a time of day). Columns whose cells mix formats use `%td` or `%tc`, or `%tcHH:MM:SS` when every date or time cell is a time. Cells without a style take the workbook's first cell style.
- In text columns and header labels, date and time cells read as their formatted text; a value Stata cannot show as a date (beyond year 9999) reads as Stata shows it, in the format's width.
- TRUE/FALSE cells import as 1/0, error cells as missing, and text formula results as strings.

`cimport excel` differs from `import excel` as follows:

- **Default sheet.** Without `sheet()`, the reader selects the first worksheet and reports its name if earlier tabs were skipped. With `compat(import)`, it follows Stata's first-tab rule. A leading chart, dialog or macro tab then gives an empty dataset. An explicit `sheet()` takes precedence.
- **Non-data sheets.** Chart, dialog, and macro sheets can't be imported (error 601), and `describe` lists them by name.
- **More text and files.** It keeps characters outside Unicode's Basic Multilingual Plane, such as emoji, and cell text longer than 32,766 bytes, and it reads some XLSX files that Stata rejects with error 603.
- **Worksheets too large for memory.** An XLSX worksheet whose used range would need more than about half of physical memory to import (at roughly 26 bytes a cell, counted from column A) fails at once with error 909, and the data in memory is kept. A single value at `XFD1048576` is such a worksheet. More columns than `maxvar` fail with error 900, as in Stata, also without replacing the data.
- **Package parts too large for memory.** A part of an XLSX file that would decompress to more than half of physical memory, or to more than `c(max_memory)` when that is set, fails with error 909 before anything is decompressed.
- **ISO 8601 dates.** Date cells stored as text (`t="d"`), which strict Open XML workbooks may use, are read as dates. `import excel` leaves them missing or reads the year as a number.

### Export

`cexport excel` creates a new workbook or, with `sheet(..., modify)` or `sheet(..., replace)`, adds, updates, or replaces one worksheet in an existing workbook. Everything else in the workbook is kept as it was, including other sheets, formulas, styles, and the date system.

- `modify` leaves cells outside the range you write untouched, and `keepcellfmt` keeps the styles of the cells it overwrites, except that `%t` variables still receive their formats.
- If you overwrite part of a shared formula, the cells that remain keep their formula.
- After an XLSX edit, Excel recalculates formulas the next time the workbook is opened.
- XLS output uses the Excel 97–2003 (BIFF8) format. BIFF5 edits return error 610. Save a separate Excel 97–2003 or XLSX copy before editing.
- Charts and objects embedded in an edited worksheet are kept. A chart sheet can't be the target of `sheet()` (error 601).
- `sheet()`, `sheetmodify` and `sheetreplace` follow `export excel`: the separate options take precedence over a mode in `sheet()`, the first of `modify` and `replace` in `sheet()` applies, and without `sheet()` a mode applies to the first worksheet. A worksheet name Excel refuses (over 31 characters, containing `: \ / ? * [ ]`, or beginning or ending with an apostrophe) is error 9901, and with `sheet()` an existing file that is not a workbook is error 603, as in `export excel`.
- Cell formats follow `export excel`: `m/d/yy` for dates, `m/d/yy h:mm` for datetimes, `h:mm:ss AM/PM` for `%tc` formats that begin with an hour, minute or am/pm code; `0.00` for `%9.2f`, `#,##0.00` for `%9.2fc`, `#,##0` for any `%gc`, `0.00E+00` for `%9.2e`, and `0` for every other numeric format (so `%9.0g` shows 1234.57 as 1235). Blank missing cells keep the column's format; under a numeric `missing()` and under `keepcellfmt`, only `%t` variables receive formats.

For a new workbook, or when replacing a whole workbook, `compat(export)` selects Stata's own `export excel`, including its `locale()` diagnostics, date representations and cell-length rules. The plugin writes Unicode independent of `locale()` and reports this choice if a locale was requested. Existing workbook edits use the plugin. In compatibility mode an existing destination without whole-workbook `replace` returns 602.

The plugin identifies columns where these representations differ. An explicit `datestring()` writes text instead. With `keepcellfmt`, date variables still receive the appropriate date format.

| Stata input | Plugin representation | Stata's Excel representation |
|---|---|---|
| `%td` and regular period formats | Date serial, using period start | Date serial |
| `%-td` and `%-tc` | Date or datetime serial | Stata number with format `0` |
| `%tC` in XLS | Clock converted with `cofC()`, then fractional days | May leave the unconverted clock value |
| `%tb` | Calendar date via `dofb()` | Empty text |
| `%tg` | Plain number | Datetime |
| `%tcHH:MM:SS.sss` and other fractional seconds | Fractional days with `yyyy-mm-dd hh:mm:ss.000` in XLSX or `m/d/yy h:mm` in XLS | Empty text |

- Long text: an Excel cell holds at most 32,767 characters. With longer strL text, `cexport excel` exits with error 109; `export excel` truncates it to 32,766 characters.

## Parquet

`cimport parquet` is a C reader for Apache Parquet files with the syntax of StataNow 19.5's `import parquet`: a column list, `describe` (with `r(N_rows)` and `r(n_columns)` and the same listing), `clear`, `rowrange()`, and `favormemory`. It doesn't need StataNow, Java, or the Arrow library. It stores each Parquet type as `import parquet` does, except for the width of some decimals.

Use `favormemory compat(import)` together to decode and load one selected column at a time. The reader processes that column's selected row groups together to preserve widths and dictionary order. This can reduce peak memory on wide files at the cost of speed. The Stata dataset and a full selected column must still fit. Using `favormemory` alone keeps parallel decoding.

The format support:

- **Footer and schema.** The Thrift compact-protocol footer, all physical types, logical types and the older converted types. Nested columns (groups, lists, maps, repeated fields) are listed by `describe` as `struct`, `list` or `map` and skipped with a note, as in Stata.
- **Pages.** All row groups, data pages version 1 and 2 (compressed or not), dictionary pages, and definition levels in the RLE/bit-packed hybrid or the old BIT_PACKED encoding.
- **Encodings.** PLAIN, PLAIN_DICTIONARY, RLE_DICTIONARY, RLE (booleans), DELTA_BINARY_PACKED, DELTA_LENGTH_BYTE_ARRAY, DELTA_BYTE_ARRAY, and BYTE_STREAM_SPLIT.
- **Compression.** Snappy, LZ4 (the Hadoop framing, a bare block, and LZ4_RAW), Gzip, Zstandard and Brotli. A damaged Brotli page fails with error 691 and Arrow's message, and the data in memory are kept. Neither command reads LZO; both fail with error 691.
- **Arrow metadata.** Files written by Arrow-based tools (pandas, pyarrow, polars) store their Arrow schema in the footer. As in Stata, a dictionary (categorical) column over text becomes a labeled numeric variable, large string and binary types are listed as `large_utf8` and `large_binary`, and durations are skipped as unsupported. A stored schema that can't be read fails with error 3900, as in Stata.

Values are stored as `import parquet` stores them:

- Integer types start from `byte` (8-bit and boolean), `int` (16-bit) or `long` (32-bit) and widen by one step when the largest value *in the row range* exceeds the type's maximum. A value below the type's minimum, such as -128 in an int8 column, is stored as missing. A 64-bit integer column is `long`, unless a value in the row range doesn't fit in a `long`; then every value is stored as text, the value's 64 bits in lowercase hexadecimal (`str16`).
- Float columns are `float`, or `double` when a value exceeds `c(maxfloat)`. NaN and infinities are missing. Doubles beyond Stata's largest value are stored unchanged.
- Dates are `long` with `%td`. Times of day are `double` milliseconds with no date format. Timestamps, including INT96, are `double` milliseconds with `%tc`; finer units are truncated toward zero, and the UTC flag is ignored.
- Decimals are text in Arrow's notation (`0.05`, `1E-10`), as wide as the precision plus two, or plus three when the scale equals the precision. `import parquet` uses two there too, which cuts the last digit of negative values: `-0.1234` in a `decimal(4,4)` column becomes `-0.123`.
- Strings are as wide as the longest value *in the whole column*, whatever the row range; past 2,045 bytes they are strL. Binary, fixed-length and enum columns are always strL.
- Dictionary columns are `byte`, `int` or `long` by the size of the column's dictionary (the dictionaries of all row groups, unified in order, including unused entries). Their value labels, named after the variable, modify any label of that name already in memory, and the display format is widened to the longest entry.
- Variable names keep letters, digits and underscores, drop leading digits, and are cut to 32 characters; an empty name becomes `v#`, `#` its position among the imported columns counting from 0, and if any two names would coincide, every variable is named `v0`, `v1`, .... A column whose name is a Stata reserved word, such as `in` or `byte`, fails with error 3598, as in Stata.
- An empty file (no rows) fails with error 3900, as does a `rowrange()` whose end is not an integer.

Only the selected columns, and only the row groups that the row range needs, are read, in parallel. The [published benchmarks](benchmarks/readme_profile/results.md) compare it with `import parquet`.

Option `fast` skips the copy that restores the data in memory after an error, and `snapshot` makes it with `preserve`, as for the other formats. `import parquet` itself always restores.

## FRED and Haver

`cimport fred`, `cimport haver`, and `cimport haverdirect` (and abbreviations such as `hav`, `have` and `haverd`) pass every argument to Stata's `import fred`, `import haver`, and `import haverdirect`, so the results are those of Stata's commands. As with those commands, FRED needs an API key, and Haver needs Haver Analytics' DLX library, which exists only on Windows. `snapshot` and `fast` do not apply.

## dBase

`cexport dbase` interprets `_n`, `_N` and observation subscripts in an `if` condition relative to the `in` range. For instance, `if _n<=2 in 5/10` selects rows 5 and 6. Subscripts in a restricted range must be deterministic. Draw random indices into a variable before using that variable as a subscript. The 255-variable limit counts the source variables before creating a selection marker. The 1,000,000,000-row limit counts selected records. Exceeding it returns error 901 before any file is opened for output.

`cexport dbase` writes dBase IV by default and dBase III with `version(3)`. As with `export dbase`, the dataset and the exported variables are limited to 255 variables and the exported variables to an observation width (`c(width)`) of 4,000 bytes; the record written can be longer (4,001 bytes for 200 doubles). Numeric field widths match `export dbase`, with one exception. Stata cuts off the last digit of very negative integers: bytes from -100 to -127, ints from -10,000, and longs from -1,000,000,000. `cexport` widens those fields by one column so the values are written in full.

As with `export dbase`, variable names have at most 10 characters (error 693), strings must be fixed-width with at most 254 bytes (error 693 for a strL, 108 for a longer string), and `%td` is the only `%t` format accepted (error 120); convert other dates first. `datafmt` takes only right-justified `%w.d` formats that end in `f`, `g` or `e`, such as `%9.2f`; comma, left-justified and decimal-comma formats are error 120.

`cimport dbase` skips records marked as deleted and says how many in a note. `import dbase` loads them like the others, so `_N` can differ. A date field that is not eight digits, such as `2024 1 1`, is missing in `cimport` and a date in `import dbase`.

## SAS, SPSS, and SAS XPORT

- **SAS:** reads .sas7bdat files with `bcat()` catalogs and `encoding()`, and accepts names and `if`/`in` before `using`, read as `import sas` reads them (exact, case-sensitive names; a hyphen separates names; unknown names ignored; r(111) without a match). The names and an `in` range are applied while reading. Exports write variable labels but no value labels and no catalog.
- **SPSS:** reads .sav and .zsav files with `encoding()`, and accepts names and `if`/`in` before `using`, read as `import spss` reads them (the same rules as SAS). The names and an `in` range are applied while reading. User-defined missing values and ranges become Stata missing values.
- **XPORT v5:** supports `member()` for files with several datasets, `novallabels`, and `describe`. Value labels are written to and read from a companion `formats.xpf` file. Every XPORT v5 file in a folder shares it: a second export with `replace` overwrites the first one's labels, and one without `replace` stops with error 602. Use one folder per file, or `vallabfile(sascode)`. Strings may have at most 200 bytes and nonzero numbers must lie between about 5e-79 and 9e74 in magnitude; other values stop the export with error 459, as in `export sasxport5`.
- **XPORT v8:** A nonempty companion file stops the import with error 4. Its contents remain in memory unless `snapshot` restores the original data.

Missing values and dates follow Stata's own handling for each format. For example, XPORT v5 imports keep SAS special missing values and SAS and XPORT v8 imports don't, just as with Stata's commands. SPSS and XPORT v8 exports write `%tC` values without leap seconds, and monthly, quarterly, weekly and half-yearly dates as the first day of the period with a matching date format, as `export spss` and `export sasxport8` do. When variable slots are scarce, SPSS, SAS and XPORT8 convert the date values directly while writing. An `if` condition still needs a slot for the sample marker.

A daily date does not survive an XPORT v8 round trip. As `export sasxport8` does, `cexport sasxport8` writes `%td` values, and the first days that stand for monthly, quarterly, weekly and half-yearly dates, in milliseconds with a date format (`DATE`, `MONTH` or `QTR`), and `cimport sasxport8`, as `import sasxport8`, keeps the numbers of the file under a `%td` format. After importing such a file, run `replace d = dofc(d)`. SAS counts days, so it does not read those values as dates either; to write days, give the variable a numeric format before exporting. Files from SAS hold days and need no conversion.

XPORT v8 files record the kind of a numeric display format but not its width: `%f` formats return as `%15.4g`, comma formats as `%20.0gc`, `%e` as `%15.4e`, and others as `%10.0g`, as with Stata's commands. XPORT v8 exports write numbers of about 9e74 and more as the largest transport number, 7.2e75, as `export sasxport8` does.

For SAS and SPSS imports, both closed and open-ended ranges are applied before `if`. For example, `if _n==1 in 5/l` selects the file's fifth observation.

An empty XPORT5 selection leaves the destination and companion files untouched even with `replace`. The default reports zero observations and omits `r(filename)`. With `compat(export)` the command stops with error 2000.

XPORT8 writes all selected observations by default. With `compat(export)` and either `if` or `in`, it follows Stata's sample rules. Rows with missing selected numeric values are excluded and any selected string variable excludes all rows. Both modes keep every row when there are no qualifiers.

As with Stata's commands, SPSS numeric formats are the display width plus three, COMMA for comma formats and E for `%e`. An XPORT v5 member is named after the file name, upper case, up to its first period and eight bytes, as written; XPORT v8 members are named `DATASET`. XPORT v5 names are upper case and at most eight bytes, and only value labels that variables use are written. A variable name that collides takes a numeric suffix (`ABCDEFG2`); a value-label name loses trailing digits (`lab1` is written as `LAB`), one that collides takes letters counting with A–J as digits (`a2` and `a3` become `A` and `AA`), and a SAS format name such as `date` becomes `USER`. Without `rename`, any other change is error 110 with the suggested names, variables first, as in `export sasxport5`.

The compiled readers and writers report format substitutions by column number in the following cases.

- Some long-string SAS and SPSS variables come with formats like `%2104s`, which Stata can't assign. `cimport` stores them as strL with `%9s`.
- For numeric SPSS variables in Z format, Stata assigns the string format `%8s`. `cimport` uses `%10.0g`.
- For business-calendar (`%tb`) variables, `export spss` writes a string format on a numeric variable, so its file reads back as garbled strings, and `export sasxport8` writes a `$8` format. `cexport` writes the business-day numbers as plain numbers.

## Shapefiles

`cimport shp` produces the same dataset as `import shp`. As in Stata, measure (M) values for shape types 28 and 31 are dropped on import, and exporting those shapes fails with error 3300.

## When an import or export fails

SAS, SPSS, XPORT, dBase and shapefile imports clear the data in memory before parsing the file. A read error can leave an empty dataset or, for XPORT v8, the contents of a companion file. Specify `snapshot` to restore the original data on failure. The compiled delimited text, Excel and Parquet readers protect the original data by default. See [Compatibility](COMPATIBILITY.md#when-a-command-fails) for `snapshot` and `fast`.

The compiled writers use temporary files in the destination directory and move them to the requested filenames after writing succeeds. When Stata handles the export, its file replacement rules apply. As with Stata's commands, `replace` turns a destination that is a symbolic link into a regular file and leaves the link's target unchanged, while `sheet(..., modify)` writes through the link to its target. A write-protected destination is not replaced, with the error code Stata's command gives (603 for delimited and Excel, 602 for SPSS, XPORT v8, dBase and shapefiles, 608 for XPORT v5, SAS and Parquet); unlike `export spss` and `export sasxport8`, `cexport` leaves that file in place. Exports containing several files, such as shapefiles and XPORT files with value labels, retain the originals until all new files are in place and restore them if an error occurs. A system crash can leave only some files replaced. If restoration fails, ctools retains the backups and reports their locations.

## Third-party code

SAS and SPSS support builds on [ReadStat](https://github.com/WizardMac/ReadStat) 1.1.9, and XLS import uses [libxls](https://github.com/libxls/libxls) 1.6.3. Both are compiled into the plugin. The Parquet reader and its Snappy, LZ4, Zstandard and Brotli decoders are ctools' own (the Zstandard and Brotli decoders follow RFC 8878 and RFC 7932, and the Brotli static dictionary is embedded); Gzip uses the bundled libdeflate. See [THIRD_PARTY_NOTICES](licenses/THIRD_PARTY_NOTICES) for licenses.
