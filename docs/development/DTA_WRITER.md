# Writing .dta files from the plugin

[Developer guide](README.md) · [Style](STYLE.md)

`src/formats/ctools_dta.c` writes a complete dataset in format 118, or 119 above
32,767 variables. The ado then loads it with `use, clear`. This page explains
when to use the writer, which facts of the file format it relies on, how it
works and what the ado must do around it. The last section covers reading
`.dta` files.

## When to use it

The file route gives a command what the SPI cannot do: strL values of any
length, binary ones included, new variables of any storage type, variable and
value labels, formats, characteristics, notes, the data label and a sort marker.

It is slower than the SPI for data the SPI can write. Storing existing numeric
or `str#` variables through the SPI is 3.5 to 6 times faster than `use` loads
them. To compare on another machine, `use` a file written by `dta bench` (see
[Testing](#testing)) and read `r(time_store)` of a `csort` of the same data. Use
the writer when the output has strL values, or when a new dataset needs
descriptions the SPI cannot write.

| Command | Use of the writer |
|---|---|
| `cimport delimited, tempdta` | The whole dataset (`cimport fulldta`), or its strL columns (`cimport strldta`) |
| `cmerge, tempdta` | The merged dataset when a strL variable is involved |
| `csql` | Results that replace the data, and `COPY ... TO 'x.dta'` |
| `csort` with a strL variable | None: runs native `sort`. Stata moves only an 8-byte reference per strL value, so `use` of a sorted file would cost as much as the sort. |
| `cwinsor`, `cinterpolate`, predictions | None: they write numeric values in place |

### What the SPI cannot do

| Limitation | What commands do instead |
|---|---|
| `SF_sstore` on a strL returns 0 and stores nothing | `cimport` passes the positions of strL values to Mata through a frame (`_cimport_read_blobmem`, Stata 16 or later) or writes the values to a short-lived file (`_cimport_read_blobs`); with `tempdta` it uses a `.dta`. `cio` imports store strL values one at a time with `st_sstore`. `cmerge` runs `merge` unless `tempdta` is given. |
| The string loader accepts text up to 2,045 bytes | `_ctools_strlkey` replaces longer or binary keys by numbers; readers for binary data are separate |
| Every value is a double, and the plugin cannot create variables | The ado runs `set obs` and creates the variables, with `st_addvar` |
| No value labels, characteristics or data label | One plugin call per label (`cio label`); a Mata-built empty file for the data label (`_cio_label_stub`) |

## Format facts

These facts were checked against files Stata 19 wrote and against hand-built
files that Stata 19 loaded or rejected. `use` of our files has been tested on
Stata 19 only.

### Layout (format 118, little-endian "LSF")

```
<stata_dta><header><release>118</release><byteorder>LSF</byteorder>
  <K>u16</K><N>u64</N><label>u16 n, n bytes</label><timestamp>u8 n (0 or 17), n bytes</timestamp></header>
<map>14 × u64 file offsets</map>
<variable_types>K × u16</variable_types>
<varnames>K × 129 bytes</varnames>
<sortlist>(K+1) × u16, 1-based variable numbers, 0-terminated</sortlist>
<formats>K × 57 bytes</formats>
<value_label_names>K × 129 bytes</value_label_names>
<variable_labels>K × 321 bytes</variable_labels>
<characteristics>{ <ch> u32 n, varname[129], charname[129], text with terminating 0 </ch> }</characteristics>
<data>N records of W bytes, fields packed in variable order, no alignment</data>
<strls>{ "GSO" u32 v, u64 o, u8 t, u32 n, n bytes }</strls>
<value_labels>{ <lbl> u32 n, name[129], 3 pad, table </lbl> }</value_labels>
</stata_dta>
```

- Format 119 differs in three places: K is u32, sortlist entries are u32,
  and a strL cell packs v in 3 bytes and o in 5 (118 uses 2 and 6).
- Type codes: `str1`..`str2045` = 1..2045, strL = 32768, double = 65526,
  float = 65527, long = 65528, int = 65529, byte = 65530.
- Default formats: byte and int `%8.0g`, long `%12.0g`, float `%9.0g`, double
  `%10.0g`, `str#` `%#s` with a minimum of `%9s`, strL `%9s`.
- `str#` cells are NUL-padded. A value of full width has no terminator.
- Notes are characteristics: `var[note0]` holds the count and
  `var[note1]`… hold the text.
- The value label table is `u32 count, u32 textlen, u32 offsets[count],
  i32 values[count], text`. Stata writes the entries sorted by value, and so
  does the writer. Whether `use` accepts unsorted tables is not known.
- The timestamp may be empty. Stata leaves arbitrary bytes after the sortlist's
  terminating 0; the writer writes zeros.

### Missing values

| Type | Valid range | `.` | `.a` … `.z` |
|---|---|---|---|
| byte | −127..100 | 101 | 102..127 |
| int | −32,767..32,740 | 32,741 | 32,742..32,767 |
| long | −2,147,483,647..2,147,483,620 | 2,147,483,621 | +1 each |
| float | ±1.70141173319e38 | 0x7F000000 | +0x800 each |
| double | ±8.98846567431157e307 | 0x7FE0000000000000 | +2^40 each |

Stata's double range is symmetric: `c(mindouble)` is −8.98846567431157e307,
not −DBL_MAX. A file can hold −1.797e308 and `use` loads it, but the value
lies outside what Stata itself produces.

The writer reduces each missing value to an index, 0 for `.` and 1 to 26 for
`.a` to `.z`, and encodes it in the target type. NaN, ±Inf, values of 2^1023 or
more in magnitude and any other bit pattern at or above 2^1023 become `.`.

### The strL rule

This rule shapes the design. Each strL cell holds a position (v,o): variable and
observation. Stata reads the strls section in step with the cells, in row-major
order: observation by observation, and variable by variable within each. A cell
is one of:

1. `(0,0)`, an empty string;
2. its own position: then the next GSO in the strls section must carry exactly
   that key;
3. an earlier position in row-major order, belonging to a strL variable whose
   GSO is already defined. This cross-link shares one stored value.

| Probe | Result |
|---|---|
| A cell in variable 2 pointing to (1,1) in the same observation (sharing across variables) | loaded |
| A cell pointing to an earlier observation of a later variable, (1,2) → (2,1) | loaded |
| Cells of later observations pointing to (1,1) (what Stata writes for shared values) | loaded |
| GSOs in reverse order, or ordered variable by variable | rejected: "obs/var contained unexpected values" |
| A pointer to a later observation, or to a later variable of the same observation | rejected: "crosslink a strl to another strl that had not yet been defined" |
| A pointer to a numeric variable's position | rejected: "crosslink a strl to a non-strl variable" |
| A GSO whose own cell does not reference it, or an extra unreferenced GSO | rejected |
| A self-referencing cell with no GSO | rejected: "marker for the start of a strL was not found" |

GSO type 130 is text, stored with its terminating 0 counted in n. Type 129 is
binary, stored exactly.

### Sort marker

Stata trusts the sortlist without checking it. A file that claims
`sorted by x` with unsorted data loads as sorted, and later `by`, `merge` and
`tsset` results are silently wrong. Set it only for an order the plugin has
established.

## The writer

### Module and API

`src/formats/ctools_dta.h` declares `ctools_dta_write()` and documents the
types. The writer never calls the SPI and never copies a whole column.

- A caller fills a `ctools_dta_spec`: row count, columns, labels,
  characteristics, sort list and threads. `ctools_dta_spec_init()` sets the
  defaults.
- Each column names its storage type and its source: doubles, C strings,
  fixed-width slots, byte spans, or a producer. Use spans for binary or long
  strL values. A `str#` width of 0 means the longest value.
- An optional `rows` map per column gathers output rows from source rows, so a
  merge can read master and using columns through different maps. A negative
  entry gives `.` or `""`.
- `CTOOLS_DTA_COL_TEXT` promises that no value holds a NUL byte, which saves
  scanning them.
- On failure, `ctools_dta_result.message` says why, with the variable and
  observation where that applies.

```c
ctools_dta_column cols[2] = {
    {.name = "id", .type = CTOOLS_DTA_LONG, .source = CTOOLS_DTA_SRC_F64, .data = ids},
    {.name = "text", .type = CTOOLS_DTA_STRL, .source = CTOOLS_DTA_SRC_SPAN, .data = spans},
};
ctools_dta_spec spec;
ctools_dta_spec_init(&spec);
spec.nobs = n;
spec.ncols = 2;
spec.cols = cols;
spec.temporary = 1;              /* a short-lived tempfile */
ctools_dta_result res;
int rc = ctools_dta_write(path, &spec, &res);
```

A producer supplies rows in groups. `fill` runs on worker threads, for several
groups at once, and `release` runs once for every successful fill. All data
records come before all strL values in the file, so a group with strL columns is
needed twice. The writer keeps groups in memory up to `keep_bytes` (1 GiB by
default), judged by the producer's `bytes` estimates, and fills the others
again.

### Pipeline

Every pass is split by rows, not by columns, because of the strL rule.

1. **Sharing**, for columns with `CTOOLS_DTA_COL_SHARE`: find the first output
   row that reads each source row (see [below](#sharing-strl-values)).
2. **Plan**, only for in-memory columns that need it: the longest value of each
   `str#` column of width 0, and the strL bytes of each range of 65,536 rows.
3. **Header and metadata**, about 640 bytes per variable, with the map zeroed.
4. **Data units** of about 1 MiB, or the producer's groups. A worker encodes
   column by column. strL cells are computed, not looked up.
5. **strL units** of about 4 MiB, or the producer's groups, in row-major order.
   Values of 64 KiB or more are written from source memory without a copy.
6. **Value labels and the closing tag.** Then the map is patched in place.

### Threads and I/O

- **One thread appends, the pool encodes.** On NTFS, one thread appending in
  order writes a file faster than several threads writing at different
  offsets. The pool builds a wave of units while the appending thread writes
  the wave before it. Two sets of reusable buffers alternate.
- **Four encoders for in-memory columns** (`DTA_IO_WAVE_UNITS`). Encoding
  outruns the append, and more encoders only take memory bandwidth from it:
  1.6 GB of doubles took 0.49 s with 4 encoders and 0.54 s with 16.
  `dta bench 20000000 10 double 16` writes this file; change the constant to
  compare. Producer passes, and all columns once any of them is gathered through
  `rows`, use every thread, because random reads wait on memory.
- **Files are written in pieces of at most 4 MiB**, without reserving the size
  first and without a flush. On Windows, `spec.temporary` sets
  `FILE_ATTRIBUTE_TEMPORARY`, which asks the system to keep the file in cache.
- **Failures leave an existing file unchanged.** The writer fills a temporary
  file beside the target and renames it into place when it is complete
  ([Output files](RECOVERY.md#output-files)).

Return codes: 198 for an invalid spec, 459 for a value that does not fit its
type, 603 or 693 for the file, 608 for a read-only target, 920 for memory, or
the producer's own code.

### Sharing strL values

When `rows` repeats a source row, as in m:1 merges, `CTOOLS_DTA_COL_SHARE`
stores the value once. The first output row that reads it defines the value and
later ones point to it. Stata's own files do the same. Without sharing, the
file of a merge is larger and takes longer to load.

### Validation

Stata trusts the file, so the writer refuses these before it writes anything
(r(198)):

- invalid or duplicate variable names, reserved words included;
- a format that does not start with `%`, is longer than 56 bytes, or does not
  match the type. String formats end in `s`; numeric ones may only when
  they are date formats, such as `%tcHH:MM:SS.sss`;
- labels too long for their fields, and value labels on string variables;
- a sortlist with a repeated or out-of-range variable;
- a producer column with a row map, and producer groups that do not cover the
  rows in order;
- more than 32,767 variables in format 118, or more observations than a strL cell
  can number (2^48 in 118, 2^40 in 119);
- invalid characteristics, and two value labels with the same name.

While writing, it refuses a value label that labels a value twice (r(198)),
fractions and out-of-range values for integer types, values beyond the float
range, `str#` values longer than their width and strL values over 2,000,000,000
bytes (r(459)).

### Testing

`tests/stata/shared/io/dta_writer.do` drives the internal plugin command `dta`
(`src/formats/ctools_dta_plugin.c`):

| Call | What the test checks |
|---|---|
| `dta selftest` | Every storage type with all missing and boundary values, strLs of every kind, labels, notes and a sort marker, in both formats, at several sizes and thread counts |
| `dta save` | Random datasets written and read back, compared with `cf` and `describe` |
| `dta producer` | Producer groups beside an in-memory column, kept and filled again, each released |
| `dta error` | Refused specs, and that no file is left behind |
| `dta wide` | 32,768 variables as format 119 |
| `dta bench N K KIND THREADS` | No check: writes synthetic data (`double`, `byte`, `str16` or `strl40`) to local `__ctools_dta_path` and returns the time in local `__ctools_dta_seconds` |

The same file compares a CSV with strL columns against `import delimited` on
each of `cimport`'s routes. `global CTOOLS_cimport_fault "fulldta"` makes
`fulldta` decline, so that `strldta` runs. The `tempdta` route of `cmerge` is
tested in `tests/stata/shared/strl_across_commands.do`, and
`test_dta_keeps_target_on_failure_native` checks failed writes.

## Ado-side integration

```stata
tempfile __newcmd_path                  // the plugin reads the path from this local
clear                                   // if the result replaces the data
plugin call ctools_plugin, "newcmd write"
quietly use `"`__newcmd_path'"', clear
capture erase `"`__newcmd_path'"'
```

- Pass the path in a local, not in the plugin argument: it may hold spaces and
  Unicode.
- Drop what the result replaces before the plugin call, or `use` also pays to
  free it, which is slow for strLs. Do this only if the plugin no longer needs
  the data and a copy exists to restore them.
- Put labels, characteristics and the data label in the file, or save them
  before `use` and put them back, as `cmerge` does (`_cmerge_dta_meta_save`).
- `use` changes `c(filename)` and `c(filedate)`. Save and restore `S_FN` and
  `S_FNDATE`.
- `use` resets `c(changed)` to 0. Match the command you replace. Under
  `version 14.1`, setting labels or characteristics does not set it again, so
  `cimport` adds and drops a variable.
- Format 118 loads in Stata 14 and later. Format 119 needs Stata/MP 15 or later;
  check `c(maxvar)` before writing it.

Routes through a temporary `.dta` are opt-in (`tempdta`), because they write the
whole result to disk. `cimport` takes one only when the strL text is at least as
large as the other columns' data, and when memory holds nothing that `use` would
discard. It tries `fulldta`, then `strldta`, then the Mata transfer. `cmerge`
gains only on large merges.

## Reading .dta files

`src/formats/ctools_dta_schema.h` reads a format 118 or 119 file's description:
storage types, names, sort list, formats, labels, characteristics and the data
label. It can edit the description and write it back without observations. Fields
are copied byte for byte, so anything the code does not understand survives.

| Command | What it reads or writes |
|---|---|
| `creshape` | The description of the dataset, rewritten for the reshaped form. The values go through the SPI. See [Reshaping](COMMANDS.md#reshaping). |
| `cappend` | The description of each file, for `append` to apply, and then the records themselves (`cappend_read.c`). See [Appending](COMMANDS.md#appending-cappend). |
| `cencode` | Writes a long value label as a file without observations |
| `csql` | Scans whole files of formats 113 to 119 with a reader of its own (`csql_dta_scan.c`) |

`use` of a file without observations takes its sort list, and `set obs` keeps it.
A plugin that then writes the observations in that order leaves a sorted dataset
without a `sort`.

Reading data that are already in memory through a file does not pay, because the
round trip starts with `save`. Read them through the SPI.

## See also

- [Runtime and shared APIs](RUNTIME.md)
- [Recovery after an error or Break](RECOVERY.md)
- [Command internals](COMMANDS.md)
