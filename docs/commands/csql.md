# csql

Run SQL on the data in memory and on Parquet, CSV, JSON and Stata files,
through [DuckDB](https://duckdb.org), without Python, R or a database server.

`csql` is a new ctools command, not a replacement for a Stata command.

## Quick start

Install DuckDB once with `csql, install` before running this example.
Save any data you need first. Both commands with `clear` replace the
data in memory.

```stata
sysuse auto, clear
rename foreign origin
csql, query("SELECT origin, AVG(price) AS mean_price FROM stata GROUP BY origin") clear
list
```

## Overview

```
                      +-----------------------------+
 data in memory ----> |                             | ----> list (rows())
 other frames   ----> |   DuckDB, inside Stata:     | ----> data in memory (clear)
 'big.dta'      ----> |   filters, joins, GROUP BY, | ----> a frame (frame())
 '*.parquet'    ----> |   window functions; spills  | ----> new or replaced variables,
 '*.csv', JSON  ----> |   to disk past its memory   |       by _n (generate, replace)
 database file  ----> |   limit; open until close   | ----> .dta / .parquet /
                      +-----------------------------+       .csv / .json (saving())
```

DuckDB is an analytical SQL engine that runs inside the Stata process. It
reads only the columns (and, in Parquet files, the row groups) a query needs,
can use multiple threads up to the ctools limit, and moves joins,
aggregations and sorts that outgrow memory to disk. DuckDB can process
files much larger than memory and load only the result into Stata.

## Syntax

```text
csql [varlist] [if] [in] [using filename], query(sql) | file(filename) [args(values)
    clear frame(name [, replace]) generate replace saving(filename [, saveopts])
    scalar(names) local(names) matrix(name) explain rows(#) nolabel nodatetime
    strl(#) database(filename) readonly memory(limit) tempdir(path) threads(#)
    library(filename) noprogress verbose]

saveopts: replace partition(names) compression(name) rowgroupsize(#)

csql, close
csql, install [replace from(location) library(filename)]
csql, version [library(filename)]
```

The rows of the last statement are listed (`rows()`, 20 by default), loaded
with `clear` or into another frame with `frame()`, stored in the data in
memory with `generate` or `replace`, or saved with `saving()`; `scalar()`,
`local()` and `matrix()` put them in Stata objects. A one-row result that is
listed, loaded, stored or saved in one `.dta` file also leaves its columns in
`r()`. A varlist, `if` and `in` select what the table `stata`
has. See `help csql` for every option.

**Save a copy before using `clear`, `replace` or `frame(name, replace)`.**
An error can occur after a write. For a nonempty result, `csql` checks the
number of names in `scalar()` and `local()` and the types requested by
`scalar()` after it loads, saves or stores the rows. For example,
`SELECT 9 AS x, 'abc' AS y` with `clear scalar(a b)` returns error 109
because `y` is text. The result stays in memory and scalar `a` already
holds 9. Extract the first row in a separate query before replacing data
or overwriting files. Use `scalar(a)` for the first column alone or
`local(a b)` for both values as text.

## Tables

| In SQL | Reads |
| --- | --- |
| `stata` | the data in memory |
| `stata_n` | the data in memory, with the observation number `_n` first |
| `data` | the `using` file; the data in memory without one |
| `frames.name` | frame `name` (Stata 16 and later) |
| `stata_vars`, `stata_labels`, `stata_chars` | the variables, value labels and characteristics of the data in memory |
| `'file.dta'`, `read_dta('file.dta')` | a Stata dataset, formats 113–119, read in place |
| `'file.parquet'`, `read_parquet('dir/*.parquet')` | Parquet files; patterns read many |
| `'file.csv'`, `read_csv(...)` | delimited text |
| `'file.json'`, `read_json(...)` | JSON |

Anything else DuckDB reads works too: tables of a `database()` file,
`read_xlsx()`, files on the web or in S3 (DuckDB installs the extensions it
needs the first time).

If the dataset in memory exceeds 2,147,483,647 observations before
`if` or `in`, the tables `stata` and `stata_n` are unavailable.
You can still query files. Writing into that dataset with `generate` or
`replace`, or reading another frame above the limit, gives error 198.

## Examples

These are independent templates. For a complete example using Stata's
auto data, see [Quick start](#quick-start). Make sure [DuckDB is available](#installing-duckdb)
before starting. Load the variables named in each query against `stata`
or `stata_n`, and supply the files or frames it references. Save any
data you need first. The examples with `clear` replace the current data,
and the file-writing examples can overwrite existing output.

```stata template
* Aggregate a Parquet file larger than memory
csql using "transactions.parquet", query("SELECT firm_id, year, SUM(sales) AS sales FROM data GROUP BY firm_id, year") clear

* Join on firm_id, taking industry from firms.parquet
csql, query("SELECT a.*, b.industry FROM read_parquet('sales.parquet') a JOIN read_parquet('firms.parquet') b ON a.firm_id = b.firm_id") clear

* Join the data in memory with a Stata file, without loading the file
csql, query("SELECT s.*, f.industry FROM stata s LEFT JOIN 'firms.dta' f USING (firm_id)") clear

* Subset a big .dta file
csql using "panel.dta", query("SELECT id, year, wage FROM data WHERE year >= 2010") clear

* Convert a folder of CSV files to one Parquet file, larger than memory if need be
csql, query("SELECT * FROM read_csv('raw/*.csv')") saving("all.parquet", replace)

* Keep tables between calls: in the session, or in a file
csql, query("CREATE TEMP TABLE firms AS FROM 'firms.dta'")
csql, query("SELECT industry, count(*) FROM firms GROUP BY ALL")
csql, database("work.duckdb") query("CREATE OR REPLACE TABLE firms AS FROM 'firms.dta'")

* Window functions and as-of joins into new variables, by observation
csql, query("SELECT _n, avg(wage) OVER (PARTITION BY firm ORDER BY year ROWS 2 PRECEDING) AS ma3 FROM stata_n") generate
csql, query("SELECT s._n, p.price FROM stata_n s ASOF JOIN 'prices.parquet' p ON s.ticker = p.ticker AND s.date >= p.date") generate

* Replace values in some observations
csql, query("SELECT _n, wage * 1.03 AS wage FROM stata_n WHERE year = 2020") replace

* In Stata 16 or later, join to firms and create the frame merged
csql, query("SELECT s.*, f.industry FROM stata s JOIN frames.firms f USING (firm_id)") frame(merged)

* Values bound to parameters, results into Stata objects
csql, query("SELECT count(*), avg(wage) FROM 'panel.dta' WHERE year = ?") args(2020) scalar(n mean)
csql, query("SELECT industry, avg(wage), avg(hours) FROM stata GROUP BY ALL ORDER BY 1") matrix(M)

* One .dta (or Parquet) file per value; COPY to .dta inside a script. replace keeps
* the files of values that are no longer in the result: delete the folder first.
* compress the data before partitioning: a float year gives year=2020.0
csql, query("SELECT * FROM 'panel.parquet'") saving(byyear.dta, partition(year) replace)
csql, query("COPY (SELECT * FROM stata WHERE year > 2010) TO 'recent.dta'; SELECT count(*) FROM 'recent.dta'")

* Stata's functions in SQL; how a query runs
csql, query("SELECT mofd(date) AS ym, count(*) FROM stata GROUP BY ALL") clear
csql, query("SELECT firm, avg(wage) FROM stata GROUP BY ALL") explain

* End the session and discard temporary tables and settings
csql, close
```

Names that are SQL keywords (`foreign`, `order`, ...) must be quoted, and the
SQL then goes in compound quotes: ``query(`"SELECT "foreign" FROM stata"')``.
Stata expands `$` and backquoted macros before `csql` sees the SQL; `file()`
reads SQL that is not expanded.

## The session

DuckDB stays open from the first `csql` call of a Stata session until
`csql, close`. Tables, views, settings, `SET VARIABLE`s, attached databases,
extensions and secrets made by one call are there for the next, and calls
after the first take milliseconds. `stata`, `stata_n` and `data` always mean
the data of the call that reads them, so a view of `stata` reads the data in
memory of each later call; nothing of the data in memory or of a `.dta` file
is kept between calls. This holds beside a table so named in `database()`, the
session or an attached database: write that one with its database, as in
`work.data` (`memory.data` for one of the session), also to drop it or to
insert into it. A call whose SQL does not use the name alone leaves it to the
table, for views of the database that read it; in other calls such views read
the data of the call, and a note says so. Your own temporary table or view with
one of these names keeps it, also with a note. `database()` attaches its file for the call only, and
`memory()` sets the limit for the call only.

## Storing rows in the data

`generate` and `replace` put the rows of the last statement into the data in
memory without loading anything: each row goes into the observation its
column `_n` names (select it from `stata_n`), so the rows may come from window
functions, joins, filters and aggregates in any order. `_n` must be a whole
number from 1 to `_N`, at most once per observation. A violation stops the
command before any values are written.

If storage fails after `replace` has begun, `csql` drops newly created
variables. Existing variables may retain changed storage types or some
new values. A later error in `scalar()` or `local()` leaves the completed
write in place, including any new variables. Rolling back a DuckDB
transaction cannot undo changes to Stata data or files.

New variables are typed and labeled as a load with `clear` would make them;
observations without a row are missing. `replace` also overwrites existing
variables in the observations the rows name, keeping their formats and
labels and promoting (never demoting) their storage type; their other
observations keep their values. The data stay sorted unless a sort variable
is replaced. SQL has a single `NULL`, so a replaced variable's extended
missing values (`.a`–`.z`) come back as `.`.

## Frames

In Stata 16 and later, `frames.name` in SQL reads frame `name`: frames other
than the current one are copied into DuckDB for the call (the plugin
interface reads only the current frame), and `frames.<current>` is the data in
memory itself. Use `frame(name)` with a new name to keep all existing
frames intact. `frame(name, replace)` can overwrite an existing frame,
including the current frame if you name it.

## Labels, notes and characteristics, in .dta and Parquet files

A result takes the data label, notes and characteristics of the first source
the query read, and each variable's from the source variable it takes its
label from. `_dta[csql_query]` holds the last statement and
`_dta[csql_duckdb]` the DuckDB version (earlier statements, which may hold
secrets, are not kept). Parquet files `csql` writes carry the whole description
in the keys [parqit](https://github.com/reisportela/parqit) uses
(`parqit.schema`, `parqit.vallabs`, `parqit.chars`, `parqit.dtalabel`), and
`csql` reads those keys from the Parquet files a query names, so Parquet files
from either tool keep their Stata labels in both.

## Stata functions in SQL

`mdy()`, `ym()`, `yq()`, `yh()`, `yw()`, `dofm()`, `dofq()`, `dofh()`,
`dofw()`, `mofd()`, `qofd()`, `hofd()`, `wofd()` with Stata's rules (weeks as
Stata counts them), and `normal()`, `normalden()`, `invnormal()`, `ttail()`,
`invttail()`, `chi2()`, `chi2tail()`, `invchi2()`, `invchi2tail()`, `F()`,
`Ftail()`, `invF()`, `invFtail()`, which csql computes and which agree with
Stata's to about 13 significant digits or better. Variables with a `%tm`,
`%tq`, `%th` or `%tw` format read as the `DATE` their period starts on and come
back as periods (`nodatetime` keeps them numbers).

## Types, labels and formats

The data in memory and `.dta` files read as `TINYINT`, `SMALLINT`, `INTEGER`,
`FLOAT`, `DOUBLE` and `VARCHAR`; `%td` and `%tc` variables as `DATE` and
`TIMESTAMP`, and `%tm`, `%tq`, `%th` and `%tw` variables as the `DATE` their
period starts on (unless `nodatetime`). Missing values (`.`, `.a`–`.z`) are `NULL`;
strings are never `NULL` (`""` is the empty string). SQL compares names
without regard to case, so a variable whose name differs from an earlier one
only in case (`X` after `x`) reads as `X_2`.

Results get the narrowest Stata type that holds their values, as `compress`
would: integers as `byte`/`int`/`long` by range, else `double`; `DATE` as
`long` `%td`; `TIMESTAMP` as `double` `%tc`; `VARCHAR` as `str#` or `strL`;
`BLOB` as binary `strL`; `ENUM` as integer codes with a value label. Lists,
structs, maps, intervals and UUIDs become text. A result column with the name
of a variable the query read takes its variable label, display format and,
for integers, its value label (`nolabel` turns this off). Invalid Stata names
are changed and keep the original as the variable label.

An `ENUM`'s value label has the column's name. When two value labels would
share a name (an `ENUM` named like an inherited label, or labels of the same
name but different contents from two sources), the inherited label, or the
one from the first column that uses it, keeps the name and the other gets
`name_1` (then `name_2`, ...), a name no other label has. Same-named labels
with the same contents are written once.

Integers beyond 2^53 lose precision as `double`; NaN, infinities, `DOUBLE`
values beyond `c(maxdouble)` and `FLOAT` values beyond `c(maxfloat)` become
missing. `csql` reports how many values each affects.

## Speed

The [README benchmark](../benchmarks/readme_profile/results.md) compares
`csql` with `collapse (count)` on 1M, 10M and 25M observations in memory.
Both return one row per firm, sorted by firm, with a count of nonmissing
outcomes. This comparison includes writing the result back to Stata.

A query runs on several threads and reads only the columns (and, in Parquet
files, the row groups) it needs, so filters, aggregates and window functions
over files avoid loading them. Loading a whole
file into Stata is bound by Stata's `use`, which `csql` calls on the `.dta` file
it writes: to load every row of a `.dta` file, `use` is faster. For a new
variable that is a simple function of others, use `generate` or `cgenerate`.

## How it works

Invalid UTF-8 causes an error identifying the variable. Strings and labels of
`.dta` files in formats 113–117 (Stata 13 and older, and `saveold`) that are not
valid UTF-8 are read as Windows-1252 (Latin-1) and converted. A damaged `.dta`
file causes error 610. If any variable in
memory is a `strL`, DuckDB uses one thread for every query, even one that reads
only files: drop the `strL` variables, or query from an empty dataset, to use
`threads()`. `strL` variables in `.dta` files and in other frames do not limit
the query. A fractional `%td`, `%tm`, `%tq`, `%th` or `%tw`
value, or a date outside the range of SQL dates, stops the query: `nodatetime`
reads such variables as numbers. `local()` preserves
integer text exactly; scalars still have Stata's double precision limit.
Partitioned `.dta` output supports up to 16 columns and percent-encodes
uppercase letters and filesystem-sensitive bytes in folder values.

`csql` loads the official DuckDB library through its C API. It registers the
data in memory and the `.dta` reader as table functions that read only the
requested columns, decode in parallel, and keep row order. The rows of the last
statement are measured once (integer ranges, string lengths) and written by
ctools' parallel `.dta` writer, which Stata then loads with `use`; Parquet,
CSV and JSON results are written by DuckDB's `COPY` as they are produced.
Break interrupts a running query and leaves the data in memory, the
`saving()` file (each file of a `partition()` folder is written on its own)
and the table a statement was changing as they were. A `COPY` written in the
query can have written its file when Break stops it. See the [developer
guide](../development/COMMANDS.md#sql-through-duckdb-csql).

## Installing DuckDB

The library is not in the ctools package (it is 60–100 MB per platform).
`csql, install` downloads the pinned DuckDB release for the platform from
[github.com/duckdb/duckdb/releases](https://github.com/duckdb/duckdb/releases/tag/v2.0.1),
checks its SHA-256 checksum, and saves the library in PLUS. Without internet
access, download `duckdb-shared-libs-<platform>.tar.gz` elsewhere and use
`csql, install from(folder)`. Another DuckDB (1.1 or later) works through
`library()` or `global CSQL_DUCKDB`.

DuckDB's Linux library needs glibc 2.25 and GCC 6's C++ runtime or newer (RHEL
8, Ubuntu 18.04 and later; not CentOS 7); its macOS library needs macOS 11.

## Related commands

[parqit](https://github.com/reisportela/parqit), by Miguel Portela, Rute
Costa, Paulo Guimarães, and Marta Silva, provides a Stata-style interface to
DuckDB. `csql` accepts SQL directly. Both use the same Parquet metadata keys
for Stata labels and formats. The `csql` metadata reader has been tested with
fixtures using parqit's layout; direct interoperability with files produced
by parqit has not been tested.

## Citation

Raasveldt, M., and H. Mühleisen. 2019. DuckDB: An embeddable analytical
database. *Proceedings of the 2019 International Conference on Management of
Data (SIGMOD '19)*, 1981–1984. https://doi.org/10.1145/3299869.3320212
