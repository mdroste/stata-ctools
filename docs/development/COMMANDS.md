# Command internals

[Developer guide](README.md) · [Style](STYLE.md)

This page explains commands whose design is not clear from one source file. The
table shows where each command is described and which source header to read
first.

| Command | Described in | Read first |
|---------|--------------|------------|
| `cappend` | [Appending](#appending-cappend) | `src/cappend/cappend_impl.c` |
| `cbinscatter` | [HDFE solvers](REGRESSION.md#hdfe-solvers) (`absorb()`), [Recovery](RECOVERY.md) | `src/cbinscatter/cbinscatter_bins.h`, `cbinscatter_resid.h` |
| `ccollapse` | [Recovery](RECOVERY.md) | `src/ccollapse/ccollapse_impl.h`: its two calls |
| `cdistinct`, `chdfe` | [Counting values and transforming fixed effects](#counting-values-and-transforming-fixed-effects) | |
| `cegen` | | `src/cegen/cegen_impl.h`: its calls |
| `cencode`, `cdecode`, `cdestring` | [Recovery](RECOVERY.md) | `src/<command>/<command>_impl.c`: algorithm and argument format |
| `cfuzzyjoin` | [Fuzzy joins](#fuzzy-joins-cfuzzyjoin), [Recovery](RECOVERY.md) | `src/cfuzzyjoin/cfuzzyjoin_impl.h` |
| `cgenerate`, `creplace` | [Performance](PERFORMANCE.md) | `src/ctools_expr.h`, `src/cgenerate/cgenerate_impl.h` |
| `cgeonear` | [Geodetic nearest neighbors](#geodetic-nearest-neighbors-and-distances-cgeonear) | |
| `cimport`, `cexport` | [DTA writer](DTA_WRITER.md), [Recovery](RECOVERY.md), [file-format notes](../IO_PARITY.md) | `src/cimport/cimport_impl.c`, `src/cexport/cexport_impl.c`; other formats in `src/io/` and `src/formats/` |
| `cineq` | | `src/cineq/cineq_impl.h`: its five calls |
| `cinterpolate`, `crangejoin`, `csplit` | [Interpolation, splitting, and interval joins](#interpolation-splitting-and-interval-joins) | |
| `cjoinby`, `cmerge` | [Runtime](RUNTIME.md), [Recovery](RECOVERY.md) | `src/cjoinby/cjoinby_impl.c`, `src/cmerge/cmerge_impl.c`: their calls |
| `cpsmatch` | [Recovery](RECOVERY.md) | `src/cpsmatch/cpsmatch_impl.c`: `psmatch2`'s matching order |
| `crangestat` | [Recovery](RECOVERY.md) | `src/crangestat/crangestat_impl.h` |
| `creghdfe`, `civreghdfe`, `cppmlhdfe`, `cqreg`, `cregress`, `clogistic`, `cprobit` | [Regression internals](REGRESSION.md) | |
| `creshape` | [Reshaping](#reshaping) | |
| `csample`, `cbsample` | [Recovery](RECOVERY.md) | `src/csample/csample_impl.c`, `src/cbsample/cbsample_impl.c` |
| `csort` | [Runtime](RUNTIME.md), [Recovery](RECOVERY.md) | `src/csort/csort_impl.c`, `csort_stream.h` |
| `csql` | [SQL through DuckDB](#sql-through-duckdb-csql) | |
| `cstatsby` | [Results by group](#results-by-group-cstatsby) | |
| `csummarize` | [Summary statistics](#summary-statistics-csummarize) | |
| `ctsfill` | [Filling gaps](#filling-gaps-ctsfill) | |
| `cwinsor` | [Recovery](RECOVERY.md) | `src/cwinsor/cwinsor_impl.c`: `percentile_position()` has one rule for `by()` and another without it |

The short names `cgen`, `creg`, `csu`, `csum` and `csumm` pass their arguments on
to the full command. A command's Stata tests are in
`tests/stata/commands/<command>/`; C tests are in `tests/c/`. The generated
[command inventory](COMMAND_INVENTORY.md) lists the plugin's commands with their
cleanup functions, and `ctools_command_begin()` in `src/ctools_runtime.c` says
which calls may follow each other.

## Interpolation, splitting, and interval joins

`cinterpolate` sorts observation indices once, keeping the order of ties, then
scans each group. Linear mode keeps `ipolate`'s arithmetic and its optional
extrapolation beyond the end points. Cubic mode averages ties, keeps a rolling
window of four distinct x values and evaluates a Lagrange polynomial in the
middle interval only. It multiplies ratios, so large differences in x are never
cubed. Gaps without two x values on each side stay missing, and `cubic epolate`
is rejected. `cubic compat(cipolate)` runs the installed SSC `cipolate`, which
can take a duplicated x value twice and then returns a missing value.

`csplit` calls the plugin twice: `scan` finds the number and widths of the parts,
and `write` fills temporary variables. `crangejoin` calls it three times: `using`
keeps the using columns, `prepare` finds the matches from the grouping keys and
bounds, and `write` writes the joined dataset. With at most one match per
master row, the plugin writes only the new columns. When a row has multiple
matches, `prepare` copies the master before Stata resizes the dataset.
`rollback` can then restore the original rows after a failure. See
[Recovery](RECOVERY.md) and [Runtime](RUNTIME.md).

`cinterpolate` and `crangejoin` sort with `ctools_order_stable()`
(`src/ctools_order.h`), which skips data already in order, uses a radix sort for
large numeric keys and a parallel merge sort for strings or mixed keys, and
preserves extended missing values and the order of ties.

The tests compare the commands with `ipolate`, `split`, SSC `cipolate` and SSC
`rangejoin` 1.1.3, which needs `rangestat`. The commands themselves need none of
the SSC packages. Two C tests cover the shared code:

- `pytest -k test_split_tokens_native` checks in-place string storage with
  UndefinedBehaviorSanitizer and fails each allocation in turn.
  `CTOOLS_SANITIZERS=address,undefined` adds AddressSanitizer, as Linux CI does.
- `pytest -k test_order_parallel` checks the stable sort.

To time `cinterpolate`, `csplit` and `crangejoin` in two saved builds (folders
that hold a build's plugin and ado files):

```sh
python3 benchmarks/bench.py commands --baseline <build A> --candidate <build B> \
    --output temp/commands --run
```

This runs the builds in separate Stata processes in the order A, B, B, A, with a
clock that cannot jump backward, and writes `temp/commands/timings.csv`. Without
`--run` it prints the Stata commands instead; after running them, use
`python3 benchmarks/bench.py summarize-commands temp/commands --csv temp/commands/timings.csv`.

## Fuzzy joins (cfuzzyjoin)

Each subcommand reduces the number or cost of pairwise comparisons in a
different way.

- **Group.** `cfuzzyjoin_group.c` scans distinct strings in length order.
  For a pair of lengths that differ by `d`, any match in at most `k` edits
  needs at least `d` insertions. It can lose at most `k - d` bytes and
  `2k - d` adjacent byte pairs, and gain at most `k` bytes and `2k` pairs.
  Two 64-bit masks per string give lower bounds on these losses and gains.
  Hash collisions weaken the bounds. Surviving pairs in different components
  get the bounded Levenshtein calculation.
- **Match.** `cfuzzyjoin_match.c` indexes using rows by gram. For a master
  row whose posting lists total at least half the using row count, a linear
  scan of the dot products emits matches in using order. Sparse rows track
  visited indices and sort just the matches. A file weight that can give
  a zero contribution also requires tracking visits. For unweighted dense rows,
  squared norms of at most 65,535 guarantee that 16-bit sums suffice by
  Cauchy–Schwarz. The Jaccard filter compares squared scores with a rounding
  margin. The original formula scores every surviving candidate.
- **Link.** `cfuzzyjoin_link.c` removes perfect matches from the shared
  candidate list before scoring. With at least 512 unmatched masters and
  512 candidates in a block, the index of the first string field can
  amortize its 65,536 entries across many pairs. It applies when the first
  matching variable uses bigram scores. Each distinct using bigram contributes
  the full master count. The index fits within the workspace budget and
  applies to unblocked searches and `required()` blocks. Other searches
  count bigrams per pair. Score bounds preserve ties at the best score and
  exclude ties at `minscore()`.

Run `benchmarks/cfuzzyjoin.do cfuzzyjoin_performance 100 14000 3` to
exercise the dense scan and the block index. With 14,000 names per file on
Apple silicon, the best of three runs took 0.057 seconds for the bigram
join at threshold 0.6 and 0.041 seconds for linkage with `required(city)`.

## Geodetic nearest neighbors and distances (cgeonear)

`cgeonear` (`src/cgeonear/`) reproduces two of Robert Picard's commands:
`geonear` when it is given a using file (or `neighbors()`), and `geodist`
when it is given four coordinates. The wrapper picks the form with one
`syntax` call before either form parses its own options. The files:

| File | Purpose |
|------|---------|
| `cgeo_math.h/c` | The haversine and Vincenty formulas, and the math functions Stata uses |
| `cgeonear_tree.h/c` | Balanced k-d tree over the neighbor locations in three dimensions |
| `cgeonear_search.h/c` | The search of every base location; no SPI calls |
| `cgeonear_locs.c` | Base and neighbor locations as `geonear_prep_locations` makes them |
| `cgeonear_impl.c` | The plugin calls of the nearest-neighbor form |
| `cgeonear_dist.c` | The distance form (`cgeonear dist vars` and `cgeonear dist scalar`) |

`cgeonear` makes three or four plugin calls:

- `base`, in the master data: one location per identifier, in identifier
  order, and each observation's location.
- `using`, in a frame holding the three neighbor variables (on Stata 14 and
  15, in place of the preserved master).
- `compute`: in wide form, writes the new variables for every observation and
  frees everything; in long form, keeps the pairs.
- `store` (long form only): writes the pairs into a dataset the ado has set up
  with that many observations. The ado sorts it by baseid, distance and nborid
  while it has 0 observations, so that `set obs` keeps the sort marker.

In wide form, a result variable that exists already is kept, as `geonear`'s merge
keeps it: the plugin fills a temporary variable in its place, and `r(skipped)`
lists the names. `compat(geonear)` runs the installed `geonear`, which also
accepts `strL` neighbor identifiers.

When the three columns are numeric and complete and identifiers are strictly
increasing, the loaded columns become the location table directly. Otherwise
the plugin sorts by identifier and checks for conflicting coordinates within
each identifier.

`clear` frees what is held, and the runtime rejects calls out of order. Base
locations come first so that `geonear`'s errors come in its order (base data,
then the file, then the neighbor data, then r(2001)). The distance form keeps
nothing between calls; its scalars and macros are named `__cgeonear_d*` and
`cgeonear_d*`.

**Distances to the last digit.** The kernels repeat `geonear`'s and
`geodist`'s Stata expressions operation by operation, which needs three facts
about Stata, measured on StataNow 19.5 for Windows:

- Division binds tighter than multiplication: `a*b/c` is `a*(b/c)`, `a*b*c/d`
  is `(a*b)*(c/d)`, and `a*b/c/d` is `a*((b/c)/d)`. `x^2` is `x*x`.
- `tan(x)` is `sin(x)/cos(x)` and `asin(y)` is `atan(y/sqrt(1-y*y))`.
- `sin()`, `cos()` and `atan2()` are those of the Universal C Runtime
  (`ucrtbase.dll`), whose results differ from MinGW's in the last bit for 3%
  (sin, cos) to 33% (tan) of arguments; `atan()` is MinGW's (UCRT's differs in
  0.1%). `cgeo_math_init()` resolves the UCRT functions at run time.
  `atan2()` still differs from Stata's in 7 of 100,000 arguments.

Elsewhere the plugin and Stata share the system math library. Missing
coordinates, divisions by zero and Vincenty failures give the missing values
Stata would give: the kernels branch where Stata's expression would be missing
and `geodist` would replace it (both points on the equator), and report
non-convergence through a status. `geodist` without variables counts its
iterations one more than it runs them and reports a failure when it converges
on its last pass; the distance form reproduces both.

**The search.** Every point is placed on the unit sphere (great-circle
distances) or at its earth-centred position in km (the ellipsoid). A chord is
never longer than the surface path between its ends, so a chord bound from the
k-th nearest exact distance found so far keeps every neighbor that can still
be nearer. The bound (`chord_bound2()`) has margins for rounding and for
Vincenty's sub-millimetre error. On the ellipsoid nothing is pruned beyond
15,000 km, because Vincenty's formula is less exact near antipodes.

For a fixed number of neighbors, the search first keeps the shortest chords
and one extra chord. It computes exact distances for the retained points.
If the extra chord exceeds the bound for the worst retained distance, no
omitted point can change the result. Otherwise the search repeats with
exact distances, including all potential ties. Ranking uses exact distance
and then the rank of the identifier.

Long form keeps the first `nearcount()` candidates or every candidate within
`within()`, whichever is longer, then cuts at `limit()`. The default radius
is zero, so co-located neighbors qualify. With a positive radius the search
uses the chord shortlist only if `limit()` exceeds `nearcount()` by at most
one leaf. During an exact search the candidate list becomes a bounded heap
once it reaches the limit. Verbose mode reserves one extra candidate to
detect ties across the cutoff.

Bases are searched in parallel in the order of a Morton curve (consecutive
searches then share the tree's nodes in cache), each with its own heap and
candidate list; results are written by base, so they do not depend on the
thread count. The tree is built by median splits on the dimension of the
largest extent (Hoare partitioning, so runs of co-located points split
evenly). For more than 20,000 neighbors the top levels divide subtrees
among the available workers. `benchmarks/cgeonear.do` times wide and long
searches with 150,000 bases and either 750 or 100,000 neighbors.

**Tests.** `tests/c/commands/cgeonear_paths.c` compares the search with
brute force (the same exact distances, every neighbor) for both models and
forms, `nearcount()`, `within()` (also 0), `limit()`, `ignoreself`,
co-located points, grids with many equal distances, the poles and the date
line, trees built in parallel and one or four threads, and pins the kernels
to `geodist`'s results. In `tests/stata/commands/cgeonear/`, `parity.do`
compares the nearest-neighbor form with `geonear` and `distance.do` the
distance form with `geodist` (results, metadata, sort order, return codes,
`e(sample)`, messages). The other files cover existing outputs, long metadata,
diagnostics and `strL` identifiers. `tests/options.py` has a differential case
for every option.

## SQL through DuckDB (csql)

`csql` (`src/csql/`) runs SQL in DuckDB. ctools does not link DuckDB: the
plugin opens the official shared library by its full path at run time and
resolves the C API functions listed in `csql_api.h` (`CSQL_API_FUNCTIONS`;
optional ones may be missing in older releases). Types come from DuckDB's
header, vendored as `src/vendor/duckdb/duckdb.h`. The plugin stays a C build,
every other command works without DuckDB, and users can point `library()` at
another release. `csql, install` downloads the release archive the ado pins
(URL and SHA-256 in `_csql_release`), and `csql install` in the plugin checks
the checksum, unpacks the library from the `.tar.gz` with libdeflate and moves
it into place (`csql_install.c`).

The first call of a Stata session opens an in-memory database, the session,
and registers the table functions; the database stays open between calls
until `csql, close` (`csql_impl.c`). Each call sets the session's threads
(and, for the call only, `memory()`), attaches `database()` for the call and
makes it the default (`USE`, then `DETACH` at the end), creates the views
`stata`, `stata_n` and `data` (or drops the ones it has no data for), splits
the script with `duckdb_extract_statements`, runs every statement and sends the
rows of the last one to their destination. Between calls DuckDB's workers wait
idle; nothing of the data in memory or of a `.dta` file is kept, and the
table functions read `csql_ctx g_ctx`, which every call fills anew. A call
that fails rolls back an open transaction; a session DuckDB invalidated, or
one that no longer answers after Break, is closed. Loading another library
closes the session first (its handles belong to the old library's functions).

- **Temporary views.** `make_views` checks the six input names together in
  DuckDB's catalog. It replaces or drops a temporary view only if its object
  ID matches the one recorded when csql created it. A second lookup records
  the IDs of newly created views, including those created before a later
  definition failed. The session keeps the two prepared queries and
  executes each against the live catalog as needed. The three metadata
  views have fixed columns. For in-memory input alone, csql also reuses
  the other definitions when all six views belong to csql, no names
  conflict and the projected SQL names, order and types match. DuckDB
  binds the table functions afresh to read the current rows and metadata.
  With no input and no views to drop, setup skips both lookups.
- **Execution.** Statements run as pending results: the Stata thread executes
  DuckDB tasks one at a time and, between them, polls Break
  (`ctools_cancel_requested`, then `duckdb_interrupt`) and serves strL reads.
  When DuckDB has no runnable task, the Stata thread yields, then waits
  with an initial timeout of about 31 microseconds, doubling it up to 1 ms.
  A strL request wakes it immediately. The short initial wait limits the
  delay when another thread finishes the query.
  DuckDB clears an interrupt when a statement starts, so it is repeated at
  every poll until the statement ends, and no statement starts after a Break.
  A stopped scan reports an error, because an empty chunk would end its table
  and let the statement commit the rows read so far. The set-up statements of
  a call run without polls: one stopped halfway would leave a view or a
  setting undone.
- **Tables.** `__csql_stata()` (the data in memory, `csql_stata_scan.c`) and
  `read_dta()` with a replacement scan for `FROM 'file.dta'`
  (`csql_dta_scan.c`, formats 113–119, either byte order, file mapped into
  memory) share `csql_scan.c`. Both push projections down. The ado describes
  the data in memory (types, formats, labels) in a file the plugin reads
  (`csql_meta.c`), because the SPI does not report them. Worker threads read
  numeric and `str#` values through the SPI; strL values are read on the Stata
  thread, which serves the workers' requests.
- **Row order.** With `preserve_insertion_order` (DuckDB's default), a plain
  `SELECT`, filter or join reads a source that reports no batch order on one
  thread, and the C API has no way to report one. The first reader decodes
  one chunk while other DuckDB readers register. If it remains the only
  reader and more than one chunk remains, it decodes up to 32 chunks ahead
  on a private `ctools_persistent_pool` that the call releases at the end.
  For data in memory the reader alternates between two sets of 16 chunks.
  Workers decode one set while DuckDB consumes the other in order. If
  `LIMIT`, Break or an error stops a scan early, cleanup waits for outstanding
  reads before freeing the buffers, projection or bound column data.
  OpenMP teams on DuckDB's threads would outlive the call.
  Strings from a mapped `.dta` point into the mapping, which outlives the query.
  `benchmarks/csql.do` measures setup, scans, grouped counts and writes to
  Stata in a warm session, with result checks outside the timed calls.
- **Results.** Loads and `.dta` files use a materialized result, read chunk by
  chunk through `duckdb_result_get_chunk` so that DuckDB's copy is the only one;
  listings stream and keep only the rows shown. One parallel pass measures each
  column (integer range, longest string, NUL bytes) and fixes the Stata type.
  The workers in `ctools_dta_write` pull eight chunks per group for results
  with fewer than eight columns and one chunk otherwise. With one chunk,
  the writer can read a DOUBLE column directly if the measurement pass
  found no NULLs or values outside Stata's range. The producer holds those
  vectors and any strings until the writer releases the group. The ado
  loads the file with `use`. To time large results from a DuckDB table,
  memory and a file, run `do benchmarks/csql.do build 7 12 rows`.
  Parquet, CSV and JSON results go through `COPY (<last statement>) TO ...`.
  `ctools_output` publishes the file once the statement has ended without
  a Break, since `COPY` moves its own file into place before a Break in its
  last task is seen. For types csql cannot store, it casts the columns to
  `VARCHAR` by wrapping the last statement, which `csql_sql_last_statement`
  finds with the parser's quoting rules.
- **Metadata.** A result column takes the variable label, format and value
  label of a source variable whose SQL name it has, from the first source the
  statements bound, then from the frames copied in.
- **Storing into the data (`generate`, `replace`).** `stata_n` is
  `__csql_stata(obs := true)`, whose first column is `_n` (the scan's `lead`
  shifts the strL columns read on the Stata thread). The run keeps the last
  statement's materialized result in the session and checks that `_n` names
  each observation at most once. For a BIGINT column, the measurement pass
  checks for strictly increasing or decreasing observation numbers within
  each chunk. If the chunk ranges are disjoint, ordered in either direction
  and bounded by 1 and `_N`, validation is complete. Otherwise a
  separate pass checks every observation number and marks it in an atomic
  bitmap. New variables use the same types as a load. Existing variables
  can widen to hold new values. The plugin writes the plan in the metadata
  file's field format. The ado's `_csql_plan` defines the value labels
  (`st_vlmodify`), adds the variables (`st_addvar`, unfilled when every
  observation gets a value; `append` would clear the sort order) and recasts
  promoted ones. Workers in `csql store` read the checked BIGINT observation
  numbers directly from each chunk and write the values with `safestore`
  or `sstore`. With a million rows and 12 threads, a single double took
  6.6 ms to generate and 6.5 ms to replace in a warm session on Apple
  silicon (`do benchmarks/csql.do build 9 12 store`). The SPI cannot
  write strL, so strL values go to a file that `_csql_strls` stores
  with `st_sstore`. A replaced sort variable
  clears the sort order (a change Stata sees on observation 1, then put back),
  as `replace` would.
- **Frames.** The ado finds `frames.<name>` in the SQL (`_csql_frames_used`,
  Stata 16 and later) and, under `frame <name>:`, has `csql frame` copy each
  other frame into table `frames.main.<name>` of an attached in-memory
  catalog (the SPI reads only the current frame); `frames.<current frame>` is
  a view of `__csql_stata()`. The run drops the copies when it ends, and
  `csql discard` drops them after an error in the ado.
- **Selection.** `csql varlist if in` passes all variables, with `if` a
  marksample variable, to the plugin; `ctx->stata_cols` (the varlist) and
  `ctx->stata_obs` (the observations `SF_ifobs` selects) shape the table
  `stata`, whose row r reads observation `stata_obs[r]`.
- **Descriptions.** The ado's description of the data adds every value label
  in memory, the data label (`D`) and characteristics (`C`); the .dta reader
  parses the data label and characteristics too, and `stata_vars`,
  `stata_labels` and `stata_chars` (`csql_info.c`) list them. A result takes
  the data label and `_dta` characteristics of the first source read
  (`first_source`) and each column's characteristics from its source variable
  (`res_col.vsrc`); `_dta[csql_query]` is the last statement only.
  `csql_parquet_kv` writes the description into a Parquet `COPY` as
  `KV_METADATA` in parqit's keys; `load_parquet_meta` reads those keys
  (`parquet_kv_metadata`, the first file of a `glob`) from the Parquet files
  named in the script's string literals or the using file into sources in
  `ctx->files` (`csql_meta_parquet.c`, `csql_json.c`). Remote paths are
  skipped.
- **COPY to .dta.** A statement `COPY ... TO 'x.dta'` (or `FORMAT dta`) is
  found by `csql_sql_statements`/`csql_sql_copy` (the same lexer as the
  splitter) and written by csql's .dta path; `PARTITION_BY` makes a temporary
  table, its distinct values, and one `SELECT * EXCLUDE (...) WHERE ...` per
  folder `col=value`. `saving(x.dta, partition())` builds such a statement.
- **Parameters, first row, matrix.** `args()` values (a file the ado's
  `_csql_args` writes) are bound to every statement's parameters
  (`duckdb_nparams`); statements with parameters skip the cast wrapper, whose
  column types are not known before binding. The first row goes to
  `__csql_v<j>`/`_csql_t<j>` for `r()`, `scalar()` and `local()`.
  The `_csql_vkinds` entries distinguish numbers (`n`), text (`s`) and
  byte strings (`b`) that contain zeros or reach the `__csql_macrolen` limit
  and cannot be returned as macros.
  `matrix()` is an output mode writing doubles that `_csql_matrix` reads.
- **Stata functions, periods, progress, explain.** `csql_stata_fn.c` registers
  scalar function sets (dates exact; distributions by incomplete gamma/beta
  and safeguarded Newton, agreeing with Stata to about 1e-13). `%tm`, `%tq`,
  `%th`, `%tw` variables map to `DATE` (`CSQL_MAP_DATE_M`...); a `DATE` column
  whose source has such a format stores the period (`res_col.period`).
  `csql_execute` polls `duckdb_query_progress` (the connection sets
  `enable_progress_bar`; the database config does not take it) every five
  seconds. `explain` runs `EXPLAIN ANALYZE` and lists the plan text.

The tests in `tests/stata/commands/csql/` need a DuckDB library: install one with
`csql, install`, or set the environment variable `CSQL_DUCKDB` to its file. They
fail without one.

## Counting values and transforming fixed effects

`cdistinct` uses `src/cdistinct/cdistinct_impl.c`. Its ado wrapper marks the
sample and formats the count table. C counts exact distinct combinations
without changing Stata data or observation order.

`cdistinct` loads only selected keys. An unrestricted sample needs no
marker values, so the ado reserves the marker column without filling it.
For ordered inputs, workers count changes from the preceding row, including
across partition boundaries.

For one or two integer keys without missing values, `cdistinct`, `cegen tag()`
and unlabeled `cegen group()` can use one bit per possible tuple per partition. The product
of the key ranges must fit within the row count. Counting takes the union
of the bitmaps. For tagging, each partition starts with the union of all
earlier partitions and marks the first row that sets each remaining bit.
The order of execution cannot change which observation receives the tag.
For `group()`, bits in the union follow lexicographic key order. A tuple's
number is one plus the count of earlier set bits. Each word stores its
starting count separately so unused key combinations leave no gaps.

For other unordered keys, each worker builds an open-addressed hash table.
Each table holds at most 4,096 slots below 200,000 observations and 16,384
otherwise. If a table fills during counting or merging, workers insert
representatives into a shared table sized for the sample. Each slot holds
a row number and the high 32 bits of its hash. All hash matches require
exact comparisons, including missing codes and both signs of zero. If
the shared table exceeds the workspace budget or cannot be allocated,
the shared sorter orders the rows for counting.

`benchmarks/cdistinct.do` compares ordered, numeric, string, mixed,
and restricted samples against a separate frozen build.

On OpenMP builds, `_ctools_group` can rank repeated string or composite
keys with the same tuple tables as `ccollapse` once the selected sample
reaches 200,000 rows. For a single string key it first looks for a repeat
in a deterministic sample of 1,024 rows. If it finds none, it sorts
directly. The sample only chooses the algorithm. Both paths exclude
tuples with missing components and number the remaining IDs in key
order. Single numeric keys, label requests and keys that exceed the
table limits use the stable sort.

`chdfe` parses factor/time-series syntax in ado and uses C group IDs for
absorbed categories. Its C adapter builds a local `HDFE_State`, removes
singletons, prepares weights and slopes, computes absorbed degrees of freedom,
and calls the shared projection routines. Intercepts and slopes are separate
factors; slopes paired with an intercept are centered within their category.
Weights, slopes, and projection inputs are rescaled by powers of two to keep
squared norms in range; residuals are returned in the original units.
Projection columns are processed in pools. The default calls
`partial_out_columns()`, as `creghdfe` does (coefficient space for categorical
effects, the symmetric Kaczmarz/conjugate-gradient iteration otherwise);
`transform()` and `acceleration()` go through `partial_out_columns_options()`.

Each call frees its C allocations before returning. Result variables are added
only after all projections succeed. With `clear`, the original dataset is
retained until the replacement dataset is ready.
`tests/stata/commands/cdistinct/parity.do` and
`tests/stata/commands/chdfe/parity.do` compare results with the reference
commands and check outputs and error codes.

## Summary statistics (csummarize)

`csummarize` (`build/csummarize.ado`, `src/csummarize/`) computes every
statistic of `summarize` in C. The ado parses the statement, returns `r()` and
draws the output. `csu.ado`, `csum.ado` and `csumm.ado` pass their arguments
on. There is no fallback to `summarize`.

### Plugin calls

| Call | Phase before | What it does | Phase after |
|---|---|---|---|
| `csummarize run ...` | — | Reads the data, computes the results, and stores the first `rows=` of them in the matrix the ado made; with `rows=1` the last one only | phase 1 |
| `csummarize fetch from=# rows=#` | phase 1 | Stores later results in the matrix | phase 1 |
| `csummarize clear` | — | Frees the results | freed |

A result is a row of 8 statistics, 27 with `detail`, for each by-group and
column. The ado asks for 400 rows at a time, because Stata limits the size of
matrices, and for the last row alone when nothing is displayed (`c(noisily)`
is 0). `src/csummarize/csummarize_impl.h` documents the arguments and the
locals the plugin reads.

### Computation

One pass reads all variables, 256 rows at a time, in chunks of rows that the
workers take as they finish. It evaluates the `if` condition
(`src/ctools_expr.c`, always in exact mode), drops observations without
weight, and adds up sums, weights and extremes. Deviations need the mean, so
the values read are kept and a second pass over them adds up squares. At 1M
observations of 10 doubles (Apple M4 Pro, 12 threads) the first pass took
3.9 ms, most of it in the plugin interface's read function, and the
second 0.5 ms. Reading the values from Stata again would double the first.

`detail` runs two kinds of task side by side in its second pass:

- **Moments** (`cs_moments`): one worker per column, because `summarize` adds
  third and fourth powers in the order of the data in ordinary double
  precision.
- **Order statistics** (`src/csummarize/csummarize_order.c`): a sample gives up
  to 127 splitters, most of them near the nine percentiles. Workers find the
  bucket of every value and count the buckets, which locates every rank. Only
  the buckets that hold a wanted rank, a few percent of the values, are collected and
  selected from. The sample affects the time, not the result. Below
  8,192 values one worker selects from a copy.

### The same bits as summarize

The header of `src/csummarize/csummarize_internal.h` gives the arithmetic. It
was established by comparing candidate formulas with `summarize`'s results as
`%21x` on random data: sums are double-double sums of terms rounded to double,
`detail` groups the products differently from the plain call, and a weighted
percentile treats a cumulative weight within 1e-7 of the total as equal to its
target. When you change a kernel, keep the order of the operations. The number
of running sums (`CS_LANES`) is the same for every vector width, and chunks
depend on the data alone, so neither the CPU nor the number of threads changes
a result.

### The ado's part

- **Condition.** From 5,000 observations, `_csummarize_scan` checks that the
  condition's form suits the C grammar, and Stata turns its decimal literals
  into scalars. Otherwise `_csummarize_mark` has Stata evaluate it into a
  marker, under the by prefix, so that `_n` and subscripts count within groups.
- **By-groups.** The program is `byable(onecall)`. The plugin finds the groups
  (`src/ctools_bygroups.c`, shared with `cgenerate`) and computes all of them in
  one call. The ado then runs a `byable(recall)` subprogram under the same
  prefix, so Stata draws each group's header. With factor variables, whose
  levels depend on the group, each group is a call of its own.
- **Factor variables.** `fvexpand` names the terms with `set fvbase off`, as in
  `summarize`: only `ib.` makes a base. `_csummarize_columns` describes each
  term to the plugin as a product of variables and indicators, so no temporary
  variable is created; time-series operators go through `tsrevar`. Stata's
  `_ms_display` draws the row names. It shows value labels only for terms of
  `e(b)`, so the ado holds the user's estimates and posts the terms while it
  draws the table.
- **Formats.** `_csummarize_format`, `_csummarize_cell` and
  `_csummarize_count` hold `summarize`'s rules for display formats and for
  counts too wide for their columns.

### Files

| File | Contents |
|---|---|
| `csummarize_impl.c` | The plugin calls, the first pass, variances, by-groups |
| `csummarize_kernels.c`, `csummarize_kernels.inc` | The loops over the rows for 2 and 4 lanes |
| `csummarize_order.c` | Percentiles, smallest and largest values |
| `csummarize_internal.h` | The arithmetic and the types the parts share |

### Validation

`tests/stata/commands/csummarize/` compares every `r()` scalar with
`summarize` bit for bit and the output line by line
(`tests/stata/lib/csummarize_compare.do`). `test_csummarize_engine_native`
(`tests/c/commands/csummarize_engine.c`) compares the engine with a reference
that takes one value at a time, for several numbers of threads and vector
widths, and pins a hash of all results; `test_csummarize_memory_native` fails
every allocation in turn. `benchmarks/csummarize.do` times both commands.

## Reshaping

`creshape` (`src/creshape/`) replaces the whole dataset, like `cmerge` and
`crangejoin`, but its result has other variables as well as other
observations. The SPI moves values only, so the variables' descriptions
travel through a `.dta` file without observations.

### Plugin calls

| Call | Requires | Does | Afterwards |
|------|----------|------|------------|
| `creshape plan long\|wide string=# report=# xilist=# maxvar=# verbose=#` | — | Stages every variable of every observation (`ctools_rowstage`), reads the request from the ado's locals (`__creshape_vars`, `_i`, `_j`, `_jv`, `_xij`, `_xi`, `_atwl`), checks it and plans the result; returns `__creshape_N`, `__creshape_k`, or `__creshape_fallback` when the ado must run `reshape` (strL, strings too wide to stage) | phase 1 |
| `creshape schema` | phase 1 | Reads the template the ado saved (`__creshape_template`) and writes the result's description (`__creshape_schema`) | phase 2 |
| `creshape store` | phase 2 | Fills the result, prints reshape's summary table, frees the staged copy | phase 3, nothing kept |
| `creshape restore` | phase 1 or 2 | Writes the staged observations back in order (after the ado loaded the template and `set obs`) | freed |
| `creshape clear` | — | Frees everything | freed |

Between `plan` and a successful `store` the staged copy is the only copy of
the user's observations. `ctools_command_finish()` frees a command's state on
any nonzero return code, so `schema` and `store` report a failure in the local
`__creshape_rc` and return zero; the ado then loads the template again, sets
the observations and calls `restore`. `plan` fails with an ordinary return
code: nothing has changed yet. The wrapper holds Break (`nobreak`) from `plan`
to the end.

### The ado's part

```stata
mata: _creshape_describe()                         // names and str# widths of all variables
plugin call ctools_plugin *, "creshape plan ..."
drop in 1/l
save `"`__creshape_template'"', emptyok orphans    // the description; orphans keeps unattached labels
plugin call ctools_plugin, "creshape schema"
use `"`__creshape_schema'"', clear
mata: st_local("__added", strofreal(_st_addobs(`__creshape_N', 1))); st_updata(1)
plugin call ctools_plugin *, "creshape store"
```

The second argument of `_st_addobs()` leaves the new observations unfilled,
because the store writes every cell. If they cannot be added, `set obs` runs and
gives its error message.

The settings (`_dta[ReS_i]`, `_dta[ReS_j]`, `_dta[ReS_jv]`, `_dta[ReS_Xij]`,
`_dta[ReS_atwl]`, `_dta[ReS_str]`, `_dta[Res_Xi]`) are reshape's own
characteristics. For the basic syntax `_creshape_settings` writes them as
`reshape clear`, `reshape i`, `reshape j` and `reshape xij` would, and calls these
when their parser or error messages are needed (values listed in `j()`,
`atwl()`, a `j` of the other kind). Subcommands
that only declare, show or clear them are passed to `reshape`, as are data
declared in Stata 10 syntax (`_dta[ReS_ver]` is `v.1`).

`compat(reshape)` and datasets of more than 2,147,483,647 observations go to
`reshape` before anything is parsed, so that it sees the settings unchanged. With
an active `e(sample)` the wrapper holds the estimates and leaves the sample in the
data as a temporary variable. The plugin stages it with the others and leaves it
out of the result. After a failure it comes back with the original rows, and
`reshape` finds it when the wrapper hands the data over
([Recovery](RECOVERY.md)).

### Files

| File | Role |
|------|------|
| `creshape_impl.c` | The plugin calls, the state and its lifetime, messages of refused requests, the summary table |
| `creshape_names.c` | Names and `j` values as text (no Stata calls): `real()` of what a name can hold, numbers as Stata writes them in a macro, valid names, the name table |
| `creshape_plan.c` | The request from the ado's locals; for `long`, the `j` values from the names, each stub's variables and their string/numeric agreement; the xi variables; the result's variable list with name checks |
| `creshape_keys.c` | Everything that reads the staged rows: order by `i` (and `j`), uniqueness, the `j` values in long data, groups of `i`, the row of each (group, value) cell, constant xi variables |
| `creshape_scan.c` | What the rows say, read while they are staged: `j` values, order, runs of `i`, constant xi variables; the group and cell of each row |
| `creshape_schema.c` | The result's description from the template: types, formats, labels, characteristics, notes, the labels reshape sets aside for a round trip, the summary characteristics, the sort list |
| `creshape_store.c` | The parallel writers for long and wide results |
| `formats/ctools_dta_schema.{h,c}` | Read a format 118/119 file's description, edit it, write it with no observations; fields are copied byte for byte and value labels stay in their file encoding |

### Facts the design relies on

- **A sort marker without a sort.** `use` of a file without observations takes
  the file's sort list, adding observations to none keeps it, and SPI
  stores do not clear it. The description names the result as sorted by `i` (and
  `j`), and the store writes the observations in that order, so Stata never
  sorts them or checks the order, which costs a pass over the data even when
  they are sorted. The order must therefore be exactly Stata's (numbers as doubles
  with the missing values last in their order, strings by their bytes);
  `creshape_order_rows()` uses the shared sorter, and the suite sorts each
  result again and compares the order.
- **Rows are looked at once, while they are staged.**
  `ctools_rowstage_load_scan()` hands each tile to `creshape_scan_tile()` while it
  is in the cache. That notes for each row its `j` value, whether `i` changes and
  whether the carried (xi) variables do, and checks the order. Carried variables
  are staged once for each run of equal rows.
- **Wide data are not sorted.** For rows in order the groups are the runs of
  equal `i`, and the cell of a pair follows from its position. Other rows get the
  number of their group in key order: by rank for one whole-number `i`, by
  `ccollapse`'s grouping otherwise. Only unordered rows with values listed in
  `j()` are sorted (`creshape_order_rows()`, `creshape_wide_groups()`).
- **Stores.** As in `ctools_rowstage.c`, threads take 16 tiles of result
  observations at a time as they finish, and write every variable of a tile
  (about 64 KiB of records) before the next one. A tile gathers and prefetches
  its source rows first. See [Data transfer](DATA_TRANSFER_TILES.md).
- **`SF_error` prints SMCL literally; `SF_display` reads it.** Error text goes
  through `SF_error` so that it shows under `quietly`, and is turned into
  plain, wrapped lines first (`creshape_error_text()`). Neither function may
  be given a string that starts with a newline or holds one before its end:
  Stata then prints blank lines without end. One line per call.
- **What a variable of the result inherits** was measured against `reshape`
  with `favor(speed)`, StataNow's default; `creshape_schema.c` lists the
  rules at its top. Two of them are easy to miss: the notes of a stub's wide
  variables are gathered each text once and renumbered, and `label values`
  widens a display format to the longest label (in bytes), which reshape
  applies to the new `j`.
- **Differences** from `reshape` are listed in
  [the command guide](../commands/creshape.md#differences-from-reshape).

### Validation

`$CTOOLS_creshape_fault` fails the wrapper after the observations are dropped
(`template`), after the description is written (`schema`) or after the new
form is loaded and sized (`store`); `tests/stata/commands/creshape/` checks with
`_ctools_rb_case` that the data come back exactly, and compares `creshape`
with `reshape` in both directions on labelled, random and large datasets.
`tests/stata/shared/plugin_wire_arguments.do` checks that `schema` and `store` are refused
without a plan and that `clear` can be repeated.

## Filling gaps (ctsfill)

`ctsfill` (`build/ctsfill.ado`, `src/ctsfill/`) gives what `tsfill` gives: the
same observations, sort order, messages and return codes. The plugin finds the
gaps with `tsfill`'s own double arithmetic, in the same order of operations. Two
routes then add the observations: the *staged* route rewrites the dataset from a
copy in memory, and the *medium* route appends them and lets Stata sort. An empty
panel dataset succeeds, where `tsfill` stops with r(111).

### Plugin calls

| Call | Does | Afterwards |
|------|------|------------|
| `ctsfill plan ppos=# tpos=# ttype=# full=# delta=<scalar> stage=#` | Loads the panel and time variables only, orders them, finds the gaps, and returns the route (`ctsfill_route`), the added observations and the size of the result. Changes nothing in Stata. | phase 1 |
| `ctsfill write stage=1 tpos=# ppos=#` | Copies every observation, each value at its storage width (types in `__ctsfill_types`). `ctsfill_staged` is 0 when the data hold a `strL` or `str2045` or memory is short; the ado then takes the medium route. | phase 1 |
| `ctsfill write gen=#` | Writes the filled dataset after the ado has emptied and resized it. Reports a failure in `ctsfill_wrc`, returns 0 and keeps the copy. | phase 1; the copy is freed after a success |
| `ctsfill write restore=1` | Writes the original observations back; a failure keeps the copy for another try | phase 1 |
| `ctsfill write info=1` | Returns the number of observations held (`ctsfill_held`) | phase 1 |
| `ctsfill fill ppos=# tpos=# gpos=#` | Medium route, after `set obs`: writes panel, time and marker of the added observations at the end of the data | freed |
| `ctsfill clear` | Frees everything | freed |

All calls but `plan` and `clear` require phase 1. The calls that handle the copy are all
named `write` because the phase rules keep the state from `plan` through `write`.

### Routes

`plan` returns one of the first four routes, or `add`, for which the ado chooses
between staged and medium:

| Route | When | What the ado does |
|-------|------|-------------------|
| `error_full`, `error_repeated` | A missing time with `full`; a repeated time | Sorts, as `tsfill` does before it checks, then r(451) |
| `toomany` | More than 2,147,483,647 observations would result | r(901), data unchanged |
| `tsfill` | Times off the delta grid, an added time the storage type cannot hold, a delta that is not positive, `compat(tsfill)`, or too many observations for the plugin | Runs `tsfill` |
| `sort` | Nothing to add | Sorts, or nothing if the data are sorted |
| staged | At least 3,000 observations per variable, no `e(sample)`, and the copy succeeded | Empties the dataset and rewrites it |
| medium | Otherwise | `set obs`, `fill`, then Stata's `sort` |

The planner splits long panels across workers. The worker to the left of
each cut fills the gap across it. Only actual panel boundaries count for
`full`. The planner builds the output row map only for a staged write with
gaps to fill.

The staged route moves every variable through the plugin, which pays on long
data. On short, wide data Stata's sort is faster; the two break even near 3,000
observations per variable. With an active `e(sample)` the medium route keeps the
estimation sample, which emptying the dataset would lose.

### The staged route

The order of the steps limits what a failure can cost:

1. `set obs` to the final size. If memory runs out, nothing has changed.
2. Drop all observations. `niceness 0` keeps their memory for step 4.
3. Create the `generate()` marker, and sort by panel and time. A sort of no
   observations sets the sort order at once, and `set obs` and the plugin's writes
   keep it. The plugin must therefore write the rows in exactly that order.
4. `set obs` again, then `ctsfill write`. Stata initializes each new row to
   missing. For a gap the plugin writes only the panel, time and optional
   marker. For original observations it copies every column.

From `plan` to the end the ado runs under `nobreak`, because after step 2 the
plugin holds the only copy of the observations. A failure from there on empties
the dataset, puts back the original sort order and size, and calls
`write restore=1`. If that fails too, the globals `CTOOLS_ctsfill_held_*` describe
the held data. The wrapper tags the empty dataset with a unique operation ID.
`ctsfill, restore` checks the tag, frame, variable order and types before
retrying in that empty dataset. Any other ctools command frees the held rows ([Recovery](RECOVERY.md)).

### Files and tests

| File | Role |
|------|------|
| `ctsfill_impl.c` | The plugin calls and the state |
| `ctsfill_plan.c` | The gaps and the layout of the result. Its header gives `tsfill`'s arithmetic. |
| `ctsfill_stage.c` | The copy and the staged route's writes, one tile of rows at a time |
| `ctsfill_write.c` | The medium route's added observations |

`tests/stata/commands/ctsfill/parity.do` compares observations, variables, sort
order, `tsset` settings and errors with `tsfill` on every route. To force a
route it sets `$CTOOLS_ctsfill_route` (`stage`, `medium`, `tsfill`), and to fail
the staged route at one of its steps `$CTOOLS_ctsfill_fault` (`grow`, `drop`,
`setobs`, `write`, `restore`). `esample.do` checks that the estimation sample
survives.

## Results by group (cstatsby)

`cstatsby` (`build/cstatsby.ado`, `src/cstatsby/`) is `statsby` with two
faster ways to run the groups. The ado follows statsby's `StatsBy` step by
step and calls the same prefix utilities (`_prefix_command`,
`_prefix_explist`, `_prefix_expand`, `_prefix_legend`, `_prefix_saving`,
`_get_dots_option`), so names, labels, legend and messages are statsby's.

### Plugin calls

| Call | Requires | Does | Afterwards |
|------|----------|------|------------|
| `cstatsby plan nby=# nvar=# kind=# wtype=# nitems=# [ilen=#] ...` | — | Loads the keys, command variables, weight and optional sample marker. Forms groups with `cc_group_rows_nogid` and `cc_groups_order` for each requested subset. Computes `count`, `summarize`, `regress` or `mean` results, or only the groups with kind `none`. | phase 1 |
| `cstatsby rows` | phase 1 | Writes the observation numbers of the groups Stata runs, where each starts and its result row, into three variables of a frame the ado sizes | phase 1 |
| `cstatsby store` | phase 1 | Writes the by() values, results and status of every row into the result frame | freed |
| `cstatsby discard` | — | Frees everything | freed |

`store` runs before any group's command: a user command may itself call the
plugin, which frees whatever another command kept.

### Routes

- **Fast** (`_cstatsby_fastcmd`, `_cstatsby_known`, `_cstatsby_item`):
  plain variable names and the expressions the plugin computes. For
  `count` and `summarize`, one ordered list supplies the default names,
  labels and plugin items without parsing a generated expression list. The whole
  sample stands for statsby's first call: `plan` sets `__cstatsby_ok` to 0
  when that call would differ (a regressor regress would omit, a weight it
  refuses), and the ado then takes the generic route. For `regress` and
  `mean` the ado posts a placeholder `e(b)` (`_cstatsby_fakepost`) so that
  `_prefix_expand` names the columns as after the real first call. Rows the
  plugin cannot vouch for have status 2 and run in Stata. With `regress` and
  `mean` the last row the plugin computed also runs in Stata, so that `e()` is
  what statsby leaves.
- **Generic** uses Stata to validate the command and name its results.
  For unqualified, unweighted `ci means` of one variable with default or
  direct `r()` results, one row suffices for this check. Even with no
  usable observations the command returns the same six scalar names.
  All estimates use the actual sample. In the one-million-row
  `statsby_generic` case in `benchmarks/profiles.do`, checking names on
  one row took the full command from about 41 ms to 13 ms on Apple Silicon.
  Ordinary `ci means` on one variable and simple arithmetic on `summarize`
  scalars use `plan` with kind `summarize`. The ado evaluates the expressions
  on double-precision columns before storing the requested output type.
  The last `ci` group runs in Stata to leave its legacy globals.
  Other forms use kind `none`. The Mata loop `_cstatsby_loop` computes
  two-variable correlations and analytic-weight means directly when it
  recognizes every requested result. It calls `_regress` for simple robust
  fits, leaving the last fit to `regress`. For groups that need Stata,
  the loop copies each group's observations (from the main
  frame, by observation number) into a work frame made once with
  `frame put ... in 1/1`, runs the command with `_stata()`, and evaluates the
  expressions in the main frame. For recognized commands with explicit
  variable names and simple options, the loop copies only the command's
  inputs and any sort keys. Other commands get the full set of variables.
  A command that changes a group's observations or variables stops the
  run (r(459)).
- **statsby**: the cases listed in the ado's header, decided before anything
  is printed (`__cstatsby_redirect`).

The result dataset is built in a frame and replaces the data with
`frame rename`, as in `ccollapse`; with `saving()` it is saved and the data
are sorted as statsby's `PostGroups` leaves them (`_cstatsby_resort`).
Mata code switches frames with `frame change` (Stata's command): Mata's frame
functions are not in Stata 14, where the ado file must still load.

Workers take smaller batches when there are few groups. Unweighted
percentiles use `cc_compute_quantiles`. Weighted percentiles use
`cs_order_serial` and `cs_order_spawn` from `csummarize`, including
`summarize, detail`'s treatment of cumulative weights near a cutoff.
Each worker reuses its own buffer. A task group keeps the buffer alive
until all the selected buckets have been processed.

`benchmarks/cstatsby.do` times 16 workloads, including groups of unequal
size, arithmetic on results, weighted means and percentiles, and robust
regressions. Its four-group case illustrates why the batch size matters.
A fixed batch of 16 would give all four groups to one thread.

### Files

| File | Role |
|------|------|
| `cstatsby_impl.c` | The plugin calls, the state, the samples of the result rows, weighted percentiles |
| `cstatsby_stats.c` | `count`, `summarize`, `regress` and `mean` on one sample; regress sums fixed blocks of rows, in parallel for the whole sample and large groups |
| `cstatsby_internal.h` | Items, statuses, the job and scratch shared by the two |

### Validation

`tests/stata/commands/cstatsby/` compares every result dataset with
statsby's (names, types, formats, labels, sort order, `c(changed)`, values,
`r()`, `e()`), the saved files and the data left with `saving()`, the
printed output and the errors; `$CTOOLS_cstatsby_fault` (`plan`, `rows`,
`store`, `groups`, `swap`) fails the call for `_ctools_rb_case`. With
`$CTOOLS_cstatsby_report` set to 1, `$CTOOLS_cstatsby_route` names the route
taken. `tests/c/commands/cstatsby_kernels.c` checks the kernels against
long double references and the block sums across thread counts.

## Appending (cappend)

`cappend` (`src/cappend/`) adds observations, and sometimes variables, to the
data in memory and changes nothing the data already hold, so it keeps no
state in the plugin and needs no copy of the data for its undo. Every change
of description (new variables, widened storage types, value labels, notes,
characteristics, the sort marker, `c(changed)` and the messages about them)
is made by `append` itself, on a file without observations; the plugin only
reads observations from the files and writes them into the new rows.

### Plugin calls

| Call | Does |
|------|------|
| `cappend plan n0=# nobs=# nvars=# nwlen=#` | Reads the file's description (`ctools_dta_schema_read`; the name in `__cappend_path` resolved as `append` opens it: `.dta` added, a leading `~` from `__cappend_home`, URLs left to `append`); decides whether the plugin reads the file (format 118 or 119, little-endian, every record present, no `strL`, no variable of the local `__cappend_nowrite`, the size `describe using` reported). Returns `_cappend_route`, `_cappend_N`, `_cappend_names`, `_cappend_types` (codes), `_cappend_tnames` (type names), `_cappend_meta` (characteristics, or a value label the file attaches without defining it) and `_cappend_vlabs` (the value labels it defines and attaches, in its order) |
| `cappend template ...` | As `plan`, then writes the template to `__cappend_tpl`: the description without observations and with the characteristic `ctools_cappend_src` on every variable. Only for a file that changes variables |
| `cappend copy n=#` | Copies every observation of the first `n` variables of the varlist into the other `n`, made without filling them: one SPI read and write per cell, row tile by row tile, from several threads, without staging the columns. For the variables a file widens |
| `cappend zero` | Writes 0 into every observation of the one variable of the varlist, the `generate()` marker made without filling it |
| `cappend fill obs1=# nobs=# gen=# [nfiles=#]` | After `set obs`: reads the file's records in blocks of 64 to 512 KiB (at least 8 per thread) with positional reads, from several threads, and writes each tile of up to 256 rows variable by variable through the SPI; the varlist and the local `__cappend_cols` (or `all`) pair each variable with its file column, and `gen` > 0 writes the file number into the last variable. With `nfiles` > 1, one file after another: files that change no variable and hold the same variables (`__cappend_path1` ..., `__cappend_nobs`, `__cappend_gens`) |

### The ado's part

For each file, after `describe using` has checked them all (append's own
messages and `r()`):

```stata
plugin call ctools_plugin, "cappend plan ..."      // route, names, types
mata: _cappend_check(...)                          // changes nothing? widens what?
plugin call ctools_plugin, "cappend template ..."  // unless it changes nothing
_append using `"`tpl'"', `options'                 // every change but the observations
mata: _cappend_kept(...)                           // the marker says which variables append kept
set obs `=_N + N'
plugin call ctools_plugin `vars' `generate', "cappend fill ..."
```

- **Kept variables.** `append` parses `keep()` as a varlist against the
  using data (abbreviations, wildcards, ranges). Rather than parse it again,
  the template carries `ctools_cappend_src` on every variable: `append`
  copies a characteristic onto every variable it keeps, so the variables
  that have it afterwards are exactly the kept ones, and it is then removed.
  A preexisting characteristic of this name in either file on a column
  the template would write sends the file to `append` itself. Each decoded
  column number must agree with the position of its name in the using file.
- **No template.** A file whose variables are all in memory, at least as
  wide, without notes or characteristics, whose attached value labels the
  data in memory define already (or `nolabel`), and no option but
  `nolabel`, `nonotes` and `force`, changes no variable: the template's
  `append` (a pass over the dataset) is skipped, the "label already
  defined" messages `append` would print are shown, and the sort marker is
  cleared once at the end (`_ctools_unsort`). Consecutive files of
  this kind with the same variables wait and are added by one `set obs` and
  filled by one `cappend fill ... nfiles=#`, before the next file that
  changes a variable or goes to `append`.
- **generate().** The marker is made with `st_addvar(..., 1)` and the
  zeros written by `cappend zero` (`generate` evaluates its expression for
  each observation, about 4 ns each); `gen` itself where Stata cannot add it,
  for `append`'s error.
- **Widening.** Stata widens each variable with a pass over the dataset
  (about 0.07 s per number and 0.12 s per string at 1M observations of 20
  variables). Where the template's `append` then cannot fail (no `keep()`,
  no string/numeric mismatch), the variables from the first one that widens
  to the last are created at the end in their new types without being
  filled, copied by `cappend copy`, and the old ones dropped; the copies
  already stand in order (at 1M observations of 20 variables, 0.035 to 0.05 s
  for 1 to 9 widened variables against 0.14 to 0.28 s through `append`,
  workload `cappend_thresholds` of `benchmarks/diagnostics.do`). That runs
  when it covers at most 16 variables per widened one and none is a `strL`
  or alias; moving only the widened copies into place with `order` cost
  0.03 to 0.18 s.
  The widened strings take `append`'s format (alignment kept, the new type's
  default width) and `cappend` prints `append`'s messages, in file order.
- **Small files.** Below 80,000 values (observations times variables) a
  file that needs the template goes to `append` (the template's `append` is
  a second pass over the data) unless the plugin copies variables it widens
  (`append` widens at about 70 ns an observation); a file that changes no
  variable goes to the plugin, whose plan, `set obs` and fill cost less
  than `append`'s pass, except below 20,000 values onto fewer than 10,000
  observations, where the plan is left out. The ado comment holds the
  measurements (workload `cappend_thresholds`).
- **Files left to `append`.** `strL` variables in the file or in memory,
  alias variables, older formats, URLs, the small files above, the first
  file into an empty dataset
  (`append` loads it as `use` does, with value labels in another order) and
  data past the SPI's 2,147,483,647 observations. With `generate()`, an error
  of `append` drops the marker and the appended observations and `append`
  goes on with the next file (its `exit _rc` ends only the loop's iteration),
  which then also goes to `append`.
- **Undo.** Before the first change `_ctools_undo record` keeps `_N`, `c(k)`,
  the sort marker, `c(changed)`, the value-label names and the `_dta`
  characteristics; `_cappend_undo_vars` keeps the storage type, format,
  labels and characteristics of each variable in memory that a file names
  (not for a file that changes no variable), and `_cappend_undo_order` the
  order of the variables. `_cappend_rollback`
  drops the added observations and variables, puts the order back, recasts
  and restores the recorded variables, then lets `_ctools_undo rollback`
  finish.

### Files

| File | Role |
|------|------|
| `cappend_impl.c` | The plugin calls: the plan and the template, the copy, the marker's zeros, the parallel fill |
| `cappend_read.c` | The record layout of a file, the check that every record is present, positional reads that several threads may issue |
| `cappend_internal.h` | Decoding a record's cells to the SPI's doubles, the 27 missing values included, and str# cells (a full-width value has no terminator) |
| `formats/ctools_dta_schema.{h,c}` | The file's description; it also records the observation count and where the records and the strls start |

### Validation

`tests/stata/commands/cappend/` compares the whole dataset with `append`'s
(`_cappend_parity` in `tests/stata/lib/cappend_helpers.do`: values with `cf,
all`, the `_ctools_rb_state` description and `r()`), on every pair of
storage types, strings of every width, extended missing values, labels and
their conflicts, notes, characteristics, every option, several and empty
files, errors and each route. `$CTOOLS_cappend_route` names the route every
file must take (`plugin`, `template`, `same`, `native`; `any` only keeps
small files on the plugin; with the prefix `auto:`, as in `auto:native`, the
small-file rules stay in force), and `$CTOOLS_cappend_fault` fails a call after
the marker (`gen`), the widening (`widen`), the template (`schema`), `set
obs` (`setobs`), inside the fill after half of the rows (`store`), after a
file `append` read (`native`) and at the end (`post`); `rollback.do` checks
with `_ctools_rb_case` that the data come back exactly.
`tests/c/formats/cappend_reader.c` reads files the `.dta` writer made.
