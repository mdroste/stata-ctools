# Run timing comparisons

See the [full speedup table](../benchmarks/readme_profile/results.md) for the published
times. To reproduce them, complete the [test setup](../../tests/README.md#before-you-start).

## Run from Stata

To run the README comparisons and print the timings and speedups, run this in
Stata from the ctools folder. Start with the quick 10,000-observation run:

```stata
do benchmarks/readme_benchmarks.do quick
do benchmarks/readme_benchmarks.do
```

The second command runs the README sizes: 1M, 10M and 25M observations.
Results go to `temp/readme_benchmarks/`. Comparisons whose reference command
(a user-written package) is not installed are skipped and listed, with how to
install it. The top of the do-file lists its options (`sizes()`, `pairs()`,
`processors()`, `output()`).

A comparison is one Stata command and the ctools command that replaces it,
named by the Stata command. A comparison named `<command>_<case>` is another
workload for the same two commands: other options, another file format or
another shape of data (for example `reghdfe_cluster`, `import_excel`,
`reshape_long`). A ctools command with several Stata counterparts has
comparisons for each, and each times the ctools command again. The README
chart draws one bar per Stata command, from the smallest to the largest
speedup over all its cases and sizes (two for `summarize`: with and without
`detail`).

| ctools command | Comparisons |
|---|---|
| `cimport` | `import` (delimited), `import_excel`, `import_spss`, `import_sas`, `import_sasxport8`, `import_dbase`, `import_parquet` (Stata 19's `import parquet`), `import_pq` (`pq use`) |
| `cexport` | `export` (delimited), `export_excel`, `export_spss`, `export_sasxport8`, `export_dbase`, `export_pq` (`pq save`) |
| `csql` | `sql_count` (SQL grouped count against `collapse (count)`) |
| `csort` | `sort`, `sort_str` |
| `cmerge` | `merge` (m:1), `merge_11`, `join` (ftools) |
| `cjoinby` | `joinby` |
| `cappend` | `append` (the same 20 variables), `append_many` (four files of a quarter of the observations), `append_wide` (50 more variables), `append_str` (two strings widened, eight more) |
| `creshape` | `reshape_wide`, `reshape_long`, and the same for `greshape` and `fastreshape` |
| `ccollapse` | `collapse_mean`, `collapse_stats`, `collapse_str`, `collapse_w`, and the same for `gcollapse` and `fcollapse` |
| `cstatsby` | `statsby` (`regress` by 100 groups), `statsby_sum` (`summarize`), `statsby_many` (`regress` by firm), `statsby_generic` (`ci means`, run in Stata for each group) |
| `cegen` | `egen_mean`, `egen_tag`, `egen_group`, `egen_median`, and the same for `gegen` |
| `csummarize` (`csu`, `csum`, `csumm`) | `summarize` (ten calls on five variables, one of each numeric storage type), `summarize_detail` (three calls with `detail`) |
| `cdistinct` | `distinct`, `gdistinct` |
| `creplace` | `replace`, `replace_if`, `replace_float`, `replace_int`, `replace_str` (ten identical statements each) |
| `cgenerate` (`cgen`) | `generate`, `generate_if`, `generate_float`, `generate_fn`, `generate_lag`, `generate_str`, `generate_random` (ten statements each) |
| `cencode` | `encode` |
| `cdecode` | `decode` |
| `cdestring` | `destring` |
| `csplit` | `split` |
| `cinterpolate` | `ipolate`, `cipolate` |
| `csample` | `sample` |
| `cbsample` | `bsample` |
| `ctsfill` | `tsfill`, `tsfill_full`, `tsfill_ts` (one time series) |
| `crangejoin` | `rangejoin`, `rangejoin_wide` (about five matches per row) |
| `crangestat` | `rangestat`, `rangestat_stats`, `rangestat_x` (window on a continuous key) |
| `cwinsor` | `winsor` (`gstats winsor`), `winsor2` |
| `cbinscatter` | `binscatter`, `binscatter_controls`, and for `binscatter2` and `binsreg` also `_absorb` (two absorbed effects), `_3fe`, `_4fe` and `_5fe` |
| `creghdfe` | `reghdfe`, `reghdfe_1fe`, `reghdfe_3fe`, `reghdfe_4fe`, `reghdfe_5fe`, `reghdfe_cluster`, `reghdfe_aw`, and the same for `fereg` and `xhdfe` |
| `civreghdfe` | `ivreghdfe`, `ivreghdfe_3fe`, `ivreghdfe_4fe`, `ivreghdfe_5fe`, `ivreghdfe_cluster` |
| `cppmlhdfe` | `ppmlhdfe`, `ppmlhdfe_1fe`, `ppmlhdfe_3fe`, `ppmlhdfe_4fe`, `ppmlhdfe_5fe`, `ppmlhdfe_cluster`, and the same for `feppml` |
| `chdfe` | `hdfe`, `hdfe_1fe`, `hdfe_3fe`, `hdfe_many` (six variables) |
| `cpsmatch` | `psmatch2`, `psmatch2_nn5`, `psmatch2_probit`, `psmatch2_ate` |
| `cineq` | `ineqdeco`, `ineqdec0` (`cineq, nonpositive`) |
| `cqreg` | `qreg` |
| `cregress` (`creg`) | `regress`, `regress_robust`, `regress_cluster` (clusters of 200 rows), `regress_fe` (`i.category i.group`, 104 levels), and with `absorb(firm)` `areg` and `areg_cluster` |
| `clogistic` | `logit`, `logit_robust`, `logit_cluster` (clusters of 200 rows), `logit_fe` (`i.category i.group`, 104 levels) |
| `cprobit` | `probit`, `probit_cluster` |
| `cgeonear` | `geonear`, `geodist` |
| `cfuzzyjoin` | `reclink`, `matchit`, `strgroup` on [smaller datasets](#compare-fuzzy-joins) |

Short names select the same cases as their full names. For example,
`do benchmarks/readme_benchmarks.do quick pairs(csu creg)` runs both summary
statistics cases and all six linear regressions. The table reports each case once.

Apart from fuzzy joins, the commands of every comparison are in the `profile_readme` block of
`benchmarks/profiles.do`, which also writes `pairs.csv` (each
comparison's Stata and ctools command) to the output folder. Stata has no
Parquet writer and only ctools writes SAS7BDAT, so the input files of the
import comparisons are written by ctools (Parquet by `pq` when it is
installed) before timing.

The `sql_count` comparison requires DuckDB (`csql, install`). Both commands
start from the 20 variables in memory and return one row per firm, sorted by
firm, with the number of nonmissing `yi` values. The SQL query includes
`ORDER BY firm`. The profile compares every firm identifier and count after timing.

The fixed-effect comparisons absorb `firm` (one effect), `firm group` (the
base case, `_cluster`, `_aw` and `_absorb`), `firm group year` (`_3fe`), and
add `industry` (`_4fe`) and `state` (`_5fe`): 500 and 50 levels drawn at
random, added when the data are loaded for those comparisons, outside the
timed region, so the other comparisons keep the 20 variables. `binscatter`
absorbs one variable only, so it has no absorbed cases.

`binsreg` chooses its number of bins from the data unless told, so its
comparisons ask for the 20 quantile bins the others use (`nbins(20)`).
`binsreg`, [`binscatter2`](https://github.com/mdroste/stata-binscatter2),
[`xhdfe`](https://github.com/reisportela/xhdfe-xfe) and
[`fereg`](https://github.com/johannes-schmieder/fereg) (which includes
`feppml`) are not on SSC. `binscatter2` needs `gtools`.

Some comparisons are not run above a size, because they take many minutes per
run at 25M observations (`qreg`, the `ppmlhdfe` cases,
`geonear`, the extra file formats, `rangejoin_wide`, `rangestat_x`, the extra
`psmatch2` cases, and `append_wide` and `append_str`, whose files and results
take tens of GB there: 10M; `statsby_many`, where `statsby` runs `regress`
on the whole dataset for each of 5,000 firms per million observations: 1M), or
because an Excel sheet holds at most 1,048,576 rows (`export_excel`,
`import_excel`: 1M). The limits are in
`profiles.do`, `readme_benchmarks.do` and `profile_LIMITS` in
`benchmarks/bench_profiles.py`. A full run takes several hours.

Each comparison times only the command. Making the test data, reloading it
before each command and checking each result are not timed but still take
time. Before the timed sizes, every comparison's ctools command runs once on
10,000 observations, untimed and unrecorded, so the timed ctools calls find
their programs compiled, the plugin loaded and its threads started, as in a
session that has used ctools before; nothing unloads them during the run. The
Stata commands are not warmed up, so the first use of one in a session includes
loading its programs: about a quarter of a second for `logit`, which matters
only at 1M observations. To show where a run spends its time, the profiler writes the seconds of
every step to `steps.csv` and prints a `PROFILE_STEP` line after each step.
The report lists every step and ranks the comparisons by total run time. Press
Break to stop a run; the report then covers the steps that finished.

An older ctools release installed its own linear `cipolate.ado`. The profiler
stops if `cipolate` is that copy, and `readme_benchmarks.do` skips the
comparison. Delete the old file and run `ssc install cipolate`.

Run the commands of the following sections in a terminal, from the ctools folder.

## Start with a small dataset

Run the comparisons with 10,000 observations, then summarize the results:

```sh
python3 benchmarks/bench.py do profile_readme --output temp/timings temp/timings "10000"
python3 benchmarks/bench.py summarize-profile temp/timings --sizes 10000
```

Open `temp/timings/results.md` to read the results. If a comparison fails,
check `temp/timings/profile.log`.

## Run the full comparison

Allow several GB of memory and tens of GB of free disk space. Run:

```sh
python3 benchmarks/bench.py do profile_readme --output temp/timings-full temp/timings-full
python3 benchmarks/bench.py summarize-profile temp/timings-full
```

Open `temp/timings-full/results.md` to read the results.

To update the published table, chart and manifest with one pass in a fresh
Stata session per size, run `python3 benchmarks/bench.py refresh-profile all --passes 1`.
This requires every reference package and DuckDB. It includes the comparisons
omitted from the chart. Run the [fuzzy joins](#compare-fuzzy-joins) separately.

## Refresh some commands

To time only some comparisons again and update their entries in the published
results and chart, keeping every other entry as it is, build the plugin and name the commands (on Windows, set
`CTOOLS_STATA_EXECUTABLE` first):

```sh
python3 benchmarks/bench.py refresh-profile creg csummarize csql
```

A name is a ctools command (all its charted comparisons), a Stata command (all
its cases) or one comparison such as `reghdfe_cluster`. The command runs each
size in its own Stata session, twice by default, keeps the smallest time,
updates `timings.csv`, `results.md`, `manifest.json` and `speedups.svg` in
`docs/benchmarks/readme_profile/`, and prints each chart range before and
after. Add `--dry-run` to see what would run, `--sizes 10000` for a quick test
that publishes nothing, or `--passes 1` to save time. The fuzzy-join
comparisons are not covered (see `other_workloads.csv` below).

## Run the single-size speed benchmarks

`python3 benchmarks/bench.py do speed --output temp/speed` runs the 10M-observation
comparisons in `benchmarks/speed.do` with smaller samples for selected commands.
It then runs the README cases for additional commands at 1M observations,
including `csummarize`, `cregress`, `clogistic`, `cprobit` and `csql`.
The [fuzzy joins](#compare-fuzzy-joins) use separate data.

## Compare distinct counts

The README comparison runs `distinct firm group region sector` against
`cdistinct` on the same 20-variable datasets at 1M, 10M, and 25M rows. It
counts each column separately: firm identifiers, numeric groups, regions,
and string sector codes. Every column's count and the original row order are
checked outside the timed region.

To time only this comparison, without publishing it:

```sh
python3 benchmarks/bench.py do profile_readme --output temp/timings-distinct temp/timings-distinct "1000000 10000000" 4 distinct
python3 benchmarks/bench.py summarize-profile temp/timings-distinct --pairs distinct --sizes 1000000 10000000
```

The last arguments of the first command are the sizes, the Stata/MP processors
and the comparisons. To publish new times, use
[`refresh-profile`](#refresh-some-commands), here
`python3 benchmarks/bench.py refresh-profile distinct`. (`summarize-profile
--publish` rewrites the timings, `results.md` and the chart but not
`manifest.json`, which would then describe an older build.)

The chart also shows the comparisons timed on their own workloads (`reclink`,
`matchit`, `strgroup`), from `docs/benchmarks/readme_profile/other_workloads.csv`; update that file
when a command page's performance table changes. The layout of the chart, the
groups and the order of the commands, is `profile_CHART` in
`benchmarks/bench_profiles.py`; comparisons in `profile_CHART_HIDDEN` there
(`join`, `fcollapse`, `fastreshape`) are timed and
published but not drawn. To redraw the chart alone:

```sh
python3 benchmarks/bench.py chart-profile
```

## Compare replace, generate and tsfill

The `replace` comparisons time ten identical statements, because one takes only
milliseconds at 1M observations. They are statements `creplace` runs itself
(see [what runs in C](../commands/creplace.md#what-runs-in-c)); statements it
passes to `replace` are not timed. The `generate` comparisons likewise make
ten new variables with the same statement, all statements `cgenerate` runs
itself (see [what runs in C](../commands/cgenerate.md#what-runs-in-c)). They run
before the other comparisons: after the wide datasets of the `append`
comparisons, `generate` takes two to four times as long on data loaded later in
the session, which would overstate `cgenerate`'s speedup. When one session runs
several sizes, this can still affect the sizes after the first;
`refresh-profile` gives each size its own session.
`benchmarks/cgenerate.do` times more kinds of statement, by-groups among
them, at 100,000 and 1M observations; run `do benchmarks/cgenerate.do` in
Stata from the ctools folder (its first lines list the arguments). The `tsfill` comparisons take about a tenth
of the observations out of 200-period panels (`tsfill_full` also starts the
panels late) or out of one time series, `tsset` the data outside the timed
region, and fill the gaps. After both, every variable is checked against the
Stata command's result.

## Compare summary statistics

The README comparisons `summarize` and `summarize_detail` time ten calls, and
three with `detail`, on five variables: a byte, an int, a long, a float and a double. The
chart draws `summarize, detail` as a bar of its own, because its speedup is much
larger. Outside the timed region, the profile checks that both commands leave
the same bits in `r()` and the data unchanged.

`benchmarks/csummarize.do` times `summarize` and `csummarize` on 20 variables
at 1,000 to 1M observations: one or several variables, `if`, weights, `detail`,
by-groups, and with the table displayed. It checks that both leave the same
bits in `r()`. Run it in Stata from the ctools folder (its first lines list
the arguments):

```stata
do benchmarks/csummarize.do
```

## Compare inequality measures

The `ineqdeco` comparison runs `ineqdeco income [aw=w]` against
`cineq income [aw=w]`, and the `ineqdec0` comparison runs
`ineqdec0 income [aw=w]` against `cineq income [aw=w], nonpositive`, on the
20-variable datasets at 1M, 10M, and 25M rows. `income` is a positive
lognormal income, `exp(10 + .9*z)`, and `w` a weight drawn uniformly from 0.5
to 1.5; both are added when the data are loaded for these comparisons, outside
the timed region, so the other comparisons keep the 20 variables. The checks
outside the timed region are the observation count, `r(N)` (every income
used) and a Gini index that agrees between the two commands to 1e-8.

To time and publish them again, run
`python3 benchmarks/bench.py refresh-profile ineqdeco ineqdec0`.

## Compare pairwise joins

The README comparison runs `joinby firm` against `cjoinby` on the same
20-variable datasets at 1M, 10M, and 25M rows. The using file holds two
observations for each of the first half of the firms, so the join pairs every
observation of those firms with both and leaves out the other firms; the
result has as many observations as the master and three more variables. The
observation count, the 23 variables and the pairing of every observation with
an event of its firm are checked outside the timed region.

To time and publish it again, run
`python3 benchmarks/bench.py refresh-profile joinby`.

## Compare nearest neighbors and distances

The `geonear` comparison finds, for every observation of the 20-variable
datasets, the nearest of `N`/200 places: the base coordinates are the
profile's normal variables `z` and `noise` (degrees, within a few of 0), and
the places are one per firm, at the coordinates of its first observation. It
runs at 1M and 10M rows (`geonear` takes minutes at 10M). The
`geodist` comparison computes one ellipsoid distance per observation,
`geodist z noise x2 x3, gen(result)` against `cgeonear`'s distance form with
the same arguments, at all three sizes. The checks outside
the timed region are the observation count, the 22 (or 21) variables and a
nonmissing neighbor and distance (or distance) in every observation.

To time and publish them again, run
`python3 benchmarks/bench.py refresh-profile geonear geodist`.

## Compare fuzzy joins

`reclink`, `matchit` and `strgroup` compare every pair of records or strings in
Stata or Mata (`strgroup` also keeps a matrix of all pairs), so they cannot run
at the sizes of the README profile. `benchmarks/cfuzzyjoin.do`
times each against its `cfuzzyjoin` subcommand on generated firm names with
typos (with a city and a ZIP code for the record linkage), at 1,000, 2,000 and
5,000 observations in each dataset, and `cfuzzyjoin` alone at a larger size.
Outside the timed region it checks that both commands give the same result:
reclink's pairs and scores, matchit's pairs and scores, strgroup's group
numbers. Each original command runs once. By default the driver keeps the
fastest of ten ctools runs at the comparison sizes and three at the larger
size. Pass a final argument of `1` to time each command once.

```sh
python3 benchmarks/bench.py do cfuzzyjoin_performance --output temp/timings-fuzzy "1000 2000 5000" "50000" 1
```

The [speedup table](../benchmarks/readme_profile/results.md#fuzzy-joins) uses the
individual timings in `fuzzy_join` in the manifest. The [cfuzzyjoin page](../commands/cfuzzyjoin.md#performance)
also reports the larger run without a reference command.

## Compare fixed-effects regressions

Download the additional data, then run:

```sh
python3 scripts/fetch_test_data.py --collection hdfe
python3 benchmarks/bench.py hdfe
```

Check `temp/hdfe_datasets/validation.log` for failures.

## Compare string conversion overhead

Freeze the baseline and candidate ado files and plugins in separate directories.
Run each in a fresh Stata process, alternating their order between cases:

```stata
do benchmarks/string_conversion_overhead.do "path/to/baseline" baseline 25000000 3
do benchmarks/string_conversion_overhead.do "path/to/candidate" candidate 25000000 3
```

The workload times `cdestring`, `cencode` and `cdecode`, with both `generate()`
and `replace`, on all rows and on every other row. The data hold one converted
column and an observation identifier. Each case warms the command once, then
prints three `CONVERSION` records and verbose breakdowns. Data are reloaded
before timing; `preserve` is avoided because it can defer copying into the
timed command. Values, excluded rows and observation order are checked outside
timing. Optional final arguments select commands, modes and samples, for example
`"cdecode" "replace" "half"`; one more argument selects how many identical
source columns to convert (default one). Keep the logs under `temp/`; this comparison does
not update the published README timings.

## Compare HDFE ado overhead

Freeze the baseline and candidate ado files in separate directories, with an
identical, protocol-compatible plugin binary in both. From the repository root:

```stata
do benchmarks/hdfe_ado_sample.do "path/to/baseline" "path/to/candidate"
do benchmarks/hdfe_ado_buffers.do "path/to/baseline" "path/to/candidate"
do benchmarks/hdfe_native_screen.do "path/to/baseline" "path/to/candidate"
do benchmarks/hdfe_native_expanded.do "path/to/baseline" "path/to/candidate"
```

The sample check compares coefficients, covariance matrices, coefficient names,
observation counts, estimation samples and error codes, including missing values,
weights, singleton groups and expressions using previous estimates. It also
checks PPML's rejection of negative outcomes before singleton removal.
The buffer check covers models without absorbed effects, saved residuals and
fixed effects, excluded rows, output storage types and formats, `by:`, temporary
variable cleanup, and cold/warm clock calls preserving `r()`.
The IV comparisons also check `e(N_full)`: unweighted fits obtain this count
from native row and singleton counts when the ado skips its pre-fit count.
The native screening checks compare automatic and one-thread runs, missing
values, metadata, weight validation, factor coefficient names and empty-sample
errors, using the old ado files with the **same new plugin**.

The benchmark generates a 10-million-row balanced panel, warms each command
including its display routines, and prints five verbose timing reports for each
estimator. Run these in separate Stata processes with identical settings:

```stata
do benchmarks/hdfe_ado_overhead.do "path/to/baseline" baseline
do benchmarks/hdfe_ado_overhead.do "path/to/candidate" candidate
```

Optional arguments select the number of individuals (ten rows each), repetitions
and commands, for example `1000000 5 "creghdfe"`. Repeat the process pair in
reverse order to check for changes in machine load.

Keep the log under `temp/`. Compare medians of the tagged `ADO_BENCH_BEGIN` /
`ADO_BENCH_END` blocks. The reported OLS/IV "Plugin call overhead" includes native
result publication outside the plugin's internal timer; it is not entirely ado
execution. The three estimators hand their working memory to a helper thread
(`src/ctools_release.h`), which returns it while Stata posts the results; the
next ctools command waits for it before it starts. Use a separate Stata process for each directory so that
plugin and program state cannot carry over from the other build.

Rebuild the plugin and restart Stata before comparing builds. The developer
guide describes [how the estimators screen missing values](../development/REGRESSION.md#hdfe-estimation-sample-hdfehdfe_sampleh).

For setup profiling, separate sample marking from option parsing. `profiler
on`/`off` and `profiler report` identify ado helper costs; temporary
`_ctools_lap` calls around `marksample` separate its cost from other built-ins.

## View published results

The README profile
measures linear `cinterpolate` against `ipolate`, `cinterpolate, cubic`
against SSC `cipolate`, and `chdfe` against SSC `hdfe`. The published profile
uses 1 million, 10 million and 25 million observations, subject to each
workload's size limit.
The manifest records the machine and thread counts and, for each comparison, the
date, release, protocol, source commit and plugin checksum it was measured with
and the number of passes (the smallest time is kept). It also lists comparisons
without published times.
`csort` and `cmerge` do best on data with many
observations relative to variables; their speedups shrink as the number of
variables grows.

- [Times and speedups](../benchmarks/readme_profile/results.md)
- [Individual timings](../benchmarks/readme_profile/timings.csv)
- [Computer and software details](../benchmarks/readme_profile/manifest.json)
- [Fixed-effects regression comparisons](HDFE_DATASETS.md)

To refresh selected comparisons, use `refresh-profile` as described above.
It updates the selected timings, results table, manifest, and chart together
and preserves comparisons that were not rerun. Use `--dry-run` to check the
selection, and `--build` to point at a frozen build when other work may change
`build/`. Do not splice rows into published files or edit generated results.

After a refresh, run the documentation and performance checks:

```sh
python3 -m tests.repo.checks docs
python3 -c "from tests.repo.check_runner import test_performance; test_performance()"
```

Keep logs, driver do-files, generated data, and exploratory results under
`reports/performance/` or `temp/`. Published measurements remain in
`docs/benchmarks/` and must be reproducible through the benchmark tools.
