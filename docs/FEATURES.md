# ctools New Features

ctools adds the following features to the commands it replaces. See [Compatibility](COMPATIBILITY.md) for supported options and differences.

Most ctools commands are written in C and run in parallel.

---

## Command overview

| Command | Replaces | New features? |
|---------|----------|---------------|
| `csort` | `sort` | Yes |
| `cmerge` | `merge` | — |
| `cjoinby` | `joinby` | Row order does not depend on the sort seed; stores `r()` results |
| `cgeonear` | `geonear`, `geodist` | One command for nearest neighbors and distances; parallel search; observations of one `baseid` keep their order |
| `csql` | — (new) | SQL through DuckDB on the data in memory, `.dta`, Parquet, CSV and JSON files; results larger than memory saved as Parquet |
| `cfuzzyjoin` | `reclink`, `matchit`, `strgroup` | One command for record linkage, similarity joins and string groups; `link` and `group` store `r()` results |
| `creshape` | `reshape` | `atwl()` in the basic syntax; a failed request leaves the data in their original order; stores `r()` results |
| `cimport` | `import` file-format subcommands | Yes |
| `cexport` | `export` file-format subcommands | Yes |
| `cencode` | `encode` | Yes |
| `cdecode` | `decode` | Yes |
| `cdestring` | `destring` | — |
| `cdistinct` | `distinct` | Counts each variable or joint combinations |
| `cegen` | `egen`, and `egenmore`'s `xtile()` | `by()` without sorting; the same result on every run and for any thread count |
| `creplace` | `replace` | — |
| `chdfe` | `hdfe` | Removes categorical effects and group-specific slopes in C |
| `cinterpolate` | `ipolate`, `cipolate` | Preserves input row order |
| `ctsfill` | `tsfill` | `generate()` marks the added observations; `r(N_added)` |
| `csplit` | `split` | — |
| `crangejoin` | `rangejoin` | — |
| `cwinsor` | `winsor2` | — |
| `ccollapse` | `collapse` | A `by()` variable may also be a source; no copy of the data is made |
| `cineq` | `ineqdeco`, `ineqdec0` | `by()` groups in one pass; any GE, Atkinson and percentile parameter; top and bottom shares, Lorenz ordinates, Palma and other share ratios; Gini decomposition; bootstrap standard errors; datasets of results |
| `csample` | `sample` | Yes |
| `cbsample` | `bsample` | — |
| `crangestat` | `rangestat` | Percentiles; `excludeby()` for leave-group-out statistics; `aweight`s, `fweight`s, `iweight`s and `pweight`s |
| `creghdfe` | `reghdfe` | — |
| `civreghdfe` | `ivreghdfe` | — |
| `cppmlhdfe` | `ppmlhdfe` | — |
| `cqreg` | `qreg` | Yes |
| `cpsmatch` | `psmatch2` | — |
| `cbinscatter` | `binscatter` | Yes |

See the [usage notes](USAGE.md#interpolation-cinterpolate) for the syntax,
examples and limits of `cinterpolate`, `csplit` and `crangejoin`.

By default, each command uses at most one thread per available CPU, up to 16
threads. `ctools, threads(#)` changes this for the session and
`ctools, threads(#) permanently` saves it for later sessions;
the environment variables `CTOOLS_NUM_THREADS` and `OMP_NUM_THREADS` also set it. On Linux the usable
CPUs follow taskset/Slurm affinity and container CPU limits. See `help ctools`.

---

## cencode / cdecode

Stata's native `encode` and `decode` commands only process one variable at a time and require creating new variables.

**ctools adds:**

- **Varlist support**: Encode or decode multiple variables in a single command
- **Replace option**: Modify variables in-place instead of creating new ones

`cdecode` runs Stata's `decode` when the result needs a strL or when
`maxlength()` truncates text that contains multibyte characters.

```stata
* Encode three variables at once, replacing in-place
cencode var1 var2 var3, replace
```

---

## csort

Stata's native `sort` command provides no user control over memory usage or algorithm selection.

**ctools adds:**

- **Algorithm selection**: `algorithm()` option to choose from `auto`, `counting`, `lsd`, `msd`, `ips4o`, `timsort`, `sample`, or `merge`
- **Streaming mode**: `stream()` option reduces memory usage for wide datasets by reordering variables outside the sort key in batches

```stata
* Use counting sort for integer data
csort year, algorithm(counting)

* Streaming mode for memory-constrained sorting
csort id, stream(4)
```

---

## cimport / cexport

`cimport` and `cexport` use C code to read and write delimited text, XLS/XLSX,
Parquet, dBase, SAS7BDAT, SAS XPORT5/8, SPSS and ESRI shapefiles. `cimport` also reads
SAS catalogs and ZSAV files, and passes FRED and Haver imports to
Stata's own `import fred` and `import haver`. See
[import and export formats](IO_PARITY.md) for details.

**ctools adds:**

- **Workbook editing**: XLSX and BIFF8 XLS support adding worksheets, `sheet(..., modify/replace)` and `keepcellfmt`.
- **Long text and encodings**: Delimited fields use strL when needed; UTF-8/16/32 and named code pages are supported.
- **Locale-aware number parsing** (cimport delimited): `parselocale()` supports 1,016 locale names and their conventions for digits, decimal and grouping separators, and signs.

```stata
* Import a CSV file
cimport delimited using data.csv, clear

* Import an Excel file with the same command
cimport excel using data.xlsx, clear firstrow

* Import with German number formatting (comma = decimal, period = thousands)
cimport delimited using data_de.csv, clear parselocale(de_DE)

* Export to CSV and Excel with the same command family
cexport delimited using output.csv, replace
cexport excel using output.xlsx, replace
```

---

## ccollapse

`ccollapse` takes the syntax of `collapse`, with all its statistics, weight types, `if`, `in`, `by()` and `cw`, and produces the same dataset.

**ctools adds:**

- **Parallel implementation**: groups are found without sorting where possible, and statistics are computed in parallel
- **No copy of the data**: nothing is changed until every statistic is computed, so `fast` is not needed for speed and an error or Break leaves the data as they were
- **Reproducible sums**: each group is summed in observation order, so sums do not change between runs or with the number of threads (`collapse`'s can, on data not sorted by `by()`)
- **`by()` variables as sources**: `ccollapse (count) n=id, by(id)` works, where `collapse` stops

```stata
* Means by group
ccollapse price mpg, by(foreign)

* Several statistics with target names
ccollapse (mean) price (sd) sd_price=price (median) med_price=price (count) n=price, by(rep78)
```

---

## cineq

`cineq` computes, displays and stores what `ineqdeco` does: percentile ratios, generalized entropy indices GE(-1) to GE(2), the Gini coefficient and Atkinson indices, with `welfare` the equally-distributed-equivalent incomes and welfare indices, and with `bygroup()` the within-group and between-group decomposition and every subgroup's indices, under the same `r()` names. `nonpositive` keeps incomes of zero and below, as `ineqdec0` does.

**ctools adds:**
- **`by()`**: every statistic for every group of a panel (states and years, say) from one sort of each group
- **More statistics**: any percentile and percentile ratio, GE(*a*) and Atkinson A(*e*) for any parameter, top and bottom income shares, shares between percentiles, Lorenz and generalized Lorenz ordinates, Palma and S80/S20 ratios, coefficient of variation, variance of logs, Hoover index
- **Gini decomposition**: within-group, between-group and overlap terms beside the GE and Atkinson decompositions
- **Bootstrap**: standard errors and normal or percentile intervals of every statistic and decomposition term, resampling observations or clusters within strata, reproducible on any number of threads
- **Datasets of results**: `clear`, `saving()` or `frame()` keep one observation per group

```stata
cineq income [pw=weight], by(state year) stats(gini theil ge0 ge1 ge2 p90p10 top1 top10)
cineq income, bygroup(race) welfare
cineq income, stats(gini top10 palma) reps(500) seed(1) cluster(household)
```

---

## csample

Both native `sample` and `csample` support `by()` for within-group sampling.

**ctools adds:**

- **Parallel implementation**: samples within groups in parallel
- **`count(#)` option**: an alternative to `sample`'s `#, count` syntax, which `csample` also accepts

```stata
* Draw a 50% sample within each foreign category
csample 50, by(foreign)

* Draw exactly 5 observations from each group
csample, count(5) by(foreign)
```

---

## cqreg

`cqreg` adds `vce(cluster clustvar)` for clustered standard errors. See the
[command guide](commands/cqreg.md) for density and bandwidth controls.

`absorb()` is currently unavailable: least-squares partialling does not estimate
fixed-effect quantile regression. Use explicit indicators, such as
`cqreg ln_wage age tenure i.idcode i.year`, when the number of groups permits it.

---

## cbinscatter

The original `binscatter` package uses the "classic" method for covariate control, which residualizes both x and y before creating bins.

**ctools adds:**

- **Binsreg controls**: `method(binsreg)` forms bins from the raw x values and estimates bin indicators jointly with controls and absorbed effects. It evaluates the adjusted bin means at the controls' sample means. This follows the covariate-adjustment approach of Cattaneo et al. (2024); confidence bands and tests are not implemented. See the [command guide](commands/cbinscatter.md).

```stata
* Use the binsreg covariate control method
cbinscatter y x, controls(z) method(binsreg)
```
