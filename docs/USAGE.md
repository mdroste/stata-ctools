# Examples

Each example starts with fresh data and can be run separately. See the
[command guides](README.md#command-guides) for options and limits.

Memory use varies by command and dataset. For wide datasets, `csort, stream(#)`
reduces the memory used to reorder variables. See [csort](commands/csort.md).

## Importing and exporting: `cimport`, `cexport`

Write a CSV file and read it back:

```stata
sysuse auto, clear
tempfile cars
cexport delimited make price mpg using "`cars'"
cimport delimited using "`cars'", clear
describe
```

`cimport` and `cexport` also handle Excel, Parquet, dBase, SAS, SPSS and
shapefiles. See the [cimport](commands/cimport.md) and [cexport](commands/cexport.md)
guides and [file-format compatibility](IO_PARITY.md).

## Merging: `cmerge`

Add the variables of one dataset to another by a shared key:

```stata
clear
input firm str8 sector
1 "Retail"
2 "Energy"
end
tempfile firms
save `firms'
clear
input worker firm wage
1 1 20
2 1 25
3 2 30
end
cmerge m:1 firm using `firms'
list
```

See the [cmerge guide](commands/cmerge.md) for row order, `keep()` and `assert()`.

## Filling gaps in a panel: `ctsfill`

Add the missing years of each panel:

```stata
clear
input id year value
1 2020 10
1 2023 40
2 2021 20
2 2022 30
end
xtset id year
ctsfill, generate(added)
list
```

See the [ctsfill guide](commands/ctsfill.md) for balanced panels.

## Interpolation: `cinterpolate`

Fill gaps within each series. Add `epolate` to extrapolate or `cubic` to use
local cubic interpolation; the two options cannot be combined.

```stata
clear
set obs 6
generate month = _n
generate sales = month^2
replace sales = . in 3/4
cinterpolate sales month, generate(sales_i)
list
```

For older installations containing ctools' `cipolate`, see [Upgrading](UPGRADING.md).
See the [cinterpolate guide](commands/cinterpolate.md) for grouped interpolation.

## String fields: `csplit`

Split a string at a delimiter:

```stata
clear
input str20 name
"Ada,Lovelace"
"Grace,Hopper"
end
csplit name, parse(",") generate(part)
list
```

See the [csplit guide](commands/csplit.md) for multiple delimiters and numeric conversion.

## Interval joins: `crangejoin`

Join each event to observations within one day of it:

```stata
clear
input day value
1 10
3 30
5 50
end
tempfile history
save `history'
clear
input day
2
4
end
crangejoin day -1 1 using `history'
list
```

The result replaces the data in memory and can contain several matches per
observation. See the [crangejoin guide](commands/crangejoin.md).

## Nearest neighbors and distances: `cgeonear`

Compute distances in kilometers between two coordinate pairs:

```stata
clear
input double(lat1 lon1 lat2 lon2)
42.36 -71.06 40.71 -74.01
34.05 -118.24 37.77 -122.42
end
cgeonear lat1 lon1 lat2 lon2, generate(km)
list
```

Coordinates are signed decimal degrees. See the [cgeonear guide](commands/cgeonear.md)
for nearest-neighbor searches using a second dataset.

## Pairwise joins: `cjoinby`

Form every pairing within a group:

```stata
clear
input family parent
1 11
1 12
2 21
end
tempfile parents
save `parents'
clear
input family child
1 101
1 102
2 201
end
cjoinby family using `parents'
list
```

See the [cjoinby guide](commands/cjoinby.md) for unmatched rows and updates.

## Fuzzy joins: `cfuzzyjoin`

Group similar strings:

```stata
clear
input str20 company
"Acme Inc"
"Acme Inc."
"Beta"
end
cfuzzyjoin group company, generate(company_group) threshold(0.2)
list
```

The first two companies get the same number: they differ by one character out of
eight, within the threshold of 0.2.

See the [cfuzzyjoin guide](commands/cfuzzyjoin.md) for record linkage and similarity joins.

## Reshaping: `creshape`

Reshape wide data to long and back:

```stata
clear
input id income2020 income2021
1 30 35
2 40 44
end
creshape long income, i(id) j(year)
list
creshape wide income, i(id) j(year)
list
```

See the [creshape guide](commands/creshape.md) for string suffixes and multiple stubs.

## Appending datasets: `cappend`

Add the observations of a saved dataset and mark where each one came from:

```stata
clear
input id value
3 30
4 40
end
tempfile more
save `more'
clear
input id value
1 10
2 20
end
cappend using `more', generate(source)
list
```

See the [cappend guide](commands/cappend.md) for storage types, value labels and failures.

## New variables: `cgenerate`

Create variables from expressions, as with `generate`. `cgen` is the short name:

```stata
sysuse auto, clear
cgenerate double price_per_lb = price / weight
bysort foreign (price): cgen rank = _n
list make foreign price rank in 1/5
```

See the [cgenerate guide](commands/cgenerate.md) for the expressions that run in C and for
`exact`, which gives `generate`'s bits from every function.

## Results by group: `cstatsby`

Run a regression for each group and keep one observation per group:

```stata
sysuse auto, clear
cstatsby _b _se e(N), by(foreign) clear: regress price mpg weight
list
```

See the [cstatsby guide](commands/cstatsby.md) for the commands computed in one pass.

## Regression with fixed effects: `creghdfe`, `civreghdfe`, `cppmlhdfe`

Absorb group effects in linear, instrumental-variables and Poisson regressions:

```stata
sysuse auto, clear
creghdfe price weight mpg, absorb(foreign) residuals(r)
predict double fit, xbd
civreghdfe price weight (mpg = length), absorb(foreign)
cppmlhdfe price weight mpg, absorb(foreign) d(fe)
predict double mu, mu
```

See the [creghdfe](commands/creghdfe.md), [civreghdfe](commands/civreghdfe.md) and
[cppmlhdfe](commands/cppmlhdfe.md) guides for several effects, clusters and the bootstrap.

## Linear, logit and probit regression: `cregress`, `clogistic`, `cprobit`

Fit the models of `regress`, `areg`, `logit` and `probit`. `creg` is the short name of `cregress`:

```stata
sysuse auto, clear
creg price mpg weight i.foreign, vce(robust)
cregress price mpg weight, absorb(rep78)
clogistic foreign mpg weight
cprobit foreign mpg weight
margins, dydx(mpg)
```

See the [cregress](commands/cregress.md), [clogistic](commands/clogistic.md) and
[cprobit](commands/cprobit.md) guides for covariance estimators and postestimation.

## SQL queries: `csql`

Install DuckDB once with `csql, install`, then query the data in memory:

```stata
sysuse auto, clear
rename foreign origin
csql, query("SELECT origin, AVG(price) AS mean_price FROM stata GROUP BY origin") clear
list
```

See the [csql guide](commands/csql.md) for table names, result destinations,
missing values, and file queries.

## Numerical precision

Numerical differences depend on the command and inputs. See
[Compatibility](COMPATIBILITY.md) before replacing a command in a workflow
that requires identical results.

## Extensions to generate (cegen)

Compute group means without sorting:

```stata
sysuse auto, clear
cegen double mean_price = mean(price), by(foreign)
list foreign price mean_price in 1/5
```

See the [cegen guide](commands/cegen.md) for supported functions.

## Summary statistics: `csummarize`

Summarize variables, as with `summarize`. `csu` is the short name:

```stata
sysuse auto, clear
csummarize price mpg
csu price if foreign, detail
bysort foreign: csu price mpg
```

See the [csummarize guide](commands/csummarize.md) for options and stored results.

## Distinct values (cdistinct)

Count distinct values separately or jointly:

```stata
sysuse auto, clear
cdistinct rep78 foreign
cdistinct rep78 foreign, joint
```

See the [cdistinct guide](commands/cdistinct.md) for missing values and returned results.

## Removing fixed effects (chdfe)

Create variables with group effects removed:

```stata
sysuse auto, clear
chdfe price weight, absorb(foreign) generate(within_)
summarize within_price within_weight
```

See the [chdfe guide](commands/chdfe.md) for output names and heterogeneous slopes.
