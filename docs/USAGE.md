# Examples

Each example starts with fresh data and can be run separately. See the
[command guides](README.md#command-guides) for options and limits.

Memory use varies by command and dataset. For wide datasets, `csort, stream(#)`
reduces the memory used to reorder variables. See [csort](commands/csort.md).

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
"Acme"
"Acme Inc"
"Beta"
end
cfuzzyjoin group company, generate(company_group) threshold(0.4)
list
```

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
