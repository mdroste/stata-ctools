# cbinscatter

Create binned scatter plots.

## Overview

`cbinscatter` groups x values into quantile bins and plots the mean of y against the mean of x in each bin. C code performs the calculations; Stata draws the graph.

## Syntax

```text
cbinscatter yvar [yvar ...] xvar [if] [in] [weight] [, options]
cbinscatter yvar xvar [controls] [if] [in] [weight], compat(binsreg) [binsreg_options]
```

## Options

### Main options

| Option | Description |
|--------|-------------|
| `nquantiles(#)` (`n()`) | Number of bins (default 20, at least 2; the bins of all `by()` groups together may not exceed `c(max_matdim)`). Unlike binscatter, more than 100 bins are allowed |
| `controls(varlist)` | Control variables to partial out via OLS |
| `absorb(varlist)` | Fixed effects to absorb via HDFE (numeric or string; any codes) |
| `by(varname)` | Create separate series by group |
| `method(string)` | `classic` (default) residualizes x and y; `binsreg` bins raw x and adjusts bin means jointly with controls. `classic` makes one bin per value when x has at most `nquantiles()` distinct values; `binsreg` does not |
| `compat(binscatter)` | Use the classic method and write only the CSV and do-file for `savedata()` |
| `compat(binscatter7)` | Run installed `binscatter` with its own draw order, graph options, output files and legacy errors |
| `compat(binsreg)` | Run the installed `binsreg`, including its positional controls, estimation sample, and results |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |

### Line fitting options

| Option | Description |
|--------|-------------|
| `linetype(type)` | Fit line type: `none`, `linear` (default; also `lfit`, `line`), `qfit`/`quadratic`, `cubic`; `connect` joins the bin means without a fit |

### Data options

| Option | Description |
|--------|-------------|
| `discrete` | Treat x as discrete (one bin per unique value) |
| `xq(varname)` | Bins given by the values (positive integers) of a variable, as binscatter's `xq()` |
| `genxq(newvar)` | Store each observation's bin number, as binscatter's `genxq()` does |
| `medians` | Plot bin medians instead of means (computed as by `_pctile`, with weights if specified) |
| `noaddmean` | Keep the residualized x and y without their means (with `controls()`/`absorb()`) |
| `rd(numlist)` | Fit lines separately on each side of these x values; dashed lines at them |
| `randvar(varname)`, `randcut(#)`, `randn(#)` | Quantile cutpoints from a random subsample, as binscatter's `fastxtile` (the same draws under the same seed). `randn(#)` is the expected size of the subsample |
| `nofastxtile` | Accepted; no effect, because quantiles are always exact |
| `savedata(filename)` | Save the bin data. Without an extension, writes `filename.dta` and, with the classic method, binscatter's `filename.csv` and `filename.do`; with an extension or `method(binsreg)`, writes only the `.dta` file |
| `replace` | Let `savedata()` and `savegraph()` overwrite files |

`medians`, `noaddmean`, `rd()`, `xq()` and the random-subsample options belong to the classic method and
are not allowed with `method(binsreg)`. They can be combined with several y variables, `by()`, `controls()` and `absorb()`.

### Saving bin data

To replace `binscatter` in a script, use `compat(binscatter)`. Its
`savedata()` argument is a literal stem. For example, `savedata(plot.csv)`
writes `plot.csv.csv` and `plot.csv.do`. It leaves `plot.csv` and any
`plot.csv.dta` untouched. This mode uses the compiled classic method.

In compiled modes the command lists the destinations before fitting and
checks for existing files unless `replace` is specified. To save just a
Stata dataset use an explicit `.dta` path. File names ending in `.csv`
or `.do` cannot be used for a binary dataset. With `replace`, an implied
`.dta` or a nonstandard extension can overwrite an existing file only if
it has the label `cbinscatter bin data` and its variables match the
single- or multiple-outcome bin layout. Name
`plot.dta` explicitly to overwrite a different dataset. Writes are
sequential and a disk error can leave an incomplete set of files.

### Graph options

| Option | Description |
|--------|-------------|
| `nograph` | Suppress graph output |
| `title(string)` | Graph title |
| `ytitle(string)` | Y-axis title (default: variable name) |
| `xtitle(string)` | X-axis title (default: variable name) |
| `legend(string)` | Legend options |
| `colors(string)` | Colors for series |
| `mcolors(string)`, `lcolors(string)` | Marker and line colors for series, as in binscatter |
| `savegraph(filename)` | `graph save` (.gph or no extension) or `graph export` the graph; needs `replace` to overwrite |
| `msymbols(string)` (`m()`) | Marker symbols for series |
| `mlabels(string)` | Text labels for the plotted series |
| *twoway_options* | Additional options passed to `twoway` |

### binscatter legacy options
`nbins(#)`, `create_xq`, `x_q(varname)`, `symbols()`, `unique()` and `linetype(noline)` work as in
binscatter 7.02, including its messages. If an option is given in both its current and its legacy form,
cbinscatter displays binscatter's message and exits with error 198 (binscatter exits with r(0)).

### Exact classic draws

Use `compat(binscatter7)` when weighted ties or subsampling affect exact
reproduction. Set both the RNG and sort seed and restore the original row
order. This mode delegates all arguments except `compat()` to installed
`binscatter`. Use `nodraw` for an undisplayed graph. Its limits and file
replacement behavior apply. Some legacy option conflicts print an error
and return success. The compiled option `compat(binscatter)` controls file
targets and retains the ctools binning algorithm.

### Differences from binsreg

For the original `binsreg` syntax use `compat(binsreg)`. This option
runs the installed command at its usual speed with its own options and
`e()` results. Install version 2.2 to match the reference sample and bin
selection rules. Positional controls, `at()`, interacted fixed effects,
`reghdfeopt()` and the handling of singletons then follow that installation.
Omit ctools options such as `method()` and `threads()`. These templates use your
own variables:

```stata template
cbinscatter y x w, compat(binsreg) nbins(20) at(median)
cbinscatter y x w, compat(binsreg) nbins(20) absorb(g) reghdfeopt(keepsingletons)
cbinscatter y x, compat(binsreg) nbins(5) by(g) samebinsby binspos(es)
cbinscatter y x, compat(binsreg) binsmethod(rot) pselect(1) sselect(1)
cbinscatter y x, compat(binsreg) nbins(5) dots(1 1) line(2 2) deriv(1) ///
    ci(2 2) cb(2 2) vce(robust) simsseed(231) savedata(curves) nodraw
```

For user-supplied knots specify `binspos(numlist)` and omit `nbins()`.
Simultaneous bands use the installed command's `nsims()`, `simsgrid()`
and `simsseed()`. Its `savedata()` contains separate layer grids and
confidence endpoints. Its `e()` stores degree and smoothness, critical
values, group counts and available selection constants. Optional
`usegtools` support depends on the installed packages.

`method(binsreg)` computes binsreg's binned means on fixed quantile bins of the raw x. The following
binsreg features are unavailable in this compiled method: IMSE-optimal bins
(`nbins()` selection, `binsmethod()`, `nbinsrot()`, `binspos()`, `pselect()`/`sselect()`), `dots(p s)`
with p > 0, `line()`, `ci()`, `cb()`, `deriv()`, `at()`, `vce()`, `level()`, `nsims()`; `polyreg(p)` above 3
(at most `linetype(cubic)`); `samebinsby`, `bycolors()`, `bysymbols()`, `bylpatterns()` (each group is
binned on its own; series take `colors()`, `mcolors()`, `lcolors()`, `msymbols()`); `masspoints()`,
`dfcheck()`, `noplot` (use `nograph`), `plotxrange()`/`plotyrange()` (use `xscale()`/`yscale()`),
`reghdfeopt()`, binsreg's `savedata()` layout, and binsreg's `e()` results. Give binsreg's positional controls
(`binsreg y x w1 w2`) in `controls(w1 w2)`; as in binscatter, a varlist of more than two variables means
several y variables and one x.

With `method(binsreg)`, singleton fixed-effect groups are kept, both in the bins and in the sample used to
center the adjusted means. To compare with `binsreg`, run `binsreg` with `reghdfeopt(keepsingletons)` and the
same bins; dropping singletons can shift the adjusted means even when the bin contrasts agree.

### Reporting options

| Option | Description |
|--------|-------------|
| `reportreg` | Report the regressions behind the fit lines; with one y variable, store them in `e(reportreg_b)` |
| `verbose` | Display a timing breakdown after the results |

### Weights
Supports `aweight`, `fweight`, `pweight`, and `iweight`.

## Examples

```stata
* Basic binned scatter plot
sysuse auto, clear
cbinscatter price mpg

* With 10 bins and no fit line
cbinscatter price mpg, nquantiles(10) linetype(none)

* Control for other variables
cbinscatter price mpg, controls(weight length)

* With fixed effects
webuse nlswork, clear
cbinscatter ln_wage tenure, absorb(idcode year)

* Separate series by group
sysuse auto, clear
cbinscatter price mpg, by(foreign) nquantiles(10)

* Quadratic fit with custom titles
cbinscatter price mpg, linetype(qfit) title("Price vs Fuel Efficiency") ///
    ytitle("Price (USD)") xtitle("Miles per Gallon")

* With weights
cbinscatter price mpg [aw=weight], nquantiles(15)

* Inspect a temporary bin dataset without displaying a graph
tempfile mybins
cbinscatter price mpg, nograph savedata("`mybins'")
describe using "`mybins'"

* Cubic fit with verbose timing
cbinscatter price mpg, linetype(cubic) verbose
```

## Stored results

`cbinscatter` stores the following in `e()`:

### Scalars

| Result | Description |
|--------|-------------|
| `e(N)` | Number of observations used |
| `e(N_dropped)` | Observations dropped because of missing values (one y variable only) |
| `e(nquantiles)` | Number of bins |
| `e(num_groups)` | Number of by-groups |
| `e(num_depvars)` | With several y variables, their number |
| `e(discrete)` | 1 if the bins are the values of x |

### Macros

| Result | Description |
|--------|-------------|
| `e(cmd)` | `cbinscatter` |
| `e(cmdline)` | Command as typed |
| `e(depvar)` | Y variable (variables) |
| `e(xvar)` | X variable |
| `e(controls)` | Control variables |
| `e(absorb)` | Absorbed fixed effects |
| `e(by)` | By variable |
| `e(linetype)` | Fit line type |
| `e(rd)` | With `rd()`, the break points |
| `e(graphcmd)` | The `twoway` command that drew the graph (not with `nograph`) |

### Matrices

With several y variables, `e(bindata)`, `e(coefs)` and `e(fit_basis)` are stored
for each one as `e(bindata_y#)`, `e(coefs_y#)` and `e(fit_basis_y#)`;
`e(fit_stats)` and `e(reportreg_b)` are not stored. The coefficient and fit
matrices need a fit line.

| Result | Description |
|--------|-------------|
| `e(bindata)` | One row per bin (unused rows, at the end, are missing). Columns in order: by-group, bin, mean of x, mean of y, number of observations |
| `e(coefs)` | Fit line coefficients per by-group (and `rd()` interval). Columns in order: constant, x, x^2, x^3 |
| `e(fit_basis)` | Stable curve coefficients a0, a1, a2, a3, center, scale; evaluate in z = (x - center) / scale |
| `e(fit_stats)` | R-squared and number of observations of each fit |
| `e(reportreg_b)` | With `reportreg`, the coefficients of each fit regression, one row per by-group (and `rd()` interval) |
| `e(rdintervals)` | With `rd()`, each interval's bounds (`gt`, `lt_eq`), as in binscatter |
| `e(y#_coefs)` | Fit coefficients of the #th y variable, as in binscatter: x terms from the highest power down, then `_cons`; one row per `by#:rd#` |
| `e(byvalues)` | With a numeric `by()`, its values (rows `by1`, `by2`, ...), as in binscatter |

`reportreg` fits the centered, scaled polynomial behind the plotted line and
reports coefficients and standard errors in powers of x. In `e(reportreg_b)`
each indicator level has a common column across groups and `rd()` intervals.
A reference level has coefficient zero. An absent level has a missing
coefficient. Absorbed variables that cannot serve as Stata factor variables
use ascending ranks from 1 over the estimation sample.

### Functions

| Result | Description |
|--------|-------------|
| `e(sample)` | The estimation sample, as in binscatter |

## How binning works

1. **Residualization** (if controls or absorb specified):
   - OLS residualization for controls
   - Collinear controls are omitted as `regress` omits them (`areg` with one absorbed variable, `reghdfe` with several)
   - HDFE absorption for fixed effects

2. **Bin Assignment**:
   - Observations sorted into equal-sized quantile bins (tied x values share a bin)
   - Cutpoints match `xtile`

3. **Bin Statistics**:
   - Mean of x and y computed within each bin

4. **Line Fitting**:
   - Fit computed from microdata (not bin means)
   - Supports linear, quadratic, and cubic fits
   - Powers of centered, scaled x; redundant terms are omitted, as `regress` does

## Technical notes

- Missing values in x, y, controls, or absorb variables drop observations
- `absorb()` values only label groups: negative, fractional, large (e.g. 11-digit) and string codes are allowed
- With `by()`, all groups use the quantile bins of the pooled sample, as in `binscatter`, and each group gets its own fit line; with a fit line, a group with one observation is error 2001 (`linetype(none)` avoids it). With `method(binsreg)`, each group is binned separately.
- The `discrete` option creates one bin per unique x value; with `method(binsreg)` those means are adjusted for controls/absorb like quantile bins
- Graphs and saved graph commands evaluate the centered polynomial in `e(fit_basis)` to avoid cancellation when x has a large offset. The raw-power coefficients are in `e(coefs)`.
- `method(classic)` with controls/absorb fits the line to the residualized data with the sample means added back (binscatter's convention), so `e(coefs)` matches binscatter's `e(y1_coefs)` (which lists `_cons` last)
- `method(binsreg)` fits the polynomial jointly with the controls and absorbed effects and evaluates it, like the points, at the controls' means, with factor-variable terms at 0 (binsreg's convention)

## Comparison with binscatter

`binscatter` absorbs fixed effects through `areg`. `cbinscatter` absorbs them itself:
one variable exactly, several by iteration (error 459 if the iterations do not
converge).

## Controls and weights

Weights may be expressions, such as `[aw=1+abs(z)]`. Observations with a missing
or zero weight are excluded. A negative weight is error 402, a noninteger
frequency weight error 401. `controls()` accepts factor variables and interactions, such
as `controls(i.category c.z#i.category)`. y and x must be numeric variables.

With `method(binsreg)`, collinear controls are omitted, also with `absorb()`, so
a duplicate control does not change the bin means. If the adjustment cannot be
computed, `cbinscatter` exits with an error.

## See also

- [ctools Overview](../../README.md)
- [creghdfe](creghdfe.md) - Regression with HDFE
- binscatter - Original Stata implementation (if installed)
