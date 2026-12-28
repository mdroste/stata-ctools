{smcl}
{* *! version 1.7.1 20261227}{...}
{viewerjumpto "Syntax" "cbinscatter##syntax"}{...}
{viewerjumpto "Description" "cbinscatter##description"}{...}
{viewerjumpto "Options" "cbinscatter##options"}{...}
{viewerjumpto "Control and weight handling" "cbinscatter##control_and_weight_handling"}{...}
{viewerjumpto "Examples" "cbinscatter##examples"}{...}
{viewerjumpto "Stored results" "cbinscatter##results"}{...}
{viewerjumpto "References" "cbinscatter##references"}{...}
{viewerjumpto "Acknowledgments" "cbinscatter##acknowledgments"}{...}
{title:Title}

{phang}
{bf:cbinscatter} {hline 2} C-accelerated binned scatter plots


{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmdab:cbinscatter}
{it:yvar} [{it:yvar} ...]
{it:xvar}
{ifin}
{weight}
[{cmd:,} {it:options}]

{p 8 17 2}
{cmd:cbinscatter} {it:yvar xvar} [{it:controls}] {ifin} {weight}{cmd:,}
{opt compat(binsreg)} [{it:binsreg_options}]

{pstd}
As in {cmd:binscatter}, several {it:yvar}s may precede {it:xvar}. The sample is
the observations where every variable is nonmissing, so every {it:yvar} uses
the same sample and the same bins of {it:xvar}. Each {it:yvar} gets its own
binned means and fit line, and all are drawn in one graph, with one series per
{it:yvar} for each by-group; the legend names the {it:yvar} (and the group).
The default {opt savedata()} dataset stores the bins of every {it:yvar}, with the variables
{cmd:y_index} and {cmd:depvar}. Some results have other names than with one
{it:yvar}; see {help cbinscatter##results:Stored results}.

{synoptset 28 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Main}
{synopt:{opt compat(binscatter|binscatter7|binsreg)}}write only {cmd:binscatter}'s files; run the installed {cmd:binscatter}; run the installed {cmd:binsreg}{p_end}
{synopt:{opt n:quantiles(#)}}number of bins (default 20){p_end}
{synopt:{opt c:ontrols(varlist)}}control variables to partial out via OLS{p_end}
{synopt:{opt a:bsorb(varlist)}}fixed effects to absorb via HDFE{p_end}
{synopt:{opt by(varname)}}create separate series by group{p_end}
{synopt:{opt meth:od(method)}}residualization method: {opt classic} (default) or {opt binsreg}{p_end}

{syntab:Line Fitting}
{synopt:{opt line:type(type)}}fit line type: {opt none}, {opt linear} (default), {opt qfit}, {opt cubic}, or {opt connect} (joins the bin means){p_end}

{syntab:Data Options}
{synopt:{opt discrete}}treat x as discrete (one bin per unique value){p_end}
{synopt:{opt xq(varname)}}bins given by the values of {it:varname}{p_end}
{synopt:{opt gen:xq(newvar)}}store each observation's bin in {it:newvar}{p_end}
{synopt:{opt med:ians}}plot bin medians instead of means{p_end}
{synopt:{opt noa:ddmean}}do not add the means back to the residualized x and y{p_end}
{synopt:{opt rd(numlist)}}fit lines separately on each side of these x values{p_end}
{synopt:{opt randvar(varname)}}quantile cutpoints from observations with {it:varname} <= {opt randcut()}{p_end}
{synopt:{opt randcut(#)}}share (or {opt randvar()} cutoff) of the random subsample; default 1{p_end}
{synopt:{opt randn(#)}}expected size of the random subsample{p_end}
{synopt:{opt nofastxtile}}accepted; no effect, because quantiles are always exact{p_end}
{synopt:{opt save:data(filename)}}save bin data to file{p_end}
{synopt:{opt replace}}let {opt savedata()} and {opt savegraph()} overwrite files{p_end}

{syntab:Graph Options}
{synopt:{opt nog:raph}}suppress graph output{p_end}
{synopt:{opt title(string)}}graph title{p_end}
{synopt:{opt yti:tle(string)}}y-axis title (default: yvar name){p_end}
{synopt:{opt xti:tle(string)}}x-axis title (default: xvar name){p_end}
{synopt:{opt legend(string)}}legend options{p_end}
{synopt:{opt colors(string)}}colors for series{p_end}
{synopt:{opt mc:olors(string)}}marker colors for series{p_end}
{synopt:{opt lc:olors(string)}}line colors for series{p_end}
{synopt:{opt savegraph(filename)}}save the graph ({cmd:.gph}) or export it{p_end}
{synopt:{opt m:symbols(string)}}marker symbols for series{p_end}
{synopt:{opt mlabels(string)}}marker labels for series{p_end}
{synopt:{it:twoway_options}}additional twoway graph options{p_end}

{syntab:binscatter legacy options}
{synopt:{opt nbins(#)}, {opt create_xq}, {opt x_q(varname)}, {opt symbols(string)}, {opt unique(string)}, {cmd:linetype(noline)}}accepted as {cmd:binscatter} accepts them; see {help cbinscatter##legacy:Legacy options}{p_end}

{syntab:Reporting}
{synopt:{opt reportreg}}report underlying regression{p_end}
{synopt:{opt v:erbose}}display progress and elapsed times{p_end}
{synopt:{opt thr:eads(#)}}maximum number of threads to use{p_end}
{synoptline}
{p2colreset}{...}
{p 4 6 2}
{opt aweight}s, {opt fweight}s, {opt pweight}s, and {opt iweight}s are allowed;
see {help weight}.


{marker description}{...}
{title:Description}

{pstd}
{cmd:cbinscatter} divides x into quantile bins and plots the mean of y against
the mean of x within each bin. It can adjust for controls and fixed effects,
plot separate series by group, and overlay a polynomial fit. Computation runs
in C; Stata draws the graph.

{* ctools-credit:begin (generated by scripts/sync_attribution.py; edit config/attribution.json)}{...}
{pstd}
See {help cbinscatter##acknowledgments:Acknowledgments} for the authors and
versions of {cmd:binscatter} and {cmd:binsreg}.
{* ctools-credit:end}{...}

{pstd}
Tied x values stay in the same bin, so bins need not contain equal numbers of
observations and some requested bins may be empty. Weights affect cutpoints,
bin means, and fitted lines.

{pstd}
In compiled modes, {cmd:cbinscatter} exits with error 920 if the
dataset has more than 2,147,483,647 observations, even when {cmd:if} or
{cmd:in} selects a smaller sample.


{marker options}{...}
{title:Options}

{dlgtab:Main}

{phang}
{opt nquantiles(#)} specifies the requested number of quantile bins.
The default is 20 and the smallest is 2; the bins of all by() groups must fit
in one matrix ({cmd:c(max_matdim)} rows). {cmd:binscatter} exits with error
198 above 100 quantile bins; {cmd:cbinscatter} allows more. As in
{cmd:binscatter}, if the estimation sample has no more than {it:#} distinct
values of x, x is treated as discrete, and each by-group gets one bin per value
it contains. With {opt controls()} or {opt absorb()}, the values counted are
those of the residualized x plus its mean, stored as a float as in
{cmd:binscatter}. This rule applies only to {cmd:method(classic)}.

{phang}
{opt controls(varlist)} specifies control variables to partial out from both
x and y before computing bins. The residualization is performed via OLS.
Factor variables and time-series operators are allowed.

{phang}
{opt absorb(varlist)} specifies categorical variables representing fixed effects
to absorb from both x and y. Can be combined with {opt controls()}. The variables may be
numeric or string; their values only label groups, so negative, fractional and
large codes are allowed.

{phang}
{opt by(varname)} creates separate scatter series for each level of the
specified variable. As in {cmd:binscatter}, the bins are the quantiles of x in
the whole sample, and each group's points are its means within those bins;
with {cmd:method(binsreg)} each group is binned on its own x, as in
{cmd:binsreg}. Each group gets its own optional fit line. With
{cmd:method(classic)} and a fit line, a group with one observation causes error
2001; {cmd:linetype(none)} avoids it.

{phang}
{opt method(method)} specifies the residualization method when controls or
fixed effects are specified. See Cattaneo, Crump, Farrell, and Feng (2024),
"On Binscatter", for a comparison of these methods.

{phang2}{opt classic} (the default) residualizes both x and y on the
controls/FE, then creates bins based on the residualized x values. This is the
method used by {cmd:binscatter}.{p_end}

{phang2}{opt binsreg} creates bins based on the raw (non-residualized) x values,
then computes the conditional mean of y within each bin after partialling out
controls/FE. Controls and fixed effects enter the regression jointly with bin indicators.{p_end}

{pstd}
Without controls, fixed effects, or {opt by()}, both methods produce the
same bin means, unless x has no more distinct values than {opt nquantiles()}:
{cmd:method(classic)} then makes one bin per value.

{pstd}
With {opt method(binsreg)}, singleton fixed-effect groups are retained in the
bins and in the sample used to center adjusted means.

{marker compat}{...}
{phang}
{opt compat(binscatter)} uses the compiled classic method and treats
{opt savedata()} as a literal stem. Only a CSV and a do-file are written.
For example, {cmd:savedata(plot.csv)} writes {cmd:plot.csv.csv} and
{cmd:plot.csv.do}, leaving {cmd:plot.csv} untouched.

{phang}
{opt compat(binscatter7)} runs the installed {cmd:binscatter} with its
exact draw order, file targets, limits, error behavior and {cmd:e()} results.
Give only {cmd:binscatter}'s options. Restore both
seeds and the original row order to reproduce weighted subsamples. Use
{opt nodraw} for an undisplayed graph. Some legacy conflicts print an
error and return success.

{phang}
{opt compat(binsreg)} runs the installed {cmd:binsreg}, using its grammar,
speed, sample and {cmd:e()} results. Give only {cmd:binsreg}'s options.
Install version 2.2 to match the reference
sample and bin selection rules. Supply positional controls as in
{cmd:cbinscatter y x w, compat(binsreg) nbins(20) at(median)}.
Interacted fixed effects, singleton handling and {opt reghdfeopt()} follow
the installed command.
Use {opt binspos(es)} for equal spacing and {opt binspos(numlist)} without
{opt nbins()} for supplied knots. {opt binsmethod()} selects the original
IMSE procedure. {opt ci()} and {opt cb()} request pointwise and simultaneous
intervals, with {opt simsseed()} for reproducible simulation. The original
{opt savedata()} writes the layer grids and interval endpoints.


{dlgtab:Line Fitting}

{phang}
{opt linetype(type)} specifies the type of fit line to overlay on the scatter.
Options are:

{phang2}{opt none} - no fit line{p_end}
{phang2}{opt linear} (or {opt lfit} or {opt line}) - linear fit (default){p_end}
{phang2}{opt qfit} or {opt quadratic} - quadratic fit{p_end}
{phang2}{opt cubic} - cubic fit{p_end}
{phang2}{opt connect} - connect bin means with lines (no fit){p_end}

{pstd}
Fit lines use the underlying observations.
With {opt method(classic)} and {opt controls()} or {opt absorb()}, the line is
fit to the residualized x and y after adding their sample means back, as
{cmd:binscatter} does, so line and points share one scale and the coefficients
match {cmd:binscatter}'s {cmd:e(y1_coefs)}. With {opt method(binsreg)}, the
polynomial is fit jointly with the controls and absorbed effects and evaluated
at the controls' means (factor-variable terms at 0), as the points are and as
{cmd:binsreg}'s {opt polyreg()} does.
Without controls in the fit, when x has no more distinct values than the
polynomial's order, a lower power is omitted, as {cmd:regress} does in
{cmd:binscatter}. For example, with two distinct values, {cmd:linetype(qfit)}
keeps x^2 and omits x.

{dlgtab:Data Options}

{phang}
{opt discrete} treats x as a discrete variable, creating one bin for each
unique value of x instead of quantile-based bins. With {opt method(binsreg)},
the bin means are adjusted for {opt controls()} and {opt absorb()} as with
quantile bins. As in {cmd:binscatter}, x may have at most half as many
distinct values as the sample has observations; otherwise, the command exits
with error 134. With {opt method(classic)} and {opt controls()} or
{opt absorb()}, this applies to the residualized x, stored as a float as in
{cmd:binscatter}. The bins of all by-groups together must fit in a Stata matrix
({cmd:c(max_matdim)} rows); otherwise, the command exits with error 503.
As in {cmd:binscatter}, {opt discrete} may not be combined with
{opt nquantiles()} (error 198).

{phang}
{opt xq(varname)} takes the bins from {it:varname}, which must hold positive
integers in every observation, as in {cmd:binscatter}. Each value in the sample
is one bin, in ascending order, plotted at the means of x and y within the bin
(the residualized x with {opt controls()} or {opt absorb()}). Observations with
{it:varname} missing are excluded, and {cmd:e(bindata)} numbers the bins by
their values. As in {cmd:binscatter}, {opt xq()} may not be combined with
{opt discrete}, {opt genxq()}, or {opt nquantiles()}; {it:varname} may have at
most half as many distinct values as the sample has observations, or the
command exits with error 134; and with {opt controls()} or {opt absorb()}, a
warning says that the bins should be bins of the residualized x. {opt xq()} is
not allowed with {cmd:method(binsreg)}.

{phang}
{opt genxq(newvar)} stores the quantile bin of each observation in the
sample, as {cmd:binscatter} numbers it ({cmd:1} + the number of cutpoints
below the observation's x, so tied cutpoints skip numbers). With {opt by()}
the bins are those of the pooled x. The variable is a {cmd:byte} (an
{cmd:int} above 100 bins, a {cmd:long} above 32,740), is missing outside the
sample, and is labeled
"{it:#} quantiles of {it:xvar}"; with {opt controls()} or {opt absorb()},
{cmd:binscatter}'s label shows the name of a temporary variable instead. When
x has no more distinct values than {opt nquantiles()}, it is treated as
discrete and, as in {cmd:binscatter}, a note says {opt genxq()} is ignored and
no variable is created. {opt genxq()} may not be combined with {opt xq()} or
{opt discrete}. With {cmd:method(binsreg)}, it holds the bins of that method
(each by-group's own quantiles).

{phang}
{opt medians} plots the medians of x and y within each bin instead of the
means, as {cmd:binscatter} does. The median is the 50th percentile from
{cmd:_pctile}, weighted if weights are specified; with an even count, it is the
average of the two middle values. With discrete bins, x is the bin's value. The
fit lines do not change. {opt medians} is not allowed with
{cmd:method(binsreg)}.

{phang}
{opt noaddmean} does not add the sample means back to the residualized x and y
when {opt controls()} or {opt absorb()} is specified, as in {cmd:binscatter};
the bins, points and fit lines are then on the residuals' scale.
{opt noaddmean} is not allowed with {cmd:method(binsreg)}.

{phang}
{opt rd(numlist)} draws a dashed vertical line at each value of {it:numlist},
which must be in ascending order, and fits the line separately in each
interval: x <= the first value, x above one value and up to the next, and x
above the last value. With {opt controls()} or {opt absorb()}, the intervals
refer to the residualized x. Each line spans its interval, from the first bin
or a break point to the next break point or the last bin. As in
{cmd:binscatter}, the bins are not split at the break points. An interval with
no observations gets no line, and a message says so; an interval with one
observation causes error 2001, as in {cmd:regress}. {cmd:e(coefs)} and
{cmd:e(fit_stats)} have one row per group and interval, ordered by group, and
{cmd:e(rdintervals)} holds the bounds of the intervals. {opt rd()} is not
allowed with {cmd:method(binsreg)}.

{phang}
{opt randvar(varname)}, {opt randcut(#)}, and {opt randn(#)} compute the
quantile cutpoints from a random subsample, as {cmd:binscatter}'s
{cmd:fastxtile} does; all observations are then binned on those cutpoints.
With {opt randvar()}, the subsample is the observations with
{it:varname} <= {opt randcut()} (default 1). Without {opt randvar()},
{opt randcut()} must be strictly between 0 and 1, and each observation gets a
{cmd:runiform()} draw with the sample sorted by x, as in {cmd:binscatter}, so
the same {help set seed:seed} gives the same subsample. {opt randn(#)} sets
{opt randcut()} to {it:#} divided by the sample size, so the subsample has about
{it:#} observations; if {it:#} exceeds the
sample size, the whole sample is used and a note is displayed. With
{opt randn()}, the values of the {opt randvar()} variable must lie in [0,1]. If
there are more bins than subsample observations plus one, the command exits
with error 198. These options have no effect with {opt discrete} or
{opt xq()}. They also have no effect when x is treated as discrete; no draw is
then made, but, unlike {cmd:binscatter}, {cmd:cbinscatter} still exits with an
error for invalid values. With weights and ties in x, the tied observations
drawn may differ from those of {cmd:binscatter}. These options are not allowed
with {cmd:method(binsreg)} or {opt nofastxtile}.

{phang}
{opt savedata(filename)} saves the bin data. If {it:filename} has no extension
and the default method is used, three files are written:
{it:filename}{cmd:.csv} and {it:filename}{cmd:.do}, as in {cmd:binscatter}, and
{it:filename}{cmd:.dta}. The {cmd:.csv} file holds the scatter points in
{cmd:binscatter}'s layout and number format: {it:xvar} for each by-group, then
each {it:yvar} for each group. The {cmd:.do} file reads the {cmd:.csv} file
with {cmd:insheet}, labels the variables, and redraws the graph with
{cmd:binscatter}'s {cmd:twoway} command. The {cmd:.dta} file holds the bins
({cmd:by_group}, {cmd:bin_id}, {cmd:x_mean}, {cmd:y_mean}, {cmd:n_obs}, and,
with several {it:yvar}s, {cmd:y_index} and {cmd:depvar}). If {it:filename} has
an extension (for example, {cmd:mybins.dta}), or with {cmd:method(binsreg)},
only a Stata dataset is written. File names ending in {cmd:.csv} or
{cmd:.do} are invalid for binary datasets. In compiled modes the command
lists and checks the destinations before fitting. Existing files require
{opt replace}. For an implicit {cmd:.dta} or a nonstandard extension the
dataset must have the label {cmd:cbinscatter bin data} and its variables
must match a bin layout described above.
Specify {cmd:plot.dta} explicitly to overwrite a different dataset. Writes
are sequential, so a disk error can leave an incomplete set of files.

{dlgtab:Graph Options}

{phang}
{opt nograph} suppresses the graph. Bin statistics are still stored in
{cmd:e()}.

{phang}
{opt title()}, {opt ytitle()}, {opt xtitle()} specify graph and axis titles.
Defaults for axis titles are the variable names. As in {cmd:binscatter}, they
are passed to {cmd:twoway} as typed, after the defaults, so suboptions such as
{cmd:title("Text", size(small))}, several lines ({cmd:title("One" "Two")}) and
empty titles ({cmd:ytitle("")}) work as in {help title_options}.

{phang}
{opt legend()} specifies legend options, merged after the default legend as in
{cmd:binscatter}: with one series the default is {cmd:legend(off)}, which
{cmd:legend(on)} overrides. With {opt by()}, each key reads
{it:byvar}{cmd:=}{it:value}, the value's label when it has one.

{phang}
{opt colors(string)} specifies colors for the scatter series when using
{opt by()}. Default colors match those used by {cmd:binscatter}: with one
series (and no {cmd:linetype(connect)}) the first color marks the bins and the
second draws the line; otherwise the {it:i}th series takes the {it:i}th color.

{phang}
{opt mcolors(string)} and {opt lcolors(string)} set the marker colors and the
line colors (of fit lines and of {cmd:linetype(connect)}) separately; the
{it:i}th color applies to the {it:i}th series, as in {cmd:binscatter}. Each
defaults to the colors of {opt colors()}, as described above.

{phang}
{opt savegraph(filename)} saves the graph after drawing it, as
{cmd:binscatter} does: with {cmd:graph save} for a {cmd:.gph} file or a name
without an extension, otherwise with {cmd:graph export} (the extension gives
the format). An existing file is overwritten only with {opt replace};
otherwise, the command exits with error 602 before computing anything.
{opt savegraph()} is not allowed with {opt nograph}.

{phang}
{opt msymbols(string)} (abbreviation {opt m()}) specifies marker symbols for
the scatter series, the {it:i}th symbol for the {it:i}th series, as in
{cmd:binscatter}. Default is filled circles (O).

{phang}
{opt mlabels(string)} specifies marker labels for the scatter series. The
{it:i}th word labels every bin marker of the {it:i}th series; use quotes for
labels containing spaces. {cmd:binscatter} has no equivalent option.

{phang}
{it:twoway_options} are any other options; they are passed to {cmd:twoway}.
With {opt nograph}, they are still checked, so an invalid option causes an
error; {opt name()} and {opt saving()} then have no effect.

{phang}
{opt replace} lets {opt savedata()} and {opt savegraph()} overwrite existing
files, as in {cmd:binscatter}.

{phang}
{opt nofastxtile} is accepted for compatibility and has no effect, because
quantiles are always computed exactly. As in {cmd:binscatter}, it may not be
combined with {opt randvar()}, {opt randcut()}, or {opt randn()}.

{pstd}
When {cmd:binscatter} displays an error message but exits without an error
code (for example, {opt xq()} with {opt discrete}), {cmd:cbinscatter} exits
with error 198.

{pstd}
With several {it:yvar}s, all {it:yvar}s share the bins, the random subsample,
and the {opt genxq()} variable.

{dlgtab:Reporting}

{phang}
{opt reportreg} displays the regressions behind the fit lines, as
{cmd:binscatter} does, on the same sample as the bins. With one {it:yvar}, it
stores their coefficients in {cmd:e(reportreg_b)}. The regressions use the
centered, scaled x of the plotted curve. The report transforms coefficients
and standard errors back to powers of x. All weight types are allowed.
With {opt iweight}s, absorbed effects enter these regressions as indicators.

{pmore}
Each indicator level has one column across groups and {opt rd()} intervals.
A reference level has coefficient zero. A level absent from a group has
a missing coefficient. If an absorbed variable cannot serve as a Stata
factor variable, levels use ascending ranks from 1 over the estimation sample.

{phang}
{opt verbose} displays a timing breakdown after the results.

{phang}
{opt threads(#)} sets the maximum number of threads (1–256).
{cmd:threads(0)}, the default, uses the {help ctools##threads:ctools setting}.


{marker control_and_weight_handling}{...}
{title:Control and weight handling}

{pstd}
Observations with a missing or zero weight are excluded. A negative weight is an
error (402), as is a noninteger {opt fweight} (401). Factor-variable controls and interactions are
expanded before estimation, and collinear controls are omitted. With
{opt method(classic)}, the controls omitted are those that {helpb regress} omits
({helpb areg} with one absorbed variable, {cmd:reghdfe} with several). One absorbed
variable is removed exactly, several by iterative projection; if the iterations
do not converge, the command exits with error 459.{p_end}


{marker examples}{...}
{title:Examples}

{pstd}Basic binned scatter plot:{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}
{phang2}{cmd:. cbinscatter price mpg}{p_end}

{pstd}With 10 bins and no fit line:{p_end}
{phang2}{cmd:. cbinscatter price mpg, nquantiles(10) linetype(none)}{p_end}

{pstd}Control for other variables:{p_end}
{phang2}{cmd:. cbinscatter price mpg, controls(weight length)}{p_end}

{pstd}With fixed effects:{p_end}
{phang2}{cmd:. webuse nlswork, clear}{p_end}
{phang2}{cmd:. cbinscatter ln_wage tenure, absorb(idcode year)}{p_end}

{pstd}Separate series by group:{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}
{phang2}{cmd:. cbinscatter price mpg, by(foreign) nquantiles(10)}{p_end}

{pstd}Quadratic fit with custom titles:{p_end}
{phang2}{cmd:. cbinscatter price mpg, linetype(qfit) title("Price vs Fuel Efficiency") ytitle("Price (USD)") xtitle("Miles per Gallon")}{p_end}

{pstd}With weights:{p_end}
{phang2}{cmd:. cbinscatter price mpg [aw=weight], nquantiles(15)}{p_end}

{pstd}Medians, separate fits on each side of 25 mpg, and the bins in a variable:{p_end}
{phang2}{cmd:. cbinscatter price mpg, medians rd(25) genxq(mpg_bin)}{p_end}

{pstd}Run the remaining examples together in a do-file. They use temporary
files for the bin datasets. To keep a dataset, give {opt savedata()} a
new filename ending in {cmd:.dta}.{p_end}
{phang2}{cmd:. tempfile mybins classic_bins binsreg_bins}{p_end}

{pstd}Save the bin data without displaying a graph.{p_end}
{phang2}{cmd:. cbinscatter price mpg, nograph savedata("`mybins'")}{p_end}
{phang2}{cmd:. describe using "`mybins'"}{p_end}

{pstd}Using the binsreg method (Cattaneo et al.):{p_end}
{phang2}{cmd:. cbinscatter price mpg, controls(weight) method(binsreg)}{p_end}

{pstd}Compare classic vs binsreg methods:{p_end}
{phang2}{cmd:. cbinscatter price mpg, controls(weight) method(classic) savedata("`classic_bins'")}{p_end}
{phang2}{cmd:. cbinscatter price mpg, controls(weight) method(binsreg) savedata("`binsreg_bins'")}{p_end}


{marker legacy}{...}
{dlgtab:Legacy options}

{pstd}
The legacy options of {cmd:binscatter} 7.02 work as in {cmd:binscatter} and
display the same note: {opt nbins(#)} means {opt nquantiles(#)},
{opt create_xq} means {cmd:genxq(q_}{it:xvar}{cmd:)}, {opt x_q(varname)} means
{opt xq(varname)}, {opt symbols()} means {opt msymbols()},
{cmd:linetype(noline)} means {cmd:linetype(none)}, and {opt unique()} is
ignored. If an option is specified together with its legacy form,
{cmd:cbinscatter} displays {cmd:binscatter}'s message and exits with error 198
({cmd:binscatter} stops with return code 0). {cmd:binscatter} ignores its
legacy {opt method()} option; in {cmd:cbinscatter}, {opt method()} sets the
residualization method.

{marker binsreg}{...}
{dlgtab:Differences from binsreg}

{pstd}
{cmd:method(binsreg)} computes {cmd:binsreg}'s binned means on fixed quantile
bins of the raw x. This compiled method omits the following features
({help cbinscatter##compat:compat(binsreg)} has them):

{phang2}o the IMSE-optimal number of bins, {opt binsmethod()}, {opt nbinsrot()},
{opt binspos()}, {opt pselect()}, and {opt sselect()};{p_end}
{phang2}o {opt dots(p s)} with p > 0, {opt line()}, {opt ci()}, {opt cb()},
{opt deriv()}, {opt at()}, {opt vce()}, {opt level()}, and {opt nsims()} (no
confidence intervals, bands, or tests);{p_end}
{phang2}o {opt polyreg(p)} with p > 3 (the fit is at most cubic,
{cmd:linetype(cubic)});{p_end}
{phang2}o {opt samebinsby}, {opt bycolors()}, {opt bysymbols()}, and
{opt bylpatterns()} (each by-group is binned separately; use {opt colors()},
{opt mcolors()}, {opt lcolors()}, and {opt msymbols()});{p_end}
{phang2}o {opt masspoints()}, {opt dfcheck()}, and {opt reghdfeopt()};{p_end}
{phang2}o {opt noplot} (use {opt nograph}), and {opt plotxrange()} and
{opt plotyrange()} (use {cmd:xscale()} or {cmd:yscale()});{p_end}
{phang2}o {cmd:binsreg}'s {opt savedata()} layout.{p_end}

{pstd}
In the compiled method specify {cmd:binsreg}'s positional controls ({cmd:binsreg y x w1 w2}) in
{opt controls(w1 w2)}; with more than two variables, {cmd:cbinscatter}, like
{cmd:binscatter}, reads them as several y variables and one x. {cmd:binsreg}'s
{cmd:e()} results are not stored; see
{help cbinscatter##results:Stored results} for those of {cmd:cbinscatter}.

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:cbinscatter} stores the following in {cmd:e()}:

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}number of observations used{p_end}
{synopt:{cmd:e(N_dropped)}}observations dropped due to missing values (one {it:yvar} only){p_end}
{synopt:{cmd:e(nquantiles)}}requested number of quantile bins{p_end}
{synopt:{cmd:e(num_groups)}}number of by-groups{p_end}
{synopt:{cmd:e(num_depvars)}}with several {it:yvar}s, their number{p_end}
{synopt:{cmd:e(discrete)}}1 if the bins are the values of x ({opt discrete}, or no more values than {opt nquantiles()}){p_end}

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:cbinscatter}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(depvar)}}dependent variable (variables){p_end}
{synopt:{cmd:e(xvar)}}x variable{p_end}
{synopt:{cmd:e(controls)}}control variables{p_end}
{synopt:{cmd:e(absorb)}}absorbed fixed effects{p_end}
{synopt:{cmd:e(by)}}by variable{p_end}
{synopt:{cmd:e(linetype)}}fit line type{p_end}
{synopt:{cmd:e(rd)}}with {opt rd()}, the break points{p_end}
{synopt:{cmd:e(graphcmd)}}the {cmd:twoway} command that drew the graph (not with {opt nograph}){p_end}

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Matrices with one {it:yvar}}{p_end}
{synopt:{cmd:e(bindata)}}one row per bin (unused rows, at the end, are missing); the columns are, in order, by-group, bin, mean of x, mean of y, and number of observations{p_end}
{synopt:{cmd:e(coefs)}}with a fit line, its coefficients, one row per by-group (and {opt rd()} interval); the columns are, in order, constant, x, x^2, x^3{p_end}
{synopt:{cmd:e(fit_basis)}}with a fit line, stable curve representation: a0, a1, a2, a3, center, scale; evaluate a0+a1*z+a2*z^2+a3*z^3 with z=(x-center)/scale{p_end}
{synopt:{cmd:e(fit_stats)}}with a fit line, R-squared and number of observations of each fit{p_end}
{synopt:{cmd:e(reportreg_b)}}with {opt reportreg}, the coefficients of each group's fit regression, one row per by-group (and {opt rd()} interval){p_end}

{p2col 5 20 24 2: Matrices with several {it:yvar}s}{p_end}
{synopt:{cmd:e(bindata_y}{it:#}{cmd:)}}as {cmd:e(bindata)}, for the {it:#}th {it:yvar}{p_end}
{synopt:{cmd:e(coefs_y}{it:#}{cmd:)}}as {cmd:e(coefs)}, for the {it:#}th {it:yvar}{p_end}
{synopt:{cmd:e(fit_basis_y}{it:#}{cmd:)}}as {cmd:e(fit_basis)}, for the {it:#}th {it:yvar}{p_end}

{p2col 5 20 24 2: Matrices in both cases}{p_end}
{synopt:{cmd:e(rdintervals)}}with {opt rd()}, each interval's bounds ({cmd:gt}, {cmd:lt_eq}), as in {cmd:binscatter}{p_end}
{synopt:{cmd:e(y}{it:#}{cmd:_coefs)}}with a fit line, {cmd:binscatter}'s coefficients of the {it:#}th y's fits: the x terms from the highest power down and {cmd:_cons}, one row per by() group and {opt rd()} interval, named {cmd:by}{it:#}{cmd::rd}{it:#}{p_end}
{synopt:{cmd:e(byvalues)}}with a numeric {opt by()} variable, its values, one row per group ({cmd:by1}, {cmd:by2}, ...), as in {cmd:binscatter}{p_end}

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Functions}{p_end}
{synopt:{cmd:e(sample)}}marks the estimation sample, as in {cmd:binscatter}{p_end}


{marker references}{...}
{title:References}

{phang}
Cattaneo, M. D., R. K. Crump, M. H. Farrell, and Y. Feng. 2024. On Binscatter.
{it:American Economic Review} 114(5): 1488-1514.
{browse "https://doi.org/10.1257/aer.20221576"}


{title:Author}

{pstd}
Michael Droste{break}
{browse "https://github.com/mdroste/stata-ctools":github.com/mdroste/stata-ctools}


{* ctools-attribution:begin (generated by scripts/sync_attribution.py; edit config/attribution.json)}{...}
{marker acknowledgments}{...}
{title:Acknowledgments}

{pstd}
{cmd:cbinscatter} reimplements {cmd:binscatter}, written by Michael Stepner.
With {cmd:method(binsreg)}, it follows the binned means of {cmd:binsreg},
written by Matias D. Cattaneo, Richard K. Crump, Max H. Farrell, and Yingjie
Feng.

{pstd}
{cmd:cbinscatter} is pinned to these versions:

{p2colset 9 27 29 2}{...}
{p2col:Command}{cmd:binscatter}{p_end}
{p2col:Authors}Michael Stepner{p_end}
{p2col:Version}7.02{p_end}
{p2col:Date}November 24, 2013{p_end}
{p2col:Header line}{cmd:*! version 7.02  24nov2013  Michael Stepner}{p_end}
{p2col:Source}SSC ({cmd:ssc install binscatter}), distributed November 24,
2013. Also available at
{browse "https://github.com/michaelstepner/binscatter":github.com/michaelstepner/binscatter}.{p_end}
{p2col:Latest version?}Yes, as of November 25, 2026.{p_end}
{p2colreset}{...}

{p2colset 9 27 29 2}{...}
{p2col:Command}{cmd:binsreg}{p_end}
{p2col:Authors}Matias D. Cattaneo, Richard K. Crump, Max H. Farrell, and
Yingjie Feng{p_end}
{p2col:Version}2.2{p_end}
{p2col:Date}August 20, 2026{p_end}
{p2col:Header line}{cmd:*! version 2.2 20-AUG-2026}{p_end}
{p2col:Source}GitHub (nppackages/binsreg)
({cmd:net install binsreg, from(https://raw.githubusercontent.com/nppackages/binsreg/main/stata)}),
distributed August 20, 2026. {cmd:binsreg} is not on SSC.{p_end}
{p2col:Latest version?}Yes, as of November 25, 2026.{p_end}
{p2colreset}{...}

{pstd}
Use {cmd:which} to check the installed versions of the original ado-files.
{help ctools##acknowledgments:help ctools} lists the reference versions for
the package.

{pstd}
Please report bugs and questions about {cmd:cbinscatter} at
{browse "https://github.com/mdroste/stata-ctools/issues":github.com/mdroste/stata-ctools/issues}.
The authors of {cmd:binscatter} and {cmd:binsreg} do not maintain
{cmd:cbinscatter}. Undocumented differences between {cmd:cbinscatter} and the
original commands are bugs in {cmd:cbinscatter}.

{pstd}
According to its help file, {cmd:binscatter} is based on a program first
written by Jessica Laird, and was developed under the guidance of Raj Chetty
and John Friedman with suggestions and testing from Laszlo Sandor.

{pstd}
If you use {cmd:cbinscatter} in published work, please cite the original
command:

{phang2}Stepner, M. 2013. BINSCATTER: Stata module to generate binned
scatterplots. Statistical Software Components S457709, Boston College
Department of Economics.{p_end}

{phang2}Cattaneo, M. D., R. K. Crump, M. H. Farrell, and Y. Feng. 2024. On
Binscatter. {it:American Economic Review} 114(5): 1488-1514.{p_end}
{* ctools-attribution:end}{...}


{title:Also see}

{psee}
Online: {browse "https://github.com/michaelstepner/binscatter":binscatter} (if installed),
{help ctools}, {help creghdfe}, {help twoway}
{p_end}
