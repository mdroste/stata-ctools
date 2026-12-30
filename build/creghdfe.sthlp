{smcl}
{* *! version 1.7.2 20261230}{...}
{viewerjumpto "Syntax" "creghdfe##syntax"}{...}
{viewerjumpto "Description" "creghdfe##description"}{...}
{viewerjumpto "Options" "creghdfe##options"}{...}
{viewerjumpto "Prediction" "creghdfe##prediction"}{...}
{viewerjumpto "Examples" "creghdfe##examples"}{...}
{viewerjumpto "Stored results" "creghdfe##results"}{...}
{viewerjumpto "Acknowledgments" "creghdfe##acknowledgments"}{...}
{title:Title}

{phang}
{bf:creghdfe} {hline 2} C-accelerated high-dimensional fixed effects regression


{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmdab:creghdfe}
{depvar}
[{indepvars}]
{ifin}
{weight}
[{cmd:,} {opt a:bsorb(varlist)} {it:options}]

{synoptset 28 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Model}
{synopt:{opt compat(reghdfe)}}run the installed {cmd:reghdfe} for the entire fit{p_end}
{synopt:{opt a:bsorb(absvars[, suboptions])}}categorical variables representing fixed effects to absorb, with optional heterogeneous slopes and {it:newvar}{cmd:=} targets; optional; suboptions {opt save:fe} (or {opt g:enerate}), {opt replace}, {opt noi:sily}{p_end}
{synopt:{opt noab:sorb}}absorb only the constant (the default without {opt absorb()}); ignored with {opt absorb()}, as in {cmd:reghdfe}{p_end}
{synopt:{opt nocon:stant}}do not report {cmd:_cons}{p_end}
{synopt:{opt keepsin:gletons}}keep singleton groups{p_end}
{synopt:{opt dof:adjustments(doftype)}}degrees of freedom adjustment method{p_end}
{synopt:{opt groupv:ar(newvar)}}save the mobility group identifier in a new variable{p_end}
{synopt:{opt g:roup(groupid)}}use an existing group identifier to fit one row per group, with model variables constant within groups{p_end}
{synopt:{opt i:ndividual(indvar)}}individual identifier, with {opt group()}; include {it:indvar} in {opt absorb()} to absorb individual fixed effects{p_end}
{synopt:{opt ag:gregation(mean|sum)}}how the individual effects add up within a group; default {cmd:mean}{p_end}

{syntab:SE/Robust}
{synopt:{opt vce(vcetype)}}variance estimator; {opt un:adjusted} (default; also {opt ols} or {opt conventional}), {opt r:obust}, {opt cl:uster} {it:clustvars}, {opt dk:raay} [{it:#}], {opt conl:ey} {it:#}{cmd:,} {it:conleyopts}, or {opt boot:strap}[{cmd:,} {it:bootopts}]{p_end}
{synopt:{opt cl:uster(clustvars)}}synonym for {opt vce(cluster clustvars)}{p_end}
{synopt:{opt fevce(bootstrap[, feopts])}}bootstrap standard errors of the {opt savefe} fixed effects{p_end}
{synopt:{opt wild:bootstrap}[{opt (wildopts)}]}wild (cluster) bootstrap p-values and confidence intervals of the coefficients{p_end}

{syntab:Convergence}
{synopt:{opt tol:erance(#)}}convergence tolerance; default is {cmd:1e-8}{p_end}
{synopt:{opt iterate(#)}}maximum solver iterations; default {cmd:16000}; see below for solver selection{p_end}
{synopt:{opt thr:eads(#)}}maximum number of threads to use{p_end}
{synopt:{opt nostand:ardize}}do not standardize variables before iteration{p_end}
{synopt:{opt tra:nsform(str)}}{cmd:sym}metric_kaczmarz (default), {cmd:kac}zmarz or {cmd:cim}mino, as in {cmd:reghdfe}{p_end}
{synopt:{opt accel:eration(str)}}{cmd:cg} (default), {cmd:sd}, {cmd:a}itken or {cmd:none}, as in {cmd:reghdfe}{p_end}
{synopt:{opt tech:nique(str)}, {opt precond:itioner(str)}}solver options; {opt individual()} requires {cmd:lsmr}; see below{p_end}
{synopt:{opt prune}, {opt pool:size(#)}, {opt compact}, {opt par:allel(#)}, {opt fastreg:ress}}accepted as in {cmd:reghdfe}; no effect{p_end}

{syntab:Residuals}
{synopt:{opt res:iduals}}save the residuals in {cmd:_reghdfe_resid}, replacing it{p_end}
{synopt:{opt res:iduals(newvar)}}save the residuals in {it:newvar}; also {opt resid2(newvar)}{p_end}

{syntab:Advanced}
{synopt:{opt quad}}use double-double accumulation for sums of squares{p_end}

{syntab:Data recovery}
{synopt:{opt snap:shot}}use {help preserve} to restore data after an error or interruption{p_end}
{synopt:{opt fast}}skip data recovery after an error or interruption{p_end}

{syntab:Reporting}
{synopt:{opt verbose}}display progress information and timing; also {opt verbose(#)} with {it:#} > 0{p_end}
{synopt:{opt l:evel(#)}}confidence level; and the other {help estimation options:display options}{p_end}
{synopt:{opt nohe:ader}}suppress the header{p_end}
{synopt:{opt notab:le}}suppress the coefficient table{p_end}
{synopt:{opt nofoot:note}}suppress the absorbed degrees of freedom table{p_end}
{synopt:{opt nowild:table}}suppress the wild bootstrap table{p_end}
{synopt:{opt nosamp:le}}do not save {cmd:e(sample)}{p_end}
{synopt:{opt time:it}}show {cmd:reghdfe}'s timer tables; {cmd:r(timer)}{p_end}
{synopt:{opt nowarn}}omit the warning of {opt keepsingletons}{p_end}
{synoptline}

{pstd}
{opt aweight}s, {opt fweight}s, and {opt pweight}s are allowed; see {help weight}.
With {opt pweight}s the default is {opt vce(robust)}.

{pstd}
{bf:Protect existing variables.} A successful fit with the compiled estimator
drops every variable whose name starts with {cmd:__hdfe}, even without
{opt savefe} or {opt absorb()}. Rename any such variables you want to keep
before fitting the model.


{marker description}{...}
{title:Description}

{pstd}
{cmd:creghdfe} estimates linear regressions with multiple categorical fixed
effects. The fixed effects are absorbed in C. Without {opt absorb()}, the
command estimates a linear regression with a constant. {it:indepvars} may
contain factor variables and time-series operators. As in {cmd:reghdfe},
{it:depvar} may too when it names a single variable, such as {cmd:L.y} or
{cmd:1.foreign}; {cmd:i.foreign} is not allowed (error 9).

{* ctools-credit:begin (generated by scripts/sync_attribution.py; edit config/attribution.json)}{...}
{pstd}
See {help creghdfe##acknowledgments:Acknowledgments} for the authors and
versions of {cmd:reghdfe}.
{* ctools-credit:end}{...}

{pstd}
Observations with missing model variables are excluded. Singleton fixed-effect
groups are dropped repeatedly until none remain (unless {opt keepsingletons});
with {cmd:fweight}s, a group is a singleton when its total weight is 1.
{cmd:e(sample)} marks the observations retained for estimation. Without
regressors, the model is the fixed effects and the constant.

{pstd}
Collinear regressors are omitted as {cmd:reghdfe} omits them: a regressor
whose partialled sum of squares is at most min(1e-6, {opt tolerance()}/10)
times its uncentered sum of squares is collinear with the fixed effects (with
a note). Among the remaining regressors, collinear variables are identified
using Mata's {cmd:invsym()} applied to the cross-product matrix in the
specified variable order. If the first rule finds the dependent variable
collinear with the fixed effects, it is set to zero with a warning, as in
{cmd:reghdfe}; the coefficients and {cmd:e(rss)} are then zero and {cmd:e(F)}
is missing. A coefficient with zero estimate and zero variance is
marked omitted.

{pstd}
A saturated model (no residual degrees of freedom) is estimated as in
{cmd:reghdfe}: {cmd:e(df_r)} is 0, {cmd:e(V)} is zero, and {cmd:e(F)} and
{cmd:e(r2_a)} are missing. The F statistic is the Wald test of all retained
slopes under the chosen VCE, missing when the covariance matrix is rank
deficient.

{pstd}
Typing {cmd:creghdfe} without arguments replays the results with the same
options as estimation. {cmd:creghdfe} accepts {cmd:reghdfe}'s solver and memory
options (see {it:Convergence} below). Use {opt compat(reghdfe)} for
{opt version(3)} and {opt version(5)}, which require the corresponding
historical ado files, and for the Mata programming options {opt nopartialout},
{opt noregress}, {opt keepmata} and {opt varlist_is_touse}. These options
return error 198 on the compiled path. To use the retained Mata object,
load the reference class with {cmd:quietly include reghdfe.mata, adopath}
in a clean Mata session. {opt noregress} makes the partialled data available
as {cmd:HDFE.solution.data}. Staged calls have no fitted model to replay.
The compiled estimator requires at least two retained clusters in each
cluster dimension (error 498).

{pstd}
The compiled path requires at most 2,147,483,647 observations in
memory (error 920), even for a smaller selection. Use {opt compat(reghdfe)}
to run the original command subject to its own limits.


{marker options}{...}
{title:Options}

{pstd}
{help creghdfe##conley:Spatial covariance} | {help creghdfe##bootstrap:Bootstrap} | {help creghdfe##fe_bootstrap:Fixed-effect bootstrap} | {help creghdfe##wild_bootstrap:Wild bootstrap}{p_end}

{dlgtab:Model}

{phang}
{opt absorb(absvars[, suboptions])} specifies one or more categorical variables
whose fixed effects are to be absorbed. Each term is a numeric or string
variable, an {cmd:i.}{it:var} (or {cmd:ib}{it:#}{cmd:.}{it:var},
{cmd:ibn.}{it:var}: the base level does not matter), or an interaction
{it:var1}{cmd:#}{it:var2} absorbed as one effect. As in {cmd:reghdfe}, a term may also carry
heterogeneous slopes: {it:id}{cmd:#c.}{it:x} absorbs a slope on {it:x} for
each level of {it:id} (without an intercept), {it:id}{cmd:##c.}{it:x} an
intercept and a slope, and {it:id}{cmd:##c.(}{it:x z}{cmd:)} or
{it:id}{cmd:##(c.}{it:x} {cmd:c.}{it:z}{cmd:)} an intercept and several slopes.
When no absorbed effect has an intercept, as in
{cmd:absorb(}{it:id}{cmd:#c.}{it:x}{cmd:)}, the model has no constant, as in
{cmd:reghdfe}: {cmd:_cons} is not reported, {cmd:e(tss)} is uncentered, and
{cmd:e(report_constant)} is 0. Such a model requires at least one regressor.
Each intercept and each
slope is one row of the absorbed degrees of freedom table and of
{cmd:e(extended_absvars)}. At most ten intercepts and slopes are allowed; use
{opt compat(reghdfe)} for more.

{pmore}
A term may be preceded by {it:newvar}{cmd:=} to save its estimates in
{it:newvar}; its slopes are saved in {it:newvar}{cmd:Slope1},
{it:newvar}{cmd:Slope2}, ... The optional {opt savefe} suboption (or its
synonym {opt generate}) saves every effect not so named, in {cmd:__hdfe1__},
{cmd:__hdfe2__}, etc. (and {cmd:__hdfe1__Slope1}, ... for slopes), numbered by
term. A saved slope is the coefficient of the level, not its product with the
slope variable. With {opt noconstant}, which leaves {cmd:_cons} out of
{cmd:e(b)}, the first absorbed effect with an intercept includes the constant,
as in {cmd:reghdfe}.

{pmore}
At the end of a successful fit, the compiled estimator drops existing
{cmd:__hdfe*} variables before writing any new ones.
To overwrite a named effect, specify {opt replace}
inside {opt absorb()}, as in {cmd:absorb(fe=firm, replace)}. The associated
slope variables ({cmd:feSlope1}, {cmd:feSlope2}, ...) must still be new.
Suboption {opt noisily} displays the absorbed effects as parsed. Other
suboptions are not allowed (error 198).

{pmore}
Individual fixed effects depend on the normalization used.
They are calculated iteratively, subject to {opt iterate()}, and sum to y - xb -
residual; with slopes, each effect's intercept and slopes are fitted together
within each level, as {cmd:reghdfe} does. On a poorly connected graph (low
mobility between, say, workers and firms) the individual levels are poorly
determined in both commands. Named targets cannot be combined with
{opt fevce()}; use {opt savefe}.

{phang}
{opt dofadjustments(list)} selects how redundant fixed-effect coefficients are
counted, as in {cmd:reghdfe}. {it:list} may be {opt all} (default), {opt none},
or any of {opt first:pair} or {opt pair:wise}, {opt cl:usters} and
{opt cont:inuous}. {opt pairwise} counts each effect's redundant coefficients
from the mobility groups it forms with every earlier effect; {opt firstpair}
examines the first two effects only. {opt clusters} treats effects nested
within the cluster variable as costing no degrees of freedom and sets them
aside before mobility groups are counted. {opt all} is {opt pairwise clusters}
{opt continuous}. {opt continuous} counts a heterogeneous slope as redundant in
each level where its variable (divided by its standard deviation) is
constant, or zero when its effect has no intercept, to within 1e-6. Counts
that may be too low (every slope, and intercepts after the first pair) are
marked {cmd:?} in the table and in column {cmd:Inexact?} of
{cmd:e(dof_table)}.

{phang}
{opt group(groupid)}, {opt individual(indvar)}, and {opt aggregation(mean|sum)}
fit {cmd:reghdfe}'s models of group outcomes with individual fixed effects.
{it:groupid} and {it:indvar} must be numeric. The
data have one observation per group and individual, such as a patent and each
of its inventors. The dependent variable, regressors, cluster variables, and
weight must be constant within each group (error 498 otherwise), and each pair
of group and individual must identify one observation (error 459). The
regression has one row per group; {cmd:e(N)} is the number of groups.

{pmore}
With {opt individual()}, {it:indvar} must be one of the absorbed effects. It
enters each group's row as the mean of the group's individual effects, or as
their sum with {cmd:aggregation(sum)}. As in {cmd:reghdfe}, each individual
costs one degree of freedom and none is counted as redundant (marked {cmd:?}),
and a group with an individual found in no other group is a singleton. The
fixed effects are solved by LSMR, as with {cmd:reghdfe}'s
{cmd:technique(lsmr)}, to {opt tolerance()}/100. With {opt individual()},
the compiled estimator excludes fweights, heterogeneous slopes, {opt savefe},
{it:newvar}{cmd:=} on the individual effect, {opt vce(bootstrap)},
{opt fevce()}, {opt wildbootstrap()} and {opt groupvar()}. A named target
on a different effect is allowed. With aweights or pweights, the
estimates are the weighted least-squares fit (the regression on explicit
individual-share variables), which {cmd:reghdfe} 6.13.1 does not produce.

{pmore}
{opt group()} without {opt individual()} keeps one row per group and absorbs
the other effects as usual.

{phang}
{opt groupvar(newvar)} creates a new variable containing the mobility group
identifier for each observation. Its shortest abbreviation is {opt groupv()}.
As in {cmd:reghdfe}, mobility groups are
connected components in the network formed by the first two fixed effects that
are not nested within the cluster variable, and no variable is created when no
such pair exists or degrees of freedom are not adjusted for mobility groups
({cmd:dofadjustments(none)} or {cmd:clusters} alone). With one effect, all
retained observations receive 1.

{dlgtab:SE/Robust}

{phang}
{opt vce()} parses its type as {cmd:reghdfe} does, and case matters: a word
starting with {cmd:r} means {opt robust}; one starting with {cmd:un} or
{cmd:ols}, or {cmd:conventional}, means {opt unadjusted}; one starting with
{cmd:cl} means {opt cluster}; one starting with {cmd:dk} means
{opt dkraay}; and one starting with {cmd:conl} means {opt conley}. Any other
type is not allowed (error 9).

{phang}
{opt vce(robust)} computes heteroskedasticity-robust standard errors.

{phang}
{opt vce(cluster clustvars)} computes cluster-robust standard errors, clustering
on the specified variables, each of which may be a string variable, an
{cmd:i.}{it:var}, or an interaction {it:var1}{cmd:#}{it:var2}. With several
cluster variables (up to ten), standard errors are multiway clustered as in
{cmd:reghdfe} (Cameron, Gelbach, and Miller 2011). The clustered covariances
of each intersection of the cluster variables are added (odd number of
variables) or subtracted (even number), with one small-sample adjustment based
on the fewest clusters. Negative eigenvalues of the result are set to zero,
with a warning, and the coefficient block keeps its own correction. For a
regressor whose standard deviation is below 0.001, {cmd:reghdfe}'s correction
depends on the regressor's units, and {cmd:creghdfe}'s does not. The correction can
leave {cmd:e(V)} indefinite, and {cmd:ereturn post} may then set it to zero,
as happens with {cmd:reghdfe} for some orderings of the cluster variables;
{cmd:creghdfe} instead posts a positive semidefinite {cmd:e(V)} with the same
coefficient block, changing only the constant's row and column.
{cmd:e(df_r)} is the fewest clusters minus one (at most the unclustered
{cmd:e(df_r)}). An absorbed effect nested in any cluster variable costs no
degrees of freedom. {opt wildbootstrap} takes one cluster variable.

{phang}
{cmd:vce(dkraay} [{it:#}]{cmd:)} computes Driscoll-Kraay standard errors,
robust to heteroskedasticity and to correlation across panels and over time,
as {cmd:reghdfe} does. The data must be {helpb tsset} or {helpb xtset} with a time
variable. The moments are summed within each time period and a Bartlett kernel
of bandwidth {it:#} (lags + 1; default floor(4(T/100)^(2/9)) + 1 for T periods)
weights their autocovariances; a bandwidth above T is reduced to T, with a
warning. The time variable is treated as the cluster variable for the degrees
of freedom: {cmd:e(df_r)} is at most T - 1, and absorbed effects nested in the
periods cost none. {cmd:e(dkraay_bw)} is the bandwidth used.

{marker conley}{...}
{phang}
{cmd:vce(conley} {it:#}{cmd:,} {opt lat:itude(varname)} {opt lon:gitude(varname)} [{it:conleyopts}]{cmd:)}
computes Conley (1999) standard errors, robust to heteroskedasticity, to
spatial correlation between observations up to {it:#} kilometers apart, and
optionally to serial correlation within each panel unit. This is a
{cmd:creghdfe} extension; {cmd:reghdfe} has no such option. The coordinates are
in degrees. The sandwich uses the partialled-out regressors, as
{cmd:reg2hdfespatial} and {cmd:acreg}'s {opt pfe1()} and {opt pfe2()} do, so the
slope covariances are those of a regression on the demeaned data. No
small-sample factor is applied (as in both references), and {cmd:e(df_r)}
follows {opt vce(robust)}. The cutoff may also be given as
{opt distcutoff(#)}. {it:conleyopts} are

{p2colset 12 34 36 2}{...}
{p2col:{opt t:ime(varname)}}time variable, in its own units; spatial correlation is counted within a period. Default: the {helpb tsset} or {helpb xtset} time variable, if any, in periods of its delta (below){p_end}
{p2col:{opt p:anel(varname)}}panel unit for serial correlation (also {opt id()}). Default: the {helpb xtset} panel variable, if any{p_end}
{p2col:{opt notime} {opt nopanel}}ignore the {helpb tsset} or {helpb xtset} variables{p_end}
{p2col:{opt lag:cutoff(#)}}serial correlation within a unit up to {it:#} periods apart (default 0){p_end}
{p2col:{opt uni:form}, {opt bart:lett}}spatial kernel: uniform (default), or Bartlett (conical), 1 - d/{it:#}{p_end}
{p2col:{opt acr:eg}}{cmd:acreg}'s conventions instead of {cmd:ols_spatial_HAC}'s (below){p_end}
{p2col:{opt lagdist:cutoff(#)}}with {opt acreg}: spatial pairs up to {it:#} periods apart (default 0){p_end}
{p2col:{opt hac}}with {opt acreg}: Bartlett weights in time{p_end}
{p2colreset}{...}

{pmore}
By default the weights are those of Hsiang's (2010) {cmd:ols_spatial_HAC}
(version 3, 2018), which {cmd:reg2hdfespatial} calls: two observations of
the same period within the cutoff get weight 1 (uniform kernel) or
1 - d/{it:#} ({opt bartlett}), where d is the distance in a plane around
the first observation, sqrt((111(lat1 - lat2))^2 + (111 cos(lat1) (lon1 - lon2))^2);
two observations of one panel unit in different periods up to
{opt lagcutoff()} apart get 1 - |t1 - t2|/({opt lagcutoff()} + 1); and V is
averaged with its transpose. With {opt acreg} the weights are those of
{cmd:acreg} (Colella et al. 2019) with {opt spatial}: a unit is placed at its
first observation; two observations of different units within the cutoff and
at most {opt lagdistcutoff()} periods apart get weight 1, times 1 - |d/{it:#}|
with {opt bartlett} and times 1 - |t1 - t2|/({opt lagdistcutoff()} + 1) with
{opt hac}; two observations of one unit up to {opt lagcutoff()} periods apart
get weight 1 (with {opt hac}, 1 - |t1 - t2|/({opt lagcutoff()} + 1)), or, with
{opt lagcutoff(0)}, only those of the same period; and V takes the lower
triangle of {cmd:acreg}'s product. Without a panel variable each observation
is its own unit.
With the {helpb tsset} or {helpb xtset} time variable (no {opt time()}) the
time values are divided by its delta, so that {opt lagcutoff()} and
{opt lagdistcutoff()} count periods (weekly dates with {cmd:delta(7)}:
{cmd:lagcutoff(2)} is two weeks); with {opt time()} they are in the units of
that variable, as in both references. Longitudes are not wrapped at
±180°. As in both references, the distance calculation uses the full
difference in longitude across the date line. On test data the slope
covariances matched
{cmd:ols_spatial_HAC} on two-way demeaned data within 2e-13 and {cmd:acreg}
with {opt pfe1()} and {opt pfe2()} within 1e-12, relative. {cmd:e(conley_pairs)}
counts the pairs with nonzero weight (each ordered pair, and each observation
with itself). Observations with missing coordinates, time or panel are
excluded. With {cmd:fweight}s the copies of an observation share its location, so they
are correlated with each other (as in {cmd:acreg}). {opt wildbootstrap()} is not
available with {opt vce(conley)}.

{phang}
With {cmd:pweight}s the default is {opt vce(robust)}, and {opt vce(unadjusted)}
is not allowed (error 9), as in {cmd:reghdfe}. The other types are allowed.

{marker bootstrap}{...}
{phang}
{cmd:vce(bootstrap} [{cmd:,} {it:bootopts}]{cmd:)} computes bootstrap standard
errors (a pairs bootstrap: observations or clusters are resampled with
replacement). {cmd:reghdfe} has no such option. It is much faster than the
{helpb bootstrap} prefix. The results are those {cmd:vce(bootstrap)} posts
after official estimation commands, so
{helpb bootstrap postestimation:estat bootstrap} reports
the normal, percentile and bias-corrected intervals. Inference is z-based;
{cmd:e(df_r)} is not posted, and the header reports a Wald chi-squared test of
the regressors. The fit's own covariance (unadjusted, or robust with
{cmd:pweight}s) is posted as {cmd:e(V_modelbased)}. A replicate whose omitted regressors differ from the full
sample's is missing, as with the {cmd:bootstrap} prefix. {it:bootopts} are:

{p2colset 9 32 34 2}{...}
{p2col:{opt r:eps(#)}}replications; default 50{p_end}
{p2col:{opt seed(#)}}{cmd:set seed} {it:#} before the first draw{p_end}
{p2col:{opt cl:uster(clustvar)}}resample clusters (one variable, {cmd:i.}{it:var}, or {it:var1}{cmd:#}{it:var2}); missing values in the sample are an error (459){p_end}
{p2col:{opt str:ata(varlist)}}resample within strata; a cluster is a unit within each stratum. Observations with a missing stratum are left out of the fit too, with a note{p_end}
{p2col:{opt draws(stata|fast)}}how Stata's random numbers become draws; default {cmd:stata}{p_end}
{p2col:{opt mse}}center the variance on {cmd:e(b)} instead of the replicate mean ({cmd:e(vcetype)} is then {cmd:Bstrap *} and {cmd:e(mse)} is {cmd:mse}, as with {cmd:bootstrap}){p_end}
{p2col:{opt l:evel(#)}}level of the posted intervals and of the table at estimation; the command's own {opt level()} sets it too, and the two may not differ{p_end}
{p2col:{opt nodots}, {opt dots(#)}}progress display{p_end}
{p2col:{cmdab:sav:ing(}{it:filename}[{cmd:,} {opt replace} {opt double} {opt every(#)}]{cmd:)}}save the replicates' coefficients as {helpb bootstrap} saves them{p_end}
{p2colreset}{...}

{pmore}
{opt saving()} writes one observation per replicate and one variable per term
of {cmd:e(b)}, with the names ({cmd:_b_}{it:name} or {cmd:_bs_}{it:#}),
labels, and characteristics that {helpb bootstrap} uses, so {helpb bstat} can
read the file. A replicate that failed is missing throughout; omitted terms
are zero. The values are {cmd:float} unless {opt double} is given (as with
{cmd:bootstrap}); {cmd:e(V)} is computed from the replicates in double either
way.

{pmore}
Resampling acts on the estimation sample, after singletons are dropped, as the
{cmd:bootstrap} prefix resamples {cmd:e(sample)}. Each replicate drops its own
singletons and checks collinearity again. Random numbers come from Stata's
generator: {cmd:set seed}, {opt seed()}, {cmd:set rng} and {cmd:set rngstream}
apply, {cmd:e(rngstate)} records the state before the first draw, and the
generator state advances past the draws used. With {cmd:draws(stata)}, the
default, the draws are exactly those of {helpb bsample}, so {cmd:creghdfe}
reproduces {cmd:bootstrap _b, reps(}{it:#}{cmd:) seed(}{it:#}{cmd:): reghdfe}
{it:...} for the same seed. {cmd:draws(fast)} takes a master seed from Stata's
generator and makes its own draws. Results are reproducible from the seed and
faster for large observation-level bootstraps, but the draws differ from
{cmd:bsample}'s. Weights are allowed (official {cmd:vce(bootstrap)} does not
allow them): {cmd:aweight}s and {cmd:pweight}s multiply the resampled rows,
and without {opt cluster()} {cmd:fweight}s are resampled as the observations
they stand for. With {cmd:draws(stata)} these are {cmd:bsample}'s draws on the
fweight-expanded data, in the order {helpb expand} leaves it, so the results
are those of the {cmd:bootstrap} prefix after {cmd:expand}. With
{opt strata()} and observation resampling, {cmd:draws(stata)} also consumes
the extra uniforms that {cmd:bsample} draws, so later replicates and the final
generator state match the {cmd:bootstrap} prefix. Heterogeneous slopes in
{opt absorb()} are re-estimated in every replicate, as the fit estimates
them.

{marker fe_bootstrap}{...}
{phang}
{cmd:fevce(bootstrap} [{cmd:,} {it:feopts}]{cmd:)} computes bootstrap standard
errors of the fixed effects that {opt absorb(..., savefe)} saves, by the same
pairs bootstrap. It requires {opt savefe}. Each replicate re-estimates the model
on its resample and recovers the effects of the levels it contains; a level's
standard error is the standard deviation of its effect over the replicates in
which it is estimable. The standard error of the {it:g}th effect is saved in
{cmd:__fese}{it:g}{cmd:__} on the estimation sample, and that of slope {it:h}
(saved by {opt savefe} in {cmd:__hdfe}{it:g}{cmd:__Slope}{it:h}) in
{cmd:__fese}{it:g}{cmd:__Slope}{it:h}. Each run replaces these variables and the
{cmd:__fe*} variables of {opt nreps} and {opt ci}; names given in
{opt sestub()} or {opt dse()} must be new. A standard error is missing where fewer than two
replicates estimated the level. A slope is estimable in a level where the
replicate's slope variable varies; where the full fit estimates a level's
slope but a replicate cannot, that replicate does not estimate the level's
intercept either.

{pmore}
With {opt vce(bootstrap)}, the coefficients and the fixed effects share one set
of replicates. Put the design and any {opt saving()} request in {opt vce()}, as in
{cmd:vce(bootstrap, reps(200) seed(1)) fevce(bootstrap)}. If {opt fevce()} names
any of {opt reps()}, {opt seed()}, {opt cluster()}, {opt strata()} or
{opt draws()}, all five must equal those of {opt vce()}, defaults included
(error 198). {opt level()}, {opt mse}, and {opt dots()} are taken from
{opt vce()}, and {opt fevce()} may repeat them. Without {opt vce(bootstrap)},
{opt fevce()} does not change {cmd:e(b)}, {cmd:e(V)} or the sample: missing
values of {opt cluster()} or {opt strata()} in it are an error (459).
{it:feopts} are the {it:bootopts}
and the options below. {opt saving()} saves the coefficients' replicates; with
{opt vce(bootstrap)}, specify it in {opt vce()}, not in {opt fevce()}.

{p2colset 9 32 34 2}{...}
{p2col:{opt sestub(stub)}}name the standard errors {it:stub}{cmd:1}, {it:stub}{cmd:2}, ... (for slopes, {it:stub}{cmd:1Slope1}, ...){p_end}
{p2col:{opt nreps}}also save the number of replicates that estimated each level, in {cmd:__fenrep}{it:g}{cmd:__} (or {it:stub}{it:g}{cmd:_nrep}){p_end}
{p2col:{opt dse(newvar)}}save the standard error of the summed fixed effects d, the sum over the absorbed effects{p_end}
{p2col:{opt ci}}also save percentile bounds at {opt level()} in {cmd:__felb}{it:g}{cmd:__} and {cmd:__feub}{it:g}{cmd:__} (or {it:stub}{it:g}{cmd:_lb} and {cmd:_ub}), as {cmd:e(ci_percentile)} is computed; every replicate's effects are kept in memory (4 bytes each), and {cmd:creghdfe} exits with error 909 when they do not fit{p_end}
{p2colreset}{...}

{pmore}
A level is estimable in a replicate when it was drawn and the connected set of
levels it belongs to in the full sample did not split; a replicate whose omitted
regressors differ from the full sample's estimates no fixed effects.
{cmd:e(fe_bs_table)} reports, per effect, the levels, how many were never and
always estimable, and the minimum and median count of replicates that estimated
a level.

{pmore}
With two or more absorbed effects, individual fixed effects are identified only
up to a normalization within each connected set, and their bootstrap standard
errors depend on that normalization; they can be large where the sets are
thinly connected. {cmd:creghdfe} then displays a warning (also on replay), and
{cmd:e(fe_norm_warning)} is 1. The summed effect d is identified, so its
standard errors from {opt dse()} do not depend on the normalization.

{marker wild_bootstrap}{...}
{phang}
{opt wildbootstrap}[{opt (wildopts)}] adds wild bootstrap p-values and
confidence intervals for the coefficients, after the analytic fit: e(b),
e(V) and the coefficient table are unchanged, and a second table reports,
for each tested coefficient, the bootstrap p-value of H0: b = 0 and the
interval found by inverting the bootstrap test. It needs {opt vce(robust)}
or {opt vce(cluster clustvar)}; with clusters it is the wild
cluster bootstrap, and with {opt vce(robust)} it draws one weight per
observation. By default the null hypothesis is imposed (WCR, the restricted
wild cluster bootstrap). The algorithm and its conventions are those of
{browse "https://ideas.repec.org/c/boc/bocode/s458121.html":boottest}
(Roodman, MacKinnon, Nielsen and Webb 2019): for the same {opt seed()} the
weights, and hence the p-values, are boottest's. {it:wildopts} are:

{p2colset 9 32 34 2}{...}
{p2col:{opt r:eps(#)}}replications; default 999{p_end}
{p2col:{opt seed(#)}}{cmd:set seed} {it:#} before the draws{p_end}
{p2col:{opt weight:type(name)}}{cmd:rademacher} (default), {cmd:mammen}, {cmd:webb}, {cmd:normal} or {cmd:gamma}{p_end}
{p2col:{opt nonull}}do not impose the null (WCU){p_end}
{p2col:{opt coef:s(names)}}coefficients to test; default every estimated regressor{p_end}
{p2col:{opt p:type(name)}}{cmd:symmetric} (default), {cmd:equaltail}, {cmd:lower} or {cmd:upper}{p_end}
{p2col:{opt noenum:erate}}draw weights even when all 2^C sign vectors fit in {opt reps()}{p_end}
{p2col:{opt fedgp(full|partialled)}}how absorbed effects not nested in the bootstrap clusters enter the bootstrap; default {cmd:full}{p_end}
{p2col:{opt noci}}skip the confidence intervals{p_end}
{p2col:{opt l:evel(#)}}level of the intervals{p_end}
{p2col:{opt bootcl:uster(varname)}}draw the weights at this (coarser) clustering instead; missing values in the sample are an error (459){p_end}
{p2col:{opt nodots}, {opt dots(#)}}progress display{p_end}
{p2colreset}{...}

{pmore}
With Rademacher weights and 2^C <= {opt reps()} (C bootstrap clusters), all
2^C sign vectors are used instead of random draws, as in boottest: the
replications become 2^C and the random-number state is left unchanged. With
11 or fewer clusters a note suggests {cmd:weighttype(webb)}. Otherwise the
weights come from Stata's generator: {cmd:set seed}, {opt seed()},
{cmd:set rng} and {cmd:set rngstream} apply, and {cmd:e(wb_rngstate)}
records the state before the draws. Stata's {helpb wildbootstrap} draws
differently, so its results are not reproduced draw for draw.

{pmore}
Absorbed effects nested in the bootstrap clusters (as with
{cmd:absorb(firm) vce(cluster firm)}) add little computing time. An effect
that crosses the clusters (year effects with firm clusters) is partialled out
of each replicate's perturbed
residuals: the bootstrap of the full model, as boottest after
{cmd:reghdfe} or {cmd:regress} with dummies computes it.
{cmd:fedgp(partialled)} instead bootstraps the partialled regression, as
Stata's {cmd:wildbootstrap areg} does, and runs as fast as the nested case.
{cmd:e(wb_fe_path)} records which ({cmd:nested}, {cmd:projected} or
{cmd:partialled}).

{pmore}
P-values count the replications whose statistic is strictly beyond the
observed one, over the replications with a defined statistic, as boottest
does. The intervals are the set of values b0 whose p-value exceeds
1 - {opt level()}/100, bounded exactly (boottest stops its search within
one replication's step of the level, so its bounds can differ slightly).
A bound that does not exist within 1000 standard errors is missing, and a
set that is not an interval is reported by its outer bounds; the table
notes both. {opt wildbootstrap()} may be combined with
{opt fevce(bootstrap)}, but not with {opt vce(bootstrap)}. With
{opt vce(robust)} and {cmd:fweight}s it needs {opt bootcluster()}.

{dlgtab:Convergence}

{phang}
{opt tolerance(#)} specifies a positive convergence tolerance for the
fixed-effect solver. The default is {cmd:1e-8}.

{pmore}
With two to eight absorbed categorical effects, {cmd:creghdfe} solves for the
fixed-effect coefficients directly instead of using {cmd:reghdfe}'s iteration.
It does so with heterogeneous slopes too, when the sample has 50,000
observations or more and at least one effect has an intercept. The residuals
are those of the same projection, to the same {opt tolerance()}, but
{cmd:e(ic)} differs from {cmd:reghdfe}'s. It is 1 when one factorization gives
the coefficients. This requires that the effects other than the largest have
about 1,000 levels or fewer in total and that factoring costs less than
iterating.

{pmore}
The method of alternating projections (MAP) is used with slopes on smaller
samples or without any absorbed intercept, with more than eight categorical
effects, with weights that differ by a factor of more than 1e8, with
{opt iterate()} below 1000, and with explicit solver options. Models with
{opt individual()} use LSMR.

{phang}
{opt iterate(.)} sets a cap of 2,147,483,646.
{opt iterate(#)} specifies a positive maximum number of iterations for the
solver (and for recovering {opt savefe} effects). The default is
{cmd:16000}. Without {opt individual()}, a limit below 1000 selects MAP
and limits its sweeps.

{phang}
{opt threads(#)} sets the maximum number of threads (1–256).
{cmd:threads(0)}, the default, uses the {help ctools##threads:ctools setting}.

{phang}
{opt nostandardize} specifies that variables should not be standardized
before the iterative algorithm. This may affect convergence speed.
By default, regressors are divided by their standard deviations and the
response by a nearby power of two.

{phang}
{opt transform(str)} and {opt acceleration(str)} select the variant of the
method of alternating projections, with {cmd:reghdfe}'s names, abbreviations
and errors: transforms {cmd:symmetric_kaczmarz} (default), {cmd:kaczmarz} and
{cmd:cimmino}; accelerations {cmd:conjugate_gradient} ({cmd:cg}, default),
{cmd:steepest_descent} ({cmd:sd}), {cmd:aitken} and {cmd:none} ({cmd:off}).
{cmd:kaczmarz} with {cmd:cg} runs, with {cmd:reghdfe}'s warning that it is
unlikely to converge; {cmd:rand_kaczmarz} is not allowed (error 3498), as in
{cmd:reghdfe}. Without {opt individual()}, specifying either option, even
at its default, selects MAP. The estimates agree within the tolerance.

{phang}
{opt compat(reghdfe)} runs the installed {cmd:reghdfe} and requires its
dependencies. Use it with more than ten expanded intercepts and slopes or
to combine {opt individual()} with heterogeneous slopes or {opt groupvar()}.
For example, {cmd:creghdfe y x, group(p) individual(j) absorb(a##c.z j) compat(reghdfe)}.
The reference command controls speed, weighting, saved results, prediction
and replay. {cmd:e(cmd)} is {cmd:reghdfe} and {cmd:e(ctools_cmd)} is
{cmd:creghdfe}. Use reference estimation options for these calls.

{phang}
{opt technique(map)} runs the method of alternating projections (MAP),
{cmd:reghdfe}'s default iteration, in place of the default direct solve for
the coefficients of the fixed effects. The estimates agree to within
{opt tolerance()}; {cmd:e(ic)} then counts MAP iterations.
With {opt individual()}, the compiled solver uses {cmd:lsmr}, and
{cmd:technique(map)} is not allowed (error 198).
{cmd:technique(lsmr)} without {opt individual()} and {cmd:technique(lsqr)}
run the installed {cmd:reghdfe} with the requested solver. These calls keep
its estimation results, prediction support and replay; {cmd:e(ctools_cmd)}
is {cmd:creghdfe}. They require {cmd:reghdfe} and use its speed. Ordinary
fits and individual-effects LSMR continue to use the compiled plugin. {cmd:technique(cg)} is not allowed (error 3498), as
in {cmd:reghdfe}. Without {opt individual()}, {opt preconditioner(str)}
also selects MAP. The individual-effects LSMR uses diagonal preconditioning.
Specify {opt compat(reghdfe)} for other preconditioners or for
{opt poolsize(#)}, {opt compact}, {opt fastregress} and {opt parallel(#)}.
They control resources on the installed estimator only. A smaller pool does
not guarantee a lower memory peak. {opt threads()} sets the compiled
thread limit. {cmd:reghdfe} 6 disables {opt prune}.

{phang}
{cmd:reghdfe}'s undocumented solver properties may be set as in
{cmd:reghdfe}. {opt abort(0)} keeps the unconverged projection after
{opt iterate()} iterations instead of exiting with error 430;
{cmd:e(converged)} is then 0 and, as with {cmd:reghdfe}'s MAP solver,
{cmd:e(ic)} is 0. On numerical breakdown, {cmd:creghdfe} exits with error 498
and posts no estimates, even with {opt abort(0)}; check fixed-effect
connectivity and scaling.
{opt miniter(#)}, {opt min_ok(#)}, {opt accel_start(#)}, and
{opt accel_freq(#)} require {opt compat(reghdfe)} to change the reference solver's schedule. Any other
{it:key}{cmd:(}{it:value}{cmd:)} is not allowed (error 198), as in
{cmd:reghdfe}.

{dlgtab:Advanced}

{phang}
{opt quad} uses double-double accumulation for sums of squares. It does not
change the projection solver or make the entire regression quad precision.

{dlgtab:Residuals}

{phang}
{opt residuals} (abbreviated {opt res} or {opt resid}) stores the residuals
in {cmd:_reghdfe_resid}, replacing that variable when it exists, as in
{cmd:reghdfe}, so that reruns and {helpb bootstrap} work.

{phang}
{opt residuals(newvar)} (also {opt res(newvar)}, {opt resid(newvar)} and
{opt resid2(newvar)}) stores the residuals in a new variable. Only one of
the two forms may be given (error 198 otherwise).

{dlgtab:Data recovery}

{pstd}
By default, the compiled estimator removes new variables after an error or
interruption. It replaces existing variables only after the fit, any
requested bootstrap and the display of results have succeeded.

{pstd}
If you use {cmd:capture}, check {cmd:_rc} before using {cmd:e()}. An early
error, such as an unknown variable in {opt absorb()} (error 111), can leave
the previous estimates in place. Once the compiled estimator starts preparing
the estimation sample, a failure clears {cmd:e()}. For example, {cmd:if 0}
leaves an empty sample (error 2001). Failure to converge within the
iteration limit returns error 430 unless you specify {opt abort(0)}.

{phang}
{opt snapshot} uses {help preserve} to copy the whole dataset for recovery.
Stata may write the copy to disk when it exceeds {cmd:c(max_preservemem)}.

{phang}
{opt fast} skips data recovery. It cannot be combined with {opt snapshot}.


{dlgtab:Reporting}

{phang}
{opt verbose} displays progress and elapsed times. {cmd:reghdfe}'s
{opt verbose(#)} is accepted: a positive level does the same.
When Stata posts {cmd:e(sample)} while the fit runs, the timing table
shows the time to post the sample and the time to wait for and collect
the fit. Both times are already included in the wall clock total.

{phang}
{opt level(#)} and the other {help estimation options:display options}
({opt noomitted}, {opt vsquish}, {opt baselevels}, {opt cformat()},
{opt coeflegend}, ...) format the coefficient table. {opt noheader},
{opt notable} and {opt nofootnote} suppress the header, the table and the table
of absorbed degrees of freedom. These options also apply on replay.

{phang}
{opt keepsingletons} retains singleton groups. Keeping these groups can bias
inference; a warning says so unless {opt nowarn} (or {opt verbose(-1)}) is
specified.

{phang}
{opt nosample} does not save {cmd:e(sample)}, as in {cmd:reghdfe}.

{phang}
{opt timeit} shows {cmd:reghdfe}'s two timer tables (top-level steps and
partialling out), filled with creghdfe's steps, and leaves the second in
{cmd:r(timer)}. Unlike {cmd:reghdfe}, it leaves Stata's {helpb timer}s alone.


{marker prediction}{...}
{title:Prediction}

{pstd}
{cmd:predict newvar} defaults to {opt xb}, the linear prediction excluding
absorbed effects. {opt stdp} gives its standard error. Estimate with
{opt residuals} or {opt residuals()} to use the following prediction options:

{p 8 12 2}{opt residuals}: stored regression residuals.{p_end}
{p 8 12 2}{opt d}: sum of absorbed effects, y - xb - residual.{p_end}
{p 8 12 2}{opt xbd}: fitted values including absorbed effects, y - residual.{p_end}
{p 8 12 2}{opt dresiduals}: absorbed effects plus residual, y - xb.{p_end}

{pstd}
Do not use {helpb suest} after {cmd:creghdfe}: as after {cmd:reghdfe}, it runs
but its standard errors are wrong, because the score {cmd:predict} supplies is
the residual, not the residual divided by its variance.

{pstd}
Residual and fixed-effect output variables are missing outside the estimation
sample. Use distinct names for all outputs. Supply new names to
{opt residuals(newvar)} and {opt groupvar(newvar)}. Bare {opt residuals}
replaces {cmd:_reghdfe_resid}, and {cmd:absorb(fe=firm, replace)} allows
{cmd:fe} to replace an existing variable.

{marker examples}{...}
{title:Examples}

{pstd}Setup:{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}

{pstd}Basic regression with a single fixed effect:{p_end}
{phang2}{cmd:. creghdfe price mpg weight, absorb(foreign)}{p_end}

{pstd}With robust standard errors:{p_end}
{phang2}{cmd:. creghdfe price mpg weight, absorb(foreign) vce(robust)}{p_end}

{pstd}Using panel data with two-way fixed effects:{p_end}
{phang2}{cmd:. webuse nlswork, clear}{p_end}
{phang2}{cmd:. creghdfe ln_wage age ttl_exp tenure, absorb(idcode year)}{p_end}

{pstd}With clustered standard errors:{p_end}
{phang2}{cmd:. creghdfe ln_wage age ttl_exp tenure, absorb(idcode year) vce(cluster idcode)}{p_end}

{pstd}Two-way clustering, and Driscoll-Kraay standard errors:{p_end}
{phang2}{cmd:. creghdfe ln_wage age ttl_exp tenure, absorb(idcode year) vce(cluster idcode year)}{p_end}
{phang2}{cmd:. xtset idcode year}{p_end}
{phang2}{cmd:. creghdfe ln_wage age ttl_exp tenure, absorb(idcode) vce(dkraay 3)}{p_end}


{pstd}Individual intercepts and experience slopes, saved as {cmd:fe} and {cmd:feSlope1}:{p_end}
{phang2}{cmd:. creghdfe ln_wage age tenure, absorb(fe=idcode##c.ttl_exp year)}{p_end}

{pstd}Save residuals:{p_end}
{phang2}{cmd:. creghdfe ln_wage age ttl_exp, absorb(idcode) resid2(myresid)}{p_end}

{pstd}With verbose output showing timing:{p_end}
{phang2}{cmd:. creghdfe ln_wage age ttl_exp tenure, absorb(idcode year) verbose}{p_end}


{pstd}Template for your own county panel: Conley standard errors, 500 km and two years of serial correlation (coordinates {cmd:lat} and {cmd:lon} of each county; time and panel from {cmd:xtset}), then with {cmd:acreg}'s conventions:{p_end}
{* template}{...}
{phang2}{cmd:. xtset county year}{p_end}
{phang2}{cmd:. creghdfe y x1 x2, absorb(county year) vce(conley 500, latitude(lat) longitude(lon) lagcutoff(2))}{p_end}
{phang2}{cmd:. creghdfe y x1 x2, absorb(county year) vce(conley 500, lat(lat) lon(lon) lag(2) bartlett acreg)}{p_end}

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:creghdfe} stores the following in {cmd:e()}:

{synoptset 24 tabbed}{...}
{p2col 5 24 28 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}number of observations (the sum of the weights with {cmd:fweight}s){p_end}
{synopt:{cmd:e(df_m)}}model degrees of freedom{p_end}
{synopt:{cmd:e(df_r)}}residual degrees of freedom (not with {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(r2)}}R-squared{p_end}
{synopt:{cmd:e(r2_within)}}within R-squared{p_end}
{synopt:{cmd:e(r2_a)}}adjusted R-squared{p_end}
{synopt:{cmd:e(rmse)}}root mean squared error{p_end}
{synopt:{cmd:e(rss)}}residual sum of squares{p_end}
{synopt:{cmd:e(mss)}}model sum of squares{p_end}
{synopt:{cmd:e(tss)}}total sum of squares{p_end}
{synopt:{cmd:e(tss_within)}}within total sum of squares{p_end}
{synopt:{cmd:e(df_a)}}absorbed degrees of freedom (adjusted){p_end}
{synopt:{cmd:e(df_a_initial)}}levels of the absorbed effects, before redundant coefficients are removed{p_end}
{synopt:{cmd:e(df_a_redundant)}}redundant coefficients of the absorbed effects, nested ones included{p_end}
{synopt:{cmd:e(df_a_nested)}}degrees of freedom from nested FEs{p_end}
{synopt:{cmd:e(F)}}F-statistic (not with {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(r2_a_within)}}adjusted within R-squared{p_end}
{synopt:{cmd:e(ll)}}log likelihood{p_end}
{synopt:{cmd:e(ll_0)}}log likelihood of the model with the fixed effects only{p_end}
{synopt:{cmd:e(sumweights)}}sum of the weights ({cmd:e(N)} unweighted){p_end}
{synopt:{cmd:e(ic)}}iterations of the fixed-effect projection{p_end}
{synopt:{cmd:e(converged)}}1: the projection converged; 0 after {opt abort(0)} without convergence{p_end}
{synopt:{cmd:e(N_full)}}observations before singletons were dropped, {cmd:e(N)} + {cmd:e(num_singletons)}{p_end}
{synopt:{cmd:e(report_constant)}}1 if {cmd:_cons} is reported (0 with {opt noconstant}, or without an absorbed intercept){p_end}
{synopt:{cmd:e(rank)}}number of retained slope coefficients{p_end}
{synopt:{cmd:e(N_hdfe)}}number of absorbed FE groups{p_end}
{synopt:{cmd:e(N_hdfe_extended)}}number of absorbed intercepts and slopes, as in {cmd:reghdfe} (the mobility groups are the second row's redundant count in {cmd:e(dof_table)}){p_end}
{synopt:{cmd:e(num_singletons)}}number of singleton observations dropped{p_end}
{synopt:{cmd:e(drop_singletons)}}1 if singletons are dropped (0 with {opt keepsingletons}){p_end}
{synopt:{cmd:e(N_clust)}}fewest clusters of any cluster variable (if {cmd:vce(cluster)}; time periods if {cmd:vce(dkraay)}){p_end}
{synopt:{cmd:e(N_clust}{it:#}{cmd:)}}number of clusters of cluster variable {it:#} (if {cmd:vce(cluster)} or {cmd:vce(dkraay)}){p_end}
{synopt:{cmd:e(N_clustervars)}}number of cluster variables (if {cmd:vce(cluster)} or {cmd:vce(dkraay)}){p_end}
{synopt:{cmd:e(dkraay_bw)}}Driscoll-Kraay bandwidth (if {cmd:vce(dkraay)}){p_end}
{synopt:{cmd:e(conley_cutoff)}}Conley distance cutoff in km (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(conley_lag)}}Conley lag cutoff (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(conley_lagdist)}, {cmd:e(conley_hac)}}{opt lagdistcutoff()} and {opt hac} (if {cmd:vce(conley, acreg)}){p_end}
{synopt:{cmd:e(conley_pairs)}}pairs with nonzero weight, ordered, each observation with itself included (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(conley_periods)}, {cmd:e(conley_units)}}periods and panel units (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(conley_tdelta)}}the delta the {helpb tsset} or {helpb xtset} times were divided by, if not 1 (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(chi2)}, {cmd:e(p)}}Wald chi-squared test of the regressors and its p-value (if {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(N_reps)}, {cmd:e(N_misreps)}}complete and missing replicates (if {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(level)}}level of the posted intervals (if {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(fe_N_reps)}}replicates run for the fixed effects (if {cmd:fevce(bootstrap)}){p_end}
{synopt:{cmd:e(fe_split_reps)}}replicates in which a connected set of levels split (if {cmd:fevce(bootstrap)}){p_end}
{synopt:{cmd:e(fe_norm_warning)}}1 with two or more absorbed effects: the normalization caveat applies (if {cmd:fevce(bootstrap)}){p_end}
{synopt:{cmd:e(wb_reps)}, {cmd:e(wb_misreps)}}wild bootstrap replications, and those without a defined statistic (if {cmd:wildbootstrap}){p_end}
{synopt:{cmd:e(wb_enumerated)}}1 if all 2^C sign vectors were used (if {cmd:wildbootstrap}){p_end}
{synopt:{cmd:e(wb_N_clust)}, {cmd:e(wb_level)}}bootstrap clusters, and the level of the intervals (if {cmd:wildbootstrap}){p_end}

{synoptset 24 tabbed}{...}
{p2col 5 24 28 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:creghdfe}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(depvar)}}name of dependent variable{p_end}
{synopt:{cmd:e(indepvars)}}regressors partialled out, as {cmd:reghdfe} lists them ({cmd:2bn.rep78}, ...; base levels left out), and {cmd:_cons} when it is reported{p_end}
{synopt:{cmd:e(absorb)}}absorbed fixed effect variables (not set without {opt absorb()}){p_end}
{synopt:{cmd:e(absvars)}}absorbed effects as specified ({cmd:_cons} without {opt absorb()}){p_end}
{synopt:{cmd:e(extended_absvars)}}absorbed intercepts and slopes, one per row of {cmd:e(dof_table)}: {it:id} and {it:id}{cmd:#c.}{it:x}, without {cmd:i.} prefixes{p_end}
{synopt:{cmd:e(title)}}{cmd:HDFE Linear regression}{p_end}
{synopt:{cmd:e(title2)}}number of absorbed effects{p_end}
{synopt:{cmd:e(dofmethod)}}degrees-of-freedom adjustments applied{p_end}
{synopt:{cmd:e(vce)}}VCE type: {cmd:ols} (unadjusted), {cmd:robust}, {cmd:cluster}, {cmd:dkraay}, {cmd:conley}, or {cmd:bootstrap}{p_end}
{synopt:{cmd:e(vcetype)}}{cmd:Robust} (if {cmd:vce(robust)}, {cmd:vce(cluster)} or {cmd:vce(dkraay)}); {cmd:Conley} with {cmd:vce(conley)}; {cmd:Bootstrap} with {cmd:vce(bootstrap)}, {cmd:Bstrap *} with its {opt mse}{p_end}
{synopt:{cmd:e(title3)}}{cmd:Statistics robust to heteroskedasticity} (if {cmd:vce(cluster)}, {cmd:vce(dkraay)} or {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(title4)}}{cmd:and autocorrelation (Driscoll-Kraay)} (if {cmd:vce(dkraay)}); {cmd:and spatial correlation (Conley)} or {cmd:and spatial and serial correlation (Conley)} (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(conley_lat)}, {cmd:e(conley_lon)}}coordinate variables (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(conley_time)}, {cmd:e(conley_panel)}}time and panel variables used, if any (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(conley_kernel)}, {cmd:e(conley_method)}}{cmd:uniform} or {cmd:bartlett}; {cmd:hsiang} or {cmd:acreg} (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(clustvar)}}names of the cluster variables (if {cmd:vce(cluster)}; the time variable if {cmd:vce(dkraay)}){p_end}
{synopt:{cmd:e(clustvar}{it:#}{cmd:)}}name of cluster variable {it:#} (if {cmd:vce(cluster)} or {cmd:vce(dkraay)}){p_end}
{synopt:{cmd:e(resid)}}name of residual variable (if {cmd:resid} or {cmd:resid2()} specified){p_end}
{synopt:{cmd:e(predict)}}program used to implement {cmd:predict}{p_end}
{synopt:{cmd:e(estat_cmd)}}{cmd:_creghdfe_estat}: {cmd:estat summarize}, {cmd:vce}, {cmd:ic} (with {cmd:e(df_m)} + 1 degrees of freedom, as in {cmd:reghdfe}) and {cmd:bootstrap}{p_end}
{synopt:{cmd:e(footnote)}}{cmd:_creghdfe_footnote}: the absorbed degrees of freedom table, shown by prefix commands{p_end}
{synopt:{cmd:e(model)}}{cmd:ols}{p_end}
{synopt:{cmd:e(marginsnotok)}}predictions not allowed by {cmd:margins}: {cmd:Residuals SCore}{p_end}
{synopt:{cmd:e(wtype)}, {cmd:e(wexp)}}weight type and expression (if weighted){p_end}
{synopt:{cmd:e(chi2type)}}{cmd:Wald} (if {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(rngstate)}, {cmd:e(draws)}}random-number state before the first draw, and {opt draws()} (if {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(cluster_bs)}, {cmd:e(strata_bs)}}resampled clusters and strata (if {cmd:vce(bootstrap)} with {opt cluster()} or {opt strata()}){p_end}
{synopt:{cmd:e(mse)}}{cmd:mse} (if {cmd:vce(bootstrap, mse)}){p_end}
{synopt:{cmd:e(prefix)}, {cmd:e(command)}}{cmd:bootstrap} and the command line, as {helpb bootstrap} posts them (if {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(fevce)}}{cmd:bootstrap} (if {cmd:fevce(bootstrap)}){p_end}
{synopt:{cmd:e(wb_method)}}{cmd:wcr} or {cmd:wcu} (if {cmd:wildbootstrap}){p_end}
{synopt:{cmd:e(wb_weighttype)}, {cmd:e(wb_ptype)}}weight type and p-value type{p_end}
{synopt:{cmd:e(wb_coefs)}, {cmd:e(wb_bootclust)}}tested coefficients, and the bootstrap cluster variable{p_end}
{synopt:{cmd:e(wb_fe_path)}}{cmd:nested}, {cmd:projected} or {cmd:partialled}{p_end}
{synopt:{cmd:e(wb_rngstate)}}random-number state before the wild bootstrap's draws{p_end}
{synopt:{cmd:e(fe_se)}, {cmd:e(fe_nrep)}, {cmd:e(fe_dse)}}variables holding the fixed effects' standard errors, replicate counts and d's standard errors (if {cmd:fevce(bootstrap)}){p_end}
{synopt:{cmd:e(fe_lb)}, {cmd:e(fe_ub)}}variables holding the percentile bounds (if {cmd:fevce(bootstrap, ci)}; scalar {cmd:e(fe_level)} their level){p_end}
{synopt:{cmd:e(fe_rngstate)}, {cmd:e(fe_draws)}}random-number state before the first draw, and {opt draws()} (if {cmd:fevce(bootstrap)}){p_end}
{synopt:{cmd:e(fe_cluster_bs)}, {cmd:e(fe_strata_bs)}}resampled clusters and strata (if {cmd:fevce(bootstrap)} with {opt cluster()} or {opt strata()}){p_end}

{synoptset 24 tabbed}{...}
{p2col 5 24 28 2: Matrices}{p_end}
{synopt:{cmd:e(b)}}coefficient vector{p_end}
{synopt:{cmd:e(V)}}variance-covariance matrix of the estimators{p_end}
{synopt:{cmd:e(V_modelbased)}}the fit's own covariance (if {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(b_bs)}, {cmd:e(reps)}, {cmd:e(bias)}, {cmd:e(se)}, {cmd:e(z0)}}bootstrap means, complete replicates, bias, standard errors and bias-correction constants (if {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(ci_normal)}, {cmd:e(ci_percentile)}, {cmd:e(ci_bc)}}bootstrap intervals (if {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(boot_status)}}replicates that were complete, collinear, empty, did not converge, or failed otherwise (if {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(wb_t)}, {cmd:e(wb_p)}}analytic t statistics and wild bootstrap p-values of the tested coefficients (if {cmd:wildbootstrap}){p_end}
{synopt:{cmd:e(wb_ci)}, {cmd:e(wb_cistatus)}}confidence intervals (a missing bound means the interval is open) and, per coefficient, indicators for open lower, open upper, disjoint, empty, and failed, where failed means a trial value's p-value could not be evaluated and it was treated as not rejected; not with {cmd:noci}{p_end}
{synopt:{cmd:e(fe_bs_table)}}per effect: levels, never and always estimable, minimum and median replicates estimating a level (if {cmd:fevce(bootstrap)}){p_end}
{synopt:{cmd:e(dof_table)}}per absorbed intercept and slope: categories, redundant, coefficients, inexact and nested, named as in {cmd:reghdfe} (rows {cmd:1.}{it:id}, {cmd:1.}{it:a}{cmd:#1.}{it:b}, {cmd:1.}{it:id}{cmd:#c.}{it:x}; columns {cmd:Categories}, {cmd:Redundant}, {cmd:Num Coefs}, {cmd:Inexact?}, {cmd:Nested?}){p_end}

{synoptset 24 tabbed}{...}
{p2col 5 24 28 2: Functions}{p_end}
{synopt:{cmd:e(sample)}}marks estimation sample (not with {opt nosample}){p_end}


{title:Author}

{pstd}
Michael Droste{break}
{browse "https://github.com/mdroste/stata-ctools":github.com/mdroste/stata-ctools}


{* ctools-attribution:begin (generated by scripts/sync_attribution.py; edit config/attribution.json)}{...}
{marker acknowledgments}{...}
{title:Acknowledgments}

{pstd}
{cmd:creghdfe} reimplements {cmd:reghdfe}, written by Sergio Correia and Noah
Constantine (Board of Governors of the Federal Reserve System). It follows the
syntax, degrees-of-freedom adjustments, and results of {cmd:reghdfe}.

{pstd}
{cmd:creghdfe} is pinned to this version of {cmd:reghdfe}:

{p2colset 9 27 29 2}{...}
{p2col:Command}{cmd:reghdfe}{p_end}
{p2col:Authors}Sergio Correia and Noah Constantine{p_end}
{p2col:Version}6.13.1{p_end}
{p2col:Date}January 10, 2026{p_end}
{p2col:Header line}{cmd:*! version 6.13.1 10Jan2026}{p_end}
{p2col:Source}SSC ({cmd:ssc install reghdfe}), distributed January 11, 2026.
Developed at
{browse "https://github.com/sergiocorreia/reghdfe":github.com/sergiocorreia/reghdfe},
which may have a newer development version.{p_end}
{p2col:Latest version?}Yes, as of November 25, 2026.{p_end}
{p2colreset}{...}

{pstd}
{cmd:which reghdfe} shows the version installed on your machine.
{help ctools##acknowledgments:help ctools} lists the reference versions for
the package.

{pstd}
Please report bugs and questions about {cmd:creghdfe} at
{browse "https://github.com/mdroste/stata-ctools/issues":github.com/mdroste/stata-ctools/issues}.
The authors of {cmd:reghdfe} do not maintain {cmd:creghdfe}. Undocumented
differences between {cmd:creghdfe} and {cmd:reghdfe} are bugs in
{cmd:creghdfe}.

{pstd}
Tests also used these packages: {cmd:ftools} 2.50.0 (January 9, 2026) by
Sergio Correia; {cmd:boottest} 4.5.5 (October 24, 2026) by David Roodman;
{cmd:acreg} December 2020 (December 20, 2020) by Fabrizio Colella, Rafael
Lalive, Seyhun Orcan Sakalli, and Mathias Thoenig; {cmd:ols_spatial_HAC} 3
(June 2018) by Solomon Hsiang.

{pstd}
If you use {cmd:creghdfe} in published work, please cite the original command:

{phang2}Correia, S. 2014. REGHDFE: Stata module to perform linear or
instrumental-variable regression absorbing any number of high-dimensional
fixed effects. Statistical Software Components S457874, Boston College
Department of Economics. Revised January 11, 2026.{p_end}

{phang2}Correia, S. 2016. Linear Models with High-Dimensional Fixed Effects:
An Efficient and Feasible Estimator. Working paper.
http://scorreia.com/research/hdfe.pdf{p_end}

{phang2}Conley, T. G. 1999. GMM estimation with cross sectional dependence.
Journal of Econometrics 92: 1-45.{p_end}

{phang2}Hsiang, S. M. 2010. Temperatures and cyclones strongly associated with
economic production in the Caribbean and Central America. Proceedings of the
National Academy of Sciences 107: 15367-15372.{p_end}

{phang2}Colella, F., R. Lalive, S. O. Sakalli, and M. Thoenig. 2019. Inference
with arbitrary clustering. IZA Discussion Paper 12584.{p_end}
{* ctools-attribution:end}{...}


{title:Also see}

{psee}
Manual: {bf:[R] areg}

{psee}
Online: {browse "https://github.com/sergiocorreia/reghdfe":reghdfe} (if installed),
{help areg}, {help xtreg}, {help ctools}
{p_end}
