{smcl}
{* *! version 1.7.1 20261227}{...}
{viewerjumpto "Syntax" "civreghdfe##syntax"}{...}
{viewerjumpto "Description" "civreghdfe##description"}{...}
{viewerjumpto "Options" "civreghdfe##options"}{...}
{viewerjumpto "Prediction" "civreghdfe##prediction"}{...}
{viewerjumpto "Examples" "civreghdfe##examples"}{...}
{viewerjumpto "Stored results" "civreghdfe##results"}{...}
{viewerjumpto "Diagnostic Tests" "civreghdfe##diagnostic_tests"}{...}
{viewerjumpto "Methods and Formulas" "civreghdfe##methods_and_formulas"}{...}
{viewerjumpto "References" "civreghdfe##references"}{...}
{viewerjumpto "Acknowledgments" "civreghdfe##acknowledgments"}{...}
{title:Title}

{phang}
{bf:civreghdfe} {hline 2} C-accelerated instrumental variables regression with high-dimensional fixed effects


{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmdab:civreghdfe}
{it:depvar}
[{cmd:(}[{it:endogvars}] {cmd:=} {it:instruments}{cmd:)}]
[{it:exogvars}]
{ifin}
{weight}
[{cmd:,} {opt a:bsorb(varlist)} {it:options}]

{pstd}Replay after a compiled fit

{p 8 17 2}
{cmdab:civreghdfe}
[{cmd:,} {opt first} {opt ffir:st} {opt rf} {opt sfirst} {opt dropfirst} {opt droprf} {opt dropsfirst}
{opt l:evel(#)} {opt nohe:ader} {opt nofo:oter} {opt ef:orm(string)} {opt plus}
{opt noomit:ted} {opt vsquish} {opt noemp:tycells} {opt base:levels}
{opt allbase:levels} {opt nowild:table}]

{pstd}Version of the plugin

{p 8 17 2}
{cmdab:civreghdfe}{cmd:, version}

{pstd}
After {cmd:estimates restore} of a stored first-stage, reduced-form or system
equation, {cmd:civreghdfe} without arguments displays that equation, as
{cmd:ivreg2} does.

{synoptset 28 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Main}
{synopt:{opt a:bsorb(absvars[, savefe])}}categorical variables to absorb as fixed effects; {it:newvar}{cmd:=}{it:absvar} or {opt savefe} saves them{p_end}

{syntab:Estimators}
{synopt:{opt liml}}use limited-information maximum likelihood (LIML){p_end}
{synopt:{opt fuller(#)}}use Fuller's modified LIML for positive {it:#}{p_end}
{synopt:{opt kclass(#)}}use k-class estimator with {it:k} = {it:#}{p_end}
{synopt:{opt gmm2s}}use two-step efficient GMM{p_end}
{synopt:{opt cue}}use continuously-updated GMM (CUE){p_end}
{synopt:{opt b0(matrix)}}evaluate the CUE objective and statistics at the coefficients in {it:matrix}{p_end}
{synopt:{opt wmatrix(matrix)}}GMM with the user-supplied weighting matrix {it:matrix}; first step of {opt gmm2s}{p_end}
{synopt:{opt smatrix(matrix)}}user-supplied covariance matrix S of the orthogonality conditions{p_end}
{synopt:{opt center}}center the moments in the robust, cluster and kernel S matrix{p_end}
{synopt:{opt psd0}, {opt psda}}make S positive semidefinite: negative eigenvalues set to 0 ({opt psd0}) or to their absolute values ({opt psda}){p_end}

{syntab:VCE/SE}
{synopt:{opt vce(vcetype)}}{opt unadjusted} or {opt ols}, {opt robust} or {opt r}, {opt cl:uster} {it:clustvar} [{it:clustvar2}], {opt conl:ey} {it:#}{cmd:,} {it:conleyopts}, {opt boot:strap}[{cmd:,} {it:bootopts}]{p_end}
{synopt:{opt fevce(bootstrap[, feopts])}}bootstrap standard errors of the saved fixed effects{p_end}
{synopt:{opt wild:bootstrap}[{opt (wildopts)}]}wild restricted efficient (WRE) bootstrap p-values and confidence intervals of the coefficients{p_end}
{synopt:{opt r:obust}}heteroskedasticity-robust SEs (alias for vce(robust)){p_end}
{synopt:{opt cl:uster(varlist)}}cluster-robust SEs (alias for vce(cluster varlist)); may be combined with {opt robust}{p_end}
{synopt:{opt sm:all}}use small-sample adjustments (df corrections){p_end}
{synopt:{opt dofminus(#)}}subtract {it:#} from residual degrees of freedom{p_end}
{synopt:{opt sdofminus(#)}}additional DOF adjustment for small-sample VCE correction{p_end}
{synopt:{opt nopartialsmall}}exclude partialled variables from K in small-sample adjustment{p_end}
{synopt:{opt dof:adjustments(list)}}absorbed degrees of freedom, as in {cmd:reghdfe}: {opt all} (default), {opt none}, {opt first:pair}, {opt pair:wise}, {opt cl:usters}, {opt cont:inuous}; see {helpb creghdfe}{p_end}
{synopt:{opt keepsin:gletons}}keep singleton groups of the absorbed effects{p_end}

{syntab:HAC Standard Errors (data must be {help tsset})}
{synopt:{opt bw(#|auto)}}bandwidth for kernel-based estimation: AC, or HAC with {opt robust}; {cmd:auto} selects it (Newey-West 1994){p_end}
{synopt:{opt kernel(string)}}kernel (requires {opt bw()}): {opt bartlett} (default), {opt parzen}, {opt qs}, {opt truncated}, {opt thann}, {opt thamm}, {opt dan}, {opt ten}{p_end}
{synopt:{opt dkraay(#)}}Driscoll-Kraay SEs with bandwidth {it:#} (tsset panel data){p_end}
{synopt:{opt kiefer}}Kiefer SEs: within-panel autocorrelation (tsset panel data){p_end}
{synopt:{opt t:var(varname)}, {opt i:var(varname)}}the tsset time and panel variables (as in {cmd:ivreg2}, they must be the tsset ones){p_end}

{syntab:Estimation Settings}
{synopt:{opt tol:erance(#)}}convergence tolerance for absorbing the fixed effects; default is {cmd:1e-8}{p_end}
{synopt:{opt max:iter(#)}}maximum iterations for absorbing the fixed effects; default is {cmd:16000}{p_end}
{synopt:{opt iterate(#)}}synonym for {opt maxiter()}, as in {cmd:ivreghdfe}{p_end}
{synopt:{opt thr:eads(#)}}maximum number of threads to use{p_end}
{synopt:{opt noc:onstant}}suppress constant term (absorbed with FE){p_end}
{synopt:{opt nocollin}}skip {cmd:ivreg2}'s collinearity checks of the variables{p_end}
{synopt:{opt bvclean}}remove base levels and omitted terms from {cmd:e(b)} and {cmd:e(V)}. Implied by {opt partial()} except with bootstrap options{p_end}
{synopt:{opt fvall}, {opt fvsep}, {opt useqr}}select the reference expansion and solver with {opt compat(ivreg2)} or {opt compat(ivreghdfe)}{p_end}
{synopt:{opt groupv:ar(newvar)}}save {cmd:reghdfe}'s mobility group of the first two absorbed effects{p_end}
{synopt:{opt tec:hnique()} {opt tra:nsform()} {opt accel:eration()} {opt prec:onditioner()} {opt prune} {opt pool:size(#)} {opt nosamp:le}}select the projection solver and MAP settings. {opt prune}, {opt poolsize()} and {opt nosample} have no effect on the compiled fit{p_end}
{synopt:{opt compat(ivreghdfe)}}run the installed {cmd:ivreghdfe} for the entire fit, including {opt fastregress} and {opt poolsize()} with {opt absorb()}{p_end}
{synopt:{opt compat(ivreg2)}}run installed {cmd:ivreg2} without {opt absorb()}{p_end}

{syntab:Reporting}
{synopt:{opt first}}report the first-stage regressions and the first-stage statistics{p_end}
{synopt:{opt ffir:st}}report the first-stage, identification and weak-instrument-robust statistics{p_end}
{synopt:{opt sfirst}}report the first-stage and reduced-form regressions as one system of equations{p_end}
{synopt:{opt rf}}report reduced-form estimates{p_end}
{synopt:{opt coviv}}LIML and k-class covariance from the 2SLS form (X'P_Z X)^-1{p_end}
{synopt:{opt v:erbose}[{opt (#)}]}display a timing breakdown; {opt verbose(#)} with {it:#} > 0 is {opt verbose}{p_end}
{synopt:{opt timeit}}display the timing breakdown{p_end}
{synopt:{opt nowarn}}accepted, as {cmd:reghdfe}'s{p_end}

{syntab:Display}
{synopt:{opt l:evel(#)}}set confidence level; default is {cmd:level(95)}{p_end}
{synopt:{opt nohe:ader}}suppress output header{p_end}
{synopt:{opt nofo:oter}}hide the footer and retain the diagnostic results{p_end}
{synopt:{opt noout:put}}suppress coefficient table{p_end}
{synopt:{opt nowild:table}}suppress the wild bootstrap table{p_end}
{synopt:{opt ti:tle(string)}}custom title for output{p_end}
{synopt:{opt sub:title(string)}}subtitle displayed below title{p_end}
{synopt:{opt depn:ame(string)}}custom label for dependent variable in output{p_end}
{synopt:{opt noid}}omit the identification tests from the footer and skip storing their statistics, with the exceptions described below{p_end}
{synopt:{opt eform(string)}}report exponentiated coefficients with label {it:string}{p_end}
{synopt:{opt plus}}draw plus sign on coefficient table{p_end}
{synopt:{opt noomit:ted}}do not display omitted reference categories{p_end}
{synopt:{opt omit:ted}}display omitted reference categories{p_end}
{synopt:{opt vsquish}}suppress blank space in output{p_end}
{synopt:{opt coefl:egend}}display the coefficient legend instead of the table{p_end}
{synopt:{opt cformat(%fmt)}}format of coefficients, standard errors and confidence limits{p_end}
{synopt:{opt noemptycells}}do not display empty cells for interactions{p_end}
{synopt:{opt baselev:els}}display base levels of factor variables{p_end}
{synopt:{opt allbaselev:els}}display all base levels{p_end}

{syntab:Diagnostic Tests}
{synopt:{opt orth:og(varlist)}}test orthogonality/exogeneity of specified excluded or included instruments (C-statistic){p_end}
{synopt:{opt endog:test(varlist)}}test endogeneity of specified endogenous regressors{p_end}
{synopt:{opt red:undant(varlist)}}test redundancy of specified excluded instruments{p_end}

{syntab:Estimation}
{synopt:{opt part:ial(varlist)}}partial out specified exogenous regressors via FWL; {cmd:_cons} partials out the constant (also alone), {cmd:_all} every included exogenous regressor{p_end}
{synopt:{opt fwl(varlist)}}alias for {opt partial()} (Frisch-Waugh-Lovell){p_end}

{syntab:Save Results}
{synopt:{opt res:iduals(newvar)}}save residuals to new variable{p_end}
{synopt:{opt residuals2}}save residuals to {cmd:_reghdfe_resid}, replaced if it exists (as in {cmd:ivreghdfe}){p_end}
{synopt:{opt savef:irst}}store the first-stage regressions using {cmd:estimates store}{p_end}
{synopt:{opt savefp:refix(string)}}prefix for stored results (default: _ivreg2_){p_end}
{synopt:{opt saverf}}store reduced-form estimation results{p_end}
{synopt:{opt saverfp:refix(string)}}prefix for stored RF results (default: _ivreg2_){p_end}
{synopt:{opt savesf:irst}}store the system of first-stage and reduced-form equations{p_end}
{synopt:{opt savesfp:refix(name)}}prefix for the stored system (default: _ivreg2_; implies {opt savesfirst}){p_end}
{synopt:{opt noreturn}}save requested residuals and leave previous estimates in place. Skip effect recovery, mobility groups and bootstraps{p_end}
{synoptline}
{p2colreset}{...}
{p 4 6 2}
{opt aweight}s, {opt fweight}s, and {opt pweight}s are allowed;
see {help weight}. As in {cmd:ivreg2}, {opt iweight}s are allowed only
without {opt absorb()} and with the homoskedastic VCE (not with {opt robust},
{opt cluster()}, {opt gmm2s}, or kernels). They may not be negative, and
{cmd:e(N)} and the sample count for identification diagnostics use the integer part of their sum. {cmd:by} is allowed; see
{help prefix}.


{marker description}{...}
{title:Description}

{pstd}
{cmd:civreghdfe} estimates instrumental-variable models by 2SLS, LIML,
k-class, two-step GMM, or continuously updated GMM. C routines absorb
categorical fixed effects and compute the estimates and covariance matrix.

{* ctools-credit:begin (generated by scripts/sync_attribution.py; edit config/attribution.json)}{...}
{pstd}
See {help civreghdfe##acknowledgments:Acknowledgments} for the authors and
versions of {cmd:ivreghdfe} and {cmd:ivreg2}.
{* ctools-credit:end}{...}

{pstd}
The syntax follows {cmd:ivreghdfe}: endogenous variables and their instruments
are specified in parentheses with an equals sign. Fixed effects are optional.
With endogenous regressors the default estimator is 2SLS. Omit the estimator
option to use it. Typing {cmd:2sls} as an option produces error 198.
Without the parenthesized instrument specification, the command
estimates OLS. Without {it:endogvars}, as in {cmd:(= z)}, it estimates OLS and
tests the excluded instruments {cmd:z} (Sargan or Hansen), as {cmd:ivreg2} does.
Exogenous regressors may appear before or after the
parentheses. Factor-variable and time-series operators are allowed in
regressor and instrument lists, and time-series operators on the dependent
variable. As in {cmd:ivreg2}, a term listed twice is used once, a term listed
both as exogenous and as endogenous is exogenous, and an excluded instrument
that is also a regressor is not an excluded instrument; these are listed in
{cmd:e(dups)}.

{pstd}
Collinear variables are handled as in {cmd:ivreg2}: a term collinear with earlier
terms is dropped ({cmd:e(collin)}), first among the endogenous regressors and then
over the exogenous regressors, excluded instruments and endogenous regressors in
that order; an endogenous regressor collinear with the instruments becomes an
included exogenous regressor ({cmd:e(ecollin)}), and the exogenous term it duplicates
is dropped. Warnings and the footer list them. {opt nocollin} skips these rules.

{pstd}
{cmd:civreghdfe} marks absorbed regressors with {cmd:o.} where
{cmd:ivreghdfe} may leave a zero coefficient and variance unmarked.
When all plain regressors are absorbed, the all-zero system retains the
original names. Columns that lose rank during projection are listed
in {cmd:e(rank_omitted_x)} and {cmd:e(rank_omitted_z)}. The numerical
threshold below can give different coefficients or degrees of freedom
from {cmd:ivreghdfe} on nearly absorbed variables.

{pstd}
{opt compat(ivreghdfe)} runs the installed {cmd:ivreghdfe} with its rank
decisions and inference. Use it to reproduce those decisions or to fit
more than ten expanded intercepts and slopes. {opt sw} (Stock-Watson)
and, with {opt absorb()}, {cmd:technique(lsmr)} and {cmd:technique(lsqr)}
also run {cmd:ivreghdfe}. These calls require the reference command and
its dependencies. Use reference estimation options. Speed, results,
diagnostics, prediction and replay follow the installed version.
{cmd:e(cmd)} is {cmd:ivreghdfe} and {cmd:e(ctools_cmd)} is {cmd:civreghdfe}.

{pstd}
{opt compat(ivreg2)} uses installed {cmd:ivreg2} for an unabsorbed fit.
Both reference modes support the original factor expansion, QR, and mixed
{cmd:cue kclass(1) robust} or {cmd:cue fuller(1) robust} calls. The compiled
fit uses its own expansion and solver and rejects these mixed estimators.
It requires two or more retained clusters in each cluster dimension (error 459).

{pstd}
{cmd:civreghdfe, version} clears earlier estimates and reports the loaded
plugin version. For the query and a compiled fit, {cmd:e(ivreg2cmd)} is
{cmd:civreghdfe} and {cmd:e(version)} is the plugin version. The targets
{cmd:e(ivreg2_version)} and {cmd:e(ivreghdfe_ivreg2_version)} identify the
standalone and embedded IV versions. A delegated fit keeps the installed
command's own identity.

{pstd}
Typed without a variable list, {cmd:civreghdfe} redisplays the last
{cmd:civreghdfe} results (also {cmd:estimates replay}). As in {cmd:ivreg2},
the replay options {opt first}, {opt ffirst}, {opt rf}, and {opt sfirst} show
first-stage results stored at estimation. {opt first} and {opt sfirst} require
the equations stored by {opt savefirst} and {opt savesfirst}, and {opt rf}
requires the one stored by {opt saverf}. The {opt ffirst} summary requires
{cmd:e(first)}, which is stored with {opt first}, {opt ffirst}, {opt sfirst},
{opt savefirst}, or {opt savesfirst}. {opt dropfirst}, {opt droprf}, and
{opt dropsfirst} drop the corresponding stored equations. The replay displays
a message in place of results that were not stored.
The compiled fit accepts only the {help civreghdfe##syntax:replay options listed above}.
For example, {opt coeflegend} is available at estimation and gives error 198
on replay. Replay may not be combined
with {cmd:by} (error 601), and replay after another estimation command exits
with error 301.

{pstd}
The compiled path requires at most 2,147,483,647 observations in
memory (error 920), even for a smaller selection. Use {opt compat(ivreghdfe)} or {opt compat(ivreg2)}
to run the original command subject to its own limits.

{pstd}
An error, even a rejected option, can clear the previous estimation results.
Store those you need with {helpb estimates store}. They stay with
{opt noreturn} and when the command line refers to {cmd:e()}, {cmd:_b[]},
{cmd:_se[]} or {cmd:_coef[]}.


{marker options}{...}
{title:Options}

{pstd}
{help civreghdfe##conley:Spatial covariance} | {help civreghdfe##bootstrap:Bootstrap} | {help civreghdfe##fe_bootstrap:Fixed-effect bootstrap} | {help civreghdfe##wild_bootstrap:Wild bootstrap}{p_end}

{dlgtab:Main}

{phang}
{opt absorb(varlist)} specifies categorical variables whose fixed effects are
absorbed from all variables (dependent, endogenous, exogenous, and instruments)
before IV estimation. As in {cmd:reghdfe}, each term is a numeric or string
variable, an {cmd:i.}{it:var}, or an interaction {it:var1}{cmd:#}{it:var2}
absorbed as one effect. Heterogeneous slopes are absorbed as {cmd:reghdfe}
absorbs them: {it:id}{cmd:#c.}{it:x} (the slope alone), {it:id}{cmd:##c.}{it:x}
(intercept and slope), {it:id}{cmd:##c.(}{it:x z}{cmd:)} and
{it:id}{cmd:##(c.}{it:x} {cmd:c.}{it:z}{cmd:)}. The compiled estimator
absorbs up to ten intercepts and slopes in all. The slopes degrees of freedom follow {cmd:reghdfe}'s rules
({cmd:e(extended_absvars)}, and {cmd:?} in the absorbed degrees-of-freedom table
where the redundant count may be higher). {opt vce(bootstrap)},
{opt fevce()} and {opt wildbootstrap()} are not available with slopes.
The cluster variables of {opt vce(cluster)} may likewise be string variables or
interactions.

{pmore}
As in {cmd:reghdfe}, {it:newvar}{cmd:=}{it:absvar} saves the estimated effect
of that term in {it:newvar} (a slope in {it:newvar}{cmd:Slope}{it:#}), and
suboption {opt savefe} saves every effect, storing those not named in
{cmd:__hdfe}{it:#}{cmd:__}. The names must be new and distinct from all
other outputs. Saving effects or mobility groups requires at least one
absorbed intercept. {cmd:e(savefe)} lists the variables. To recover the effects, the command subtracts the structural
residual and the fitted contribution of all observed regressors from y.
It recovers the coefficients of controls in {opt partial()} for this step.
The saved effects match those from a fit that keeps
these controls in the coefficient table. The first effect with an intercept
includes the constant. A saved slope is a coefficient. Multiply it by its
covariate to obtain its contribution. See {help civreghdfe##prediction:Prediction}
for how {opt partial()} affects {cmd:predict, d}.

{dlgtab:Estimators}

{phang}
{opt liml} requests limited-information maximum likelihood estimation.
The LIML estimator uses k = lambda, the smallest generalized eigenvalue
defined in {help civreghdfe##methods_and_formulas:Methods and Formulas}.
The command stores this value in {cmd:e(lambda)}.

{phang}
{opt fuller(#)} with positive parameter alpha uses
k = lambda - alpha/(N_eff - L), where L = {cmd:e(rankzz)}.
Adding {opt liml} changes nothing, as in {cmd:ivreg2}. The command ignores
{cmd:fuller(0)} and treats a negative value given alone as a request for LIML.

{phang}
{opt kclass(#)} requests the k-class estimator with {it:k} = {it:#}, which must
not be negative. {cmd:kclass(1)} is 2SLS and k=lambda is LIML; {cmd:kclass(0)}
(the default) requests no k-class estimator. A k above 1 so large that
X'(I-kM_Z)X is not positive definite gives error 198 ({cmd:ivreg2} reports
such a fit with zero standard errors).

{phang}
Nonzero {opt fuller()} and {opt kclass()} take precedence over
{opt gmm2s}. With {opt liml} and positive {opt kclass()}, the command uses
the supplied k, labels the result LIML and sets {cmd:e(lambda)} to missing.
Zero values of {opt fuller()} and {opt kclass()} count as omitted.

{pmore}
The compiled fit returns error 198 if you combine {opt cue} with another
estimator, {opt liml} with {opt gmm2s} or negative {opt fuller()}, or
{opt fuller()} with {opt kclass()}. A negative {opt kclass()} also gives
error 198. {cmd:ivreg2} gives error 3200 for some of these cases and runs CUE
after a k-class fit when {opt cue} is combined with {opt fuller()} or
{opt kclass()}.

{phang}
{opt gmm2s} requests two-step efficient GMM estimation. This uses an optimal weighting
matrix computed from first-step residuals.

{phang}
{opt cue} requests continuously-updated GMM (CUE) estimation. CUE recomputes the moment covariance at each candidate coefficient vector.
If its search has not converged after 100 iterations, the command prints a warning
and posts the last estimates without an error. {opt maxiter()} and {opt tolerance()}
do not apply to this search.

{phang}
{opt b0(matrix)} evaluates the model at the coefficients in {it:matrix}, as
{cmd:ivreg2} does: {cmd:e(b)} is {it:matrix}, {cmd:e(j)} the CUE objective (the J
statistic, also when the model is exactly identified), {cmd:e(V)} the efficient GMM
covariance at those coefficients, and the residual statistics follow from them
({cmd:e(model)} is {cmd:cue}). The columns of {it:matrix} are matched to the
regressors by name ({cmd:_cons} included without {opt absorb()}). {opt b0()} implies
{opt noid} and cannot be combined with another estimator.

{phang}
{opt wmatrix(matrix)} and {opt smatrix(matrix)} supply {cmd:ivreg2}'s GMM
weighting matrix W and covariance matrix S of the orthogonality conditions (S
on {cmd:ivreg2}'s scale, as in its {cmd:e(S)}). Rows and columns are matched to
the instruments by name (excluded instruments, included instruments and,
without {opt absorb()}, {cmd:_cons}); extra rows and columns are ignored. The
matrix must be symmetric. The following rules are as in {cmd:ivreg2}. With
{opt smatrix()} and no {opt wmatrix()}, the estimator is efficient GMM with
that S, and its J statistic and covariance use S whatever the VCE. With
{opt wmatrix()} and a robust, cluster, or kernel VCE, the estimator is the
(possibly inefficient) GMM estimator with weights W, its VCE is the sandwich
with S, J is that of efficient GMM, and {cmd:e(model)} is {cmd:gmmw}. With
{opt gmm2s}, the W estimator is the first step. With neither {opt gmm2s} nor a
non-iid VCE, W is ignored and the estimator is 2SLS, labelled {cmd:gmmw}.
LIML, k-class, and CUE use neither matrix.

{dlgtab:VCE/SE}

{phang}
{opt vce(vcetype)} specifies the variance estimator. For the homoskedastic
and robust choices, use the spellings below. The compiled fit rejects
{cmd:vce(un)}, {cmd:vce(rob)} and {cmd:vce(conventional)} with error 198.

{phang2}{opt unadjusted} or {opt ols} - standard VCE assuming homoskedasticity{p_end}
{phang2}{opt robust} or {opt r} - heteroskedasticity-robust standard errors{p_end}
{phang2}{opt cluster} {it:clustvar} - cluster-robust standard errors{p_end}
{phang2}{opt cluster} {it:clustvar1} {it:clustvar2} - two-way cluster-robust standard errors{p_end}
{phang2}{opt conley} {it:#}{cmd:,} {opt lat:itude(varname)} {opt lon:gitude(varname)} [{it:conleyopts}] - Conley spatial HAC standard errors (below){p_end}
{phang2}{opt bootstrap} [{cmd:,} {it:bootopts}] - pairs bootstrap standard errors (below){p_end}

{pstd}
Two-way clustering computes standard errors that are robust to arbitrary correlation
within each dimension using the Cameron-Gelbach-Miller (2011) formula:
V_twoway = V_clustvar1 + V_clustvar2 - V_intersection.
This is appropriate for panel data with both cross-sectional and time-series correlation.

{marker conley}{...}
{phang}
{cmd:vce(conley} {it:#}{cmd:,} {opt lat:itude(varname)} {opt lon:gitude(varname)} [{it:conleyopts}]{cmd:)}
computes Conley (1999) standard errors, robust to heteroskedasticity, to
spatial correlation between observations up to {it:#} kilometers apart, and
optionally to serial correlation within each panel unit. This is a ctools
extension; {cmd:ivreghdfe} and {cmd:ivreg2} have no such option. The word may
be abbreviated to {cmd:conl}, in any case. The coordinates are in degrees, and the cutoff may also be given
as {opt distcutoff(#)}. {it:conleyopts} are those of {helpb creghdfe}'s
{opt vce(conley)}: {opt t:ime(varname)}, {opt p:anel(varname)} (also
{opt id()}), {opt notime}, {opt nopanel}, {opt lag:cutoff(#)},
{opt bart:lett}, {opt acr:eg}, {opt lagdist:cutoff(#)} and {opt hac}, with the
same two conventions: by default Hsiang's (2010) {cmd:ols_spatial_HAC}, which
{cmd:reg2hdfespatial} calls, and with {opt acreg} those of {cmd:acreg}
(Colella et al. 2019) with {opt spatial}. Time and panel default to the
{helpb xtset} variables.
With the {helpb tsset} or {helpb xtset} time variable (no {opt time()}) the
time values are divided by its delta, so that {opt lagcutoff()} and
{opt lagdistcutoff()} count periods (weekly dates with {cmd:delta(7)}:
{cmd:lagcutoff(2)} is two weeks); with {opt time()} they are in the units of
that variable, as in both references. Longitudes are not wrapped at
±180°. As in both references, the distance calculation uses the full
difference in longitude across the date line.

{pmore}
The covariance is the robust sandwich of the IV estimator with the Conley
meat: the scores are the projected regressors P_Z X (after partialling out
the absorbed effects and {opt partial()}) times the structural residuals, and
the bread is that of {opt vce(robust)} ((X'P_Z X)^-1 for 2SLS, the k-class
matrix for {opt liml}, {opt fuller()} and {opt kclass()}, or with
{opt coviv} the 2SLS one). No small-sample factor is applied, also with
{opt small} or {opt absorb()} (neither reference applies one by default;
{cmd:acreg}'s {opt small} multiplies V by (N-1)/(N-K) G/(G-1), with G the
inverse of the share of pairs with nonzero weight, which {cmd:civreghdfe} does
not do); {opt small} and {opt absorb()} still give t and F inference, with
{cmd:e(df_r)} as for {opt vce(robust)}. With {opt acreg}, whose V keeps the
lower triangle of an asymmetric product, the triangle is taken in
{cmd:e(b)}'s order (endogenous, then exogenous regressors, then the
constant), {cmd:acreg}'s own. On test data the 2SLS covariance matched a
pairwise computation of {cmd:ols_spatial_HAC}'s weights within 1e-14 and
{cmd:acreg} 2SLS, with and without {opt pfe1()} and {opt pfe2()}, within
1e-14, relative (with absorbed effects, the coefficients other than
{cmd:acreg}'s constant).

{pmore}
Only e(V) is Conley's. The fit otherwise runs as with {opt vce(robust)}: the
underidentification, weak-identification and overidentification statistics,
the endogeneity and C tests, the first-stage F statistics of {opt first} and
{opt ffirst}, the moment covariance {cmd:e(S)} and {cmd:e(df_r)} are the
heteroskedasticity-robust ones, and a note under the coefficient table says
so. The first-stage and reduced-form regressions of {opt first},
{opt savefirst}, {opt rf} and {opt saverf} are fitted with
{opt vce(conley)} too, so their coefficient tables have Conley standard
errors. {opt vce(conley)} may not be combined with what needs a Conley moment
covariance or another VCE: {opt gmm2s}, {opt cue}, {opt b0()},
{opt smatrix()}, {opt wmatrix()}, {opt center}, {opt sfirst},
{opt savesfirst}, {opt bw()}, {opt kernel()}, {opt dkraay()}, {opt kiefer},
{opt dofminus()}, {opt fevce()} and {opt wildbootstrap()}. Observations with
missing coordinates, time or panel are excluded. With {cmd:fweight}s the
copies of an observation share its location, so they are correlated with
each other (as in {cmd:acreg}).

{phang}
{opt small} applies finite-sample covariance adjustments and reports t and F
inference. It is implied by {opt absorb()}. Without either option, coefficient
inference uses the normal distribution.

{phang}
{opt dofminus(#)} subtracts the integer {it:#} (default 0) from the residual
degrees of freedom. {opt sdofminus(#)} supplies an additional integer adjustment
(default 0) for the small-sample covariance multiplier. {opt nopartialsmall} excludes
partialled-out regressors from that multiplier's regressor count.


{marker bootstrap}{...}
{pstd}
The three bootstrap options {opt vce(bootstrap)}, {opt fevce(bootstrap)}
and {opt wildbootstrap()} retain base levels and omitted terms in
{cmd:e(b)} and {cmd:e(V)}, even with {opt partial()}. Each rejects
{opt bvclean}, {opt psd0} and {opt psda} with error 198. All three
exclude heterogeneous slopes in {opt absorb()} and reject {opt b0()},
{opt smatrix()} and {opt wmatrix()}.

{phang}
{cmd:vce(bootstrap} [{cmd:,} {it:bootopts}]{cmd:)} computes bootstrap standard
errors (a pairs bootstrap: observations or clusters are resampled with
replacement). It is much faster than the {helpb bootstrap} prefix, which
cannot be used with {cmd:ivreghdfe}. Each replicate re-estimates the model with the
chosen estimator ({cmd:2SLS}, {opt liml}, {opt fuller()}, {opt kclass()},
{opt gmm2s} or {opt cue}), after dropping its own singletons, partialling out
the fixed effects and {opt partial()} again and applying the collinearity rules
of the fit; a replicate whose omitted regressors or instruments differ from the
full sample's is missing, as with the {cmd:bootstrap} prefix. The results are
those {cmd:vce(bootstrap)} posts after official estimation commands, so
{helpb bootstrap postestimation:estat bootstrap} reports the normal, percentile
and bias-corrected intervals. Inference is z-based: {cmd:e(df_r)} is not
posted, and the header reports a Wald chi-squared test of the regressors.
{it:bootopts} are those of {helpb creghdfe}'s {opt vce(bootstrap)}:
{opt r:eps(#)} (default 50), {opt seed(#)}, {opt cl:uster(clustvar)},
{opt str:ata(varlist)}, {opt draws(stata|fast)} (default {cmd:stata}), {opt mse}, {opt l:evel(#)},
{opt nodots}, {opt dots(#)} and {opt saving()}.

{pmore}
The identification, weak-instrument, and overidentification statistics, the
first-stage and reduced-form regressions, and the moment covariance S of
{opt gmm2s} and {opt cue} use a base VCE: cluster-robust on the bootstrap's
{opt cluster()} variable if given, otherwise heteroskedasticity-robust. The
fit's covariance under that base VCE is posted as {cmd:e(V_modelbased)}, and a
note under the table names it. In the replicates
of {opt gmm2s} and {opt cue}, S is that of the data each replicate stands for:
each drawn copy of a cluster is a cluster of its own (as {cmd:idcluster()}
makes it), and each copy of an observation an observation. With
{cmd:draws(stata)} and the same seed, the results equal the bootstrap prefix's
on {cmd:ivreghdfe} as it would run on the drawn, expanded data. Weights are
allowed: {cmd:aweight}s and {cmd:pweight}s multiply the resampled rows, and
without {opt cluster()} {cmd:fweight}s are resampled as the observations they
stand for ({cmd:draws(stata)}: {cmd:bsample}'s draws on the expanded data).
{opt vce(bootstrap)} may not be combined with {opt bw()}, {opt kernel()},
{opt dkraay()} or {opt kiefer}. To resample panels, use {opt cluster()}. {opt cue}
re-optimizes in every replicate.

{marker fe_bootstrap}{...}
{phang}
{cmd:fevce(bootstrap} [{cmd:,} {it:feopts}]{cmd:)} computes bootstrap standard
errors of the saved fixed effects ({opt absorb(..., savefe)} or
{it:newvar}{cmd:=}{it:absvar}), as {helpb creghdfe}'s {opt fevce()} does: each
replicate re-estimates the model and recovers the fixed effects using the
same normalization as the original fit. The standard error of
an effect saved in {cmd:__hdfe}{it:g}{cmd:__} is saved in {cmd:__fese}{it:g}{cmd:__},
that of {it:newvar} in {it:newvar}{cmd:_se}. {it:feopts} are {it:bootopts}
and {opt sestub(stub)}, {opt nreps}, {opt ci} and {opt dse(newvar)} as in
{helpb creghdfe}. With {opt partial()}, each replicate recovers the
partialled regressors' coefficients as the fit does.

{pmore}
When bootstrapping both coefficients and effects, specify the resampling
design once in {opt vce()} and add {cmd:fevce(bootstrap)}. For example,
{cmd:vce(bootstrap, reps(999) seed(1)) fevce(bootstrap)} uses the same
999 draws for both. Put {opt saving()} in {opt vce()}.

{pmore}
If {opt fevce()} repeats any of {opt reps()}, {opt seed()}, {opt cluster()},
{opt strata()} or {opt draws()}, all five settings, including defaults,
must match {opt vce()}. Otherwise the command returns error 198.
{opt fevce()} may repeat the {opt level()}, {opt mse} and progress display
settings of {opt vce()} only if they agree.

{pmore}
Without {opt vce(bootstrap)}, {opt fevce()} leaves {cmd:e(V)} unchanged.
With {opt gmm2s} or {opt cue}, {opt vce()} must
then be robust or one-way cluster, and each replicate re-estimates S. With two
or more absorbed effects, individual effects are identified only up to a
normalization within each connected set of levels; their standard errors
depend on it, and a warning says so. {opt dse()} saves the standard errors
of the sum of the fixed effects, which is invariant to this normalization.

{marker wild_bootstrap}{...}
{phang}
{opt wildbootstrap}[{opt (wildopts)}] adds wild bootstrap p-values and
confidence intervals for the coefficients, after the analytic fit: e(b),
e(V), the diagnostics and the coefficient table are unchanged, and a second
table reports, for each tested coefficient (endogenous or exogenous), the
bootstrap p-value of H0: b = 0 and the interval found by inverting the
bootstrap test. It is the wild restricted efficient bootstrap (WRE) of
Davidson and MacKinnon (2010), as
{browse "https://ideas.repec.org/c/boc/bocode/s458121.html":boottest}
computes it: under the null, the structural equation is estimated by LIML
(whatever the estimator), the first stage regresses the endogenous
regressors on the instruments and that structural residual, and each
replication perturbs both residuals by the same weight, then re-estimates
with the command's estimator (2SLS by default, {opt liml}, {opt fuller()} or
{opt kclass()}) and its analytic standard error. {opt nonull} bootstraps
from the unrestricted LIML fit instead (WUE). The wild bootstrap requires
at least one endogenous regressor and {opt vce(robust)} or one-way
{opt vce(cluster clustvar)}. It excludes {opt gmm2s}, {opt cue}, kernel
standard errors and {opt vce(bootstrap)}. {it:wildopts}
are those of {helpb creghdfe}'s {opt wildbootstrap()}: {opt reps(#)}
(default 999), {opt seed(#)}, {opt weighttype()}, {opt nonull},
{opt coefs()}, {opt ptype()}, {opt noenumerate}, {opt fedgp()}, {opt noci},
{opt level()}, {opt bootcluster()}, {opt nodots} and {opt dots()}; for the
same {opt seed()} the weights, and hence the p-values, are boottest's after
{helpb ivreg2} (if installed) with the absorbed effects as dummies.

{pmore}
Absorbed effects nested in the bootstrap clusters add little computing time; an effect
that crosses them is partialled out of each replicate's perturbed data (the
bootstrap of the full model; {cmd:fedgp(partialled)} skips that), and
{cmd:e(wb_fe_path)} records which. {opt partial()} variables stay
regressors of the bootstrap model, so the results do not depend on
{opt partial()}. The intervals are exact inversions of the bootstrap test, as
in {helpb creghdfe}. To compare with boottest, run it after {cmd:ivreg2} (or
{cmd:ivreghdfe} without {opt absorb()}) with the effects as dummies; boottest
4.5.5 after {cmd:ivreghdfe} with {opt absorb()} gives a different WRE
statistic. boottest does not support {opt fuller()} or {opt kclass()}; with
these options, the replicates use the same Fuller constant as the fit.
{opt wildbootstrap()} may be combined with
{opt fevce(bootstrap)}. With {opt vce(robust)} and {cmd:fweight}s it needs
{opt bootcluster()}.


{dlgtab:HAC Standard Errors}

{pstd}
The kernel-based estimators follow {cmd:ivreg2}. The data must be {help tsset}
(or {help xtset}) with a time variable; kernel lags are differences of the time
variable (in units of its delta) within the panels, so gaps and unbalanced panels
pair observations as {cmd:ivreg2}'s lag operators do, and the panel structure does
not depend on {opt absorb()}. fweights are not allowed with kernel-based estimators.

{phang}
{opt bw(#)} requests kernel-based standard errors and statistics with bandwidth
{it:#}, a positive real number as in {cmd:ivreg2} (lag windows sum the lags up to
{it:#}). Without {opt robust} the estimator is autocorrelation-consistent (AC) under
conditional homoskedasticity; with {opt robust} (or pweights) it is heteroskedasticity-
and autocorrelation-consistent (HAC). Combined with {cmd:cluster(}{it:timevar}{cmd:)}
it gives Driscoll-Kraay standard errors; combined with
{cmd:cluster(}{it:panelvar timevar}{cmd:)} two-way clustering on panel and time with
the kernel over time (panel clusters + Driscoll-Kraay - HAC). A kernel cannot be
combined with clustering on other variables. The bandwidth may not exceed the time
span of the estimation sample (in units of the tsset delta).

{phang}
{opt kernel(string)} sets the kernel and requires {opt bw()}. {it:string} is one
of these names, with no other abbreviations:

{phang2}{opt bartlett}, {opt bar} or {opt nwest} - Bartlett (Newey-West), the default{p_end}
{phang2}{opt parzen} or {opt par} - Parzen{p_end}
{phang2}{opt qs}, {opt qua} or {opt quadraticspectral} - Quadratic Spectral (uses every lag up to the time span){p_end}
{phang2}{opt truncated}, {opt trunc} or {opt tru} - Truncated{p_end}
{phang2}{opt thann}, {opt tukey} or {opt tukey-hanning} - Tukey-Hanning{p_end}

{phang2}{opt thamm} or {opt tukey-hamming} - Tukey-Hamming{p_end}
{phang2}{opt dan} or {opt danielle} - Daniell (uses every lag up to the time span; {cmd:e(kernel)} is "Danielle", as in {cmd:ivreg2}){p_end}
{phang2}{opt ten} or {opt tent} - Tent (uses every lag up to the time span){p_end}

{phang}
{cmd:bw(auto)} selects the bandwidth by Newey and West's (1994) procedure, as
{cmd:ivreg2} does, from the first-step (IV or {opt wmatrix()} GMM) residuals and the
instruments (with {opt absorb()}, after the fixed effects are partialled out);
the lag truncation and the time span come from the time variable of the sample.
It is available for the Bartlett, Parzen and Quadratic Spectral kernels and for
time series only (not for panel data, error 198); with another kernel the
bandwidth is 1, with {cmd:ivreg2}'s warning. The chosen bandwidth is stored in
{cmd:e(bw)} (to {cmd:ivreg2}'s 7 significant digits) and the choice is described
in {cmd:e(bwchoice)}. {cmd:bw(auto)} is not available with LIML, k-class or
{opt b0()} estimation, which {cmd:ivreg2} runs with an unset bandwidth.

{phang}
{opt center} centers the moment conditions in the moment covariance S, as in
{cmd:ivreg2}: in the robust and kernel S each contribution is centered at the
weighted mean of the moments, in the cluster (and Driscoll-Kraay) S each
observation's moment is centered before the clusters are summed. It changes the
efficient GMM weighting matrix ({opt gmm2s}, {opt cue}), the J and C statistics,
the LIML and k-class sandwich and the first-stage statistics. The 2SLS VCE
changes only with aweights or pweights (otherwise its moments are orthogonal to
the mean), and the homoskedastic statistics are unaffected. The
underidentification and weak-identification statistics are not centered, as in
{cmd:ivreg2}. {cmd:e(center)} is 1.

{phang}
{opt dkraay(#)} requests Driscoll-Kraay standard errors, robust to heteroskedasticity
and to disturbances common to the panels that are autocorrelated: the clusters are
the time periods and the kernel ({opt bartlett} unless {opt kernel()} is specified)
with bandwidth {it:#} runs over the periods in calendar order. The data must be
tsset with panel and time variables. {opt dkraay(#)} is equivalent to
{cmd:cluster(}{it:timevar}{cmd:) bw(}{it:#}{cmd:)}.

{phang}
{opt kiefer} requests Kiefer (1980) standard errors, robust to arbitrary
within-panel autocorrelation but not to heteroskedasticity: the truncated kernel
with a bandwidth equal to the time span T of the sample, reported in {cmd:e(bw)}.
The data must be tsset with panel and time variables. {opt kiefer} cannot be
combined with {opt robust}, {opt cluster()}, {opt bw()} or {opt kernel()}; with
pweights the statistics are heteroskedasticity-robust as well, as in {cmd:ivreg2}.

{pstd}
The VCE, the J statistic, the C statistic, the endogeneity test and the efficient
GMM weighting matrix of {opt gmm2s} and {opt cue} all use the moment covariance of
the chosen VCE, including two-way clustering and the kernel estimators. As in
{cmd:ivreghdfe}, the underidentification, weak-identification and redundancy
statistics and the model re-estimated for {opt endogtest()} use the Bartlett
kernel whatever {opt kernel()} is, and with {opt kiefer} they are the iid
(pweights: heteroskedasticity-robust) statistics.

{dlgtab:Estimation Settings}

{phang}
{opt tolerance(#)} specifies the convergence tolerance of the solver used in
HDFE absorption. Default is 1e-8.

{phang}
{opt maxiter(#)} specifies the maximum number of solver iterations. Default is
16000, as in {cmd:reghdfe} and {cmd:ivreghdfe}. {opt iterate(#)} is a synonym.
A dot sets either limit to 2,147,483,646.
A limit below 1000 selects alternating projections (see Methods and Formulas).
Both {opt maxiter()} and {opt tolerance()} must be positive. Failure to remove
fixed effects within the iteration limit returns error 430.

{phang}
{cmd:technique(map)} selects alternating projections. With {opt absorb()},
{opt transform()} accepts {cmd:symmetric_kaczmarz} (default), {cmd:kaczmarz}
and {cmd:cimmino}. {opt acceleration()} accepts {cmd:cg} (default),
{cmd:sd}, {cmd:aitken} and {cmd:none}. For example, {cmd:accel(none)}
disables acceleration. The same settings apply to first-stage and reduced-form
refits. A preconditioner applies to LSMR and LSQR. Specifying
{opt preconditioner()} alone selects MAP, which has no preconditioner.
If error 601 asks you to rebuild the plugin, use a plugin built from the
same sources as the ado files. Explicit projection settings such as
{cmd:accel(none)} require support from the compiled solver.

{phang}
{opt threads(#)} sets the maximum number of threads (1–256).
{cmd:threads(0)}, the default, uses the {help ctools##threads:ctools setting}.

{phang}
{opt noconstant} suppresses the constant term. With {opt absorb()}, the constant is absorbed with the fixed effects.

{dlgtab:Reporting}

{phang}
{opt first} displays each first-stage regression, its F test of the excluded
instruments and the Sanderson-Windmeijer multivariate F test, followed by the
summary of {opt ffirst}, as {cmd:ivreg2} does.

{phang}
{opt ffirst} displays {cmd:ivreg2}'s summary of the first-stage statistics: for
each endogenous regressor the F test of the excluded instruments and the
Sanderson-Windmeijer chi-squared and F statistics; the underidentification and
weak-identification tests with the Stock-Yogo critical values, where available
(see {help civreghdfe##diagnostic_tests:Diagnostic Tests}); and the
weak-instrument-robust Anderson-Rubin Wald tests (F and chi-squared) and the
Stock-Wright LM S statistic of H0: the coefficients of the endogenous regressors
are zero. See {help civreghdfe##methods_and_formulas:Methods and Formulas}
for the first-stage F test and {help civreghdfe##results:Stored results}
for {cmd:e(first)}, {cmd:e(arf)} and {cmd:e(sstat)}.
With {opt noid}, the summary can show missing values for the identification
tests and a warning about their degrees of freedom. A Wald statistic whose covariance matrix is not
positive definite (as can happen with two-way clustering) is missing, as in
{cmd:ivreg2}.

{phang}
{opt sfirst} displays the first-stage and reduced-form regressions as one
system of equations (the dependent variable and each endogenous regressor on
all the instruments), with their joint covariance matrix under the model's VCE
and {cmd:ivreg2}'s small-sample adjustment, followed by the summary of
{opt ffirst}. {opt savesfirst} stores the system as
{it:prefix}{cmd:sfirst_}{it:depvar} ({opt savesfprefix()}, default
{cmd:_ivreg2_}), with {cmd:e(S)}, {cmd:e(k_eq)} and {cmd:e(model)} =
{cmd:sfirst}. Its name is in {cmd:e(sfirsteq)}. Each equation includes base
levels and omitted terms in {cmd:e(b)} and {cmd:e(V)} unless {opt bvclean}
applies. {cmd:e(S)} uses only the estimated columns.

{phang}
{opt rf} reports reduced-form regression estimates (regression of the dependent
variable directly on all instruments).

{phang}
The first-stage and reduced-form regressions of {opt first}, {opt rf},
{opt savefirst} and {opt saverf} are {cmd:civreghdfe} fits without endogenous
regressors over the IV estimation sample, as {cmd:ivreg2} runs them. They use
the main fit's weights, fixed effects and VCE (kernels, Driscoll-Kraay, Kiefer
and two-way clustering included), its {opt partial()} and {opt noconstant}, and
small-sample statistics. As in {cmd:ivreg2}, {opt rf} is shown ahead of the
first-stage regressions, with {opt level()}; the first-stage tables use the
{cmd:set level} confidence level.

{phang}
{opt coviv} computes the covariance of the LIML, Fuller and k-class estimators
with the 2SLS form: (X'P_Z X)^-1 replaces the k-class (X'(I-kM_Z)X)^-1 in the
classical covariance and in the robust, cluster and kernel sandwiches, as in
{cmd:ivreg2}. It has no effect on other estimators.

{phang}
{opt verbose} and {opt timeit} display a timing breakdown after the results.

{dlgtab:Display}

{phang}
{opt level(#)} specifies the confidence level, as a percentage, for confidence
intervals. The default is {cmd:level(95)} or as set by {helpb set level}.

{phang}
{opt noheader} suppresses the output header, which includes the estimation
method, sample size, R-squared, and other summary statistics.

{phang}
{opt nofooter} hides the diagnostic tests, critical values and instrument
lists below the coefficient table. It leaves the stored results unchanged.
Requested first-stage summaries and reduced-form equations appear separately.

{phang}
{opt nooutput} suppresses the coefficient table. The estimation is still
performed and results are stored in {cmd:e()}.

{phang}
{opt title(string)} replaces the default title "IV (2SLS) estimation" with
a custom title in the output.

{phang}
{opt depname(string)} specifies a custom name for the dependent variable
stored in {cmd:e(depvar)}. As in {cmd:ivreg2} and {cmd:ivreghdfe}, the
coefficient table still shows the actual dependent variable.

{phang}
{opt noid} omits the underidentification and weak identification tests from
the footer. The command does not post {cmd:e(idstat)}, {cmd:e(iddf)},
{cmd:e(idp)}, {cmd:e(cdf)}, {cmd:e(widstat)}, {cmd:e(kp_f)}, {cmd:e(rkf)},
{cmd:e(cd)}, {cmd:e(ccev)} or {cmd:e(cdev)}. The same applies with {opt b0()}.
The separate Cragg-Donald statistic {cmd:e(cd_f)}, first-stage F statistics
and overidentification results remain available for IV fits.
Use {opt nofooter} to hide the footer while keeping the diagnostics.

{dlgtab:Diagnostic Tests}

{phang}
{opt orthog(varlist)} requests the C-statistic (orthogonality test) for the specified
excluded or included instruments (an included one is treated as endogenous in
the restricted model, as in {cmd:ivreg2}); partialled-out regressors cannot be
tested. The test evaluates whether the specified instruments satisfy
the exclusion restriction (i.e., are uncorrelated with the structural error).
The C-statistic is computed as C = J_full - J_restricted, where J_restricted is the
Sargan/Hansen statistic of the efficient GMM fit without the tested instruments,
weighted by the corresponding block of the full model's moment covariance S (as
{cmd:ivreg2} does), so it is robust to the chosen VCE (robust, cluster, two-way,
kernel). Under H0 (that
the specified instruments are exogenous), C ~ chi-sq(df) where df = number of tested
instruments. A large C-statistic (small p-value) suggests the instruments may be
endogenous. Results are stored in {cmd:e(cstat)}, {cmd:e(cstat_df)}, and {cmd:e(cstat_p)}.

{phang}
{opt endogtest(varlist)} requests the endogeneity test for the specified endogenous
regressors. The test evaluates whether the specified variables can be treated as
exogenous. This uses a difference-in-Sargan (C-statistic) approach: the tested
endogenous variables are reclassified as exogenous, that model is re-estimated
(2SLS, LIML or two-step GMM as the main model; 2SLS for k-class and CUE, as in
{cmd:ivreg2}) with the moment covariance of the chosen VCE, and its C statistic
for the reclassified variables is computed. Under H0 (that the specified regressors are exogenous), the test
statistic ~ chi-sq(df) where df = number of tested regressors. A large test
statistic (small p-value) supports treating these as endogenous.
Results are stored in {cmd:e(endogtest)}, {cmd:e(endogtest_df)}, and {cmd:e(endogtest_p)}.

{pstd}
The varlists of {opt orthog()}, {opt endogtest()}, {opt redundant()} and
{opt partial()} may use factor-variable and time-series operators; they are
expanded and matched term by term against the model's (expanded) variables, as
{cmd:ivreg2} does. Repeated names are counted once and base levels are skipped.
{opt redundant()} accepts excluded instruments only. A listed
instrument or endogenous regressor that was dropped as collinear (or absorbed by
the fixed effects) cannot be tested, and the command exits with an error.

{phang}
{opt redundant(varlist)} requests the instrument redundancy test for the specified
excluded instruments. The test evaluates whether the specified instruments contribute
to identification beyond the remaining instruments: {cmd:ranktest}'s LM test (the
Kleibergen-Paap version under robust, cluster or kernel VCEs). Under H0 (that the instruments
are redundant), the LM statistic ~ chi-sq(df) where df = K_endog * (number tested).
A large p-value means the test does not reject redundancy.
Results are stored in {cmd:e(redund)}, {cmd:e(redund_df)}, and {cmd:e(redund_p)}.

{dlgtab:Estimation}

{phang}
{opt partial(varlist)} requests that the specified exogenous variables be
partialled out (removed) from the estimation using the Frisch-Waugh-Lovell
(FWL) transformation. All other variables (dependent, endogenous, remaining
exogenous, and instruments) are regressed on the partial variables and
replaced with their residuals. The variables listed in {opt partial()} remain
controls in the model, but their coefficients are omitted from the coefficient
table. Variables specified in {opt partial()} must be included in the model as
exogenous regressors. The partialling is performed after fixed effect
absorption, on the demeaned data, and uses the estimation weights. A partial()
variable that is collinear with earlier ones or absorbed by the fixed effects
is dropped with a note. Without {opt absorb()} or {opt noconstant}, the
command also partials out the constant and counts it in {cmd:e(partial_ct)}.
The coefficient vector then has no {cmd:_cons}. {cmd:partial(_cons)} partials out only the constant
(not with {opt absorb()}, which absorbs it, nor with {opt noconstant}), and
{cmd:partial(_all)} every included exogenous regressor.

{phang}
{opt bvclean} removes base levels and omitted terms from {cmd:e(b)} and
{cmd:e(V)}. {opt partial()} implies {opt bvclean} unless a
{help civreghdfe##bootstrap:bootstrap option} is specified. With any of the
three bootstraps these columns remain, and explicit {opt bvclean} gives
error 198.

{dlgtab:Save Results}

{phang}
{opt residuals(newvar)} saves the residuals from the IV regression to a new
variable named {it:newvar}.

{phang}
{opt savefirst} stores each first-stage regression, as {cmd:ivreg2} does, with
{cmd:estimates store} under the prefix (default: "_ivreg2_", {cmd:ivreg2}'s)
followed by the name of the endogenous regressor, so they can be retrieved later
with {cmd:estimates restore}. The constant is partialled out with the fixed
effects. The stored equations keep their estimation sample, {cmd:e(sample)},
{cmd:ivreg2}'s residual degrees of freedom and {cmd:e(S)} (their block of the
system's moment covariance), and {cmd:predict} gives their linear prediction.

{phang}
{opt savefprefix(string)} specifies the prefix to use when storing first-stage
results, and implies {opt savefirst}, as in {cmd:ivreg2}. The default prefix is
"_ivreg2_". Likewise {opt saverfprefix()} implies {opt saverf}.

{phang}
{opt saverf} stores the reduced-form regression of the dependent variable on
the instruments, as {cmd:ivreg2} does, with {cmd:estimates store} under the
prefix (default: "_ivreg2_") followed by the name of the dependent
variable.

{phang}
{opt saverfprefix(string)} specifies the prefix to use when storing reduced-form
results with {opt saverf}. The default prefix is "_ivreg2_".

{phang}
{opt noreturn} leaves the previous estimates in {cmd:e()}. It saves
requested residuals and then exits before recovering fixed effects, creating
{opt groupvar()} or running bootstrap replications. A successful return
therefore does not imply that these other outputs were created.


{marker prediction}{...}
{title:Prediction}

{pstd}
After a compiled fit, {cmd:predict newvar} defaults to {opt xb}. It uses
the observed regressors and the coefficients in {cmd:e(b)}, excluding
absorbed effects and partialled controls. {opt stdp} gives the standard
error of this prediction. If the fit partialled out terms without
{opt absorb()}, the only available prediction is {opt residuals}.

{pstd}
For {opt xbd}, {opt d}, {opt dresiduals} and for {opt residuals} with
{opt absorb()}, save the structural residual r at estimation with
{opt residuals(newvar)} or {opt residuals2} (which uses {cmd:_reghdfe_resid}).
Keep this variable, whose name is in {cmd:e(resid)}, in the data under the same
name. Saving fixed effects alone is insufficient. {opt score} is a synonym for
{opt residuals}. {helpb suest} is refused after {cmd:civreghdfe}, as after
{cmd:ivreg2}: its sandwich needs the instruments.

{phang2}
{opt residuals} with {opt absorb()} returns r on {cmd:e(sample)}.{p_end}

{phang2}
{opt xbd} returns y - r on {cmd:e(sample)}, including absorbed effects
and the fitted contribution of any partialled controls.{p_end}

{phang2}
{opt d} returns y - xb - r, normally missing outside {cmd:e(sample)}.
With {opt absorb()} alone this is the sum of the absorbed effects.
With both {opt absorb()} and {opt partial()}, it also includes the fitted
contribution of the partialled controls. Use {it:newvar}{cmd:=}{it:absvar}
or {opt savefe} in {opt absorb()} to recover the effects separately.{p_end}

{phang2}
{opt dresiduals} returns y - xb. It checks that the saved residual variable
exists but uses only y and xb, so it can be defined outside {cmd:e(sample)}.{p_end}

{pstd}
Without {opt absorb()}, {opt residuals} computes the structural residual
even outside {cmd:e(sample)} and requires no saved variable.
When {cmd:e(partial_ct)} is positive, the command regresses y - xb on
the partialled terms. The residual from this auxiliary regression is the
full model's residual. The projection uses the original weight expression on the
estimation sample. Keep its inputs unchanged. For random draws and
stored results, generate a weight variable before estimation. Prediction
rejects expressions that would redraw weights or reuse command results.
After {opt partial()} without {opt absorb()}, {cmd:predict double u, residuals compat(ivreg2)}
uses {cmd:ivreg2_p}'s unweighted auxiliary regression on the estimation
sample. It leaves the structural fit unchanged.

{marker examples}{...}
{title:Examples}

{pstd}Basic 2SLS IV regression with one endogenous variable:{p_end}
{phang2}{cmd:. webuse nlswork, clear}{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union) age ttl_exp, absorb(idcode)}{p_end}

{pstd}Multiple endogenous variables:{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure hours = union south) age, absorb(idcode year)}{p_end}

{pstd}With robust standard errors:{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union) age, absorb(idcode) vce(robust)}{p_end}

{pstd}With clustered standard errors:{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union) age, absorb(idcode year) vce(cluster idcode)}{p_end}

{pstd}Display first-stage statistics:{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union wks_ue) age, absorb(idcode) first}{p_end}

{pstd}With weights:{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union) age [aw=hours], absorb(idcode)}{p_end}

{pstd}LIML estimation:{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union wks_ue) age, absorb(idcode) liml}{p_end}

{pstd}Fuller's modified LIML with alpha=1:{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union wks_ue) age, absorb(idcode) fuller(1)}{p_end}

{pstd}Two-step GMM:{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union wks_ue) age, absorb(idcode) gmm2s vce(robust)}{p_end}

{pstd}HAC standard errors with Bartlett kernel:{p_end}
{phang2}{cmd:. xtset idcode year}{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union) age, absorb(idcode) kernel(bartlett) bw(3) robust}{p_end}

{pstd}AC standard errors (autocorrelation-consistent, homoskedastic):{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union) age, absorb(idcode) bw(3)}{p_end}

{pstd}Driscoll-Kraay standard errors for panel data:{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union) age, absorb(idcode) dkraay(4)}{p_end}


{pstd}With reduced-form and first-stage output:{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union wks_ue) age, absorb(idcode) first rf}{p_end}

{pstd}Test orthogonality of a specific instrument (C-statistic):{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union wks_ue south) age, absorb(idcode) orthog(south)}{p_end}

{pstd}Test endogeneity of a specific regressor:{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure hours = union wks_ue south) age, absorb(idcode) endogtest(hours)}{p_end}

{pstd}Test instrument redundancy:{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union wks_ue south) age, absorb(idcode) redundant(south)}{p_end}

{pstd}Partial out exogenous variables (FWL transformation):{p_end}
{phang2}{cmd:. civreghdfe ln_wage (tenure = union wks_ue) age ttl_exp, absorb(idcode) partial(ttl_exp)}{p_end}


{pstd}Template for your own county panel: Conley standard errors, 500 km and two years of serial correlation (coordinates {cmd:lat} and {cmd:lon} of each county; time and panel from {cmd:xtset}), then with {cmd:acreg}'s conventions:{p_end}
{* template}{...}
{phang2}{cmd:. civreghdfe y (x = z1 z2) w, absorb(county year) vce(conley 500, latitude(lat) longitude(lon) lagcutoff(2))}{p_end}
{phang2}{cmd:. civreghdfe y (x = z1 z2) w, absorb(county year) vce(conley 500, lat(lat) lon(lon) lag(2) bartlett acreg)}{p_end}

{pstd}Compare first-stage tests on the same observations. The robust F changes
while the partial R-squared stays fixed. {opt nofooter} keeps the identification
statistics. With {opt noid}, {cmd:e(idstat)} and {cmd:e(widstat)} are absent
and {cmd:e(cd_f)} remains available.{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}
{phang2}{cmd:. civreghdfe price (mpg = length turn) weight, ffirst nofooter}{p_end}
{phang2}{cmd:. display e(F_first1) "  " e(partial_r2_1)}{p_end}
{phang2}{cmd:. display e(idstat) "  " e(widstat)}{p_end}
{phang2}{cmd:. civreghdfe price (mpg = length turn) weight, ffirst vce(robust) nofooter}{p_end}
{phang2}{cmd:. display e(F_first1) "  " e(partial_r2_1)}{p_end}
{phang2}{cmd:. civreghdfe price (mpg = length turn) weight, vce(robust) noid}{p_end}
{phang2}{cmd:. ereturn list}{p_end}

{pstd}Check Fuller's correction. Partialling out {cmd:weight} and the
constant leaves two instrument columns, so the adjustment is 1/(74 - 2).{p_end}
{phang2}{cmd:. civreghdfe price (mpg = length turn) weight, partial(weight) fuller(1)}{p_end}
{phang2}{cmd:. display e(K_iv) "  " e(rankzz)}{p_end}
{phang2}{cmd:. assert reldif(e(kclass), e(lambda) - 1/(e(N) - e(rankzz))) < 1e-12}{p_end}

{pstd}Separate the effect of {cmd:foreign} from the fitted contribution of
{cmd:weight}. After {cmd:partial(weight)}, the difference between {cmd:d}
and the saved effect equals the contribution of {cmd:weight} in the full fit.{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}
{phang2}{cmd:. civreghdfe price (mpg = length) weight, absorb(foreign)}{p_end}
{phang2}{cmd:. generate double wt_fit = _b[weight] * weight}{p_end}
{phang2}{cmd:. civreghdfe price (mpg = length) weight, absorb(f=foreign) partial(weight) residuals(r)}{p_end}
{phang2}{cmd:. predict double d, d}{p_end}
{phang2}{cmd:. assert reldif(d - f, wt_fit) < 1e-10 if e(sample)}{p_end}

{marker results}{...}
{title:Stored results}

{pstd}
The compiled fit stores the results below unless {opt noreturn} is specified.
Results depend on the estimator and options.

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}retained observations, the sum of frequency weights or the integer part of the sum of importance weights{p_end}
{synopt:{cmd:e(df_m)}}model degrees of freedom, as {cmd:ivreg2}: rankxx - cons + sdofminus - partialcons{p_end}
{synopt:{cmd:e(rankxx)}, {cmd:e(rankzz)}}regressors and instruments kept (ranks){p_end}
{synopt:{cmd:e(rankS)}, {cmd:e(rankV)}}rank of the moment covariance S and nonzero variances in e(V){p_end}
{synopt:{cmd:e(sdofminus)}, {cmd:e(partialcons)}, {cmd:e(cons)}}{cmd:ivreg2}'s small-sample count of partialled-out terms, partialled-out constant (absorbed effects) and constant indicator{p_end}
{synopt:{cmd:e(ll)}}log likelihood, as {cmd:ivreg2} ({cmd:estat ic} uses it){p_end}
{synopt:{cmd:e(num_singletons)}, {cmd:e(N_full)}}singletons dropped and observations before they are dropped{p_end}
{synopt:{cmd:e(nocollin)}}1 if {opt nocollin} was specified{p_end}
{synopt:{cmd:e(df_r)}}residual degrees of freedom (with {opt small} or {opt absorb()}; not with {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(df_a)}}absorbed degrees of freedom, without the effects nested in the clusters{p_end}
{synopt:{cmd:e(K)}}number of regressors, including any constant{p_end}
{synopt:{cmd:e(K_endog)}}number of endogenous regressors{p_end}
{synopt:{cmd:e(K_exog)}}number of exogenous regressors, including any constant ({cmd:e(inexog_ct)} leaves it out){p_end}
{synopt:{cmd:e(K_iv)}}expanded count of excluded instruments and included exogenous terms, with any constant, before partialling and rank reductions. For Fuller's correction use {cmd:e(rankzz)}{p_end}
{synopt:{cmd:e(G)}}number of absorbed intercepts and slopes{p_end}
{synopt:{cmd:e(N_hdfe)}}number of absorbed effects{p_end}
{synopt:{cmd:e(N_hdfe_extended)}}number of absorbed intercepts and slopes (as reghdfe){p_end}
{synopt:{cmd:e(N_clust)}}number of clusters, the smaller cluster count for two-way clustering and the number of time periods for Driscoll-Kraay{p_end}
{synopt:{cmd:e(N_clust1)}}number of clusters in the first (or only) dimension{p_end}
{synopt:{cmd:e(N_clust2)}}number of second-dimension clusters (if two-way clustered){p_end}
{synopt:{cmd:e(bw)}}bandwidth of a kernel-based VCE (Kiefer: the time span T){p_end}
{synopt:{cmd:e(F)}}Wald F-statistic (not with {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(chi2)}, {cmd:e(p)}}Wald chi-squared test of the regressors and its p-value (with {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(N_reps)}, {cmd:e(N_misreps)}}bootstrap replicates, and those incomplete (with {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(fe_N_reps)}, {cmd:e(fe_split_reps)}, {cmd:e(fe_norm_warning)}, {cmd:e(fe_level)}}as {helpb creghdfe} (with {cmd:fevce(bootstrap)}){p_end}
{synopt:{cmd:e(wb_reps)}, {cmd:e(wb_misreps)}, {cmd:e(wb_enumerated)}, {cmd:e(wb_N_clust)}, {cmd:e(wb_level)}}as {helpb creghdfe} (with {cmd:wildbootstrap}){p_end}
{synopt:{cmd:e(r2)}}R-squared: centered if the model has a constant or absorbs intercepts, otherwise uncentered{p_end}
{synopt:{cmd:e(r2_a)}}adjusted R-squared{p_end}
{synopt:{cmd:e(rss)}}residual sum of squares{p_end}
{synopt:{cmd:e(mss)}}model sum of squares{p_end}
{synopt:{cmd:e(tss)}}total sum of squares{p_end}
{synopt:{cmd:e(rmse)}}root mean squared error{p_end}
{synopt:{cmd:e(level)}}confidence level{p_end}
{synopt:{cmd:e(condzz)}, {cmd:e(condxx)}}condition numbers of Z'Z and X'X (after partialling out), as {cmd:ivreg2}{p_end}
{synopt:{cmd:e(df_a_initial)}, {cmd:e(df_a_redundant)}, {cmd:e(df_a_nested)}}absorbed categories, redundant and nested ones, as {cmd:reghdfe} (with {opt absorb()}){p_end}
{synopt:{cmd:e(drop_singletons)}}1 unless {opt keepsingletons} (with {opt absorb()}){p_end}
{synopt:{cmd:e(conley_cutoff)}}Conley distance cutoff in km (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(conley_lag)}}Conley lag cutoff (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(conley_lagdist)}, {cmd:e(conley_hac)}}{opt lagdistcutoff()} and {opt hac} (if {cmd:vce(conley, acreg)}){p_end}
{synopt:{cmd:e(conley_pairs)}}pairs with nonzero weight, ordered, each observation with itself included (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(conley_periods)}, {cmd:e(conley_units)}}periods and panel units (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(conley_tdelta)}}the delta the {helpb tsset} or {helpb xtset} times were divided by, if not 1 (if {cmd:vce(conley)}){p_end}

{p2col 5 20 24 2: First-stage scalars}{p_end}
{synopt:{cmd:e(F_first}{it:#}{cmd:)}}excluded-instrument F for endogenous term {it:#} in the original order, even without {opt first}. Missing for a dropped term{p_end}
{synopt:{cmd:e(partial_r2_}{it:#}{cmd:)}}partial R-squared for retained term {it:#} in the same numbering, with {opt first}, {opt ffirst}, {opt sfirst}, {opt savefirst} or {opt savesfirst}{p_end}
{synopt:{cmd:e(arf)}, {cmd:e(arfp)}}Anderson-Rubin Wald F test and its p-value (with first, ffirst, sfirst, savefirst or savesfirst){p_end}
{synopt:{cmd:e(ardf)}, {cmd:e(ardf_r)}}its degrees of freedom{p_end}
{synopt:{cmd:e(archi2)}, {cmd:e(archi2p)}}Anderson-Rubin Wald chi-squared test and its p-value{p_end}
{synopt:{cmd:e(sstat)}, {cmd:e(sstatp)}, {cmd:e(sstatdf)}}Stock-Wright LM S statistic, p-value and dof{p_end}
{synopt:{cmd:e(center)}}1 if {opt center}, else 0{p_end}

{p2col 5 20 24 2: Diagnostic test scalars}{p_end}
{synopt:{cmd:e(idstat)}}underidentification test statistic (Anderson or Kleibergen-Paap). Omitted with {opt noid} or {opt b0()}, as are {cmd:e(iddf)} and {cmd:e(idp)}{p_end}
{synopt:{cmd:e(iddf)}}degrees of freedom for underidentification test{p_end}
{synopt:{cmd:e(idp)}}p-value for underidentification test{p_end}
{synopt:{cmd:e(cd_f)}}Cragg-Donald Wald F, retained for IV fits even with {opt noid} or {opt b0()}{p_end}
{synopt:{cmd:e(kp_f)}}Kleibergen-Paap rk Wald F when available with a robust, cluster or kernel VCE. Omitted with {opt noid} or {opt b0()}{p_end}
{synopt:{cmd:e(widstat)}}weak identification F, {cmd:e(kp_f)} when available and {cmd:e(cd_f)} otherwise. Omitted with {opt noid} or {opt b0()}{p_end}
{synopt:{cmd:e(sargan)}}Sargan or Hansen J statistic (overidentification; missing if S is rank deficient){p_end}
{synopt:{cmd:e(sargan_df)}}degrees of freedom for overidentification test{p_end}
{synopt:{cmd:e(sargan_p)}, {cmd:e(sarganp)}}p-value for overidentification test (the second under {cmd:ivreg2}'s name){p_end}
{synopt:{cmd:e(j)}, {cmd:e(jdf)}, {cmd:e(jp)}}the same, under {cmd:ivreg2}'s names. With {opt b0()}, {cmd:e(j)} is the CUE objective at the supplied coefficients even under exact identification{p_end}
{synopt:{cmd:e(cdf)}}Cragg-Donald F under {cmd:ivreg2}'s name. Omitted with {opt noid} or {opt b0()}{p_end}
{synopt:{cmd:e(cd)}, {cmd:e(rkf)}}Cragg-Donald eigenvalue and Kleibergen-Paap rk Wald F when available. Omitted with {opt noid} or {opt b0()}{p_end}
{synopt:{cmd:e(sargandf)}}{cmd:ivreg2}'s Sargan dof (without robust or cluster VCEs){p_end}
{synopt:{cmd:e(arubin)}, {cmd:e(arubin_lin)}, {cmd:e(arubinp)}, {cmd:e(arubin_linp)}, {cmd:e(arubindf)}}LIML's Anderson-Rubin overidentification statistic, its linearized form, p-values and dof (LIML and Fuller){p_end}
{synopt:{cmd:e(Fp)}}p-value of {cmd:e(F)}{p_end}
{synopt:{cmd:e(Fdf1)}, {cmd:e(Fdf2)}}numerator and denominator degrees of freedom of {cmd:e(F)} (without {cmd:e(chi2)}){p_end}
{synopt:{cmd:e(r2c)}}centered R-squared, as {cmd:ivreg2}{p_end}
{synopt:{cmd:e(r2u)}}uncentered R-squared, as {cmd:ivreg2}{p_end}
{synopt:{cmd:e(yy)}, {cmd:e(yyc)}}uncentered and centered total sums of squares, as {cmd:ivreg2}{p_end}
{synopt:{cmd:e(endog_ct)}, {cmd:e(exexog_ct)}, {cmd:e(inexog_ct)}, {cmd:e(partial_ct)}}numbers of endogenous regressors, excluded instruments, included exogenous regressors and partialled-out terms{p_end}
{synopt:{cmd:e(endog_chi2)}}regression-based Wu-Hausman endogeneity test under iid errors: the Wald statistic of the first-stage residuals added to the (weighted) model, {cmd:e(endog_df)} times {cmd:e(endog_f)}{p_end}
{synopt:{cmd:e(endog_f)}}its F form, the F of {cmd:regress} {it:y X v}{cmd:; test} {it:v} for the first-stage residuals {it:v}{p_end}
{synopt:{cmd:e(endog_df)}}degrees of freedom for endogeneity test{p_end}
{synopt:{cmd:e(endog_p)}}p-value for endogeneity test{p_end}

{p2col 5 20 24 2: Optional diagnostic test scalars}{p_end}
{synopt:{cmd:e(cstat)}}C-statistic for instrument orthogonality (if orthog() specified){p_end}
{synopt:{cmd:e(cstat_df)}}degrees of freedom for C-statistic{p_end}
{synopt:{cmd:e(cstat_p)}}p-value for C-statistic{p_end}
{synopt:{cmd:e(endogtest)}}endogeneity test for subset (if endogtest() specified){p_end}
{synopt:{cmd:e(endogtest_df)}}degrees of freedom for subset endogeneity test{p_end}
{synopt:{cmd:e(endogtest_p)}}p-value for subset endogeneity test{p_end}
{synopt:{cmd:e(redund)}}instrument redundancy test statistic (if redundant() specified){p_end}
{synopt:{cmd:e(redund_df)}}degrees of freedom for redundancy test{p_end}
{synopt:{cmd:e(redund_p)}}p-value for redundancy test{p_end}
{synopt:{cmd:e(cstatp)}, {cmd:e(cstatdf)}}the C statistic's p-value and dof under {cmd:ivreg2}'s names (when it is positive){p_end}
{synopt:{cmd:e(estat)}, {cmd:e(estatp)}, {cmd:e(estatdf)}}the endogeneity test under {cmd:ivreg2}'s names{p_end}
{synopt:{cmd:e(redstat)}, {cmd:e(redp)}, {cmd:e(reddf)}}the redundancy test under {cmd:ivreg2}'s names{p_end}

{p2col 5 20 24 2: LIML/Fuller scalars}{p_end}
{synopt:{cmd:e(lambda)}}LIML root before any Fuller correction. Missing with {opt liml} and positive {opt kclass()}{p_end}
{synopt:{cmd:e(fuller)}}alpha when the Fuller correction is applied{p_end}
{synopt:{cmd:e(kclass)}}k used in estimation for LIML, Fuller or a specified positive {opt kclass()}{p_end}

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:civreghdfe}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(depvar)}}dependent variable{p_end}
{synopt:{cmd:e(endogvars)}}endogenous variables{p_end}
{synopt:{cmd:e(exogvars)}}exogenous variables{p_end}
{synopt:{cmd:e(instruments)}}excluded instruments{p_end}
{synopt:{cmd:e(instd)}, {cmd:e(inexog)}, {cmd:e(exexog)}, {cmd:e(insts)}}instrumented, included exogenous, excluded and all instruments (expanded terms with base levels), as {cmd:ivreg2} names them{p_end}
{synopt:{cmd:e(instd0)}, {cmd:e(inexog0)}, {cmd:e(exexog0)}, {cmd:e(insts0)}, {cmd:e(depvar0)}}{cmd:ivreg2}'s lists after duplicates and reclassification, with base levels and omitted terms, without partialled-out terms{p_end}
{synopt:{cmd:e(instd1)}, {cmd:e(inexog1)}, {cmd:e(exexog1)}, {cmd:e(insts1)}, {cmd:e(depvar1)}, {cmd:e(partial1)}}the same without base levels and omitted terms{p_end}
{synopt:{cmd:e(partial)}}partialled-out terms (without {cmd:_cons}){p_end}
{synopt:{cmd:e(clist)}, {cmd:e(elist)}, {cmd:e(redlist)}}instruments tested by {opt orthog()}, regressors by {opt endogtest()}, instruments by {opt redundant()}{p_end}
{synopt:{cmd:e(absvars)}, {cmd:e(title2)}, {cmd:e(dofmethod)}}{cmd:reghdfe}'s absorbed terms as typed, title and dof adjustments (with {opt absorb()}){p_end}
{synopt:{cmd:e(subtitle)}, {cmd:e(hacsubtitleB)}, {cmd:e(hacsubtitleV)}, {cmd:e(hacsubtitleV2)}}{cmd:ivreg2}'s subtitles{p_end}
{synopt:{cmd:e(partialsmall)}}{cmd:small} unless {opt nopartialsmall}{p_end}
{synopt:{cmd:e(small)}}{cmd:small} if small-sample statistics are reported ({opt small} or {opt absorb()}){p_end}
{synopt:{cmd:e(absorb)}}absorbed fixed effects{p_end}
{synopt:{cmd:e(extended_absvars)}}absorbed intercepts and slopes, as reghdfe names them{p_end}
{synopt:{cmd:e(resid)}}variable holding the saved residuals (with {opt residuals()} or {opt residuals2}); {cmd:predict} reads it{p_end}
{synopt:{cmd:e(savefe)}}variables holding the saved fixed effects (with {opt savefe} or {it:newvar}{cmd:=}){p_end}
{synopt:{cmd:e(dups)}, {cmd:e(collin)}, {cmd:e(ecollin)}}duplicate terms, terms dropped as collinear, endogenous regressors reclassified as exogenous{p_end}
{synopt:{cmd:e(title)}}{cmd:ivreg2}'s title (or {opt title()}): IV (2SLS) estimation, LIML estimation, ...{p_end}
{synopt:{cmd:e(model)}}estimator, as {cmd:ivreg2}: iv, ols (no endogenous regressors), liml (also Fuller's), kclass, gmm2s, cue (also {opt b0()}), or gmmw ({opt wmatrix()} GMM){p_end}
{synopt:{cmd:e(vcetype)}}{cmd:Robust} with a robust, clustered or Driscoll-Kraay VCE or {cmd:pweight}s, {cmd:Conley} with {cmd:vce(conley)}, {cmd:Bootstrap} with {cmd:vce(bootstrap)} ({cmd:Bstrap *} with its {opt mse}, and then {cmd:e(mse)} is {cmd:mse}), otherwise empty. {cmd:e(vce)} tells one-way from two-way clusters{p_end}
{synopt:{cmd:e(vce)}}{cmd:ivreg2}'s VCE description: robust, cluster or two-way cluster, hac or ac with the kernel and bandwidth, psd0 or psda (empty for the homoskedastic VCE); {cmd:conley} with {cmd:vce(conley)}{p_end}
{synopt:{cmd:e(title4)}}{cmd:and spatial correlation (Conley)} or {cmd:and spatial and serial correlation (Conley)} (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(conley_lat)}, {cmd:e(conley_lon)}}coordinate variables (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(conley_time)}, {cmd:e(conley_panel)}}time and panel variables used, if any (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(conley_kernel)}, {cmd:e(conley_method)}}{cmd:uniform} or {cmd:bartlett}; {cmd:hsiang} or {cmd:acreg} (if {cmd:vce(conley)}){p_end}
{synopt:{cmd:e(vce)}, {cmd:e(prefix)}, {cmd:e(rngstate)}, {cmd:e(draws)}, {cmd:e(cluster_bs)}, {cmd:e(strata_bs)}}{cmd:bootstrap} and the bootstrap's settings, as Stata's {cmd:vce(bootstrap)} posts them (with {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(fevce)}, {cmd:e(fe_se)}, {cmd:e(fe_nrep)}, {cmd:e(fe_lb)}, {cmd:e(fe_ub)}, {cmd:e(fe_dse)}, {cmd:e(fe_rngstate)}, {cmd:e(fe_draws)}, {cmd:e(fe_cluster_bs)}, {cmd:e(fe_strata_bs)}}as {helpb creghdfe} (with {cmd:fevce(bootstrap)}){p_end}
{synopt:{cmd:e(wb_method)}}{cmd:wre}, or {cmd:wue} with {opt nonull} (with {cmd:wildbootstrap}){p_end}
{synopt:{cmd:e(wb_weighttype)}, {cmd:e(wb_ptype)}, {cmd:e(wb_coefs)}, {cmd:e(wb_bootclust)}, {cmd:e(wb_fe_path)}, {cmd:e(wb_rngstate)}}as {helpb creghdfe} (with {cmd:wildbootstrap}){p_end}
{synopt:{cmd:e(clustvar)}}cluster variable (if clustered); contains both variable names for two-way clustering{p_end}
{synopt:{cmd:e(clustvar1)}}first cluster variable (if two-way clustered){p_end}
{synopt:{cmd:e(clustvar2)}}second cluster variable (if two-way clustered){p_end}
{synopt:{cmd:e(kernel)}}kernel of a kernel-based VCE: Bartlett, Parzen, Quadratic Spectral, Truncated, Tukey-Hanning, Tukey-Hamming, Danielle or Tent{p_end}
{synopt:{cmd:e(bwchoice)}}the bandwidth choice of {cmd:bw(auto)}{p_end}
{synopt:{cmd:e(firsteqs)}, {cmd:e(rfeq)}, {cmd:e(sfirsteq)}}names of the equations stored by {opt savefirst}, {opt saverf} and {opt savesfirst}{p_end}
{synopt:{cmd:e(tvar)}}tsset time variable (kernel-based VCE){p_end}
{synopt:{cmd:e(ivar)}}tsset panel variable (kernel-based VCE with panel data){p_end}
{synopt:{cmd:e(wtype)}, {cmd:e(wexp)}}weight type and original expression (if weighted){p_end}
{synopt:{cmd:e(rank_omitted_x)}, {cmd:e(rank_omitted_z)}}regressors and excluded instruments dropped by the numerical rank checks{p_end}
{synopt:{cmd:e(transform)}, {cmd:e(acceleration)}}transform and acceleration for explicitly requested MAP settings{p_end}
{synopt:{cmd:e(predict)}}program used to implement {cmd:predict}{p_end}
{synopt:{cmd:e(marginsok)}}predictions allowed by {cmd:margins}{p_end}
{synopt:{cmd:e(marginsnotok)}}predictions disallowed by {cmd:margins} (with endogenous regressors){p_end}

{p2col 5 20 24 2: DOF adjustment scalars (if specified)}{p_end}
{synopt:{cmd:e(dofminus)}}user-specified DOF adjustment (0 by default, as in {cmd:ivreg2}){p_end}
{synopt:{cmd:e(sdofminus_opt)}}user-specified small-sample DOF adjustment (if {cmd:sdofminus()} specified){p_end}

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Matrices}{p_end}
{synopt:{cmd:e(b)}}coefficient vector{p_end}
{synopt:{cmd:e(V)}}variance-covariance matrix of the estimators (the bootstrap's with {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(V_modelbased)}}the base VCE's covariance (with {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(b_bs)}, {cmd:e(reps)}, {cmd:e(bias)}, {cmd:e(se)}, {cmd:e(z0)}, {cmd:e(ci_normal)}, {cmd:e(ci_percentile)}, {cmd:e(ci_bc)}, {cmd:e(boot_status)}}as {helpb creghdfe} (with {cmd:vce(bootstrap)}){p_end}
{synopt:{cmd:e(fe_bs_table)}}as {helpb creghdfe}, one row per saved effect (with {cmd:fevce(bootstrap)}){p_end}
{synopt:{cmd:e(wb_t)}, {cmd:e(wb_p)}, {cmd:e(wb_ci)}, {cmd:e(wb_cistatus)}}as {helpb creghdfe} (with {cmd:wildbootstrap}){p_end}
{synopt:{cmd:e(S)}, {cmd:e(W)}}{cmd:ivreg2}'s covariance of the orthogonality conditions and GMM weighting matrix (no {cmd:e(W)} for LIML and k-class), over the instruments kept: excluded, then included, then {cmd:_cons}{p_end}
{synopt:{cmd:e(ccev)}, {cmd:e(cdev)}}squared canonical correlations and Cragg-Donald eigenvalues. Omitted with {opt noid} or {opt b0()}{p_end}
{synopt:{cmd:e(dof_table)}}{cmd:reghdfe}'s absorbed degrees of freedom: categories, redundant, coefficients, inexact and nested indicators (with {opt absorb()}){p_end}
{synopt:{cmd:e(first)}}one column per retained endogenous regressor with {opt first}, {opt ffirst}, {opt sfirst}, {opt savefirst} or {opt savesfirst}. Rows include rmse, Shea partial R2 (sheapr2), partial R2 (pr2), F, df, df_r, pvalue, Sanderson-Windmeijer (SWF, SWFdf1, SWFdf2, SWFp, SWchi2, SWchi2p, SWr2) and Angrist-Pischke (APF ... APr2) statistics{p_end}

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Functions}{p_end}
{synopt:{cmd:e(sample)}}marks estimation sample{p_end}


{marker diagnostic_tests}{...}
{title:Diagnostic Tests}

{pstd}
For IV fits the footer reports identification and overidentification tests.
{opt nofooter} hides the footer. {opt noid} and {opt b0()} omit the
identification tests and the corresponding stored results listed under
{help civreghdfe##options:Options}.

{dlgtab:Underidentification Test}

{pstd}
The null is that the excluded instruments have insufficient rank to identify
all endogenous coefficients conditional on the included controls. The test uses the
Anderson canonical correlations LM statistic for unadjusted standard errors,
or the Kleibergen-Paap rk LM statistic (for any number of endogenous regressors)
for robust, cluster, two-way, AC/HAC and Driscoll-Kraay standard errors, computed
as {cmd:ranktest} does. Rejection provides evidence of identification.
It does not establish that the instruments are strong or exogenous.

{dlgtab:Weak Identification Test}

{pstd}
The Cragg-Donald Wald F (or Kleibergen-Paap rk Wald F for robust,
cluster and kernel VCEs) measures instrument strength. The output displays
Stock-Yogo critical values for the Cragg-Donald statistic, read from the library
installed with {cmd:ivreg2} or {cmd:ivreghdfe}. Without either, it has only the
maximal IV size values for 2SLS with one endogenous regressor and one to three
excluded instruments, or two endogenous regressors and three. The critical values assume independent, homoskedastic errors and do not provide
critical values for the robust Kleibergen-Paap statistic.

{dlgtab:Overidentification Test}

{pstd}
In an overidentified model the Sargan or Hansen J test examines the joint
restrictions that the instruments are orthogonal to the structural error.
It uses the moment covariance S for the chosen VCE. For an inefficient
estimator the command reports the J statistic of efficient GMM with that S,
as in {cmd:ivreg2}. With {opt b0()}, {cmd:e(j)} instead evaluates the
objective at the supplied coefficients, even under exact identification.

{pstd}
When S is not of full rank (Stata's {cmd:invsym()} rank; typically too few clusters),
the J, C and endogeneity statistics are not reported (missing), as in {cmd:ivreg2},
and {opt gmm2s} and {opt cue} exit with error 506 because the optimal weighting
matrix is not unique.


{marker methods_and_formulas}{...}
{title:Methods and Formulas}

{pstd}
{cmd:civreghdfe} implements IV estimation with the following steps:

{phang2}1. Absorb fixed effects from all variables (y, endogenous X, exogenous X, instruments Z).
A single effect is removed in one step, by its level means. With two to eight
categorical effects and no slopes, the command solves for the effects' coefficients:
by factorization when they have few levels, otherwise iteratively to {opt tolerance()}.
Slopes, more than eight effects, an iteration limit below 1000 and explicit MAP options
select alternating projections, by default symmetric Kaczmarz sweeps with
conjugate-gradient acceleration.
As in {cmd:ivreghdfe}, which partials the fixed effects out before it estimates,
the ranks are those of Stata's {cmd:invsym()} of the partialled (weighted)
cross-products: a regressor or instrument is dropped when the fixed effects absorb it
(its partialled sum of squares is rounding noise, at most 1e-20 times its sum of
squares) or when {cmd:invsym()} zeroes it; a regressor with little within variation
is kept. A dropped column does not count in K or the degrees of freedom; an absorbed
exogenous regressor or excluded instrument still counts among the instruments of the
Cragg-Donald and Kleibergen-Paap Wald F statistics and the identification dof, as
{cmd:ivreghdfe} counts its variable lists. An absorbed endogenous regressor has no
first-stage variation, so the identification statistics are 0. The footer reports the
instruments dropped this way.{p_end}

{phang2}2. Partial out any specified controls after absorption. For weighted
fits, use the estimation weights in both projections and multiply each
remaining row by the square root of its weight. Let X contain the retained
regressors, A the included exogenous regressors (including any retained
constant), and Z the columns of A and the excluded instruments.{p_end}

{pmore}2SLS uses beta = (X'P_Z X)^(-1) X'P_Z y, where
P_Z = Z(Z'Z)^(-1)Z'.{p_end}

{pmore}LIML uses Y = [y, endogenous regressors]. Let M_A and M_Z project
off A and Z, respectively, with M_A = I when A is empty. Set k = lambda,
the smallest root of{p_end}

{p 12 12 2}{cmd:det(Y' M_A Y - lambda Y' M_Z Y) = 0}.{p_end}

{pmore}For exact identification, lambda = 1.{p_end}

{pmore}Fuller's estimator uses k = lambda - alpha/(N_eff - L), also
under exact identification. L = {cmd:e(rankzz)} counts the retained columns
of Z. N_eff counts retained observations for unweighted fits, {cmd:aweight}s
and {cmd:pweight}s. For {cmd:fweight}s and {cmd:iweight}s it is the sum of
the retained weights. For {cmd:iweight}s this sum keeps its fractional part,
even though {cmd:e(N)} rounds down. An alpha above N_eff - L gives error 198.{p_end}

{pmore}Two-step GMM uses W = S^(-1), where S estimates the covariance
of the moment conditions from the first-step residuals. CUE evaluates S
at each candidate coefficient vector.{p_end}

{phang2}3. Compute residuals using the regressors rather than their
instrument-fitted values, after removing any absorbed fixed effects.{p_end}

{phang2}4. Compute VCE using the appropriate sandwich estimator for the chosen method.{p_end}

{dlgtab:First-stage F tests}

{pstd}
For each retained endogenous regressor, the F test asks whether the retained
excluded instruments have jointly zero coefficients conditional on A. Let
RSS_A and RSS_Z be the residual sums of squares from regressing that variable
on A and Z, using the same sample, weights and transformations. The partial
R-squared is pr2 = 1 - RSS_Z/RSS_A. With the usual independent,
homoskedastic covariance, the test reduces to

{p 12 12 2}{cmd:F = (pr2 / (1 - pr2)) * (df_r / df)}.{p_end}

{pstd}
Robust, clustered and kernel fits use an adjusted Wald test based on the
first-stage covariance. The partial R-squared alone cannot reproduce it.
Conley uses the robust test. The pairs bootstrap uses the robust test or
the cluster-robust test when resampling clusters.

{pstd}
Read {cmd:df} and {cmd:df_r} from {cmd:e(first)}. The numerator counts
retained excluded instruments. With clustering the denominator is G - 1,
using the smaller cluster count for two-way clustering and the number of
time periods for Driscoll-Kraay. The structural equation's {cmd:e(df_r)}
can differ or be absent.


{marker references}{...}
{title:References}

{phang}
Anderson, T. W. and H. Rubin. 1949. Estimation of the parameters of a single
equation in a complete system of stochastic equations. {it:Annals of Mathematical Statistics} 20: 46-63.

{phang}
Cameron, A. C., J. B. Gelbach, and D. L. Miller. 2011. Robust inference with
multiway clustering. {it:Journal of Business & Economic Statistics} 29: 238-249.

{phang}
Colella, F., R. Lalive, S. O. Sakalli, and M. Thoenig. 2019. Inference with
arbitrary clustering. IZA Discussion Paper 12584.

{phang}
Conley, T. G. 1999. GMM estimation with cross sectional dependence.
{it:Journal of Econometrics} 92: 1-45.

{phang}
Cragg, J. G. and S. G. Donald. 1993. Testing identifiability and specification
in instrumental variable models. {it:Econometric Theory} 9: 222-240.

{phang}
Davidson, R., and J. G. MacKinnon. 2010. Wild bootstrap tests for IV regression.
{it:Journal of Business & Economic Statistics} 28: 128-144.

{phang}
Driscoll, J. C. and A. C. Kraay. 1998. Consistent covariance matrix estimation with
spatially dependent panel data. {it:Review of Economics and Statistics} 80: 549-560.

{phang}
Fuller, W. A. 1977. Some properties of a modification of the limited information
estimator. {it:Econometrica} 45: 939-953.

{phang}
Hansen, L. P. 1982. Large sample properties of generalized method of moments
estimators. {it:Econometrica} 50: 1029-1054.

{phang}
Hsiang, S. M. 2010. Temperatures and cyclones strongly associated with economic
production in the Caribbean and Central America.
{it:Proceedings of the National Academy of Sciences} 107: 15367-15372.

{phang}
Kiefer, N. M. 1980. Estimation of fixed effect models for time series of cross-sections
with arbitrary intertemporal covariance. {it:Journal of Econometrics} 14: 195-202.

{phang}
Kleibergen, F. and R. Paap. 2006. Generalized reduced rank tests using the
singular value decomposition. {it:Journal of Econometrics} 133: 97-126.

{phang}
Newey, W. K. and K. D. West. 1987. A simple, positive semi-definite, heteroskedasticity
and autocorrelation consistent covariance matrix. {it:Econometrica} 55: 703-708.

{phang}
Newey, W. K. and K. D. West. 1994. Automatic lag selection in covariance matrix
estimation. {it:Review of Economic Studies} 61: 631-653.

{phang}
Sanderson, E. and F. Windmeijer. 2016. A weak instrument F-test in linear IV models
with multiple endogenous variables. {it:Journal of Econometrics} 190: 212-221.

{phang}
Stock, J. H. and J. H. Wright. 2000. GMM with weak identification.
{it:Econometrica} 68: 1055-1096.

{phang}
Stock, J. H. and M. Yogo. 2005. Testing for weak instruments in linear IV regression.
In {it:Identification and Inference for Econometric Models: Essays in Honor of Thomas Rothenberg},
ed. D. W. K. Andrews and J. H. Stock, 80-108. Cambridge: Cambridge University Press.


{title:Author}

{pstd}
Michael Droste{break}
{browse "https://github.com/mdroste/stata-ctools":github.com/mdroste/stata-ctools}


{* ctools-attribution:begin (generated by scripts/sync_attribution.py; edit config/attribution.json)}{...}
{marker acknowledgments}{...}
{title:Acknowledgments}

{pstd}
{cmd:civreghdfe} reimplements {cmd:ivreghdfe}, written by Sergio Correia.
{cmd:ivreghdfe} combines {cmd:ivreg2}, written by Christopher F Baum, Mark E
Schaffer, and Steven Stillman, with the {cmd:absorb()} option of
{cmd:reghdfe}. The {cmd:vce(bootstrap)}, {cmd:fevce(bootstrap)}, and
{cmd:wildbootstrap()} options are additions in ctools.

{pstd}
{cmd:civreghdfe} is pinned to these versions:

{p2colset 9 27 29 2}{...}
{p2col:Command}{cmd:ivreghdfe}{p_end}
{p2col:Authors}Sergio Correia{p_end}
{p2col:Version}1.1.4{p_end}
{p2col:Date}November 29, 2025{p_end}
{p2col:Header line}{cmd:*! ivreghdfe 1.1.4  29nov2025 (bugfix for github issue #61)}{p_end}
{p2col:Source}SSC ({cmd:ssc install ivreghdfe}), distributed January 11, 2026.
Developed at
{browse "https://github.com/sergiocorreia/ivreghdfe":github.com/sergiocorreia/ivreghdfe},
which may have a newer development version.{p_end}
{p2col:Latest version?}Yes, as of November 25, 2026.{p_end}
{p2colreset}{...}

{p2colset 9 27 29 2}{...}
{p2col:Command}{cmd:ivreg2}{p_end}
{p2col:Authors}Christopher F Baum, Mark E Schaffer, and Steven Stillman{p_end}
{p2col:Version}4.1.12{p_end}
{p2col:Date}August 14, 2024{p_end}
{p2col:Header line}{cmd:*! ivreg2 4.1.12  14aug2024}{p_end}
{p2col:Source}SSC ({cmd:ssc install ivreg2}), distributed August 14,
2024.{p_end}
{p2col:Latest version?}Yes, as of November 25, 2026.{p_end}
{p2colreset}{...}

{pstd}
Use {cmd:which} to check the installed versions of the original ado-files.
{help ctools##acknowledgments:help ctools} lists the reference versions for
the package.

{pstd}
Please report bugs and questions about {cmd:civreghdfe} at
{browse "https://github.com/mdroste/stata-ctools/issues":github.com/mdroste/stata-ctools/issues}.
The authors of {cmd:ivreghdfe} and {cmd:ivreg2} do not maintain
{cmd:civreghdfe}. Undocumented differences between {cmd:civreghdfe} and the
original commands are bugs in {cmd:civreghdfe}.

{pstd}
{cmd:ivreghdfe} 1.1.4 is built on {cmd:ivreg2} 4.1.11 (November 22, 2019),
according to its header.

{pstd}
Tests also used these packages: {cmd:reghdfe} 6.13.1 (January 10, 2026) by
Sergio Correia and Noah Constantine; {cmd:ranktest} 2.0.04 (September 21,
2020) by Frank Kleibergen, Mark E Schaffer, and Frank Windmeijer;
{cmd:boottest} 4.5.5 (October 24, 2026) by David Roodman; {cmd:acreg} December
2020 (December 20, 2020) by Fabrizio Colella, Rafael Lalive, Seyhun Orcan
Sakalli, and Mathias Thoenig.

{pstd}
If you use {cmd:civreghdfe} in published work, please cite the original
command:

{phang2}Correia, S. 2018. IVREGHDFE: Stata module for extended instrumental
variable regressions with multiple levels of fixed effects. Statistical
Software Components S458530, Boston College Department of Economics. Revised
January 11, 2026.{p_end}

{phang2}Correia, S. 2014. REGHDFE: Stata module to perform linear or
instrumental-variable regression absorbing any number of high-dimensional
fixed effects. Statistical Software Components S457874, Boston College
Department of Economics. Revised January 11, 2026.{p_end}

{phang2}Baum, C. F., M. E. Schaffer, and S. Stillman. 2002. IVREG2: Stata
module for extended instrumental variables/2SLS and GMM estimation.
Statistical Software Components S425401, Boston College Department of
Economics. Revised August 14, 2024.{p_end}

{phang2}Baum, C. F., M. E. Schaffer, and S. Stillman. 2003. Instrumental
variables and GMM: Estimation and testing. {it:Stata Journal} 3(1):
1-31.{p_end}

{phang2}Baum, C. F., M. E. Schaffer, and S. Stillman. 2007. Enhanced routines
for instrumental variables/generalized method of moments estimation and
testing. {it:Stata Journal} 7(4): 465-506.{p_end}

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
Online: {browse "https://github.com/sergiocorreia/ivreghdfe":ivreghdfe} (if installed),
{browse "https://github.com/sergiocorreia/reghdfe":reghdfe} (if installed),
{help ivreg2} (if installed), {help creghdfe}
{p_end}
