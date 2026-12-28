"""Executable differential cases: options are exercised on three data families.

Reference-only translations are explicit (e.g. qreg's nested VCE syntax).
Tuning options must preserve reference results; they are not acceptance smoke tests.
"""

import hashlib
import json
import os
import platform
import re
import tempfile
from pathlib import Path

from tests import ROOT
from tests.harness.stata import candidate_path, launch_driver, setup_paths

CASES = []


# Only these computed outputs can use the established relative tolerance.
# Unmentioned variables (including IDs, counts and untouched inputs) are exact.
COMPUTED_OUTPUTS = {
    "ccollapse": "y x med_x total",
    "cdestring": "out number",
    "cfuzzyjoin": "out sim similscore score",
    "cgenerate": "v",
    "cgeonear": "d km_to_* mi_to_* miles_to_*",
    "chdfe": "out_y out_x",
    "cinterpolate": "out",
    "crangestat": "y_mean y_sum y_sd y_variance y_median y_skewness y_kurtosis",
    "creplace": "y",
    "cstatsby": "_b_* _se_* _eq2_stat_2 mean Var sd r2 kurtosis skewness",
}


def case(command, name, options, reference, candidate, oracle="data", **kwargs):
    if oracle == "data":
        if command == "cegen" and re.search(
            r"= (mean|sd|total|rowtotal|pctile|rowpctile|std|pc|ma)\(", candidate
        ):
            kwargs["approximate"] = "out"
        elif command in COMPUTED_OUTPUTS:
            kwargs["approximate"] = COMPUTED_OUTPUTS[command]
    CASES.append(
        dict(
            command=command,
            name=name,
            options=options.split(),
            reference=reference,
            candidate=candidate,
            oracle=oracle,
            **kwargs,
        )
    )


def estimate(command, ref, lhs, options, reference_options=None, names=None, **kwargs):
    for i, opt in enumerate(options):
        ropt = reference_options[i] if reference_options is not None else opt
        case(
            command,
            f'{command}: {opt or "default"}',
            (names or [""] * len(options))[i],
            f"{ref} {lhs}, {ropt}",
            f"{command} {lhs}, {opt}",
            "estimate",
            **kwargs,
        )


for alg in ["auto", "lsd", "msd", "timsort", "sample", "counting", "merge", "ips4o"]:
    for tuning in ["", "stream(2)", "nostream", "nosortedby"]:
        case(
            "csort",
            f"sort {alg} {tuning}",
            "algorithm threads verbose " + tuning.split("(")[0],
            "sort g s, stable",
            f"csort g s, algorithm({alg}) {tuning} threads(2) verbose",
        )
for qualifier in ["", "if id<451", "in 20/480"]:
    for opt in ["", "noextend"]:
        case(
            "cencode",
            f"encode {qualifier} {opt}",
            "generate label noextend threads verbose",
            f"encode s {qualifier}, gen(out) label(encoded) {opt}",
            f"cencode s {qualifier}, gen(out) label(encoded) {opt} threads(2) verbose",
            setup="encode s, gen(__labelseed) label(encoded)",
        )
    for opt in ["", "maxlength(3)"]:
        case(
            "cdecode",
            f"decode {qualifier} {opt}",
            "generate maxlength threads verbose",
            f"decode group {qualifier}, gen(out) {opt}",
            f"cdecode group {qualifier}, gen(out) {opt} threads(2) verbose",
        )
    for opt in ["", "float", "force", "ignore(x) force", "percent force", "dpcomma force"]:
        case(
            "cdestring",
            f"destring {qualifier} {opt}",
            "generate float force ignore percent dpcomma threads verbose",
            f"coverage_destring_reference number {qualifier}, gen(out) {opt}",
            f"cdestring number {qualifier}, gen(out) {opt} threads(2) verbose",
        )
    for opt in ["", "epolate", "by(group)", "by(group) epolate"]:
        case(
            "cinterpolate",
            f"interpolation {qualifier} {opt}",
            "generate epolate by threads verbose",
            f"ipolate y time {qualifier}, gen(out) {opt}",
            f"cinterpolate y time {qualifier}, gen(out) {opt} threads(2) verbose",
            sortby="id",
        )
    for opt in [
        'parse(",")',
        'parse(",") notrim',
        'parse(",") limit(2)',
        'parse(",") destring force float',
        'parse(",") destring force percent',
        'parse(",") destring ignore("%x")',
    ]:
        case(
            "csplit",
            f"split {qualifier} {opt}",
            "generate parse notrim limit destring force float percent ignore threads verbose",
            f"split tokens {qualifier}, gen(out) {opt}",
            f"csplit tokens {qualifier}, gen(out) {opt} threads(2) verbose",
        )
    for opt in [
        "cuts(5 95) suffix(_w)",
        "cuts(1 99) trim suffix(_w)",
        "cuts(5 95) by(group) suffix(_w)",
        "cuts(5 95) replace",
    ]:
        case(
            "cwinsor",
            f"winsor {qualifier} {opt}",
            "cuts suffix trim by replace threads verbose",
            f"winsor2 y {qualifier}, {opt}",
            f"cwinsor y {qualifier}, {opt} threads(2) verbose",
        )
for opt in ["p(5) q(95) prefix(w_)", "p(5) q(95) trim prefix(w_)"]:
    case(
        "cwinsor",
        "winsor aliases " + opt,
        "p q prefix",
        "winsor2 y, cuts(5 95) suffix(_w)" + (" trim" if "trim" in opt else ""),
        "cwinsor y, " + opt,
        ref_after="rename y_w w_y",
    )

# Full VCE comparison for every density kernel and bandwidth. These are native
# qreg options inside vce(), not unsupported methods to omit from comparison.
for den in [
    "fitted",
    "residual",
    "kernel",
    "kernel(epanechnikov)",
    "kernel(epan2)",
    "kernel(biweight)",
    "kernel(cosine)",
    "kernel(gaussian)",
    "kernel(parzen)",
    "kernel(rectangle)",
    "kernel(triangle)",
]:
    for bw in ["hsheather", "bofinger", "chamberlain"]:
        case(
            "cqreg",
            f"qreg {den} {bw}",
            "denmethod bwmethod vce quantile",
            f"qreg y x z, quantile(.4) vce(iid, {den} {bw})",
            f"cqreg y x z, quantile(.4) denmethod({den}) bwmethod({bw})",
            "estimate",
            predict="xb stdp",
            scalars="df_r q sum_adev sum_rdev q_v f_r",
        )
estimate(
    "cqreg",
    "qreg",
    "y x z",
    [
        "quantile(.2)",
        "quantile(.8) vce(robust)",
        "nopreprocess(1) threads(2) verbose tolerance(1e-12) maxiter(500)",
        "level(90) nolog",
        "quantile(.6) vce(robust) level(80) log",
    ],
    ["quantile(.2)", "quantile(.8) vce(robust)", "", "level(90) nolog", "quantile(.6) vce(robust) level(80) log"],
    [
        "quantile",
        "quantile vce",
        "nopreprocess threads verbose tolerance maxiter",
        "level nolog",
        "quantile vce level log",
    ],
    predict="xb stdp",
)

# cregress against regress; absorb() against areg. vce(hc2 g, dfadjust) runs
# regress itself (the same call on both sides).
cregress_opts = [
    "",
    "vce(robust)",
    "robust",
    "cluster(g)",
    "hc2",
    "hc3",
    "noconstant",
    "noconstant tsscons",
    "hascons",
    "level(90) beta",
    "eform(exp) depname(yy)",
    "mse1",
    "noheader notable plus",
    "threads(2) verbose",
    "compat(regress)",
    "vce(hc2 g, dfadjust) dfci",
    "vce(hc2 g, dfadjust) dfpvalues",
    "vce(cluster g h) clustertable",
    "vce(cluster g h) dfci",
    "vce(cluster g h) dfpvalues",
]
estimate(
    "cregress",
    "regress",
    "y x z",
    cregress_opts,
    [o.replace("threads(2) verbose", "").replace("compat(regress)", "") for o in cregress_opts],
    [
        "",
        "vce",
        "robust",
        "cluster",
        "hc2",
        "hc3",
        "noconstant",
        "noconstant tsscons",
        "hascons",
        "level beta",
        "eform depname",
        "mse1",
        "noheader notable plus",
        "threads verbose",
        "compat",
        "vce dfci",
        "vce dfpvalues",
        "vce clustertable",
        "vce dfci",
        "vce dfpvalues",
    ],
    predict="xb stdp",
    scalars="df_m df_r F r2 r2_a rmse mss rss ll ll_0 rank",
)
# regress's influence statistics are defined after an OLS fit only
estimate(
    "cregress",
    "regress",
    "y x z",
    ["", "noconstant"],
    names=["", "noconstant"],
    predict="xb residuals stdp hat leverage cooksd rstandard rstudent stdf stdr dfits welsch "
    "covratio scores",
)
for weight in ["aw=w", "fw=fw", "pw=w", "iw=w"]:
    estimate(
        "cregress",
        "regress",
        f"y x z i.g [{weight}]",
        ["vce(robust)", "vce(cluster h)"],
        names=["vce", "vce"],
        scalars="df_m df_r F r2 rmse rss rank",
    )
for vce in ["", "vce(robust)", "vce(cluster g) noabsorbtest", "vce(cluster h)", "vce(cluster g h)"]:
    case(
        "cregress",
        f"areg absorb {vce}",
        "absorb " + " ".join(w.split("(")[0] for w in vce.split()),
        f"areg y x z, absorb(g) {vce}",
        f"cregress y x z, absorb(g) {vce}",
        "estimate",
        predict="xb d xbd residuals",
        scalars="df_m df_r F r2 r2_a rmse rss tss df_a rank",
    )

# clogistic against logit and cprobit against probit, on the binary treat.
# The ml options clogistic leaves to logit (difficult, technique()) run logit
# itself (the same call on both sides).
for cmd, ref, extra in [("clogistic", "logit", ["or"]), ("cprobit", "probit", [])]:
    bin_opts = [
        "",
        "vce(robust)",
        "robust",
        "cluster(g)",
        "vce(cluster g)",
        "vce(opg)",
        "vce(oim)",
        "noconstant",
        "offset(z2)",
        "asis",
        "level(90) nolog",
        "nocoef",
        "noheader notable",
        "iterate(2) nowarning",
        "tolerance(1e-4) ltolerance(1e-5)",
        "nrtolerance(1e-8)",
        "nonrtolerance",
        "log",
        "threads(2) verbose",
        f"compat({ref})",
        "difficult",
        "technique(bfgs)",
        "grouped",
    ] + extra
    estimate(
        cmd,
        ref,
        "treat x z",
        bin_opts,
        [o.replace("threads(2) verbose", "").replace(f"compat({ref})", "") for o in bin_opts],
        [
            "",
            "vce",
            "robust",
            "cluster",
            "vce",
            "vce",
            "vce",
            "noconstant",
            "offset",
            "asis",
            "level nolog",
            "nocoef",
            "noheader notable",
            "iterate nowarning",
            "tolerance ltolerance",
            "nrtolerance",
            "nonrtolerance",
            "log",
            "threads verbose",
            "compat",
            "difficult",
            "technique",
            "grouped",
        ]
        + extra,
        predict="pr xb stdp",
        scalars="ll ll_0 chi2 df_m rank ic converged N_cdf N_cds",
    )
    for weight in ["fw=fw", "pw=w", "iw=w"]:
        estimate(
            cmd,
            ref,
            f"treat x z i.g [{weight}]",
            ["", "vce(cluster h)"],
            names=["", "vce"],
            predict="pr xb",
            scalars="ll chi2 df_m rank ic",
        )

olsopts = [
    "absorb(g)",
    "absorb(g h)",
    "absorb(g h) vce(robust)",
    "absorb(g h) vce(cluster g)",
    "absorb(g h) dofadjustments(none)",
    "absorb(g h) tolerance(1e-12) iterate(20000)",
    "absorb(g h) nostandardize",
    "absorb(g h) quad",
    "absorb(g h) threads(2) verbose",
]
olsrefs = [
    o.replace("nostandardize", "").replace("quad", "").replace("threads(2) verbose", "")
    for o in olsopts
]
estimate(
    "creghdfe",
    "reghdfe",
    "y x z",
    olsopts,
    olsrefs,
    [
        "absorb",
        "absorb",
        "vce",
        "vce",
        "dofadjustments",
        "tolerance iterate",
        "nostandardize",
        "quad",
        "threads verbose",
    ],
    predict="xb stdp",
    scalars="df_r df_m r2 rss",
)
for weight in ["aw=w", "fw=fw", "pw=w"]:
    estimate(
        "creghdfe",
        "reghdfe",
        f"y x z [{weight}]",
        ["absorb(g h) vce(robust)"],
        names=["absorb vce"],
        predict="xb",
    )
# reghdfe's syntax: cluster(), noabsorb, noconstant, keepsingletons and the
# header/table/footnote display switches
estimate(
    "creghdfe",
    "reghdfe",
    "y x z",
    [
        "absorb(g h) cluster(g)",
        "noabsorb",
        "absorb(g h) noconstant",
        "absorb(g h) keepsingletons",
        "absorb(g h) noheader notable nofootnote",
    ],
    names=["cluster", "noabsorb", "noconstant", "keepsingletons", "noheader notable nofootnote"],
    scalars="df_r df_m r2 rss",
)
for residual in ["resid", "resid2(saved_resid)", "residuals(saved_resid)"]:
    estimate(
        "creghdfe",
        "reghdfe",
        "y x z",
        [f"absorb(g h) {residual}"],
        ["absorb(g h) residuals(saved_resid)"],
        [residual.split("(")[0]],
        predict="xb residuals d xbd dresiduals",
    )

iv_options = [
    "absorb(g)",
    "absorb(g) robust",
    "absorb(g) cluster(g)",
    "absorb(g) vce(cluster g)",
    "absorb(g) first",
    "absorb(g) ffirst",
    "absorb(g) rf",
    "absorb(g) small",
    "absorb(g) liml",
    "absorb(g) fuller(1)",
    "absorb(g) kclass(1)",
    "absorb(g) gmm2s robust",
    "absorb(g) cue robust",
    "absorb(g) coviv",
    "absorb(g) bw(3) kernel(bartlett)",
    "absorb(g) dkraay(3)",
    "absorb(g) kiefer",
    "absorb(g) nocons",
    "absorb(g) level(90)",
    "absorb(g) noheader nofooter nooutput",
    "absorb(g) title(Coverage) subtitle(Reference) depname(outcome)",
    "absorb(g) noid",
    "absorb(g) orthog(z2)",
    "absorb(g) endogtest(endog)",
    "absorb(g) redundant(z2)",
    "absorb(g) partial(x)",
    "absorb(g) fwl(x)",
    "absorb(g) dofminus(1)",
    "absorb(g) sdofminus(1)",
    "absorb(g) partial(x) nopartialsmall",
    "absorb(g) eform(Effect)",
    "absorb(g) plus noomitted vsquish noemptycells allbaselevels",
    "absorb(g) omitted baselevels",
    "absorb(g) savefirst savefprefix(cov_)",
    "absorb(g) saverf saverfprefix(covrf_)",
    "absorb(g) residuals(saved_resid)",
    "absorb(g) residuals2",
    "absorb(g) tolerance(1e-12) maxiter(2000)",
    "absorb(g) threads(2) verbose",
]
iv_names = [
    "absorb",
    "robust",
    "cluster",
    "vce",
    "first",
    "ffirst",
    "rf",
    "small",
    "liml",
    "fuller",
    "kclass",
    "gmm2s robust",
    "cue robust",
    "coviv",
    "bw kernel",
    "dkraay",
    "kiefer",
    "noconstant",
    "level",
    "noheader nofooter nooutput",
    "title subtitle depname",
    "noid",
    "orthog",
    "endogtest",
    "redundant",
    "partial",
    "fwl",
    "dofminus",
    "sdofminus",
    "nopartialsmall",
    "eform",
    "plus noomitted vsquish noemptycells allbaselevels",
    "omitted baselevels",
    "savefirst savefprefix",
    "saverf saverfprefix",
    "residuals",
    "residuals2",
    "tolerance maxiter",
    "threads verbose",
]
estimate(
    "civreghdfe",
    "ivreghdfe",
    "y x (endog=z z2)",
    iv_options,
    [o.replace("threads(2) verbose", "") for o in iv_options],
    iv_names,
    predict="xb stdp",
)
# ivreghdfe's iterate(), display formats, and robust with cluster()
estimate(
    "civreghdfe",
    "ivreghdfe",
    "y x (endog=z z2)",
    [
        "absorb(g) iterate(2000)",
        "absorb(g) coeflegend",
        "absorb(g) cformat(%9.3f)",
        "absorb(g) robust cluster(g)",
    ],
    names=["iterate", "coeflegend", "cformat", "robust cluster"],
    predict="xb",
)
# ivreg2's b0() and nocollin; reghdfe's dofadjustments() and keepsingletons,
# which ivreghdfe passes on; a real bandwidth
estimate(
    "civreghdfe",
    "ivreghdfe",
    "y x (endog=z z2)",
    [
        "absorb(g) b0(b0_iv)",
        "absorb(g) nocollin",
        "absorb(g h) dofadjustments(pairwise)",
        "absorb(g h) keepsingletons",
    ],
    names=["b0", "nocollin", "dofadjustments", "keepsingletons"],
    predict="xb",
    setup="matrix b0_iv = (1, .5)\nmatrix colnames b0_iv = endog x",
)
estimate(
    "civreghdfe",
    "ivreghdfe",
    "y x (endog=z z2)",
    ["absorb(g) bw(2.5) kernel(bartlett) robust"],
    names=["bw kernel robust"],
    predict="xb",
)
# PPML option interactions already have native comparisons in the advanced suite;
# repeat numerical/display/tuning aliases across independent distributions here.
ppmlopts = [
    "absorb(g h)",
    "absorb(g h) vce(robust)",
    "absorb(g h) cluster(g)",
    "absorb(g h) keepsingletons",
    "noabsorb",
    "absorb(g h) exposure(w)",
    "absorb(g h) offset(z2)",
    "absorb(g h) dofadjustments(none)",
    "absorb(g h) eform irr nolog timeit",
    "absorb(g h) verbose(1) threads(2)",
    "absorb(g h) tolerance(1e-10) iterate(2000) irlstolerance(1e-10) irlsmaxiter(2000)",
    "absorb(g h) septolerance(1e-10) maxiterations(2000) itolerance(1e-10)",
]
ppmlrefs = [
    o.replace("threads(2)", "")
    .replace("irlstolerance(1e-10)", "")
    .replace("irlsmaxiter(2000)", "")
    .replace("septolerance(1e-10)", "")
    .replace("maxiterations(2000)", "maxiter(2000)")
    .replace("iterate(2000)", "maxiter(2000)")
    .replace("itolerance(1e-10)", "itol(1e-10)")
    for o in ppmlopts
]
estimate(
    "cppmlhdfe",
    "ppmlhdfe",
    "count_y x z",
    ppmlopts,
    ppmlrefs,
    [
        "absorb",
        "vce",
        "cluster",
        "keepsingletons",
        "noabsorb",
        "exposure",
        "offset",
        "dofadjustments",
        "eform irr nolog timeit",
        "verbose threads",
        "tolerance iterate irlstolerance irlsmaxiter",
        "septolerance maxiterations itolerance",
    ],
    predict="xb",
    scalars="df_m ll deviance",
)

# Range statistics compare every output variable, including counts/missingness.
for stat in [
    "count",
    "mean",
    "sum",
    "sd",
    "variance",
    "min",
    "max",
    "median",
    "first",
    "last",
    "skewness",
    "kurtosis",
]:
    for opt in [
        "interval(time -2 2)",
        "interval(time -2 2) by(group)",
        "interval(time -2 2) by(group) excludeself",
    ]:
        case(
            "crangestat",
            f"range {stat} {opt}",
            "interval by excludeself threads verbose",
            f"rangestat ({stat}) y, {opt}",
            f"crangestat ({stat}) y, {opt} threads(2) verbose",
        )
for options in [
    "neighbor(1)",
    "neighbor(3) ties",
    "noreplacement",
    "noreplacement descending",
    "caliper(.05) common",
    "radius caliper(.1)",
    *[
        f"kernel kerneltype({k}) bwidth(.15)"
        for k in ["epan", "normal", "biweight", "uniform", "tricube"]
    ],
]:
    case(
        "cpsmatch",
        "matching " + options,
        "outcome pscore neighbor ties noreplacement descending caliper common radius kernel kerneltype bwidth threads verbose",
        f"psmatch2 treat, pscore(ps) outcome(y) {options}",
        f"cpsmatch treat, pscore(ps) outcome(y) {options} threads(2) verbose",
        "matching",
    )
for method in ["logit", "probit"]:
    case(
        "cpsmatch",
        method + " propensity",
        "outcome logit probit",
        "psmatch2 treat x z, outcome(y) " + ("logit" if method == "logit" else ""),
        f"cpsmatch treat x z, outcome(y) {method}",
        "matching",
    )

for qualifier in ["", "if id<451", "in 20/480"]:
    for opt in ["", "by(group)", "by(group) cw", "by(group) fast", "by(group) clabel", "by(group) frame(elsewhere)", "cw"]:
        # sorted by the by() variable, where collapse too sums in the order of the
        # observations; cw admits no string source (collapse marks every observation out)
        clist = "(mean) y x (median) med_x=x (sum) total=z (count) n=y (max) hi"
        if "cw" not in opt:
            clist += " (first) s"
        case(
            "ccollapse",
            f"collapse {qualifier} {opt}",
            "by cw fast clabel frame threads verbose",
            f"collapse {clist} {qualifier}, {opt}",
            f"ccollapse {clist} {qualifier}, {opt} threads(2) verbose",
            setup="sort group id",
        )
# Sampling uses different RNGs; compare stratified counts here, with a separate
# repeated-seed distribution test for randomness, inclusion, and replacement.
for selection in ["", "if id<451", "in 20/480"]:
    for percent in [0, 25, 100]:
        case(
            "csample",
            f"sample {percent} {selection}",
            "by threads verbose",
            f'sample {percent} {selection}, by(group)',
            f"csample {percent} {selection}, by(group) threads(2) verbose",
            "byin_rejection" if selection.startswith("in ") and percent != 100 else "sampling",
            eligible=selection if not selection.startswith("in ") or percent == 100 else "",
        )
    case(
        "csample",
        "sample count " + selection,
        "count by",
        f'sample 25 {selection}, count by(group)',
        f"csample {selection}, count(25) by(group)",
        "byin_rejection" if selection.startswith("in ") else "sampling",
        eligible=selection if not selection.startswith("in ") else "",
    )
    for n in ["", "25"]:
        case(
            "cbsample",
            f"bootstrap {n} {selection}",
            "strata threads verbose",
            f"bsample {n} {selection}, strata(group)",
            f"cbsample {n} {selection}, strata(group) threads(2) verbose",
            "sampling",
            eligible=selection,
        )

merge_setup = """tempfile usingdata
preserve
keep id g s y
rename y using_y
replace id=id+100
sort id
save `usingdata'
restore
sort id"""
for kind in ["1:1", "m:1", "1:m", "m:m", "1:1 _n"]:
    keys = "id" if kind != "1:1 _n" else ""
    for opt in [
        "",
        "keep(match)",
        "keep(master match) generate(status)",
        "nogenerate",
        "keepusing(using_y)",
        "sorted",
        "nolabel nonotes noreport",
        "update",
        "update replace",
        "force",
    ]:
        case(
            "cmerge",
            f"merge {kind} {opt}",
            "keep generate nogenerate keepusing sorted nolabel nonotes noreport update replace force threads verbose",
            f'merge {kind} {keys} using "`usingdata\'", {opt}',
            f'cmerge {kind} {keys} using "`usingdata\'", {opt} threads(2) verbose',
            setup=merge_setup,
            sortby="id",
        )

join_setup = """tempfile usingdata
preserve
keep id time g s y
rename id uid
rename y using_y
keep in 1/100
save `usingdata'
restore
keep in 101/160"""
for by in ["", "by(g)", "by(s)", "by(g s)"]:
    for opt in ["", "keepusing(uid using_y)", "all prefix(u_)", "all suffix(_other)"]:
        case(
            "crangejoin",
            f"rangejoin {by} {opt}",
            "by keepusing all prefix suffix threads verbose",
            f'rangejoin time lo hi using "`usingdata\'", {by} {opt}',
            f'crangejoin time lo hi using "`usingdata\'", {by} {opt} threads(2) verbose',
            setup=join_setup,
        )

# Duplicated keys on both sides, keys only one side has, and two variables
# both datasets hold (y with missing values and conflicts, group with a value
# label) make unmatched(), update, replace and nolabel observable. joinby's
# order within ties depends on the sort seed: coverage_joinby orders both
# results by the master and using observation numbers.
joinby_setup = """tempfile usingdata
preserve
keep id g s y group x
rename id uid
rename x using_x
keep in 1/150
replace y=y+1 if mod(uid,3)==0
replace y=. if mod(uid,4)==0
replace g=g+20 if mod(uid,9)==0
label define using_groups 0 "from using" 1 "using one" 2 "using two"
label values uid using_groups
notes y: using variable note
save `usingdata'
restore
keep in 120/420
replace y=. if mod(id,5)==0
replace g=g+40 if mod(id,11)==0"""
for keys in ["g", "g s"]:
    for unmatched in ["", "unmatched(none)", "unmatched(both)", "unmatched(master)", "unmatched(using)"]:
        for how in ["", "update", "update replace"]:
            case(
                "cjoinby",
                f"joinby {keys} {unmatched} {how}",
                "unmatched update replace threads verbose",
                f'coverage_joinby joinby {keys} using "`usingdata\'", {unmatched} {how}',
                f'coverage_joinby cjoinby {keys} using "`usingdata\'", {unmatched} {how} threads(2) verbose',
                setup=joinby_setup,
            )
    for opt in ["_merge(source)", "nolabel unmatched(both)", "nolabel update _merge(source)"]:
        case(
            "cjoinby",
            f"joinby {keys} {opt}",
            "_merge nolabel",
            f'coverage_joinby joinby {keys} using "`usingdata\'", {opt}',
            f'coverage_joinby cjoinby {keys} using "`usingdata\'", {opt}',
            setup=joinby_setup,
        )

# Base locations at every observation with coordinates (x and z are missing
# in some rows of the third fixture, which leaves those rows without a base
# location), neighbors at every sixth: their identifiers equal the bases',
# which makes ignoreself observable. Wide-form ellipsoid distances can differ
# from geonear's in the last digits (geonear measures some pairs from the
# neighbor), so the ellipsoid is compared in long form.
geonear_setup = """gen double lat = 40 + .75*x
gen double lon = -100 + .75*z
tempfile places
preserve
keep if mod(id,6)==0
keep id lat lon
rename (id lat lon) (pid plat plon)
save `places'
restore"""
for opt in [
    "",
    "nearcount(3)",
    "near(2) ignoreself",
    "wide near(2) genstub(place) miles",
    "radius(6000)",
    "ops(500) report(1) maxbases(10)",
]:
    case(
        "cgeonear",
        f"geonear {opt}",
        "neighbors nearcount ignoreself wide genstub miles radius ops report maxbases threads verbose",
        f'geonear id lat lon using "`places\'", neighbors(pid plat plon) {opt}',
        f'cgeonear id lat lon using "`places\'", neighbors(pid plat plon) {opt} threads(2) verbose',
        setup=geonear_setup,
        sortby="id",
    )
for opt in [
    "long",
    "long within(40) near(0)",
    "long within(30) near(2) limit(3)",
    "long within(30) ignoreself miles",
    "long near(3) ellipsoid",
    "long within(20) a(6377397.155) f(299.1528128)",
]:
    case(
        "cgeonear",
        f"geonear {opt}",
        "long within nearcount limit ignoreself miles ellipsoid a f threads",
        f'geonear id lat lon using "`places\'", n(pid plat plon) {opt}',
        f'cgeonear id lat lon using "`places\'", n(pid plat plon) {opt} threads(2)',
        setup=geonear_setup,
    )

# cgeonear's distance form (geodist's): one distance per observation, from
# variables and from constants
geodist_setup = """gen double lat = 40 + 5*x
gen double lon = -100 + 20*z
gen double lat2 = 41 + 10*z2
gen double lon2 = -95 + 15*x"""
for opt in ["", "miles", "sphere", "sphere radius(6000) miles", "ellipsoid(6378249.145, 293.465)",
            "maxiter(3)"]:
    case(
        "cgeonear",
        f"geodist {opt}",
        "generate miles sphere radius ellipsoid maxiter threads verbose",
        f"geodist lat lon lat2 lon2, generate(d) {opt}",
        f"cgeonear lat lon lat2 lon2, generate(d) {opt} threads(2) verbose",
        setup=geodist_setup,
    )
case(
    "cgeonear",
    "geodist constants and if",
    "generate",
    "geodist 42.27 -83.75 lat lon if g > 3, gen(d)",
    "cgeonear 42.27 -83.75 lat lon if g > 3, gen(d)",
    setup=geodist_setup,
)

for opt in [
    "nquantiles(5)",
    "nquantiles(25)",
    "nquantiles(10) controls(z)",
    "nquantiles(10) absorb(g)",
    "nquantiles(10) controls(z) absorb(g)",
    "discrete",
    "linetype(none)",
    "linetype(lfit)",
    "linetype(qfit)",
    "linetype(connect)",
    "reportreg",
    "title(Coverage) ytitle(Outcome) xtitle(Regressor)",
    "colors(red blue)",
    "msymbols(Oh)",
    "mlabels(group)",
    "legend(off)",
]:
    case(
        "cbinscatter",
        "bins " + opt,
        "nquantiles controls absorb discrete linetype reportreg title ytitle xtitle colors msymbols mlabels legend nograph threads verbose",
        "binscatter y x, " + opt + " nodraw",
        "cbinscatter y x, " + opt + " nograph threads(2) verbose",
        "bins",
    )
for w in ["aw=w", "fw=fw", "pw=w", "iw=w"]:
    case(
        "cbinscatter",
        "bins weight " + w,
        "nquantiles",
        f"binscatter y x [{w}], nquantiles(10) nodraw",
        f"cbinscatter y x [{w}], nquantiles(10) nograph",
        "bins",
    )
for opt in [
    "",
    "novarnames",
    "quote",
    "nolabel",
    "datafmt",
    "delimiter(;)",
    "noquoteif",
    "mmap",
    "nofsync",
    "direct",
    "prefault",
    "crlf",
    "noparallel",
    "threads(2) verbose",
]:
    native = opt if opt in ["", "novarnames", "quote", "nolabel", "datafmt", "delimiter(;)"] else ""
    raw = " rawfields" if opt == "noquoteif" else ""
    case(
        "cexport",
        "CSV writer " + opt,
        "delimiter novarnames quote nolabel datafmt noquoteif mmap nofsync direct prefault crlf noparallel threads verbose replace",
        f"coverage_export_readback, ctools(0) kind(delimited) opts({native}){raw}",
        f"coverage_export_readback, ctools(1) kind(delimited) opts({opt})",
    )
for opt in [
    "",
    "firstrow(variables)",
    "firstrow(varlabels)",
    "sheet(Coverage)",
    "cell(B3)",
    "missing(NA)",
    "nolabel",
    "locale(en_US)",
    "threads(2) verbose",
]:
    native = "" if opt == "threads(2) verbose" else opt
    case(
        "cexport",
        "Excel writer " + opt,
        "firstrow sheet cell missing nolabel locale threads verbose replace",
        f"coverage_export_readback, ctools(0) kind(excel) opts({native})",
        f"coverage_export_readback, ctools(1) kind(excel) opts({opt})",
    )
import_setup = """tempfile incoming
export delimited id y s group using "`incoming'", replace"""
for opt in [
    "",
    "varnames(1)",
    "varnames(nonames)",
    "case(upper)",
    "case(lower)",
    "encoding(utf8)",
    "bindquotes(strict)",
    "bindquotes(nobind)",
    "stripquotes(yes)",
    "stripquotes(no)",
    "rowrange(3:100)",
    "colrange(2:3)",
    "asfloat",
    "asdouble",
    "stringcols(_all)",
    "numericcols(2)",
    "decimalseparator(.)",
    "groupseparator(,)",
    "maxquotedrows(5)",
    "emptylines(include)",
    "parselocale(en_US)",
    "favorstrfixed",
    "threads(2) verbose",
]:
    native = "" if opt == "threads(2) verbose" else opt
    case(
        "cimport",
        "CSV reader " + opt,
        "varnames case encoding bindquotes stripquotes rowrange colrange asfloat asdouble stringcols numericcols decimalseparator groupseparator maxquotedrows emptylines parselocale favorstrfixed threads verbose clear",
        f'import delimited using "`incoming\'", clear {native}',
        f'cimport delimited using "`incoming\'", clear {opt}',
        setup=import_setup,
    )
for opt in ["cluster(g)", "cluster(g) strata(group)"]:
    case(
        "cbsample",
        "cluster bootstrap " + opt,
        "cluster strata",
        f"bsample 10, {opt}",
        f"cbsample 10, {opt}",
        "sampling",
        setup="replace g=ceil(id/3)\nreplace group=mod(g,4)",
    )
for opt in ["cluster(g) idcluster(newid)", "cluster(g) strata(group) idcluster(newid)"]:
    case(
        "cbsample",
        "cluster bootstrap " + opt,
        "cluster strata idcluster",
        f"bsample, {opt}",
        f"cbsample, {opt}",
        "sampling",
        setup="replace g=ceil(id/3)\nreplace group=mod(g,4)",
    )
for opt in ["", "strata(group)", "cluster(g)", "cluster(g) strata(group)"]:
    case(
        "cbsample",
        "bootstrap frequencies " + opt,
        "weight strata cluster",
        f"coverage_weighted_bootstrap, ctools(0) {opt}",
        f"coverage_weighted_bootstrap, ctools(1) {opt}",
        "sampling",
        setup="replace g=ceil(id/3)\nreplace group=mod(g,4)",
    )

for residual in ["residuals(saved_resid)", "residuals2"]:
    estimate(
        "civreghdfe",
        "ivreghdfe",
        "y x (endog=z z2)",
        ["absorb(g) " + residual],
        ["absorb(g) residuals(saved_resid)"],
        [residual.split("(")[0]],
        predict="residuals xbd d dresiduals",
    )
for dopt in ["d(saved_d)", "d2"]:
    estimate(
        "cppmlhdfe",
        "ppmlhdfe",
        "count_y x z",
        ["absorb(g h) " + dopt],
        ["absorb(g h) d(saved_d)"],
        [dopt.split("(")[0]],
        predict="xb xbd d mu eta stdp anscombe deviance pearson response scores working",
    )
# Solver controls must converge to the same independent native solution.
ppml_controls = [
    "guess(simple)",
    "guess(ols)",
    "guess(variable w)",
    "standardize_data(0)",
    "min_ok(3)",
    "use_exact_solver(1)",
    "use_exact_partial(0)",
    "use_heuristic_tol(0)",
    "start_inner_tol(.001)",
    "remove_collinear_variables(0)",
    "use_step_halving(1) step_halving_memory(.8) max_step_halving(4)",
    "mu_tol(1e-8)",
    "relu_tol(1e-6) relu_zero_tol(1e-10) relu_maxiter(200) relu_strict(1) relu_accelerate(1)",
    "simplex_tol(1e-12) simplex_maxiter(2000)",
    "acceleration(cg)",
    "acceleration(none)",
    "acceleration(sd)",
    "acceleration(aitken)",
    "acceleration(hybrid)",
    "acceleration(lsmr) btol(1e-12) conlim(1e9)",
    "transform(kaczmarz)",
    "transform(cimmino)",
    "poolsize(1)",
    "separation(fe)",
    "separation(simplex)",
    "separation(relu)",
    "separation(mu)",
    "separation(fe simplex relu mu)",
]
for opt in ppml_controls:
    names = " ".join(__import__("re").findall(r"([a-z_]+)\(", opt))
    case(
        "cppmlhdfe",
        "PPML control " + opt,
        names,
        "ppmlhdfe count_y x z, absorb(g h) tol(1e-12) use_exact_solver(1) use_exact_partial(1) min_ok(3)",
        "cppmlhdfe count_y x z, absorb(g h) tol(1e-12) " + opt,
        "estimate",
        predict="xb",
        scalars="df_m ll deviance",
    )
case(
    "cdestring",
    "destring replace",
    "replace",
    "destring number, replace",
    "cdestring number, replace",
)
case(
    "creplace",
    "replace without storage promotion",
    "nopromote",
    "replace y = x / 3 if x < ., nopromote",
    "creplace y = x / 3 if x < ., nopromote",
)
# cgenerate against generate, in C on the 600-row fixture (the validation hook
# CTOOLS_cgenerate_route c skips the size crossover).
cgenerate_setup = "global CTOOLS_cgenerate_route c"
for opt in ["before(y)", "after(g)"]:
    case(
        "cgenerate",
        f"generate {opt}",
        opt.split("(")[0],
        f"generate double v = x * 2 + 1 if g > 3, {opt}",
        f"cgenerate double v = x * 2 + 1 if g > 3, {opt}",
        setup=cgenerate_setup,
    )
    case(
        "cgenerate",
        f"generate string {opt}",
        opt.split("(")[0],
        f'generate v = s + "-", {opt}',
        f'cgenerate v = s + "-", {opt}',
        setup=cgenerate_setup,
    )
case(
    "cgenerate",
    "generate threads verbose",
    "threads verbose",
    "by group: generate v = sum(x) / _n",
    "by group: cgenerate v = sum(x) / _n, threads(2) verbose",
    setup=cgenerate_setup + "\nsort group id",
)
case(
    "cgenerate",
    "generate compat",
    "compat",
    "generate v = ln(abs(y))",
    "cgenerate v = ln(abs(y)), compat(generate)",
)
case(
    "cgenerate",
    "generate exact",
    "exact",
    "generate double v = exp(x / 10) + sin(y) * atan(x)",
    "cgenerate double v = exp(x / 10) + sin(y) * atan(x), exact",
    setup=cgenerate_setup,
)

for cmd, ref in [("creghdfe", "reghdfe"), ("civreghdfe", "ivreghdfe")]:
    lhs = "y x z" if cmd == "creghdfe" else "y x (endog=z z2)"
    estimate(
        cmd, ref, lhs, ["absorb(g) residuals(saved_resid)"], names=["residuals"], predict="score"
    )

# Inputs for native time-series covariance options must have declared time.
for c in CASES:
    if c["command"] == "civreghdfe" and any(
        o in c["candidate"] for o in ["bw(3)", "bw(2.5)", "dkraay(3)", "kiefer"]
    ):
        c["setup"] = "bysort g (id): gen time_iv=_n\nxtset g time_iv"
    if c["command"] == "cbinscatter" and "discrete" in c["candidate"]:
        c["setup"] = "replace x=round(x,.5)"
    if c["command"] == "cbinscatter" and ("[pw=w]" in c["reference"] or "[iw=w]" in c["reference"]):
        # Bin weighted means use the same normalized weights; binscatter only
        # accepts aw/fw, so translate ctools' pw/iw extension to aw.
        c["reference"] = c["reference"].replace("[pw=w]", "[aw=w]").replace("[iw=w]", "[aw=w]")
    if c["command"] == "cbinscatter" and "mlabels(group)" in c["reference"]:
        # mlabels is a ctools presentation extension, not native binscatter syntax.
        c["reference"] = c["reference"].replace("mlabels(group)", "")

for opt in [
    "by(group)",
    "by(group) controls(z)",
    "by(group) absorb(g)",
    "by(group) controls(z) absorb(g)",
]:
    case(
        "cbinscatter",
        "grouped bins " + opt,
        "by controls absorb",
        "binscatter y x, nquantiles(10) " + opt + " nodraw",
        "cbinscatter y x, nquantiles(10) " + opt + " nograph",
        "bins",
    )
case(
    "cexport",
    "date format override",
    "datestring",
    "coverage_export_readback, ctools(0) kind(delimited) opts(datafmt)",
    "coverage_export_readback, ctools(1) kind(delimited) opts(datestring(%tdCCYY-NN-DD))",
    setup="replace y=id-300 if !missing(y)\nformat y %tdCCYY-NN-DD",
)
# Exported formats and workbook edits have specialized exact metadata checks
# in tests/stata/shared/io/excel_options.do and formats.do.
for opt in ["charset(utf8)", 'delimiters(",")', 'delimiters(",") collapsedelimiters']:
    case(
        "cimport",
        "CSV parser alias " + opt,
        "charset delimiters collapsedelimiters",
        'import delimited using "`incoming\'", clear '
        + opt.replace("charset(utf8)", "encoding(utf8)"),
        f'cimport delimited using "`incoming\'", clear {opt}',
        setup=import_setup,
    )

# Counts have an r()-result oracle because successful calls leave data unchanged.
for opt in ["", "missing", "joint", "joint missing"]:
    case(
        "cdistinct", "distinct counts " + opt,
        "missing joint abbrev minimum maximum verbose threads",
        f"distinct g s if id<451, {opt}",
        f"cdistinct g s if id<451, {opt} abbrev(8) min(0) max(999) verbose threads(2)",
        "count",
    )
# egen's functions: the new variable, its type, format and labels are compared.
for covered, spec in [
    ("by", "double out = mean(y), by(g)"),
    ("by", "double out = sd(y) if id>40, by(g h)"),
    ("missing by", "double out = total(y) if x>0, missing by(g)"),
    ("missing", "double out = max(y), missing"),
    ("missing", "out = rowtotal(x z y), missing"),
    ("missing", "out = mode(g), missing"),
    ("missing", "out = tag(s g), missing"),
    ("p by", "double out = pctile(y), p(25) by(g)"),
    ("p", "double out = rowpctile(x z z2 y), p(75)"),
    ("autotype", "out = median(g), autotype by(h)"),
    ("autotype", "out = group(g h), autotype"),
    ("mean sd", "double out = std(y), mean(3) sd(2)"),
    ("std", "double out = std(y), std(2)"),
    ("prop by", "double out = pc(w), prop by(g)"),
    ("field by", "out = rank(y), field by(g)"),
    ("track", "out = rank(g), track"),
    ("unique", "out = rank(y), unique"),
    ("minmode by", "out = mode(g), minmode by(h)"),
    ("maxmode", "out = mode(fw), maxmode"),
    ("nummode", "out = mode(g), nummode(2)"),
    ("from to block by", "out = seq(), from(3) to(9) block(2) by(g)"),
    ("strok", "out = rownonmiss(x s tokens), strok"),
    ("values", "out = anycount(g h group), values(1 2 3)"),
    ("values", "out = anymatch(g h), values(0 5)"),
    ("values", "out = anyvalue(g), values(2/6)"),
    ("label", "out = group(g s), label"),
    ("label replace truncate", "out = group(s group), label(out, replace truncate(3))"),
    ("lname", "out = group(group), lname(grouplabel)"),
    ("at icodes", "out = cut(y), at(-10 -1 0 1 10) icodes"),
    ("at label", "out = cut(y), at(-10 -1 0 1 10) label"),
    ("group", "out = cut(y), group(5)"),
    ("t nomiss", "double out = ma(time), t(5) nomiss"),
    ("punct", 'out = concat(s tokens), punct("|")'),
    ("decode maxlength", "out = concat(g group), decode maxlength(4)"),
    ("format", "out = concat(y g), format(%9.3f)"),
    ("punct head", 'out = ends(tokens), punct(",") head'),
    ("punct last", 'out = ends(tokens), punct(",") last'),
    ("punct tail trim", 'out = ends(tokens), punct(",") tail trim'),
    # xtile(): egenmore's egen function (installed from SSC) is the reference
    ("nquantiles by", "out = xtile(y), nquantiles(4) by(g)"),
    ("percentiles weights by", "out = xtile(y), percentiles(10 50 90) weights(w) by(h)"),
    ("nquantiles altdef", "byte out = xtile(x), nquantiles(5) altdef"),
    ("weights", "out = xtile(y) if g > 3, nquantiles(3) weights(fw)"),
]:
    separator = " " if "," in spec else ", "
    case(
        "cegen",
        "egen " + spec,
        covered + " threads verbose",
        "egen " + spec,
        "cegen " + spec + separator + "threads(2) verbose",
        ref_after="coverage_median_autotype" if spec == "out = median(g), autotype by(h)" else "",
    )

for effects in ["g h", "g##c.time h"]:
    case(
        "chdfe", "within transformation " + effects,
        "absorb generate sample tolerance poolsize threads verbose",
        f"hdfe y x, absorb({effects}) gen(out_) sample(used) tol(1e-12) accel(none)",
        f"chdfe y x, absorb({effects}) gen(out_) sample(used) tol(1e-12) pool(1) threads(2) verbose",
    )

# Diagnostics must exist; two missing scalars are not evidence of equivalence.
for c in CASES:
    if c["command"] == "civreghdfe":
        if "orthog(z2)" in c["candidate"]:
            c["required"] = "cstat cstatp:cstat_p cstatdf:cstat_df"
        if "endogtest(endog)" in c["candidate"]:
            c["required"] = "estat:endogtest estatp:endogtest_p estatdf:endogtest_df"
        if "redundant(z2)" in c["candidate"]:
            c["required"] = "redstat:redund redp:redund_p reddf:redund_df"
        if " cue " in c["reference"] + " ":
            c["reference"] = "coverage_unitscale " + c["reference"]
        if "first" in c["options"] or "ffirst" in c["options"]:
            c["reference"] = c["reference"].replace("ivreghdfe ", "coverage_iv_firstref ", 1)
            c["required"] = "F_first1" + (" partial_r2_1" if "ffirst" in c["options"] else "")
for stage in ["first", "rf"]:
    case(
        "civreghdfe",
        f"IV saved {stage} estimates",
        f"save{stage} save" + ("fprefix" if stage == "first" else "rfprefix"),
        f"coverage_saved_iv, ctools(0) stage({stage})",
        f"coverage_saved_iv, ctools(1) stage({stage})",
        "estimate",
        required="df_r",
        predict="xb",
    )

# Activate conversion branches with actual percent signs, decimal commas,
# ignored characters and malformed input, rather than clean numeric strings.
for c in CASES:
    if c["command"] == "cdestring":
        opt = c["candidate"]
        if "percent" in opt:
            c["setup"] = 'replace number=number+"%" if !missing(y)'
        elif "dpcomma" in opt:
            c["setup"] = 'replace number=subinstr(number,".",",",.) if !missing(y)'
        elif "ignore(x)" in opt:
            c["setup"] = 'replace number="x"+number+"x" if !missing(y)'
        elif "force" in opt:
            c["setup"] = 'replace number="not_numeric" if mod(id,11)==0'
# Conflicts, missing updates, imported labels and notes make the merge switches
# observable. Duplicate-key multiplicity is separately exercised by legacy tests.
merge_overlap_setup = (
    merge_setup.replace(
        "rename y using_y",
        'clonevar using_y=y\nreplace y=y+10\nlabel define using_groups 0 "from using" 1 "using one" 2 "using two"\nlabel values using_y using_groups\nnotes: using dataset note\nnotes y: using variable note',
    )
    + "\nreplace y=. if mod(id,7)==0"
)
for c in CASES:
    if c["command"] == "cmerge":
        c["setup"] = merge_overlap_setup
# reghdfe's results lose accuracy for outcomes far from unit scale; see
# coverage_unitscale, which estimates at unit scale and rescales.
for c in CASES:
    if c["oracle"] == "estimate" and c["reference"].startswith("reghdfe "):
        c["reference"] = "coverage_unitscale " + c["reference"]
# Equal propensity scores force the ties branch to allocate fractional weights.
case(
    "cpsmatch",
    "exact score ties",
    "pscore outcome neighbor ties",
    "analytic distinct donors through the third-distance boundary",
    "cpsmatch treat, pscore(ps) outcome(y) neighbor(3) ties",
    "tied_matching",
    setup="replace ps=round(ps,.1)\nreplace ps=.05 if ps==0\nreplace ps=.95 if ps==1",
)

for cmd, native, var in [("cencode", "encode", "s"), ("cdecode", "decode", "group")]:
    case(
        cmd,
        native + " replace adapter",
        "replace",
        f"coverage_codec_replace {var}, command({native})",
        f"{cmd} {var}, replace",
    )
case(
    "cmerge",
    "merge assert success",
    "assert",
    'merge 1:1 id using "`usingdata\'", assert(match master using)',
    'cmerge 1:1 id using "`usingdata\'", assert(match master using)',
    setup=merge_overlap_setup,
)
case(
    "cmerge",
    "preserve master observation order",
    "preserve_order",
    'coverage_merge_preserved using "`usingdata\'"',
    'cmerge 1:1 id using "`usingdata\'", preserve_order(1)',
    setup=merge_overlap_setup + "\ngsort -id",
)
case(
    "creghdfe",
    "mobility groups across disconnected components",
    "groupvar",
    "reghdfe y x z, absorb(g h) groupvar(mobility)",
    "creghdfe y x z, absorb(g h) groupvar(mobility)",
    setup="replace g=g+100*group\nreplace h=h+100*group",
)

# cfuzzyjoin against reclink, matchit and strgroup. Names with near
# duplicates (typos, an appended number) make every option change the result;
# the using data hold one record per name, where reclink and cfuzzyjoin agree
# (help cfuzzyjoin: duplicated using records).
fuzzy_names = """gen str24 nm = word("acme acne acmee beta betta bet gamma gama delta", 1 + mod(id, 9)) + " " + string(mod(id, 13))
replace nm = upper(nm) if mod(id, 17) == 0
replace nm = "" if mod(id, 29) == 0
gen str12 city = word("boston newton salem", 1 + mod(id, 3))"""
fuzzy_using = fuzzy_names + """
tempfile usingdata
preserve
replace nm = nm + "x" if mod(id, 4) == 0
bysort nm (id): keep if _n == 1
keep id nm city
rename (id nm) (uid unm)
save `usingdata'
restore
keep id nm city"""
for opt in ["threshold(0.3)", "threshold(0.5) normalize(longer)", "threshold(2) normalize(none)",
            "threshold(0.3) first", "threshold(0.3) noclean"]:
    for qualifier in ["", "if group==1", "in 50/550"]:
        case(
            "cfuzzyjoin",
            f"strgroup {opt} {qualifier}",
            "generate threshold normalize first noclean force threads verbose",
            f"strgroup nm {qualifier}, gen(out) {opt} force",
            f"cfuzzyjoin group nm {qualifier}, gen(out) {opt} force threads(2) verbose",
            setup=fuzzy_names,
        )
for opt in ["", "similmethod(token)", "similmethod(ngram, 3) score(simple)", "score(minsimple)",
            "similmethod(soundex_fk)", "time flag(10) keepmata"]:
    case(
        "cfuzzyjoin",
        f"matchit columns {opt}",
        "generate similmethod score time flag keepmata threads verbose",
        f"matchit nm nm2, gen(out) {opt}",
        f"cfuzzyjoin match nm nm2, gen(out) {opt} threads(2) verbose",
        setup=fuzzy_names + '\ngen str24 nm2 = subinstr(nm, "a", "e", 1)',
    )
for opt in ["", "threshold(0.7)", "similmethod(token) threshold(0.3)", "score(minsimple) threshold(0.8)",
            "stopwordsauto swthreshold(0.05)", "diagnose generate(sim)"]:
    case(
        "cfuzzyjoin",
        f"matchit using {opt}",
        "idusing txtusing override threshold similmethod score stopwordsauto swthreshold diagnose generate threads",
        f'coverage_fuzzy id uid : matchit id nm using "`usingdata\'", idusing(uid) txtusing(unm) override {opt}',
        f'coverage_fuzzy id uid : cfuzzyjoin match id nm using "`usingdata\'", idusing(uid) txtusing(unm) override {opt} threads(2)',
        setup=fuzzy_using,
    )
link_using = fuzzy_using.replace("rename (id nm) (uid unm)", "rename id uid")
for opt in ["", "wmatch(10 2) wnomatch(8 1) minscore(0.7)", "required(city) uprefix(R_) _merge(how)",
            "exactstr(city) orblock(none) minbigram(0.7)"]:
    case(
        "cfuzzyjoin",
        f"reclink {opt}",
        "idmaster idusing gen wmatch wnomatch minscore required uprefix _merge exactstr orblock minbigram threads verbose",
        f'coverage_fuzzy id uid : reclink nm city using "`usingdata\'", idmaster(id) idusing(uid) gen(score) {opt}',
        f'coverage_fuzzy id uid : cfuzzyjoin link nm city using "`usingdata\'", idmaster(id) idusing(uid) gen(score) {opt} threads(2) verbose',
        setup=link_using,
    )

# cineq against ineqdeco and ineqdec0: every scalar the reference stores. The
# weights are cast to float, as ineqdeco stores them (generate without double).
ineq_setup = """gen double inc = exp(x)
replace w = float(w)"""
for weight in ["", "[fw=fw]", "[aw=w]"]:
    for ref_opt, opt in [
        ("", "noprint format(%9.3f)"),
        ("welfare summarize", "welfare summarize"),
        ("bygroup(group) welfare", "bygroup(group) welfare noprint"),
    ]:
        case(
            "cineq",
            f"ineqdeco {weight} {ref_opt}",
            "welfare summarize bygroup noprint format threads verbose",
            f"ineqdeco inc {weight}, {ref_opt}",
            f"cineq inc {weight}, {opt} threads(2) verbose",
            "inequality",
            setup=ineq_setup,
        )
    case(
        "cineq",
        f"ineqdec0 {weight}",
        "nonpositive stats threads",
        f"ineqdec0 y {weight}",
        f"cineq y {weight}, nonpositive stats(gini ge2 p90p10 p90p50 p10p50 p75p25) threads(2)",
        "inequality",
        setup=ineq_setup,
    )

# ctsfill against tsfill: 20 panels of 30 observations whose times skip one
# value after every seventh observation (the fixture's own g and time repeat
# in its second variant). generate() has no tsfill counterpart: the reference
# derives the marker from a variable the added observations leave missing.
tsfill_setup = """gen long pid = ceil(id/30)
gen long tt = id + floor(id/7)
xtset pid tt"""
for opt in ["", "full"]:
    case(
        "ctsfill",
        f"tsfill {opt}",
        "full threads verbose",
        f"tsfill, {opt}",
        f"ctsfill, {opt} threads(2) verbose",
        setup=tsfill_setup,
    )
    case(
        "ctsfill",
        f"tsfill {opt} generate",
        "full generate",
        f"tsfill, {opt}",
        f"ctsfill, {opt} generate(added)",
        setup=tsfill_setup + "\ngen byte orig = 1",
        ref_after="gen byte added = orig >= .",
    )
# ctsfill, restore puts back data the plugin kept after a failed write; with
# nothing held it changes nothing
case("ctsfill", "restore with nothing held", "restore",
     "capture assert 1", "capture ctsfill, restore", setup=tsfill_setup)

# cstatsby against statsby: regress, summarize and count run in the plugin,
# other commands in a work frame per group. The result datasets are compared;
# with saving() the data statsby leaves in memory, sorted by id (its sort puts
# tied observations in a random order). Results are doubles where float
# storage could round two equal results to neighbouring floats.
for qualifier, weight in [("", ""), ("if x > -1", ""), ("", "[aw=w]")]:
    case(
        "cstatsby",
        f"statsby regress {qualifier} {weight}",
        "by clear double threads verbose",
        f"statsby _b _se e(N) e(r2), by(g) clear double: regress y x z {weight} {qualifier}",
        f"cstatsby _b _se e(N) e(r2), by(g) clear double threads(2) verbose: regress y x z {weight} {qualifier}",
    )
for opt, cmd in [
    ("total", "count"),
    ("subsets double", "summarize y, detail"),
    ("forcedrop double", "summarize y"),
    ("nolegend", "count if x > 0"),
    ("level(90) double", "regress y x"),
    ("basepop(x > 0) double", "regress y x"),
    ("double", "ci means y"),
    ("trace", "count"),
]:
    exps = "_b" if cmd.startswith("regress") else ""
    case(
        "cstatsby",
        f"statsby {opt} {cmd}",
        opt.replace("(90)", "").replace("(x > 0)", ""),
        f"statsby {exps}, by(group) clear {opt}: {cmd}",
        f"cstatsby {exps}, by(group) clear {opt}: {cmd}",
    )
case(
    "cstatsby",
    "statsby force svy",
    "force double",
    "statsby _b, by(group) clear force double: svy: mean y",
    "cstatsby _b, by(group) clear force double: svy: mean y",
    setup="svyset _n",
)
case(
    "cstatsby",
    "statsby saving",
    "saving",
    'statsby, by(g) saving("temp/options_statsby_ref", replace): summarize y',
    'cstatsby, by(g) saving("temp/options_statsby_new", replace): summarize y',
    sortby="id",
)
case(
    "cstatsby",
    "statsby compat",
    "compat",
    "statsby _b, by(g) clear double: regress y x",
    "cstatsby _b, by(g) clear double compat(statsby): regress y x",
)
# cappend against append: the using file holds most of the fixture's
# variables, one of them widened (g), one new (extra), a value label, a note
# and a characteristic; a second file holds y as a string for force. The
# hook keeps these small files on the plugin (help cappend: small files go
# to append).
append_setup = """tempfile usingdata stringdata
global CTOOLS_cappend_route any
preserve
keep id g s y group
recast double g
replace y=y+1
gen double extra=id/3
label define using_groups 0 "from using" 5 "five"
label values group using_groups
notes y: using note
char y[source] using
save `usingdata'
tostring y, replace force
save `stringdata'
restore"""
for opt in ["", "generate(src)", "keep(id y extra)", "nolabel", "nonotes", "nolabel nonotes keep(g s)"]:
    case(
        "cappend",
        f"append {opt}",
        "generate keep nolabel nonotes threads verbose",
        f'append using "`usingdata\'" "`usingdata\'", {opt}',
        f'cappend using "`usingdata\'" "`usingdata\'", {opt} threads(2) verbose',
        setup=append_setup,
    )
case(
    "cappend",
    "append force",
    "force",
    'append using "`usingdata\'" "`stringdata\'", force',
    'cappend using "`usingdata\'" "`stringdata\'", force',
    setup=append_setup,
)
for opt in ["snapshot", "fast", "compat(append)"]:
    case(
        "cappend",
        f"append {opt}",
        opt.split("(")[0],
        'append using "`usingdata\'", generate(src)',
        f'cappend using "`usingdata\'", generate(src) {opt}',
        setup=append_setup,
    )

# Use visibly abbreviated names, filtering boundaries and a non-default row
# order as separate controls for the distinct table comparison.
for opt in ["abbrev(8)", "min(4) max(16)", "sort(distinct)"]:
    case(
        "cdistinct",
        f"distinct table {opt}",
        "abbrev minimum maximum sort2",
        f"distinct distinct_values s h if id<451, {opt}",
        f"cdistinct distinct_values s h if id<451, {opt} verbose threads(2)",
        "count",
        setup="rename g distinct_values",
    )

# Audit public option declarations against executable differential cases.
#
# This is an inventory gate, not a claim that a passing call proves equivalence.
# The runner separately checks all case/fixture results. Existing specialized
# suites remain authoritative for format metadata, random draws, and diagnostics.


def program_lines(root, file, program):
    """The lines of one program in build/<file>.ado, from program define to end."""
    lines = (root / f"build/{file}.ado").read_text().splitlines()
    start = next(i for i, line in enumerate(lines)
                 if re.match(rf"\s*program define {program}\b", line))
    stop = next(i for i in range(start + 1, len(lines)) if lines[i].strip() == "end")
    return lines[start:stop + 1]


def inventory(root=ROOT):
    found = {}
    for path in sorted((root / "build").glob("c*.ado")):
        text = re.sub(r"/\*.*?\*/", "", path.read_text(), flags=re.S)
        text = re.sub(r"///[^\n]*\n\s*", " ", text)
        program = None
        opts = {}
        for line in text.splitlines():
            m = re.match(r"\s*program define (\w+)", line)
            if m:
                program = m[1]
            # cfuzzyjoin parses each subcommand in a program of its own
            if path.stem == "cfuzzyjoin" and program in (
                "_cfuzzyjoin_link", "_cfuzzyjoin_match", "_cfuzzyjoin_group"):
                pass
            # cgeonear parses its distance form (geodist's) in a program of its own
            elif path.stem == "cgeonear" and program == "_cgeonear_dist":
                pass
            elif path.stem == "cmerge" and program == "_cmerge_mode":
                pass
            elif path.stem == "cappend" and program == "_cappend_mode":
                pass
            elif path.stem == "cimport" and program in ("_cimport_dispatch", "_cimport_parquet"):
                pass
            # clogistic and cprobit parse in their shared helper, inlined
            elif path.stem in ("clogistic", "cprobit") and program == "_cbinary_fit":
                pass
            # cregress parses in a program under its cleanup wrapper
            elif path.stem == "cregress" and program == "_cregress_fit":
                pass
            elif program not in (path.stem, path.stem + "_excel", "_" + path.stem + "_impl", "_" + path.stem + "_run"):
                continue
            m = re.match(r"\s*(?:capture noisily |capture )?syntax\b(.*)", line)
            if not m or "," not in m[1]:
                continue
            args = m[1].split(",", 1)[1]
            # Remove balanced option argument declarations, preserving names.
            while "(" in args:
                new = re.sub(r"\([^()]*\)", "", args)
                if new == args:
                    raise ValueError("unbalanced syntax: " + str(path))
                args = new
            for token in re.findall(r"[A-Za-z_][A-Za-z_0-9:]*", args):
                token = token.replace(":", "")
                if token == "options":
                    continue
                opts[token.lower()] = token
        if path.stem == "cbsample":
            opts["weight"] = "weight"
        # the plugin splits creplace's statement, option included
        if path.stem == "creplace":
            opts["nopromote"] = "NOPromote"
        # creg, cgen, csu, csum and csumm are short names of cregress, cgenerate
        # and csummarize: they pass their arguments on
        if path.stem in ("creg", "cgen", "csu", "csum", "csumm"):
            continue
        if not opts:
            raise ValueError("public command has no audited syntax: " + str(path))
        found[path.stem] = opts
    # Statistical-format dispatch options are composed in private adapters,
    # subprograms of cimport.ado and cexport.ado.
    for cmd, helper in [("cimport", "_cio_import"), ("cexport", "_cio_export"),
                        ("cexport", "_cexport_parquet")]:
        for line in program_lines(root, cmd, helper):
            if not re.search(r"\blocal (?:options|syntax_opts)\b", line):
                continue
            for token in re.findall(r"\b([A-Z][A-Za-z]*(?:\([^)]*\))?)", line):
                word = token.split("(")[0]
                if word != "CLEAR":
                    found[cmd][word.lower()] = word
    for line in program_lines(root, "cexport", "_cio_shp_export"):
        if not re.match(r"\s*syntax\b", line):
            continue
        args = re.sub(r"\([^()]*\)", "", line.split(",", 1)[1])
        for token in re.findall(r"[A-Za-z_][A-Za-z_0-9]*", args):
            found["cexport"][token.lower()] = token
    return found


def exercised(case, option, declaration):
    if option not in case["options"]:
        return False
    minimum = "".join(c for c in declaration if c.isupper()).lower() or option
    # Stata abbreviations must be prefixes, never substring mentions.
    tokens = re.findall(r"\b[a-zA-Z_][a-zA-Z_0-9]*\b", case["candidate"].lower())
    return any(option.startswith(t) and len(t) >= len(minimum) for t in tokens)


def stata_code(text):
    """Each line of a do-file with its comments removed: /* */ blocks, // and ///
    comments, and * lines. Comment markers inside "..." and `"..."' strings are text."""
    lines, block = [], False
    for line in text.splitlines():
        code, i, depth, plain = [], 0, 0, False
        while i < len(line):
            if block:
                j = line.find("*/", i)
                if j < 0:
                    break
                block, i = False, j + 2
                continue
            two = line[i:i + 2]
            if two == '`"':
                depth += 1
            elif two == '"\'' and depth:
                depth -= 1
            elif line[i] == '"' and not depth:
                plain = not plain
            elif not depth and not plain:
                if two == "/*":
                    block, i = True, i + 2
                    continue
                if two == "//" and (i == 0 or line[i - 1] in " \t"):
                    break
            code.append(line[i])
            i += 1
        code = "".join(code)
        lines.append("" if code.lstrip().startswith("*") else code)
    return lines


def anchored_in_code(text, anchor):
    """True if anchor is in a do-file's code, other than a program's first line: a check's
    name or its commands, not a comment about them or the name of a helper."""
    header = re.compile(r"\s*(?:capture\s+)?program\s+(?:define\s+)?\w")
    return any(anchor in code and not header.match(code) for code in stata_code(text))


def records():
    legacy = json.loads((ROOT / "tests/option_evidence.json").read_text())
    rows = []
    for cmd, options in inventory(ROOT).items():
        for option, declaration in options.items():
            cases = [
                i
                for i, c in enumerate(CASES)
                if c["command"] == cmd and exercised(c, option, declaration)
            ]
            if cmd.endswith("_p"):
                parent = cmd[:-2]
                cases = [
                    i
                    for i, c in enumerate(CASES)
                    if c["command"] == parent and option in c.get("predict", "").split()
                ]
            evidence = legacy.get(cmd, {}).get(option)
            if evidence:
                if "route" in evidence:
                    if (evidence["route"] not in {"plugin", "Stata", "Mata", "mixed", "validation", "internal"}
                            or not evidence.get("target") or not evidence.get("invocation")):
                        raise ValueError(f"invalid comparison path: {cmd}.{option}")
                if (
                    evidence["kind"] not in ("differential", "contract", "rejection", "unsupported")
                    or not evidence["reason"]
                    or not evidence["evidence"]
                ):
                    raise ValueError(f"invalid evidence: {cmd}.{option}")
                for e in evidence["evidence"]:
                    path = ROOT / e["path"]
                    if not path.exists() or e["anchor"] not in path.read_text():
                        raise ValueError(f"stale evidence: {cmd}.{option}: {e}")
                    if path.suffix == ".do" and not anchored_in_code(path.read_text(), e["anchor"]):
                        raise ValueError(
                            f"evidence anchored to a comment or a program line: {cmd}.{option}: {e}"
                        )
            rows.append(
                dict(
                    command=cmd,
                    option=option,
                    case_ids=cases,
                    status="differential" if cases else evidence["kind"] if evidence else "gap",
                    evidence=evidence,
                )
            )
    extras = {(cmd, opt) for cmd, opts in legacy.items() for opt in opts} - {
        (r["command"], r["option"]) for r in rows
    }
    if extras:
        raise ValueError(f"stale option entries: {extras}")
    return rows


def report(rows):
    lines = [
        "# Check command options",
        "",
        "Complete the [test setup](../tests/README.md#before-you-start) and run",
        "",
        "```sh",
        "pytest tests/test_options.py",
        "```",
        "",
        "To check one command and its options, replace `cencode` in this command",
        "",
        "```sh",
        "pytest tests -k cencode",
        "```",
        "",
        "**Compared** means a test compares a particular call against a reference.",
        "The test may exercise only one combination of options or compare results",
        "after delegation. **Other checks** cover behavior, errors or unsupported",
        "requests. See [execution paths](#execution-paths) for the distinction",
        "between accepting an option, executing it in ctools and calling Stata.",
        "",
        "| Command | Compared | Other checks |",
        "|---|---|---|",
    ]
    labels = {
        "contract": "behavior",
        "rejection": "error",
        "unsupported": "unsupported",
        "gap": "**missing test**",
    }
    commands = {}
    for row in rows:
        compared, other = commands.setdefault(row["command"], ([], []))
        if row["status"] == "differential":
            compared.append(f'`{row["option"]}`')
        else:
            other.append(f'`{row["option"]}` ({labels[row["status"]]})')
    for command, (compared, other) in commands.items():
        compared = ", ".join(compared) or "—"
        other = ", ".join(other) or "—"
        lines.append(f"| `{command}` | {compared} | {other} |")
    lines += [
        "",
        "## Execution paths",
        "",
        "The rows below identify cases where the comparison depends on the path.",
        "The [reference manifest](ATTRIBUTION.md) gives the versions targeted.",
        "Stata routes call the installed command. Mata routes use ctools' own Mata code.",
        "Mixed routes depend on the request.",
        "Internal options carry state between calls and are outside the public syntax.",
        "Follow a test link to see the data, paired commands and assertions.",
        "",
        "| Command and options | Reference | Path | What the test checks |",
        "|---|---|---|---|",
    ]
    for row in rows:
        ev = row["evidence"]
        if not ev or "route" not in ev:
            continue
        files = dict.fromkeys(e["path"] for e in ev["evidence"])
        tests = " ".join(f"[{Path(path).stem}](../{path})" for path in files)
        lines.append(
            f"| `{row['command']}` {ev['invocation']} | {ev['target']} | {ev['route']} "
            f"| {ev['reason']} {tests} |"
        )
    return "\n".join(lines) + "\n"


# Run every explicit option comparison, retaining per-case failures and coverage.


def quote(s):
    return '`"' + s + "\"'"


def source(cases, log):
    lines = [
        f'cd "{ROOT}"',
        "clear all",
        "set more off",
        "set linesize 255",
        "capture log close _all",
        f'log using "{log}", text replace',
        "capture noisily {",
        *setup_paths(),
        "quietly do tests/stata/lib/validate_setup.do",
        "quietly do tests/stata/lib/coverage_helpers.do",
        "local failed_cases=0",
        "di \"REFERENCE_STATA_VERSION=`c(stata_version)' OS=`c(os)'\"",
    ]
    for cmd in [
        "qreg",
        "reghdfe",
        "ivreghdfe",
        "ppmlhdfe",
        "psmatch2",
        "binscatter",
        "rangestat",
        "rangejoin",
        "winsor2",
    ]:
        lines.append("which " + cmd)
    for index, c in cases:
        lines += ["forvalues variant=1/3 {", "quietly coverage_fixture `variant'"]
        for line in c.get("setup", "").splitlines():
            lines.append("quietly " + line)
        opts = ""
        for key in ("sortby", "predict", "scalars", "required", "ref_after", "approximate", "eligible"):
            if c.get(key):
                opts += " " + key.replace("ref_after", "refafter") + "(" + quote(c[key]) + ")"
        lines += [
            "local before=$TESTS_FAILED",
            "global FAILURE_COUNT=0",
            f'capture noisily coverage_{c["oracle"]}, name("option-{index} variant-`variant\'") '
            + "reference("
            + c["reference"]
            + ") candidate("
            + c["candidate"]
            + ")"
            + opts,
            "local case_rc=_rc",
            f'if `case_rc\' test_fail "option-{index}" "harness error r(`case_rc\')"',
            "local bad=($TESTS_FAILED>`before')",
            "if `bad' print_failures",
            "local failed_cases=`failed_cases'+`bad'",
            f"di \"OPTION_CASE={index} VARIANT=`variant' FAILED=`bad' RC=`case_rc'\"",
            "}",
        ]
    lines += [
        'di "OPTION_COVERAGE_PASSED=$TESTS_PASSED FAILED=$TESTS_FAILED SKIPPED=$TESTS_SKIPPED"',
        "local rc=cond(`failed_cases',9,0)",
        'di "OPTION_COVERAGE_COMPLETE"',
        "}",
        "local harness_rc=_rc",
        "if `harness_rc' local rc=`harness_rc'",
        "log close",
        "exit, clear",
    ]
    return "\n".join(lines) + "\n"


def validate_cases(text, cases):
    results = {}
    for i, v, f, rc in re.findall(
        r"^OPTION_CASE=(\d+) VARIANT=(\d+) FAILED=(\d+) RC=(\d+)$", text, re.M
    ):
        if f not in ("0", "1"):
            raise ValueError("invalid failure flag")
        key = (int(i), int(v))
        if key in results:
            raise ValueError("duplicate case result")
        results[key] = dict(failed=int(f), rc=int(rc))
    expected = {(i, v) for i, _ in cases for v in (1, 2, 3)}
    if set(results) != expected:
        raise ValueError(f"incomplete option cases: missing {expected-set(results)}")
    return results


def plugins_under_test():
    """Hash the actual candidate, including any overriding ado files."""
    plugin = candidate_path()
    return [plugin, *sorted(plugin.parent.glob("*.ado"))]


def run(output, commands=None):
    from types import SimpleNamespace

    a = SimpleNamespace(output=Path(output), commands=commands)
    cases = [(i, c) for i, c in enumerate(CASES) if not a.commands or c["command"] in a.commands]
    if not cases:
        raise SystemExit("No cases selected")
    a.output.mkdir(parents=True, exist_ok=True)
    log = a.output / "results.log"
    inputs = list((ROOT / "build").glob("*.ado")) + plugins_under_test()
    hashes = lambda: {
        (p.relative_to(ROOT).as_posix() if p.is_relative_to(ROOT) else str(p)):
            hashlib.sha256(p.read_bytes()).hexdigest()
        for p in inputs
    }
    before_hashes = hashes()
    launch_error = None
    with tempfile.TemporaryDirectory(prefix="ctools-options-") as t:
        driver = Path(t) / "options.do"
        driver.write_text(source(cases, log))
        try:
            launch_driver(driver, log)
        except ValueError as error:
            launch_error = str(
                error
            )  # Retain failed case details, but never turn launcher failure into success.
    text = log.read_text(errors="replace")
    results = validate_cases(text, cases)
    report = []
    for i, c in cases:
        for variant in (1, 2, 3):
            report.append(dict(index=i, variant=variant, **c, **results[(i, variant)]))
    after_hashes = hashes()
    (a.output / "provenance.json").write_text(
        json.dumps(dict(before=before_hashes, after=after_hashes), indent=2) + "\n"
    )
    (a.output / "results.json").write_text(json.dumps(report, indent=2) + "\n")
    failures = [r for r in report if r["failed"] or r["rc"]]
    for r in failures:
        print(f'FAIL {r["name"]} variant={r["variant"]} rc={r["rc"]}')
    print(
        f"{len(report)-len(failures)}/{len(report)} option/data cases passed; {len(failures)} failed; log: {log}"
    )
    if before_hashes != after_hashes:
        raise SystemExit("Build inputs changed during validation; rerun on a stable build")
    if failures or launch_error:
        raise SystemExit(1)
