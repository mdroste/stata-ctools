```text
 ████╗█████╗ ████╗  ████╗ ██╗  █████╗
██╔══╝╚═██╔╝██╔═██╗██╔═██╗██║  ██╔══╝
██║     ██║ ██║ ██║██║ ██║██║  █████╗
██║     ██║ ██║ ██║██║ ██║██║  ╚══██║
╚████╗  ██║ ╚████╔╝╚████╔╝████╗█████║
 ╚═══╝  ╚═╝  ╚═══╝  ╚═══╝ ╚═══╝╚════╝
 some really fast Stata programs
```

[![Build](https://github.com/mdroste/stata-ctools/actions/workflows/build.yml/badge.svg)](https://github.com/mdroste/stata-ctools/actions/workflows/build.yml)
![Version](https://img.shields.io/badge/version-1.7.2-blue)

**Please report problems and suggestions on [Issues](https://github.com/mdroste/stata-ctools/issues).**

## Overview

**ctools** is a suite of Stata programs that provides really fast drop-in replacements for many commonly-used Stata programs, sometimes with additional features. 

See [Compatibility](docs/COMPATIBILITY.md) for changed defaults and unsupported options, or browse the [command guides](docs/README.md).


## Installation

ctools requires Stata 14.1+, macOS 11+ (Apple Silicon or Intel), Windows 10/11 (x86-64), or Linux (x86-64). See [PLATFORMS.md](docs/development/PLATFORMS.md).

Install the current version from GitHub's `main` branch:
```stata
net install ctools, from("https://raw.githubusercontent.com/mdroste/stata-ctools/main/build") replace
```

Alternatively, you can install a recent stable version from SSC:
```stata
ssc install ctools, replace
```

You can manually install ctools by downloading the latest ZIP from [Releases](https://github.com/mdroste/stata-ctools/releases)
and copying its contents to a directory on your Stata [ADOPATH](https://www.stata.com/support/faqs/programming/search-path-for-ado-files/).

Once ctools is installed, the following command updates it to the latest release at any time:
```stata
ctools, update
```

Restart Stata after installation. See [installation and upgrades](docs/INSTALLATION.md) for additional installation info.


## Commands

Short names in parentheses run the same command. A dagger (†) marks an alternative.
See [Attribution](docs/ATTRIBUTION.md) for authors and reference versions and
[timings by command and dataset size](docs/benchmarks/readme_profile/results.md) for speedups.

| ctools | Replaces | What it does |
| :--- | :--- | :--- |
| [`cimport`](docs/commands/cimport.md) | `import`<br>[`pq`](https://github.com/jrothbaum/stata_parquet_io)† | Import text, Excel, Parquet, dBase, SAS, SPSS and shapefiles |
| [`cexport`](docs/commands/cexport.md) | `export`<br>[`pq`](https://github.com/jrothbaum/stata_parquet_io)† | Export text, Excel, Parquet, dBase, SAS, SPSS and shapefiles |
| [`csort`](docs/commands/csort.md) | `sort` | Sort the dataset |
| [`cmerge`](docs/commands/cmerge.md) | `merge`<br>[`join`](https://github.com/sergiocorreia/ftools)† | Merge (join) datasets |
| [`cappend`](docs/commands/cappend.md) | `append` | Append datasets on disk |
| [`cjoinby`](docs/commands/cjoinby.md) | `joinby` | All pairwise combinations within groups |
| [`crangejoin`](docs/commands/crangejoin.md) | [`rangejoin`](https://ideas.repec.org/c/boc/bocode/s458162.html) | Join observations within inclusive intervals |
| [`creshape`](docs/commands/creshape.md) | `reshape`<br>[`greshape`](https://github.com/mcaceresb/stata-gtools)† | Wide to long and back |
| [`ccollapse`](docs/commands/ccollapse.md) | `collapse`<br>[`gcollapse`](https://github.com/mcaceresb/stata-gtools)† | Dataset of summary statistics |
| [`cstatsby`](docs/commands/cstatsby.md) | `statsby` | Collect a command's results for each group |
| [`cegen`](docs/commands/cegen.md) | `egen`<br>[`gegen`](https://github.com/mcaceresb/stata-gtools)† | Extensions to `generate` |
| [`cgenerate`](docs/commands/cgenerate.md) (`cgen`) | `generate` | Create a variable from an expression |
| [`creplace`](docs/commands/creplace.md) | `replace` | Replace values of a variable |
| [`crangestat`](docs/commands/crangestat.md) | [`rangestat`](https://ideas.repec.org/c/boc/bocode/s458161.html) | Statistics over ranges of observations |
| [`csummarize`](docs/commands/csummarize.md) (`csu`, `csum`, `csumm`) | `summarize` | Summary statistics, including `detail` |
| [`cdistinct`](docs/commands/cdistinct.md) | [`distinct`](https://doi.org/10.1177/1536867X231212454)<br>[`gdistinct`](https://github.com/mcaceresb/stata-gtools)† | Report distinct values |
| [`cencode`](docs/commands/cencode.md) | `encode` | String to labeled numeric |
| [`cdecode`](docs/commands/cdecode.md) | `decode` | Labeled numeric to string |
| [`cdestring`](docs/commands/cdestring.md) | `destring` | String to numeric |
| [`csplit`](docs/commands/csplit.md) | `split` | Split strings into fields |
| [`cinterpolate`](docs/commands/cinterpolate.md) | `ipolate`<br>[`cipolate`](https://ideas.repec.org/c/boc/bocode/s426202.html) | Linear and local cubic interpolation |
| [`ctsfill`](docs/commands/ctsfill.md) | `tsfill` | Fill in gaps in time-series and panel data |
| [`cwinsor`](docs/commands/cwinsor.md) | [`winsor2`](https://ideas.repec.org/c/boc/bocode/s457765.html)<br>[`gstats winsor`](https://github.com/mcaceresb/stata-gtools) | Winsorize variables |
| [`csample`](docs/commands/csample.md) | `sample` | Sample without replacement |
| [`cbsample`](docs/commands/cbsample.md) | `bsample` | Sample with replacement |
| [`cineq`](docs/commands/cineq.md) | [`ineqdeco`](https://ideas.repec.org/c/boc/bocode/s366002.html)<br>[`ineqdec0`](https://ideas.repec.org/c/boc/bocode/s366007.html) | Inequality measures, shares, Lorenz ordinates, decompositions |
| [`cbinscatter`](docs/commands/cbinscatter.md) | [`binscatter`](https://github.com/michaelstepner/binscatter)<br>`binscatter2`†<br>[`binsreg`](https://github.com/nppackages/binsreg) | Binned scatter plots |
| [`cqreg`](docs/commands/cqreg.md) | `qreg` | Quantile regression |
| [`cregress`](docs/commands/cregress.md) (`creg`) | `regress`<br>`areg` | Linear regression with optional absorbed fixed effects |
| [`clogistic`](docs/commands/clogistic.md) | `logit` | Logistic regression |
| [`cprobit`](docs/commands/cprobit.md) | `probit` | Probit regression |
| [`creghdfe`](docs/commands/creghdfe.md) | [`reghdfe`](https://github.com/sergiocorreia/reghdfe)<br>`fereg`†<br>[`xhdfe`](https://github.com/reisportela/xhdfe-xfe)† | OLS with multi-way fixed effects |
| [`civreghdfe`](docs/commands/civreghdfe.md) | [`ivreghdfe`](https://github.com/sergiocorreia/ivreghdfe) | 2SLS/GMM with multi-way fixed effects |
| [`cppmlhdfe`](docs/commands/cppmlhdfe.md) | [`ppmlhdfe`](https://github.com/sergiocorreia/ppmlhdfe)<br>`feppml`† | PPML with multi-way fixed effects |
| [`chdfe`](docs/commands/chdfe.md) | [`hdfe`](https://ideas.repec.org/c/boc/bocode/s457985.html) | Partial fixed effects out of variables |
| [`cpsmatch`](docs/commands/cpsmatch.md) | [`psmatch2`](https://ideas.repec.org/c/boc/bocode/s432001.html) | Propensity score matching |
| [`cgeonear`](docs/commands/cgeonear.md) | [`geonear`](https://ideas.repec.org/c/boc/bocode/s457146.html)<br>[`geodist`](https://ideas.repec.org/c/boc/bocode/s457147.html) | Nearest neighbors and geodetic distances |
| [`cfuzzyjoin`](docs/commands/cfuzzyjoin.md) | [`reclink`](https://ideas.repec.org/c/boc/bocode/s456876.html)<br>[`matchit`](https://ideas.repec.org/c/boc/bocode/s457992.html)<br>[`strgroup`](https://ideas.repec.org/c/boc/bocode/s457151.html) | Fuzzy record linkage, similarity joins, groups of similar strings |
| [`csql`](docs/commands/csql.md) | [`parqit`](https://github.com/reisportela/parqit)† | SQL through [DuckDB](https://duckdb.org) on data in memory, frames, and Parquet, CSV, JSON and `.dta` files |

† Alternative that ctools does not reimplement. Most are timed for comparison.


## Speed Improvements

<p align="center"><img src="docs/benchmarks/readme_profile/speedups.svg" alt="Speedup ranges for ctools commands relative to each benchmark comparison" width="760"></p>

Each bar spans the smallest and largest ratios of reference time to ctools time across the
synthetic workloads. Labels round the endpoints outward. Below 1× the reference command
was faster. The `csql` comparison counts
nonmissing values by firm using SQL and Stata’s `collapse (count)`.
See the [full speedup table](docs/benchmarks/readme_profile/results.md) and
[benchmark methods](docs/performance/README.md).


## Documentation

See the [documentation index](docs/README.md) for command guides, development and validation.

- [Command features](docs/FEATURES.md), [usage examples](docs/USAGE.md), and Stata's `help <command>`.
- [Compatibility and limitations](docs/COMPATIBILITY.md), including supported options and numerical differences.
- [Attribution](docs/ATTRIBUTION.md) lists the original commands, their authors, and the versions used for comparison.
- [Installation and building from source](docs/INSTALLATION.md) and the [developer guide](docs/development/README.md).


## Authorship

Almost all of the code for ctools was written by AI coding agents. Most of ctools was written in January 2026 by a combination of Claude Opus 4.5 and ChatGPT 5.2. More recent improvements have been written by successive models up to and including Claude Fable 5.2 / Opus 5.6, Gemini 4 Neon, and ChatGPT 6/6.2/6.3 Astra/Sol.


## Thanks

ctools builds on the work of the many authors listed below who have graciously provided their programs and code freely online. See [Attribution](docs/ATTRIBUTION.md) for the references to cite.

- Sergio Correia for [ftools](https://github.com/sergiocorreia/ftools), [reghdfe](https://github.com/sergiocorreia/reghdfe) (with Noah Constantine), [ivreghdfe](https://github.com/sergiocorreia/ivreghdfe) (with Lars Vilhuber), and [hdfe](https://ideas.repec.org/c/boc/bocode/s457985.html), as well as tons of helpful comments and suggestions
- Sergio Correia, Paulo Guimarães, and Thomas Zylkin for [ppmlhdfe](https://github.com/sergiocorreia/ppmlhdfe)
- Mauricio Caceres Bravo for [gtools](https://github.com/mcaceresb/stata-gtools) and invaluable contributions to [cowsay](https://github.com/mdroste/stata-cowsay)
- Christopher (Kit) Baum, Mark E Schaffer, and Steven Stillman for [ivreg2](https://ideas.repec.org/c/boc/bocode/s425401.html)
- Frank Kleibergen, Mark E Schaffer, and Frank Windmeijer for [ranktest](https://ideas.repec.org/c/boc/bocode/s456865.html)
- David Roodman for [boottest](https://ideas.repec.org/c/boc/bocode/s458121.html)
- Gary Longton and Nicholas J. Cox for [distinct](https://ideas.repec.org/c/boc/bocode/s424201.html)
- Robert Picard, Nicholas J. Cox, and Roberto Ferrer for [rangestat](https://ideas.repec.org/c/boc/bocode/s458161.html)
- Nicholas J. Cox for [cipolate](https://ideas.repec.org/c/boc/bocode/s426202.html), for Stata's official `split` and `destring`, which the Stata manual credits to him, and for many of the official `egen` functions
- Robert Picard for [rangejoin](https://ideas.repec.org/c/boc/bocode/s458162.html), [geonear](https://ideas.repec.org/c/boc/bocode/s457146.html) and [geodist](https://ideas.repec.org/c/boc/bocode/s457147.html)
- Michael Blasnik for [reclink](https://ideas.repec.org/c/boc/bocode/s456876.html)
- Julio D. Raffo for [matchit](https://ideas.repec.org/c/boc/bocode/s457992.html) and freqindex
- Julian Reif for [strgroup](https://ideas.repec.org/c/boc/bocode/s457151.html)
- Edwin Leuven and Barbara Sianesi for [psmatch2](https://ideas.repec.org/c/boc/bocode/s432001.html)
- Yujun Lian for [winsor2](https://ideas.repec.org/c/boc/bocode/s457765.html)
- Stephen P. Jenkins for [ineqdeco](https://ideas.repec.org/c/boc/bocode/s366002.html) and [ineqdec0](https://ideas.repec.org/c/boc/bocode/s366007.html), and Ben Jann for `pshare` and `lorenz`, whose definitions of shares and Lorenz ordinates `cineq` follows
- Michael Stepner and Jessica Laird for [binscatter](https://michaelstepner.com/binscatter/)
- Matias D. Cattaneo, Richard K. Crump, Max H. Farrell, and Yingjie Feng for [binsreg](https://github.com/nppackages/binsreg)
- Patrick Kofod Mogensen, Vincent Arel-Bundock, and the other developers of [QuantileRegressions.jl](https://github.com/pkofod/QuantileRegressions.jl), whose interior-point code `cqreg` adapts, and Daniel Morillo, Roger Koenker, and Paul Eilers, who wrote the code it comes from
- Rasmus Kyng and Sushant Sachdeva for the approximate Cholesky factorization of graph Laplacians, and Daniel Spielman and the other authors of [Laplacians.jl](https://github.com/danspielman/Laplacians.jl), whose version of it the fixed-effects solver adapts for poorly connected graphs
- StataCorp for the official Stata commands that ctools reimplements, including `sort`, `merge`, `joinby`, `reshape`, `collapse`, `egen`, `encode` and `decode`
- Jeroen Weesie, on whose `reshape` enhancement (*Stata Technical Bulletin* dm48) Stata's `reshape` is partly based, and David Clayton and Michael Hills for `egen`'s `cut()`, as credited in the Stata manual
- Mark Raasveldt, Hannes Mühleisen, and the DuckDB contributors for [DuckDB](https://duckdb.org), which runs the queries of `csql`
- Miguel Portela, Rute Costa, Paulo Guimarães, and Marta Silva for [parqit](https://github.com/reisportela/parqit), which also runs DuckDB inside Stata and does much of what `csql` does
- Michael Axtmann, Sascha Witt, Daniel Ferizovic, and Peter Sanders for the [In-place Parallel Super Scalar Samplesort (IPS⁴o)](https://github.com/SaschaWitt/ips4o) sorting algorithm.
- Gene Myers, Heikki Hyyrö, and Esko Ukkonen for the edit-distance algorithms used in `cfuzzyjoin group`.


## License

Project code is [MIT-licensed](LICENSE). The distribution includes [third-party notices](docs/licenses/THIRD_PARTY_NOTICES) for the libraries compiled into the plugins; after `net install`, `help ctools##licenses` shows both texts.


## Contributing

Contributions are welcome. Please open an [Issue](https://github.com/mdroste/stata-ctools/issues) or submit a pull request.
