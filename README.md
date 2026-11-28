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
![Version](https://img.shields.io/badge/version-1.4.0-blue)

**Please report problems and suggestions on [Issues](https://github.com/mdroste/stata-ctools/issues).**

## Overview

**ctools** provides really fast drop-in replacements for common Stata programs. The syntax of ctools is largely unchanged from the commands they replace, sometimes with additional features; see the [compatibility table](docs/COMPATIBILITY.md).

Except for `csql`, each ctools command reimplements an existing Stata command and is pinned to one version of it. [Attribution](docs/ATTRIBUTION.md) lists each original command, its authors, and the pinned version. The same information appears in each command's help file.

### Commands

<p align="center"><img src="docs/benchmarks/readme_profile/speedups.svg" alt="Speedup of each ctools command over the commands it replaces" width="760"></p>

<sub>Each bar spans the smallest to largest speedup over every case benchmarked for that command (different options, file formats and data shapes) on 1M, 10M and 25M observations of 20 mixed-type variables. Speedups above 1,000× are shown as >1,000×. The fuzzy-join commands were timed on their own workload of 1,000–5,000 observations, described on their command page, since they compare every pair of strings. Your mileage may vary. See [benchmark details and results](docs/performance/README.md).</sub>

Each ctools command reimplements the commands next to it, except where marked †. See [Attribution](docs/ATTRIBUTION.md) for authors and pinned versions.

| ctools | Replaces | What it does |
| :--- | :--- | :--- |
| [`cimport`](docs/commands/cimport.md) | `import`<br>[`pq`](https://github.com/jrothbaum/stata_parquet_io)† | Import text, Excel, Parquet, dBase, SAS, SPSS and shapefiles |
| [`cexport`](docs/commands/cexport.md) | `export`<br>[`pq`](https://github.com/jrothbaum/stata_parquet_io)† | Export text, Excel, Parquet, dBase, SAS, SPSS and shapefiles |
| [`csort`](docs/commands/csort.md) | `sort`<br>[`hashsort`](https://github.com/mcaceresb/gtools)†<br>[`fsort`](https://github.com/sergiocorreia/ftools)† | Sort the dataset |
| [`cmerge`](docs/commands/cmerge.md) | `merge`<br>[`fmerge`](https://github.com/sergiocorreia/ftools)†<br>[`join`](https://github.com/sergiocorreia/ftools)† | Merge (join) datasets |
| [`cjoinby`](docs/commands/cjoinby.md) | `joinby` | All pairwise combinations within groups |
| [`crangejoin`](docs/commands/crangejoin.md) | [`rangejoin`](https://ideas.repec.org/c/boc/bocode/s458162.html) | Join observations within inclusive intervals |
| [`creshape`](docs/commands/creshape.md) | `reshape`<br>[`greshape`](https://github.com/mcaceresb/gtools)†<br>[`fastreshape`](https://github.com/mdroste/stata-fastreshape)† | Wide to long and back |
| [`ccollapse`](docs/commands/ccollapse.md) | `collapse`<br>[`gcollapse`](https://github.com/mcaceresb/gtools)†<br>[`fcollapse`](https://github.com/sergiocorreia/ftools)† | Dataset of summary statistics |
| [`cegen`](docs/commands/cegen.md) | `egen`<br>[`gegen`](https://github.com/mcaceresb/gtools)†<br>[`fegen`](https://github.com/sergiocorreia/ftools)† | Extensions to `generate` |
| [`crangestat`](docs/commands/crangestat.md) | [`rangestat`](https://ideas.repec.org/c/boc/bocode/s458161.html)<br>[`asrol`](https://ideas.repec.org/c/boc/bocode/s458075.html)† | Statistics over ranges of observations |
| [`cdistinct`](docs/commands/cdistinct.md) | [`distinct`](https://doi.org/10.1177/1536867X231212454)<br>[`gdistinct`](https://github.com/mcaceresb/gtools)† | Report distinct values |
| [`cencode`](docs/commands/cencode.md) | `encode` | String to labeled numeric |
| [`cdecode`](docs/commands/cdecode.md) | `decode` | Labeled numeric to string |
| [`cdestring`](docs/commands/cdestring.md) | `destring` | String to numeric |
| [`csplit`](docs/commands/csplit.md) | `split` | Split strings into fields |
| [`cinterpolate`](docs/commands/cinterpolate.md) | `ipolate`<br>[`cipolate`](https://ideas.repec.org/c/boc/bocode/s426202.html)<br>[`mipolate`](https://ideas.repec.org/c/boc/bocode/s458070.html)† | Linear and local cubic interpolation |
| [`ctsfill`](docs/commands/ctsfill.md) | `tsfill` | Fill in gaps in time-series and panel data |
| [`cwinsor`](docs/commands/cwinsor.md) | [`winsor2`](https://ideas.repec.org/c/boc/bocode/s457765.html)<br>[`gstats winsor`](https://github.com/mcaceresb/gtools) | Winsorize variables |
| [`csample`](docs/commands/csample.md) | `sample` | Sample without replacement |
| [`cbsample`](docs/commands/cbsample.md) | `bsample` | Sample with replacement |
| [`cineq`](docs/commands/cineq.md) | [`ineqdeco`](https://ideas.repec.org/c/boc/bocode/s366002.html)<br>[`ineqdec0`](https://ideas.repec.org/c/boc/bocode/s366007.html) | Inequality measures, shares, Lorenz ordinates, decompositions |
| [`cbinscatter`](docs/commands/cbinscatter.md) | [`binscatter`](https://github.com/michaelstepner/binscatter)<br>`binscatter2`†<br>[`binsreg`](https://github.com/nppackages/binsreg) | Binned scatter plots |
| [`cqreg`](docs/commands/cqreg.md) | `qreg`<br>[`qrprocess`](https://ideas.repec.org/c/boc/bocode/s458763.html)† | Quantile regression |
| [`creghdfe`](docs/commands/creghdfe.md) | [`reghdfe`](https://github.com/sergiocorreia/reghdfe)<br>`fereg`†<br>[`reghdfejl`](https://github.com/droodman/reghdfejl)†<br>[`gregress`](https://github.com/mcaceresb/gtools)† | OLS with multi-way fixed effects |
| [`civreghdfe`](docs/commands/civreghdfe.md) | [`ivreghdfe`](https://github.com/sergiocorreia/ivreghdfe)<br>[`givregress`](https://github.com/mcaceresb/gtools)† | 2SLS/GMM with multi-way fixed effects |
| [`cppmlhdfe`](docs/commands/cppmlhdfe.md) | [`ppmlhdfe`](https://github.com/sergiocorreia/ppmlhdfe)<br>`feppml`†<br>[`gpoisson`](https://github.com/mcaceresb/gtools)† | PPML with multi-way fixed effects |
| [`chdfe`](docs/commands/chdfe.md) | [`hdfe`](https://ideas.repec.org/c/boc/bocode/s457985.html) | Partial fixed effects out of variables |
| [`cpsmatch`](docs/commands/cpsmatch.md) | [`psmatch2`](https://ideas.repec.org/c/boc/bocode/s432001.html)<br>[`kmatch`](https://github.com/benjann/kmatch)† | Propensity score matching |
| [`cgeonear`](docs/commands/cgeonear.md) | [`geonear`](https://ideas.repec.org/c/boc/bocode/s457146.html)<br>[`geodist`](https://ideas.repec.org/c/boc/bocode/s457147.html) | Nearest neighbors and geodetic distances |
| [`cfuzzyjoin`](docs/commands/cfuzzyjoin.md) | [`reclink`](https://ideas.repec.org/c/boc/bocode/s456876.html)<br>[`matchit`](https://ideas.repec.org/c/boc/bocode/s457992.html)<br>[`strgroup`](https://ideas.repec.org/c/boc/bocode/s457151.html) | Fuzzy record linkage, similarity joins, groups of similar strings |
| [`csql`](docs/commands/csql.md) | [`parqit`](https://github.com/reisportela/parqit)† | SQL through [DuckDB](https://duckdb.org) on data in memory, frames, and Parquet, CSV, JSON and `.dta` files |

Stata built-in commands are plain; community-contributed commands link to their source.
† Alternative shown for comparison only; ctools does not reimplement it. `parqit` also runs DuckDB inside Stata, through Stata-style commands rather than SQL; the two have not been timed against each other.

## Installation

ctools requires Stata 14.1+, macOS 11 or later (Apple Silicon or Intel), Windows 10 or
later (x86-64), or x86-64 Linux with glibc 2.17 or later. See [PLATFORMS.md](docs/development/PLATFORMS.md).

You can install the latest version of ctools from this GitHub repository within Stata:
```stata
net install ctools, from("https://raw.githubusercontent.com/mdroste/stata-ctools/main/build") replace
```

Alternatively, you can install a recent stable version from SSC:
```stata
ssc install ctools, replace
```

For a drag-and-drop installation, download `ctools-<version>.zip` from
[GitHub Releases](https://github.com/mdroste/stata-ctools/releases), unzip it,
and copy its contents into a directory on your Stata
[ADOPATH](https://www.stata.com/support/faqs/programming/search-path-for-ado-files/)
(for example, PERSONAL, whose location is shown by `sysdir`). The ZIP includes
all ado and help files and all four platform plugins; Stata selects the right
plugin automatically. Restart Stata after replacing an installed plugin.

Once ctools is installed, you can update to the latest version by either reinstalling from GitHub or running the following command within Stata:
```stata
ctools, update
```
This checks GitHub for the latest release and installs it if it is newer than
your version.

## Documentation

See the [documentation index](docs/README.md) for command guides, development and validation.

- [Command features](docs/FEATURES.md), [usage examples](docs/USAGE.md), and Stata's `help <command>`.
- [Compatibility and limitations](docs/COMPATIBILITY.md), including supported options and numerical differences.
- [Attribution](docs/ATTRIBUTION.md): the original command behind each ctools command, its authors, and the pinned version.
- [Installation and building from source](docs/INSTALLATION.md) and the [developer guide](docs/development/README.md).

## Authorship

99.9% of this code was written by AI. Most of the package was written in January 2026 by Claude Opus 4.5 and ChatGPT 5.2, back when it was still surprising for programs to be written like this. More recent bugfixes and improvements were written by Claude Fable 5.1, Claude Opus 5.5, and GPT 6.0/6.1 Astra/Sol.


## Thanks

ctools reimplements commands written by the people below, and builds on their work. See [Attribution](docs/ATTRIBUTION.md) for the references to cite.

- Sergio Correia for [ftools](https://github.com/sergiocorreia/ftools), [reghdfe](https://github.com/sergiocorreia/reghdfe) (with Noah Constantine), [ivreghdfe](https://github.com/sergiocorreia/ivreghdfe) (with Lars Vilhuber), and [hdfe](https://ideas.repec.org/c/boc/bocode/s457985.html), as well as tons of helpful comments and suggestions
- Sergio Correia, Paulo Guimarães, and Thomas Zylkin for [ppmlhdfe](https://github.com/sergiocorreia/ppmlhdfe)
- Mauricio Caceres Bravo for [gtools](https://github.com/mcaceresb/gtools) and invaluable contributions to [cowsay](https://github.com/mdroste/stata-cowsay)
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
- StataCorp for the official Stata commands that ctools reimplements, including `sort`, `merge`, `joinby`, `reshape`, `collapse`, `egen`, `encode` and `decode`
- Jeroen Weesie, on whose `reshape` enhancement (*Stata Technical Bulletin* dm48) Stata's `reshape` is partly based, and David Clayton and Michael Hills for `egen`'s `cut()`, as credited in the Stata manual
- Mark Raasveldt, Hannes Mühleisen, and the DuckDB contributors for [DuckDB](https://duckdb.org), which runs the queries of `csql`
- Miguel Portela, Rute Costa, Paulo Guimarães, and Marta Silva for [parqit](https://github.com/reisportela/parqit), which also runs DuckDB inside Stata and does much of what `csql` does
- Michael Axtmann, Sascha Witt, Daniel Ferizovic, and Peter Sanders for the [In-place Parallel Super Scalar Samplesort (IPS⁴o)](https://github.com/SaschaWitt/ips4o) sorting algorithm.
- Gene Myers, Heikki Hyyrö, and Esko Ukkonen for the edit-distance algorithms used in `cfuzzyjoin group`.


## License

Project code is [MIT-licensed](LICENSE). The distribution includes [third-party notices](docs/licenses/THIRD_PARTY_NOTICES) for the libraries compiled into the plugins; after `net install`, `help ctools_licenses` shows both texts.


## Contributing

Contributions are welcome. Please open an [Issue](https://github.com/mdroste/stata-ctools/issues) or submit a pull request.
