# Check command options

Complete the [test setup](../tests/README.md#before-you-start), then run:

```sh
pytest tests/test_options.py
```

To check one command and its options, replace `cencode` below:

```sh
pytest tests -k cencode
```

Most options are tested by comparing the results with those of the original
command; they are listed under **Compared**. **Other checks** lists the rest
and how each is tested: *behavior* (the test checks what the option does),
*error* (the test checks the error the option gives) or *unsupported* (the
test checks that ctools exits with an error for an option it does not
implement).

| Command | Compared | Other checks |
|---|---|---|
| `cbinscatter` | `nquantiles`, `controls`, `absorb`, `by`, `linetype`, `discrete`, `genxq`, `reportreg`, `nograph`, `verbose`, `method`, `threads`, `title`, `ytitle`, `xtitle`, `legend`, `colors`, `msymbols`, `mlabels`, `medians`, `noaddmean`, `rd`, `xq`, `mcolors`, `lcolors`, `savegraph`, `randvar`, `randcut`, `randn`, `nbins`, `create_xq`, `x_q`, `symbols`, `unique` | `savedata` (behavior) |
| `cbsample` | `strata`, `cluster`, `idcluster`, `verbose`, `threads` | `weight` (behavior) |
| `ccollapse` | `by`, `cw`, `fast`, `clabel`, `frame`, `verbose`, `threads` | — |
| `cdecode` | `generate`, `replace`, `maxlength`, `verbose`, `threads` | — |
| `cdestring` | `generate`, `replace`, `ignore`, `force`, `float`, `percent`, `dpcomma`, `verbose`, `threads` | — |
| `cdistinct` | `missing`, `abbrev`, `joint`, `minimum`, `maximum`, `width`, `sort`, `sort2`, `verbose`, `threads` | — |
| `cegen` | `by`, `threads`, `verbose`, `missing`, `p`, `autotype`, `altdef`, `weights`, `percentiles`, `nquantiles`, `cutpoints`, `mean`, `sd`, `std`, `prop`, `field`, `track`, `unique`, `suffix`, `minmode`, `maxmode`, `nummode`, `block`, `from`, `to`, `strok`, `values`, `label`, `lname`, `truncate`, `replace`, `at`, `group`, `icodes`, `t`, `nomiss`, `punct`, `decode`, `maxlength`, `format`, `head`, `last`, `tail`, `trim` | — |
| `cencode` | `generate`, `replace`, `label`, `noextend`, `verbose`, `threads` | — |
| `cexport` | `delimiter`, `novarnames`, `quote`, `noquoteif`, `replace`, `datafmt`, `datestring`, `nolabel`, `verbose`, `mmap`, `nofsync`, `direct`, `prefault`, `crlf`, `noparallel`, `threads`, `sheet`, `firstrow`, `cell`, `missing`, `keepcellfmt`, `sheetmodify`, `sheetreplace`, `locale`, `novallabels`, `rename`, `vallabfile`, `version`, `origdbfdate`, `shx`, `id` | `compression` (behavior), `rowgroupsize` (behavior), `nometadata` (behavior) |
| `cfuzzyjoin` | `generate`, `threshold`, `first`, `normalize`, `noclean`, `force`, `verbose`, `threads`, `idusing`, `txtusing`, `similmethod`, `weights`, `wgtfile`, `score`, `flag`, `diagnose`, `stopwordsauto`, `swthreshold`, `override`, `keepmata`, `time`, `idmaster`, `gen`, `wmatch`, `wnomatch`, `exclude`, `uvarlist`, `minscore`, `minbigram`, `orblock`, `required`, `_merge`, `uprefix`, `exactstr`, `debug` | `byvars` (behavior) |
| `cgeonear` | `neighbors`, `miles`, `ellipsoid`, `a`, `f`, `ignoreself`, `radius`, `nearcount`, `genstub`, `report`, `maxbases`, `wide`, `long`, `ops`, `within`, `limit`, `verbose`, `threads`, `generate`, `sphere`, `maxiter` | — |
| `chdfe` | `absorb`, `generate`, `sample`, `clear`, `keepids`, `keepvars`, `clustervars`, `verbose`, `tolerance`, `poolsize`, `acceleration`, `transform`, `dofadjustments`, `groupvar`, `keepsingletons`, `threads` | `version` (behavior), `verbosity` (behavior), `timeit` (behavior), `maxiterations` (behavior) |
| `cimport` | `delimiters`, `varnames`, `clear`, `case`, `encoding`, `bindquotes`, `stripquotes`, `rowrange`, `colrange`, `verbose`, `threads`, `asfloat`, `asdouble`, `numericcols`, `stringcols`, `decimalseparator`, `groupseparator`, `maxquotedrows`, `emptylines`, `parselocale`, `charset`, `favorstrfixed`, `collapsedelimiters`, `tempdta`, `allstring`, `sheet`, `cellrange`, `firstrow`, `describe`, `locale`, `bcat`, `vlabfile`, `zsav`, `novallabels`, `member`, `allstringfmt` | `snapshot` (behavior), `fast` (behavior), `detail` (error) |
| `cineq` | `by`, `bygroup`, `stats`, `welfare`, `summarize`, `nonpositive`, `lorenz`, `glorenz`, `shares`, `sumdist`, `noprint`, `format`, `threads`, `verbose` | `sgini` (behavior), `sources` (behavior), `graph` (behavior), `reps` (behavior), `seed` (behavior), `cluster` (behavior), `strata` (behavior), `level` (behavior), `percentile` (behavior), `saving` (behavior), `clear` (behavior), `frame` (behavior) |
| `cinterpolate` | `generate`, `by`, `epolate`, `verbose`, `threads`, `compat` | `cubic` (behavior) |
| `civreghdfe` | `first`, `ffirst`, `rf`, `sfirst`, `level`, `noheader`, `nofooter`, `eform`, `plus`, `noomitted`, `vsquish`, `noemptycells`, `baselevels`, `allbaselevels`, `absorb`, `vce`, `fevce`, `robust`, `cluster`, `tolerance`, `maxiter`, `iterate`, `verbose`, `small`, `liml`, `fuller`, `kclass`, `gmm2s`, `cue`, `coviv`, `bw`, `kernel`, `dkraay`, `kiefer`, `center`, `b0`, `residuals`, `residuals2`, `noconstant`, `nooutput`, `title`, `subtitle`, `depname`, `noid`, `orthog`, `endogtest`, `redundant`, `partial`, `fwl`, `dofminus`, `sdofminus`, `nopartialsmall`, `omitted`, `savefirst`, `savefprefix`, `saverf`, `saverfprefix`, `savesfirst`, `smatrix`, `wmatrix`, `threads`, `coeflegend`, `cformat`, `nocollin`, `dofadjustments`, `keepsingletons`, `psd0`, `psda`, `tvar`, `ivar`, `bvclean`, `fvall`, `fvsep`, `useqr`, `technique`, `transform`, `acceleration`, `preconditioner`, `prune`, `nosample`, `poolsize`, `groupvar`, `timeit`, `nowarn` | `dropfirst` (behavior), `droprf` (behavior), `dropsfirst` (behavior), `nowildtable` (behavior), `savesfprefix` (behavior), `civrerun` (behavior), `civcollin` (behavior), `civecollin` (behavior), `civdups` (behavior), `civnofv` (behavior), `noreturn` (behavior), `civaux` (behavior), `sw` (unsupported) |
| `civreghdfe_p` | `score`, `xb`, `stdp`, `residuals`, `xbd`, `d`, `dresiduals` | — |
| `cjoinby` | `unmatched`, `nolabel`, `update`, `replace`, `_merge`, `verbose`, `threads` | `snapshot` (behavior), `fast` (behavior) |
| `cmerge` | `keep`, `assert`, `generate`, `nogenerate`, `keepusing`, `sorted`, `force`, `noreport`, `verbose`, `nolabels`, `nonotes`, `update`, `replace`, `preserve_order`, `threads`, `tempdta`, `debug` | `snapshot` (behavior), `fast` (behavior) |
| `cppmlhdfe` | `absorb`, `vce`, `fevce`, `verbose`, `tolerance`, `iterate`, `threads`, `exposure`, `offset`, `irlstolerance`, `irlsmaxiter`, `septolerance`, `dofadjustments`, `d`, `d2`, `noabsorb`, `keepsingletons`, `groupvar`, `cluster`, `maxiterations`, `itolerance`, `separation`, `eform`, `irr`, `nolog`, `timeit`, `guess`, `standardize_data`, `min_ok`, `use_exact_solver`, `use_exact_partial`, `use_heuristic_tol`, `start_inner_tol`, `remove_collinear_variables`, `use_step_halving`, `step_halving_memory`, `max_step_halving`, `mu_tol`, `relu_tol`, `relu_zero_tol`, `relu_maxiter`, `relu_strict`, `relu_accelerate`, `simplex_tol`, `simplex_maxiter`, `tagsep`, `zvarname`, `acceleration`, `transform`, `poolsize`, `btol`, `conlim`, `r2`, `target_inner_tol`, `relu_debug`, `condition`, `rre`, `algorithm`, `slopemethod` | `nowildtable` (behavior), `relu_report_r2` (behavior), `prune` (behavior) |
| `cppmlhdfe_p` | `scores`, `xb`, `xbd`, `d`, `mu`, `eta`, `stdp`, `anscombe`, `deviance`, `pearson`, `response`, `working` | `cooksd` (unsupported), `hat` (unsupported), `likelihood` (unsupported) |
| `cpsmatch` | `outcome`, `pscore`, `logit`, `probit`, `index`, `odds`, `quietly`, `neighbor`, `caliper`, `radius`, `kernel`, `llr`, `kerneltype`, `bwidth`, `mahalanobis`, `w`, `common`, `trim`, `noreplacement`, `ties`, `descending`, `ate`, `ai`, `samplevar`, `altvariance`, `debug`, `warnings`, `verbose`, `threads` | `spline` (behavior), `nknots` (behavior) |
| `cqreg` | `level`, `quantile`, `vce`, `denmethod`, `bwmethod`, `verbose`, `tolerance`, `maxiter`, `nopreprocess`, `threads`, `nolog`, `log`, `wlsiter`, `iterate`, `trace` | `absorb` (unsupported) |
| `crangejoin` | `by`, `keepusing`, `prefix`, `suffix`, `all`, `verbose`, `threads` | `snapshot` (behavior), `fast` (behavior) |
| `crangestat` | `interval`, `by`, `excludeself`, `casewise`, `describe`, `local`, `nocheck`, `verbose`, `threads` | `excludeby` (behavior), `snapshot` (behavior), `fast` (behavior) |
| `creghdfe` | `absorb`, `noabsorb`, `vce`, `fevce`, `cluster`, `verbose`, `tolerance`, `iterate`, `nostandardize`, `dofadjustments`, `groupvar`, `threads`, `quad`, `noconstant`, `keepsingletons`, `noheader`, `notable`, `nofootnote`, `technique`, `transform`, `acceleration`, `preconditioner`, `prune`, `poolsize`, `compact`, `parallel`, `fastregress`, `group_id`, `individual_id`, `aggregation` | `snapshot` (behavior), `fast` (behavior), `nowildtable` (behavior), `nosample` (behavior), `timeit` (behavior), `nowarn` (behavior), `version` (error), `nopartialout` (unsupported), `noregress` (unsupported), `keepmata` (unsupported), `varlist_is_touse` (unsupported) |
| `creghdfe_p` | `score`, `xb`, `stdp`, `residuals`, `d`, `xbd`, `dresiduals` | — |
| `creplace` | `nopromote` | — |
| `creshape` | `i`, `j`, `string` | `atwl` (behavior), `favor` (behavior), `verbose` (behavior), `threads` (behavior) |
| `csample` | `count`, `by`, `verbose`, `threads` | `pduplicates` (behavior) |
| `csort` | `verbose`, `algorithm`, `stream`, `threads`, `nosortedby`, `nostream`, `stable` | `compat` (behavior) |
| `csplit` | `generate`, `notrim`, `parse`, `destring`, `force`, `float`, `ignore`, `percent`, `limit`, `verbose`, `threads` | — |
| `csql` | — | `query` (behavior), `file` (behavior), `clear` (behavior), `saving` (behavior), `rows` (behavior), `database` (behavior), `readonly` (behavior), `memory` (behavior), `tempdir` (behavior), `nolabel` (behavior), `nodatetime` (behavior), `strl` (behavior), `library` (behavior), `threads` (behavior), `verbose` (behavior), `install` (behavior), `replace` (behavior), `from` (behavior), `version` (behavior), `close` (behavior), `generate` (behavior), `frame` (behavior), `scalar` (behavior), `local` (behavior), `matrix` (behavior), `args` (behavior), `explain` (behavior), `noprogress` (behavior) |
| `ctools` | — | `version` (behavior), `environment_check` (behavior), `verbose` (behavior), `update` (behavior), `force` (behavior), `threads` (behavior), `permanently` (behavior) |
| `ctsfill` | `full`, `generate`, `verbose`, `threads`, `restore` | — |
| `cwinsor` | `replace`, `p`, `prefix`, `suffix`, `generate`, `compat`, `by`, `trim`, `cuts`, `q`, `label`, `nomissing`, `verbose`, `threads`, `compress`, `forcestrl`, `benchmark`, `benchmarklevel`, `hashmethod`, `oncollision` | `snapshot` (behavior), `fast` (behavior) |
