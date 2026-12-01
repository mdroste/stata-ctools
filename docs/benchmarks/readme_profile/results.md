| Stata command | ctools command | Case | Observations | Stata (s) | ctools (s) | Speedup |
|---|---|---|---:|---:|---:|---:|
| `export` | `cexport` |  | 1,000,000 | 4.297 | 0.069 | 62.28× |
| `export` | `cexport` |  | 10,000,000 | 43.256 | 0.537 | 80.55× |
| `export` | `cexport` |  | 25,000,000 | 108.217 | 1.610 | 67.22× |
| `export` | `cexport` | excel | 1,000,000 | 95.476 | 0.908 | 105.15× |
| `export` | `cexport` | spss | 1,000,000 | 2.524 | 0.086 | 29.35× |
| `export` | `cexport` | spss | 10,000,000 | 25.622 | 0.799 | 32.07× |
| `export` | `cexport` | sasxport8 | 1,000,000 | 6.354 | 0.101 | 62.91× |
| `export` | `cexport` | sasxport8 | 10,000,000 | 64.851 | 0.921 | 70.41× |
| `export` | `cexport` | dbase | 1,000,000 | 9.743 | 0.149 | 65.39× |
| `export` | `cexport` | dbase | 10,000,000 | 97.872 | 1.484 | 65.95× |
| `pq save` | `cexport` | pq | 1,000,000 | 0.461 | 0.103 | 4.48× |
| `pq save` | `cexport` | pq | 10,000,000 | 4.797 | 0.846 | 5.67× |
| `pq save` | `cexport` | pq | 25,000,000 | 12.534 | 2.119 | 5.92× |
| `import` | `cimport` |  | 1,000,000 | 2.440 | 0.126 | 19.37× |
| `import` | `cimport` |  | 10,000,000 | 20.013 | 0.983 | 20.36× |
| `import` | `cimport` |  | 25,000,000 | 51.152 | 2.369 | 21.59× |
| `import` | `cimport` | excel | 1,000,000 | 76.449 | 1.085 | 70.46× |
| `import` | `cimport` | spss | 1,000,000 | 1.971 | 0.168 | 11.73× |
| `import` | `cimport` | spss | 10,000,000 | 18.961 | 1.392 | 13.62× |
| `import` | `cimport` | sas | 1,000,000 | 1.610 | 0.141 | 11.42× |
| `import` | `cimport` | sas | 10,000,000 | 15.457 | 1.263 | 12.24× |
| `import` | `cimport` | sasxport8 | 1,000,000 | 3.719 | 0.135 | 27.55× |
| `import` | `cimport` | sasxport8 | 10,000,000 | 35.590 | 1.165 | 30.55× |
| `import` | `cimport` | dbase | 1,000,000 | 4.417 | 0.137 | 32.24× |
| `import` | `cimport` | dbase | 10,000,000 | 41.543 | 1.190 | 34.91× |
| `import` | `cimport` | parquet | 1,000,000 | 0.730 | 0.097 | 7.53× |
| `import` | `cimport` | parquet | 10,000,000 | 7.314 | 0.759 | 9.64× |
| `import` | `cimport` | parquet | 25,000,000 | 14.443 | 1.640 | 8.81× |
| `pq use` | `cimport` | pq | 1,000,000 | 0.124 | 0.098 | 1.27× |
| `pq use` | `cimport` | pq | 10,000,000 | 1.041 | 0.745 | 1.40× |
| `pq use` | `cimport` | pq | 25,000,000 | 2.807 | 1.606 | 1.75× |
| `sort` | `csort` |  | 1,000,000 | 0.115 | 0.057 | 2.02× |
| `sort` | `csort` |  | 10,000,000 | 2.174 | 0.456 | 4.77× |
| `sort` | `csort` |  | 25,000,000 | 6.260 | 1.150 | 5.44× |
| `sort` | `csort` | str | 1,000,000 | 0.257 | 0.084 | 3.06× |
| `sort` | `csort` | str | 10,000,000 | 5.100 | 0.882 | 5.78× |
| `sort` | `csort` | str | 25,000,000 | 16.056 | 2.582 | 6.22× |
| `merge` | `cmerge` |  | 1,000,000 | 0.190 | 0.081 | 2.35× |
| `merge` | `cmerge` |  | 10,000,000 | 3.376 | 0.475 | 7.11× |
| `merge` | `cmerge` |  | 25,000,000 | 9.851 | 1.302 | 7.57× |
| `merge` | `cmerge` | 11 | 1,000,000 | 0.277 | 0.157 | 1.76× |
| `merge` | `cmerge` | 11 | 10,000,000 | 2.758 | 0.710 | 3.88× |
| `merge` | `cmerge` | 11 | 25,000,000 | 7.224 | 1.771 | 4.08× |
| `join` | `cmerge` |  | 1,000,000 | 0.266 | 0.074 | 3.59× |
| `join` | `cmerge` |  | 10,000,000 | 3.232 | 0.481 | 6.72× |
| `join` | `cmerge` |  | 25,000,000 | 8.527 | 1.294 | 6.59× |
| `joinby` | `cjoinby` |  | 1,000,000 | 1.742 | 0.060 | 29.03× |
| `joinby` | `cjoinby` |  | 10,000,000 | 28.452 | 0.372 | 76.48× |
| `joinby` | `cjoinby` |  | 25,000,000 | 90.233 | 0.901 | 100.15× |
| `reshape` | `creshape` | wide | 1,000,000 | 0.483 | 0.031 | 15.58× |
| `reshape` | `creshape` | wide | 10,000,000 | 5.108 | 0.168 | 30.40× |
| `reshape` | `creshape` | wide | 25,000,000 | 14.550 | 0.412 | 35.32× |
| `reshape` | `creshape` | long | 1,000,000 | 0.129 | 0.030 | 4.30× |
| `reshape` | `creshape` | long | 10,000,000 | 0.743 | 0.116 | 6.41× |
| `reshape` | `creshape` | long | 25,000,000 | 1.726 | 0.262 | 6.59× |
| `greshape` | `creshape` | wide | 1,000,000 | 0.309 | 0.029 | 10.66× |
| `greshape` | `creshape` | wide | 10,000,000 | 2.147 | 0.164 | 13.09× |
| `greshape` | `creshape` | wide | 25,000,000 | 5.313 | 0.424 | 12.53× |
| `greshape` | `creshape` | long | 1,000,000 | 0.241 | 0.030 | 8.03× |
| `greshape` | `creshape` | long | 10,000,000 | 0.891 | 0.114 | 7.82× |
| `greshape` | `creshape` | long | 25,000,000 | 2.044 | 0.252 | 8.11× |
| `fastreshape` | `creshape` | wide | 1,000,000 | 8.862 | 0.031 | 285.87× |
| `fastreshape` | `creshape` | wide | 10,000,000 | 80.823 | 0.166 | 486.89× |
| `fastreshape` | `creshape` | wide | 25,000,000 | 179.160 | 0.418 | 428.61× |
| `fastreshape` | `creshape` | long | 1,000,000 | 1.495 | 0.030 | 49.83× |
| `fastreshape` | `creshape` | long | 10,000,000 | 11.381 | 0.113 | 100.72× |
| `fastreshape` | `creshape` | long | 25,000,000 | 28.716 | 0.258 | 111.30× |
| `collapse` | `ccollapse` | mean | 1,000,000 | 0.069 | 0.015 | 4.60× |
| `collapse` | `ccollapse` | mean | 10,000,000 | 0.677 | 0.085 | 7.96× |
| `collapse` | `ccollapse` | mean | 25,000,000 | 1.782 | 0.197 | 9.05× |
| `collapse` | `ccollapse` | stats | 1,000,000 | 0.101 | 0.021 | 4.81× |
| `collapse` | `ccollapse` | stats | 10,000,000 | 0.913 | 0.133 | 6.86× |
| `collapse` | `ccollapse` | stats | 25,000,000 | 2.531 | 0.333 | 7.60× |
| `collapse` | `ccollapse` | str | 1,000,000 | 0.052 | 0.019 | 2.74× |
| `collapse` | `ccollapse` | str | 10,000,000 | 0.515 | 0.122 | 4.22× |
| `collapse` | `ccollapse` | str | 25,000,000 | 1.310 | 0.298 | 4.40× |
| `collapse` | `ccollapse` | w | 1,000,000 | 0.127 | 0.016 | 7.94× |
| `collapse` | `ccollapse` | w | 10,000,000 | 1.472 | 0.095 | 15.49× |
| `collapse` | `ccollapse` | w | 25,000,000 | 3.909 | 0.235 | 16.63× |
| `gcollapse` | `ccollapse` | mean | 1,000,000 | 0.127 | 0.015 | 8.47× |
| `gcollapse` | `ccollapse` | mean | 10,000,000 | 1.013 | 0.085 | 11.92× |
| `gcollapse` | `ccollapse` | mean | 25,000,000 | 2.579 | 0.203 | 12.70× |
| `gcollapse` | `ccollapse` | stats | 1,000,000 | 0.136 | 0.020 | 6.80× |
| `gcollapse` | `ccollapse` | stats | 10,000,000 | 1.143 | 0.133 | 8.59× |
| `gcollapse` | `ccollapse` | stats | 25,000,000 | 2.906 | 0.328 | 8.86× |
| `gcollapse` | `ccollapse` | str | 1,000,000 | 0.145 | 0.017 | 8.53× |
| `gcollapse` | `ccollapse` | str | 10,000,000 | 1.286 | 0.121 | 10.63× |
| `gcollapse` | `ccollapse` | str | 25,000,000 | 3.180 | 0.298 | 10.67× |
| `gcollapse` | `ccollapse` | w | 1,000,000 | 0.149 | 0.016 | 9.31× |
| `gcollapse` | `ccollapse` | w | 10,000,000 | 1.396 | 0.098 | 14.24× |
| `gcollapse` | `ccollapse` | w | 25,000,000 | 3.203 | 0.245 | 13.07× |
| `fcollapse` | `ccollapse` | mean | 1,000,000 | 0.346 | 0.016 | 21.62× |
| `fcollapse` | `ccollapse` | mean | 10,000,000 | 2.910 | 0.086 | 33.84× |
| `fcollapse` | `ccollapse` | mean | 25,000,000 | 7.763 | 0.200 | 38.81× |
| `fcollapse` | `ccollapse` | stats | 1,000,000 | 0.644 | 0.019 | 33.89× |
| `fcollapse` | `ccollapse` | stats | 10,000,000 | 4.993 | 0.136 | 36.71× |
| `fcollapse` | `ccollapse` | stats | 25,000,000 | 13.424 | 0.332 | 40.43× |
| `fcollapse` | `ccollapse` | str | 1,000,000 | 0.927 | 0.018 | 51.50× |
| `fcollapse` | `ccollapse` | str | 10,000,000 | 9.019 | 0.125 | 72.15× |
| `fcollapse` | `ccollapse` | str | 25,000,000 | 24.053 | 0.295 | 81.54× |
| `fcollapse` | `ccollapse` | w | 1,000,000 | 0.336 | 0.015 | 22.40× |
| `fcollapse` | `ccollapse` | w | 10,000,000 | 3.400 | 0.095 | 35.79× |
| `fcollapse` | `ccollapse` | w | 25,000,000 | 8.420 | 0.226 | 37.26× |
| `egen` | `cegen` | mean | 1,000,000 | 0.367 | 0.019 | 19.32× |
| `egen` | `cegen` | mean | 10,000,000 | 5.341 | 0.106 | 50.39× |
| `egen` | `cegen` | mean | 25,000,000 | 15.429 | 0.268 | 57.57× |
| `egen` | `cegen` | tag | 1,000,000 | 0.534 | 0.023 | 23.22× |
| `egen` | `cegen` | tag | 10,000,000 | 7.020 | 0.159 | 44.15× |
| `egen` | `cegen` | tag | 25,000,000 | 19.466 | 0.459 | 42.41× |
| `egen` | `cegen` | group | 1,000,000 | 0.574 | 0.048 | 11.96× |
| `egen` | `cegen` | group | 10,000,000 | 8.312 | 0.799 | 10.40× |
| `egen` | `cegen` | group | 25,000,000 | 24.134 | 2.109 | 11.44× |
| `egen` | `cegen` | median | 1,000,000 | 0.442 | 0.019 | 23.26× |
| `egen` | `cegen` | median | 10,000,000 | 6.230 | 0.148 | 42.09× |
| `egen` | `cegen` | median | 25,000,000 | 18.411 | 0.373 | 49.36× |
| `gegen` | `cegen` | mean | 1,000,000 | 0.111 | 0.016 | 6.94× |
| `gegen` | `cegen` | mean | 10,000,000 | 0.862 | 0.108 | 7.98× |
| `gegen` | `cegen` | mean | 25,000,000 | 2.399 | 0.250 | 9.60× |
| `gegen` | `cegen` | tag | 1,000,000 | 0.107 | 0.022 | 4.86× |
| `gegen` | `cegen` | tag | 10,000,000 | 0.910 | 0.166 | 5.48× |
| `gegen` | `cegen` | tag | 25,000,000 | 2.315 | 0.468 | 4.95× |
| `gegen` | `cegen` | group | 1,000,000 | 0.141 | 0.051 | 2.76× |
| `gegen` | `cegen` | group | 10,000,000 | 1.262 | 0.825 | 1.53× |
| `gegen` | `cegen` | group | 25,000,000 | 3.186 | 2.111 | 1.51× |
| `gegen` | `cegen` | median | 1,000,000 | 0.115 | 0.019 | 6.05× |
| `gegen` | `cegen` | median | 10,000,000 | 0.978 | 0.150 | 6.52× |
| `gegen` | `cegen` | median | 25,000,000 | 2.760 | 0.382 | 7.23× |
| `sample` | `csample` |  | 1,000,000 | 0.336 | 0.052 | 6.46× |
| `sample` | `csample` |  | 10,000,000 | 4.460 | 0.546 | 8.17× |
| `sample` | `csample` |  | 25,000,000 | 12.662 | 1.262 | 10.03× |
| `bsample` | `cbsample` |  | 1,000,000 | 0.397 | 0.107 | 3.71× |
| `bsample` | `cbsample` |  | 10,000,000 | 4.503 | 0.901 | 5.00× |
| `bsample` | `cbsample` |  | 25,000,000 | 12.236 | 2.277 | 5.37× |
| `encode` | `cencode` |  | 1,000,000 | 0.371 | 0.019 | 19.53× |
| `encode` | `cencode` |  | 10,000,000 | 5.626 | 0.073 | 77.07× |
| `encode` | `cencode` |  | 25,000,000 | 19.389 | 0.171 | 113.39× |
| `decode` | `cdecode` |  | 1,000,000 | 0.016 | 0.009 | 1.78× |
| `decode` | `cdecode` |  | 10,000,000 | 0.232 | 0.052 | 4.46× |
| `decode` | `cdecode` |  | 25,000,000 | 0.569 | 0.124 | 4.59× |
| `destring` | `cdestring` |  | 1,000,000 | 1.245 | 0.040 | 31.13× |
| `destring` | `cdestring` |  | 10,000,000 | 11.888 | 0.309 | 38.47× |
| `destring` | `cdestring` |  | 25,000,000 | 29.310 | 0.757 | 38.72× |
| `replace` | `creplace` |  | 1,000,000 | 0.068 | 0.049 | 1.39× |
| `replace` | `creplace` |  | 10,000,000 | 0.591 | 0.384 | 1.54× |
| `replace` | `creplace` |  | 25,000,000 | 1.400 | 0.883 | 1.59× |
| `replace` | `creplace` | if | 1,000,000 | 0.095 | 0.043 | 2.21× |
| `replace` | `creplace` | if | 10,000,000 | 0.950 | 0.314 | 3.03× |
| `replace` | `creplace` | if | 25,000,000 | 2.262 | 0.738 | 3.07× |
| `replace` | `creplace` | float | 1,000,000 | 0.074 | 0.037 | 2.00× |
| `replace` | `creplace` | float | 10,000,000 | 0.917 | 0.407 | 2.25× |
| `replace` | `creplace` | float | 25,000,000 | 2.255 | 0.996 | 2.26× |
| `replace` | `creplace` | int | 1,000,000 | 0.265 | 0.034 | 7.79× |
| `replace` | `creplace` | int | 10,000,000 | 2.590 | 0.368 | 7.04× |
| `replace` | `creplace` | int | 25,000,000 | 6.525 | 0.750 | 8.70× |
| `replace` | `creplace` | str | 1,000,000 | 0.273 | 0.032 | 8.53× |
| `replace` | `creplace` | str | 10,000,000 | 4.388 | 0.239 | 18.36× |
| `replace` | `creplace` | str | 25,000,000 | 10.499 | 0.613 | 17.13× |
| `distinct` | `cdistinct` |  | 1,000,000 | 1.116 | 0.081 | 13.78× |
| `distinct` | `cdistinct` |  | 10,000,000 | 17.094 | 0.726 | 23.55× |
| `distinct` | `cdistinct` |  | 25,000,000 | 47.446 | 1.955 | 24.27× |
| `gdistinct` | `cdistinct` |  | 1,000,000 | 0.259 | 0.082 | 3.16× |
| `gdistinct` | `cdistinct` |  | 10,000,000 | 2.152 | 0.735 | 2.93× |
| `gdistinct` | `cdistinct` |  | 25,000,000 | 5.332 | 1.905 | 2.80× |
| `ineqdeco` | `cineq` |  | 1,000,000 | 4.120 | 0.035 | 117.71× |
| `ineqdeco` | `cineq` |  | 10,000,000 | 43.276 | 0.158 | 273.90× |
| `ineqdeco` | `cineq` |  | 25,000,000 | 115.840 | 0.394 | 294.01× |
| `ineqdec0` | `cineq, nonpositive` |  | 1,000,000 | 1.296 | 0.034 | 38.12× |
| `ineqdec0` | `cineq, nonpositive` |  | 10,000,000 | 17.099 | 0.155 | 110.32× |
| `ineqdec0` | `cineq, nonpositive` |  | 25,000,000 | 53.511 | 0.399 | 134.11× |
| `ipolate` | `cinterpolate` |  | 1,000,000 | 1.608 | 0.028 | 57.43× |
| `ipolate` | `cinterpolate` |  | 10,000,000 | 17.241 | 0.234 | 73.68× |
| `ipolate` | `cinterpolate` |  | 25,000,000 | 49.855 | 0.608 | 82.00× |
| `cipolate` | `cinterpolate, cubic` |  | 1,000,000 | 1.252 | 0.027 | 46.37× |
| `cipolate` | `cinterpolate, cubic` |  | 10,000,000 | 13.739 | 0.223 | 61.61× |
| `cipolate` | `cinterpolate, cubic` |  | 25,000,000 | 41.671 | 0.662 | 62.95× |
| `tsfill` | `ctsfill` |  | 1,000,000 | 0.900 | 0.042 | 21.43× |
| `tsfill` | `ctsfill` |  | 10,000,000 | 11.297 | 0.385 | 29.34× |
| `tsfill` | `ctsfill` |  | 25,000,000 | 30.060 | 0.956 | 31.44× |
| `tsfill` | `ctsfill` | full | 1,000,000 | 1.294 | 0.041 | 31.56× |
| `tsfill` | `ctsfill` | full | 10,000,000 | 16.504 | 0.426 | 38.74× |
| `tsfill` | `ctsfill` | full | 25,000,000 | 42.214 | 0.956 | 44.16× |
| `tsfill` | `ctsfill` | ts | 1,000,000 | 0.866 | 0.049 | 17.67× |
| `tsfill` | `ctsfill` | ts | 10,000,000 | 11.397 | 0.493 | 23.12× |
| `tsfill` | `ctsfill` | ts | 25,000,000 | 29.296 | 1.213 | 24.15× |
| `split` | `csplit` |  | 1,000,000 | 2.726 | 0.023 | 118.52× |
| `split` | `csplit` |  | 10,000,000 | 24.662 | 0.148 | 166.64× |
| `split` | `csplit` |  | 25,000,000 | 79.704 | 0.387 | 205.95× |
| `rangejoin` | `crangejoin` |  | 1,000,000 | 5.355 | 0.295 | 18.15× |
| `rangejoin` | `crangejoin` |  | 10,000,000 | 54.401 | 2.670 | 20.37× |
| `rangejoin` | `crangejoin` |  | 25,000,000 | 154.547 | 7.088 | 21.80× |
| `rangejoin` | `crangejoin` | wide | 1,000,000 | 8.861 | 0.367 | 24.14× |
| `rangejoin` | `crangejoin` | wide | 10,000,000 | 97.655 | 3.654 | 26.73× |
| `geonear` | `cgeonear` |  | 1,000,000 | 36.163 | 0.075 | 482.17× |
| `geonear` | `cgeonear` |  | 10,000,000 | 337.207 | 0.686 | 491.56× |
| `geodist` | `cgeonear` |  | 1,000,000 | 2.005 | 0.026 | 77.12× |
| `geodist` | `cgeonear` |  | 10,000,000 | 16.666 | 0.239 | 69.73× |
| `geodist` | `cgeonear` |  | 25,000,000 | 40.748 | 0.598 | 68.14× |
| `gstats winsor` | `cwinsor` |  | 1,000,000 | 0.105 | 0.044 | 2.39× |
| `gstats winsor` | `cwinsor` |  | 10,000,000 | 1.328 | 0.382 | 3.48× |
| `gstats winsor` | `cwinsor` |  | 25,000,000 | 2.445 | 0.970 | 2.52× |
| `winsor2` | `cwinsor` |  | 1,000,000 | 1.028 | 0.045 | 22.84× |
| `winsor2` | `cwinsor` |  | 10,000,000 | 17.086 | 0.415 | 41.17× |
| `winsor2` | `cwinsor` |  | 25,000,000 | 60.130 | 1.138 | 52.84× |
| `rangestat` | `crangestat` |  | 1,000,000 | 3.484 | 0.036 | 96.78× |
| `rangestat` | `crangestat` |  | 10,000,000 | 35.871 | 0.225 | 159.43× |
| `rangestat` | `crangestat` |  | 25,000,000 | 96.688 | 0.622 | 155.45× |
| `rangestat` | `crangestat` | stats | 1,000,000 | 7.185 | 0.041 | 175.24× |
| `rangestat` | `crangestat` | stats | 10,000,000 | 73.588 | 0.310 | 237.38× |
| `rangestat` | `crangestat` | stats | 25,000,000 | 184.591 | 0.872 | 211.69× |
| `rangestat` | `crangestat` | x | 1,000,000 | 3.652 | 0.035 | 104.34× |
| `rangestat` | `crangestat` | x | 10,000,000 | 49.977 | 0.326 | 153.30× |
| `binscatter` | `cbinscatter` |  | 1,000,000 | 1.171 | 0.162 | 7.23× |
| `binscatter` | `cbinscatter` |  | 10,000,000 | 9.779 | 0.345 | 28.34× |
| `binscatter` | `cbinscatter` |  | 25,000,000 | 26.641 | 0.697 | 38.22× |
| `binscatter` | `cbinscatter` | controls | 1,000,000 | 1.213 | 0.169 | 7.18× |
| `binscatter` | `cbinscatter` | controls | 10,000,000 | 10.422 | 0.493 | 21.14× |
| `binscatter` | `cbinscatter` | controls | 25,000,000 | 28.894 | 1.047 | 27.60× |
| `binscatter2` | `cbinscatter` |  | 1,000,000 | 0.564 | 0.158 | 3.57× |
| `binscatter2` | `cbinscatter` |  | 10,000,000 | 3.735 | 0.346 | 10.79× |
| `binscatter2` | `cbinscatter` |  | 25,000,000 | 9.175 | 0.711 | 12.90× |
| `binscatter2` | `cbinscatter` | controls | 1,000,000 | 0.824 | 0.169 | 4.88× |
| `binscatter2` | `cbinscatter` | controls | 10,000,000 | 5.597 | 0.502 | 11.15× |
| `binscatter2` | `cbinscatter` | controls | 25,000,000 | 14.837 | 1.172 | 12.66× |
| `binscatter2` | `cbinscatter` | absorb | 1,000,000 | 3.319 | 0.184 | 18.04× |
| `binscatter2` | `cbinscatter` | absorb | 10,000,000 | 30.638 | 0.584 | 52.46× |
| `binscatter2` | `cbinscatter` | absorb | 25,000,000 | 81.820 | 1.421 | 57.58× |
| `binscatter2` | `cbinscatter` | 3fe | 1,000,000 | 5.013 | 0.189 | 26.52× |
| `binscatter2` | `cbinscatter` | 3fe | 10,000,000 | 50.432 | 0.705 | 71.53× |
| `binscatter2` | `cbinscatter` | 3fe | 25,000,000 | 130.977 | 1.574 | 83.21× |
| `binscatter2` | `cbinscatter` | 4fe | 1,000,000 | 8.457 | 0.216 | 39.15× |
| `binscatter2` | `cbinscatter` | 4fe | 10,000,000 | 91.365 | 0.815 | 112.10× |
| `binscatter2` | `cbinscatter` | 4fe | 25,000,000 | 226.672 | 1.885 | 120.25× |
| `binscatter2` | `cbinscatter` | 5fe | 1,000,000 | 11.691 | 0.235 | 49.75× |
| `binscatter2` | `cbinscatter` | 5fe | 10,000,000 | 127.489 | 0.927 | 137.53× |
| `binscatter2` | `cbinscatter` | 5fe | 25,000,000 | 317.597 | 2.198 | 144.49× |
| `binsreg` | `cbinscatter` |  | 1,000,000 | 0.605 | 0.154 | 3.93× |
| `binsreg` | `cbinscatter` |  | 10,000,000 | 6.676 | 0.394 | 16.94× |
| `binsreg` | `cbinscatter` |  | 25,000,000 | 17.635 | 0.800 | 22.04× |
| `binsreg` | `cbinscatter` | absorb | 1,000,000 | 7.091 | 0.184 | 38.54× |
| `binsreg` | `cbinscatter` | absorb | 10,000,000 | 79.335 | 0.604 | 131.35× |
| `binsreg` | `cbinscatter` | absorb | 25,000,000 | 201.524 | 1.350 | 149.28× |
| `binsreg` | `cbinscatter` | controls | 1,000,000 | 1.090 | 0.171 | 6.37× |
| `binsreg` | `cbinscatter` | controls | 10,000,000 | 11.044 | 0.490 | 22.54× |
| `binsreg` | `cbinscatter` | controls | 25,000,000 | 30.593 | 1.208 | 25.33× |
| `binsreg` | `cbinscatter` | 3fe | 1,000,000 | 9.494 | 0.193 | 49.19× |
| `binsreg` | `cbinscatter` | 3fe | 10,000,000 | 106.792 | 0.683 | 156.36× |
| `binsreg` | `cbinscatter` | 3fe | 25,000,000 | 279.478 | 1.606 | 174.02× |
| `binsreg` | `cbinscatter` | 4fe | 1,000,000 | 12.929 | 0.231 | 55.97× |
| `binsreg` | `cbinscatter` | 4fe | 10,000,000 | 173.235 | 0.825 | 209.98× |
| `binsreg` | `cbinscatter` | 4fe | 25,000,000 | 383.184 | 1.775 | 215.88× |
| `binsreg` | `cbinscatter` | 5fe | 1,000,000 | 16.080 | 0.233 | 69.01× |
| `binsreg` | `cbinscatter` | 5fe | 10,000,000 | 218.375 | 0.942 | 231.82× |
| `binsreg` | `cbinscatter` | 5fe | 25,000,000 | 478.372 | 2.082 | 229.77× |
| `reghdfe` | `creghdfe` |  | 1,000,000 | 1.625 | 0.045 | 36.11× |
| `reghdfe` | `creghdfe` |  | 10,000,000 | 15.910 | 0.262 | 60.73× |
| `reghdfe` | `creghdfe` |  | 25,000,000 | 38.797 | 0.570 | 68.06× |
| `reghdfe` | `creghdfe` | 1fe | 1,000,000 | 0.357 | 0.032 | 11.16× |
| `reghdfe` | `creghdfe` | 1fe | 10,000,000 | 3.455 | 0.218 | 15.85× |
| `reghdfe` | `creghdfe` | 1fe | 25,000,000 | 8.464 | 0.445 | 19.02× |
| `reghdfe` | `creghdfe` | 3fe | 1,000,000 | 2.470 | 0.044 | 56.14× |
| `reghdfe` | `creghdfe` | 3fe | 10,000,000 | 25.866 | 0.280 | 92.38× |
| `reghdfe` | `creghdfe` | 3fe | 25,000,000 | 63.773 | 0.657 | 97.07× |
| `reghdfe` | `creghdfe` | 4fe | 1,000,000 | 4.272 | 0.065 | 65.72× |
| `reghdfe` | `creghdfe` | 4fe | 10,000,000 | 46.831 | 0.386 | 121.32× |
| `reghdfe` | `creghdfe` | 4fe | 25,000,000 | 112.350 | 0.891 | 126.09× |
| `reghdfe` | `creghdfe` | 5fe | 1,000,000 | 5.944 | 0.081 | 73.38× |
| `reghdfe` | `creghdfe` | 5fe | 10,000,000 | 65.233 | 0.465 | 140.29× |
| `reghdfe` | `creghdfe` | 5fe | 25,000,000 | 159.377 | 1.090 | 146.22× |
| `reghdfe` | `creghdfe` | cluster | 1,000,000 | 0.977 | 0.047 | 20.79× |
| `reghdfe` | `creghdfe` | cluster | 10,000,000 | 8.576 | 0.308 | 27.84× |
| `reghdfe` | `creghdfe` | cluster | 25,000,000 | 21.546 | 0.749 | 28.77× |
| `reghdfe` | `creghdfe` | aw | 1,000,000 | 1.580 | 0.077 | 20.52× |
| `reghdfe` | `creghdfe` | aw | 10,000,000 | 16.241 | 0.352 | 46.14× |
| `reghdfe` | `creghdfe` | aw | 25,000,000 | 40.221 | 0.846 | 47.54× |
| `fereg` | `creghdfe` |  | 1,000,000 | 0.085 | 0.040 | 2.12× |
| `fereg` | `creghdfe` |  | 10,000,000 | 0.628 | 0.249 | 2.52× |
| `fereg` | `creghdfe` |  | 25,000,000 | 1.538 | 0.622 | 2.47× |
| `fereg` | `creghdfe` | 1fe | 1,000,000 | 0.070 | 0.032 | 2.19× |
| `fereg` | `creghdfe` | 1fe | 10,000,000 | 0.583 | 0.211 | 2.76× |
| `fereg` | `creghdfe` | 1fe | 25,000,000 | 1.476 | 0.480 | 3.08× |
| `fereg` | `creghdfe` | 3fe | 1,000,000 | 0.092 | 0.045 | 2.04× |
| `fereg` | `creghdfe` | 3fe | 10,000,000 | 0.705 | 0.299 | 2.36× |
| `fereg` | `creghdfe` | 3fe | 25,000,000 | 1.772 | 0.674 | 2.63× |
| `fereg` | `creghdfe` | 4fe | 1,000,000 | 0.101 | 0.064 | 1.58× |
| `fereg` | `creghdfe` | 4fe | 10,000,000 | 0.757 | 0.379 | 2.00× |
| `fereg` | `creghdfe` | 4fe | 25,000,000 | 1.884 | 0.901 | 2.09× |
| `fereg` | `creghdfe` | 5fe | 1,000,000 | 0.111 | 0.081 | 1.37× |
| `fereg` | `creghdfe` | 5fe | 10,000,000 | 0.839 | 0.469 | 1.79× |
| `fereg` | `creghdfe` | 5fe | 25,000,000 | 2.066 | 1.139 | 1.81× |
| `fereg` | `creghdfe` | cluster | 1,000,000 | 0.090 | 0.044 | 2.05× |
| `fereg` | `creghdfe` | cluster | 10,000,000 | 0.747 | 0.300 | 2.49× |
| `fereg` | `creghdfe` | cluster | 25,000,000 | 1.795 | 0.724 | 2.48× |
| `fereg` | `creghdfe` | aw | 1,000,000 | 0.132 | 0.052 | 2.54× |
| `fereg` | `creghdfe` | aw | 10,000,000 | 1.109 | 0.346 | 3.21× |
| `fereg` | `creghdfe` | aw | 25,000,000 | 2.670 | 0.892 | 2.99× |
| `ivreghdfe` | `civreghdfe` |  | 1,000,000 | 3.123 | 0.072 | 43.38× |
| `ivreghdfe` | `civreghdfe` |  | 10,000,000 | 30.179 | 0.472 | 63.94× |
| `ivreghdfe` | `civreghdfe` |  | 25,000,000 | 72.276 | 1.123 | 64.36× |
| `ivreghdfe` | `civreghdfe` | 3fe | 1,000,000 | 3.916 | 0.063 | 62.16× |
| `ivreghdfe` | `civreghdfe` | 3fe | 10,000,000 | 40.297 | 0.485 | 83.09× |
| `ivreghdfe` | `civreghdfe` | 3fe | 25,000,000 | 97.861 | 1.155 | 84.73× |
| `ivreghdfe` | `civreghdfe` | 4fe | 1,000,000 | 5.754 | 0.083 | 69.33× |
| `ivreghdfe` | `civreghdfe` | 4fe | 10,000,000 | 61.943 | 0.574 | 107.91× |
| `ivreghdfe` | `civreghdfe` | 4fe | 25,000,000 | 146.702 | 1.416 | 103.60× |
| `ivreghdfe` | `civreghdfe` | 5fe | 1,000,000 | 7.508 | 0.099 | 75.84× |
| `ivreghdfe` | `civreghdfe` | 5fe | 10,000,000 | 80.858 | 0.672 | 120.32× |
| `ivreghdfe` | `civreghdfe` | 5fe | 25,000,000 | 193.522 | 1.618 | 119.61× |
| `ivreghdfe` | `civreghdfe` | cluster | 1,000,000 | 4.834 | 0.071 | 68.08× |
| `ivreghdfe` | `civreghdfe` | cluster | 10,000,000 | 44.876 | 0.530 | 84.67× |
| `ivreghdfe` | `civreghdfe` | cluster | 25,000,000 | 110.379 | 1.360 | 81.16× |
| `ppmlhdfe` | `cppmlhdfe` |  | 1,000,000 | 7.702 | 0.170 | 45.31× |
| `ppmlhdfe` | `cppmlhdfe` |  | 10,000,000 | 78.195 | 1.361 | 57.45× |
| `ppmlhdfe` | `cppmlhdfe` | 1fe | 1,000,000 | 3.642 | 0.122 | 29.85× |
| `ppmlhdfe` | `cppmlhdfe` | 1fe | 10,000,000 | 36.334 | 1.042 | 34.87× |
| `ppmlhdfe` | `cppmlhdfe` | 3fe | 1,000,000 | 9.720 | 0.200 | 48.60× |
| `ppmlhdfe` | `cppmlhdfe` | 3fe | 10,000,000 | 99.582 | 1.597 | 62.36× |
| `ppmlhdfe` | `cppmlhdfe` | 4fe | 1,000,000 | 12.660 | 0.261 | 48.51× |
| `ppmlhdfe` | `cppmlhdfe` | 4fe | 10,000,000 | 131.300 | 2.088 | 62.88× |
| `ppmlhdfe` | `cppmlhdfe` | 5fe | 1,000,000 | 15.441 | 0.314 | 49.18× |
| `ppmlhdfe` | `cppmlhdfe` | 5fe | 10,000,000 | 163.649 | 2.461 | 66.50× |
| `ppmlhdfe` | `cppmlhdfe` | cluster | 1,000,000 | 7.073 | 0.169 | 41.85× |
| `ppmlhdfe` | `cppmlhdfe` | cluster | 10,000,000 | 70.608 | 1.399 | 50.47× |
| `feppml` | `cppmlhdfe` |  | 1,000,000 | 0.468 | 0.167 | 2.80× |
| `feppml` | `cppmlhdfe` |  | 10,000,000 | 3.892 | 1.353 | 2.88× |
| `feppml` | `cppmlhdfe` |  | 25,000,000 | 9.331 | 3.379 | 2.76× |
| `feppml` | `cppmlhdfe` | 1fe | 1,000,000 | 0.424 | 0.123 | 3.45× |
| `feppml` | `cppmlhdfe` | 1fe | 10,000,000 | 3.808 | 1.020 | 3.73× |
| `feppml` | `cppmlhdfe` | 1fe | 25,000,000 | 9.411 | 2.467 | 3.81× |
| `feppml` | `cppmlhdfe` | 3fe | 1,000,000 | 0.464 | 0.201 | 2.31× |
| `feppml` | `cppmlhdfe` | 3fe | 10,000,000 | 3.994 | 1.624 | 2.46× |
| `feppml` | `cppmlhdfe` | 3fe | 25,000,000 | 15.842 | 3.985 | 3.98× |
| `feppml` | `cppmlhdfe` | 4fe | 1,000,000 | 0.777 | 0.255 | 3.05× |
| `feppml` | `cppmlhdfe` | 4fe | 10,000,000 | 7.747 | 2.108 | 3.68× |
| `feppml` | `cppmlhdfe` | 4fe | 25,000,000 | 19.385 | 5.209 | 3.72× |
| `feppml` | `cppmlhdfe` | 5fe | 1,000,000 | 0.826 | 0.308 | 2.68× |
| `feppml` | `cppmlhdfe` | 5fe | 10,000,000 | 8.724 | 2.464 | 3.54× |
| `feppml` | `cppmlhdfe` | 5fe | 25,000,000 | 21.771 | 6.177 | 3.52× |
| `feppml` | `cppmlhdfe` | cluster | 1,000,000 | 0.426 | 0.170 | 2.51× |
| `feppml` | `cppmlhdfe` | cluster | 10,000,000 | 3.917 | 1.399 | 2.80× |
| `feppml` | `cppmlhdfe` | cluster | 25,000,000 | 9.627 | 3.563 | 2.70× |
| `hdfe` | `chdfe` |  | 1,000,000 | 2.555 | 0.057 | 44.82× |
| `hdfe` | `chdfe` |  | 10,000,000 | 38.443 | 0.420 | 91.53× |
| `hdfe` | `chdfe` |  | 25,000,000 | 109.115 | 1.045 | 104.42× |
| `hdfe` | `chdfe` | 1fe | 1,000,000 | 0.659 | 0.042 | 15.69× |
| `hdfe` | `chdfe` | 1fe | 10,000,000 | 8.735 | 0.362 | 24.13× |
| `hdfe` | `chdfe` | 1fe | 25,000,000 | 24.128 | 0.920 | 26.23× |
| `hdfe` | `chdfe` | 3fe | 1,000,000 | 4.321 | 0.063 | 68.59× |
| `hdfe` | `chdfe` | 3fe | 10,000,000 | 74.658 | 0.471 | 158.51× |
| `hdfe` | `chdfe` | 3fe | 25,000,000 | 217.682 | 1.134 | 191.96× |
| `hdfe` | `chdfe` | many | 1,000,000 | 3.491 | 0.068 | 51.34× |
| `hdfe` | `chdfe` | many | 10,000,000 | 47.493 | 0.746 | 63.66× |
| `hdfe` | `chdfe` | many | 25,000,000 | 132.265 | 1.127 | 117.36× |
| `psmatch2` | `cpsmatch` |  | 1,000,000 | 4.135 | 0.765 | 5.41× |
| `psmatch2` | `cpsmatch` |  | 10,000,000 | 31.708 | 7.015 | 4.52× |
| `psmatch2` | `cpsmatch` |  | 25,000,000 | 76.856 | 17.519 | 4.39× |
| `psmatch2` | `cpsmatch` | nn5 | 1,000,000 | 26.712 | 0.651 | 41.03× |
| `psmatch2` | `cpsmatch` | nn5 | 10,000,000 | 128.101 | 7.275 | 17.61× |
| `psmatch2` | `cpsmatch` | probit | 1,000,000 | 2.606 | 0.635 | 4.10× |
| `psmatch2` | `cpsmatch` | probit | 10,000,000 | 31.173 | 7.092 | 4.40× |
| `psmatch2` | `cpsmatch` | ate | 1,000,000 | 3.954 | 0.648 | 6.10× |
| `psmatch2` | `cpsmatch` | ate | 10,000,000 | 46.461 | 7.792 | 5.96× |
| `qreg` | `cqreg` |  | 1,000,000 | 8.479 | 0.329 | 25.77× |
| `qreg` | `cqreg` |  | 10,000,000 | 89.420 | 2.376 | 37.63× |
