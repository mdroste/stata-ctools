| Stata command | ctools command | Case | Observations | Stata (s) | ctools (s) | Speedup |
|---|---|---|---:|---:|---:|---:|
| `export` | `cexport` |  | 1,000,000 | 3.781 | 0.055 | 68.75× |
| `export` | `cexport` |  | 10,000,000 | 37.667 | 0.908 | 41.48× |
| `export` | `cexport` |  | 25,000,000 | 92.856 | 1.778 | 52.22× |
| `export` | `cexport` | excel | 1,000,000 | 47.540 | 0.634 | 74.98× |
| `export` | `cexport` | spss | 1,000,000 | 1.984 | 0.050 | 39.68× |
| `export` | `cexport` | spss | 10,000,000 | 20.971 | 0.972 | 21.58× |
| `export` | `cexport` | sasxport8 | 1,000,000 | 4.375 | 0.071 | 61.62× |
| `export` | `cexport` | sasxport8 | 10,000,000 | 45.629 | 1.103 | 41.37× |
| `export` | `cexport` | dbase | 1,000,000 | 6.417 | 0.189 | 33.95× |
| `export` | `cexport` | dbase | 10,000,000 | 64.020 | 2.163 | 29.60× |
| `pq save` | `cexport` | pq | 1,000,000 | 0.290 | 0.050 | 5.80× |
| `pq save` | `cexport` | pq | 10,000,000 | 2.777 | 0.431 | 6.44× |
| `pq save` | `cexport` | pq | 25,000,000 | 7.220 | 1.188 | 6.08× |
| `import` | `cimport` |  | 1,000,000 | 3.586 | 0.073 | 49.12× |
| `import` | `cimport` |  | 10,000,000 | 34.641 | 0.668 | 51.86× |
| `import` | `cimport` |  | 25,000,000 | 88.909 | 1.576 | 56.41× |
| `import` | `cimport` | excel | 1,000,000 | 35.993 | 0.949 | 37.93× |
| `import` | `cimport` | spss | 1,000,000 | 1.855 | 0.140 | 13.25× |
| `import` | `cimport` | spss | 10,000,000 | 18.686 | 1.335 | 14.00× |
| `import` | `cimport` | sas | 1,000,000 | 1.163 | 0.060 | 19.38× |
| `import` | `cimport` | sas | 10,000,000 | 16.068 | 0.613 | 26.21× |
| `import` | `cimport` | sasxport8 | 1,000,000 | 1.758 | 0.063 | 27.90× |
| `import` | `cimport` | sasxport8 | 10,000,000 | 17.950 | 0.606 | 29.62× |
| `import` | `cimport` | dbase | 1,000,000 | 2.004 | 0.060 | 33.40× |
| `import` | `cimport` | dbase | 10,000,000 | 20.188 | 0.576 | 35.05× |
| `import` | `cimport` | parquet | 1,000,000 | 0.251 | 0.045 | 5.58× |
| `import` | `cimport` | parquet | 10,000,000 | 3.756 | 0.387 | 9.71× |
| `import` | `cimport` | parquet | 25,000,000 | 6.167 | 1.006 | 6.13× |
| `pq use` | `cimport` | pq | 1,000,000 | 0.091 | 0.037 | 2.46× |
| `pq use` | `cimport` | pq | 10,000,000 | 0.569 | 0.406 | 1.40× |
| `pq use` | `cimport` | pq | 25,000,000 | 1.242 | 0.966 | 1.29× |
| `sort` | `csort` |  | 1,000,000 | 0.071 | 0.054 | 1.31× |
| `sort` | `csort` |  | 10,000,000 | 1.595 | 0.523 | 3.05× |
| `sort` | `csort` |  | 25,000,000 | 4.788 | 1.141 | 4.20× |
| `sort` | `csort` | str | 1,000,000 | 0.167 | 0.072 | 2.32× |
| `sort` | `csort` | str | 10,000,000 | 3.391 | 0.738 | 4.59× |
| `sort` | `csort` | str | 25,000,000 | 9.891 | 1.929 | 5.13× |
| `hashsort` | `csort` |  | 1,000,000 | 0.344 | 0.052 | 6.62× |
| `hashsort` | `csort` |  | 10,000,000 | 4.209 | 0.497 | 8.47× |
| `hashsort` | `csort` |  | 25,000,000 | 11.616 | 1.105 | 10.51× |
| `merge` | `cmerge` |  | 1,000,000 | 0.111 | 0.052 | 2.13× |
| `merge` | `cmerge` |  | 10,000,000 | 2.233 | 0.385 | 5.80× |
| `merge` | `cmerge` |  | 25,000,000 | 6.281 | 0.841 | 7.47× |
| `merge` | `cmerge` | 11 | 1,000,000 | 0.142 | 0.079 | 1.80× |
| `merge` | `cmerge` | 11 | 10,000,000 | 2.051 | 0.468 | 4.38× |
| `merge` | `cmerge` | 11 | 25,000,000 | 4.613 | 1.025 | 4.50× |
| `fmerge` | `cmerge` |  | 1,000,000 | 0.157 | 0.050 | 3.14× |
| `fmerge` | `cmerge` |  | 10,000,000 | 1.872 | 0.384 | 4.88× |
| `fmerge` | `cmerge` |  | 25,000,000 | 4.179 | 0.825 | 5.07× |
| `join` | `cmerge` |  | 1,000,000 | 0.141 | 0.047 | 3.00× |
| `join` | `cmerge` |  | 10,000,000 | 1.839 | 0.366 | 5.02× |
| `join` | `cmerge` |  | 25,000,000 | 4.104 | 0.818 | 5.02× |
| `joinby` | `cjoinby` |  | 1,000,000 | 1.210 | 0.043 | 28.14× |
| `joinby` | `cjoinby` |  | 10,000,000 | 18.935 | 0.275 | 68.85× |
| `joinby` | `cjoinby` |  | 25,000,000 | 55.327 | 0.729 | 75.89× |
| `reshape` | `creshape` | wide | 1,000,000 | 0.282 | 0.012 | 23.50× |
| `reshape` | `creshape` | wide | 10,000,000 | 2.990 | 0.083 | 36.02× |
| `reshape` | `creshape` | wide | 25,000,000 | 5.709 | 0.222 | 25.72× |
| `reshape` | `creshape` | long | 1,000,000 | 0.059 | 0.008 | 7.37× |
| `reshape` | `creshape` | long | 10,000,000 | 0.468 | 0.041 | 11.41× |
| `reshape` | `creshape` | long | 25,000,000 | 1.846 | 0.089 | 20.74× |
| `greshape` | `creshape` | wide | 1,000,000 | 0.151 | 0.011 | 13.73× |
| `greshape` | `creshape` | wide | 10,000,000 | 1.229 | 0.080 | 15.36× |
| `greshape` | `creshape` | wide | 25,000,000 | 3.015 | 0.210 | 14.36× |
| `greshape` | `creshape` | long | 1,000,000 | 0.051 | 0.007 | 7.29× |
| `greshape` | `creshape` | long | 10,000,000 | 0.343 | 0.039 | 8.79× |
| `greshape` | `creshape` | long | 25,000,000 | 0.818 | 0.098 | 8.35× |
| `fastreshape` | `creshape` | wide | 1,000,000 | 5.232 | 0.011 | 475.64× |
| `fastreshape` | `creshape` | wide | 10,000,000 | 57.796 | 0.087 | 664.32× |
| `fastreshape` | `creshape` | wide | 25,000,000 | 120.704 | 0.233 | 518.04× |
| `fastreshape` | `creshape` | long | 1,000,000 | 0.606 | 0.007 | 86.57× |
| `fastreshape` | `creshape` | long | 10,000,000 | 6.705 | 0.040 | 167.62× |
| `fastreshape` | `creshape` | long | 25,000,000 | 17.441 | 0.095 | 183.59× |
| `collapse` | `ccollapse` | mean | 1,000,000 | 0.037 | 0.007 | 5.29× |
| `collapse` | `ccollapse` | mean | 10,000,000 | 0.342 | 0.046 | 7.43× |
| `collapse` | `ccollapse` | mean | 25,000,000 | 0.891 | 0.132 | 6.75× |
| `collapse` | `ccollapse` | stats | 1,000,000 | 0.043 | 0.009 | 4.78× |
| `collapse` | `ccollapse` | stats | 10,000,000 | 0.476 | 0.080 | 5.95× |
| `collapse` | `ccollapse` | stats | 25,000,000 | 1.220 | 0.242 | 5.04× |
| `collapse` | `ccollapse` | str | 1,000,000 | 0.040 | 0.010 | 4.00× |
| `collapse` | `ccollapse` | str | 10,000,000 | 0.584 | 0.113 | 5.17× |
| `collapse` | `ccollapse` | str | 25,000,000 | 1.142 | 0.231 | 4.94× |
| `collapse` | `ccollapse` | w | 1,000,000 | 0.082 | 0.007 | 11.71× |
| `collapse` | `ccollapse` | w | 10,000,000 | 1.002 | 0.054 | 18.56× |
| `collapse` | `ccollapse` | w | 25,000,000 | 2.243 | 0.159 | 14.11× |
| `gcollapse` | `ccollapse` | mean | 1,000,000 | 0.076 | 0.006 | 12.67× |
| `gcollapse` | `ccollapse` | mean | 10,000,000 | 0.731 | 0.047 | 15.55× |
| `gcollapse` | `ccollapse` | mean | 25,000,000 | 1.921 | 0.133 | 14.44× |
| `gcollapse` | `ccollapse` | stats | 1,000,000 | 0.078 | 0.009 | 8.67× |
| `gcollapse` | `ccollapse` | stats | 10,000,000 | 0.802 | 0.072 | 11.14× |
| `gcollapse` | `ccollapse` | stats | 25,000,000 | 1.923 | 0.235 | 8.18× |
| `gcollapse` | `ccollapse` | str | 1,000,000 | 0.074 | 0.009 | 8.22× |
| `gcollapse` | `ccollapse` | str | 10,000,000 | 0.789 | 0.073 | 10.81× |
| `gcollapse` | `ccollapse` | str | 25,000,000 | 2.103 | 0.211 | 9.97× |
| `gcollapse` | `ccollapse` | w | 1,000,000 | 0.096 | 0.007 | 13.71× |
| `gcollapse` | `ccollapse` | w | 10,000,000 | 0.880 | 0.042 | 20.95× |
| `gcollapse` | `ccollapse` | w | 25,000,000 | 2.274 | 0.151 | 15.06× |
| `fcollapse` | `ccollapse` | mean | 1,000,000 | 0.182 | 0.005 | 36.40× |
| `fcollapse` | `ccollapse` | mean | 10,000,000 | 1.607 | 0.040 | 40.17× |
| `fcollapse` | `ccollapse` | mean | 25,000,000 | 4.101 | 0.146 | 28.09× |
| `fcollapse` | `ccollapse` | stats | 1,000,000 | 0.325 | 0.010 | 32.50× |
| `fcollapse` | `ccollapse` | stats | 10,000,000 | 3.328 | 0.077 | 43.22× |
| `fcollapse` | `ccollapse` | stats | 25,000,000 | 8.812 | 0.249 | 35.39× |
| `fcollapse` | `ccollapse` | str | 1,000,000 | 0.516 | 0.010 | 51.60× |
| `fcollapse` | `ccollapse` | str | 10,000,000 | 4.932 | 0.070 | 70.46× |
| `fcollapse` | `ccollapse` | str | 25,000,000 | 12.297 | 0.219 | 56.15× |
| `fcollapse` | `ccollapse` | w | 1,000,000 | 0.207 | 0.007 | 29.57× |
| `fcollapse` | `ccollapse` | w | 10,000,000 | 2.049 | 0.044 | 46.57× |
| `fcollapse` | `ccollapse` | w | 25,000,000 | 5.243 | 0.162 | 32.36× |
| `egen` | `cegen` | mean | 1,000,000 | 0.259 | 0.009 | 28.78× |
| `egen` | `cegen` | mean | 10,000,000 | 3.775 | 0.051 | 74.02× |
| `egen` | `cegen` | mean | 25,000,000 | 11.591 | 0.136 | 85.23× |
| `egen` | `cegen` | tag | 1,000,000 | 0.343 | 0.010 | 34.30× |
| `egen` | `cegen` | tag | 10,000,000 | 4.683 | 0.083 | 56.42× |
| `egen` | `cegen` | tag | 25,000,000 | 13.733 | 0.243 | 56.51× |
| `egen` | `cegen` | group | 1,000,000 | 0.358 | 0.035 | 10.23× |
| `egen` | `cegen` | group | 10,000,000 | 5.172 | 0.672 | 7.70× |
| `egen` | `cegen` | group | 25,000,000 | 15.112 | 1.679 | 9.00× |
| `egen` | `cegen` | median | 1,000,000 | 0.303 | 0.008 | 37.88× |
| `egen` | `cegen` | median | 10,000,000 | 4.412 | 0.064 | 68.94× |
| `egen` | `cegen` | median | 25,000,000 | 13.228 | 0.149 | 88.78× |
| `gegen` | `cegen` | mean | 1,000,000 | 0.056 | 0.007 | 8.00× |
| `gegen` | `cegen` | mean | 10,000,000 | 0.568 | 0.050 | 11.36× |
| `gegen` | `cegen` | mean | 25,000,000 | 1.414 | 0.116 | 12.19× |
| `gegen` | `cegen` | tag | 1,000,000 | 0.043 | 0.010 | 4.30× |
| `gegen` | `cegen` | tag | 10,000,000 | 0.401 | 0.081 | 4.95× |
| `gegen` | `cegen` | tag | 25,000,000 | 1.012 | 0.218 | 4.64× |
| `gegen` | `cegen` | group | 1,000,000 | 0.060 | 0.034 | 1.76× |
| `gegen` | `cegen` | group | 10,000,000 | 0.659 | 0.682 | 0.97× |
| `gegen` | `cegen` | group | 25,000,000 | 1.651 | 1.726 | 0.96× |
| `gegen` | `cegen` | median | 1,000,000 | 0.058 | 0.008 | 7.25× |
| `gegen` | `cegen` | median | 10,000,000 | 0.627 | 0.062 | 10.11× |
| `gegen` | `cegen` | median | 25,000,000 | 1.623 | 0.142 | 11.43× |
| `fegen` | `cegen` | group | 1,000,000 | 0.450 | 0.043 | 10.47× |
| `fegen` | `cegen` | group | 10,000,000 | 4.296 | 0.708 | 6.07× |
| `fegen` | `cegen` | group | 25,000,000 | 10.642 | 1.711 | 6.22× |
| `sample` | `csample` |  | 1,000,000 | 0.192 | 0.025 | 7.68× |
| `sample` | `csample` |  | 10,000,000 | 2.982 | 0.288 | 10.35× |
| `sample` | `csample` |  | 25,000,000 | 8.620 | 0.696 | 12.39× |
| `bsample` | `cbsample` |  | 1,000,000 | 0.194 | 0.056 | 3.46× |
| `bsample` | `cbsample` |  | 10,000,000 | 2.905 | 0.564 | 5.15× |
| `bsample` | `cbsample` |  | 25,000,000 | 8.322 | 1.424 | 5.84× |
| `encode` | `cencode` |  | 1,000,000 | 0.179 | 0.008 | 22.38× |
| `encode` | `cencode` |  | 10,000,000 | 2.456 | 0.049 | 50.12× |
| `encode` | `cencode` |  | 25,000,000 | 7.794 | 0.113 | 68.97× |
| `decode` | `cdecode` |  | 1,000,000 | 0.019 | 0.004 | 4.75× |
| `decode` | `cdecode` |  | 10,000,000 | 0.185 | 0.020 | 9.25× |
| `decode` | `cdecode` |  | 25,000,000 | 0.460 | 0.038 | 12.11× |
| `destring` | `cdestring` |  | 1,000,000 | 0.461 | 0.022 | 20.95× |
| `destring` | `cdestring` |  | 10,000,000 | 4.463 | 0.200 | 22.31× |
| `destring` | `cdestring` |  | 25,000,000 | 11.047 | 0.472 | 23.40× |
| `replace` | `creplace` |  | 1,000,000 | 0.037 | 0.027 | 1.37× |
| `replace` | `creplace` |  | 10,000,000 | 0.375 | 0.224 | 1.67× |
| `replace` | `creplace` |  | 25,000,000 | 0.939 | 0.494 | 1.90× |
| `replace` | `creplace` | if | 1,000,000 | 0.073 | 0.038 | 1.92× |
| `replace` | `creplace` | if | 10,000,000 | 0.748 | 0.293 | 2.55× |
| `replace` | `creplace` | if | 25,000,000 | 1.842 | 0.660 | 2.79× |
| `replace` | `creplace` | float | 1,000,000 | 0.056 | 0.036 | 1.56× |
| `replace` | `creplace` | float | 10,000,000 | 0.673 | 0.327 | 2.06× |
| `replace` | `creplace` | float | 25,000,000 | 1.673 | 0.738 | 2.27× |
| `replace` | `creplace` | int | 1,000,000 | 0.175 | 0.028 | 6.25× |
| `replace` | `creplace` | int | 10,000,000 | 1.757 | 0.184 | 9.55× |
| `replace` | `creplace` | int | 25,000,000 | 4.365 | 0.426 | 10.25× |
| `replace` | `creplace` | str | 1,000,000 | 0.199 | 0.030 | 6.63× |
| `replace` | `creplace` | str | 10,000,000 | 2.355 | 0.257 | 9.16× |
| `replace` | `creplace` | str | 25,000,000 | 5.963 | 0.575 | 10.37× |
| `distinct` | `cdistinct` |  | 1,000,000 | 0.706 | 0.049 | 14.41× |
| `distinct` | `cdistinct` |  | 10,000,000 | 11.358 | 0.492 | 23.09× |
| `distinct` | `cdistinct` |  | 25,000,000 | 32.281 | 1.189 | 27.15× |
| `gdistinct` | `cdistinct` |  | 1,000,000 | 0.126 | 0.049 | 2.57× |
| `gdistinct` | `cdistinct` |  | 10,000,000 | 1.325 | 0.487 | 2.72× |
| `gdistinct` | `cdistinct` |  | 25,000,000 | 3.245 | 1.136 | 2.86× |
| `ineqdeco` | `cineq` |  | 1,000,000 | 2.870 | 0.020 | 143.50× |
| `ineqdeco` | `cineq` |  | 10,000,000 | 29.737 | 0.077 | 386.19× |
| `ineqdeco` | `cineq` |  | 25,000,000 | 79.613 | 0.177 | 449.79× |
| `ineqdec0` | `cineq, nonpositive` |  | 1,000,000 | 1.044 | 0.019 | 54.95× |
| `ineqdec0` | `cineq, nonpositive` |  | 10,000,000 | 11.711 | 0.073 | 160.42× |
| `ineqdec0` | `cineq, nonpositive` |  | 25,000,000 | 34.597 | 0.179 | 193.28× |
| `ipolate` | `cinterpolate` |  | 1,000,000 | 1.175 | 0.016 | 73.44× |
| `ipolate` | `cinterpolate` |  | 10,000,000 | 11.849 | 0.155 | 76.45× |
| `ipolate` | `cinterpolate` |  | 25,000,000 | 32.077 | 0.375 | 85.54× |
| `cipolate` | `cinterpolate, cubic` |  | 1,000,000 | 0.869 | 0.016 | 54.31× |
| `cipolate` | `cinterpolate, cubic` |  | 10,000,000 | 9.493 | 0.144 | 65.92× |
| `cipolate` | `cinterpolate, cubic` |  | 25,000,000 | 26.093 | 0.363 | 71.88× |
| `tsfill` | `ctsfill` |  | 1,000,000 | 0.747 | 0.047 | 15.89× |
| `tsfill` | `ctsfill` |  | 10,000,000 | 8.466 | 0.346 | 24.47× |
| `tsfill` | `ctsfill` |  | 25,000,000 | 22.647 | 0.832 | 27.22× |
| `tsfill` | `ctsfill` | full | 1,000,000 | 1.060 | 0.040 | 26.50× |
| `tsfill` | `ctsfill` | full | 10,000,000 | 11.306 | 0.311 | 36.35× |
| `tsfill` | `ctsfill` | full | 25,000,000 | 29.844 | 0.763 | 39.11× |
| `tsfill` | `ctsfill` | ts | 1,000,000 | 0.712 | 0.044 | 16.18× |
| `tsfill` | `ctsfill` | ts | 10,000,000 | 8.094 | 0.341 | 23.74× |
| `tsfill` | `ctsfill` | ts | 25,000,000 | 21.554 | 0.846 | 25.48× |
| `split` | `csplit` |  | 1,000,000 | 2.105 | 0.015 | 140.33× |
| `split` | `csplit` |  | 10,000,000 | 15.599 | 0.090 | 173.32× |
| `split` | `csplit` |  | 25,000,000 | 37.098 | 0.214 | 173.36× |
| `rangejoin` | `crangejoin` |  | 1,000,000 | 3.497 | 0.222 | 15.75× |
| `rangejoin` | `crangejoin` |  | 10,000,000 | 37.027 | 1.832 | 20.21× |
| `rangejoin` | `crangejoin` |  | 25,000,000 | 103.538 | 5.725 | 18.09× |
| `rangejoin` | `crangejoin` | wide | 1,000,000 | 5.725 | 0.228 | 25.11× |
| `rangejoin` | `crangejoin` | wide | 10,000,000 | 69.301 | 2.418 | 28.66× |
| `geonear` | `cgeonear` |  | 1,000,000 | 12.464 | 0.045 | 276.98× |
| `geonear` | `cgeonear` |  | 10,000,000 | 125.652 | 0.471 | 266.78× |
| `geodist` | `cgeonear` |  | 1,000,000 | 1.998 | 0.034 | 58.76× |
| `geodist` | `cgeonear` |  | 10,000,000 | 11.217 | 0.259 | 43.31× |
| `geodist` | `cgeonear` |  | 25,000,000 | 26.037 | 0.634 | 41.07× |
| `gstats winsor` | `cwinsor` |  | 1,000,000 | 0.189 | 0.036 | 5.25× |
| `gstats winsor` | `cwinsor` |  | 10,000,000 | 1.120 | 0.319 | 3.51× |
| `gstats winsor` | `cwinsor` |  | 25,000,000 | 2.297 | 0.628 | 3.66× |
| `winsor2` | `cwinsor` |  | 1,000,000 | 0.781 | 0.034 | 22.97× |
| `winsor2` | `cwinsor` |  | 10,000,000 | 10.599 | 0.302 | 35.10× |
| `winsor2` | `cwinsor` |  | 25,000,000 | 32.405 | 0.671 | 48.29× |
| `rangestat` | `crangestat` |  | 1,000,000 | 2.343 | 0.016 | 146.44× |
| `rangestat` | `crangestat` |  | 10,000,000 | 23.203 | 0.124 | 187.12× |
| `rangestat` | `crangestat` |  | 25,000,000 | 57.853 | 0.278 | 208.10× |
| `rangestat` | `crangestat` | stats | 1,000,000 | 4.218 | 0.021 | 200.86× |
| `rangestat` | `crangestat` | stats | 10,000,000 | 41.407 | 0.172 | 240.74× |
| `rangestat` | `crangestat` | stats | 25,000,000 | 100.777 | 0.403 | 250.07× |
| `rangestat` | `crangestat` | x | 1,000,000 | 2.465 | 0.020 | 123.25× |
| `rangestat` | `crangestat` | x | 10,000,000 | 28.779 | 0.191 | 150.68× |
| `binscatter` | `cbinscatter` |  | 1,000,000 | 1.185 | 0.109 | 10.87× |
| `binscatter` | `cbinscatter` |  | 10,000,000 | 7.734 | 0.261 | 29.63× |
| `binscatter` | `cbinscatter` |  | 25,000,000 | 18.210 | 0.459 | 39.67× |
| `binscatter` | `cbinscatter` | controls | 1,000,000 | 1.416 | 0.117 | 12.10× |
| `binscatter` | `cbinscatter` | controls | 10,000,000 | 9.497 | 0.351 | 27.06× |
| `binscatter` | `cbinscatter` | controls | 25,000,000 | 21.611 | 0.721 | 29.97× |
| `binscatter2` | `cbinscatter` |  | 1,000,000 | 0.674 | 0.106 | 6.36× |
| `binscatter2` | `cbinscatter` |  | 10,000,000 | 3.143 | 0.272 | 11.56× |
| `binscatter2` | `cbinscatter` |  | 25,000,000 | 7.137 | 0.525 | 13.59× |
| `binsreg` | `cbinscatter` |  | 1,000,000 | 0.663 | 0.105 | 6.31× |
| `binsreg` | `cbinscatter` |  | 10,000,000 | 4.711 | 0.262 | 17.98× |
| `binsreg` | `cbinscatter` |  | 25,000,000 | 11.632 | 0.538 | 21.62× |
| `binsreg` | `cbinscatter` | absorb | 1,000,000 | 4.407 | 0.128 | 34.43× |
| `binsreg` | `cbinscatter` | absorb | 10,000,000 | 48.374 | 0.363 | 133.26× |
| `binsreg` | `cbinscatter` | absorb | 25,000,000 | 125.924 | 0.956 | 131.72× |
| `binsreg` | `cbinscatter` | controls | 1,000,000 | 1.181 | 0.117 | 10.09× |
| `binsreg` | `cbinscatter` | controls | 10,000,000 | 7.224 | 0.336 | 21.50× |
| `binsreg` | `cbinscatter` | controls | 25,000,000 | 18.812 | 0.702 | 26.80× |
| `reghdfe` | `creghdfe` |  | 1,000,000 | 1.110 | 0.033 | 33.64× |
| `reghdfe` | `creghdfe` |  | 10,000,000 | 11.151 | 0.156 | 71.48× |
| `reghdfe` | `creghdfe` |  | 25,000,000 | 28.005 | 0.367 | 76.31× |
| `reghdfe` | `creghdfe` | 1fe | 1,000,000 | 0.250 | 0.024 | 10.42× |
| `reghdfe` | `creghdfe` | 1fe | 10,000,000 | 2.141 | 0.127 | 16.86× |
| `reghdfe` | `creghdfe` | 1fe | 25,000,000 | 5.357 | 0.319 | 16.79× |
| `reghdfe` | `creghdfe` | 3fe | 1,000,000 | 1.858 | 0.033 | 56.30× |
| `reghdfe` | `creghdfe` | 3fe | 10,000,000 | 18.935 | 0.178 | 106.38× |
| `reghdfe` | `creghdfe` | 3fe | 25,000,000 | 47.562 | 0.441 | 107.85× |
| `reghdfe` | `creghdfe` | cluster | 1,000,000 | 0.635 | 0.030 | 21.17× |
| `reghdfe` | `creghdfe` | cluster | 10,000,000 | 5.728 | 0.161 | 35.58× |
| `reghdfe` | `creghdfe` | cluster | 25,000,000 | 14.274 | 0.379 | 37.66× |
| `reghdfe` | `creghdfe` | aw | 1,000,000 | 1.132 | 0.048 | 23.58× |
| `reghdfe` | `creghdfe` | aw | 10,000,000 | 11.335 | 0.228 | 49.71× |
| `reghdfe` | `creghdfe` | aw | 25,000,000 | 28.209 | 0.524 | 53.83× |
| `fereg` | `creghdfe` |  | 1,000,000 | 0.057 | 0.029 | 1.97× |
| `fereg` | `creghdfe` |  | 10,000,000 | 0.329 | 0.154 | 2.14× |
| `fereg` | `creghdfe` |  | 25,000,000 | 0.756 | 0.352 | 2.15× |
| `gregress` | `creghdfe` |  | 1,000,000 | 0.277 | 0.026 | 10.65× |
| `gregress` | `creghdfe` |  | 10,000,000 | 1.323 | 0.158 | 8.37× |
| `gregress` | `creghdfe` |  | 25,000,000 | 3.225 | 0.361 | 8.93× |
| `ivreghdfe` | `civreghdfe` |  | 1,000,000 | 2.942 | 0.048 | 61.29× |
| `ivreghdfe` | `civreghdfe` |  | 10,000,000 | 19.520 | 0.236 | 82.71× |
| `ivreghdfe` | `civreghdfe` |  | 25,000,000 | 50.857 | 0.566 | 89.85× |
| `ivreghdfe` | `civreghdfe` | 3fe | 1,000,000 | 3.566 | 0.039 | 91.44× |
| `ivreghdfe` | `civreghdfe` | 3fe | 10,000,000 | 27.407 | 0.247 | 110.96× |
| `ivreghdfe` | `civreghdfe` | 3fe | 25,000,000 | 68.784 | 0.592 | 116.19× |
| `ivreghdfe` | `civreghdfe` | cluster | 1,000,000 | 5.631 | 0.046 | 122.41× |
| `ivreghdfe` | `civreghdfe` | cluster | 10,000,000 | 35.029 | 0.300 | 116.76× |
| `ivreghdfe` | `civreghdfe` | cluster | 25,000,000 | 86.439 | 0.666 | 129.79× |
| `givregress` | `civreghdfe` |  | 1,000,000 | 0.314 | 0.034 | 9.24× |
| `givregress` | `civreghdfe` |  | 10,000,000 | 1.595 | 0.224 | 7.12× |
| `givregress` | `civreghdfe` |  | 25,000,000 | 4.057 | 0.513 | 7.91× |
| `ppmlhdfe` | `cppmlhdfe` |  | 1,000,000 | 4.899 | 0.109 | 44.94× |
| `ppmlhdfe` | `cppmlhdfe` |  | 10,000,000 | 50.477 | 0.799 | 63.18× |
| `ppmlhdfe` | `cppmlhdfe` | 1fe | 1,000,000 | 2.520 | 0.082 | 30.73× |
| `ppmlhdfe` | `cppmlhdfe` | 1fe | 10,000,000 | 24.572 | 0.750 | 32.76× |
| `ppmlhdfe` | `cppmlhdfe` | 3fe | 1,000,000 | 6.113 | 0.135 | 45.28× |
| `ppmlhdfe` | `cppmlhdfe` | 3fe | 10,000,000 | 66.979 | 1.129 | 59.33× |
| `ppmlhdfe` | `cppmlhdfe` | cluster | 1,000,000 | 4.345 | 0.100 | 43.45× |
| `ppmlhdfe` | `cppmlhdfe` | cluster | 10,000,000 | 45.050 | 0.790 | 57.03× |
| `feppml` | `cppmlhdfe` |  | 1,000,000 | 0.358 | 0.099 | 3.62× |
| `feppml` | `cppmlhdfe` |  | 10,000,000 | 2.915 | 0.784 | 3.72× |
| `feppml` | `cppmlhdfe` |  | 25,000,000 | 7.501 | 1.917 | 3.91× |
| `gpoisson` | `cppmlhdfe` |  | 1,000,000 | 0.560 | 0.092 | 6.09× |
| `gpoisson` | `cppmlhdfe` |  | 10,000,000 | 4.920 | 0.799 | 6.16× |
| `hdfe` | `chdfe` |  | 1,000,000 | 1.605 | 0.022 | 72.95× |
| `hdfe` | `chdfe` |  | 10,000,000 | 22.305 | 0.175 | 127.46× |
| `hdfe` | `chdfe` |  | 25,000,000 | 59.667 | 0.411 | 145.18× |
| `hdfe` | `chdfe` | 1fe | 1,000,000 | 0.374 | 0.017 | 22.00× |
| `hdfe` | `chdfe` | 1fe | 10,000,000 | 5.018 | 0.137 | 36.63× |
| `hdfe` | `chdfe` | 1fe | 25,000,000 | 13.056 | 0.318 | 41.06× |
| `hdfe` | `chdfe` | 3fe | 1,000,000 | 2.640 | 0.025 | 105.60× |
| `hdfe` | `chdfe` | 3fe | 10,000,000 | 40.209 | 0.206 | 195.19× |
| `hdfe` | `chdfe` | 3fe | 25,000,000 | 109.935 | 0.475 | 231.44× |
| `hdfe` | `chdfe` | many | 1,000,000 | 2.218 | 0.027 | 82.15× |
| `hdfe` | `chdfe` | many | 10,000,000 | 27.085 | 0.310 | 87.37× |
| `hdfe` | `chdfe` | many | 25,000,000 | 70.592 | 0.537 | 131.46× |
| `psmatch2` | `cpsmatch` |  | 1,000,000 | 2.116 | 0.525 | 4.03× |
| `psmatch2` | `cpsmatch` |  | 10,000,000 | 20.984 | 3.840 | 5.46× |
| `psmatch2` | `cpsmatch` |  | 25,000,000 | 51.887 | 9.355 | 5.55× |
| `psmatch2` | `cpsmatch` | nn5 | 1,000,000 | 11.332 | 0.563 | 20.13× |
| `psmatch2` | `cpsmatch` | nn5 | 10,000,000 | 111.371 | 3.971 | 28.05× |
| `psmatch2` | `cpsmatch` | probit | 1,000,000 | 2.086 | 0.547 | 3.81× |
| `psmatch2` | `cpsmatch` | probit | 10,000,000 | 19.242 | 3.774 | 5.10× |
| `psmatch2` | `cpsmatch` | ate | 1,000,000 | 3.045 | 0.557 | 5.47× |
| `psmatch2` | `cpsmatch` | ate | 10,000,000 | 28.727 | 5.554 | 5.17× |
| `qreg` | `cqreg` |  | 1,000,000 | 4.956 | 0.265 | 18.70× |
| `qreg` | `cqreg` |  | 10,000,000 | 56.192 | 1.962 | 28.64× |
