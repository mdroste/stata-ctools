# Timings and speedups

Speedup is the reference time divided by the ctools time. See the [workloads](../../performance/README.md) and [run settings](manifest.json).

- `cregress` also runs as `creg`.
- `csummarize` also runs as `csu`, `csum`, `csumm`.
- `cgenerate` also runs as `cgen`.

| Stata command | ctools command | Case | Observations | Stata (s) | ctools (s) | Speedup |
|---|---|---|---:|---:|---:|---:|
| `export` | `cexport` |  | 1,000,000 | 4.113 | 0.127 | 32.39× |
| `export` | `cexport` |  | 10,000,000 | 39.900 | 0.568 | 70.25× |
| `export` | `cexport` |  | 25,000,000 | 100.219 | 1.635 | 61.30× |
| `export` | `cexport` | excel | 1,000,000 | 51.054 | 0.958 | 53.29× |
| `export` | `cexport` | spss | 1,000,000 | 2.005 | 0.155 | 12.94× |
| `export` | `cexport` | spss | 10,000,000 | 19.330 | 1.485 | 13.02× |
| `export` | `cexport` | sasxport8 | 1,000,000 | 4.169 | 0.133 | 31.35× |
| `export` | `cexport` | sasxport8 | 10,000,000 | 43.824 | 1.113 | 39.37× |
| `export` | `cexport` | dbase | 1,000,000 | 6.665 | 0.249 | 26.77× |
| `export` | `cexport` | dbase | 10,000,000 | 66.696 | 2.136 | 31.22× |
| `pq save` | `cexport` | pq | 1,000,000 | 0.336 | 0.086 | 3.91× |
| `pq save` | `cexport` | pq | 10,000,000 | 3.008 | 0.422 | 7.13× |
| `pq save` | `cexport` | pq | 25,000,000 | 7.671 | 1.171 | 6.55× |
| `import` | `cimport` |  | 1,000,000 | 3.324 | 0.079 | 42.08× |
| `import` | `cimport` |  | 10,000,000 | 33.095 | 0.689 | 48.03× |
| `import` | `cimport` |  | 25,000,000 | 83.476 | 1.657 | 50.38× |
| `import` | `cimport` | excel | 1,000,000 | 35.406 | 0.950 | 37.27× |
| `import` | `cimport` | spss | 1,000,000 | 1.893 | 0.140 | 13.52× |
| `import` | `cimport` | spss | 10,000,000 | 19.219 | 1.353 | 14.20× |
| `import` | `cimport` | sas | 1,000,000 | 1.581 | 0.062 | 25.50× |
| `import` | `cimport` | sas | 10,000,000 | 16.016 | 0.614 | 26.08× |
| `import` | `cimport` | sasxport8 | 1,000,000 | 1.862 | 0.066 | 28.21× |
| `import` | `cimport` | sasxport8 | 10,000,000 | 18.656 | 0.593 | 31.46× |
| `import` | `cimport` | dbase | 1,000,000 | 2.092 | 0.067 | 31.22× |
| `import` | `cimport` | dbase | 10,000,000 | 21.011 | 0.560 | 37.52× |
| `import` | `cimport` | parquet | 1,000,000 | 0.214 | 0.034 | 6.29× |
| `import` | `cimport` | parquet | 10,000,000 | 2.555 | 0.325 | 7.86× |
| `import` | `cimport` | parquet | 25,000,000 | 6.145 | 0.862 | 7.13× |
| `pq use` | `cimport` | pq | 1,000,000 | 0.094 | 0.037 | 2.54× |
| `pq use` | `cimport` | pq | 10,000,000 | 0.706 | 0.342 | 2.06× |
| `pq use` | `cimport` | pq | 25,000,000 | 1.446 | 0.824 | 1.75× |
| `collapse (count)` | `csql` | count | 1,000,000 | 0.026 | 0.019 | 1.37× |
| `collapse (count)` | `csql` | count | 10,000,000 | 0.295 | 0.061 | 4.84× |
| `collapse (count)` | `csql` | count | 25,000,000 | 0.782 | 0.143 | 5.47× |
| `sort` | `csort` |  | 1,000,000 | 0.078 | 0.039 | 2.00× |
| `sort` | `csort` |  | 10,000,000 | 1.843 | 0.329 | 5.60× |
| `sort` | `csort` |  | 25,000,000 | 5.090 | 0.767 | 6.64× |
| `sort` | `csort` | str | 1,000,000 | 0.186 | 0.040 | 4.65× |
| `sort` | `csort` | str | 10,000,000 | 3.402 | 0.427 | 7.97× |
| `sort` | `csort` | str | 25,000,000 | 10.017 | 1.062 | 9.43× |
| `merge` | `cmerge` |  | 1,000,000 | 0.114 | 0.036 | 3.17× |
| `merge` | `cmerge` |  | 10,000,000 | 2.510 | 0.268 | 9.37× |
| `merge` | `cmerge` |  | 25,000,000 | 6.752 | 0.742 | 9.10× |
| `merge` | `cmerge` | 11 | 1,000,000 | 0.174 | 0.023 | 7.57× |
| `merge` | `cmerge` | 11 | 10,000,000 | 2.163 | 0.275 | 7.87× |
| `merge` | `cmerge` | 11 | 25,000,000 | 6.440 | 0.612 | 10.52× |
| `join` | `cmerge` |  | 1,000,000 | 0.162 | 0.030 | 5.40× |
| `join` | `cmerge` |  | 10,000,000 | 1.996 | 0.266 | 7.50× |
| `join` | `cmerge` |  | 25,000,000 | 4.500 | 0.744 | 6.05× |
| `joinby` | `cjoinby` |  | 1,000,000 | 1.248 | 0.029 | 43.03× |
| `joinby` | `cjoinby` |  | 10,000,000 | 21.440 | 0.280 | 76.57× |
| `joinby` | `cjoinby` |  | 25,000,000 | 59.465 | 0.728 | 81.68× |
| `append` | `cappend` |  | 1,000,000 | 0.157 | 0.016 | 9.81× |
| `append` | `cappend` |  | 10,000,000 | 1.582 | 0.140 | 11.30× |
| `append` | `cappend` |  | 25,000,000 | 3.960 | 0.343 | 11.55× |
| `append` | `cappend` | many | 1,000,000 | 0.154 | 0.017 | 9.06× |
| `append` | `cappend` | many | 10,000,000 | 1.546 | 0.146 | 10.59× |
| `append` | `cappend` | many | 25,000,000 | 3.840 | 0.355 | 10.82× |
| `append` | `cappend` | wide | 1,000,000 | 0.656 | 0.063 | 10.41× |
| `append` | `cappend` | wide | 10,000,000 | 7.102 | 0.642 | 11.06× |
| `append` | `cappend` | str | 1,000,000 | 0.477 | 0.099 | 4.82× |
| `append` | `cappend` | str | 10,000,000 | 4.710 | 0.927 | 5.08× |
| `reshape` | `creshape` | wide | 1,000,000 | 0.391 | 0.007 | 55.86× |
| `reshape` | `creshape` | wide | 10,000,000 | 4.032 | 0.051 | 79.06× |
| `reshape` | `creshape` | wide | 25,000,000 | 5.905 | 0.132 | 44.73× |
| `reshape` | `creshape` | long | 1,000,000 | 0.058 | 0.005 | 11.60× |
| `reshape` | `creshape` | long | 10,000,000 | 0.560 | 0.024 | 23.33× |
| `reshape` | `creshape` | long | 25,000,000 | 2.145 | 0.056 | 38.30× |
| `greshape` | `creshape` | wide | 1,000,000 | 0.172 | 0.008 | 21.50× |
| `greshape` | `creshape` | wide | 10,000,000 | 1.272 | 0.044 | 28.91× |
| `greshape` | `creshape` | wide | 25,000,000 | 3.255 | 0.112 | 29.06× |
| `greshape` | `creshape` | long | 1,000,000 | 0.052 | 0.004 | 13.00× |
| `greshape` | `creshape` | long | 10,000,000 | 0.326 | 0.025 | 13.04× |
| `greshape` | `creshape` | long | 25,000,000 | 0.852 | 0.056 | 15.21× |
| `fastreshape` | `creshape` | wide | 1,000,000 | 5.383 | 0.007 | 769.00× |
| `fastreshape` | `creshape` | wide | 10,000,000 | 58.431 | 0.049 | 1192.47× |
| `fastreshape` | `creshape` | wide | 25,000,000 | 123.613 | 0.130 | 950.87× |
| `fastreshape` | `creshape` | long | 1,000,000 | 0.675 | 0.004 | 168.75× |
| `fastreshape` | `creshape` | long | 10,000,000 | 7.013 | 0.025 | 280.52× |
| `fastreshape` | `creshape` | long | 25,000,000 | 18.153 | 0.056 | 324.16× |
| `collapse` | `ccollapse` | mean | 1,000,000 | 0.031 | 0.005 | 6.20× |
| `collapse` | `ccollapse` | mean | 10,000,000 | 0.378 | 0.028 | 13.50× |
| `collapse` | `ccollapse` | mean | 25,000,000 | 0.885 | 0.105 | 8.43× |
| `collapse` | `ccollapse` | stats | 1,000,000 | 0.044 | 0.006 | 7.33× |
| `collapse` | `ccollapse` | stats | 10,000,000 | 0.484 | 0.041 | 11.80× |
| `collapse` | `ccollapse` | stats | 25,000,000 | 1.244 | 0.144 | 8.64× |
| `collapse` | `ccollapse` | str | 1,000,000 | 0.042 | 0.006 | 7.00× |
| `collapse` | `ccollapse` | str | 10,000,000 | 0.443 | 0.049 | 9.04× |
| `collapse` | `ccollapse` | str | 25,000,000 | 1.174 | 0.136 | 8.63× |
| `collapse` | `ccollapse` | w | 1,000,000 | 0.083 | 0.005 | 16.60× |
| `collapse` | `ccollapse` | w | 10,000,000 | 0.873 | 0.032 | 27.28× |
| `collapse` | `ccollapse` | w | 25,000,000 | 2.247 | 0.123 | 18.27× |
| `gcollapse` | `ccollapse` | mean | 1,000,000 | 0.078 | 0.003 | 26.00× |
| `gcollapse` | `ccollapse` | mean | 10,000,000 | 0.701 | 0.026 | 26.96× |
| `gcollapse` | `ccollapse` | mean | 25,000,000 | 1.998 | 0.105 | 19.03× |
| `gcollapse` | `ccollapse` | stats | 1,000,000 | 0.081 | 0.006 | 13.50× |
| `gcollapse` | `ccollapse` | stats | 10,000,000 | 0.777 | 0.041 | 18.95× |
| `gcollapse` | `ccollapse` | stats | 25,000,000 | 1.885 | 0.152 | 12.40× |
| `gcollapse` | `ccollapse` | str | 1,000,000 | 0.076 | 0.006 | 12.67× |
| `gcollapse` | `ccollapse` | str | 10,000,000 | 0.823 | 0.051 | 16.14× |
| `gcollapse` | `ccollapse` | str | 25,000,000 | 2.141 | 0.138 | 15.51× |
| `gcollapse` | `ccollapse` | w | 1,000,000 | 0.097 | 0.005 | 19.40× |
| `gcollapse` | `ccollapse` | w | 10,000,000 | 0.918 | 0.032 | 28.69× |
| `gcollapse` | `ccollapse` | w | 25,000,000 | 2.339 | 0.123 | 19.02× |
| `fcollapse` | `ccollapse` | mean | 1,000,000 | 0.184 | 0.004 | 46.00× |
| `fcollapse` | `ccollapse` | mean | 10,000,000 | 1.633 | 0.024 | 68.04× |
| `fcollapse` | `ccollapse` | mean | 25,000,000 | 4.164 | 0.116 | 35.90× |
| `fcollapse` | `ccollapse` | stats | 1,000,000 | 0.340 | 0.005 | 68.00× |
| `fcollapse` | `ccollapse` | stats | 10,000,000 | 3.395 | 0.042 | 80.83× |
| `fcollapse` | `ccollapse` | stats | 25,000,000 | 8.732 | 0.156 | 55.97× |
| `fcollapse` | `ccollapse` | str | 1,000,000 | 0.501 | 0.006 | 83.50× |
| `fcollapse` | `ccollapse` | str | 10,000,000 | 4.934 | 0.047 | 104.98× |
| `fcollapse` | `ccollapse` | str | 25,000,000 | 12.511 | 0.138 | 90.66× |
| `fcollapse` | `ccollapse` | w | 1,000,000 | 0.206 | 0.004 | 51.50× |
| `fcollapse` | `ccollapse` | w | 10,000,000 | 2.101 | 0.031 | 67.77× |
| `fcollapse` | `ccollapse` | w | 25,000,000 | 5.303 | 0.130 | 40.79× |
| `egen` | `cegen` | mean | 1,000,000 | 0.270 | 0.006 | 45.00× |
| `egen` | `cegen` | mean | 10,000,000 | 4.736 | 0.044 | 107.64× |
| `egen` | `cegen` | mean | 25,000,000 | 12.739 | 0.112 | 113.74× |
| `egen` | `cegen` | tag | 1,000,000 | 0.349 | 0.009 | 38.78× |
| `egen` | `cegen` | tag | 10,000,000 | 5.509 | 0.074 | 74.45× |
| `egen` | `cegen` | tag | 25,000,000 | 14.920 | 0.242 | 61.65× |
| `egen` | `cegen` | group | 1,000,000 | 0.370 | 0.010 | 37.00× |
| `egen` | `cegen` | group | 10,000,000 | 5.873 | 0.074 | 79.36× |
| `egen` | `cegen` | group | 25,000,000 | 16.329 | 0.199 | 82.06× |
| `egen` | `cegen` | median | 1,000,000 | 0.311 | 0.008 | 38.88× |
| `egen` | `cegen` | median | 10,000,000 | 5.104 | 0.096 | 53.17× |
| `egen` | `cegen` | median | 25,000,000 | 14.412 | 0.138 | 104.43× |
| `gegen` | `cegen` | mean | 1,000,000 | 0.058 | 0.007 | 8.29× |
| `gegen` | `cegen` | mean | 10,000,000 | 0.583 | 0.040 | 14.57× |
| `gegen` | `cegen` | mean | 25,000,000 | 1.457 | 0.104 | 14.01× |
| `gegen` | `cegen` | tag | 1,000,000 | 0.044 | 0.009 | 4.89× |
| `gegen` | `cegen` | tag | 10,000,000 | 0.409 | 0.076 | 5.38× |
| `gegen` | `cegen` | tag | 25,000,000 | 1.038 | 0.217 | 4.78× |
| `gegen` | `cegen` | group | 1,000,000 | 0.060 | 0.010 | 6.00× |
| `gegen` | `cegen` | group | 10,000,000 | 0.673 | 0.080 | 8.41× |
| `gegen` | `cegen` | group | 25,000,000 | 1.662 | 0.190 | 8.75× |
| `gegen` | `cegen` | median | 1,000,000 | 0.059 | 0.007 | 8.43× |
| `gegen` | `cegen` | median | 10,000,000 | 0.646 | 0.055 | 11.75× |
| `gegen` | `cegen` | median | 25,000,000 | 1.721 | 0.137 | 12.56× |
| `sample` | `csample` |  | 1,000,000 | 0.192 | 0.022 | 8.73× |
| `sample` | `csample` |  | 10,000,000 | 3.131 | 0.175 | 17.89× |
| `sample` | `csample` |  | 25,000,000 | 8.500 | 0.428 | 19.86× |
| `bsample` | `cbsample` |  | 1,000,000 | 0.192 | 0.043 | 4.47× |
| `bsample` | `cbsample` |  | 10,000,000 | 3.053 | 0.418 | 7.30× |
| `bsample` | `cbsample` |  | 25,000,000 | 8.054 | 1.049 | 7.68× |
| `encode` | `cencode` |  | 1,000,000 | 0.183 | 0.006 | 30.50× |
| `encode` | `cencode` |  | 10,000,000 | 2.670 | 0.063 | 42.38× |
| `encode` | `cencode` |  | 25,000,000 | 8.129 | 0.107 | 75.97× |
| `decode` | `cdecode` |  | 1,000,000 | 0.019 | 0.002 | 9.50× |
| `decode` | `cdecode` |  | 10,000,000 | 0.184 | 0.014 | 13.14× |
| `decode` | `cdecode` |  | 25,000,000 | 0.468 | 0.067 | 6.99× |
| `destring` | `cdestring` |  | 1,000,000 | 0.487 | 0.014 | 34.79× |
| `destring` | `cdestring` |  | 10,000,000 | 4.748 | 0.131 | 36.24× |
| `destring` | `cdestring` |  | 25,000,000 | 11.699 | 0.321 | 36.45× |
| `replace` | `creplace` |  | 1,000,000 | 0.038 | 0.011 | 3.45× |
| `replace` | `creplace` |  | 10,000,000 | 0.376 | 0.090 | 4.18× |
| `replace` | `creplace` |  | 25,000,000 | 0.936 | 0.226 | 4.14× |
| `replace` | `creplace` | if | 1,000,000 | 0.074 | 0.017 | 4.35× |
| `replace` | `creplace` | if | 10,000,000 | 0.708 | 0.116 | 6.10× |
| `replace` | `creplace` | if | 25,000,000 | 1.849 | 0.279 | 6.63× |
| `replace` | `creplace` | float | 1,000,000 | 0.057 | 0.025 | 2.28× |
| `replace` | `creplace` | float | 10,000,000 | 0.675 | 0.262 | 2.58× |
| `replace` | `creplace` | float | 25,000,000 | 1.710 | 0.632 | 2.71× |
| `replace` | `creplace` | int | 1,000,000 | 0.179 | 0.022 | 8.14× |
| `replace` | `creplace` | int | 10,000,000 | 1.773 | 0.125 | 14.18× |
| `replace` | `creplace` | int | 25,000,000 | 4.422 | 0.308 | 14.36× |
| `replace` | `creplace` | str | 1,000,000 | 0.213 | 0.022 | 9.68× |
| `replace` | `creplace` | str | 10,000,000 | 2.451 | 0.208 | 11.78× |
| `replace` | `creplace` | str | 25,000,000 | 6.179 | 0.521 | 11.86× |
| `generate` | `cgenerate` |  | 1,000,000 | 0.067 | 0.022 | 3.05× |
| `generate` | `cgenerate` |  | 10,000,000 | 1.505 | 0.398 | 3.78× |
| `generate` | `cgenerate` |  | 25,000,000 | 1.774 | 0.471 | 3.77× |
| `generate` | `cgenerate` | if | 1,000,000 | 0.118 | 0.037 | 3.19× |
| `generate` | `cgenerate` | if | 10,000,000 | 2.724 | 0.550 | 4.95× |
| `generate` | `cgenerate` | if | 25,000,000 | 3.094 | 0.547 | 5.66× |
| `generate` | `cgenerate` | float | 1,000,000 | 0.037 | 0.018 | 2.06× |
| `generate` | `cgenerate` | float | 10,000,000 | 0.370 | 0.153 | 2.42× |
| `generate` | `cgenerate` | float | 25,000,000 | 0.916 | 0.376 | 2.44× |
| `generate` | `cgenerate` | fn | 1,000,000 | 0.076 | 0.037 | 2.05× |
| `generate` | `cgenerate` | fn | 10,000,000 | 0.747 | 0.310 | 2.41× |
| `generate` | `cgenerate` | fn | 25,000,000 | 1.951 | 0.611 | 3.19× |
| `generate` | `cgenerate` | lag | 1,000,000 | 0.193 | 0.038 | 5.08× |
| `generate` | `cgenerate` | lag | 10,000,000 | 1.969 | 0.297 | 6.63× |
| `generate` | `cgenerate` | lag | 25,000,000 | 5.029 | 0.568 | 8.85× |
| `generate` | `cgenerate` | str | 1,000,000 | 0.920 | 0.093 | 9.89× |
| `generate` | `cgenerate` | str | 10,000,000 | 9.319 | 0.721 | 12.93× |
| `generate` | `cgenerate` | str | 25,000,000 | 20.990 | 1.625 | 12.92× |
| `generate` | `cgenerate` | random | 1,000,000 | 0.263 | 0.266 | 0.99× |
| `generate` | `cgenerate` | random | 10,000,000 | 2.590 | 2.591 | 1.00× |
| `generate` | `cgenerate` | random | 25,000,000 | 6.538 | 6.536 | 1.00× |
| `summarize` | `csummarize` |  | 1,000,000 | 0.279 | 0.045 | 6.20× |
| `summarize` | `csummarize` |  | 10,000,000 | 3.091 | 0.293 | 10.55× |
| `summarize` | `csummarize` |  | 25,000,000 | 7.618 | 0.702 | 10.85× |
| `summarize, detail` | `csummarize` | detail | 1,000,000 | 2.104 | 0.021 | 100.19× |
| `summarize, detail` | `csummarize` | detail | 10,000,000 | 32.727 | 0.148 | 221.13× |
| `summarize, detail` | `csummarize` | detail | 25,000,000 | 95.352 | 0.389 | 245.12× |
| `distinct` | `cdistinct` |  | 1,000,000 | 0.707 | 0.019 | 37.21× |
| `distinct` | `cdistinct` |  | 10,000,000 | 12.944 | 0.178 | 72.72× |
| `distinct` | `cdistinct` |  | 25,000,000 | 34.013 | 0.435 | 78.19× |
| `gdistinct` | `cdistinct` |  | 1,000,000 | 0.129 | 0.018 | 7.17× |
| `gdistinct` | `cdistinct` |  | 10,000,000 | 1.369 | 0.168 | 8.15× |
| `gdistinct` | `cdistinct` |  | 25,000,000 | 3.274 | 0.424 | 7.72× |
| `ineqdeco` | `cineq` |  | 1,000,000 | 2.917 | 0.019 | 153.53× |
| `ineqdeco` | `cineq` |  | 10,000,000 | 31.468 | 0.073 | 431.07× |
| `ineqdeco` | `cineq` |  | 25,000,000 | 79.619 | 0.174 | 457.58× |
| `ineqdec0` | `cineq, nonpositive` |  | 1,000,000 | 1.065 | 0.017 | 62.65× |
| `ineqdec0` | `cineq, nonpositive` |  | 10,000,000 | 12.761 | 0.069 | 184.94× |
| `ineqdec0` | `cineq, nonpositive` |  | 25,000,000 | 36.453 | 0.183 | 199.20× |
| `ipolate` | `cinterpolate` |  | 1,000,000 | 1.216 | 0.011 | 110.55× |
| `ipolate` | `cinterpolate` |  | 10,000,000 | 12.494 | 0.098 | 127.49× |
| `ipolate` | `cinterpolate` |  | 25,000,000 | 33.522 | 0.279 | 120.15× |
| `cipolate` | `cinterpolate, cubic` |  | 1,000,000 | 0.893 | 0.012 | 74.42× |
| `cipolate` | `cinterpolate, cubic` |  | 10,000,000 | 10.502 | 0.102 | 102.96× |
| `cipolate` | `cinterpolate, cubic` |  | 25,000,000 | 27.486 | 0.280 | 98.16× |
| `tsfill` | `ctsfill` |  | 1,000,000 | 0.753 | 0.033 | 22.82× |
| `tsfill` | `ctsfill` |  | 10,000,000 | 8.901 | 0.323 | 27.56× |
| `tsfill` | `ctsfill` |  | 25,000,000 | 23.273 | 0.788 | 29.53× |
| `tsfill` | `ctsfill` | full | 1,000,000 | 1.065 | 0.034 | 31.32× |
| `tsfill` | `ctsfill` | full | 10,000,000 | 14.437 | 0.316 | 45.69× |
| `tsfill` | `ctsfill` | full | 25,000,000 | 30.523 | 0.725 | 42.10× |
| `tsfill` | `ctsfill` | ts | 1,000,000 | 0.737 | 0.038 | 19.39× |
| `tsfill` | `ctsfill` | ts | 10,000,000 | 8.563 | 0.342 | 25.04× |
| `tsfill` | `ctsfill` | ts | 25,000,000 | 22.277 | 0.838 | 26.58× |
| `split` | `csplit` |  | 1,000,000 | 2.140 | 0.015 | 142.67× |
| `split` | `csplit` |  | 10,000,000 | 16.193 | 0.094 | 172.27× |
| `split` | `csplit` |  | 25,000,000 | 37.752 | 0.212 | 178.08× |
| `rangejoin` | `crangejoin` |  | 1,000,000 | 3.753 | 0.157 | 23.90× |
| `rangejoin` | `crangejoin` |  | 10,000,000 | 39.046 | 1.537 | 25.40× |
| `rangejoin` | `crangejoin` |  | 25,000,000 | 107.871 | 4.494 | 24.00× |
| `rangejoin` | `crangejoin` | wide | 1,000,000 | 6.578 | 0.205 | 32.09× |
| `rangejoin` | `crangejoin` | wide | 10,000,000 | 84.409 | 4.086 | 20.66× |
| `geonear` | `cgeonear` |  | 1,000,000 | 13.780 | 0.039 | 353.33× |
| `geonear` | `cgeonear` |  | 10,000,000 | 169.072 | 0.834 | 202.72× |
| `geodist` | `cgeonear` |  | 1,000,000 | 1.946 | 0.038 | 51.21× |
| `geodist` | `cgeonear` |  | 10,000,000 | 18.018 | 0.498 | 36.18× |
| `geodist` | `cgeonear` |  | 25,000,000 | 25.526 | 0.631 | 40.45× |
| `gstats winsor` | `cwinsor` |  | 1,000,000 | 0.192 | 0.012 | 16.00× |
| `gstats winsor` | `cwinsor` |  | 10,000,000 | 1.310 | 0.166 | 7.89× |
| `gstats winsor` | `cwinsor` |  | 25,000,000 | 2.343 | 0.266 | 8.81× |
| `winsor2` | `cwinsor` |  | 1,000,000 | 0.806 | 0.012 | 67.17× |
| `winsor2` | `cwinsor` |  | 10,000,000 | 14.718 | 0.119 | 123.68× |
| `winsor2` | `cwinsor` |  | 25,000,000 | 33.451 | 0.295 | 113.39× |
| `rangestat` | `crangestat` |  | 1,000,000 | 2.400 | 0.013 | 184.62× |
| `rangestat` | `crangestat` |  | 10,000,000 | 26.905 | 0.103 | 261.21× |
| `rangestat` | `crangestat` |  | 25,000,000 | 59.993 | 0.254 | 236.19× |
| `rangestat` | `crangestat` | stats | 1,000,000 | 4.299 | 0.018 | 238.83× |
| `rangestat` | `crangestat` | stats | 10,000,000 | 44.013 | 0.157 | 280.34× |
| `rangestat` | `crangestat` | stats | 25,000,000 | 103.979 | 0.385 | 270.08× |
| `rangestat` | `crangestat` | x | 1,000,000 | 2.493 | 0.018 | 138.50× |
| `rangestat` | `crangestat` | x | 10,000,000 | 29.489 | 0.168 | 175.53× |
| `binscatter` | `cbinscatter` |  | 1,000,000 | 1.272 | 0.109 | 11.67× |
| `binscatter` | `cbinscatter` |  | 10,000,000 | 7.719 | 0.264 | 29.24× |
| `binscatter` | `cbinscatter` |  | 25,000,000 | 19.261 | 0.463 | 41.60× |
| `binscatter` | `cbinscatter` | controls | 1,000,000 | 1.416 | 0.118 | 12.00× |
| `binscatter` | `cbinscatter` | controls | 10,000,000 | 9.776 | 0.337 | 29.01× |
| `binscatter` | `cbinscatter` | controls | 25,000,000 | 23.090 | 0.729 | 31.67× |
| `binscatter2` | `cbinscatter` |  | 1,000,000 | 0.713 | 0.110 | 6.48× |
| `binscatter2` | `cbinscatter` |  | 10,000,000 | 3.220 | 0.255 | 12.63× |
| `binscatter2` | `cbinscatter` |  | 25,000,000 | 7.588 | 0.527 | 14.40× |
| `binscatter2` | `cbinscatter` | controls | 1,000,000 | 1.177 | 0.119 | 9.89× |
| `binscatter2` | `cbinscatter` | controls | 10,000,000 | 5.224 | 0.333 | 15.69× |
| `binscatter2` | `cbinscatter` | controls | 25,000,000 | 11.887 | 0.709 | 16.77× |
| `binscatter2` | `cbinscatter` | absorb | 1,000,000 | 2.861 | 0.144 | 19.87× |
| `binscatter2` | `cbinscatter` | absorb | 10,000,000 | 25.213 | 0.511 | 49.34× |
| `binscatter2` | `cbinscatter` | absorb | 25,000,000 | 58.662 | 0.784 | 74.82× |
| `binscatter2` | `cbinscatter` | 3fe | 1,000,000 | 4.831 | 0.147 | 32.86× |
| `binscatter2` | `cbinscatter` | 3fe | 10,000,000 | 47.647 | 0.427 | 111.59× |
| `binscatter2` | `cbinscatter` | 3fe | 25,000,000 | 94.080 | 0.935 | 100.62× |
| `binscatter2` | `cbinscatter` | 4fe | 1,000,000 | 12.506 | 0.228 | 54.85× |
| `binscatter2` | `cbinscatter` | 4fe | 10,000,000 | 68.630 | 0.446 | 153.88× |
| `binscatter2` | `cbinscatter` | 4fe | 25,000,000 | 170.773 | 1.029 | 165.96× |
| `binscatter2` | `cbinscatter` | 5fe | 1,000,000 | 11.436 | 0.186 | 61.48× |
| `binscatter2` | `cbinscatter` | 5fe | 10,000,000 | 96.287 | 0.486 | 198.12× |
| `binscatter2` | `cbinscatter` | 5fe | 25,000,000 | 240.012 | 1.144 | 209.80× |
| `binsreg` | `cbinscatter` |  | 1,000,000 | 0.652 | 0.124 | 5.26× |
| `binsreg` | `cbinscatter` |  | 10,000,000 | 4.662 | 0.244 | 19.11× |
| `binsreg` | `cbinscatter` |  | 25,000,000 | 12.963 | 0.528 | 24.55× |
| `binsreg` | `cbinscatter` | absorb | 1,000,000 | 6.458 | 0.169 | 38.21× |
| `binsreg` | `cbinscatter` | absorb | 10,000,000 | 48.198 | 0.345 | 139.70× |
| `binsreg` | `cbinscatter` | absorb | 25,000,000 | 125.373 | 1.340 | 93.56× |
| `binsreg` | `cbinscatter` | controls | 1,000,000 | 1.238 | 0.192 | 6.45× |
| `binsreg` | `cbinscatter` | controls | 10,000,000 | 7.164 | 0.333 | 21.51× |
| `binsreg` | `cbinscatter` | controls | 25,000,000 | 21.295 | 0.700 | 30.42× |
| `binsreg` | `cbinscatter` | 3fe | 1,000,000 | 10.429 | 0.273 | 38.20× |
| `binsreg` | `cbinscatter` | 3fe | 10,000,000 | 65.259 | 0.417 | 156.50× |
| `binsreg` | `cbinscatter` | 3fe | 25,000,000 | 166.350 | 0.919 | 181.01× |
| `binsreg` | `cbinscatter` | 4fe | 1,000,000 | 13.498 | 0.217 | 62.20× |
| `binsreg` | `cbinscatter` | 4fe | 10,000,000 | 100.316 | 0.465 | 215.73× |
| `binsreg` | `cbinscatter` | 4fe | 25,000,000 | 229.403 | 1.030 | 222.72× |
| `binsreg` | `cbinscatter` | 5fe | 1,000,000 | 13.563 | 0.131 | 103.53× |
| `binsreg` | `cbinscatter` | 5fe | 10,000,000 | 128.824 | 0.503 | 256.11× |
| `binsreg` | `cbinscatter` | 5fe | 25,000,000 | 294.595 | 2.125 | 138.63× |
| `reghdfe` | `creghdfe` |  | 1,000,000 | 1.078 | 0.016 | 67.38× |
| `reghdfe` | `creghdfe` |  | 10,000,000 | 11.090 | 0.109 | 101.74× |
| `reghdfe` | `creghdfe` |  | 25,000,000 | 27.897 | 0.255 | 109.40× |
| `reghdfe` | `creghdfe` | 1fe | 1,000,000 | 0.224 | 0.016 | 14.00× |
| `reghdfe` | `creghdfe` | 1fe | 10,000,000 | 2.148 | 0.096 | 22.38× |
| `reghdfe` | `creghdfe` | 1fe | 25,000,000 | 5.377 | 0.235 | 22.88× |
| `reghdfe` | `creghdfe` | 3fe | 1,000,000 | 1.840 | 0.017 | 108.24× |
| `reghdfe` | `creghdfe` | 3fe | 10,000,000 | 19.070 | 0.117 | 162.99× |
| `reghdfe` | `creghdfe` | 3fe | 25,000,000 | 47.266 | 0.303 | 155.99× |
| `reghdfe` | `creghdfe` | 4fe | 1,000,000 | 3.345 | 0.020 | 167.25× |
| `reghdfe` | `creghdfe` | 4fe | 10,000,000 | 36.217 | 0.133 | 272.31× |
| `reghdfe` | `creghdfe` | 4fe | 25,000,000 | 87.400 | 0.346 | 252.60× |
| `reghdfe` | `creghdfe` | 5fe | 1,000,000 | 4.796 | 0.023 | 208.52× |
| `reghdfe` | `creghdfe` | 5fe | 10,000,000 | 51.546 | 0.135 | 381.82× |
| `reghdfe` | `creghdfe` | 5fe | 25,000,000 | 124.536 | 0.390 | 319.32× |
| `reghdfe` | `creghdfe` | cluster | 1,000,000 | 0.611 | 0.017 | 35.94× |
| `reghdfe` | `creghdfe` | cluster | 10,000,000 | 5.725 | 0.110 | 52.05× |
| `reghdfe` | `creghdfe` | cluster | 25,000,000 | 14.268 | 0.274 | 52.07× |
| `reghdfe` | `creghdfe` | aw | 1,000,000 | 1.100 | 0.021 | 52.38× |
| `reghdfe` | `creghdfe` | aw | 10,000,000 | 11.408 | 0.160 | 71.30× |
| `reghdfe` | `creghdfe` | aw | 25,000,000 | 28.193 | 0.391 | 72.10× |
| `fereg` | `creghdfe` |  | 1,000,000 | 0.050 | 0.016 | 3.12× |
| `fereg` | `creghdfe` |  | 10,000,000 | 0.308 | 0.116 | 2.66× |
| `fereg` | `creghdfe` |  | 25,000,000 | 0.743 | 0.268 | 2.77× |
| `fereg` | `creghdfe` | 1fe | 1,000,000 | 0.040 | 0.014 | 2.86× |
| `fereg` | `creghdfe` | 1fe | 10,000,000 | 0.294 | 0.100 | 2.94× |
| `fereg` | `creghdfe` | 1fe | 25,000,000 | 0.710 | 0.237 | 3.00× |
| `fereg` | `creghdfe` | 3fe | 1,000,000 | 0.049 | 0.018 | 2.72× |
| `fereg` | `creghdfe` | 3fe | 10,000,000 | 0.363 | 0.121 | 3.00× |
| `fereg` | `creghdfe` | 3fe | 25,000,000 | 0.893 | 0.284 | 3.14× |
| `fereg` | `creghdfe` | 4fe | 1,000,000 | 0.056 | 0.020 | 2.80× |
| `fereg` | `creghdfe` | 4fe | 10,000,000 | 0.364 | 0.135 | 2.70× |
| `fereg` | `creghdfe` | 4fe | 25,000,000 | 0.951 | 0.324 | 2.94× |
| `fereg` | `creghdfe` | 5fe | 1,000,000 | 0.057 | 0.023 | 2.48× |
| `fereg` | `creghdfe` | 5fe | 10,000,000 | 0.424 | 0.139 | 3.05× |
| `fereg` | `creghdfe` | 5fe | 25,000,000 | 1.041 | 0.330 | 3.15× |
| `fereg` | `creghdfe` | cluster | 1,000,000 | 0.056 | 0.016 | 3.50× |
| `fereg` | `creghdfe` | cluster | 10,000,000 | 0.408 | 0.112 | 3.64× |
| `fereg` | `creghdfe` | cluster | 25,000,000 | 1.004 | 0.268 | 3.75× |
| `fereg` | `creghdfe` | aw | 1,000,000 | 0.081 | 0.021 | 3.86× |
| `fereg` | `creghdfe` | aw | 10,000,000 | 0.683 | 0.161 | 4.24× |
| `fereg` | `creghdfe` | aw | 25,000,000 | 1.685 | 0.407 | 4.14× |
| `xhdfe` | `creghdfe` |  | 1,000,000 | 0.109 | 0.016 | 6.81× |
| `xhdfe` | `creghdfe` |  | 10,000,000 | 0.778 | 0.116 | 6.71× |
| `xhdfe` | `creghdfe` |  | 25,000,000 | 2.005 | 0.281 | 7.14× |
| `xhdfe` | `creghdfe` | 1fe | 1,000,000 | 0.069 | 0.014 | 4.93× |
| `xhdfe` | `creghdfe` | 1fe | 10,000,000 | 0.611 | 0.102 | 5.99× |
| `xhdfe` | `creghdfe` | 1fe | 25,000,000 | 1.541 | 0.250 | 6.16× |
| `xhdfe` | `creghdfe` | 3fe | 1,000,000 | 0.101 | 0.018 | 5.61× |
| `xhdfe` | `creghdfe` | 3fe | 10,000,000 | 0.789 | 0.124 | 6.36× |
| `xhdfe` | `creghdfe` | 3fe | 25,000,000 | 1.975 | 0.297 | 6.65× |
| `xhdfe` | `creghdfe` | 4fe | 1,000,000 | 0.120 | 0.020 | 6.00× |
| `xhdfe` | `creghdfe` | 4fe | 10,000,000 | 0.865 | 0.127 | 6.81× |
| `xhdfe` | `creghdfe` | 4fe | 25,000,000 | 2.239 | 0.328 | 6.83× |
| `xhdfe` | `creghdfe` | 5fe | 1,000,000 | 0.124 | 0.024 | 5.17× |
| `xhdfe` | `creghdfe` | 5fe | 10,000,000 | 0.961 | 0.145 | 6.63× |
| `xhdfe` | `creghdfe` | 5fe | 25,000,000 | 2.409 | 0.377 | 6.39× |
| `xhdfe` | `creghdfe` | cluster | 1,000,000 | 0.095 | 0.017 | 5.59× |
| `xhdfe` | `creghdfe` | cluster | 10,000,000 | 0.751 | 0.111 | 6.77× |
| `xhdfe` | `creghdfe` | cluster | 25,000,000 | 1.906 | 0.280 | 6.81× |
| `xhdfe` | `creghdfe` | aw | 1,000,000 | 0.151 | 0.022 | 6.86× |
| `xhdfe` | `creghdfe` | aw | 10,000,000 | 1.457 | 0.162 | 8.99× |
| `xhdfe` | `creghdfe` | aw | 25,000,000 | 3.606 | 0.407 | 8.86× |
| `ivreghdfe` | `civreghdfe` |  | 1,000,000 | 2.069 | 0.027 | 76.63× |
| `ivreghdfe` | `civreghdfe` |  | 10,000,000 | 19.796 | 0.189 | 104.74× |
| `ivreghdfe` | `civreghdfe` |  | 25,000,000 | 49.401 | 0.465 | 106.24× |
| `ivreghdfe` | `civreghdfe` | 3fe | 1,000,000 | 2.715 | 0.033 | 82.27× |
| `ivreghdfe` | `civreghdfe` | 3fe | 10,000,000 | 27.609 | 0.212 | 130.23× |
| `ivreghdfe` | `civreghdfe` | 3fe | 25,000,000 | 68.962 | 0.498 | 138.48× |
| `ivreghdfe` | `civreghdfe` | 4fe | 1,000,000 | 4.229 | 0.033 | 128.15× |
| `ivreghdfe` | `civreghdfe` | 4fe | 10,000,000 | 45.233 | 0.226 | 200.15× |
| `ivreghdfe` | `civreghdfe` | 4fe | 25,000,000 | 109.353 | 0.561 | 194.93× |
| `ivreghdfe` | `civreghdfe` | 5fe | 1,000,000 | 5.660 | 0.036 | 157.22× |
| `ivreghdfe` | `civreghdfe` | 5fe | 10,000,000 | 60.516 | 0.245 | 247.00× |
| `ivreghdfe` | `civreghdfe` | 5fe | 25,000,000 | 146.675 | 0.590 | 248.60× |
| `ivreghdfe` | `civreghdfe` | cluster | 1,000,000 | 3.209 | 0.029 | 110.66× |
| `ivreghdfe` | `civreghdfe` | cluster | 10,000,000 | 35.481 | 0.212 | 167.36× |
| `ivreghdfe` | `civreghdfe` | cluster | 25,000,000 | 87.178 | 0.521 | 167.33× |
| `ppmlhdfe` | `cppmlhdfe` |  | 1,000,000 | 4.936 | 0.092 | 53.65× |
| `ppmlhdfe` | `cppmlhdfe` |  | 10,000,000 | 50.728 | 0.748 | 67.82× |
| `ppmlhdfe` | `cppmlhdfe` | 1fe | 1,000,000 | 2.496 | 0.080 | 31.20× |
| `ppmlhdfe` | `cppmlhdfe` | 1fe | 10,000,000 | 24.700 | 0.696 | 35.49× |
| `ppmlhdfe` | `cppmlhdfe` | 3fe | 1,000,000 | 6.274 | 0.109 | 57.56× |
| `ppmlhdfe` | `cppmlhdfe` | 3fe | 10,000,000 | 67.325 | 0.868 | 77.56× |
| `ppmlhdfe` | `cppmlhdfe` | 4fe | 1,000,000 | 8.510 | 0.127 | 67.01× |
| `ppmlhdfe` | `cppmlhdfe` | 4fe | 10,000,000 | 92.467 | 1.032 | 89.60× |
| `ppmlhdfe` | `cppmlhdfe` | 5fe | 1,000,000 | 10.854 | 0.139 | 78.09× |
| `ppmlhdfe` | `cppmlhdfe` | 5fe | 10,000,000 | 119.636 | 1.101 | 108.66× |
| `ppmlhdfe` | `cppmlhdfe` | cluster | 1,000,000 | 4.410 | 0.095 | 46.42× |
| `ppmlhdfe` | `cppmlhdfe` | cluster | 10,000,000 | 45.284 | 0.747 | 60.62× |
| `feppml` | `cppmlhdfe` |  | 1,000,000 | 0.356 | 0.092 | 3.87× |
| `feppml` | `cppmlhdfe` |  | 10,000,000 | 4.850 | 0.739 | 6.56× |
| `feppml` | `cppmlhdfe` |  | 25,000,000 | 11.335 | 1.784 | 6.35× |
| `feppml` | `cppmlhdfe` | 1fe | 1,000,000 | 0.371 | 0.081 | 4.58× |
| `feppml` | `cppmlhdfe` | 1fe | 10,000,000 | 4.811 | 0.646 | 7.45× |
| `feppml` | `cppmlhdfe` | 1fe | 25,000,000 | 11.673 | 1.545 | 7.56× |
| `feppml` | `cppmlhdfe` | 3fe | 1,000,000 | 0.361 | 0.104 | 3.47× |
| `feppml` | `cppmlhdfe` | 3fe | 10,000,000 | 4.789 | 0.834 | 5.74× |
| `feppml` | `cppmlhdfe` | 3fe | 25,000,000 | 10.956 | 1.935 | 5.66× |
| `feppml` | `cppmlhdfe` | 4fe | 1,000,000 | 0.536 | 0.127 | 4.22× |
| `feppml` | `cppmlhdfe` | 4fe | 10,000,000 | 5.259 | 1.014 | 5.19× |
| `feppml` | `cppmlhdfe` | 4fe | 25,000,000 | 13.257 | 2.304 | 5.75× |
| `feppml` | `cppmlhdfe` | 5fe | 1,000,000 | 0.590 | 0.139 | 4.24× |
| `feppml` | `cppmlhdfe` | 5fe | 10,000,000 | 6.159 | 1.090 | 5.65× |
| `feppml` | `cppmlhdfe` | 5fe | 25,000,000 | 15.095 | 2.561 | 5.89× |
| `feppml` | `cppmlhdfe` | cluster | 1,000,000 | 0.329 | 0.093 | 3.54× |
| `feppml` | `cppmlhdfe` | cluster | 10,000,000 | 2.850 | 0.759 | 3.75× |
| `feppml` | `cppmlhdfe` | cluster | 25,000,000 | 12.615 | 1.759 | 7.17× |
| `hdfe` | `chdfe` |  | 1,000,000 | 1.642 | 0.019 | 86.42× |
| `hdfe` | `chdfe` |  | 10,000,000 | 22.343 | 0.142 | 157.35× |
| `hdfe` | `chdfe` |  | 25,000,000 | 60.123 | 0.384 | 156.57× |
| `hdfe` | `chdfe` | 1fe | 1,000,000 | 0.379 | 0.015 | 25.27× |
| `hdfe` | `chdfe` | 1fe | 10,000,000 | 4.931 | 0.124 | 39.77× |
| `hdfe` | `chdfe` | 1fe | 25,000,000 | 13.542 | 0.308 | 43.97× |
| `hdfe` | `chdfe` | 3fe | 1,000,000 | 2.710 | 0.021 | 129.05× |
| `hdfe` | `chdfe` | 3fe | 10,000,000 | 38.759 | 0.163 | 237.79× |
| `hdfe` | `chdfe` | 3fe | 25,000,000 | 109.979 | 0.407 | 270.22× |
| `hdfe` | `chdfe` | many | 1,000,000 | 2.228 | 0.023 | 96.87× |
| `hdfe` | `chdfe` | many | 10,000,000 | 26.434 | 0.279 | 94.75× |
| `hdfe` | `chdfe` | many | 25,000,000 | 70.587 | 0.497 | 142.03× |
| `psmatch2` | `cpsmatch` |  | 1,000,000 | 1.799 | 0.534 | 3.37× |
| `psmatch2` | `cpsmatch` |  | 10,000,000 | 20.651 | 4.261 | 4.85× |
| `psmatch2` | `cpsmatch` |  | 25,000,000 | 51.796 | 10.378 | 4.99× |
| `psmatch2` | `cpsmatch` | nn5 | 1,000,000 | 11.418 | 0.587 | 19.45× |
| `psmatch2` | `cpsmatch` | nn5 | 10,000,000 | 111.696 | 4.287 | 26.05× |
| `psmatch2` | `cpsmatch` | probit | 1,000,000 | 2.150 | 0.562 | 3.83× |
| `psmatch2` | `cpsmatch` | probit | 10,000,000 | 19.339 | 4.136 | 4.68× |
| `psmatch2` | `cpsmatch` | ate | 1,000,000 | 3.087 | 0.567 | 5.44× |
| `psmatch2` | `cpsmatch` | ate | 10,000,000 | 28.927 | 5.962 | 4.85× |
| `qreg` | `cqreg` |  | 1,000,000 | 5.014 | 0.252 | 19.90× |
| `qreg` | `cqreg` |  | 10,000,000 | 56.278 | 1.862 | 30.22× |
| `statsby` | `cstatsby` |  | 1,000,000 | 0.903 | 0.024 | 37.62× |
| `statsby` | `cstatsby` |  | 10,000,000 | 6.710 | 0.203 | 33.05× |
| `statsby` | `cstatsby` |  | 25,000,000 | 18.178 | 0.908 | 20.02× |
| `statsby` | `cstatsby` | sum | 1,000,000 | 0.157 | 0.009 | 17.44× |
| `statsby` | `cstatsby` | sum | 10,000,000 | 2.431 | 0.051 | 47.67× |
| `statsby` | `cstatsby` | sum | 25,000,000 | 6.695 | 0.164 | 40.82× |
| `statsby` | `cstatsby` | many | 1,000,000 | 24.573 | 0.017 | 1445.47× |
| `statsby` | `cstatsby` | generic | 1,000,000 | 2.547 | 0.472 | 5.40× |
| `statsby` | `cstatsby` | generic | 10,000,000 | 25.248 | 5.517 | 4.58× |
| `statsby` | `cstatsby` | generic | 25,000,000 | 61.377 | 14.242 | 4.31× |
| `regress` | `cregress` |  | 1,000,000 | 0.037 | 0.015 | 2.47× |
| `regress` | `cregress` |  | 10,000,000 | 0.332 | 0.101 | 3.29× |
| `regress` | `cregress` |  | 25,000,000 | 0.857 | 0.248 | 3.46× |
| `regress` | `cregress` | robust | 1,000,000 | 0.051 | 0.014 | 3.64× |
| `regress` | `cregress` | robust | 10,000,000 | 0.468 | 0.103 | 4.54× |
| `regress` | `cregress` | robust | 25,000,000 | 1.146 | 0.243 | 4.72× |
| `regress` | `cregress` | cluster | 1,000,000 | 0.245 | 0.014 | 17.50× |
| `regress` | `cregress` | cluster | 10,000,000 | 3.277 | 0.103 | 31.82× |
| `regress` | `cregress` | cluster | 25,000,000 | 8.930 | 0.260 | 34.35× |
| `regress` | `cregress` | fe | 1,000,000 | 0.268 | 0.038 | 7.05× |
| `regress` | `cregress` | fe | 10,000,000 | 2.538 | 0.193 | 13.15× |
| `regress` | `cregress` | fe | 25,000,000 | 6.311 | 0.431 | 14.64× |
| `areg` | `cregress, absorb()` |  | 1,000,000 | 0.361 | 0.016 | 22.56× |
| `areg` | `cregress, absorb()` |  | 10,000,000 | 4.347 | 0.106 | 41.01× |
| `areg` | `cregress, absorb()` |  | 25,000,000 | 11.622 | 0.272 | 42.73× |
| `areg` | `cregress, absorb()` | cluster | 1,000,000 | 0.405 | 0.016 | 25.31× |
| `areg` | `cregress, absorb()` | cluster | 10,000,000 | 4.880 | 0.108 | 45.19× |
| `areg` | `cregress, absorb()` | cluster | 25,000,000 | 12.882 | 0.271 | 47.54× |
| `logit` | `clogistic` |  | 1,000,000 | 0.227 | 0.017 | 13.35× |
| `logit` | `clogistic` |  | 10,000,000 | 2.255 | 0.105 | 21.48× |
| `logit` | `clogistic` |  | 25,000,000 | 5.555 | 0.278 | 19.98× |
| `logit` | `clogistic` | robust | 1,000,000 | 0.325 | 0.018 | 18.06× |
| `logit` | `clogistic` | robust | 10,000,000 | 3.082 | 0.106 | 29.08× |
| `logit` | `clogistic` | robust | 25,000,000 | 7.519 | 0.288 | 26.11× |
| `logit` | `clogistic` | cluster | 1,000,000 | 1.001 | 0.019 | 52.68× |
| `logit` | `clogistic` | cluster | 10,000,000 | 14.650 | 0.122 | 120.08× |
| `logit` | `clogistic` | cluster | 25,000,000 | 40.098 | 0.291 | 137.79× |
| `logit` | `clogistic` | fe | 1,000,000 | 3.782 | 0.063 | 60.03× |
| `logit` | `clogistic` | fe | 10,000,000 | 37.434 | 0.343 | 109.14× |
| `logit` | `clogistic` | fe | 25,000,000 | 93.235 | 0.768 | 121.40× |
| `probit` | `cprobit` |  | 1,000,000 | 0.218 | 0.016 | 13.62× |
| `probit` | `cprobit` |  | 10,000,000 | 2.190 | 0.112 | 19.55× |
| `probit` | `cprobit` |  | 25,000,000 | 5.422 | 0.269 | 20.16× |
| `probit` | `cprobit` | cluster | 1,000,000 | 0.973 | 0.020 | 48.65× |
| `probit` | `cprobit` | cluster | 10,000,000 | 14.550 | 0.120 | 121.25× |
| `probit` | `cprobit` | cluster | 25,000,000 | 40.132 | 0.284 | 141.31× |

## Fuzzy joins

Observations are per dataset. See [timing details](../../commands/cfuzzyjoin.md#performance).

| Stata command | ctools command | Observations | Stata (s) | ctools (s) | Speedup |
|---|---|---:|---:|---:|---:|
| `reclink` | `cfuzzyjoin link` | 1,000 | 3.058 | 0.006 | 509.67× |
| `reclink` | `cfuzzyjoin link` | 2,000 | 11.905 | 0.012 | 992.08× |
| `reclink` | `cfuzzyjoin link` | 5,000 | 39.074 | 0.058 | 673.69× |
| `matchit` | `cfuzzyjoin match` | 1,000 | 9.806 | 0.003 | 3,268.67× |
| `matchit` | `cfuzzyjoin match` | 2,000 | 37.470 | 0.005 | 7,494.00× |
| `matchit` | `cfuzzyjoin match` | 5,000 | 243.284 | 0.018 | 13,515.78× |
| `strgroup` | `cfuzzyjoin group` | 1,000 | 0.453 | 0.001 | 453.00× |
| `strgroup` | `cfuzzyjoin group` | 2,000 | 0.259 | 0.001 | 259.00× |
| `strgroup` | `cfuzzyjoin group` | 5,000 | 1.654 | 0.005 | 330.80× |
