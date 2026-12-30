# Timings and speedups

Speedup is the reference time divided by the ctools time. See the [workloads](../../performance/README.md) and [run settings](manifest.json).

- `cregress` also runs as `creg`.
- `csummarize` also runs as `csu`, `csum`, `csumm`.
- `cgenerate` also runs as `cgen`.

| Stata command | ctools command | Case | Observations | Stata (s) | ctools (s) | Speedup |
|---|---|---|---:|---:|---:|---:|
| `export` | `cexport` |  | 1,000,000 | 3.448 | 0.047 | 73.36× |
| `export` | `cexport` |  | 10,000,000 | 37.233 | 0.408 | 91.26× |
| `export` | `cexport` |  | 25,000,000 | 92.832 | 1.013 | 91.64× |
| `export` | `cexport` | excel | 1,000,000 | 45.002 | 0.796 | 56.54× |
| `export` | `cexport` | spss | 1,000,000 | 1.986 | 0.071 | 27.97× |
| `export` | `cexport` | spss | 10,000,000 | 19.207 | 0.589 | 32.61× |
| `export` | `cexport` | sasxport8 | 1,000,000 | 4.310 | 0.081 | 53.21× |
| `export` | `cexport` | sasxport8 | 10,000,000 | 42.297 | 0.621 | 68.11× |
| `export` | `cexport` | dbase | 1,000,000 | 6.107 | 0.181 | 33.74× |
| `export` | `cexport` | dbase | 10,000,000 | 64.967 | 1.629 | 39.88× |
| `pq save` | `cexport` | pq | 1,000,000 | 0.307 | 0.054 | 5.69× |
| `pq save` | `cexport` | pq | 10,000,000 | 2.853 | 0.338 | 8.44× |
| `pq save` | `cexport` | pq | 25,000,000 | 7.303 | 1.037 | 7.04× |
| `import` | `cimport` |  | 1,000,000 | 3.497 | 0.046 | 76.02× |
| `import` | `cimport` |  | 10,000,000 | 33.969 | 0.548 | 61.99× |
| `import` | `cimport` |  | 25,000,000 | 89.473 | 1.340 | 66.77× |
| `import` | `cimport` | excel | 1,000,000 | 31.226 | 0.891 | 35.05× |
| `import` | `cimport` | spss | 1,000,000 | 1.852 | 0.120 | 15.43× |
| `import` | `cimport` | spss | 10,000,000 | 18.767 | 1.155 | 16.25× |
| `import` | `cimport` | sas | 1,000,000 | 1.159 | 0.049 | 23.65× |
| `import` | `cimport` | sas | 10,000,000 | 11.907 | 0.505 | 23.58× |
| `import` | `cimport` | sasxport8 | 1,000,000 | 1.749 | 0.048 | 36.44× |
| `import` | `cimport` | sasxport8 | 10,000,000 | 17.920 | 0.465 | 38.54× |
| `import` | `cimport` | dbase | 1,000,000 | 2.030 | 0.059 | 34.41× |
| `import` | `cimport` | dbase | 10,000,000 | 20.307 | 0.546 | 37.19× |
| `import` | `cimport` | parquet | 1,000,000 | 0.249 | 0.037 | 6.73× |
| `import` | `cimport` | parquet | 10,000,000 | 2.932 | 0.315 | 9.31× |
| `import` | `cimport` | parquet | 25,000,000 | 5.787 | 0.761 | 7.60× |
| `pq use` | `cimport` | pq | 1,000,000 | 0.088 | 0.031 | 2.84× |
| `pq use` | `cimport` | pq | 10,000,000 | 0.606 | 0.302 | 2.01× |
| `pq use` | `cimport` | pq | 25,000,000 | 1.358 | 0.727 | 1.87× |
| `collapse (count)` | `csql` | count | 1,000,000 | 0.029 | 0.008 | 3.62× |
| `collapse (count)` | `csql` | count | 10,000,000 | 0.421 | 0.050 | 8.42× |
| `collapse (count)` | `csql` | count | 25,000,000 | 0.766 | 0.108 | 7.09× |
| `sort` | `csort` |  | 1,000,000 | 0.072 | 0.031 | 2.32× |
| `sort` | `csort` |  | 10,000,000 | 1.621 | 0.317 | 5.11× |
| `sort` | `csort` |  | 25,000,000 | 4.834 | 0.738 | 6.55× |
| `sort` | `csort` | str | 1,000,000 | 0.173 | 0.032 | 5.41× |
| `sort` | `csort` | str | 10,000,000 | 3.202 | 0.414 | 7.73× |
| `sort` | `csort` | str | 25,000,000 | 9.589 | 1.002 | 9.57× |
| `merge` | `cmerge` |  | 1,000,000 | 0.100 | 0.028 | 3.57× |
| `merge` | `cmerge` |  | 10,000,000 | 2.258 | 0.258 | 8.75× |
| `merge` | `cmerge` |  | 25,000,000 | 6.132 | 0.665 | 9.22× |
| `merge` | `cmerge` | 11 | 1,000,000 | 0.145 | 0.025 | 5.80× |
| `merge` | `cmerge` | 11 | 10,000,000 | 2.012 | 0.267 | 7.54× |
| `merge` | `cmerge` | 11 | 25,000,000 | 4.592 | 0.591 | 7.77× |
| `join` | `cmerge` |  | 1,000,000 | 0.164 | 0.028 | 5.86× |
| `join` | `cmerge` |  | 10,000,000 | 1.872 | 0.259 | 7.23× |
| `join` | `cmerge` |  | 25,000,000 | 4.208 | 0.663 | 6.35× |
| `joinby` | `cjoinby` |  | 1,000,000 | 1.186 | 0.028 | 42.36× |
| `joinby` | `cjoinby` |  | 10,000,000 | 19.184 | 0.263 | 72.94× |
| `joinby` | `cjoinby` |  | 25,000,000 | 55.773 | 0.681 | 81.90× |
| `append` | `cappend` |  | 1,000,000 | 0.156 | 0.015 | 10.40× |
| `append` | `cappend` |  | 10,000,000 | 1.512 | 0.142 | 10.65× |
| `append` | `cappend` |  | 25,000,000 | 3.788 | 0.342 | 11.08× |
| `append` | `cappend` | many | 1,000,000 | 0.149 | 0.017 | 8.76× |
| `append` | `cappend` | many | 10,000,000 | 1.502 | 0.144 | 10.43× |
| `append` | `cappend` | many | 25,000,000 | 3.773 | 0.351 | 10.75× |
| `append` | `cappend` | wide | 1,000,000 | 0.623 | 0.062 | 10.05× |
| `append` | `cappend` | wide | 10,000,000 | 7.162 | 0.621 | 11.53× |
| `append` | `cappend` | str | 1,000,000 | 0.452 | 0.095 | 4.76× |
| `append` | `cappend` | str | 10,000,000 | 4.554 | 0.912 | 4.99× |
| `reshape` | `creshape` | wide | 1,000,000 | 0.393 | 0.007 | 56.14× |
| `reshape` | `creshape` | wide | 10,000,000 | 3.997 | 0.050 | 79.94× |
| `reshape` | `creshape` | wide | 25,000,000 | 5.838 | 0.128 | 45.61× |
| `reshape` | `creshape` | long | 1,000,000 | 0.064 | 0.004 | 16.00× |
| `reshape` | `creshape` | long | 10,000,000 | 0.482 | 0.023 | 20.96× |
| `reshape` | `creshape` | long | 25,000,000 | 1.777 | 0.054 | 32.91× |
| `greshape` | `creshape` | wide | 1,000,000 | 0.179 | 0.007 | 25.57× |
| `greshape` | `creshape` | wide | 10,000,000 | 1.372 | 0.044 | 31.18× |
| `greshape` | `creshape` | wide | 25,000,000 | 3.093 | 0.111 | 27.86× |
| `greshape` | `creshape` | long | 1,000,000 | 0.052 | 0.004 | 13.00× |
| `greshape` | `creshape` | long | 10,000,000 | 0.350 | 0.024 | 14.58× |
| `greshape` | `creshape` | long | 25,000,000 | 0.803 | 0.054 | 14.87× |
| `fastreshape` | `creshape` | wide | 1,000,000 | 5.189 | 0.007 | 741.29× |
| `fastreshape` | `creshape` | wide | 10,000,000 | 57.982 | 0.044 | 1317.77× |
| `fastreshape` | `creshape` | wide | 25,000,000 | 121.292 | 0.128 | 947.59× |
| `fastreshape` | `creshape` | long | 1,000,000 | 0.617 | 0.004 | 154.25× |
| `fastreshape` | `creshape` | long | 10,000,000 | 6.789 | 0.027 | 251.44× |
| `fastreshape` | `creshape` | long | 25,000,000 | 17.739 | 0.053 | 334.70× |
| `collapse` | `ccollapse` | mean | 1,000,000 | 0.031 | 0.004 | 7.75× |
| `collapse` | `ccollapse` | mean | 10,000,000 | 0.355 | 0.028 | 12.68× |
| `collapse` | `ccollapse` | mean | 25,000,000 | 0.927 | 0.104 | 8.91× |
| `collapse` | `ccollapse` | stats | 1,000,000 | 0.043 | 0.005 | 8.60× |
| `collapse` | `ccollapse` | stats | 10,000,000 | 0.478 | 0.039 | 12.26× |
| `collapse` | `ccollapse` | stats | 25,000,000 | 1.208 | 0.120 | 10.07× |
| `collapse` | `ccollapse` | str | 1,000,000 | 0.041 | 0.006 | 6.83× |
| `collapse` | `ccollapse` | str | 10,000,000 | 0.442 | 0.051 | 8.67× |
| `collapse` | `ccollapse` | str | 25,000,000 | 1.154 | 0.138 | 8.36× |
| `collapse` | `ccollapse` | w | 1,000,000 | 0.083 | 0.004 | 20.75× |
| `collapse` | `ccollapse` | w | 10,000,000 | 0.884 | 0.036 | 24.56× |
| `collapse` | `ccollapse` | w | 25,000,000 | 2.233 | 0.117 | 19.09× |
| `gcollapse` | `ccollapse` | mean | 1,000,000 | 0.084 | 0.004 | 21.00× |
| `gcollapse` | `ccollapse` | mean | 10,000,000 | 0.667 | 0.025 | 26.68× |
| `gcollapse` | `ccollapse` | mean | 25,000,000 | 1.928 | 0.103 | 18.72× |
| `gcollapse` | `ccollapse` | stats | 1,000,000 | 0.082 | 0.005 | 16.40× |
| `gcollapse` | `ccollapse` | stats | 10,000,000 | 0.778 | 0.041 | 18.98× |
| `gcollapse` | `ccollapse` | stats | 25,000,000 | 1.836 | 0.171 | 10.74× |
| `gcollapse` | `ccollapse` | str | 1,000,000 | 0.073 | 0.006 | 12.17× |
| `gcollapse` | `ccollapse` | str | 10,000,000 | 0.806 | 0.047 | 17.15× |
| `gcollapse` | `ccollapse` | str | 25,000,000 | 2.068 | 0.143 | 14.46× |
| `gcollapse` | `ccollapse` | w | 1,000,000 | 0.097 | 0.005 | 19.40× |
| `gcollapse` | `ccollapse` | w | 10,000,000 | 0.885 | 0.031 | 28.55× |
| `gcollapse` | `ccollapse` | w | 25,000,000 | 2.293 | 0.120 | 19.11× |
| `fcollapse` | `ccollapse` | mean | 1,000,000 | 0.182 | 0.004 | 45.50× |
| `fcollapse` | `ccollapse` | mean | 10,000,000 | 1.609 | 0.025 | 64.36× |
| `fcollapse` | `ccollapse` | mean | 25,000,000 | 4.129 | 0.111 | 37.20× |
| `fcollapse` | `ccollapse` | stats | 1,000,000 | 0.326 | 0.005 | 65.20× |
| `fcollapse` | `ccollapse` | stats | 10,000,000 | 3.338 | 0.037 | 90.22× |
| `fcollapse` | `ccollapse` | stats | 25,000,000 | 8.681 | 0.170 | 51.06× |
| `fcollapse` | `ccollapse` | str | 1,000,000 | 0.493 | 0.006 | 82.17× |
| `fcollapse` | `ccollapse` | str | 10,000,000 | 4.884 | 0.047 | 103.91× |
| `fcollapse` | `ccollapse` | str | 25,000,000 | 12.256 | 0.140 | 87.54× |
| `fcollapse` | `ccollapse` | w | 1,000,000 | 0.203 | 0.004 | 50.75× |
| `fcollapse` | `ccollapse` | w | 10,000,000 | 2.055 | 0.030 | 68.50× |
| `fcollapse` | `ccollapse` | w | 25,000,000 | 5.258 | 0.127 | 41.40× |
| `egen` | `cegen` | mean | 1,000,000 | 0.262 | 0.006 | 43.67× |
| `egen` | `cegen` | mean | 10,000,000 | 3.791 | 0.037 | 102.46× |
| `egen` | `cegen` | mean | 25,000,000 | 11.589 | 0.091 | 127.35× |
| `egen` | `cegen` | tag | 1,000,000 | 0.341 | 0.006 | 56.83× |
| `egen` | `cegen` | tag | 10,000,000 | 4.730 | 0.033 | 143.33× |
| `egen` | `cegen` | tag | 25,000,000 | 13.793 | 0.082 | 168.21× |
| `egen` | `cegen` | group | 1,000,000 | 0.360 | 0.010 | 36.00× |
| `egen` | `cegen` | group | 10,000,000 | 5.200 | 0.073 | 71.23× |
| `egen` | `cegen` | group | 25,000,000 | 15.349 | 0.220 | 69.77× |
| `egen` | `cegen` | median | 1,000,000 | 0.307 | 0.007 | 43.86× |
| `egen` | `cegen` | median | 10,000,000 | 4.463 | 0.049 | 91.08× |
| `egen` | `cegen` | median | 25,000,000 | 13.330 | 0.127 | 104.96× |
| `gegen` | `cegen` | mean | 1,000,000 | 0.058 | 0.006 | 9.67× |
| `gegen` | `cegen` | mean | 10,000,000 | 0.573 | 0.037 | 15.49× |
| `gegen` | `cegen` | mean | 25,000,000 | 1.407 | 0.093 | 15.13× |
| `gegen` | `cegen` | tag | 1,000,000 | 0.044 | 0.005 | 8.80× |
| `gegen` | `cegen` | tag | 10,000,000 | 0.403 | 0.034 | 11.85× |
| `gegen` | `cegen` | tag | 25,000,000 | 1.019 | 0.082 | 12.43× |
| `gegen` | `cegen` | group | 1,000,000 | 0.060 | 0.010 | 6.00× |
| `gegen` | `cegen` | group | 10,000,000 | 0.663 | 0.072 | 9.21× |
| `gegen` | `cegen` | group | 25,000,000 | 1.632 | 0.171 | 9.54× |
| `gegen` | `cegen` | median | 1,000,000 | 0.059 | 0.007 | 8.43× |
| `gegen` | `cegen` | median | 10,000,000 | 0.629 | 0.050 | 12.58× |
| `gegen` | `cegen` | median | 25,000,000 | 1.563 | 0.125 | 12.50× |
| `sample` | `csample` |  | 1,000,000 | 0.192 | 0.021 | 9.14× |
| `sample` | `csample` |  | 10,000,000 | 2.993 | 0.166 | 18.03× |
| `sample` | `csample` |  | 25,000,000 | 8.690 | 0.413 | 21.04× |
| `bsample` | `cbsample` |  | 1,000,000 | 0.192 | 0.045 | 4.27× |
| `bsample` | `cbsample` |  | 10,000,000 | 2.891 | 0.395 | 7.32× |
| `bsample` | `cbsample` |  | 25,000,000 | 8.046 | 1.006 | 8.00× |
| `encode` | `cencode` |  | 1,000,000 | 0.182 | 0.005 | 36.40× |
| `encode` | `cencode` |  | 10,000,000 | 2.469 | 0.046 | 53.67× |
| `encode` | `cencode` |  | 25,000,000 | 7.595 | 0.099 | 76.72× |
| `decode` | `cdecode` |  | 1,000,000 | 0.019 | 0.002 | 9.50× |
| `decode` | `cdecode` |  | 10,000,000 | 0.188 | 0.013 | 14.46× |
| `decode` | `cdecode` |  | 25,000,000 | 0.457 | 0.031 | 14.74× |
| `destring` | `cdestring` |  | 1,000,000 | 0.466 | 0.014 | 33.29× |
| `destring` | `cdestring` |  | 10,000,000 | 4.448 | 0.128 | 34.75× |
| `destring` | `cdestring` |  | 25,000,000 | 11.104 | 0.312 | 35.59× |
| `replace` | `creplace` |  | 1,000,000 | 0.038 | 0.011 | 3.45× |
| `replace` | `creplace` |  | 10,000,000 | 0.375 | 0.086 | 4.36× |
| `replace` | `creplace` |  | 25,000,000 | 0.928 | 0.211 | 4.40× |
| `replace` | `creplace` | if | 1,000,000 | 0.075 | 0.017 | 4.41× |
| `replace` | `creplace` | if | 10,000,000 | 0.734 | 0.112 | 6.55× |
| `replace` | `creplace` | if | 25,000,000 | 1.863 | 0.266 | 7.00× |
| `replace` | `creplace` | float | 1,000,000 | 0.057 | 0.024 | 2.38× |
| `replace` | `creplace` | float | 10,000,000 | 0.673 | 0.248 | 2.71× |
| `replace` | `creplace` | float | 25,000,000 | 1.679 | 0.617 | 2.72× |
| `replace` | `creplace` | int | 1,000,000 | 0.177 | 0.021 | 8.43× |
| `replace` | `creplace` | int | 10,000,000 | 1.758 | 0.143 | 12.29× |
| `replace` | `creplace` | int | 25,000,000 | 4.358 | 0.293 | 14.87× |
| `replace` | `creplace` | str | 1,000,000 | 0.208 | 0.021 | 9.90× |
| `replace` | `creplace` | str | 10,000,000 | 2.300 | 0.226 | 10.18× |
| `replace` | `creplace` | str | 25,000,000 | 5.982 | 0.486 | 12.31× |
| `generate` | `cgenerate` |  | 1,000,000 | 0.067 | 0.021 | 3.19× |
| `generate` | `cgenerate` |  | 10,000,000 | 1.503 | 0.383 | 3.92× |
| `generate` | `cgenerate` |  | 25,000,000 | 1.765 | 0.464 | 3.80× |
| `generate` | `cgenerate` | if | 1,000,000 | 0.115 | 0.035 | 3.29× |
| `generate` | `cgenerate` | if | 10,000,000 | 1.457 | 0.283 | 5.15× |
| `generate` | `cgenerate` | if | 25,000,000 | 3.196 | 0.534 | 5.99× |
| `generate` | `cgenerate` | float | 1,000,000 | 0.037 | 0.017 | 2.18× |
| `generate` | `cgenerate` | float | 10,000,000 | 0.367 | 0.150 | 2.45× |
| `generate` | `cgenerate` | float | 25,000,000 | 0.917 | 0.367 | 2.50× |
| `generate` | `cgenerate` | fn | 1,000,000 | 0.081 | 0.036 | 2.25× |
| `generate` | `cgenerate` | fn | 10,000,000 | 0.787 | 0.309 | 2.55× |
| `generate` | `cgenerate` | fn | 25,000,000 | 1.998 | 0.650 | 3.07× |
| `generate` | `cgenerate` | lag | 1,000,000 | 0.178 | 0.034 | 5.24× |
| `generate` | `cgenerate` | lag | 10,000,000 | 1.940 | 0.289 | 6.71× |
| `generate` | `cgenerate` | lag | 25,000,000 | 4.933 | 0.544 | 9.07× |
| `generate` | `cgenerate` | str | 1,000,000 | 0.843 | 0.089 | 9.47× |
| `generate` | `cgenerate` | str | 10,000,000 | 9.118 | 0.712 | 12.81× |
| `generate` | `cgenerate` | str | 25,000,000 | 20.303 | 1.499 | 13.54× |
| `generate` | `cgenerate` | random | 1,000,000 | 0.259 | 0.073 | 3.55× |
| `generate` | `cgenerate` | random | 10,000,000 | 3.027 | 0.717 | 4.22× |
| `generate` | `cgenerate` | random | 25,000,000 | 7.040 | 1.789 | 3.94× |
| `summarize` | `csummarize` |  | 1,000,000 | 0.271 | 0.041 | 6.61× |
| `summarize` | `csummarize` |  | 10,000,000 | 3.006 | 0.281 | 10.70× |
| `summarize` | `csummarize` |  | 25,000,000 | 7.461 | 0.682 | 10.94× |
| `summarize, detail` | `csummarize` | detail | 1,000,000 | 2.096 | 0.033 | 63.52× |
| `summarize, detail` | `csummarize` | detail | 10,000,000 | 30.910 | 0.143 | 216.15× |
| `summarize, detail` | `csummarize` | detail | 25,000,000 | 93.802 | 0.353 | 265.73× |
| `distinct` | `cdistinct` |  | 1,000,000 | 0.710 | 0.015 | 47.33× |
| `distinct` | `cdistinct` |  | 10,000,000 | 11.390 | 0.123 | 92.60× |
| `distinct` | `cdistinct` |  | 25,000,000 | 32.431 | 0.277 | 117.08× |
| `gdistinct` | `cdistinct` |  | 1,000,000 | 0.128 | 0.014 | 9.14× |
| `gdistinct` | `cdistinct` |  | 10,000,000 | 1.352 | 0.122 | 11.08× |
| `gdistinct` | `cdistinct` |  | 25,000,000 | 3.244 | 0.282 | 11.50× |
| `ineqdeco` | `cineq` |  | 1,000,000 | 2.848 | 0.017 | 167.53× |
| `ineqdeco` | `cineq` |  | 10,000,000 | 29.787 | 0.071 | 419.54× |
| `ineqdeco` | `cineq` |  | 25,000,000 | 79.525 | 0.181 | 439.36× |
| `ineqdec0` | `cineq, nonpositive` |  | 1,000,000 | 1.043 | 0.017 | 61.35× |
| `ineqdec0` | `cineq, nonpositive` |  | 10,000,000 | 11.772 | 0.069 | 170.61× |
| `ineqdec0` | `cineq, nonpositive` |  | 25,000,000 | 34.299 | 0.176 | 194.88× |
| `ipolate` | `cinterpolate` |  | 1,000,000 | 1.171 | 0.011 | 106.45× |
| `ipolate` | `cinterpolate` |  | 10,000,000 | 11.900 | 0.096 | 123.96× |
| `ipolate` | `cinterpolate` |  | 25,000,000 | 32.228 | 0.284 | 113.48× |
| `cipolate` | `cinterpolate, cubic` |  | 1,000,000 | 0.870 | 0.011 | 79.09× |
| `cipolate` | `cinterpolate, cubic` |  | 10,000,000 | 9.542 | 0.096 | 99.40× |
| `cipolate` | `cinterpolate, cubic` |  | 25,000,000 | 26.138 | 0.282 | 92.69× |
| `tsfill` | `ctsfill` |  | 1,000,000 | 0.746 | 0.030 | 24.87× |
| `tsfill` | `ctsfill` |  | 10,000,000 | 8.484 | 0.287 | 29.56× |
| `tsfill` | `ctsfill` |  | 25,000,000 | 22.703 | 0.717 | 31.66× |
| `tsfill` | `ctsfill` | full | 1,000,000 | 1.051 | 0.028 | 37.54× |
| `tsfill` | `ctsfill` | full | 10,000,000 | 11.322 | 0.269 | 42.09× |
| `tsfill` | `ctsfill` | full | 25,000,000 | 29.888 | 0.659 | 45.35× |
| `tsfill` | `ctsfill` | ts | 1,000,000 | 0.709 | 0.030 | 23.63× |
| `tsfill` | `ctsfill` | ts | 10,000,000 | 8.150 | 0.281 | 29.00× |
| `tsfill` | `ctsfill` | ts | 25,000,000 | 21.621 | 0.682 | 31.70× |
| `split` | `csplit` |  | 1,000,000 | 2.086 | 0.014 | 149.00× |
| `split` | `csplit` |  | 10,000,000 | 15.720 | 0.084 | 187.14× |
| `split` | `csplit` |  | 25,000,000 | 36.826 | 0.206 | 178.77× |
| `rangejoin` | `crangejoin` |  | 1,000,000 | 3.563 | 0.118 | 30.19× |
| `rangejoin` | `crangejoin` |  | 10,000,000 | 39.350 | 1.002 | 39.27× |
| `rangejoin` | `crangejoin` |  | 25,000,000 | 105.982 | 3.025 | 35.04× |
| `rangejoin` | `crangejoin` | wide | 1,000,000 | 5.993 | 0.177 | 33.86× |
| `rangejoin` | `crangejoin` | wide | 10,000,000 | 69.964 | 1.912 | 36.59× |
| `geonear` | `cgeonear` |  | 1,000,000 | 12.631 | 0.028 | 451.11× |
| `geonear` | `cgeonear` |  | 10,000,000 | 127.142 | 0.340 | 373.95× |
| `geodist` | `cgeonear` |  | 1,000,000 | 2.005 | 0.041 | 48.90× |
| `geodist` | `cgeonear` |  | 10,000,000 | 11.219 | 0.255 | 44.00× |
| `geodist` | `cgeonear` |  | 25,000,000 | 25.519 | 0.624 | 40.90× |
| `gstats winsor` | `cwinsor` |  | 1,000,000 | 0.191 | 0.006 | 31.83× |
| `gstats winsor` | `cwinsor` |  | 10,000,000 | 1.120 | 0.038 | 29.47× |
| `gstats winsor` | `cwinsor` |  | 25,000,000 | 2.315 | 0.091 | 25.44× |
| `winsor2` | `cwinsor` |  | 1,000,000 | 0.791 | 0.006 | 131.83× |
| `winsor2` | `cwinsor` |  | 10,000,000 | 10.613 | 0.039 | 272.13× |
| `winsor2` | `cwinsor` |  | 25,000,000 | 32.436 | 0.097 | 334.39× |
| `rangestat` | `crangestat` |  | 1,000,000 | 2.367 | 0.011 | 215.18× |
| `rangestat` | `crangestat` |  | 10,000,000 | 23.102 | 0.097 | 238.16× |
| `rangestat` | `crangestat` |  | 25,000,000 | 57.916 | 0.225 | 257.40× |
| `rangestat` | `crangestat` | stats | 1,000,000 | 4.080 | 0.014 | 291.43× |
| `rangestat` | `crangestat` | stats | 10,000,000 | 40.558 | 0.129 | 314.40× |
| `rangestat` | `crangestat` | stats | 25,000,000 | 100.898 | 0.308 | 327.59× |
| `rangestat` | `crangestat` | x | 1,000,000 | 2.469 | 0.016 | 154.31× |
| `rangestat` | `crangestat` | x | 10,000,000 | 27.949 | 0.162 | 172.52× |
| `binscatter` | `cbinscatter` |  | 1,000,000 | 0.721 | 0.099 | 7.28× |
| `binscatter` | `cbinscatter` |  | 10,000,000 | 6.779 | 0.247 | 27.45× |
| `binscatter` | `cbinscatter` |  | 25,000,000 | 17.894 | 0.465 | 38.48× |
| `binscatter` | `cbinscatter` | controls | 1,000,000 | 1.004 | 0.107 | 9.38× |
| `binscatter` | `cbinscatter` | controls | 10,000,000 | 8.904 | 0.328 | 27.15× |
| `binscatter` | `cbinscatter` | controls | 25,000,000 | 21.682 | 0.703 | 30.84× |
| `binscatter2` | `cbinscatter` |  | 1,000,000 | 0.463 | 0.099 | 4.68× |
| `binscatter2` | `cbinscatter` |  | 10,000,000 | 2.987 | 0.240 | 12.45× |
| `binscatter2` | `cbinscatter` |  | 25,000,000 | 7.324 | 0.506 | 14.47× |
| `binscatter2` | `cbinscatter` | controls | 1,000,000 | 0.716 | 0.106 | 6.75× |
| `binscatter2` | `cbinscatter` | controls | 10,000,000 | 4.832 | 0.315 | 15.34× |
| `binscatter2` | `cbinscatter` | controls | 25,000,000 | 11.437 | 0.689 | 16.60× |
| `binscatter2` | `cbinscatter` | absorb | 1,000,000 | 2.498 | 0.111 | 22.50× |
| `binscatter2` | `cbinscatter` | absorb | 10,000,000 | 22.152 | 0.344 | 64.40× |
| `binscatter2` | `cbinscatter` | absorb | 25,000,000 | 57.345 | 0.751 | 76.36× |
| `binscatter2` | `cbinscatter` | 3fe | 1,000,000 | 3.774 | 0.123 | 30.68× |
| `binscatter2` | `cbinscatter` | 3fe | 10,000,000 | 36.074 | 0.410 | 87.99× |
| `binscatter2` | `cbinscatter` | 3fe | 25,000,000 | 92.708 | 0.884 | 104.87× |
| `binscatter2` | `cbinscatter` | 4fe | 1,000,000 | 6.555 | 0.121 | 54.17× |
| `binscatter2` | `cbinscatter` | 4fe | 10,000,000 | 66.403 | 0.448 | 148.22× |
| `binscatter2` | `cbinscatter` | 4fe | 25,000,000 | 168.440 | 1.029 | 163.69× |
| `binscatter2` | `cbinscatter` | 5fe | 1,000,000 | 9.074 | 0.126 | 72.02× |
| `binscatter2` | `cbinscatter` | 5fe | 10,000,000 | 93.517 | 0.493 | 189.69× |
| `binscatter2` | `cbinscatter` | 5fe | 25,000,000 | 237.454 | 1.123 | 211.45× |
| `binsreg` | `cbinscatter` |  | 1,000,000 | 0.450 | 0.101 | 4.46× |
| `binsreg` | `cbinscatter` |  | 10,000,000 | 5.129 | 0.237 | 21.64× |
| `binsreg` | `cbinscatter` |  | 25,000,000 | 11.904 | 0.524 | 22.72× |
| `binsreg` | `cbinscatter` | absorb | 1,000,000 | 3.995 | 0.110 | 36.32× |
| `binsreg` | `cbinscatter` | absorb | 10,000,000 | 46.633 | 0.331 | 140.89× |
| `binsreg` | `cbinscatter` | absorb | 25,000,000 | 124.383 | 0.960 | 129.57× |
| `binsreg` | `cbinscatter` | controls | 1,000,000 | 0.771 | 0.104 | 7.41× |
| `binsreg` | `cbinscatter` | controls | 10,000,000 | 6.842 | 0.319 | 21.45× |
| `binsreg` | `cbinscatter` | controls | 25,000,000 | 19.484 | 0.709 | 27.48× |
| `binsreg` | `cbinscatter` | 3fe | 1,000,000 | 4.980 | 0.115 | 43.30× |
| `binsreg` | `cbinscatter` | 3fe | 10,000,000 | 62.911 | 0.417 | 150.87× |
| `binsreg` | `cbinscatter` | 3fe | 25,000,000 | 164.466 | 0.983 | 167.31× |
| `binsreg` | `cbinscatter` | 4fe | 1,000,000 | 6.961 | 0.120 | 58.01× |
| `binsreg` | `cbinscatter` | 4fe | 10,000,000 | 97.031 | 0.460 | 210.94× |
| `binsreg` | `cbinscatter` | 4fe | 25,000,000 | 225.721 | 1.818 | 124.16× |
| `binsreg` | `cbinscatter` | 5fe | 1,000,000 | 8.841 | 0.125 | 70.73× |
| `binsreg` | `cbinscatter` | 5fe | 10,000,000 | 124.326 | 0.497 | 250.15× |
| `binsreg` | `cbinscatter` | 5fe | 25,000,000 | 291.577 | 1.110 | 262.68× |
| `reghdfe` | `creghdfe` |  | 1,000,000 | 1.062 | 0.014 | 75.86× |
| `reghdfe` | `creghdfe` |  | 10,000,000 | 10.633 | 0.101 | 105.28× |
| `reghdfe` | `creghdfe` |  | 25,000,000 | 27.795 | 0.252 | 110.30× |
| `reghdfe` | `creghdfe` | 1fe | 1,000,000 | 0.224 | 0.014 | 16.00× |
| `reghdfe` | `creghdfe` | 1fe | 10,000,000 | 2.166 | 0.094 | 23.04× |
| `reghdfe` | `creghdfe` | 1fe | 25,000,000 | 5.300 | 0.232 | 22.84× |
| `reghdfe` | `creghdfe` | 3fe | 1,000,000 | 1.813 | 0.015 | 120.87× |
| `reghdfe` | `creghdfe` | 3fe | 10,000,000 | 18.703 | 0.109 | 171.59× |
| `reghdfe` | `creghdfe` | 3fe | 25,000,000 | 47.369 | 0.293 | 161.67× |
| `reghdfe` | `creghdfe` | 4fe | 1,000,000 | 3.265 | 0.015 | 217.67× |
| `reghdfe` | `creghdfe` | 4fe | 10,000,000 | 35.240 | 0.116 | 303.79× |
| `reghdfe` | `creghdfe` | 4fe | 25,000,000 | 87.608 | 0.302 | 290.09× |
| `reghdfe` | `creghdfe` | 5fe | 1,000,000 | 4.654 | 0.017 | 273.76× |
| `reghdfe` | `creghdfe` | 5fe | 10,000,000 | 50.324 | 0.118 | 426.47× |
| `reghdfe` | `creghdfe` | 5fe | 25,000,000 | 124.739 | 0.325 | 383.81× |
| `reghdfe` | `creghdfe` | cluster | 1,000,000 | 0.600 | 0.015 | 40.00× |
| `reghdfe` | `creghdfe` | cluster | 10,000,000 | 5.659 | 0.104 | 54.41× |
| `reghdfe` | `creghdfe` | cluster | 25,000,000 | 14.237 | 0.261 | 54.55× |
| `reghdfe` | `creghdfe` | aw | 1,000,000 | 1.088 | 0.020 | 54.40× |
| `reghdfe` | `creghdfe` | aw | 10,000,000 | 10.868 | 0.155 | 70.12× |
| `reghdfe` | `creghdfe` | aw | 25,000,000 | 28.159 | 0.390 | 72.20× |
| `fereg` | `creghdfe` |  | 1,000,000 | 0.050 | 0.014 | 3.57× |
| `fereg` | `creghdfe` |  | 10,000,000 | 0.321 | 0.100 | 3.21× |
| `fereg` | `creghdfe` |  | 25,000,000 | 0.764 | 0.246 | 3.11× |
| `fereg` | `creghdfe` | 1fe | 1,000,000 | 0.040 | 0.013 | 3.08× |
| `fereg` | `creghdfe` | 1fe | 10,000,000 | 0.284 | 0.094 | 3.02× |
| `fereg` | `creghdfe` | 1fe | 25,000,000 | 0.696 | 0.230 | 3.03× |
| `fereg` | `creghdfe` | 3fe | 1,000,000 | 0.050 | 0.014 | 3.57× |
| `fereg` | `creghdfe` | 3fe | 10,000,000 | 0.361 | 0.105 | 3.44× |
| `fereg` | `creghdfe` | 3fe | 25,000,000 | 0.869 | 0.257 | 3.38× |
| `fereg` | `creghdfe` | 4fe | 1,000,000 | 0.051 | 0.015 | 3.40× |
| `fereg` | `creghdfe` | 4fe | 10,000,000 | 0.365 | 0.113 | 3.23× |
| `fereg` | `creghdfe` | 4fe | 25,000,000 | 0.905 | 0.277 | 3.27× |
| `fereg` | `creghdfe` | 5fe | 1,000,000 | 0.055 | 0.017 | 3.24× |
| `fereg` | `creghdfe` | 5fe | 10,000,000 | 0.422 | 0.118 | 3.58× |
| `fereg` | `creghdfe` | 5fe | 25,000,000 | 1.014 | 0.292 | 3.47× |
| `fereg` | `creghdfe` | cluster | 1,000,000 | 0.055 | 0.015 | 3.67× |
| `fereg` | `creghdfe` | cluster | 10,000,000 | 0.415 | 0.104 | 3.99× |
| `fereg` | `creghdfe` | cluster | 25,000,000 | 1.011 | 0.252 | 4.01× |
| `fereg` | `creghdfe` | aw | 1,000,000 | 0.082 | 0.019 | 4.32× |
| `fereg` | `creghdfe` | aw | 10,000,000 | 0.679 | 0.152 | 4.47× |
| `fereg` | `creghdfe` | aw | 25,000,000 | 1.696 | 0.392 | 4.33× |
| `xhdfe` | `creghdfe` |  | 1,000,000 | 0.111 | 0.014 | 7.93× |
| `xhdfe` | `creghdfe` |  | 10,000,000 | 0.733 | 0.104 | 7.05× |
| `xhdfe` | `creghdfe` |  | 25,000,000 | 1.779 | 0.256 | 6.95× |
| `xhdfe` | `creghdfe` | 1fe | 1,000,000 | 0.070 | 0.014 | 5.00× |
| `xhdfe` | `creghdfe` | 1fe | 10,000,000 | 0.563 | 0.096 | 5.86× |
| `xhdfe` | `creghdfe` | 1fe | 25,000,000 | 1.403 | 0.232 | 6.05× |
| `xhdfe` | `creghdfe` | 3fe | 1,000,000 | 0.104 | 0.015 | 6.93× |
| `xhdfe` | `creghdfe` | 3fe | 10,000,000 | 0.717 | 0.109 | 6.58× |
| `xhdfe` | `creghdfe` | 3fe | 25,000,000 | 1.813 | 0.262 | 6.92× |
| `xhdfe` | `creghdfe` | 4fe | 1,000,000 | 0.120 | 0.016 | 7.50× |
| `xhdfe` | `creghdfe` | 4fe | 10,000,000 | 0.816 | 0.123 | 6.63× |
| `xhdfe` | `creghdfe` | 4fe | 25,000,000 | 2.071 | 0.278 | 7.45× |
| `xhdfe` | `creghdfe` | 5fe | 1,000,000 | 0.123 | 0.017 | 7.24× |
| `xhdfe` | `creghdfe` | 5fe | 10,000,000 | 0.929 | 0.125 | 7.43× |
| `xhdfe` | `creghdfe` | 5fe | 25,000,000 | 2.237 | 0.293 | 7.63× |
| `xhdfe` | `creghdfe` | cluster | 1,000,000 | 0.094 | 0.015 | 6.27× |
| `xhdfe` | `creghdfe` | cluster | 10,000,000 | 0.707 | 0.111 | 6.37× |
| `xhdfe` | `creghdfe` | cluster | 25,000,000 | 1.775 | 0.256 | 6.93× |
| `xhdfe` | `creghdfe` | aw | 1,000,000 | 0.151 | 0.020 | 7.55× |
| `xhdfe` | `creghdfe` | aw | 10,000,000 | 1.298 | 0.153 | 8.48× |
| `xhdfe` | `creghdfe` | aw | 25,000,000 | 3.159 | 0.378 | 8.36× |
| `ivreghdfe` | `civreghdfe` |  | 1,000,000 | 2.057 | 0.025 | 82.28× |
| `ivreghdfe` | `civreghdfe` |  | 10,000,000 | 19.174 | 0.183 | 104.78× |
| `ivreghdfe` | `civreghdfe` |  | 25,000,000 | 48.976 | 0.468 | 104.65× |
| `ivreghdfe` | `civreghdfe` | 3fe | 1,000,000 | 2.687 | 0.026 | 103.35× |
| `ivreghdfe` | `civreghdfe` | 3fe | 10,000,000 | 26.926 | 0.194 | 138.79× |
| `ivreghdfe` | `civreghdfe` | 3fe | 25,000,000 | 68.517 | 0.451 | 151.92× |
| `ivreghdfe` | `civreghdfe` | 4fe | 1,000,000 | 4.163 | 0.029 | 143.55× |
| `ivreghdfe` | `civreghdfe` | 4fe | 10,000,000 | 44.208 | 0.216 | 204.67× |
| `ivreghdfe` | `civreghdfe` | 4fe | 25,000,000 | 108.893 | 0.529 | 205.85× |
| `ivreghdfe` | `civreghdfe` | 5fe | 1,000,000 | 5.579 | 0.030 | 185.97× |
| `ivreghdfe` | `civreghdfe` | 5fe | 10,000,000 | 59.166 | 0.230 | 257.24× |
| `ivreghdfe` | `civreghdfe` | 5fe | 25,000,000 | 146.548 | 0.541 | 270.88× |
| `ivreghdfe` | `civreghdfe` | cluster | 1,000,000 | 3.148 | 0.027 | 116.59× |
| `ivreghdfe` | `civreghdfe` | cluster | 10,000,000 | 33.986 | 0.212 | 160.31× |
| `ivreghdfe` | `civreghdfe` | cluster | 25,000,000 | 86.460 | 0.496 | 174.31× |
| `ppmlhdfe` | `cppmlhdfe` |  | 1,000,000 | 4.859 | 0.064 | 75.92× |
| `ppmlhdfe` | `cppmlhdfe` |  | 10,000,000 | 50.018 | 0.524 | 95.45× |
| `ppmlhdfe` | `cppmlhdfe` | 1fe | 1,000,000 | 2.490 | 0.063 | 39.52× |
| `ppmlhdfe` | `cppmlhdfe` | 1fe | 10,000,000 | 24.471 | 0.589 | 41.55× |
| `ppmlhdfe` | `cppmlhdfe` | 3fe | 1,000,000 | 6.127 | 0.070 | 87.53× |
| `ppmlhdfe` | `cppmlhdfe` | 3fe | 10,000,000 | 66.258 | 0.609 | 108.80× |
| `ppmlhdfe` | `cppmlhdfe` | 4fe | 1,000,000 | 8.234 | 0.092 | 89.50× |
| `ppmlhdfe` | `cppmlhdfe` | 4fe | 10,000,000 | 90.976 | 0.765 | 118.92× |
| `ppmlhdfe` | `cppmlhdfe` | 5fe | 1,000,000 | 10.565 | 0.107 | 98.74× |
| `ppmlhdfe` | `cppmlhdfe` | 5fe | 10,000,000 | 117.209 | 0.830 | 141.22× |
| `ppmlhdfe` | `cppmlhdfe` | cluster | 1,000,000 | 4.332 | 0.066 | 65.64× |
| `ppmlhdfe` | `cppmlhdfe` | cluster | 10,000,000 | 44.755 | 0.526 | 85.09× |
| `feppml` | `cppmlhdfe` |  | 1,000,000 | 0.365 | 0.065 | 5.62× |
| `feppml` | `cppmlhdfe` |  | 10,000,000 | 4.432 | 0.508 | 8.72× |
| `feppml` | `cppmlhdfe` |  | 25,000,000 | 11.291 | 1.298 | 8.70× |
| `feppml` | `cppmlhdfe` | 1fe | 1,000,000 | 0.357 | 0.064 | 5.58× |
| `feppml` | `cppmlhdfe` | 1fe | 10,000,000 | 4.285 | 0.490 | 8.74× |
| `feppml` | `cppmlhdfe` | 1fe | 25,000,000 | 11.486 | 1.243 | 9.24× |
| `feppml` | `cppmlhdfe` | 3fe | 1,000,000 | 0.358 | 0.070 | 5.11× |
| `feppml` | `cppmlhdfe` | 3fe | 10,000,000 | 4.286 | 0.567 | 7.56× |
| `feppml` | `cppmlhdfe` | 3fe | 25,000,000 | 10.955 | 1.545 | 7.09× |
| `feppml` | `cppmlhdfe` | 4fe | 1,000,000 | 0.530 | 0.093 | 5.70× |
| `feppml` | `cppmlhdfe` | 4fe | 10,000,000 | 5.324 | 0.730 | 7.29× |
| `feppml` | `cppmlhdfe` | 4fe | 25,000,000 | 12.348 | 1.810 | 6.82× |
| `feppml` | `cppmlhdfe` | 5fe | 1,000,000 | 0.588 | 0.099 | 5.94× |
| `feppml` | `cppmlhdfe` | 5fe | 10,000,000 | 6.091 | 0.787 | 7.74× |
| `feppml` | `cppmlhdfe` | 5fe | 25,000,000 | 14.065 | 1.957 | 7.19× |
| `feppml` | `cppmlhdfe` | cluster | 1,000,000 | 0.328 | 0.065 | 5.05× |
| `feppml` | `cppmlhdfe` | cluster | 10,000,000 | 2.849 | 0.521 | 5.47× |
| `feppml` | `cppmlhdfe` | cluster | 25,000,000 | 7.451 | 1.297 | 5.74× |
| `hdfe` | `chdfe` |  | 1,000,000 | 1.611 | 0.017 | 94.76× |
| `hdfe` | `chdfe` |  | 10,000,000 | 21.410 | 0.141 | 151.84× |
| `hdfe` | `chdfe` |  | 25,000,000 | 59.269 | 0.359 | 165.09× |
| `hdfe` | `chdfe` | 1fe | 1,000,000 | 0.380 | 0.015 | 25.33× |
| `hdfe` | `chdfe` | 1fe | 10,000,000 | 4.887 | 0.123 | 39.73× |
| `hdfe` | `chdfe` | 1fe | 25,000,000 | 13.157 | 0.308 | 42.72× |
| `hdfe` | `chdfe` | 3fe | 1,000,000 | 2.606 | 0.018 | 144.78× |
| `hdfe` | `chdfe` | 3fe | 10,000,000 | 38.856 | 0.151 | 257.32× |
| `hdfe` | `chdfe` | 3fe | 25,000,000 | 109.296 | 0.388 | 281.69× |
| `hdfe` | `chdfe` | many | 1,000,000 | 2.228 | 0.021 | 106.10× |
| `hdfe` | `chdfe` | many | 10,000,000 | 26.099 | 0.192 | 135.93× |
| `hdfe` | `chdfe` | many | 25,000,000 | 70.431 | 0.493 | 142.86× |
| `psmatch2` | `cpsmatch` |  | 1,000,000 | 1.685 | 0.140 | 12.04× |
| `psmatch2` | `cpsmatch` |  | 10,000,000 | 19.732 | 3.225 | 6.12× |
| `psmatch2` | `cpsmatch` |  | 25,000,000 | 51.619 | 7.967 | 6.48× |
| `psmatch2` | `cpsmatch` | nn5 | 1,000,000 | 11.303 | 0.158 | 71.54× |
| `psmatch2` | `cpsmatch` | nn5 | 10,000,000 | 110.636 | 3.339 | 33.13× |
| `psmatch2` | `cpsmatch` | probit | 1,000,000 | 2.083 | 0.150 | 13.89× |
| `psmatch2` | `cpsmatch` | probit | 10,000,000 | 18.633 | 3.171 | 5.88× |
| `psmatch2` | `cpsmatch` | ate | 1,000,000 | 3.042 | 0.147 | 20.69× |
| `psmatch2` | `cpsmatch` | ate | 10,000,000 | 27.772 | 3.663 | 7.58× |
| `qreg` | `cqreg` |  | 1,000,000 | 4.953 | 0.116 | 42.70× |
| `qreg` | `cqreg` |  | 10,000,000 | 59.278 | 0.926 | 64.02× |
| `statsby` | `cstatsby` |  | 1,000,000 | 0.878 | 0.018 | 48.78× |
| `statsby` | `cstatsby` |  | 10,000,000 | 6.486 | 0.109 | 59.50× |
| `statsby` | `cstatsby` |  | 25,000,000 | 17.724 | 0.552 | 32.11× |
| `statsby` | `cstatsby` | sum | 1,000,000 | 0.155 | 0.007 | 22.14× |
| `statsby` | `cstatsby` | sum | 10,000,000 | 2.292 | 0.044 | 52.09× |
| `statsby` | `cstatsby` | sum | 25,000,000 | 6.429 | 0.130 | 49.45× |
| `statsby` | `cstatsby` | many | 1,000,000 | 23.647 | 0.015 | 1576.47× |
| `statsby` | `cstatsby` | generic | 1,000,000 | 2.537 | 0.011 | 230.64× |
| `statsby` | `cstatsby` | generic | 10,000,000 | 24.844 | 0.051 | 487.14× |
| `statsby` | `cstatsby` | generic | 25,000,000 | 60.140 | 0.159 | 378.24× |
| `regress` | `cregress` |  | 1,000,000 | 0.036 | 0.013 | 2.77× |
| `regress` | `cregress` |  | 10,000,000 | 0.332 | 0.094 | 3.53× |
| `regress` | `cregress` |  | 25,000,000 | 0.849 | 0.231 | 3.68× |
| `regress` | `cregress` | robust | 1,000,000 | 0.050 | 0.014 | 3.57× |
| `regress` | `cregress` | robust | 10,000,000 | 0.522 | 0.097 | 5.38× |
| `regress` | `cregress` | robust | 25,000,000 | 1.158 | 0.229 | 5.06× |
| `regress` | `cregress` | cluster | 1,000,000 | 0.250 | 0.014 | 17.86× |
| `regress` | `cregress` | cluster | 10,000,000 | 3.193 | 0.099 | 32.25× |
| `regress` | `cregress` | cluster | 25,000,000 | 8.742 | 0.241 | 36.27× |
| `regress` | `cregress` | fe | 1,000,000 | 0.267 | 0.034 | 7.85× |
| `regress` | `cregress` | fe | 10,000,000 | 2.551 | 0.177 | 14.41× |
| `regress` | `cregress` | fe | 25,000,000 | 6.297 | 0.403 | 15.63× |
| `areg` | `cregress, absorb()` |  | 1,000,000 | 0.365 | 0.016 | 22.81× |
| `areg` | `cregress, absorb()` |  | 10,000,000 | 4.257 | 0.099 | 43.00× |
| `areg` | `cregress, absorb()` |  | 25,000,000 | 11.414 | 0.242 | 47.17× |
| `areg` | `cregress, absorb()` | cluster | 1,000,000 | 0.400 | 0.016 | 25.00× |
| `areg` | `cregress, absorb()` | cluster | 10,000,000 | 4.765 | 0.102 | 46.72× |
| `areg` | `cregress, absorb()` | cluster | 25,000,000 | 12.811 | 0.258 | 49.66× |
| `logit` | `clogistic` |  | 1,000,000 | 0.223 | 0.016 | 13.94× |
| `logit` | `clogistic` |  | 10,000,000 | 2.239 | 0.103 | 21.74× |
| `logit` | `clogistic` |  | 25,000,000 | 5.545 | 0.240 | 23.10× |
| `logit` | `clogistic` | robust | 1,000,000 | 0.326 | 0.017 | 19.18× |
| `logit` | `clogistic` | robust | 10,000,000 | 3.024 | 0.103 | 29.36× |
| `logit` | `clogistic` | robust | 25,000,000 | 7.452 | 0.282 | 26.43× |
| `logit` | `clogistic` | cluster | 1,000,000 | 0.939 | 0.017 | 55.24× |
| `logit` | `clogistic` | cluster | 10,000,000 | 13.526 | 0.104 | 130.06× |
| `logit` | `clogistic` | cluster | 25,000,000 | 38.421 | 0.253 | 151.86× |
| `logit` | `clogistic` | fe | 1,000,000 | 3.741 | 0.061 | 61.33× |
| `logit` | `clogistic` | fe | 10,000,000 | 38.303 | 0.321 | 119.32× |
| `logit` | `clogistic` | fe | 25,000,000 | 93.876 | 0.748 | 125.50× |
| `probit` | `cprobit` |  | 1,000,000 | 0.221 | 0.016 | 13.81× |
| `probit` | `cprobit` |  | 10,000,000 | 2.191 | 0.104 | 21.07× |
| `probit` | `cprobit` |  | 25,000,000 | 6.083 | 0.234 | 26.00× |
| `probit` | `cprobit` | cluster | 1,000,000 | 0.929 | 0.019 | 48.89× |
| `probit` | `cprobit` | cluster | 10,000,000 | 13.522 | 0.109 | 124.06× |
| `probit` | `cprobit` | cluster | 25,000,000 | 38.478 | 0.258 | 149.14× |

## Fuzzy joins

Observations are per dataset. See [timing details](../../commands/cfuzzyjoin.md#performance).

| Stata command | ctools command | Observations | Stata (s) | ctools (s) | Speedup |
|---|---|---:|---:|---:|---:|
| `reclink` | `cfuzzyjoin link` | 1,000 | 3.048 | 0.004 | 762.00× |
| `reclink` | `cfuzzyjoin link` | 2,000 | 11.850 | 0.006 | 1,975.00× |
| `reclink` | `cfuzzyjoin link` | 5,000 | 33.567 | 0.021 | 1,598.43× |
| `matchit` | `cfuzzyjoin match` | 1,000 | 9.731 | 0.003 | 3,243.67× |
| `matchit` | `cfuzzyjoin match` | 2,000 | 36.614 | 0.004 | 9,153.50× |
| `matchit` | `cfuzzyjoin match` | 5,000 | 232.745 | 0.010 | 23,274.50× |
| `strgroup` | `cfuzzyjoin group` | 1,000 | 0.067 | < 0.001 | > 67× |
| `strgroup` | `cfuzzyjoin group` | 2,000 | 0.257 | 0.001 | 257.00× |
| `strgroup` | `cfuzzyjoin group` | 5,000 | 1.662 | 0.002 | 831.00× |
