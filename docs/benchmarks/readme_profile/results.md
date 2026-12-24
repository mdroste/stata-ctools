| Stata command | ctools command | Case | Observations | Stata (s) | ctools (s) | Speedup |
|---|---|---|---:|---:|---:|---:|
| `export` | `cexport` |  | 1,000,000 | 3.669 | 0.062 | 59.18× |
| `export` | `cexport` |  | 10,000,000 | 37.719 | 1.046 | 36.06× |
| `export` | `cexport` |  | 25,000,000 | 95.037 | 1.742 | 54.56× |
| `export` | `cexport` | excel | 1,000,000 | 47.651 | 0.618 | 77.11× |
| `export` | `cexport` | spss | 1,000,000 | 2.028 | 0.133 | 15.25× |
| `export` | `cexport` | spss | 10,000,000 | 21.682 | 1.361 | 15.93× |
| `export` | `cexport` | sasxport8 | 1,000,000 | 4.361 | 0.133 | 32.79× |
| `export` | `cexport` | sasxport8 | 10,000,000 | 47.219 | 1.828 | 25.83× |
| `export` | `cexport` | dbase | 1,000,000 | 6.374 | 0.311 | 20.50× |
| `export` | `cexport` | dbase | 10,000,000 | 65.385 | 3.795 | 17.23× |
| `pq save` | `cexport` | pq | 1,000,000 | 0.285 | 0.075 | 3.80× |
| `pq save` | `cexport` | pq | 10,000,000 | 2.899 | 0.484 | 5.99× |
| `pq save` | `cexport` | pq | 25,000,000 | 7.449 | 1.230 | 6.06× |
| `import` | `cimport` |  | 1,000,000 | 3.495 | 0.068 | 51.40× |
| `import` | `cimport` |  | 10,000,000 | 34.217 | 0.726 | 47.13× |
| `import` | `cimport` |  | 25,000,000 | 85.426 | 1.736 | 49.21× |
| `import` | `cimport` | excel | 1,000,000 | 34.908 | 0.949 | 36.78× |
| `import` | `cimport` | spss | 1,000,000 | 1.843 | 0.142 | 12.98× |
| `import` | `cimport` | spss | 10,000,000 | 18.894 | 1.432 | 13.19× |
| `import` | `cimport` | sas | 1,000,000 | 1.556 | 0.065 | 23.94× |
| `import` | `cimport` | sas | 10,000,000 | 16.330 | 0.647 | 25.24× |
| `import` | `cimport` | sasxport8 | 1,000,000 | 1.785 | 0.069 | 25.87× |
| `import` | `cimport` | sasxport8 | 10,000,000 | 18.201 | 0.632 | 28.80× |
| `import` | `cimport` | dbase | 1,000,000 | 2.044 | 0.065 | 31.45× |
| `import` | `cimport` | dbase | 10,000,000 | 20.699 | 0.621 | 33.33× |
| `import` | `cimport` | parquet | 1,000,000 | 0.263 | 0.047 | 5.60× |
| `import` | `cimport` | parquet | 10,000,000 | 3.379 | 0.367 | 9.21× |
| `import` | `cimport` | parquet | 25,000,000 | 6.394 | 0.931 | 6.87× |
| `pq use` | `cimport` | pq | 1,000,000 | 0.100 | 0.036 | 2.78× |
| `pq use` | `cimport` | pq | 10,000,000 | 0.632 | 0.346 | 1.83× |
| `pq use` | `cimport` | pq | 25,000,000 | 1.400 | 0.844 | 1.66× |
| `sort` | `csort` |  | 1,000,000 | 0.076 | 0.054 | 1.41× |
| `sort` | `csort` |  | 10,000,000 | 1.756 | 0.598 | 2.94× |
| `sort` | `csort` |  | 25,000,000 | 4.954 | 1.206 | 4.11× |
| `sort` | `csort` | str | 1,000,000 | 0.178 | 0.079 | 2.25× |
| `sort` | `csort` | str | 10,000,000 | 3.480 | 0.796 | 4.37× |
| `sort` | `csort` | str | 25,000,000 | 10.162 | 2.053 | 4.95× |
| `merge` | `cmerge` |  | 1,000,000 | 0.112 | 0.047 | 2.38× |
| `merge` | `cmerge` |  | 10,000,000 | 2.362 | 0.423 | 5.58× |
| `merge` | `cmerge` |  | 25,000,000 | 6.530 | 0.933 | 7.00× |
| `merge` | `cmerge` | 11 | 1,000,000 | 0.147 | 0.084 | 1.75× |
| `merge` | `cmerge` | 11 | 10,000,000 | 2.066 | 0.497 | 4.16× |
| `merge` | `cmerge` | 11 | 25,000,000 | 4.676 | 1.061 | 4.41× |
| `join` | `cmerge` |  | 1,000,000 | 0.162 | 0.050 | 3.24× |
| `join` | `cmerge` |  | 10,000,000 | 1.899 | 0.409 | 4.64× |
| `join` | `cmerge` |  | 25,000,000 | 4.234 | 0.947 | 4.47× |
| `joinby` | `cjoinby` |  | 1,000,000 | 1.227 | 0.040 | 30.68× |
| `joinby` | `cjoinby` |  | 10,000,000 | 20.679 | 0.318 | 65.03× |
| `joinby` | `cjoinby` |  | 25,000,000 | 57.724 | 0.770 | 74.97× |
| `append` | `cappend` |  | 1,000,000 | 0.149 | 0.016 | 9.31× |
| `append` | `cappend` |  | 10,000,000 | 1.782 | 0.162 | 11.00× |
| `append` | `cappend` |  | 25,000,000 | 3.879 | 0.373 | 10.40× |
| `append` | `cappend` | many | 1,000,000 | 0.159 | 0.018 | 8.83× |
| `append` | `cappend` | many | 10,000,000 | 1.544 | 0.159 | 9.71× |
| `append` | `cappend` | many | 25,000,000 | 3.824 | 0.391 | 9.78× |
| `append` | `cappend` | wide | 1,000,000 | 0.631 | 0.066 | 9.56× |
| `append` | `cappend` | wide | 10,000,000 | 7.001 | 0.597 | 11.73× |
| `append` | `cappend` | str | 1,000,000 | 0.469 | 0.102 | 4.60× |
| `append` | `cappend` | str | 10,000,000 | 4.759 | 0.998 | 4.77× |
| `reshape` | `creshape` | wide | 1,000,000 | 0.285 | 0.012 | 23.75× |
| `reshape` | `creshape` | wide | 10,000,000 | 3.021 | 0.095 | 31.80× |
| `reshape` | `creshape` | wide | 25,000,000 | 5.752 | 0.231 | 24.90× |
| `reshape` | `creshape` | long | 1,000,000 | 0.060 | 0.008 | 7.50× |
| `reshape` | `creshape` | long | 10,000,000 | 0.512 | 0.044 | 11.64× |
| `reshape` | `creshape` | long | 25,000,000 | 2.176 | 0.096 | 22.67× |
| `greshape` | `creshape` | wide | 1,000,000 | 0.169 | 0.012 | 14.08× |
| `greshape` | `creshape` | wide | 10,000,000 | 1.259 | 0.086 | 14.64× |
| `greshape` | `creshape` | wide | 25,000,000 | 3.192 | 0.209 | 15.27× |
| `greshape` | `creshape` | long | 1,000,000 | 0.051 | 0.007 | 7.29× |
| `greshape` | `creshape` | long | 10,000,000 | 0.356 | 0.044 | 8.09× |
| `greshape` | `creshape` | long | 25,000,000 | 0.843 | 0.094 | 8.97× |
| `fastreshape` | `creshape` | wide | 1,000,000 | 5.307 | 0.012 | 442.25× |
| `fastreshape` | `creshape` | wide | 10,000,000 | 57.912 | 0.098 | 590.94× |
| `fastreshape` | `creshape` | wide | 25,000,000 | 122.071 | 0.244 | 500.29× |
| `fastreshape` | `creshape` | long | 1,000,000 | 0.641 | 0.008 | 80.12× |
| `fastreshape` | `creshape` | long | 10,000,000 | 6.924 | 0.044 | 157.36× |
| `fastreshape` | `creshape` | long | 25,000,000 | 17.773 | 0.097 | 183.23× |
| `collapse` | `ccollapse` | mean | 1,000,000 | 0.030 | 0.005 | 6.00× |
| `collapse` | `ccollapse` | mean | 10,000,000 | 0.354 | 0.048 | 7.37× |
| `collapse` | `ccollapse` | mean | 25,000,000 | 0.917 | 0.146 | 6.28× |
| `collapse` | `ccollapse` | stats | 1,000,000 | 0.045 | 0.010 | 4.50× |
| `collapse` | `ccollapse` | stats | 10,000,000 | 0.480 | 0.082 | 5.85× |
| `collapse` | `ccollapse` | stats | 25,000,000 | 1.259 | 0.249 | 5.06× |
| `collapse` | `ccollapse` | str | 1,000,000 | 0.041 | 0.011 | 3.73× |
| `collapse` | `ccollapse` | str | 10,000,000 | 0.448 | 0.086 | 5.21× |
| `collapse` | `ccollapse` | str | 25,000,000 | 1.180 | 0.248 | 4.76× |
| `collapse` | `ccollapse` | w | 1,000,000 | 0.084 | 0.007 | 12.00× |
| `collapse` | `ccollapse` | w | 10,000,000 | 0.880 | 0.057 | 15.44× |
| `collapse` | `ccollapse` | w | 25,000,000 | 2.246 | 0.165 | 13.61× |
| `gcollapse` | `ccollapse` | mean | 1,000,000 | 0.078 | 0.006 | 13.00× |
| `gcollapse` | `ccollapse` | mean | 10,000,000 | 0.683 | 0.039 | 17.51× |
| `gcollapse` | `ccollapse` | mean | 25,000,000 | 2.048 | 0.146 | 14.03× |
| `gcollapse` | `ccollapse` | stats | 1,000,000 | 0.081 | 0.010 | 8.10× |
| `gcollapse` | `ccollapse` | stats | 10,000,000 | 0.768 | 0.082 | 9.37× |
| `gcollapse` | `ccollapse` | stats | 25,000,000 | 1.978 | 0.249 | 7.94× |
| `gcollapse` | `ccollapse` | str | 1,000,000 | 0.076 | 0.010 | 7.60× |
| `gcollapse` | `ccollapse` | str | 10,000,000 | 0.804 | 0.082 | 9.80× |
| `gcollapse` | `ccollapse` | str | 25,000,000 | 2.105 | 0.239 | 8.81× |
| `gcollapse` | `ccollapse` | w | 1,000,000 | 0.097 | 0.006 | 16.17× |
| `gcollapse` | `ccollapse` | w | 10,000,000 | 0.898 | 0.049 | 18.33× |
| `gcollapse` | `ccollapse` | w | 25,000,000 | 2.308 | 0.151 | 15.28× |
| `fcollapse` | `ccollapse` | mean | 1,000,000 | 0.181 | 0.006 | 30.17× |
| `fcollapse` | `ccollapse` | mean | 10,000,000 | 1.618 | 0.041 | 39.46× |
| `fcollapse` | `ccollapse` | mean | 25,000,000 | 4.163 | 0.160 | 26.02× |
| `fcollapse` | `ccollapse` | stats | 1,000,000 | 0.327 | 0.010 | 32.70× |
| `fcollapse` | `ccollapse` | stats | 10,000,000 | 3.344 | 0.084 | 39.81× |
| `fcollapse` | `ccollapse` | stats | 25,000,000 | 8.750 | 0.261 | 33.52× |
| `fcollapse` | `ccollapse` | str | 1,000,000 | 0.503 | 0.011 | 45.73× |
| `fcollapse` | `ccollapse` | str | 10,000,000 | 5.133 | 0.090 | 57.03× |
| `fcollapse` | `ccollapse` | str | 25,000,000 | 12.313 | 0.224 | 54.97× |
| `fcollapse` | `ccollapse` | w | 1,000,000 | 0.206 | 0.007 | 29.43× |
| `fcollapse` | `ccollapse` | w | 10,000,000 | 2.098 | 0.049 | 42.82× |
| `fcollapse` | `ccollapse` | w | 25,000,000 | 5.303 | 0.177 | 29.96× |
| `egen` | `cegen` | mean | 1,000,000 | 0.266 | 0.007 | 38.00× |
| `egen` | `cegen` | mean | 10,000,000 | 4.414 | 0.050 | 88.28× |
| `egen` | `cegen` | mean | 25,000,000 | 12.134 | 0.131 | 92.63× |
| `egen` | `cegen` | tag | 1,000,000 | 0.344 | 0.010 | 34.40× |
| `egen` | `cegen` | tag | 10,000,000 | 5.217 | 0.084 | 62.11× |
| `egen` | `cegen` | tag | 25,000,000 | 14.228 | 0.259 | 54.93× |
| `egen` | `cegen` | group | 1,000,000 | 0.365 | 0.014 | 26.07× |
| `egen` | `cegen` | group | 10,000,000 | 5.699 | 0.121 | 47.10× |
| `egen` | `cegen` | group | 25,000,000 | 15.820 | 0.274 | 57.74× |
| `egen` | `cegen` | median | 1,000,000 | 0.308 | 0.008 | 38.50× |
| `egen` | `cegen` | median | 10,000,000 | 4.991 | 0.063 | 79.22× |
| `egen` | `cegen` | median | 25,000,000 | 13.777 | 0.155 | 88.88× |
| `gegen` | `cegen` | mean | 1,000,000 | 0.057 | 0.007 | 8.14× |
| `gegen` | `cegen` | mean | 10,000,000 | 0.580 | 0.049 | 11.84× |
| `gegen` | `cegen` | mean | 25,000,000 | 1.434 | 0.118 | 12.15× |
| `gegen` | `cegen` | tag | 1,000,000 | 0.043 | 0.010 | 4.30× |
| `gegen` | `cegen` | tag | 10,000,000 | 0.409 | 0.079 | 5.18× |
| `gegen` | `cegen` | tag | 25,000,000 | 1.024 | 0.242 | 4.23× |
| `gegen` | `cegen` | group | 1,000,000 | 0.060 | 0.014 | 4.29× |
| `gegen` | `cegen` | group | 10,000,000 | 0.665 | 0.119 | 5.59× |
| `gegen` | `cegen` | group | 25,000,000 | 1.661 | 0.271 | 6.13× |
| `gegen` | `cegen` | median | 1,000,000 | 0.059 | 0.008 | 7.37× |
| `gegen` | `cegen` | median | 10,000,000 | 0.643 | 0.064 | 10.05× |
| `gegen` | `cegen` | median | 25,000,000 | 1.707 | 0.153 | 11.16× |
| `sample` | `csample` |  | 1,000,000 | 0.192 | 0.024 | 8.00× |
| `sample` | `csample` |  | 10,000,000 | 3.147 | 0.278 | 11.32× |
| `sample` | `csample` |  | 25,000,000 | 8.535 | 0.746 | 11.44× |
| `bsample` | `cbsample` |  | 1,000,000 | 0.192 | 0.055 | 3.49× |
| `bsample` | `cbsample` |  | 10,000,000 | 3.010 | 0.569 | 5.29× |
| `bsample` | `cbsample` |  | 25,000,000 | 8.387 | 1.463 | 5.73× |
| `encode` | `cencode` |  | 1,000,000 | 0.179 | 0.006 | 29.83× |
| `encode` | `cencode` |  | 10,000,000 | 2.576 | 0.055 | 46.84× |
| `encode` | `cencode` |  | 25,000,000 | 7.921 | 0.130 | 60.93× |
| `decode` | `cdecode` |  | 1,000,000 | 0.019 | 0.002 | 9.50× |
| `decode` | `cdecode` |  | 10,000,000 | 0.185 | 0.020 | 9.25× |
| `decode` | `cdecode` |  | 25,000,000 | 0.466 | 0.045 | 10.36× |
| `destring` | `cdestring` |  | 1,000,000 | 0.475 | 0.015 | 31.67× |
| `destring` | `cdestring` |  | 10,000,000 | 4.513 | 0.140 | 32.24× |
| `destring` | `cdestring` |  | 25,000,000 | 11.211 | 0.356 | 31.49× |
| `replace` | `creplace` |  | 1,000,000 | 0.038 | 0.029 | 1.31× |
| `replace` | `creplace` |  | 10,000,000 | 0.380 | 0.232 | 1.64× |
| `replace` | `creplace` |  | 25,000,000 | 0.929 | 0.543 | 1.71× |
| `replace` | `creplace` | if | 1,000,000 | 0.075 | 0.038 | 1.97× |
| `replace` | `creplace` | if | 10,000,000 | 0.746 | 0.309 | 2.41× |
| `replace` | `creplace` | if | 25,000,000 | 1.852 | 0.698 | 2.65× |
| `replace` | `creplace` | float | 1,000,000 | 0.057 | 0.036 | 1.58× |
| `replace` | `creplace` | float | 10,000,000 | 0.682 | 0.329 | 2.07× |
| `replace` | `creplace` | float | 25,000,000 | 1.699 | 0.767 | 2.22× |
| `replace` | `creplace` | int | 1,000,000 | 0.176 | 0.029 | 6.07× |
| `replace` | `creplace` | int | 10,000,000 | 1.759 | 0.190 | 9.26× |
| `replace` | `creplace` | int | 25,000,000 | 4.391 | 0.453 | 9.69× |
| `replace` | `creplace` | str | 1,000,000 | 0.208 | 0.031 | 6.71× |
| `replace` | `creplace` | str | 10,000,000 | 2.416 | 0.274 | 8.82× |
| `replace` | `creplace` | str | 25,000,000 | 6.070 | 0.623 | 9.74× |
| `generate` | `cgenerate` |  | 1,000,000 | 0.067 | 0.035 | 1.91× |
| `generate` | `cgenerate` |  | 10,000,000 | 0.726 | 0.308 | 2.36× |
| `generate` | `cgenerate` |  | 25,000,000 | 1.786 | 0.601 | 2.97× |
| `generate` | `cgenerate` | if | 1,000,000 | 0.117 | 0.042 | 2.79× |
| `generate` | `cgenerate` | if | 10,000,000 | 1.204 | 0.373 | 3.23× |
| `generate` | `cgenerate` | if | 25,000,000 | 3.145 | 0.735 | 4.28× |
| `generate` | `cgenerate` | float | 1,000,000 | 0.037 | 0.033 | 1.12× |
| `generate` | `cgenerate` | float | 10,000,000 | 0.377 | 0.307 | 1.23× |
| `generate` | `cgenerate` | float | 25,000,000 | 0.921 | 0.435 | 2.12× |
| `generate` | `cgenerate` | fn | 1,000,000 | 0.076 | 0.039 | 1.95× |
| `generate` | `cgenerate` | fn | 10,000,000 | 0.823 | 0.371 | 2.22× |
| `generate` | `cgenerate` | fn | 25,000,000 | 1.962 | 0.651 | 3.01× |
| `generate` | `cgenerate` | lag | 1,000,000 | 0.189 | 0.039 | 4.85× |
| `generate` | `cgenerate` | lag | 10,000,000 | 2.025 | 0.345 | 5.87× |
| `generate` | `cgenerate` | lag | 25,000,000 | 5.081 | 0.678 | 7.49× |
| `generate` | `cgenerate` | str | 1,000,000 | 0.933 | 0.098 | 9.52× |
| `generate` | `cgenerate` | str | 10,000,000 | 9.445 | 0.752 | 12.56× |
| `generate` | `cgenerate` | str | 25,000,000 | 21.286 | 1.640 | 12.98× |
| `generate` | `cgenerate` | random | 1,000,000 | 0.266 | 0.084 | 3.17× |
| `generate` | `cgenerate` | random | 10,000,000 | 2.601 | 0.783 | 3.32× |
| `generate` | `cgenerate` | random | 25,000,000 | 6.545 | 1.945 | 3.37× |
| `summarize` | `csummarize` |  | 1,000,000 | 0.290 | 0.040 | 7.25× |
| `summarize` | `csummarize` |  | 10,000,000 | 3.603 | 0.385 | 9.36× |
| `summarize` | `csummarize` |  | 25,000,000 | 8.073 | 0.707 | 11.42× |
| `summarize, detail` | `csummarize` | detail | 1,000,000 | 2.892 | 0.060 | 48.20× |
| `summarize, detail` | `csummarize` | detail | 10,000,000 | 44.323 | 0.219 | 202.39× |
| `summarize, detail` | `csummarize` | detail | 25,000,000 | 96.391 | 0.443 | 217.59× |
| `distinct` | `cdistinct` |  | 1,000,000 | 0.714 | 0.048 | 14.87× |
| `distinct` | `cdistinct` |  | 10,000,000 | 12.347 | 0.492 | 25.10× |
| `distinct` | `cdistinct` |  | 25,000,000 | 33.366 | 1.235 | 27.02× |
| `gdistinct` | `cdistinct` |  | 1,000,000 | 0.128 | 0.050 | 2.56× |
| `gdistinct` | `cdistinct` |  | 10,000,000 | 1.352 | 0.494 | 2.74× |
| `gdistinct` | `cdistinct` |  | 25,000,000 | 3.321 | 1.190 | 2.79× |
| `ineqdeco` | `cineq` |  | 1,000,000 | 2.910 | 0.018 | 161.67× |
| `ineqdeco` | `cineq` |  | 10,000,000 | 30.678 | 0.081 | 378.74× |
| `ineqdeco` | `cineq` |  | 25,000,000 | 80.602 | 0.199 | 405.04× |
| `ineqdec0` | `cineq, nonpositive` |  | 1,000,000 | 1.058 | 0.018 | 58.78× |
| `ineqdec0` | `cineq, nonpositive` |  | 10,000,000 | 12.513 | 0.077 | 162.51× |
| `ineqdec0` | `cineq, nonpositive` |  | 25,000,000 | 35.115 | 0.193 | 181.94× |
| `ipolate` | `cinterpolate` |  | 1,000,000 | 1.202 | 0.017 | 70.71× |
| `ipolate` | `cinterpolate` |  | 10,000,000 | 12.208 | 0.146 | 83.62× |
| `ipolate` | `cinterpolate` |  | 25,000,000 | 32.577 | 0.383 | 85.06× |
| `cipolate` | `cinterpolate, cubic` |  | 1,000,000 | 0.907 | 0.017 | 53.35× |
| `cipolate` | `cinterpolate, cubic` |  | 10,000,000 | 9.918 | 0.144 | 68.88× |
| `cipolate` | `cinterpolate, cubic` |  | 25,000,000 | 26.530 | 0.380 | 69.82× |
| `tsfill` | `ctsfill` |  | 1,000,000 | 0.752 | 0.041 | 18.34× |
| `tsfill` | `ctsfill` |  | 10,000,000 | 8.773 | 0.369 | 23.78× |
| `tsfill` | `ctsfill` |  | 25,000,000 | 22.996 | 0.865 | 26.58× |
| `tsfill` | `ctsfill` | full | 1,000,000 | 1.059 | 0.045 | 23.53× |
| `tsfill` | `ctsfill` | full | 10,000,000 | 11.659 | 0.362 | 32.21× |
| `tsfill` | `ctsfill` | full | 25,000,000 | 30.336 | 0.826 | 36.73× |
| `tsfill` | `ctsfill` | ts | 1,000,000 | 0.735 | 0.042 | 17.50× |
| `tsfill` | `ctsfill` | ts | 10,000,000 | 8.385 | 0.381 | 22.01× |
| `tsfill` | `ctsfill` | ts | 25,000,000 | 21.968 | 0.945 | 23.25× |
| `split` | `csplit` |  | 1,000,000 | 2.126 | 0.015 | 141.73× |
| `split` | `csplit` |  | 10,000,000 | 15.832 | 0.110 | 143.93× |
| `split` | `csplit` |  | 25,000,000 | 37.169 | 0.227 | 163.74× |
| `rangejoin` | `crangejoin` |  | 1,000,000 | 3.681 | 0.215 | 17.12× |
| `rangejoin` | `crangejoin` |  | 10,000,000 | 37.730 | 1.993 | 18.93× |
| `rangejoin` | `crangejoin` |  | 25,000,000 | 104.241 | 5.893 | 17.69× |
| `rangejoin` | `crangejoin` | wide | 1,000,000 | 6.345 | 0.234 | 27.12× |
| `rangejoin` | `crangejoin` | wide | 10,000,000 | 72.642 | 2.661 | 27.30× |
| `geonear` | `cgeonear` |  | 1,000,000 | 12.717 | 0.041 | 310.17× |
| `geonear` | `cgeonear` |  | 10,000,000 | 128.026 | 0.480 | 266.72× |
| `geodist` | `cgeonear` |  | 1,000,000 | 1.971 | 0.038 | 51.87× |
| `geodist` | `cgeonear` |  | 10,000,000 | 11.202 | 0.284 | 39.44× |
| `geodist` | `cgeonear` |  | 25,000,000 | 25.745 | 0.687 | 37.47× |
| `gstats winsor` | `cwinsor` |  | 1,000,000 | 0.190 | 0.020 | 9.50× |
| `gstats winsor` | `cwinsor` |  | 10,000,000 | 1.133 | 0.127 | 8.92× |
| `gstats winsor` | `cwinsor` |  | 25,000,000 | 2.297 | 0.282 | 8.15× |
| `winsor2` | `cwinsor` |  | 1,000,000 | 0.798 | 0.021 | 38.00× |
| `winsor2` | `cwinsor` |  | 10,000,000 | 11.241 | 0.121 | 92.90× |
| `winsor2` | `cwinsor` |  | 25,000,000 | 33.499 | 0.302 | 110.92× |
| `rangestat` | `crangestat` |  | 1,000,000 | 2.410 | 0.016 | 150.62× |
| `rangestat` | `crangestat` |  | 10,000,000 | 23.776 | 0.124 | 191.74× |
| `rangestat` | `crangestat` |  | 25,000,000 | 58.773 | 0.284 | 206.95× |
| `rangestat` | `crangestat` | stats | 1,000,000 | 4.271 | 0.021 | 203.38× |
| `rangestat` | `crangestat` | stats | 10,000,000 | 42.122 | 0.179 | 235.32× |
| `rangestat` | `crangestat` | stats | 25,000,000 | 101.975 | 0.426 | 239.38× |
| `rangestat` | `crangestat` | x | 1,000,000 | 2.478 | 0.021 | 118.00× |
| `rangestat` | `crangestat` | x | 10,000,000 | 28.910 | 0.203 | 142.41× |
| `binscatter` | `cbinscatter` |  | 1,000,000 | 0.987 | 0.111 | 8.89× |
| `binscatter` | `cbinscatter` |  | 10,000,000 | 7.385 | 0.270 | 27.35× |
| `binscatter` | `cbinscatter` |  | 25,000,000 | 18.532 | 0.475 | 39.01× |
| `binscatter` | `cbinscatter` | controls | 1,000,000 | 1.554 | 0.119 | 13.06× |
| `binscatter` | `cbinscatter` | controls | 10,000,000 | 9.502 | 0.350 | 27.15× |
| `binscatter` | `cbinscatter` | controls | 25,000,000 | 22.420 | 0.750 | 29.89× |
| `binscatter2` | `cbinscatter` |  | 1,000,000 | 0.681 | 0.111 | 6.14× |
| `binscatter2` | `cbinscatter` |  | 10,000,000 | 3.123 | 0.273 | 11.44× |
| `binscatter2` | `cbinscatter` |  | 25,000,000 | 7.129 | 0.541 | 13.18× |
| `binscatter2` | `cbinscatter` | controls | 1,000,000 | 1.186 | 0.120 | 9.88× |
| `binscatter2` | `cbinscatter` | controls | 10,000,000 | 4.987 | 0.349 | 14.29× |
| `binscatter2` | `cbinscatter` | controls | 25,000,000 | 11.383 | 0.720 | 15.81× |
| `binscatter2` | `cbinscatter` | absorb | 1,000,000 | 2.804 | 0.131 | 21.40× |
| `binscatter2` | `cbinscatter` | absorb | 10,000,000 | 23.073 | 0.369 | 62.53× |
| `binscatter2` | `cbinscatter` | absorb | 25,000,000 | 58.129 | 0.800 | 72.66× |
| `binscatter2` | `cbinscatter` | 3fe | 1,000,000 | 4.114 | 0.141 | 29.18× |
| `binscatter2` | `cbinscatter` | 3fe | 10,000,000 | 36.918 | 0.432 | 85.46× |
| `binscatter2` | `cbinscatter` | 3fe | 25,000,000 | 93.550 | 0.980 | 95.46× |
| `binscatter2` | `cbinscatter` | 4fe | 1,000,000 | 6.875 | 0.149 | 46.14× |
| `binscatter2` | `cbinscatter` | 4fe | 10,000,000 | 67.669 | 0.477 | 141.86× |
| `binscatter2` | `cbinscatter` | 4fe | 25,000,000 | 169.496 | 1.101 | 153.95× |
| `binscatter2` | `cbinscatter` | 5fe | 1,000,000 | 9.425 | 0.153 | 61.60× |
| `binscatter2` | `cbinscatter` | 5fe | 10,000,000 | 95.003 | 0.515 | 184.47× |
| `binscatter2` | `cbinscatter` | 5fe | 25,000,000 | 239.421 | 1.203 | 199.02× |
| `binsreg` | `cbinscatter` |  | 1,000,000 | 0.674 | 0.111 | 6.07× |
| `binsreg` | `cbinscatter` |  | 10,000,000 | 4.468 | 0.253 | 17.66× |
| `binsreg` | `cbinscatter` |  | 25,000,000 | 12.346 | 0.549 | 22.49× |
| `binsreg` | `cbinscatter` | absorb | 1,000,000 | 4.421 | 0.108 | 40.94× |
| `binsreg` | `cbinscatter` | absorb | 10,000,000 | 47.706 | 0.354 | 134.76× |
| `binsreg` | `cbinscatter` | absorb | 25,000,000 | 126.120 | 1.624 | 77.66× |
| `binsreg` | `cbinscatter` | controls | 1,000,000 | 0.618 | 0.105 | 5.89× |
| `binsreg` | `cbinscatter` | controls | 10,000,000 | 6.849 | 0.351 | 19.51× |
| `binsreg` | `cbinscatter` | controls | 25,000,000 | 19.257 | 0.726 | 26.52× |
| `binsreg` | `cbinscatter` | 3fe | 1,000,000 | 5.139 | 0.118 | 43.55× |
| `binsreg` | `cbinscatter` | 3fe | 10,000,000 | 64.261 | 0.439 | 146.38× |
| `binsreg` | `cbinscatter` | 3fe | 25,000,000 | 170.382 | 2.416 | 70.52× |
| `binsreg` | `cbinscatter` | 4fe | 1,000,000 | 7.093 | 0.124 | 57.20× |
| `binsreg` | `cbinscatter` | 4fe | 10,000,000 | 99.540 | 0.495 | 201.09× |
| `binsreg` | `cbinscatter` | 4fe | 25,000,000 | 230.795 | 1.926 | 119.83× |
| `binsreg` | `cbinscatter` | 5fe | 1,000,000 | 8.985 | 0.129 | 69.65× |
| `binsreg` | `cbinscatter` | 5fe | 10,000,000 | 127.500 | 0.532 | 239.66× |
| `binsreg` | `cbinscatter` | 5fe | 25,000,000 | 298.401 | 2.939 | 101.53× |
| `reghdfe` | `creghdfe` |  | 1,000,000 | 1.071 | 0.021 | 51.00× |
| `reghdfe` | `creghdfe` |  | 10,000,000 | 10.897 | 0.163 | 66.85× |
| `reghdfe` | `creghdfe` |  | 25,000,000 | 28.058 | 0.370 | 75.83× |
| `reghdfe` | `creghdfe` | 1fe | 1,000,000 | 0.225 | 0.019 | 11.84× |
| `reghdfe` | `creghdfe` | 1fe | 10,000,000 | 2.131 | 0.132 | 16.14× |
| `reghdfe` | `creghdfe` | 1fe | 25,000,000 | 5.256 | 0.317 | 16.58× |
| `reghdfe` | `creghdfe` | 3fe | 1,000,000 | 1.841 | 0.025 | 73.64× |
| `reghdfe` | `creghdfe` | 3fe | 10,000,000 | 18.705 | 0.168 | 111.34× |
| `reghdfe` | `creghdfe` | 3fe | 25,000,000 | 48.090 | 0.422 | 113.96× |
| `reghdfe` | `creghdfe` | 4fe | 1,000,000 | 3.336 | 0.028 | 119.14× |
| `reghdfe` | `creghdfe` | 4fe | 10,000,000 | 35.689 | 0.191 | 186.85× |
| `reghdfe` | `creghdfe` | 4fe | 25,000,000 | 87.987 | 0.484 | 181.79× |
| `reghdfe` | `creghdfe` | 5fe | 1,000,000 | 4.726 | 0.034 | 139.00× |
| `reghdfe` | `creghdfe` | 5fe | 10,000,000 | 50.764 | 0.203 | 250.07× |
| `reghdfe` | `creghdfe` | 5fe | 25,000,000 | 125.501 | 0.550 | 228.18× |
| `reghdfe` | `creghdfe` | cluster | 1,000,000 | 0.614 | 0.022 | 27.91× |
| `reghdfe` | `creghdfe` | cluster | 10,000,000 | 6.101 | 0.152 | 40.14× |
| `reghdfe` | `creghdfe` | cluster | 25,000,000 | 14.318 | 0.384 | 37.29× |
| `reghdfe` | `creghdfe` | aw | 1,000,000 | 1.098 | 0.028 | 39.21× |
| `reghdfe` | `creghdfe` | aw | 10,000,000 | 11.044 | 0.210 | 52.59× |
| `reghdfe` | `creghdfe` | aw | 25,000,000 | 28.611 | 0.516 | 55.45× |
| `fereg` | `creghdfe` |  | 1,000,000 | 0.071 | 0.021 | 3.38× |
| `fereg` | `creghdfe` |  | 10,000,000 | 0.337 | 0.144 | 2.34× |
| `fereg` | `creghdfe` |  | 25,000,000 | 0.855 | 0.344 | 2.49× |
| `fereg` | `creghdfe` | 1fe | 1,000,000 | 0.041 | 0.018 | 2.28× |
| `fereg` | `creghdfe` | 1fe | 10,000,000 | 0.298 | 0.131 | 2.27× |
| `fereg` | `creghdfe` | 1fe | 25,000,000 | 0.738 | 0.318 | 2.32× |
| `fereg` | `creghdfe` | 3fe | 1,000,000 | 0.054 | 0.025 | 2.16× |
| `fereg` | `creghdfe` | 3fe | 10,000,000 | 0.376 | 0.164 | 2.29× |
| `fereg` | `creghdfe` | 3fe | 25,000,000 | 0.924 | 0.393 | 2.35× |
| `fereg` | `creghdfe` | 4fe | 1,000,000 | 0.063 | 0.029 | 2.17× |
| `fereg` | `creghdfe` | 4fe | 10,000,000 | 0.379 | 0.189 | 2.01× |
| `fereg` | `creghdfe` | 4fe | 25,000,000 | 0.957 | 0.451 | 2.12× |
| `fereg` | `creghdfe` | 5fe | 1,000,000 | 0.061 | 0.034 | 1.79× |
| `fereg` | `creghdfe` | 5fe | 10,000,000 | 0.439 | 0.209 | 2.10× |
| `fereg` | `creghdfe` | 5fe | 25,000,000 | 1.055 | 0.500 | 2.11× |
| `fereg` | `creghdfe` | cluster | 1,000,000 | 0.059 | 0.022 | 2.68× |
| `fereg` | `creghdfe` | cluster | 10,000,000 | 0.421 | 0.156 | 2.70× |
| `fereg` | `creghdfe` | cluster | 25,000,000 | 1.050 | 0.372 | 2.82× |
| `fereg` | `creghdfe` | aw | 1,000,000 | 0.089 | 0.027 | 3.30× |
| `fereg` | `creghdfe` | aw | 10,000,000 | 0.705 | 0.207 | 3.41× |
| `fereg` | `creghdfe` | aw | 25,000,000 | 1.717 | 0.542 | 3.17× |
| `ivreghdfe` | `civreghdfe` |  | 1,000,000 | 2.026 | 0.029 | 69.86× |
| `ivreghdfe` | `civreghdfe` |  | 10,000,000 | 19.433 | 0.216 | 89.97× |
| `ivreghdfe` | `civreghdfe` |  | 25,000,000 | 49.806 | 0.525 | 94.87× |
| `ivreghdfe` | `civreghdfe` | 3fe | 1,000,000 | 2.660 | 0.034 | 78.24× |
| `ivreghdfe` | `civreghdfe` | 3fe | 10,000,000 | 27.134 | 0.236 | 114.97× |
| `ivreghdfe` | `civreghdfe` | 3fe | 25,000,000 | 69.345 | 0.583 | 118.95× |
| `ivreghdfe` | `civreghdfe` | 4fe | 1,000,000 | 4.166 | 0.037 | 112.59× |
| `ivreghdfe` | `civreghdfe` | 4fe | 10,000,000 | 44.407 | 0.262 | 169.49× |
| `ivreghdfe` | `civreghdfe` | 4fe | 25,000,000 | 109.666 | 0.650 | 168.72× |
| `ivreghdfe` | `civreghdfe` | 5fe | 1,000,000 | 5.608 | 0.042 | 133.52× |
| `ivreghdfe` | `civreghdfe` | 5fe | 10,000,000 | 59.848 | 0.286 | 209.26× |
| `ivreghdfe` | `civreghdfe` | 5fe | 25,000,000 | 148.199 | 0.707 | 209.62× |
| `ivreghdfe` | `civreghdfe` | cluster | 1,000,000 | 3.141 | 0.036 | 87.25× |
| `ivreghdfe` | `civreghdfe` | cluster | 10,000,000 | 34.954 | 0.281 | 124.39× |
| `ivreghdfe` | `civreghdfe` | cluster | 25,000,000 | 88.621 | 0.697 | 127.15× |
| `ppmlhdfe` | `cppmlhdfe` |  | 1,000,000 | 4.928 | 0.097 | 50.80× |
| `ppmlhdfe` | `cppmlhdfe` |  | 10,000,000 | 50.223 | 0.822 | 61.10× |
| `ppmlhdfe` | `cppmlhdfe` | 1fe | 1,000,000 | 2.498 | 0.084 | 29.74× |
| `ppmlhdfe` | `cppmlhdfe` | 1fe | 10,000,000 | 24.561 | 0.741 | 33.15× |
| `ppmlhdfe` | `cppmlhdfe` | 3fe | 1,000,000 | 6.249 | 0.119 | 52.51× |
| `ppmlhdfe` | `cppmlhdfe` | 3fe | 10,000,000 | 66.815 | 0.957 | 69.82× |
| `ppmlhdfe` | `cppmlhdfe` | 4fe | 1,000,000 | 8.488 | 0.141 | 60.20× |
| `ppmlhdfe` | `cppmlhdfe` | 4fe | 10,000,000 | 91.522 | 1.053 | 86.92× |
| `ppmlhdfe` | `cppmlhdfe` | 5fe | 1,000,000 | 10.817 | 0.157 | 68.90× |
| `ppmlhdfe` | `cppmlhdfe` | 5fe | 10,000,000 | 118.396 | 1.157 | 102.33× |
| `ppmlhdfe` | `cppmlhdfe` | cluster | 1,000,000 | 4.389 | 0.100 | 43.89× |
| `ppmlhdfe` | `cppmlhdfe` | cluster | 10,000,000 | 45.008 | 0.820 | 54.89× |
| `feppml` | `cppmlhdfe` |  | 1,000,000 | 0.372 | 0.100 | 3.72× |
| `feppml` | `cppmlhdfe` |  | 10,000,000 | 4.620 | 0.815 | 5.67× |
| `feppml` | `cppmlhdfe` |  | 25,000,000 | 11.200 | 1.947 | 5.75× |
| `feppml` | `cppmlhdfe` | 1fe | 1,000,000 | 0.370 | 0.084 | 4.40× |
| `feppml` | `cppmlhdfe` | 1fe | 10,000,000 | 4.752 | 0.704 | 6.75× |
| `feppml` | `cppmlhdfe` | 1fe | 25,000,000 | 11.549 | 1.687 | 6.85× |
| `feppml` | `cppmlhdfe` | 3fe | 1,000,000 | 0.359 | 0.119 | 3.02× |
| `feppml` | `cppmlhdfe` | 3fe | 10,000,000 | 4.761 | 0.924 | 5.15× |
| `feppml` | `cppmlhdfe` | 3fe | 25,000,000 | 11.313 | 2.137 | 5.29× |
| `feppml` | `cppmlhdfe` | 4fe | 1,000,000 | 0.540 | 0.140 | 3.86× |
| `feppml` | `cppmlhdfe` | 4fe | 10,000,000 | 5.335 | 1.039 | 5.13× |
| `feppml` | `cppmlhdfe` | 4fe | 25,000,000 | 13.663 | 2.394 | 5.71× |
| `feppml` | `cppmlhdfe` | 5fe | 1,000,000 | 0.592 | 0.156 | 3.79× |
| `feppml` | `cppmlhdfe` | 5fe | 10,000,000 | 6.208 | 1.118 | 5.55× |
| `feppml` | `cppmlhdfe` | 5fe | 25,000,000 | 15.479 | 2.637 | 5.87× |
| `feppml` | `cppmlhdfe` | cluster | 1,000,000 | 0.334 | 0.101 | 3.31× |
| `feppml` | `cppmlhdfe` | cluster | 10,000,000 | 4.595 | 0.818 | 5.62× |
| `feppml` | `cppmlhdfe` | cluster | 25,000,000 | 11.761 | 1.923 | 6.12× |
| `hdfe` | `chdfe` |  | 1,000,000 | 1.613 | 0.020 | 80.65× |
| `hdfe` | `chdfe` |  | 10,000,000 | 22.278 | 0.158 | 141.00× |
| `hdfe` | `chdfe` |  | 25,000,000 | 60.457 | 0.396 | 152.67× |
| `hdfe` | `chdfe` | 1fe | 1,000,000 | 0.378 | 0.016 | 23.62× |
| `hdfe` | `chdfe` | 1fe | 10,000,000 | 5.001 | 0.131 | 38.18× |
| `hdfe` | `chdfe` | 1fe | 25,000,000 | 13.385 | 0.318 | 42.09× |
| `hdfe` | `chdfe` | 3fe | 1,000,000 | 2.672 | 0.025 | 106.88× |
| `hdfe` | `chdfe` | 3fe | 10,000,000 | 40.226 | 0.188 | 213.97× |
| `hdfe` | `chdfe` | 3fe | 25,000,000 | 112.595 | 0.455 | 247.46× |
| `hdfe` | `chdfe` | many | 1,000,000 | 2.253 | 0.026 | 86.65× |
| `hdfe` | `chdfe` | many | 10,000,000 | 27.235 | 0.313 | 87.01× |
| `hdfe` | `chdfe` | many | 25,000,000 | 72.193 | 0.544 | 132.71× |
| `psmatch2` | `cpsmatch` |  | 1,000,000 | 1.788 | 0.537 | 3.33× |
| `psmatch2` | `cpsmatch` |  | 10,000,000 | 20.261 | 4.110 | 4.93× |
| `psmatch2` | `cpsmatch` |  | 25,000,000 | 52.472 | 10.152 | 5.17× |
| `psmatch2` | `cpsmatch` | nn5 | 1,000,000 | 11.451 | 0.584 | 19.61× |
| `psmatch2` | `cpsmatch` | nn5 | 10,000,000 | 110.556 | 4.242 | 26.06× |
| `psmatch2` | `cpsmatch` | probit | 1,000,000 | 2.111 | 0.564 | 3.74× |
| `psmatch2` | `cpsmatch` | probit | 10,000,000 | 19.037 | 4.011 | 4.75× |
| `psmatch2` | `cpsmatch` | ate | 1,000,000 | 3.081 | 0.572 | 5.39× |
| `psmatch2` | `cpsmatch` | ate | 10,000,000 | 28.397 | 5.847 | 4.86× |
| `qreg` | `cqreg` |  | 1,000,000 | 5.033 | 0.258 | 19.51× |
| `qreg` | `cqreg` |  | 10,000,000 | 55.914 | 1.943 | 28.78× |
| `statsby` | `cstatsby` |  | 1,000,000 | 0.906 | 0.025 | 36.24× |
| `statsby` | `cstatsby` |  | 10,000,000 | 7.651 | 0.215 | 35.59× |
| `statsby` | `cstatsby` |  | 25,000,000 | 17.391 | 0.940 | 18.50× |
| `statsby` | `cstatsby` | sum | 1,000,000 | 0.157 | 0.010 | 15.70× |
| `statsby` | `cstatsby` | sum | 10,000,000 | 2.629 | 0.078 | 33.71× |
| `statsby` | `cstatsby` | sum | 25,000,000 | 6.775 | 0.215 | 31.51× |
| `statsby` | `cstatsby` | many | 1,000,000 | 24.289 | 0.028 | 867.46× |
| `statsby` | `cstatsby` | generic | 1,000,000 | 2.590 | 0.505 | 5.13× |
| `statsby` | `cstatsby` | generic | 10,000,000 | 26.038 | 5.726 | 4.55× |
| `statsby` | `cstatsby` | generic | 25,000,000 | 62.477 | 14.548 | 4.29× |
| `regress` | `cregress` |  | 1,000,000 | 0.037 | 0.013 | 2.85× |
| `regress` | `cregress` |  | 10,000,000 | 0.270 | 0.098 | 2.76× |
| `regress` | `cregress` |  | 25,000,000 | 0.676 | 0.239 | 2.83× |
| `regress` | `cregress` | robust | 1,000,000 | 0.048 | 0.013 | 3.69× |
| `regress` | `cregress` | robust | 10,000,000 | 0.465 | 0.099 | 4.70× |
| `regress` | `cregress` | robust | 25,000,000 | 1.156 | 0.236 | 4.90× |
| `regress` | `cregress` | cluster | 1,000,000 | 0.241 | 0.013 | 18.54× |
| `regress` | `cregress` | cluster | 10,000,000 | 3.214 | 0.104 | 30.90× |
| `regress` | `cregress` | cluster | 25,000,000 | 8.799 | 0.248 | 35.48× |
| `regress` | `cregress` | fe | 1,000,000 | 0.264 | 0.036 | 7.33× |
| `regress` | `cregress` | fe | 10,000,000 | 2.538 | 0.186 | 13.65× |
| `regress` | `cregress` | fe | 25,000,000 | 6.312 | 0.414 | 15.25× |
| `areg` | `cregress, absorb()` |  | 1,000,000 | 0.356 | 0.015 | 23.73× |
| `areg` | `cregress, absorb()` |  | 10,000,000 | 4.301 | 0.101 | 42.58× |
| `areg` | `cregress, absorb()` |  | 25,000,000 | 11.518 | 0.252 | 45.71× |
| `areg` | `cregress, absorb()` | cluster | 1,000,000 | 0.398 | 0.015 | 26.53× |
| `areg` | `cregress, absorb()` | cluster | 10,000,000 | 4.912 | 0.104 | 47.23× |
| `areg` | `cregress, absorb()` | cluster | 25,000,000 | 12.678 | 0.256 | 49.52× |
| `logit` | `clogistic` |  | 1,000,000 | 0.591 | 0.041 | 14.41× |
| `logit` | `clogistic` |  | 10,000,000 | 2.692 | 0.293 | 9.19× |
| `logit` | `clogistic` |  | 25,000,000 | 6.076 | 0.706 | 8.61× |
| `logit` | `clogistic` | robust | 1,000,000 | 0.349 | 0.038 | 9.18× |
| `logit` | `clogistic` | robust | 10,000,000 | 3.186 | 0.302 | 10.55× |
| `logit` | `clogistic` | robust | 25,000,000 | 7.799 | 0.729 | 10.70× |
| `logit` | `clogistic` | cluster | 1,000,000 | 1.104 | 0.040 | 27.60× |
| `logit` | `clogistic` | cluster | 10,000,000 | 16.171 | 0.316 | 51.17× |
| `logit` | `clogistic` | cluster | 25,000,000 | 43.536 | 0.751 | 57.97× |
| `logit` | `clogistic` | fe | 1,000,000 | 3.771 | 0.101 | 37.34× |
| `logit` | `clogistic` | fe | 10,000,000 | 38.584 | 0.737 | 52.35× |
| `logit` | `clogistic` | fe | 25,000,000 | 94.451 | 1.702 | 55.49× |
| `probit` | `cprobit` |  | 1,000,000 | 0.224 | 0.039 | 5.74× |
| `probit` | `cprobit` |  | 10,000,000 | 2.278 | 0.324 | 7.03× |
| `probit` | `cprobit` |  | 25,000,000 | 5.445 | 0.770 | 7.07× |
| `probit` | `cprobit` | cluster | 1,000,000 | 1.018 | 0.042 | 24.24× |
| `probit` | `cprobit` | cluster | 10,000,000 | 15.596 | 0.333 | 46.83× |
| `probit` | `cprobit` | cluster | 25,000,000 | 43.920 | 0.810 | 54.22× |
