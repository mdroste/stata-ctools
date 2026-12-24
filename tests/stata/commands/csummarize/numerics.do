do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csummarize_compare.do"
set seed 661203

* Every result has summarize's bits: counts, sums, means, variances,
* skewness, kurtosis, percentiles and extremes, at sizes on both sides of
* the parallel, chunk and bucketing thresholds of src/csummarize.

* Values of every storage type, with ties, large offsets, wide ranges,
* missing values of every kind and a constant.
capture program drop _csu_data
program define _csu_data
    args n
    clear
    quietly set obs `n'
    quietly gen double x = rnormal()
    quietly gen double offset = 1e9 + rnormal() / 100
    quietly gen double wide = (2 * (runiform() < .5) - 1) * exp(rnormal() * 20)
    quietly gen double cauchy = tan(_pi * (runiform() - .5))
    quietly gen float f = runiform() * 100
    quietly gen long l = floor((runiform() - .5) * 4e9)
    quietly gen int i = floor(rnormal() * 500)
    quietly gen byte b = runiform() < .3
    quietly gen byte ties = floor(runiform() * 12)
    quietly gen double holes = cond(runiform() < .4, ., rgamma(2, 3))
    quietly replace holes = .a if runiform() < .1
    quietly replace holes = .z if runiform() < .1
    quietly gen double rare = cond(runiform() < .97, .b, rnormal())
    quietly gen double constant = 1 / 3
    quietly gen double zero = cond(mod(_n, 2), 0, -0)
    quietly gen double few = cond(_n <= 3, _n * 1.1, .)
    quietly gen double w = runiform() * 3 + .001
    quietly gen double wzero = cond(runiform() < .2, 0, cond(runiform() < .1, ., runiform()))
    quietly gen long fw = floor(runiform() * 6)
    quietly gen double iw = rnormal()
end

local columns x offset wide cauchy f l i b ties holes rare constant zero few
foreach n in 1 2 3 4 5 7 8 9 17 100 255 256 257 1000 7000 40000 {
    _csu_data `n'
    local options
    foreach v of local columns {
        foreach o in "" "meanonly" "detail" {
            _csu_same "n=`n' `v' `o'" : `v', `o'
        }
    }
    foreach v in x wide ties holes few {
        foreach o in "" "meanonly" "detail" {
            _csu_same "n=`n' `v' `o' aweights" : `v' [aw=w], `o'
            _csu_same "n=`n' `v' `o' aweights with zeros" : `v' [aw=wzero], `o'
            _csu_same "n=`n' `v' `o' fweights" : `v' [fw=fw], `o'
            if "`o'" != "detail" _csu_same "n=`n' `v' `o' iweights" : `v' [iw=iw], `o'
        }
    }
}

* Large enough for several workers and for bucketed percentiles; the same
* bits with every number of threads
_csu_data 300000
foreach v of local columns {
    _csu_same "n=300000 `v'" : `v'
    _csu_same "n=300000 `v' detail" : `v', detail
}
foreach v in x wide ties holes rare {
    _csu_same "n=300000 `v' aweights" : `v' [aw=w]
    _csu_same "n=300000 `v' aweights detail" : `v' [aw=w], detail
    _csu_same "n=300000 `v' fweights detail" : `v' [fw=fw], detail
    _csu_same "n=300000 `v' iweights" : `v' [iw=w]
}
foreach v in x ties holes {
    quietly summarize `v' [aw=w], detail
    _csu_scalars
    local want `"`r(all)'"'
    foreach t in 1 2 3 7 {
        quietly csummarize `v' [aw=w], detail threads(`t')
        _csu_scalars
        if `"`r(all)'"' == `"`want'"' test_pass "`v' with threads(`t')"
        else test_fail "`v' with threads(`t')" "bits differ from summarize"
    }
}

* Sorted, reversed and organ-pipe orders, where a sample of positions or a
* sum in data order could go wrong
quietly sort x
_csu_same "ascending values, detail" : x, detail
quietly gen long back = -_n
quietly sort back
_csu_same "descending values, detail" : x, detail
quietly gen long pipe = min(_n, _N - _n)
_csu_same "organ pipe, detail" : pipe, detail
quietly gen double period = mod(_n, 1024)
_csu_same "periodic values, detail" : period, detail
_csu_same "sorted weights" : x [aw=pipe + 1], detail

* Each of several variables is summarized as it is alone: r() is the last
* one's, so every variable takes a turn at the end.
local rest `columns'
foreach v of local columns {
    local others : list columns - v
    _csu_same "`v' after the others" : `others' `v'
    _csu_same "`v' after the others, detail" : `others' `v', detail
    _csu_same "`v' after the others, aweights" : `others' `v' [aw=w]
}
_csu_same "a repeated variable" : x f x

* Percentiles with weights: a cumulative weight within 1e-7 of the total
* from the target counts as equal to it, and one further off does not.
clear
quietly set obs 4
quietly gen double x = _n
quietly gen double w = 1
foreach total in .001 1 1000 1e9 {
    foreach d in 0 .5e-7 .99e-7 1.01e-7 2e-7 {
        foreach sign in + - {
            quietly replace w = `total' * cond(_n == 1, .25 `sign' `d', cond(_n == 4, .25 - `sign'`d', .25))
            _csu_same "weights `total', boundary `sign'`d'" : x [aw=w], detail
        }
    }
}
quietly gen long f = 0
foreach total in 1000000 40000000 2000000000 {
    foreach d in 0 1 5 {
        quietly replace f = `total' / 4 + cond(_n == 1, `d', 0)
        _csu_same "frequencies `total' + `d'" : x [fw=f], detail
    }
}
* the same boundary where the values are bucketed
clear
quietly set obs 100000
quietly gen double x = runiform()
quietly gen byte tied = ceil(runiform() * 4)
foreach w in .1 1/3 1 {
    quietly gen double w = `w'
    _csu_same "equal weights of `w', bucketed" : x [aw=w], detail
    _csu_same "equal weights of `w', ties, bucketed" : tied [aw=w], detail
    drop w
}

* iweights: totals of one or less, of zero and below zero
clear
quietly set obs 4
quietly gen double x = _n^2
foreach w in .1 .25 cond(_n<3,-1,.5) cond(_n<3,-1,1) -1 {
    quietly gen double w = `w'
    _csu_same "iweights `w'" : x [iw=w]
    _csu_same "iweights `w', meanonly" : x [iw=w], meanonly
    drop w
}

* Products of variables and indicators (factor variables)
sysuse auto, clear
quietly gen t = _n
quietly tsset t
foreach v in "i.rep78" "i.rep78#i.foreign" "c.gear_ratio#c.headroom" "i.foreign#c.price" ///
    "i.rep78#c.gear_ratio#c.headroom" "ib3.rep78 ib1.foreign" "ib2.rep78#ib1.foreign" ///
    "o.price" "L.price" "D.gear_ratio" "L(0/3).price" "i.foreign#cL.price" "L.i.rep78" ///
    "2.rep78#c.price" "i(1 5 9).rep78" {
    foreach o in "" "detail" {
        _csu_same "`v' `o'" : `v', `o'
        _csu_same "`v' `o' aweights" : `v' [aw=turn] if mpg > 15, `o'
    }
}

print_summary "csummarize numerics"
global CTOOLS_TEST_COMPLETE "checks"
