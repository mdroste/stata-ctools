do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/cstatsby_helpers.do"

* every dataset below is drawn from this seed
set seed 20261221

* What cstatsby prints is statsby's: the note on the estimation sample, the
* legend, the title and the dots (x for a group whose command or expression
* fails), with every option that changes them. (verbose adds the timing
* breakdown, so it is left out here.)
clear
set obs 3000
gen long id = _n
gen int g = ceil(120 * runiform())
gen str2 s = char(97 + floor(3 * runiform()))
gen byte g2 = floor(3 * runiform())
gen double x = rnormal()
gen double y = x + rnormal()
replace y = . if g == 7
replace x = . if g == 9 & _n > 20
gen double w = 1 + runiform()

quietly {
    noisily _csb_print "fast route, 120 groups" : , by(g) clear : summarize y
    noisily _csb_print "fast route, failing groups" : _b _se, by(g) clear : regress y x
    noisily _csb_print "fast route, dots(4)" : , by(g) clear dots(4) : count
    noisily _csb_print "fast route, nodots" : , by(g) clear nodots : count
    noisily _csb_print "fast route, nolegend" : , by(g) clear nolegend : count
    noisily _csb_print "fast route, total" : , by(g2) total clear : summarize y [aw=w]
    noisily _csb_print "fast route, subsets" : , by(g2 s) subsets clear : summarize y
    noisily _csb_print "fast route, equations" : _b (fit: e(r2) e(N)) n=e(N), by(s) clear : regress y x
    noisily _csb_print "generic route" : _b, by(g) clear : mean y
    noisily _csb_print "generic route, total" : _b, by(g2) total clear : mean y
    noisily _csb_print "generic route, failing expressions" : r(N) r(r) r(chi2), by(s) clear : tabulate g2
    noisily _csb_print "generic route, dots(7)" : _b, by(g) clear dots(7) : mean y
}

print_summary "cstatsby display"
global CTOOLS_TEST_COMPLETE "checks"
