do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/cstatsby_helpers.do"
* Interleaved keys, holes in the eligible rows and an all-missing group.
* The first group has four equally weighted observations, so all three
* quartiles use the average of adjacent values at an exact cutoff.
clear
input byte(g h y w)
1 1 1 1
2 2 7 3
. 2 9 2
1 1 5 1
2 1 4 2
3 1 . 1
1 1 2 1
2 . 6 2
3 1 .b 2
2 1 7 2
1 1 8 1
1 1 9 0
end
local items hi=r(p75) mid=r(p50) lo=r(p25) again=r(p50)
foreach order in interleaved contiguous {
    if "`order'" == "contiguous" sort g h, stable
    _csb_pair "`order' weighted median" fast : m=r(p50), by(g h) clear double : summarize y [aw=w], detail
    _csb_pair "`order' repeated percentiles and total" fast : `items', by(g h) clear double total : summarize y [fw=w], detail
    _csb_pair "`order' subset percentiles" fast : `items', by(g h) clear double subsets : summarize y, detail
    _csb_pair "`order' weighted subset percentiles" fast : `items', by(g h) clear double subsets : summarize y [aw=w], detail
}
print_summary "cstatsby percentile rows"
global CTOOLS_TEST_COMPLETE "checks"
