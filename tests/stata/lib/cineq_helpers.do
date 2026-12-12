* cineq_helpers.do: helpers of tests/stata/commands/cineq/. Load with do, after
* validate_setup.do.

* _cineq_design mode weightvar: c_local wt and opts for one bootstrap design
* on the variables unit and stratum: ordinary, cluster (cluster(unit)), strata
* (strata(stratum)), frequency ([fw=weightvar]) or subgroup (bygroup(unit))
capture program drop _cineq_design
program define _cineq_design
    args mode weight
    local wt = cond("`mode'" == "frequency", "[fw=`weight']", "")
    local opts = cond("`mode'" == "cluster", "cluster(unit)", cond("`mode'" == "strata", ///
        "strata(stratum)", cond("`mode'" == "subgroup", "bygroup(unit)", "")))
    c_local wt `wt'
    c_local opts `opts'
end
