/* cbinscatter reports a failed result-matrix write. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include "cbinscatter/cbinscatter_impl.c"
static ST_retcode scalars(char *s, ST_double d) { (void)s; (void)d; return 0; }
static ST_boolean missing(ST_double d) { return d >= mock.missval; }
static int basis_failure;
static ST_retcode matrix(char *s, ST_int row, ST_int col, ST_double d) {
    (void)s; (void)row; (void)d; return (basis_failure ? !strcmp(s, "__cbinscatter_fit_basis") && col == 5 : col == 4) ? 503 : 0;
}
int main(void) {
    setup(); mock.scalsave = scalars; mock.safematstore = matrix; mock.ismissing = missing;
    BinStats bin = {.n_obs = 3};
    ByGroupResult group = {.num_bins = 1, .bins = &bin};
    BinscatterResults results = {.num_by_groups = 1, .groups = &group};
    BinscatterConfig config = {0};
    assert(store_results(&results, &config) == 503);
    basis_failure = 1;
    double coefs[4] = {1, 2, 0, 0};
    group.fit_order = 1; group.fit_coefs = coefs;
    config.linetype = 1;
    assert(store_results(&results, &config) == 503);
    double rd_coefs[8] = {1, 2, 0, 0, 1, 2, 0, 0}, rd_basis[12] = {0}, rd_stats[4] = {0};
    results.rd_coefs = rd_coefs; results.rd_basis = rd_basis; results.rd_stats = rd_stats;
    config.n_rd = 1;
    assert(store_results(&results, &config) == 503);
    return 0;
}
