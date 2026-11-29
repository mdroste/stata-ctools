/* Thread limits follow the workspace size. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include "ctools_threads.c"
#include <assert.h>
#include <limits.h>
int main(void) {
    ctools_set_max_threads(INT_MAX);
    assert(ctools_get_max_threads() == CTOOLS_MAX_THREADS);
    assert(ctools_workspace_threads(64, 1, 80000000) == 1);
    assert(ctools_workspace_threads(64, 100, 80000000) == 3);
    assert(ctools_workspace_threads(64, 100, 0) == 64);
    ctools_set_max_threads(2);
    assert(ctools_get_max_threads() == 2);
    ctools_reset_max_threads();
    assert(ctools_get_max_threads() > 0);
    return 0;
}
