/* HDFE state cleanup frees every per-thread buffer slot it allocated. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
/* cppmlhdfe's wild-bootstrap evaluators lower num_threads after allocating
 * their buffers; cleanup used to free only the first num_threads slots. */
#include "../support/alloc.h"
#include "stplugin.h"
static ST_plugin mock;
ST_plugin *_stata_ = &mock;
#include "ctools_hdfe_utils.c"

static void build(HDFE_State *S, ST_int threads)
{
    memset(S, 0, sizeof(*S));
    S->G = 2;
    S->N = 12;
    S->num_threads = threads;
    S->factors = (FE_Factor *)calloc(2, sizeof(FE_Factor));
    assert(S->factors);
    for (ST_int g = 0; g < 2; g++) {
        S->factors[g].num_levels = 3 + g;
        S->factors[g].counts = (ST_double *)malloc((size_t)(3 + g) * sizeof(ST_double));
        assert(S->factors[g].counts);
        for (ST_int l = 0; l < 3 + g; l++)
            S->factors[g].counts[l] = 2;
    }
}

int main(void)
{
    for (int cg = 0; cg < 2; cg++) {
        for (ST_int lowered = 1; lowered <= 4; lowered++) {
            HDFE_State S;
            build(&S, 4);
            assert(ctools_hdfe_alloc_buffers_ex(&S, 0, 8, cg) == 0);
            assert(S.buffer_threads == 4);
            if (!cg) /* lazy vectors, filled later for every slot */
                for (ST_int t = 0; t < 4; t++) {
                    S.thread_cg_r[t] = (ST_double *)malloc(12 * sizeof(ST_double));
                    S.thread_cg_u[t] = (ST_double *)malloc(12 * sizeof(ST_double));
                    S.thread_cg_v[t] = (ST_double *)malloc(12 * sizeof(ST_double));
                }
            S.num_threads = lowered; /* as restricted_fit() does */
            ctools_hdfe_state_cleanup(&S);
            assert(alive == 0);
            assert(S.buffer_threads == 0);
        }
        /* The column cap still bounds the slots */
        HDFE_State S;
        build(&S, 6);
        assert(ctools_hdfe_alloc_buffers_ex(&S, 0, 2, cg) == 0);
        assert(S.num_threads == 2 && S.buffer_threads == 2);
        ctools_hdfe_state_cleanup(&S);
        assert(alive == 0);
    }
    /* Every allocation failure leaves nothing behind after cleanup */
    int allocations;
    {
        HDFE_State S;
        build(&S, 3);
        calls = 0;
        fail_at = 0;
        assert(ctools_hdfe_alloc_buffers(&S, 0, 8) == 0);
        allocations = calls;
        ctools_hdfe_state_cleanup(&S);
        assert(alive == 0);
    }
    for (int f = 1; f <= allocations; f++) {
        HDFE_State S;
        fail_at = 0;
        build(&S, 3);
        calls = 0;
        fail_at = f;
        int rc = ctools_hdfe_alloc_buffers(&S, 0, 8);
        fail_at = 0;
        S.num_threads = 1;
        ctools_hdfe_state_cleanup(&S);
        assert(alive == 0);
        (void)rc;
    }
    printf("state buffers: %d allocation failures\n", allocations);
    return 0;
}
