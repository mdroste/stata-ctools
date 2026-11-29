#undef NDEBUG
#include <assert.h>
#include <stdio.h>
#include <string.h>
#ifdef _WIN32
#undef SYSTEM
#define SYSTEM STWIN32
#endif
#include "formats/ctools_dta.c"
#include "formats/ctools_output.c"

double ctools_timer_seconds(void) { return 0; }
int ctools_get_max_threads(void) { return 1; }
ctools_persistent_pool *ctools_get_global_pool(void) { return NULL; }
int ctools_worker_attr_init(pthread_attr_t *attr) { return pthread_attr_init(attr); }
int ctools_persistent_pool_submit_batch(ctools_persistent_pool *p, void *(*f)(void *), void *a, size_t n, size_t stride)
{ (void)p; (void)f; (void)a; (void)n; (void)stride; return -1; }
int ctools_persistent_pool_wait(ctools_persistent_pool *p) { (void)p; return 0; }

static int failed_fill(void *ctx, size_t group, int phase, ctools_dta_group *out)
{ (void)ctx; (void)group; (void)phase; (void)out; return 909; }
static void release_group(void *ctx, ctools_dta_group *group) { (void)ctx; (void)group; }

int main(void)
{
    const char *path = "dta-keeps-target.dta";
    FILE *f = fopen(path, "wb");
    assert(f && fwrite("original", 1, 8, f) == 8 && !fclose(f));
    uint64_t starts[] = {0, 1};
    ctools_dta_producer producer = {.ngroups=1, .starts=starts, .fill=failed_fill, .release=release_group};
    ctools_dta_column col = {.name="x", .type=CTOOLS_DTA_DOUBLE, .source=CTOOLS_DTA_SRC_PRODUCER};
    ctools_dta_spec spec;
    ctools_dta_spec_init(&spec);
    spec.nobs = spec.ncols = 1;
    spec.cols = &col;
    spec.producer = &producer;
    spec.threads = 1;
    ctools_dta_result result;
    assert(ctools_dta_write(path, &spec, &result) == 909);
    char bytes[9] = {0};
    f = fopen(path, "rb");
    assert(f && fread(bytes, 1, 9, f) == 8 && !fclose(f));
    assert(!strcmp(bytes, "original"));
    double value = 7;
    spec.producer = NULL;
    col.source = CTOOLS_DTA_SRC_F64;
    col.data = &value;
    assert(ctools_dta_write(path, &spec, &result) == 0);
    f = fopen(path, "rb");
    assert(f && fread(bytes, 1, 9, f) == 9 && !fclose(f));
    assert(!memcmp(bytes, "<stata_dt", 9));
    assert(!remove(path));
    puts("dta_keeps_target_on_failure: ok");
    return 0;
}
