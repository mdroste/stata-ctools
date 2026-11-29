/* The Parquet page decoder rejects short pages and absent values. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#ifdef NDEBUG
#error These checks require assertions
#endif
#include <assert.h>
#include "io/parquet_decode.c"
/* The page decoder test must never enter file/page I/O or decompression. */
int pq_page_header(const uint8_t *p, size_t n, pq_page *h, size_t *used) {
    (void)p; (void)n; (void)h; (void)used; abort();
}
const char *pq_decompress(int codec, const uint8_t *src, size_t n, uint8_t *dst, size_t out) {
    (void)codec; (void)src; (void)n; (void)dst; (void)out; abort();
}
int main(void) {
    /* Independently encoded DELTA_BINARY_PACKED headers: block=128,
       miniblocks=4, count, first=0; no delta payload for count <= 1. */
    for (int width = 0; width <= 1; width++) {
        for (int count = 0; count <= 3; count++) {
            uint8_t bad[] = {0x80, 1, 4, (uint8_t)count, 0};
            pq_vals v = {0};
            if (count == 2) continue;
            assert(delta_strings(bad, sizeof(bad), &v, 2, 1, width) != 0);
            vals_free(&v);
        }
        /* One value, zero prefix, one-byte suffix 'a'. */
        const uint8_t good[] = {0x80,1,4,1,0, 0x80,1,4,1,2, 'a'};
        pq_vals v = {0};
        assert(delta_strings(good, sizeof(good), &v, 1, 1, width) == 0);
        assert(v.count == 1);
        assert(width ? v.fixed[0] == 'a' : v.strs[0].n == 1 && v.strs[0].p[0] == 'a');
        vals_free(&v);
    }
    pq_values out = {0};
    pq_field fd = {0};
    pq_vals absent = {0};
    fd.arrow = PA_UTF8; fd.physical = PQ_BYTE_ARRAY;
    assert(emit(&out, &fd, SIZE_MAX, &absent, 0) != 0);
    absent.count = 1;
    assert(emit(&out, &fd, SIZE_MAX, &absent, 0) != 0);
    fd.physical = PQ_FLBA;
    assert(emit(&out, &fd, SIZE_MAX, &absent, 0) != 0);
    return 0;
}
