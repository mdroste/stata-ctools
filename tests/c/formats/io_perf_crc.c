/* The fast CRC-32 against the reference one. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include <assert.h>
#include <stdint.h>
#include <stdlib.h>
#include "vendor/libdeflate/libdeflate.h"
#include "vendor/miniz/miniz.h"
int main(void) {
    unsigned char *data = malloc(100000 + 32);
    assert(data);
    uint32_t state = 95183;
    for (int i=0; i<100032; i++) {
        state ^= state << 13; state ^= state >> 17; state ^= state << 5;
        data[i] = (unsigned char)state;
    }
    assert(libdeflate_crc32(0,"123456789",9)==UINT32_C(0xcbf43926));
    for (int offset=0; offset<32; offset++) {
        for (size_t n=0; n<100000; n=n<128?n+1:n*2+1) {
            uint32_t expected=(uint32_t)mz_crc32(0,data+offset,n);
            assert(libdeflate_crc32(0,data+offset,n)==expected);
            size_t split=n/3;
            uint32_t part=libdeflate_crc32(0,data+offset,split);
            part=libdeflate_crc32(part,data+offset+split,n-split);
            assert(part==expected);
        }
    }
    free(data);
}
