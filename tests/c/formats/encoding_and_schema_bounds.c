#undef NDEBUG
#include <assert.h>
#include <errno.h>
#include <string.h>
#include "formats/ctools_dta_schema.c"
#include "ctools_utf8.h"
#include "io/parquet_export.c"
#ifdef _OPENMP
#include <omp.h>
#endif
static ST_plugin host;
ST_plugin *_stata_ = &host;
static ST_int long_length(ST_int var, ST_int obs)
{
    assert(var == 1 && obs >= 1 && obs <= 10000);
#ifdef _OPENMP
    assert(!omp_in_parallel());
#endif
    return 5;
}
static ST_int long_bytes(ST_int var, ST_int obs, char *out, ST_int capacity)
{
    assert(long_length(var, obs) == 5 && capacity >= 6);
    memcpy(out, "hello", 6);
    return 5;
}
static void strl_host_thread(void)
{
    host.sdatalen = long_length;
    host.strldata = long_bytes;
    cpq_strl data = {0};
    assert(!read_strl(1, NULL, 1, 0, 10000, 4, &data));
    for (size_t i=0; i<10000; i++)
        assert(data.len[i] == 5 && !strcmp(data.ptr[i], "hello"));
    strl_free(&data);
}
#ifdef _WIN32
#include "io/cio_iconv_win.h"
static void malformed_dbcs(void)
{
    const char *names[] = {"big5", "shift_jis", "gbk", "euc-kr"};
    const unsigned char leads[] = {0xfc, 0xfc, 0xfc, 0xa1};
    const char endings[] = {',', '"', '\t', '\n', '\r'};
    for (size_t j=0; j<4; j++) {
        iconv_t converter = iconv_open("UTF-8", names[j]);
        assert(converter != (iconv_t)-1);
        for (size_t k=0; k<sizeof(endings); k++) {
            char source[] = {'a', (char)leads[j], endings[k], 'b'};
            char output[64] = {0}, *in=source, *out=output;
            size_t left=sizeof(source), room=sizeof(output);
            while (left) {
                if (iconv(converter, &in, &left, &out, &room) != (size_t)-1) break;
                assert(errno == EILSEQ || errno == EINVAL);
                in++; left--;
            }
            assert(out-output == 3 && output[0]=='a' && output[1]==endings[k] && output[2]=='b');
        }
        iconv_close(converter);
    }
}
#endif
static void damaged_map(void)
{
    const char *path = SCHEMA_DTA_PATH;
    ctools_dta_schema source, parsed;
    char msg[512];
    ctools_dta_schema_init(&source);
    ctools_dta_schema_init(&parsed);
    assert(!ctools_dta_schema_write(path, &source, msg, sizeof(msg)));
    FILE *f = fopen(path, "r+b");
    assert(f);
    unsigned char head[512];
    size_t n = fread(head, 1, sizeof(head), f), at;
    for (at=0; at+5<n && memcmp(head+at, "<map>", 5); at++);
    assert(at+5+14*8 <= n);
    unsigned char invalid[8];
    for (int test=0; test<2; test++) {
        memset(invalid, test ? 255 : 0, sizeof(invalid));
        assert(!fseek(f, (long)(at+5+2*8), SEEK_SET));
        assert(fwrite(invalid, 1, sizeof(invalid), f)==sizeof(invalid));
        assert(!fflush(f));
        assert(ctools_dta_schema_read(path, &parsed, msg, sizeof(msg))==610);
        assert(strstr(msg,"damaged header"));
    }
    assert(!fclose(f));
    assert(!remove(path));
    ctools_dta_schema_free(&source);
    ctools_dta_schema_free(&parsed);
}
int main(void)
{
    damaged_map();
    strl_host_thread();
    /* IMP-07: a corrupt map cannot underflow the remaining-length check. */
    unsigned char bytes[2] = {0};
    schema_cursor c = {bytes, sizeof(bytes), SIZE_MAX, 0};
    assert(schema_take(&c, 1) == NULL && c.bad);
    c = (schema_cursor){bytes, sizeof(bytes), sizeof(bytes)+1, 0};
    assert(schema_take(&c, 0) == NULL && c.bad);
    assert(ctools_utf8_valid("\xf0\x9f\x90\x88", 4));
    assert(!ctools_utf8_valid("\xed\xa0\x80", 3));
#ifdef _WIN32
    malformed_dbcs();
#endif
    puts("encoding_and_schema_bounds: ok");
    return 0;
}
