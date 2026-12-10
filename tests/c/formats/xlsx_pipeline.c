/* ctools-test: own-includes. Bounded XML compression preserves every byte. */
#include <assert.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "stplugin.h"
static ST_plugin mock;
ST_plugin *_stata_ = &mock;
static ST_boolean missing(double value) { return value >= mock.missval; }
static size_t threshold;
#define XLSX_PIPELINE_THRESHOLD threshold
#include "cexport/cexport_xlsx.c"
#include "ctools_text.c"
#include "formats/excel_address.c"

int main(void)
{
    uint64_t bits = UINT64_C(0x7fe0000000000000);
    memcpy(&mock.missval, &bits, 8); mock.ismissing = missing;
    unsigned char bytes[4097];
    for (size_t i=0; i<sizeof(bytes); i++) bytes[i]=(unsigned char)(i*73+i/17);
    for (size_t n=0; n<=sizeof(bytes); n++) {
        size_t split=n/3;
        uint32_t left=libdeflate_crc32(0,bytes,split);
        uint32_t right=libdeflate_crc32(0,bytes+split,n-split);
        assert(xlsx_crc_join(left,right,n-split)==libdeflate_crc32(0,bytes,n));
    }
    enum { N=25000 };
    double *numbers=malloc(N*sizeof(double));
    char **text=malloc(N*sizeof(char *));
    char *longtext=malloc(32768);
    assert(numbers && text && longtext);
    memset(longtext,'&',32767);longtext[32767]=0;
    for (int i=0;i<N;i++) {
        numbers[i]=i%17 ? (i-1000)/8.0 : SV_missval;
        text[i]=i%31 ? (i%2 ? " short & é text " : "") : longtext;
    }
    stata_variable vars[2]={0};
    vars[0].data.dbl=numbers; vars[1].data.str=text;
    ctools_filtered_data data={0}; data.data.vars=vars; data.data.nvars=2;
    XLSXExportContext ctx; xlsx_context_init(&ctx);
    int types[2]={1,0}; unsigned char dates[2]={1,0}; char *names[2]={"number","text"};
    ctx.nvars=2; ctx.vartypes=types; ctx.date_cols=dates; ctx.varnames=names; ctx.firstrow=true;
    const size_t sizes[]={0,1,1001,N};
    for (int threads=1;threads<=4;threads+=3) {
        ctools_set_max_threads(threads);
        for (size_t k=0;k<sizeof(sizes)/sizeof(*sizes);k++) {
            data.data.nobs=sizes[k];
            xlsx_worksheet_segments plain, packed;
            threshold=(size_t)1<<30;
            assert(xlsx_gen_worksheet_segments(&ctx,&data,&plain,true));
            threshold=1;
            /* Editing an existing workbook needs the raw XML whatever the size */
            xlsx_worksheet_segments edit;
            assert(xlsx_gen_worksheet_segments(&ctx,&data,&edit,false));
            assert(!edit.packed && edit.total_size==plain.total_size &&
                   edit.num_segments==plain.num_segments);
            for(size_t j=0;j<plain.num_segments;j++)
                assert(edit.segments[j].len==plain.segments[j].len &&
                       !memcmp(edit.segments[j].data,plain.segments[j].data,plain.segments[j].len));
            xlsx_segments_free(&edit);
            assert(xlsx_gen_worksheet_segments(&ctx,&data,&packed,true));
            uint8_t *compressed; size_t compressed_size, raw_size; uint32_t crc;
            assert(xlsx_compress_parallel(&packed,&compressed,&compressed_size,&raw_size,&crc));
            assert(raw_size==plain.total_size);
            char *decoded=malloc(raw_size); assert(decoded);
            assert(tinfl_decompress_mem_to_mem(decoded,raw_size,compressed,compressed_size,0)==raw_size);
            size_t at=0;
            for(size_t j=0;j<plain.num_segments;j++) {
                assert(!memcmp(decoded+at,plain.segments[j].data,plain.segments[j].len));
                at+=plain.segments[j].len;
            }
            assert(crc==libdeflate_crc32(0,decoded,raw_size));
            free(decoded);free(compressed);xlsx_segments_free(&packed);xlsx_segments_free(&plain);
        }
    }
    ctools_destroy_global_pool();free(numbers);free(text);free(longtext);
    puts("PASS bounded worksheet compression, CRC composition, and XML identity");
}
