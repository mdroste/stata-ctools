/* CSV parsing fast paths. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include <assert.h>
#include <stdio.h>
#include <string.h>
#include <unistd.h>
#include "stplugin.h"
static ST_plugin mock;
ST_plugin *_stata_=&mock;
static char explicit_encoding[40];
static ST_retcode macro(char *key,char *out,ST_int cap) {
    snprintf(out,(size_t)cap+1,"%s",!strcmp(key,"___cimport_encoding_name")?explicit_encoding:"");
    return 0;
}
static ST_retcode display(char *s){(void)s;return 0;}
static ST_int poll(void){return 0;}
double ctools_timer_ms(void){return 0;}
#include "cimport/cimport_impl.c"
#include "cimport/cimport_cache.c"
int main(void) {
    mock.macuse=macro;mock.spoutsml=display;mock.spouterr=display;mock.pollstd=poll;
    uint64_t bits=UINT64_C(0x7fe0000000000000);memcpy(&mock.missval,&bits,8);
    ctools_set_max_threads(1);
    char data[32000]="v1,v2\n";
    for(int i=0;i<1000;i++)strcat(data,"123.456789,-678.901234\n");
    size_t n=strlen(data);
    const char *charset=cimport_detect_charset(data,n);
    assert(!strcmp(charset,"ISO-8859-2"));
    for(int nonascii=0;nonascii<2;nonascii++) {
        if(nonascii)strcpy(data+n,"1,\xa3\n");
        size_t size=strlen(data);
        char path[]="/tmp/ctools-ascii-import-XXXXXX";
        int fd=mkstemp(path);assert(fd>=0);
        assert(write(fd,data,size)==(ssize_t)size);close(fd);
        CImportContext *ctx=cimport_parse_csv(path,',',true,0,false,CIMPORT_BINDQUOTES_LOOSE,
            CIMPORT_NUMTYPE_AUTO,'.',0,CIMPORT_EMPTYLINES_SKIP,20,CIMPORT_ENC_UNKNOWN,NULL,0,NULL,0);
        assert(ctx && !strcmp(ctx->reported_encoding,charset));
        char *expected=NULL;size_t expected_size;
        assert(!cimport_convert_named_to_utf8(data,size,charset,&expected,&expected_size));
        assert(ctx->file_size==expected_size && !memcmp(ctx->file_data,expected,expected_size));
        assert(ctx->total_rows==(size_t)(1000+nonascii));
        if(!nonascii)assert(ctx->converted_data==NULL);
        else assert(ctx->converted_data!=NULL);
        free(expected);cimport_free_context(ctx);
        strcpy(explicit_encoding,"bogus");
        ctx=cimport_parse_csv(path,',',true,0,false,CIMPORT_BINDQUOTES_LOOSE,
            CIMPORT_NUMTYPE_AUTO,'.',0,CIMPORT_EMPTYLINES_SKIP,20,CIMPORT_ENC_UNKNOWN,NULL,0,NULL,0);
        assert(!ctx && g_cimport_parse_status==198);explicit_encoding[0]=0;
        unlink(path);
    }
    ctools_destroy_global_pool();
}
