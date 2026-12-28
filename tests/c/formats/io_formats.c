/* Binary format codecs: truncated files, failed stores and cache cleanup. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include <assert.h>
#include <stdio.h>
#include <stdarg.h>
#include <stdint.h>
#include <string.h>
#include "stplugin.h"
#include "ctools_threads.h"
static ST_plugin mock;
ST_plugin *_stata_=&mock;
static char filename[4096];
static int excel_strings, raw_storage;
static char blobpath[4096];
static int defer_numbers, batched;
static ST_boolean missing(double x){return x>=mock.missval;}
static ST_int poll(void){return 0;}
static ST_retcode macro(char *name,char *out,ST_int capacity){
    if(!strcmp(name,"___cio_filename"))snprintf(out,(size_t)capacity+1,"%s",filename);
    else if(!strcmp(name,"___cio_firstrow"))strcpy(out,"1");
    else if(!strcmp(name,"___cio_allstring") && excel_strings)strcpy(out,"1");
    else if(!strcmp(name,"___cio_defernums") && defer_numbers)strcpy(out,"1");
    else if(!strcmp(name,"___cio_blobpath"))snprintf(out,(size_t)capacity+1,"%s",blobpath);
    else if(!strcmp(name,"___cio_rawstorage") && raw_storage)strcpy(out,"1");
    else out[0]=0;
    return 0;
}
static ST_retcode save(char *name,char *value){
    if(!strcmp(name,"___cio_batched"))batched=!strcmp(value,"1");
    return 0;
}
void ctools_error(const char *command,const char *format,...){(void)command;(void)format;}
#define CIMPORT_BLOB_BLOCK_ROWS 4
#define CIMPORT_BLOB_BLOCK_BYTES UINT64_C(16016)
#include "io/cio.c"
#include "io/cio_context.c"
#include "io/cio_readstat.c"
#include "io/cio_dbf.c"
#include "io/cio_metadata.c"
#include "io/cio_excel.c"
#include "io/cio_xls.c"
#include "io/cio_xlsx.c"
#include "io/cio_xport.c"
#include "io/cio_xpf.c"
#include "io/cio_shp.c"
#include "formats/excel_address.c"
double ctools_timer_seconds(void){return 0;}
static ST_retcode display(char *s){(void)s;return 0;}
static int store_error;
static ST_int vars(void){return cache.nvar;}
static ST_int observations(void){return (ST_int)cache.nobs;}
static ST_boolean isstring(ST_int v){return cache.cols[v-1].is_string;}
static ST_boolean islong(ST_int v){return cache.cols[v-1].binary || cache.cols[v-1].width>2045;}
static ST_retcode checked_store(ST_int v,ST_int i,double value){
    (void)value;assert(v>=1 && v<=cache.nvar && i>=1 && (size_t)i<=cache.nobs);
    return store_error?459:0;
}
static void storage_boundaries(void){
    double values[]={SV_missval,0,SV_missval};
    cio_column col={.numbers=values};
    cio_dataset d={.nobs=3};
    char out[16];
    const struct {double value; const char *type;} cases[]={
        {SV_missval,"byte"},{-127,"byte"},{100,"byte"},{-128,"int"},{101,"int"},
        {-32767,"int"},{32740,"int"},{-32768,"long"},{32741,"long"},
        {-2147483647.0,"long"},{2147483620.0,"long"},{-2147483648.0,"double"},
        {2147483621.0,"double"},{0.5,"double"}};
    for(size_t i=0;i<sizeof(cases)/sizeof(*cases);i++){
        values[1]=cases[i].value;
        assert(!strcmp(cio_storage(&d,&col,out,sizeof(out)),cases[i].type));
    }
    values[1]=10;
    col.force_double=1;
    assert(!strcmp(cio_storage(&d,&col,out,sizeof(out)),"double"));
}
static uint32_t read_u32(FILE *f){
    uint32_t n;
    assert(fread(&n,sizeof(n),1,f)==1);
    return n;
}
/* File-order columns, dense, sparse and all-empty blocks, and a value
 * longer than the block limit. Compare the binary payload byte by byte. */
static void blob_blocks(const char *directory){
    char large[16018], actual[sizeof(large)];
    memset(large,'x',sizeof(large)-1);
    large[sizeof(large)-1]=0;
    char *text[]={"abc",NULL,"df","é",large,"","y"};
    char *binary[]={NULL,NULL,"a\0b",NULL,NULL,"\0\0","\0x"};
    size_t lengths[]={0,0,3,0,0,2,2};
    cio_column cols[]={{.is_string=1,.strings=text,.width=16017},{0},
                       {.is_string=1,.binary=1,.strings=binary,.lengths=lengths}};
    cio_dataset d={.cols=cols,.nvar=3,.nobs=7};
    snprintf(blobpath,sizeof(blobpath),"%s/transfer.bin",directory);
    assert(!cio_blob_file(&d) && batched);
    FILE *f=fopen(blobpath,"rb");assert(f);
    assert(read_u32(f)==3 && read_u32(f)==2 && read_u32(f)==0);
    double region[2];
    assert(fread(region,sizeof(double),1,f)==1 && region[0]==0 && read_u32(f)==0);
    const uint32_t expected[][3]={{4,0,4},{1,0,2},{2,4,0}};
    size_t start=0;
    for(size_t b=0;b<3;b++){
        uint32_t n=read_u32(f);assert(n==expected[b][0]);
        assert(fread(region,sizeof(double),2,f)==2 && region[0]==0 && region[1]==0);
        for(int j=0;j<2;j++){
            uint32_t mode=read_u32(f);assert(mode==expected[b][1+j]);
            if(mode==2)continue;
            uint32_t m=mode==4?read_u32(f):n;
            assert(m<=n && m>0);
            uint32_t index[4],len[4];
            for(uint32_t i=0;i<m;i++){
                index[i]=mode==4?read_u32(f):i+1;
                assert(index[i]>=1 && index[i]<=n);
            }
            for(uint32_t i=0;i<m;i++)len[i]=read_u32(f);
            for(uint32_t i=0;i<m;i++){
                size_t r=start+index[i]-1;
                char *s=j?binary[r]:text[r];
                assert(len[i]==(j?lengths[r]:s?strlen(s):0));
                if(len[i])assert(fread(actual,1,len[i],f)==len[i] && !memcmp(actual,s,len[i]));
            }
        }
        start+=n;
    }
    assert(fgetc(f)==EOF && !ferror(f));fclose(f);remove(blobpath);
    ctools_cancel_request();
    assert(cio_blob_file(&d)==1);
    ctools_cancel_end();
    assert(!fopen(blobpath,"rb"));
    blobpath[0]=0;
    assert(!cio_blob_file(&d) && !batched);
}
static void valid(const char *directory,const char *file,const char *kind,int columns,size_t rows){
    snprintf(filename,sizeof(filename),"%s/%s",directory,file);
    assert(cio_scan(&cache, kind)==0);assert(cache.nvar==columns && cache.nobs==rows);
    for(int i=0;i<cache.nvar;i++)
        assert((cache.cols[i].lengths!=NULL)==cache.cols[i].binary);
    if(!strcmp(kind,"spss") || !strcmp(kind,"sas")){
        assert(strlen(cache.cols[2].strings[0])==2100);
        assert(cache.cols[2].width==2100);
        char type[40];assert(!strcmp(cio_storage(&cache, &cache.cols[2],type,sizeof(type)),"strL"));
        assert(!strcmp(cache.cols[2].format,"%9s"));
        assert(cio_blob_info(&cache, 3,1,0)==0);assert(cio_blob_info(&cache, 3,1,2101)==198);
        assert(cio_load(&cache)==0);store_error=1;assert(cio_load(&cache)==459);store_error=0;
    }
    cio_cleanup();cio_cleanup();assert(cache.nvar==0 && cache.cols==NULL);
}
int main(int argc,char **argv){
    assert(argc==2);uint64_t bits=UINT64_C(0x7fe0000000000000);memcpy(&mock.missval,&bits,8);
    mock.ismissing=missing;mock.spoutsml=display;mock.spouterr=display;mock.pollstd=poll;mock.macuse=macro;mock.macresave=save;
    mock.nvars=vars;mock.nobs=observations;mock.isstr=isstring;mock.isstrl=islong;
    mock.safestore=checked_store;/* Raw store deliberately NULL. */
    storage_boundaries();
    blob_blocks(argv[1]);
    valid(argv[1],"fixture.zsav","spss",3,3);
    valid(argv[1],"long.sas7bdat","sas",3,3);
    assert(cio_dbf_row_limit(999999999) == 0);
    assert(cio_dbf_row_limit(1000000000) == 0);
    assert(cio_dbf_row_limit(1000000001) == 901);
    assert(cio_dbf_row_limit(INT32_MAX) == 901);
    valid(argv[1],"shape1.shp","shp",4,1);
    valid(argv[1],"multipart.shp","shp",5,5);
    snprintf(filename,sizeof(filename),"%s/raw.v8xpt",argv[1]);
    assert(!cio_scan(&cache, "sasxport8"));assert(cache.nvar==2 && cache.nobs==3);
    char type[40];assert(!strcmp(cio_storage(&cache, &cache.cols[0],type,sizeof(type)),"byte"));
    assert(cache.cols[1].width==3);cio_cleanup();raw_storage=1;
    assert(!cio_scan(&cache, "sasxport8"));assert(cache.cols[1].width==12);
    assert(!strcmp(cio_storage(&cache, &cache.cols[0],type,sizeof(type)),"double"));
    assert(!strcmp(cache.cols[1].format,"%12s"));cio_cleanup();raw_storage=0;
    for(int i=0;i<2;i++) {
        snprintf(filename,sizeof(filename),"%s/display_formats.%s",argv[1],i ? "xlsx" : "xls");
        assert(!cio_scan(&cache, i ? "xlsx" : "xls"));assert(cache.nvar==36 && cache.nobs==4);
        assert(!strcmp(cache.cols[27].format,"%10.0g"));
        assert(cache.cols[27].numbers[0]==44300.5123456);
        assert(cache.cols[35].numbers[0]==44300.5123456);
        assert(!strcmp(cache.cols[4].format,"%tchh:MM_AM"));
        cio_cleanup();excel_strings=1;
        assert(!cio_scan(&cache, i ? "xlsx" : "xls"));
        assert(!strcmp(cache.cols[27].strings[0],"44300.5123456"));
        assert(!strcmp(cache.cols[35].strings[0],"44300.5123456"));
        assert(!strcmp(cache.cols[4].strings[2]," 3:00 AM"));
        cio_cleanup();defer_numbers=1;
        assert(!cio_scan(&cache, i ? "xlsx" : "xls"));
        assert(!cache.cols[27].strings[0] && cache.cols[27].numbers[0]==44300.5123456);
        assert(!cache.cols[35].strings[0] && cache.cols[35].numbers[0]==44300.5123456);
        assert(!cache.cols[27].lengths && !cache.cols[4].lengths);
        assert(!strcmp(cache.cols[4].strings[2]," 3:00 AM"));
        defer_numbers=0;
        cio_cleanup();excel_strings=0;
    }
    ctools_destroy_global_pool();
    const char *files[]={"corrupt.sav","corrupt.dbf","corrupt.shp","corrupt.xls"};
    const char *kinds[]={"spss","dbase","shp","xls"};
    for(int j=0;j<4;j++){
        snprintf(filename,sizeof(filename),"%s/%s",argv[1],files[j]);
        assert(cio_scan(&cache, kinds[j])!=0);cio_cleanup();
    }
    /* Truncated SAS pages and ZSAV blocks must not leave partially allocated
       columns or dangling codec state across repeated import attempts. */
    for(int file=0;file<2;file++){
        char original[4096];snprintf(original,sizeof(original),"%s/%s",argv[1],file?"fixture.zsav":"long.sas7bdat");
        FILE *input=fopen(original,"rb");assert(input);unsigned char bytes[16384];size_t n=fread(bytes,1,sizeof(bytes),input);fclose(input);
        for(size_t length=0;length<n;length+=97){
            snprintf(filename,sizeof(filename),"%s/truncated.bin",argv[1]);FILE *out=fopen(filename,"wb");assert(out);assert(fwrite(bytes,1,length,out)==length);assert(!fclose(out));
            (void)cio_scan(&cache, file?"spss":"sas");cio_cleanup();
        }
    }
    return 0;
}
