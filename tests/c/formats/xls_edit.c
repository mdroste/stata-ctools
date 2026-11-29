/* XLS edits keep strings, formulas, OLE streams and record bounds. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include <assert.h>
#include <string.h>
#include "stplugin.h"
ST_plugin *_stata_;
void ctools_error(const char *command,const char *format,...){(void)command;(void)format;}
#include "io/cexport_xls.c"
static FILE *book(const char *text,unsigned row,unsigned col,int formula) {
    FILE *f=tmpfile();assert(f);assert(!bof(f,0));
    unsigned char b[32]={0};b[6]=4;b[7]=1;
    for(int i=0;i<4;i++)put16(b+8+2*i,"Data"[i]);
    long bound=ftell(f)+4;assert(!record(f,0x85,b,16));
    memset(b,0,sizeof(b));for(int i=0;i<3;i++)assert(!record(f,0xe0,b,20));
    xls_sst s={0};s.file=f;s.first=1;s.length=8;put32(s.data,1);put32(s.data+4,1);
    assert(!sst_string(&s,text));assert(!sst_flush(&s));assert(!record(f,0x0a,NULL,0));
    long offset=ftell(f);put32(b,(uint32_t)offset);assert(!fseek(f,bound,SEEK_SET));
    assert(fwrite(b,1,4,f)==4);assert(!fseek(f,offset,SEEK_SET));assert(!bof(f,1));
    memset(b,0,sizeof(b));put32(b+4,10);put16(b+10,8);assert(!record(f,0x200,b,14));
    assert(!string_cell(f,row,col,0));
    if(formula) {
        memset(b,0,sizeof(b));put16(b,8);put16(b+2,5);
        double value=99;uint64_t bits;memcpy(&bits,&value,8);put64(b+6,bits);
        put16(b+20,3);b[22]=0x1e;put16(b+23,99);assert(!record(f,6,b,25));
    }
    assert(!record(f,0x0a,NULL,0));return f;
}
int main(int argc,char **argv) {
    assert(argc==2);char path[4096],edited[4096];
    snprintf(path,sizeof(path),"%s/base.xls",argv[1]);snprintf(edited,sizeof(edited),"%s/edit.xls",argv[1]);
    char *a=malloc(24001),*b=malloc(40001);assert(a&&b);
    for(int i=0;i<12000;i++){a[2*i]=(char)0xce;a[2*i+1]=(char)0xa9;}a[24000]=0;
    memset(b,'q',40000);b[20000]=0;
    FILE *old=book(a,0,0,1),*fresh=book(b,1,1,0),*out=fopen(path,"wb");assert(out);
    size_t bytes=(size_t)ftell(old);assert(!compound(out,old,bytes));assert(!fclose(out));fclose(old);
    /* Install an unrelated OLE stream in a spare directory slot/sector. */
    out=fopen(path,"r+b");assert(out);assert(!fseek(out,0,SEEK_END));long length=ftell(out);
    unsigned char *raw=malloc((size_t)length+512);assert(raw);rewind(out);assert(fread(raw,1,length,out)==(size_t)length);
    unsigned sector=(unsigned)length/512-1, fatsector=xe32(raw+76),dirsector=xe32(raw+48);
    directory_entry(raw+512*(1+dirsector)+256,"Object",2,UINT32_MAX,sector,512);
    put32(raw+512*(1+dirsector)+128+72,2);put32(raw+512*(1+fatsector)+sector*4,0xfffffffe);
    memset(raw+length,0x5a,512);rewind(out);assert(fwrite(raw,1,length+512,out)==(size_t)length+512);fclose(out);
    FILE *result=NULL;xlsWorkBook *wb=NULL;assert(!xe_edit(path,"Data",1,0,1,1,1,1,fresh,&result,&wb));
    out=fopen(edited,"wb");assert(out);assert(!xe_compound(out,path,wb,result,(size_t)ftell(result)));fclose(out);
    fclose(result);fclose(fresh);xls_close_WB(wb);
    xls_error_t error;wb=xls_open_file(edited,"UTF-8",&error);assert(wb);
    xlsWorkSheet *ws=xls_getWorkSheet(wb,0);assert(ws && !xls_parseWorkSheet(ws));
    assert(!strcmp(xls_cell(ws,0,0)->str,a));assert(!strcmp(xls_cell(ws,1,1)->str,b));
    assert(xls_cell(ws,8,5)->d==99);xls_close_WS(ws);xls_close_WB(wb);
    out=fopen(edited,"rb");assert(out);assert(!fseek(out,length,SEEK_SET));
    unsigned char preserved[512];assert(fread(preserved,1,512,out)==512);assert(!memcmp(preserved,raw+length,512));fclose(out);
    for(size_t n=0;n<20;n++) {size_t pos=0;xe_record r;unsigned char bad[20]={0};put16(bad+2,8225);assert(!xe_next(bad,n,&pos,&r));}
    /* An embedded chart substream (nested BOF..EOF) in the edited sheet is
     * copied verbatim; new cells join the cell table before it, and WINDOW2
     * and the sheet's own EOF remain. */
    unsigned char chart[80];size_t clen=0;
    {
        unsigned char body[16]={0};put16(body,0x600);put16(body+2,0x20);put16(body+4,0xdbb);put16(body+6,1997);
        put16(chart,0x809);put16(chart+2,16);memcpy(chart+4,body,16);clen=20;
        unsigned char dims[14]={0};put32(dims+4,3);put16(dims+10,1);
        put16(chart+clen,0x200);put16(chart+clen+2,14);memcpy(chart+clen+4,dims,14);clen+=18;
        unsigned char cell[14]={0};put16(cell,1);double v=42;uint64_t bits;memcpy(&bits,&v,8);put64(cell+6,bits);
        put16(chart+clen,0x203);put16(chart+clen+2,14);memcpy(chart+clen+4,cell,14);clen+=18;
        put16(chart+clen,0x0a);put16(chart+clen+2,0);clen+=4;
    }
    FILE *plain=book(a,0,0,0);long plen=ftell(plain);unsigned char *pbytes=malloc((size_t)plen+128);assert(pbytes);
    rewind(plain);assert(fread(pbytes,1,(size_t)plen,plain)==(size_t)plen);fclose(plain);
    FILE *charted=tmpfile();assert(charted);
    assert(fwrite(pbytes,1,(size_t)plen-4,charted)==(size_t)plen-4);assert(fwrite(chart,1,clen,charted)==clen);
    unsigned char w2[18]={0};put16(w2,0x6b6);assert(!record(charted,0x23e,w2,18));assert(!record(charted,0x0a,NULL,0));
    free(pbytes);
    char chartpath[4096],chartedit[4096];
    snprintf(chartpath,sizeof(chartpath),"%s/chart.xls",argv[1]);snprintf(chartedit,sizeof(chartedit),"%s/chart_edit.xls",argv[1]);
    out=fopen(chartpath,"wb");assert(out);assert(!compound(out,charted,(size_t)ftell(charted)));fclose(out);fclose(charted);
    fresh=book(b,1,3,0);result=NULL;wb=NULL;
    assert(!xe_edit(chartpath,"Data",1,0,1,3,1,1,fresh,&result,&wb));
    size_t rlen;unsigned char *rbytes=xe_file(result,&rlen);assert(rbytes);
    const unsigned char *kept=memmem(rbytes,rlen,chart,clen);assert(kept);
    size_t pos=0,sheetpos=0;xe_record rec;
    while(xe_next(rbytes,rlen,&pos,&rec)) if(rec.id==0x85){sheetpos=xe32(rec.data);break;}
    pos=sheetpos;int depth=0,cell_at=-1,nested_at=-1,window_at=-1,eof_at=-1,index=0;
    while(xe_next(rbytes,rlen,&pos,&rec)) {
        if(rec.id==0x809 && ++depth==2) nested_at=index;
        if(depth==1 && rec.id==0xfd && xe16(rec.data)==1 && xe16(rec.data+2)==3) cell_at=index;
        if(depth==1 && rec.id==0x23e) window_at=index;
        if(rec.id==0x0a && --depth==0){eof_at=index;break;}
        index++;
    }
    assert(cell_at>=0 && nested_at>cell_at && window_at>nested_at && eof_at>window_at && pos==rlen);
    assert(rbytes+sheetpos<kept);free(rbytes);
    out=fopen(chartedit,"wb");assert(out);assert(!xe_compound(out,chartpath,wb,result,rlen));fclose(out);
    fclose(result);fclose(fresh);xls_close_WB(wb);
    wb=xls_open_file(chartedit,"UTF-8",&error);assert(wb);ws=xls_getWorkSheet(wb,0);assert(ws && !xls_parseWorkSheet(ws));
    assert(!strcmp(xls_cell(ws,0,0)->str,a));assert(!strcmp(xls_cell(ws,1,3)->str,b));xls_close_WS(ws);xls_close_WB(wb);
    /* Only the Workbook stream libxls read moves: a Workbook inside an embedded
     * storage (MBD00000001) keeps its start, size and sectors. */
    char embedpath[4096],embededit[4096];
    snprintf(embedpath,sizeof(embedpath),"%s/embed.xls",argv[1]);snprintf(embededit,sizeof(embededit),"%s/embed_edit.xls",argv[1]);
    old=book(a,0,0,0);out=fopen(embedpath,"wb");assert(out);assert(!compound(out,old,(size_t)ftell(old)));fclose(out);fclose(old);
    out=fopen(embedpath,"r+b");assert(out);assert(!fseek(out,0,SEEK_END));length=ftell(out);
    free(raw);raw=malloc((size_t)length+512);assert(raw);rewind(out);assert(fread(raw,1,length,out)==(size_t)length);
    sector=(unsigned)length/512-1;fatsector=xe32(raw+76);dirsector=xe32(raw+48);
    directory_entry(raw+512*(1+dirsector)+256,"MBD00000001",1,3,0xfffffffe,0);
    directory_entry(raw+512*(1+dirsector)+384,"Workbook",2,UINT32_MAX,sector,512);
    put32(raw+512*(1+dirsector)+128+72,2);put32(raw+512*(1+fatsector)+sector*4,0xfffffffe);
    memset(raw+length,0x6b,512);rewind(out);assert(fwrite(raw,1,length+512,out)==(size_t)length+512);fclose(out);
    fresh=book(b,1,1,0);result=NULL;wb=NULL;assert(!xe_edit(embedpath,"Data",1,0,1,1,1,1,fresh,&result,&wb));
    out=fopen(embededit,"wb");assert(out);assert(!xe_compound(out,embedpath,wb,result,(size_t)ftell(result)));fclose(out);
    fclose(result);fclose(fresh);xls_close_WB(wb);
    out=fopen(embededit,"rb");assert(out);assert(!fseek(out,0,SEEK_END));long elen=ftell(out);
    unsigned char *edited_raw=malloc((size_t)elen);assert(edited_raw);rewind(out);assert(fread(edited_raw,1,(size_t)elen,out)==(size_t)elen);fclose(out);
    const unsigned char *entries=edited_raw+512*(1+xe32(edited_raw+48));
    assert(xe32(entries+128+116)==(uint32_t)length/512 && xe32(entries+384+116)==sector && xe32(entries+384+120)==512);
    assert(!memcmp(edited_raw+length,raw+length,512));
    wb=xls_open_file(embededit,"UTF-8",&error);assert(wb);ws=xls_getWorkSheet(wb,0);assert(ws && !xls_parseWorkSheet(ws));
    assert(!strcmp(xls_cell(ws,1,1)->str,b));xls_close_WS(ws);xls_close_WB(wb);free(edited_raw);
    /* A 1904 workbook shifts only date-styled numbers: style codes 1-4 are
     * dates, 5-9 number formats; every code is relocated past old styles. */
    for(unsigned code=0;code<CEXPORT_STYLE_COUNT;code++) {
        unsigned char cell[14]={0};put16(cell+4,code);double v=40000;uint64_t bits;memcpy(&bits,&v,8);put64(cell+6,bits);
        xe_record r={0};r.id=0x203;r.len=14;r.data=cell;
        FILE *f=tmpfile();assert(f);assert(!xe_new_cell(f,&r,0,21,NULL,0,1));
        unsigned char back[18];rewind(f);assert(fread(back,1,18,f)==18);fclose(f);
        memcpy(&bits,back+10,8);memcpy(&v,&bits,8);
        assert(xe16(back+8)==21+code && v==(CEXPORT_STYLE_IS_DATE(code)?40000-1462:40000));
    }
    free(raw);free(a);free(b);return 0;
}
