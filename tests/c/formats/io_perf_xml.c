/* XLSX XML fast paths against the general parser. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include <assert.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#include "stplugin.h"
static ST_plugin mock;
ST_plugin *_stata_=&mock;
#include "cimport/cimport_xlsx.c"

static void check(const char *attrs, const char *body, int type,
                  double value, const char *text) {
    char xml[2048];
    int n=snprintf(xml,sizeof(xml),"<c r=\"A1\" %s>%s</c>",attrs,body);
    assert(n>0 && n<(int)sizeof(xml));
    /* Every prefix is separately allocated: ASan checks the bounded lookahead. */
    for (int length=0;length<=n;length++) {
        char *input=malloc(length ? (size_t)length : 1);
        assert(input);memcpy(input,xml,(size_t)length);
        XLSXContext x; xlsx_context_init(&x);
        if (type==XLSX_CELL_SHARED_STRING) {
            const char *sst="<sst><si><t>zero</t></si><si><t>one</t></si><si><t>two</t></si><si><t>three</t></si></sst>";
            assert(xlsx_parse_shared_strings_buf(&x,sst,strlen(sst))==0);
        }
        assert(xlsx_cm_reserve(&x,1,1));
        xlsx_scan_local loc; xlsx_scan_local_init(&loc);
        loc.arena=&x.parse_arena;loc.grow=&x;
        const char *end=input+length;
        const char *gt=length ? xlsx_markup_end(input,end) : NULL;
        int prev=-1;
        const char *after=gt ? xlsx_scan_cell(&x,&loc,input+2,gt,end,1,false,&prev,false) : NULL;
        if (length==n) {
            assert(after==end && !loc.failed && !loc.invalid);
            assert(x.cm_types[0][0]==type);
            if (text) {
                const char *parsed=NULL;memcpy(&parsed,&x.cm_numeric[0][0],sizeof(parsed));
                assert(parsed && !strcmp(parsed,text));
            } else if (type!=XLSX_CELL_EMPTY) assert(x.cm_numeric[0][0]==value);
        }
        xlsx_context_free(&x);free(input);
    }
}
int main(void) {
    uint64_t bits=UINT64_C(0x7fe0000000000000);memcpy(&mock.missval,&bits,8);
    /* Each compact form also has a general-parser equivalent. */
    const char *values[]={"1.25", "-0.00025", "1e20", "1,5", " 2 ", "NaN", ""};
    double numbers[]={1.25,-0.00025,1e20,1,2,0,0};
    for (int i=0;i<7;i++) {
        char compact[128], general[128];
        snprintf(compact,sizeof(compact),"<v>%s</v>",values[i]);
        snprintf(general,sizeof(general),"<v>%s</v> ",values[i]);
        int type=i<5?XLSX_CELL_NUMBER:XLSX_CELL_EMPTY;
        check("",compact,type,numbers[i],NULL);check("",general,type,numbers[i],NULL);
    }
    check("t=\"inlineStr\"","<is><t>A&amp;B&lt;C</t></is>",XLSX_CELL_STRING,0,"A&B<C");
    check("t=\"inlineStr\"","<is><t xml:space=\"preserve\"> A </t></is>",XLSX_CELL_STRING,0," A ");
    check("t=\"inlineStr\"","<is><r><t>first</t></r><r><t>second</t></r></is>",XLSX_CELL_STRING,0,"first");
    check("t=\"s\"","<v>3</v>",XLSX_CELL_SHARED_STRING,3,NULL);
    check("t=\"b\"","<v>1</v>",XLSX_CELL_BOOLEAN,1,NULL);
    check("t=\"e\"","<v>#N/A</v>",XLSX_CELL_EMPTY,0,NULL);
    check("t=\"str\"","<v>A&amp;B</v>",XLSX_CELL_STRING,0,"A&B");
    check("","<f>SUM(A2:A3)</f><v>12</v>",XLSX_CELL_NUMBER,12,NULL);
    check("","<x:v>42</x:v>",XLSX_CELL_NUMBER,42,NULL);
    check("note='a>b'","<v>7</v><v>8</v>",XLSX_CELL_NUMBER,7,NULL);
    check("t=\"inlineStr\"","<is><t/></is>",XLSX_CELL_EMPTY,0,NULL);
}
