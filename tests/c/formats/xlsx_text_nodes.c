/* XLSX shared and inline strings: truncated XML, CDATA, comments and escapes. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include <assert.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "stplugin.h"
static ST_plugin mock;
ST_plugin *_stata_ = &mock;
double ctools_timer_seconds(void) { return 0; }
#include "formats/xlsx_zip.c"
#include "cimport/cimport_xlsx.c"
static void text_case(const char *xml, const char *expected) {
    XLSXContext ctx;
    xlsx_context_init(&ctx);
    assert(xlsx_scan_buffer(&ctx,xml,strlen(xml)) == 0);
    assert(ctx.cm_types[0][0] == XLSX_CELL_STRING);
    uintptr_t p; memcpy(&p,&ctx.cm_numeric[0][0],sizeof(p));
    assert(!strcmp((const char *)p,expected));
    xlsx_context_free(&ctx);
}
int main(void) {
    uint64_t missing=UINT64_C(0x7fe0000000000000);memcpy(&mock.missval,&missing,8);
    const char *sst="<sst><si><t>first</t></si><si><t>second";
    XLSXContext ctx;xlsx_context_init(&ctx);
    assert(xlsx_parse_shared_strings_buf(&ctx,sst,strlen(sst)) != 0);
    assert(ctx.num_shared_strings == 0);
    xlsx_context_free(&ctx);
    const char *styles="<styleSheet><cellXfs><xf numFmtId='14'/>";
    xlsx_context_init(&ctx);
    assert(xlsx_parse_styles_buf(&ctx,styles,strlen(styles)) != 0);
    xlsx_context_free(&ctx);
    text_case("<worksheet><sheetData><row r='1'><c r='A1' t='inlineStr'><is><t><![CDATA[customer &amp; name]]></t></is></c></row></sheetData></worksheet>","customer &amp; name");
    text_case("<worksheet><sheetData><row r='1'><c r='A1' t='inlineStr'><is><t>before<!-- > < -->after</t></is></c></row></sheetData></worksheet>","beforeafter");
    text_case("<worksheet><sheetData><row r='1'><c r='A1' t='inlineStr'><is><t>a_x000D_b_x005F_x0041_</t></is></c></row></sheetData></worksheet>","a_x000D_b_x005F_x0041_");
    const char *clocks = "<worksheet><sheetData><row r='1'><c r='A1' t='d'><v>12:30:27.123</v></c>"
                         "<c r='B1' t='d'><v>16:58:00</v></c><c r='C1' t='d'><v>24:01:00</v></c>"
                         "<c r='D1' t='d'><v>10:00</v></c></row></sheetData></worksheet>";
    for (int system = 0; system <= 1; system++) {
        xlsx_context_init(&ctx);
        ctx.date1904 = system;
        assert(xlsx_scan_buffer(&ctx, clocks, strlen(clocks)) == 0);
        assert(ctx.cm_types[0][0] == XLSX_CELL_DATETIME && cio_excel_time_only(ctx.cm_formats[0][0]));
        assert(llround(ctx.cm_numeric[0][0] * 86400000) == 45027123);
        assert(llround(ctx.cm_numeric[1][0] * 86400000) == 61080000);
        assert(ctx.cm_types[2][0] == XLSX_CELL_EMPTY);
        assert(llround(ctx.cm_numeric[3][0] * 86400000) == 36000000);
        xlsx_context_free(&ctx);
    }
    const char *sst2="<sst><si><t><![CDATA[customer &amp; name]]></t></si></sst>";
    xlsx_context_init(&ctx);assert(xlsx_parse_shared_strings_buf(&ctx,sst2,strlen(sst2))==0);
    assert(!strcmp(ctx.shared_strings[0],"customer &amp; name"));xlsx_context_free(&ctx);
    char escaped[]="_xD83D__xDE00_";
    assert(xlsx_decode_ooxml(escaped,strlen(escaped))==4);
    assert(!strcmp(escaped,"\xf0\x9f\x98\x80"));
    /* A sheet large enough for the parallel scan whose comment, inside the
     * last value of row 2, holds a literal <row r="3">: a chunk boundary
     * found there must not drop B2 (the chunk falls back to the serial scan). */
    {
        const size_t pad = 400000;
        char *xml = malloc(pad + 8192);
        assert(xml);
        size_t n = (size_t)sprintf(xml, "<worksheet><sheetData><row r=\"1\"><c r=\"A1\"><v>1</v></c>"
                                        "<c r=\"B1\"><v>2</v></c></row><row r=\"2\"><c r=\"A2\"><v>7</v></c>"
                                        "<c r=\"B2\"><v>5<!--");
        memset(xml + n, 'x', pad);
        n += pad;
        n += (size_t)sprintf(xml + n, "<row r=\"3\">--></v></c></row>");
        for (int r = 3; r < 60; r++)
            n += (size_t)sprintf(xml + n, "<row r=\"%d\"><c r=\"A%d\"><v>%d</v></c><c r=\"B%d\"><v>%d</v></c></row>",
                                 r, r, r, r, r * 10);
        n += (size_t)sprintf(xml + n, "</sheetData></worksheet>");
        /* four workers: the chunk targets fall inside the comment */
        ctools_destroy_global_pool();
        ctools_set_max_threads(4);
        XLSXContext cx;
        xlsx_context_init(&cx);
        assert(xlsx_scan_buffer(&cx, xml, n) == 0);
        assert(cx.cm_types[1][1] == XLSX_CELL_NUMBER && cx.cm_numeric[1][1] == 5.0);
        assert(cx.cm_types[1][58] == XLSX_CELL_NUMBER && cx.cm_numeric[1][58] == 590.0);
        xlsx_context_free(&cx);
        free(xml);
    }
    ctools_destroy_global_pool();puts("xlsx XML text passed");return 0;
}
