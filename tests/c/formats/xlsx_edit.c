/* XLSX edits keep styles, formulas, XML and namespaces. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include <assert.h>
#include <string.h>
#include "stplugin.h"
ST_plugin *_stata_;
#include "cexport/cexport_xlsx.c"
#include "ctools_text.c"
#include "formats/excel_address.c"
static ST_boolean edit_missing(ST_double z){return z>=8.98846567431158e307;}
int main(void) {
    const char *bad_entities[] = {"&bogus;", "&amp", "&", "&#;", "&#x;", "&#6q5;",
        "&#0;", "&#1;", "&#xD800;", "&#xFFFE;", "&#1114112;", "&#999999999999999999999;"};
    char entity_doc[256];
    for (size_t i = 0; i < sizeof(bad_entities) / sizeof(bad_entities[0]); i++) {
        snprintf(entity_doc, sizeof(entity_doc), "<worksheet><v>1%s00</v></worksheet>", bad_entities[i]);
        assert(!xlsx_xml_validate_document(entity_doc, strlen(entity_doc), "worksheet"));
        snprintf(entity_doc, sizeof(entity_doc), "<workbook name='%s'/>", bad_entities[i]);
        assert(!xlsx_xml_validate_document(entity_doc, strlen(entity_doc), "workbook"));
    }
    const char *valid_entities = "<worksheet name='&quot;&apos;&amp;&lt;&gt;'>"
        "<v>&#49;&#x30;&#13;&#x10ffff;</v><![CDATA[&bogus;]]><!-- &bogus; --></worksheet>";
    assert(xlsx_xml_validate_document(valid_entities, strlen(valid_entities), "worksheet"));
    for (size_t n = 0; n < strlen(valid_entities); n++)
        assert(!xlsx_xml_validate_document(valid_entities, n, "worksheet"));
    const char *old = "<x:worksheet xmlns:x=\"http://schemas.openxmlformats.org/spreadsheetml/2006/main\">"
        "<!-- > <row> --> <x:dimension ref='A1:F9'/><x:sheetData>"
        "<x:row r='2' ht='30' customHeight='1'><x:c r='A2' s='8'><x:f>SUM(A1)&gt;0</x:f><x:v>9</x:v></x:c>"
        "<x:c r='B2' s='7'><x:v>3</x:v></x:c><x:c r='F2'><x:is><x:t>old</x:t></x:is></x:c></x:row>"
        "<x:row r='9'><x:c r='F9'><x:v>12</x:v></x:c></x:row></x:sheetData>"
        "<x:mergeCells count='1'><x:mergeCell ref='G10:H10'/></x:mergeCells></x:worksheet>";
    const char *fresh="<worksheet><sheetData><row r='2'><c r='B2' s='1'><v>20</v></c><c r='C2'/></row>"
        "<row r='3'><c r='B3'><is><t>new &amp; text</t></is></c></row></sheetData></worksheet>";
    char *got=xedit_worksheet(old,fresh,1,20);
    /* keepcellfmt keeps old styles, but the fresh date style of B2 wins */
    assert(got && strstr(got,"<c r='B2' s=\"21\">") && strstr(got,"s=\"20\""));
    assert(strstr(got,"<x:c r='A2' s='8'><x:f>SUM(A1)&gt;0</x:f><x:v>9</x:v></x:c>"));
    assert(strstr(got,"<x:c r='F9'><x:v>12</x:v></x:c>"));
    assert(strstr(got,"ht='30' customHeight='1'"));
    assert(strstr(got,"ref=\"A2:F9\"") && strstr(got,"ref='G10:H10'"));
    assert(!strstr(got,"<x:v>3</x:v>")); free(got);
    got=xedit_worksheet(old,fresh,0,20);assert(got && strstr(got,"s=\"21\""));free(got);
    got=xedit_worksheet("<worksheet><sheetData/></worksheet>",fresh,0,0);
    assert(got && strstr(got,"new &amp; text"));free(got);
    xedit_node n;
    const char *entities="<sheet name='A &amp; B &#x3a9;'/>";
    assert(xedit_find(entities,entities+strlen(entities),"sheet",&n));
    got=xedit_attr(&n,"name");assert(got && !strcmp(got,"A & B \xce\xa9"));free(got);
    const char *styles="<styleSheet><numFmts count='1'><numFmt numFmtId='181' formatCode='custom'/></numFmts>"
        "<cellXfs count='1'><xf numFmtId='181' fontId='2' fillId='3'/></cellXfs></styleSheet>";
    unsigned base=99;got=xedit_styles((char*)styles,&base);
    assert(got && base==1 && strstr(got,"numFmtId=\"182\"") && strstr(got,"count=\"12\""));
    assert(strstr(got,"<xf numFmtId='181' fontId='2' fillId='3'/>"));
    /* One appended cell format per style code, in code order */
    {
        const char *order[]={"\"0\"","\"14\"","\"182\"","\"22\"","\"19\"","\"1\"","\"1\"","\"2\"","\"3\"","\"4\"","\"11\""};
        const char *p=strstr(got,"fillId='3'/>");assert(p);
        for(int i=0;i<CEXPORT_STYLE_COUNT;i++){p=strstr(p,"<xf ");assert(p);p=strstr(p,"numFmtId=");assert(p && !strncmp(p+9,order[i],strlen(order[i])));}
        assert(!strstr(p,"<xf "));
    }
    free(got);
    styles="<styleSheet><cellXfs count='0'/></styleSheet>";
    got=xedit_styles((char*)styles,&base);assert(got && base==0 && strstr(got,"count=\"11\""));free(got);
    got=xedit_translate_formula("SUM(A2,$A2,A$2,$A$2,'A2 sheet'!B3,LOG10(A2),\"A2\",Table1[A2],A2:B4)",1,2);
    assert(got && !strcmp(got,"SUM(B4,$A4,B$2,$A$2,'A2 sheet'!C5,LOG10(B4),\"A2\",Table1[A2],B4:C6)"));free(got);
    got=xedit_translate_formula("A1+$A1+A$1+$A$1",-1,-1);
    assert(got && !strcmp(got,"#REF!+#REF!+#REF!+$A$1"));free(got);
    got=xedit_translate_formula("SUM($1:2,A:$B,'A1:A3'!C2,A1:A3!B2)",1,2);
    assert(got && !strcmp(got,"SUM($1:2,A:$B,'A1:A3'!D4,A1:A3!C4)"));free(got);
    const char *shared="<worksheet><sheetData><row r='2'><c r='C2'><f t='shared' ref='C2:C4' si='0'>A2+B2</f><v>5</v></c></row>"
        "<row r='3'><c r='C3'><f t='shared' si='0'/><v>7</v></c></row><row r='4'><c r='C4'><f t='shared' si='0'/><v>9</v></c></row></sheetData></worksheet>";
    const char *overwritten="<worksheet><sheetData><row r='2'><c r='C2'><v>99</v></c></row>"
        "<row r='3'><c r='C3'><f t='shared' si='0'/><v>7</v></c></row><row r='4'><c r='C4'><f t='shared' si='0'/><v>9</v></c></row></sheetData></worksheet>";
    got=xedit_shared_anchors(shared,overwritten);
    assert(got && strstr(got,"<f t='shared' ref='C2:C4' si='0'>A3+B3</f>"));
    assert(strstr(got,"<v>99</v>") && strstr(got,"<c r='C4'><f t='shared' si='0'/>"));free(got);
    char chain[100];
    got=xedit_remove_chain("<Relationships><Relationship Id='one' Type='url/worksheet' Target='s.xml'/><Relationship Id='two' Type='url/calcChain' Target='calcChain.xml'/></Relationships>","Relationship","Type","/calcChain",chain,sizeof(chain));
    assert(got && !strcmp(chain,"xl/calcChain.xml") && strstr(got,"Id='one'") && !strstr(got,"Id='two'"));free(got);
    got=xedit_recalculate("<x:workbook xmlns:x='urn:x'><x:calcPr fullCalcOnLoad='0' calcId='42'/></x:workbook>");
    assert(got && strstr(got,"fullCalcOnLoad=\"1\"") && strstr(got,"calcId='42'"));free(got);
    got=xedit_recalculate("<workbook/>");
    assert(got && strstr(got,"fullCalcOnLoad=\"1\"") && strstr(got,"</workbook>"));free(got);
    const char *lex="SUM($1:2,A:$B,'A1:A3'!C2,A1:A3!B2,Table1[[A2]:[B3]],\"A2\"\"B3\",a2)";
    for(size_t i=0;i<=strlen(lex);i++) {
        char *truncated=malloc(i+1);memcpy(truncated,lex,i);truncated[i]=0;
        got=xedit_translate_formula(truncated,1,1);assert(got);free(got);free(truncated);
    }
    /* Rows and cells without r get the positions readers infer, so a merge
     * keeps their cells, orders rows and recomputes the used range. */
    char *noref=strdup("<worksheet><dimension ref='A1:C3'/><sheetData><row><c><v>1</v></c><c><v>2</v></c><c><v>3</v></c></row>"
        "<row><c><v>4</v></c><c s='2'><v>5</v></c><c><v>6</v></c></row><row r='3'><c><v>7</v></c><c r='C3'><v>9</v></c><c/></row></sheetData></worksheet>");
    char *placed=xedit_explicit_positions(noref);
    assert(placed && placed!=noref);
    assert(strstr(placed,"<row r=\"1\"><c r=\"A1\"><v>1</v></c><c r=\"B1\"><v>2</v></c><c r=\"C1\">"));
    assert(strstr(placed,"<row r=\"2\"><c r=\"A2\"><v>4</v></c><c s='2' r=\"B2\"><v>5</v></c>"));
    assert(strstr(placed,"<row r='3'><c r=\"A3\"><v>7</v></c><c r='C3'><v>9</v></c><c r=\"D3\"/></row>"));
    got=xedit_worksheet(placed,"<worksheet><sheetData><row r='2'><c r='B2' s='1'><v>20</v></c></row></sheetData></worksheet>",0,0);
    assert(got && strstr(got,"<c r=\"A2\"><v>4</v></c><c r='B2' s=\"1\"><v>20</v></c><c r=\"C2\"><v>6</v></c>"));
    assert(strstr(got,"ref=\"A1:D3\"") && !strstr(got,"<v>5</v>"));
    assert(strstr(got,"<v>3</v>")<strstr(got,"<v>20</v>") && strstr(got,"<v>20</v>")<strstr(got,"<v>7</v>"));
    free(got);free(placed);free(noref);
    char *invalid=strdup("<worksheet><sheetData><row r='x'><c r='?'><v>1</v></c></row></sheetData></worksheet>");
    placed=xedit_explicit_positions(invalid);
    assert(placed && !strcmp(placed,"<worksheet><sheetData><row r=\"1\"><c r=\"A1\"><v>1</v></c></row></sheetData></worksheet>"));
    free(placed);free(invalid);
    char *explicit_positions=strdup(old);
    assert(xedit_explicit_positions(explicit_positions)==explicit_positions);free(explicit_positions);
    /* Truncated tags must be bounded: no reads past supplied lengths. */
    for(size_t i=0;i<strlen(old);i++) {
        char *truncated=malloc(i+1);memcpy(truncated,old,i);truncated[i]=0;
        xedit_find(truncated,truncated+i,"sheetData",&n);
        got=xedit_worksheet(truncated,fresh,1,0);free(got);free(truncated);
    }
    /* keepcellfmt: a number keeps the old cell's style, a date its own */
    got=xedit_worksheet("<worksheet><sheetData><row r='1'><c r='A1' s='5'><v>1</v></c><c r='B1' s='6'><v>2</v></c></row></sheetData></worksheet>",
        "<worksheet><sheetData><row r='1'><c r='A1'><v>3</v></c><c r='B1' s='1'><v>4</v></c></row></sheetData></worksheet>",1,10);
    assert(got && strstr(got,"s=\"5\"><v>3</v>") && strstr(got,"s=\"11\"><v>4</v>"));free(got);
    /* Without keepcellfmt the style codes of numbers and dates are relocated,
     * and text, here an empty string, keeps the old cell's style as in export
     * excel; with it, only %t codes (1-5) win over the old style */
    got=xedit_worksheet("<worksheet><sheetData><row r='1'><c r='A1' s='5'><v>1</v></c><c r='B1' s='6'><v>2</v></c><c r='C1' s='7'><v>2</v></c></row></sheetData></worksheet>",
        "<worksheet><sheetData><row r='1'><c r='A1' s='6'><v>3</v></c><c r='B1' s='4'><v>4</v></c><c r='C1'/></row></sheetData></worksheet>",0,10);
    assert(got && strstr(got,"s=\"16\"><v>3</v>") && strstr(got,"s=\"14\"><v>4</v>") && strstr(got,"<c r='C1' s=\"7\"/>"));free(got);
    got=xedit_worksheet("<worksheet><sheetData><row r='1'><c r='A1' s='5'><v>1</v></c><c r='B1' s='6'><v>2</v></c><c r='C1' s='7'><v>2</v></c></row></sheetData></worksheet>",
        "<worksheet><sheetData><row r='1'><c r='A1' s='6'><v>3</v></c><c r='B1' s='4'><v>4</v></c><c r='C1' s='5'/></row></sheetData></worksheet>",1,10);
    assert(got && strstr(got,"s=\"5\"><v>3</v>") && strstr(got,"s=\"14\"><v>4</v>") && strstr(got,"<c r='C1' s=\"15\"/>"));free(got);
    /* Text with leading or trailing whitespace keeps it: xml:space="preserve" */
    {
        XLSXExportContext ctx;xlsx_context_init(&ctx);
        int types[1]={0};unsigned char dates[1]={0};
        char *text[4]={"  01","abc ","a b",""};
        stata_variable var;memset(&var,0,sizeof(var));var.nobs=4;var.data.str=text;
        ctools_filtered_data fd;memset(&fd,0,sizeof(fd));fd.data.nobs=4;fd.data.nvars=1;fd.data.vars=&var;
        ctx.nvars=1;ctx.vartypes=types;
        char letters[1][8]={"A"};size_t letters_len[1]={1};
        char prefix[1][24]={"      <c r=\"A"};size_t prefix_len[1]={strlen(prefix[0])};
        xlsx_chunk_args_t a={0};
        a.ctx=&ctx;a.filtered=&fd;a.start_idx=0;a.end_idx=4;a.start_row_num=1;
        a.col_letters_arr=letters;a.col_letters_len=letters_len;a.col_prefix=prefix;a.col_prefix_len=prefix_len;a.date_cols=dates;
        assert(strbuf_init(&a.sb,256));
        assert(!xlsx_format_chunk(&a) && !a.failed && a.sb.data);
        assert(strstr(a.sb.data,"<c r=\"A1\" t=\"inlineStr\"><is><t xml:space=\"preserve\">  01</t>"));
        assert(strstr(a.sb.data,"<c r=\"A2\" t=\"inlineStr\"><is><t xml:space=\"preserve\">abc </t>"));
        assert(strstr(a.sb.data,"<c r=\"A3\" t=\"inlineStr\"><is><t>a b</t>"));
        free(a.sb.data);
    }
    /* Numbers carry their column's style code, a blank cell too; a missing()
     * number keeps only the style of a %t format, as export excel writes them */
    for(int fill=0;fill<2;fill++) {
        XLSXExportContext ctx;xlsx_context_init(&ctx);
        int types[2]={5,5};unsigned char codes[2]={10,1};
        static ST_plugin spi;spi.ismissing=edit_missing;_stata_=&spi;
        double x[2]={2.5,8.98846567431158e307},y[2]={8.98846567431158e307,40000};
        stata_variable vars[2];memset(vars,0,sizeof(vars));
        vars[0].nobs=vars[1].nobs=2;vars[0].data.dbl=x;vars[1].data.dbl=y;
        ctools_filtered_data fd;memset(&fd,0,sizeof(fd));fd.data.nobs=2;fd.data.nvars=2;fd.data.vars=vars;
        ctx.nvars=2;ctx.vartypes=types;
        if(fill){ctx.missing_numeric=true;ctx.missing_number=99;}
        char letters[2][8]={"A","B"};size_t letters_len[2]={1,1};
        char prefix[2][24]={"      <c r=\"A","      <c r=\"B"};size_t prefix_len[2]={strlen(prefix[0]),strlen(prefix[1])};
        xlsx_chunk_args_t a={0};
        a.ctx=&ctx;a.filtered=&fd;a.start_idx=0;a.end_idx=2;a.start_row_num=1;
        a.col_letters_arr=letters;a.col_letters_len=letters_len;a.col_prefix=prefix;a.col_prefix_len=prefix_len;a.date_cols=codes;
        assert(strbuf_init(&a.sb,256));
        assert(!xlsx_format_chunk(&a) && !a.failed && a.sb.data);
        assert(strstr(a.sb.data,"<c r=\"A1\" s=\"10\"><v>2.5</v></c>"));
        assert(strstr(a.sb.data,"<c r=\"B2\" s=\"1\"><v>40000</v></c>"));
        assert(strstr(a.sb.data,fill ? "<c r=\"A2\"><v>99</v></c>" : "<c r=\"A2\" s=\"10\"/>"));
        assert(strstr(a.sb.data,fill ? "<c r=\"B1\" s=\"1\"><v>99</v></c>" : "<c r=\"B1\" s=\"1\"/>"));
        free(a.sb.data);_stata_=NULL;
    }
    return 0;
}
