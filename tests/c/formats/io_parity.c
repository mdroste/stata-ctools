/* Delimited text parsing and row writing as Stata does them. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include <assert.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#include "stplugin.h"
static ST_plugin mock;
ST_plugin *_stata_ = &mock;
static ST_boolean missing(double x) { return x >= mock.missval; }
#include "cexport/cexport_format.c"
#include "cimport/cimport_parse.c"
#include "../support/cimport_row_reference.h"
static void structural_parity(void) {
    char input[256]; uint32_t state = 1729;
    const char alphabet[] = "012abc,;\t\r\n\" \xc3\xa9";
    for (int trial=0; trial<30000; trial++) {
        size_t n=(size_t)trial%sizeof(input);
        for(size_t i=0;i<n;i++) { state=state*1664525u+1013904223u; input[i]=alphabet[state%(sizeof(alphabet)-1)]; }
        for(int mode=0;mode<3;mode++) {
            CImportFieldRef a[16],b[16];const char *an,*bn;bool aq,bq;
            int cap=1+trial%16; char delim=trial%2?',':';';
            int ac=cimport_reference_row(input,input+n,delim,'"',a,cap,input,(CImportBindQuotesMode)mode,&an,&aq);
            int bc=cimport_parse_row_fast(input,input+n,delim,'"',b,cap,input,(CImportBindQuotesMode)mode,&bn,&bq);
            assert(ac==bc && an==bn && aq==bq);
            for(int i=0;i<ac;i++) assert(a[i].offset==b[i].offset && a[i].length==b[i].length);
        }
    }
}
static int numeric_row_parity(const char *input, char delimiter) {
    size_t len=strlen(input);CImportFieldRef fields[32],ref[32];double values[32];
    const char *next,*expected;bool quoted;
    int n=cimport_parse_numeric_row(input,input+len,delimiter,fields,values,32,input,&next);
    if(!n)return 0;
    int count=cimport_reference_row(input,input+len,delimiter,'"',ref,32,input,CIMPORT_BINDQUOTES_LOOSE,&expected,&quoted);
    assert(n==count && next==expected && !quoted);
    for(int i=0;i<n;i++) {
        double value;
        assert(fields[i].offset==ref[i].offset && fields[i].length==ref[i].length);
        assert(cimport_parse_plain_decimal(input+ref[i].offset,(int)ref[i].length,&value));
        assert(!memcmp(&value,&values[i],sizeof(value)));
    }
    return 1;
}
static void fused_numeric_parity(void) {
    const char *cases[]={"1,-0,.5,-.5,1.e2,2E-4\r\n", "1\r", "1", "1,", "1,,2", "1e300", "1e-9999", "+3", "1.2.3", "1\r\r", "1\"2", "9999999999999999999999999999999"};
    for(size_t i=0;i<sizeof(cases)/sizeof(*cases);i++) numeric_row_parity(cases[i],',');
    char row[256];int successes=0;
    for(int i=0;i<30000;i++) {
        snprintf(row,sizeof(row),"%d.125,-0,%dE-8,%.17g,%s",i,i-15000,(i-10000)/7.0,i%2?".25\r\n":"-23.45e+2");
        successes+=numeric_row_parity(row,',');
    }
    assert(successes>25000);
    for(int delimiter=1;delimiter<128;delimiter++) {
        snprintf(row,sizeof(row),"17%c32\n",delimiter);
        numeric_row_parity(row,(char)delimiter);
    }
}
int main(void) {
    structural_parity();
    fused_numeric_parity();
    uint64_t bits = UINT64_C(0x7fe0000000000000);
    memcpy(&mock.missval, &bits, 8);
    mock.ismissing = missing;
    char buffer[8192], source[2046];
    cexport_numfmt *fixed=cexport_numfmt_compile("%12.2f");
    assert(fixed);
    const double fixed_values[]={.125,.375,.625,1.005,-.145};
    const char *fixed_text[]={"0.12","0.38","0.62","1.00","-0.14"};
    for(size_t i=0;i<sizeof(fixed_values)/sizeof(*fixed_values);i++) {
        assert(cexport_numfmt_render(fixed,fixed_values[i],buffer)>0);
        assert(!strcmp(buffer,fixed_text[i]));
    }
    assert(cexport_numfmt_render(fixed,1e30,buffer)<0);
    free(fixed);
    for (int i=0; i<2045; i++) source[i] = i % 2 ? 'x' : '"';
    source[2045] = 0;
    int n = cexport_write_text(source, strlen(source), buffer, sizeof(buffer), ',', true, false);
    assert(n == 2045 + 1023 + 2);
    assert(buffer[0] == '"' && buffer[n-1] == '"');
    assert(cexport_write_text(source, strlen(source), buffer, 256, ',', true, false) == -1);
    /* The streaming formatter expands in place, including SIMD boundaries. */
    for (size_t len=0; len<96; len++) {
        source[len]=0;
        char inplace[512], expected[512];
        memcpy(inplace,source,len+1);
        int written=cexport_write_text(source,len,expected,sizeof(expected),',',false,true);
        assert(written==cexport_write_text(inplace,len,inplace,sizeof(inplace),',',false,true));
        assert(!memcmp(inplace,expected,(size_t)written+1));
        source[len]=len%2?'x':'"';
    }
    for (int i=1; i<=26; i++) {
        uint64_t encoded = bits + ((uint64_t)i << 40);
        double x, parsed;
        memcpy(&x, &encoded, 8);
        assert(cexport_double_to_str(x, buffer, sizeof(buffer), false, VARTYPE_DOUBLE) == 2);
        assert(buffer[0] == '.' && buffer[1] == 'a'+i-1);
        assert(cimport_field_looks_numeric_sep(buffer, 2, '.', 0));
        assert(cimport_parse_number(buffer, 2, &parsed, mock.missval, '.', 0));
        assert(parsed == x);
    }
    assert(!cimport_field_looks_numeric_sep("NA", 2, '.', 0));
    /* As native: exact-case NaN is a missing value; nan and NAN are text. */
    assert(cimport_field_looks_numeric_sep("NaN", 3, '.', 0));
    assert(!cimport_field_looks_numeric_sep("nan", 3, '.', 0));
    assert(!cimport_field_looks_numeric_sep("NAN", 3, '.', 0));
    double number;
    assert(cimport_parse_number("\"1.25\"", 6, &number, mock.missval, '.', 0) && number == 1.25);
    const char *raw = "1e-2";
    CImportFieldRef field = {0, 4};
    bool integer;
    assert(cimport_analyze_numeric_with_sep(raw, &field, '"', '.', 0, &number, &integer));
    assert(!integer && number == 0.01);
    assert(cexport_double_to_str(1e100, buffer, sizeof(buffer), false, VARTYPE_DOUBLE) > 0);
    assert(!strcmp(buffer,"1.0000000000e+100"));
    assert(cexport_double_to_str(1e-5, buffer, sizeof(buffer), false, VARTYPE_DOUBLE) > 0);
    assert(!strcmp(buffer,".00001"));
    assert(cexport_double_to_str(-27915931.612694785, buffer, sizeof(buffer), false, VARTYPE_DOUBLE) > 0);
    assert(!strcmp(buffer, "-27915931.61269479"));
    assert(cexport_double_to_str(136948012240.34935, buffer, sizeof(buffer), false, VARTYPE_DOUBLE) > 0);
    assert(!strcmp(buffer, "136948012240.3494"));
    /* A long quoted field must also survive the mixed-type row writer. */
    stata_variable var = {0}; char *strings[] = {source};
    var.type = STATA_TYPE_STRING; var.data.str = strings;
    vartype_t type = VARTYPE_STRING;
    cexport_context ctx = {0};
    ctx.filtered.data.nvars = 1; ctx.filtered.data.vars = &var;
    ctx.vartypes = &type; ctx.delimiter = ','; ctx.quote_if_needed = true;
    ctx.line_ending[0] = '\n'; ctx.line_ending_len = 1;
    assert(cexport_format_row(&ctx, 0, buffer, sizeof(buffer)) == n + 1);
    assert(buffer[n] == '\n');
    assert(cexport_format_row(&ctx, 0, buffer, 256) == -1);
    return 0;
}
