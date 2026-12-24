/* Independent format fixtures made with the pinned codec's public writer API.
   The native differential test compares its reader with the C integration. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "readstat.h"
static ssize_t output(const void *data,size_t n,void *context) {
    size_t wrote=fwrite(data,1,n,context);return wrote==n?(ssize_t)n:-1;
}
static void checked(readstat_error_t error) {
    if(error!=READSTAT_OK){fprintf(stderr,"%s\n",readstat_error_message(error));exit(1);}
}
static void dataset(const char *path,int spss) {
    FILE *file=fopen(path,"wb");if(!file)exit(1);
    readstat_writer_t *w=readstat_writer_init();readstat_set_data_writer(w,output);
    readstat_writer_set_file_label(w,"External codec fixture");
    if(spss)checked(readstat_writer_set_compression(w,READSTAT_COMPRESS_BINARY));
    readstat_variable_t *id=readstat_add_variable(w,"id",READSTAT_TYPE_DOUBLE,0),*value=readstat_add_variable(w,"value",READSTAT_TYPE_DOUBLE,0),*text=readstat_add_variable(w,"text",READSTAT_TYPE_STRING,2100);
    readstat_variable_set_format(value,spss?"F12.2":"BEST12");
    readstat_variable_set_label(value,"Exact numeric fixture");
    readstat_label_set_t *labels=readstat_add_label_set(w,READSTAT_TYPE_DOUBLE,"status");
    readstat_label_double_value(labels,1,"Domestic");readstat_label_double_value(labels,2,"Foreign");
    readstat_variable_set_label_set(id,labels);
    checked(spss?readstat_begin_writing_sav(w,file,3):readstat_begin_writing_sas7bdat(w,file,3));
    char longtext[2101];memset(longtext,'a',2100);longtext[2100]=0;
    const char *strings[]={longtext," leading ",""};
    for(int i=0;i<3;i++) {
        checked(readstat_begin_row(w));checked(readstat_insert_double_value(w,id,i+1));
        checked(i==2?readstat_insert_missing_value(w,value):readstat_insert_double_value(w,value,1.1234567890123456+i));
        checked(readstat_insert_string_value(w,text,strings[i]));checked(readstat_end_row(w));
    }
    checked(readstat_end_writing(w));readstat_writer_free(w);if(fclose(file))exit(1);
}
static void catalog(const char *path) {
    FILE *file=fopen(path,"wb");if(!file)exit(1);
    readstat_writer_t *w=readstat_writer_init();readstat_set_data_writer(w,output);
    readstat_label_set_t *labels=readstat_add_label_set(w,READSTAT_TYPE_DOUBLE,"status");
    readstat_label_double_value(labels,1,"Domestic");readstat_label_double_value(labels,2,"Foreign");
    checked(readstat_begin_writing_sas7bcat(w,file));checked(readstat_end_writing(w));
    readstat_writer_free(w);if(fclose(file))exit(1);
}
static void formats(const char *path,int spss) {
    const char *sav[]={"F8.2","COMMA10.2","DOT10.2","DOLLAR10.2","E12.2","PCT10.2","N8.2","Z8.2","DATE11","ADATE10","EDATE10","SDATE10","JDATE7","DATETIME23.2","TIME12.2","DTIME12.2","WKDAY8","MONTH8","MOYR8","QYR8","WKYR10"};
    const char *sas[]={"BEST12","DATE","DDMMYY","YYMMDD","JULIAN","MONYY","YEAR","WEEKDATE","TIME","DATETIME","E8601DA","E8601DT","DATEAMPM","B8601DT","TOD","HHMM"};
    const char **fmts=spss?sav:sas;int k=spss?21:16;
    FILE *file=fopen(path,"wb");if(!file)exit(1);
    readstat_writer_t *w=readstat_writer_init();readstat_set_data_writer(w,output);
    readstat_variable_t *v[24];char name[20];
    for(int j=0;j<k;j++) {
        snprintf(name,sizeof(name),"v%d",j+1);v[j]=readstat_add_variable(w,name,READSTAT_TYPE_DOUBLE,0);
        readstat_variable_set_format(v[j],fmts[j]);
    }
    v[k]=readstat_add_variable(w,"missing",READSTAT_TYPE_DOUBLE,0);
    v[k+1]=readstat_add_variable(w,"strmiss",READSTAT_TYPE_STRING,4);
    if(spss) {
        checked(readstat_variable_add_missing_double_value(v[k],99));
        checked(readstat_variable_add_missing_double_range(v[k],999,1001));
        checked(readstat_variable_add_missing_string_value(v[k+1],"NA"));
    }
    checked(spss?readstat_begin_writing_sav(w,file,5):readstat_begin_writing_sas7bdat(w,file,5));
    double values[]={12.5,-0.5,1234567890,0,999};double missing[]={99,999,1000,1001,1};
    for(int i=0;i<5;i++) {
        checked(readstat_begin_row(w));
        for(int j=0;j<k;j++) checked(readstat_insert_double_value(w,v[j],values[i]));
        checked(readstat_insert_double_value(w,v[k],missing[i]));
        checked(readstat_insert_string_value(w,v[k+1],i==0?"NA":"abc"));
        checked(readstat_end_row(w));
    }
    checked(readstat_end_writing(w));readstat_writer_free(w);if(fclose(file))exit(1);
}
/* SPSS formats whose display depends on the width and decimals. */
static void widths(const char *path) {
    const char *f[]={"TIME5","TIME8","TIME8.2","TIME11.2","MTIME5","MTIME8","DTIME8","DTIME9","DTIME12","DTIME15.2",
        "DATETIME16","DATETIME17","DATETIME19","DATETIME20","DATETIME22.2","DATETIME23.2","DATE9","DATE11","ADATE8",
        "EDATE8","SDATE8","JDATE5","MOYR6","QYR6","WKYR8","WKDAY3","MONTH3","DOLLAR8"};
    int k=(int)(sizeof(f)/sizeof(*f));
    FILE *file=fopen(path,"wb");if(!file)exit(1);
    readstat_writer_t *w=readstat_writer_init();readstat_set_data_writer(w,output);
    readstat_variable_t *v[40];char name[16];
    for(int j=0;j<k;j++) {
        snprintf(name,sizeof(name),"v%d",j+1);v[j]=readstat_add_variable(w,name,READSTAT_TYPE_DOUBLE,0);
        readstat_variable_set_format(v[j],f[j]);
    }
    checked(readstat_begin_writing_sav(w,file,1));checked(readstat_begin_row(w));
    for(int j=0;j<k;j++)checked(readstat_insert_double_value(w,v[j],13816612861.0));
    checked(readstat_end_row(w));checked(readstat_end_writing(w));readstat_writer_free(w);if(fclose(file))exit(1);
}
static void companion(const char *path) {
    FILE *file=fopen(path,"wb");if(!file)exit(1);
    readstat_writer_t *w=readstat_writer_init();readstat_set_data_writer(w,output);
    checked(readstat_writer_set_file_format_version(w,8));
    readstat_variable_t *id=readstat_add_variable(w,"id",READSTAT_TYPE_DOUBLE,0);
    readstat_variable_t *text=readstat_add_variable(w,"text",READSTAT_TYPE_STRING,12);
    checked(readstat_begin_writing_xport(w,file,3));
    for(int i=0;i<3;i++) {
        checked(readstat_begin_row(w));checked(readstat_insert_double_value(w,id,i+1));
        checked(readstat_insert_string_value(w,text,i==0?"abc":""));checked(readstat_end_row(w));
    }
    checked(readstat_end_writing(w));readstat_writer_free(w);if(fclose(file))exit(1);
}
/* A non-integer value label sorted between the integer codes it truncates to. */
static void nonint(const char *path) {
    FILE *file=fopen(path,"wb");if(!file)exit(1);
    readstat_writer_t *w=readstat_writer_init();readstat_set_data_writer(w,output);
    readstat_variable_t *x=readstat_add_variable(w,"x",READSTAT_TYPE_DOUBLE,0);
    readstat_label_set_t *labels=readstat_add_label_set(w,READSTAT_TYPE_DOUBLE,"often");
    readstat_label_double_value(labels,1,"Never");readstat_label_double_value(labels,1.5,"Once or twice");
    readstat_label_double_value(labels,2,"Often");readstat_label_double_value(labels,3e9,"Too large");
    readstat_variable_set_label_set(x,labels);
    checked(readstat_begin_writing_sav(w,file,2));
    for(int i=0;i<2;i++) {
        checked(readstat_begin_row(w));checked(readstat_insert_double_value(w,x,i+1));checked(readstat_end_row(w));
    }
    checked(readstat_end_writing(w));readstat_writer_free(w);if(fclose(file))exit(1);
}
/* A string variable with string value labels before a labeled numeric. */
static void strlab(const char *path) {
    FILE *file=fopen(path,"wb");if(!file)exit(1);
    readstat_writer_t *w=readstat_writer_init();readstat_set_data_writer(w,output);
    readstat_variable_t *id=readstat_add_variable(w,"id",READSTAT_TYPE_DOUBLE,0);
    readstat_variable_t *cc=readstat_add_variable(w,"cc",READSTAT_TYPE_STRING,2);
    readstat_variable_t *q=readstat_add_variable(w,"q",READSTAT_TYPE_DOUBLE,0);
    readstat_label_set_t *names=readstat_add_label_set(w,READSTAT_TYPE_STRING,"country");
    readstat_label_string_value(names,"US","United States");readstat_label_string_value(names,"CA","Canada");
    readstat_variable_set_label_set(cc,names);
    readstat_label_set_t *answers=readstat_add_label_set(w,READSTAT_TYPE_DOUBLE,"answer");
    readstat_label_double_value(answers,1,"Yes");readstat_label_double_value(answers,2,"No");
    readstat_variable_set_label_set(q,answers);
    checked(readstat_begin_writing_sav(w,file,2));
    for(int i=0;i<2;i++) {
        checked(readstat_begin_row(w));checked(readstat_insert_double_value(w,id,i+1));
        checked(readstat_insert_string_value(w,cc,i?"CA":"US"));
        checked(readstat_insert_double_value(w,q,i+1));checked(readstat_end_row(w));
    }
    checked(readstat_end_writing(w));readstat_writer_free(w);if(fclose(file))exit(1);
}
/* Label sets written in the opposite order to the variables using them. */
static void order(const char *path) {
    FILE *file=fopen(path,"wb");if(!file)exit(1);
    readstat_writer_t *w=readstat_writer_init();readstat_set_data_writer(w,output);
    readstat_variable_t *a=readstat_add_variable(w,"a",READSTAT_TYPE_DOUBLE,0);
    readstat_variable_t *b=readstat_add_variable(w,"b",READSTAT_TYPE_DOUBLE,0);
    readstat_variable_t *c=readstat_add_variable(w,"c",READSTAT_TYPE_DOUBLE,0);
    readstat_label_set_t *first=readstat_add_label_set(w,READSTAT_TYPE_DOUBLE,"first");
    readstat_label_double_value(first,1,"A-one");
    readstat_label_set_t *second=readstat_add_label_set(w,READSTAT_TYPE_DOUBLE,"second");
    readstat_label_double_value(second,1,"B-one");
    readstat_variable_set_label_set(c,first);readstat_variable_set_label_set(a,second);
    checked(readstat_begin_writing_sav(w,file,1));
    checked(readstat_begin_row(w));
    checked(readstat_insert_double_value(w,a,1));checked(readstat_insert_double_value(w,b,1));
    checked(readstat_insert_double_value(w,c,1));checked(readstat_end_row(w));
    checked(readstat_end_writing(w));readstat_writer_free(w);if(fclose(file))exit(1);
}
/* XPORT 5 variables with SAS display formats: a character $20., numeric
   w.d and COMMA, and user formats (YESNO5., FOO5.) named by their width. */
static void xptformats(const char *path,int which) {
    FILE *file=fopen(path,"wb");if(!file)exit(1);
    readstat_writer_t *w=readstat_writer_init();readstat_set_data_writer(w,output);
    checked(readstat_writer_set_file_format_version(w,5));
    readstat_variable_t *v[2];
    if(which==0) {
        v[0]=readstat_add_variable(w,"C",READSTAT_TYPE_STRING,20);readstat_variable_set_format(v[0],"$20.");
        v[1]=readstat_add_variable(w,"X",READSTAT_TYPE_DOUBLE,0);
    } else if(which==1) {
        v[0]=readstat_add_variable(w,"X",READSTAT_TYPE_DOUBLE,0);readstat_variable_set_format(v[0],"8.2");
        v[1]=readstat_add_variable(w,"Y",READSTAT_TYPE_DOUBLE,0);readstat_variable_set_format(v[1],"COMMA10.2");
    } else {
        v[0]=readstat_add_variable(w,"V",READSTAT_TYPE_DOUBLE,0);readstat_variable_set_format(v[0],"YESNO5.");
        v[1]=readstat_add_variable(w,"W",READSTAT_TYPE_DOUBLE,0);readstat_variable_set_format(v[1],"FOO5.");
    }
    checked(readstat_begin_writing_xport(w,file,2));
    for(int i=0;i<2;i++) {
        checked(readstat_begin_row(w));
        if(which==0) checked(readstat_insert_string_value(w,v[0],i?"second":"first"));
        else checked(readstat_insert_double_value(w,v[0],i));
        checked(readstat_insert_double_value(w,v[1],i+1.25));checked(readstat_end_row(w));
    }
    checked(readstat_end_writing(w));readstat_writer_free(w);if(fclose(file))exit(1);
}
/* One XPORT 5 numeric per SAS format name: native knows some (no value
   label, %d for its date formats) and names labels after the others. */
static void xptnames(const char *path) {
    const char *f[]={"F8.2","COMMA10.2","COMMAX10.2","DOLLAR10.2","DOLLARX10.2","Z8.","E10.","PERCENT8.2",
        "BEST12.","D8.2","NUMX8.2","WORDS20.","HEX8.","BINARY8.","OCTAL8.","ROMAN8.","PVALUE6.4","NEGPAREN8.2",
        "SSN11.","YEN8.","EURO8.2","FOO5.","FRACT8.","PERCENTN8.2","NLNUM8.","COMMA","YESNO","BESTD8.","DOLLAR.",
        "WORDF20.","HHMM5.","MMSS5.","TOD8.","MONYY7.","YEAR4.","QTR1.","WEEKDATE29.","DOWNAME9.","MONNAME9.",
        "JULDAY3.","EURX8.2","CHAR8.","BESTX8.","TIME8.","DATE9.","DATETIME20.","MMDDYY10.","DDMMYY10.",
        "YYMMDD10.","JULIAN7.","WEEKDAY1.","DAY2.","MONTH2.","HOUR2.","DTDATE9.","E8601DA10.","NENGO8."};
    int k=(int)(sizeof(f)/sizeof(*f));
    FILE *file=fopen(path,"wb");if(!file)exit(1);
    readstat_writer_t *w=readstat_writer_init();readstat_set_data_writer(w,output);
    checked(readstat_writer_set_file_format_version(w,5));
    readstat_variable_t *v[64];char name[16];
    for(int j=0;j<k;j++) {
        snprintf(name,sizeof(name),"V%d",j+1);v[j]=readstat_add_variable(w,name,READSTAT_TYPE_DOUBLE,0);
        readstat_variable_set_format(v[j],f[j]);
    }
    checked(readstat_begin_writing_xport(w,file,1));checked(readstat_begin_row(w));
    for(int j=0;j<k;j++)checked(readstat_insert_double_value(w,v[j],j+1));
    checked(readstat_end_row(w));checked(readstat_end_writing(w));readstat_writer_free(w);if(fclose(file))exit(1);
}
int main(int argc,char **argv) {
    if(argc!=2)return 1;char path[4096];
    snprintf(path,sizeof(path),"%s/fixture.zsav",argv[1]);dataset(path,1);
    snprintf(path,sizeof(path),"%s/long.sas7bdat",argv[1]);dataset(path,0);
    snprintf(path,sizeof(path),"%s/labels.sas7bcat",argv[1]);catalog(path);
    snprintf(path,sizeof(path),"%s/formats.sav",argv[1]);formats(path,1);
    snprintf(path,sizeof(path),"%s/widths.sav",argv[1]);widths(path);
    snprintf(path,sizeof(path),"%s/formats.sas7bdat",argv[1]);formats(path,0);
    snprintf(path,sizeof(path),"%s/raw.v8xpt",argv[1]);companion(path);
    snprintf(path,sizeof(path),"%s/nonint.sav",argv[1]);nonint(path);
    snprintf(path,sizeof(path),"%s/strlab.sav",argv[1]);strlab(path);
    snprintf(path,sizeof(path),"%s/order.sav",argv[1]);order(path);
    snprintf(path,sizeof(path),"%s/fmtchar.xpt",argv[1]);xptformats(path,0);
    snprintf(path,sizeof(path),"%s/fmtnum.xpt",argv[1]);xptformats(path,1);
    snprintf(path,sizeof(path),"%s/fmtuser.xpt",argv[1]);xptformats(path,2);
    snprintf(path,sizeof(path),"%s/fmtnames.xpt",argv[1]);xptnames(path);
    return 0;
}
