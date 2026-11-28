#ifndef CTOOLS_CPARQUET_H
#define CTOOLS_CPARQUET_H
#include "stplugin.h"
ST_retcode cparquet_main(const char *args);
void cparquet_cleanup(void);
/* cexport parquet (parquet_export.c) */
ST_retcode cparquet_write(const char *args);
#endif
