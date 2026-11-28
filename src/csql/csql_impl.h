#ifndef CSQL_IMPL_H
#define CSQL_IMPL_H
#include "stplugin.h"

/*
 * csql: SQL queries through DuckDB (see csql_internal.h).
 *
 *   csql run [verbose] [labels=0|1] [datetime=0|1] [rows=#] [linesize=#]
 *            [strl=#] [readonly] [copy=parquet|csv|json] [temporary]
 *            [store=generate|replace]
 *       locals: __csql_lib, __csql_sqlfile, __csql_meta, __csql_out,
 *               __csql_using, __csql_database, __csql_memory, __csql_tempdir,
 *               __csql_tempdef (the session's temporary folder, used when
 *               it opens and tempdir() is not given), __csql_vlnames (store:
 *               the value labels in memory), __csql_curframe (frames.<name>
 *               for the current frame)
 *       store: the result stays in the session; csql store puts it into
 *              the variables of the plan the run wrote to __csql_out
 *   csql store        varlist: the plan's targets; local __csql_strlfile
 *   csql frame [first] [labels=0|1] [datetime=0|1]
 *                     copy the current frame into table frames.<name>
 *       locals: __csql_lib, __csql_meta, __csql_frame, __csql_memory,
 *               __csql_tempdir, __csql_tempdef
 *   csql discard      drop the frames copied in and a result kept for a store
 *   csql close        close the session; sets csql_tempdir
 *   csql version      local __csql_lib; sets csql_version
 *   csql install      locals __csql_archive, __csql_sha256, __csql_member, __csql_dest
 */
ST_retcode csql_main(const char *args);

#endif /* CSQL_IMPL_H */
