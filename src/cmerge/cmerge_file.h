/*
 * cmerge_file.h - the using file, read without Stata
 *
 * `use` of the using file into a frame reads every record once and the
 * plugin interface reads them again. A format 118 or 119 file is read here
 * instead: describe writes its description (a .dta without observations) for
 * the ado, which looks up names, types, labels and the rest in it, and
 * load_using decodes the wanted columns of the records.
 */
#ifndef CMERGE_FILE_H
#define CMERGE_FILE_H

#include <stddef.h>
#include "stplugin.h"
#include "../ctools_types.h"

/* Locals __cm_path (the using file), __cm_home (for a leading ~) and __cm_tpl
 * (where to write the description). Sets locals _cm_route (file, or use when
 * Stata must read the file) and _cm_nobs. Nothing in Stata changes. */
ST_retcode cmerge_file_describe(void);

/* 1 while the file of the last describe can be loaded */
int cmerge_file_ready(void);
size_t cmerge_file_nobs(void);

/* The columns named in local `names` (space-separated, the nkeys keys first,
 * then nku others) into *keys and *ku, as ctools_data_load leaves them. A name
 * of "=s" or "=n" stands for a string or numeric column that is missing in
 * every row (force: a string against a number). */
stata_retcode cmerge_file_load(const char *names, size_t nkeys, size_t nku, ctools_filtered_data *keys,
                               ctools_filtered_data *ku);

void cmerge_file_free(void);

#endif /* CMERGE_FILE_H */
