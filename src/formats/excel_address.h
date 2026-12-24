#ifndef CTOOLS_EXCEL_ADDRESS_H
#define CTOOLS_EXCEL_ADDRESS_H
#include <stdbool.h>
/* Outputs are one based. If end is NULL, require end-of-string; otherwise stop
 * at the first suffix (range adapters consume ':' themselves). On failure no
 * output is changed. Dollar signs are allowed only when absolute is true. */
bool ctools_excel_address(const char *text, int max_col, int max_row, bool absolute, int *col,
                          int *row, const char **end);

/* Simple Unicode case folding for the scripts sheet names mostly use: ASCII,
   Latin-1, Latin Extended-A, Greek and Cyrillic. */
static inline unsigned ctools_excel_fold(unsigned c) {
  if ((c >= 'A' && c <= 'Z') || (c >= 0xC0 && c <= 0xDE && c != 0xD7) ||
      (c >= 0x391 && c <= 0x3A9 && c != 0x3A2) || (c >= 0x410 && c <= 0x42F))
    return c + 0x20;
  if (c >= 0x400 && c <= 0x40F)
    return c + 0x50;
  if (c == 0x178)
    return 0xFF;
  if (c == 0x17F)
    return 's';
  if (((c >= 0x100 && c <= 0x12F) || (c >= 0x132 && c <= 0x137) ||
       (c >= 0x14A && c <= 0x177)) && !(c & 1))
    return c + 1;
  if (((c >= 0x139 && c <= 0x148) || (c >= 0x179 && c <= 0x17E)) && (c & 1))
    return c + 1;
  return c;
}
static inline unsigned ctools_excel_next_codepoint(const unsigned char **s) {
  const unsigned char *p = *s;
  unsigned c = *p++;
  int more = c >= 0xF0 ? 3 : c >= 0xE0 ? 2 : c >= 0xC0 ? 1 : 0;
  if (more)
    c &= 0x3F >> more;
  while (more-- && (*p & 0xC0) == 0x80)
    c = (c << 6) | (*p++ & 0x3F);
  *s = p;
  return c;
}
/* Whether two UTF-8 sheet names are equal ignoring case, as Excel compares
   them: it refuses a sheet whose name differs from another only in case. */
static inline int ctools_excel_same_name(const char *a, const char *b) {
  const unsigned char *p = (const unsigned char *)a, *q = (const unsigned char *)b;
  while (*p && *q)
    if (ctools_excel_fold(ctools_excel_next_codepoint(&p)) != ctools_excel_fold(ctools_excel_next_codepoint(&q)))
      return 0;
  return !*p && !*q;
}
#endif
