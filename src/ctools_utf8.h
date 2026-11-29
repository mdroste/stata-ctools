#ifndef CTOOLS_UTF8_H
#define CTOOLS_UTF8_H
#include <stddef.h>
#include <stdbool.h>

/* RFC 3629, bounded by the byte count (embedded NULs are valid UTF-8). */
static inline bool ctools_utf8_valid(const char *text, size_t length)
{
    const unsigned char *s = (const unsigned char *)text;
    if (!s) return length == 0;
    for (size_t i = 0; i < length;) {
        unsigned c = s[i++];
        if (c < 0x80) continue;
        unsigned n = c >= 0xc2 && c <= 0xdf ? 1 :
                     c >= 0xe0 && c <= 0xef ? 2 :
                     c >= 0xf0 && c <= 0xf4 ? 3 : 0;
        if (!n || n > length - i) return false;
        unsigned code = c & (0x3f >> n);
        for (unsigned j = 0; j < n; j++) {
            c = s[i++];
            if ((c & 0xc0) != 0x80) return false;
            code = (code << 6) | (c & 0x3f);
        }
        if ((n == 2 && (code < 0x800 || (code >= 0xd800 && code <= 0xdfff))) ||
            (n == 3 && (code < 0x10000 || code > 0x10ffff))) return false;
    }
    return true;
}
#endif
