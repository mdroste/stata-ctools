
#include <errno.h>
#include "readstat.h"
#include "readstat_iconv.h"
#include "readstat_convert.h"

static readstat_error_t readstat_convert_impl(char *dst, size_t dst_len, const char *src, size_t src_len, iconv_t converter, int trim) {
    /* strip off spaces from the input because the programs use ASCII space
     * padding even with non-ASCII encoding. */
    while (trim && src_len && (src[src_len-1] == ' ' || src[src_len-1] == '\0')) {
        src_len--;
    }
    if (dst_len == 0) {
        return READSTAT_ERROR_CONVERT_LONG_STRING;
    } else if (converter) {
        size_t dst_left = dst_len - 1;
        char *dst_end = dst;
        while (iconv(converter, (readstat_iconv_inbuf_t)&src, &src_len, &dst_end, &dst_left) == (size_t)-1) {
            if (errno == E2BIG) {
                return READSTAT_ERROR_CONVERT_LONG_STRING;
            } else if (errno != EILSEQ && errno != EINVAL) {
                return READSTAT_ERROR_CONVERT;
            }
            /* ctools: an invalid or truncated byte becomes U+FFFD in the
             * UTF-8 output, as in Stata's readers, and conversion goes on */
            if (src_len == 0)
                break;
            if (dst_left < 3)
                return READSTAT_ERROR_CONVERT_LONG_STRING;
            memcpy(dst_end, "\xEF\xBF\xBD", 3);
            dst_end += 3;
            dst_left -= 3;
            src++;
            src_len--;
        }
        dst[dst_len - dst_left - 1] = '\0';
    } else if (src_len + 1 > dst_len) {
        return READSTAT_ERROR_CONVERT_LONG_STRING;
    } else {
        memcpy(dst, src, src_len);
        dst[src_len] = '\0';
    }
    return READSTAT_OK;
}

readstat_error_t readstat_convert(char *dst,size_t cap,const char *src,size_t len,iconv_t c) {
    return readstat_convert_impl(dst,cap,src,len,c,1);
}
readstat_error_t readstat_convert_untrimmed(char *dst,size_t cap,const char *src,size_t len,iconv_t c) {
    return readstat_convert_impl(dst,cap,src,len,c,0);
}
