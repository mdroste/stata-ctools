/* Column chunk decoding: pages, definition levels and value encodings, and
 * the conversion of each value to what import parquet stores. */
#include "parquet_internal.h"
#include "ctools_file.h"
#include <math.h>
#include <inttypes.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>

typedef struct
{
    const uint8_t *p;
    uint32_t n;
} pq_str;

/* Decoded values of one page (or of a dictionary). The buffers grow and are
 * reused from page to page: large blocks allocated and freed for every page
 * go to the system each time, and on Windows the threads then wait for each
 * other in its memory manager. */
typedef struct
{
    size_t count;
    int width;        /* fixed-width physical types (FLBA: its length) */
    uint8_t *fixed;   /* count * width bytes */
    pq_str *strs;     /* BYTE_ARRAY values */
    uint8_t *scratch; /* bytes rebuilt by DELTA_BYTE_ARRAY */
    uint32_t *codes;  /* dictionary codes and booleans */
    size_t fixed_cap, strs_cap, scratch_cap, codes_cap;
} pq_vals;

static void vals_free(pq_vals *v)
{
    free(v->fixed);
    free(v->strs);
    free(v->scratch);
    free(v->codes);
    memset(v, 0, sizeof(*v));
}

/* At least bytes bytes in *p, of capacity *cap; the contents are not kept */
static int scratch_reserve(void **p, size_t *cap, size_t bytes)
{
    if (bytes <= *cap)
        return 1;
    free(*p);
    *p = malloc(bytes);
    *cap = *p ? bytes : 0;
    return *p != NULL;
}

static uint32_t le32(const uint8_t *p)
{
    return p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}

static int uleb(const uint8_t **p, const uint8_t *end, uint64_t *v)
{
    uint64_t out = 0;
    for (int shift = 0; shift < 70; shift += 7)
    {
        if (*p >= end)
            return 1;
        uint8_t b = *(*p)++;
        if (shift < 64)
            out |= (uint64_t)(b & 0x7f) << shift;
        if (!(b & 0x80))
        {
            *v = out;
            return 0;
        }
    }
    return 1;
}

/* LSB-first unpacking of count values of width bits; avail is the number of
 * readable bytes from s on */
static void unpack(const uint8_t *s, size_t avail, int width, size_t count, uint32_t *out)
{
    uint64_t mask = width >= 32 ? 0xffffffffull : ((1ull << width) - 1);
    size_t bit = 0, i = 0;
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    /* One 8-byte load per value while eight bytes remain: a value spans at
       most 39 bits from its first byte, and the bytes past it are masked */
    if (avail >= 8)
        for (; i < count; i++, bit += (size_t)width)
        {
            size_t byte = bit >> 3;
            if (byte > avail - 8)
                break;
            uint64_t w;
            memcpy(&w, s + byte, 8);
            out[i] = (uint32_t)((w >> (bit & 7)) & mask);
        }
#else
    (void)avail;
#endif
    for (; i < count; i++, bit += (size_t)width)
    {
        size_t byte = bit >> 3;
        int shift = (int)(bit & 7);
        uint64_t w = 0;
        int need = (shift + width + 7) >> 3;
        for (int k = 0; k < need; k++)
            w |= (uint64_t)s[byte + k] << (8 * k);
        out[i] = (uint32_t)((w >> shift) & mask);
    }
}

/* RLE / bit-packed hybrid: exactly count values (a final bit-packed group
 * may hold more, which are ignored). Returns nonzero when data run out. */
static int rle_decode(const uint8_t *p, size_t n, int width, uint32_t *out, size_t count)
{
    const uint8_t *end = p + n;
    size_t got = 0;
    if (width < 0 || width > 32)
        return 1;
    int nbytes = (width + 7) / 8;
    while (got < count)
    {
        uint64_t header;
        if (uleb(&p, end, &header))
            return 1;
        if (header & 1)
        {
            uint64_t groups = header >> 1;
            if (groups == 0 || (width && groups > (uint64_t)(end - p) / (uint64_t)width))
                return 1;
            size_t bytes = (size_t)groups * (size_t)width;
            size_t left = count - got;
            size_t take = groups >= left / 8 + 1 ? left : (size_t)groups * 8;
            if (width)
                unpack(p, (size_t)(end - p), width, take, out + got);
            else
                memset(out + got, 0, take * sizeof(uint32_t));
            got += take;
            p += bytes;
        }
        else
        {
            uint64_t run = header >> 1;
            if ((size_t)(end - p) < (size_t)nbytes)
                return 1;
            uint32_t v = 0;
            for (int k = 0; k < nbytes; k++)
                v |= (uint32_t)p[k] << (8 * k);
            p += nbytes;
            if (width < 32 && (v >> width))
                return 1;
            if (run == 0)
                return 1;
            size_t take = run < count - got ? (size_t)run : count - got;
            for (size_t i = 0; i < take; i++)
                out[got + i] = v;
            got += take;
        }
    }
    return 0;
}

/* An optional column without missing values typically has one RLE run
 * of ones. Match rle_decode's rule for a run covering the remaining rows. */
static int all_present(const uint8_t *p, size_t n, size_t count)
{
    const uint8_t *end = p + n;
    uint64_t h;
    return count && !uleb(&p, end, &h) && !(h & 1) && (h >> 1) >= count && p < end && *p == 1;
}

/* DELTA_BINARY_PACKED; *used receives the bytes consumed. bits is 32 or 64:
 * arithmetic wraps at that width, as the encoding requires. */
static int delta_decode(const uint8_t *p, size_t n, int bits, int64_t *out, size_t count,
                        size_t *total, size_t *used)
{
    const uint8_t *start = p, *end = p + n;
    uint64_t block, minis, all, first;
    if (uleb(&p, end, &block) || uleb(&p, end, &minis) || uleb(&p, end, &all) ||
        uleb(&p, end, &first))
        return 1;
    if (block == 0 || block % 128 || minis == 0 || block % minis || (block / minis) % 32 ||
        block > 1u << 20)
        return 1;
    if (all > count)
        return 1;
    *total = (size_t)all;
    uint64_t mask = bits == 32 ? 0xffffffffull : ~0ull;
    uint64_t value = ((first >> 1) ^ -(first & 1)) & mask;
    size_t got = 0, per = (size_t)(block / minis);
    if (all)
        out[got++] = bits == 32 ? (int64_t)(int32_t)(uint32_t)value : (int64_t)value;
    while (got < all)
    {
        uint64_t zmin;
        if (uleb(&p, end, &zmin) || (uint64_t)(end - p) < minis)
            return 1;
        uint64_t mindelta = (zmin >> 1) ^ -(zmin & 1);
        const uint8_t *widths = p;
        p += minis;
        for (uint64_t m = 0; m < minis && got < all; m++)
        {
            int w = widths[m];
            size_t bytes = per * (size_t)w / 8;
            if (w > bits || bytes > (size_t)(end - p))
                return 1;
            size_t take = per < all - got ? per : (size_t)(all - got);
            for (size_t i = 0; i < take; i++)
            {
                uint64_t d;
                if (w <= 32)
                {
                    uint32_t one;
                    if (w)
                    {
                        size_t bit = i * (size_t)w;
                        uint64_t word = 0;
                        int need = ((int)(bit & 7) + w + 7) >> 3;
                        for (int k = 0; k < need; k++)
                            word |= (uint64_t)p[(bit >> 3) + k] << (8 * k);
                        one = (uint32_t)((word >> (bit & 7)) & (w == 32 ? 0xffffffffull : ((1ull << w) - 1)));
                    }
                    else
                        one = 0;
                    d = one;
                }
                else
                {
                    size_t bit = i * (size_t)w;
                    d = 0;
                    for (int k = 0; k < w; k++, bit++)
                        d |= (uint64_t)((p[bit >> 3] >> (bit & 7)) & 1) << k;
                }
                value = (value + mindelta + d) & mask;
                out[got++] = bits == 32 ? (int64_t)(int32_t)(uint32_t)value : (int64_t)value;
            }
            p += bytes;
        }
    }
    *used = (size_t)(p - start);
    return 0;
}

static int fixed_width(int physical, int type_length)
{
    switch (physical)
    {
    case PQ_BOOLEAN:
        return 1;
    case PQ_INT32:
    case PQ_FLOAT:
        return 4;
    case PQ_INT64:
    case PQ_DOUBLE:
        return 8;
    case PQ_INT96:
        return 12;
    case PQ_FLBA:
        return type_length;
    }
    return 0;
}

static int alloc_vals(pq_vals *v, int physical, int width, size_t count)
{
    v->count = count;
    v->width = width;
    if (physical == PQ_BYTE_ARRAY)
        return count <= SIZE_MAX / sizeof(pq_str) &&
                       scratch_reserve((void **)&v->strs, &v->strs_cap, (count ? count : 1) * sizeof(pq_str))
                   ? 0
                   : 909;
    if (width && count > (SIZE_MAX - 1) / (size_t)width)
        return 909;
    return scratch_reserve((void **)&v->fixed, &v->fixed_cap, count * (size_t)width + 1) ? 0 : 909;
}

/* PLAIN values */
static int plain(const uint8_t *p, size_t n, int physical, int width, pq_vals *v, size_t count)
{
    if (alloc_vals(v, physical, width, count))
        return 909;
    if (physical == PQ_BOOLEAN)
    {
        if ((count + 7) / 8 > n)
            return 1;
        for (size_t i = 0; i < count; i++)
            v->fixed[i] = (p[i >> 3] >> (i & 7)) & 1;
        return 0;
    }
    if (physical == PQ_BYTE_ARRAY)
    {
        const uint8_t *end = p + n;
        for (size_t i = 0; i < count; i++)
        {
            if (end - p < 4)
                return 1;
            uint32_t len = le32(p);
            p += 4;
            if (len > (size_t)(end - p))
                return 1;
            v->strs[i].p = p;
            v->strs[i].n = len;
            p += len;
        }
        return 0;
    }
    if (count * (size_t)width > n)
        return 1;
    memcpy(v->fixed, p, count * (size_t)width);
    return 0;
}

static int delta_strings(const uint8_t *p, size_t n, pq_vals *v, size_t count, int prefixed, int width)
{
    int64_t *prefix = NULL, *lens = malloc((count ? count : 1) * sizeof(int64_t));
    size_t total, used = 0, used2 = 0;
    int rc = 1;
    if (!lens)
        return 909;
    if (prefixed)
    {
        prefix = malloc((count ? count : 1) * sizeof(int64_t));
        if (!prefix)
        {
            free(lens);
            return 909;
        }
        if ((rc = delta_decode(p, n, 32, prefix, count, &total, &used)) || total != count)
        {
            rc = rc ? rc : 1;
            goto done;
        }
        rc = 1;
    }
    if ((rc = delta_decode(p + used, n - used, 32, lens, count, &total, &used2)) || total != count)
    {
        rc = rc ? rc : 1;
        goto done;
    }
    rc = 1;
    const uint8_t *data = p + used + used2, *end = p + n;
    size_t need = 0;
    for (size_t i = 0; i < count; i++)
    {
        if (lens[i] < 0 || (prefixed && prefix[i] < 0))
            goto done;
        need += (size_t)lens[i] + (prefixed ? (size_t)prefix[i] : 0);
        if (need > ((size_t)1 << 40))
            goto done;
    }
    if (alloc_vals(v, width ? PQ_FLBA : PQ_BYTE_ARRAY, width, count) ||
        (prefixed && !scratch_reserve((void **)&v->scratch, &v->scratch_cap, need + 1)))
    {
        rc = 909;
        goto done;
    }
    size_t at = 0;
    const uint8_t *prev = NULL;
    size_t prevn = 0;
    for (size_t i = 0; i < count; i++)
    {
        size_t len = (size_t)lens[i];
        if (len > (size_t)(end - data))
            goto done;
        const uint8_t *value = data;
        size_t vn = len;
        if (prefixed)
        {
            size_t k = (size_t)prefix[i];
            if (k > prevn)
                goto done;
            uint8_t *dst = v->scratch + at;
            if (k)
                memmove(dst, prev, k);
            memcpy(dst + k, data, len);
            value = dst;
            vn = k + len;
            at += vn;
        }
        data += len;
        prev = value;
        prevn = vn;
        if (width)
        {
            if (vn != (size_t)width)
                goto done;
            memcpy(v->fixed + i * (size_t)width, value, vn);
        }
        else
        {
            v->strs[i].p = value;
            v->strs[i].n = (uint32_t)vn;
        }
    }
    rc = 0;
done:
    free(prefix);
    free(lens);
    return rc;
}

/* Decodes count non-null values of a data page's value section */
static int decode_values(const uint8_t *p, size_t n, int encoding, const pq_field *fd,
                         const pq_vals *dict, pq_vals *v, size_t count)
{
    int physical = fd->physical, width = fixed_width(physical, fd->type_length);
    switch (encoding)
    {
    case PQ_PLAIN:
        return plain(p, n, physical, width, v, count);
    case PQ_PLAIN_DICTIONARY:
    case PQ_RLE_DICTIONARY:
    {
        if (!dict)
            return 1;
        if (n < 1 && count)
            return 1;
        if (!scratch_reserve((void **)&v->codes, &v->codes_cap, (count ? count : 1) * sizeof(uint32_t)))
            return 909;
        uint32_t *idx = v->codes;
        if (count && rle_decode(p + 1, n - 1, p[0], idx, count))
            return 1;
        if (alloc_vals(v, physical, width, count))
            return 909;
        uint32_t most = 0;
        for (size_t i = 0; i < count; i++)
            most = idx[i] > most ? idx[i] : most;
        if (count && most >= dict->count)
            return 1;
        if (physical == PQ_BYTE_ARRAY)
            for (size_t i = 0; i < count; i++)
                v->strs[i] = dict->strs[idx[i]];
        else if (width == 4)
            for (size_t i = 0; i < count; i++)
                memcpy(v->fixed + i * 4, dict->fixed + (size_t)idx[i] * 4, 4);
        else if (width == 8)
            for (size_t i = 0; i < count; i++)
                memcpy(v->fixed + i * 8, dict->fixed + (size_t)idx[i] * 8, 8);
        else
            for (size_t i = 0; i < count; i++)
                memcpy(v->fixed + i * (size_t)width, dict->fixed + (size_t)idx[i] * (size_t)width,
                       (size_t)width);
        return 0;
    }
    case PQ_RLE:
    {
        if (physical != PQ_BOOLEAN || n < 4)
            return 1;
        uint32_t len = le32(p);
        if (len > n - 4 || alloc_vals(v, physical, 1, count))
            return 1;
        if (!scratch_reserve((void **)&v->codes, &v->codes_cap, (count ? count : 1) * sizeof(uint32_t)))
            return 909;
        uint32_t *bits = v->codes;
        int bad = rle_decode(p + 4, len, 1, bits, count);
        for (size_t i = 0; !bad && i < count; i++)
            v->fixed[i] = (uint8_t)bits[i];
        return bad;
    }
    case PQ_DELTA_BINARY_PACKED:
    {
        if (physical != PQ_INT32 && physical != PQ_INT64)
            return 1;
        int64_t *tmp = malloc((count ? count : 1) * sizeof(int64_t));
        size_t total, used;
        if (!tmp)
            return 909;
        int rc = delta_decode(p, n, physical == PQ_INT32 ? 32 : 64, tmp, count, &total, &used);
        if (!rc && total != count)
            rc = 1;
        if (!rc && alloc_vals(v, physical, width, count))
            rc = 909;
        for (size_t i = 0; !rc && i < count; i++)
        {
            if (physical == PQ_INT32)
            {
                int32_t x = (int32_t)tmp[i];
                memcpy(v->fixed + 4 * i, &x, 4);
            }
            else
                memcpy(v->fixed + 8 * i, &tmp[i], 8);
        }
        free(tmp);
        return rc;
    }
    case PQ_DELTA_LENGTH_BYTE_ARRAY:
        if (physical != PQ_BYTE_ARRAY)
            return 1;
        return delta_strings(p, n, v, count, 0, 0);
    case PQ_DELTA_BYTE_ARRAY:
        if (physical != PQ_BYTE_ARRAY && physical != PQ_FLBA)
            return 1;
        return delta_strings(p, n, v, count, 1, physical == PQ_FLBA ? width : 0);
    case PQ_BYTE_STREAM_SPLIT:
    {
        if (physical != PQ_FLOAT && physical != PQ_DOUBLE && physical != PQ_INT32 &&
            physical != PQ_INT64 && physical != PQ_FLBA)
            return 1;
        if (count * (size_t)width > n || alloc_vals(v, physical, width, count))
            return 1;
        for (int k = 0; k < width; k++)
            for (size_t i = 0; i < count; i++)
                v->fixed[i * (size_t)width + (size_t)k] = p[(size_t)k * count + i];
        return 0;
    }
    }
    return 2; /* unsupported encoding */
}

/* ---- Conversion to Stata values ------------------------------------------- */
static double half_to_double(uint16_t h)
{
    int e = (h >> 10) & 31, m = h & 1023;
    double v;
    if (e == 0)
        v = ldexp((double)m, -24);
    else if (e == 31)
        v = m ? NAN : INFINITY;
    else
        v = ldexp((double)(m | 1024), e - 25);
    return h & 0x8000 ? -v : v;
}

/* Arrow's Decimal ToString: plain digits with the point inserted, or
 * scientific notation when the scale is negative or the adjusted exponent
 * is below -6. be holds a big-endian two's complement integer. */
void pq_decimal_text(const uint8_t *be, size_t n, int scale, char *out, size_t cap)
{
    uint32_t limb[9] = {0}; /* little-endian 32-bit limbs, up to 288 bits */
    int neg = n && (be[0] & 0x80);
    size_t nl = 0;
    if (n > 32)
    {
        snprintf(out, cap, "%s", "");
        return;
    }
    for (size_t i = 0; i < n; i++)
    {
        size_t bit = (n - 1 - i) * 8;
        limb[bit / 32] |= (uint32_t)be[i] << (bit % 32);
    }
    nl = (n * 8 + 31) / 32;
    if (neg)
    {
        /* sign-extend to whole limbs, then negate */
        size_t bits = n * 8;
        if (bits % 32)
            limb[nl - 1] |= ~0u << (bits % 32);
        uint64_t carry = 1;
        for (size_t i = 0; i < nl; i++)
        {
            uint64_t x = (uint64_t)(uint32_t)~limb[i] + carry;
            limb[i] = (uint32_t)x;
            carry = x >> 32;
        }
    }
    char digits[100];
    int nd = 0;
    for (;;)
    {
        int nonzero = 0;
        for (size_t i = 0; i < nl; i++)
            if (limb[i])
                nonzero = 1;
        if (!nonzero)
            break;
        uint64_t rem = 0;
        for (size_t i = nl; i-- > 0;)
        {
            uint64_t cur = (rem << 32) | limb[i];
            limb[i] = (uint32_t)(cur / 1000000000u);
            rem = cur % 1000000000u;
        }
        int more = 0;
        for (size_t i = 0; i < nl; i++)
            if (limb[i])
                more = 1;
        for (int k = 0; k < 9 && (more || rem); k++)
        {
            digits[nd++] = (char)('0' + rem % 10);
            rem /= 10;
        }
        if (nd > 90)
            break;
    }
    if (nd == 0)
        digits[nd++] = '0';
    /* digits are least significant first */
    char d[100];
    for (int i = 0; i < nd; i++)
        d[i] = digits[nd - 1 - i];
    d[nd] = 0;
    char buf[200];
    int pos = 0;
    if (neg)
        buf[pos++] = '-';
    /* Keep this helper safe even when called outside the validated reader. */
    int64_t adjusted = (int64_t)nd - 1 - scale;
    if (scale < 0 || adjusted < -6)
    {
        buf[pos++] = d[0];
        if (nd > 1)
        {
            buf[pos++] = '.';
            memcpy(buf + pos, d + 1, (size_t)nd - 1);
            pos += nd - 1;
        }
        pos += snprintf(buf + pos, sizeof(buf) - (size_t)pos, "E%s%" PRId64, adjusted >= 0 ? "+" : "",
                        adjusted);
    }
    else if (scale == 0)
    {
        memcpy(buf + pos, d, (size_t)nd);
        pos += nd;
    }
    else if (nd > scale)
    {
        memcpy(buf + pos, d, (size_t)(nd - scale));
        pos += nd - scale;
        buf[pos++] = '.';
        memcpy(buf + pos, d + nd - scale, (size_t)scale);
        pos += scale;
    }
    else
    {
        buf[pos++] = '0';
        buf[pos++] = '.';
        for (int i = 0; i < scale - nd; i++)
            buf[pos++] = '0';
        memcpy(buf + pos, d, (size_t)nd);
        pos += nd;
    }
    buf[pos] = 0;
    snprintf(out, cap, "%s", buf);
}

static int is_text(pq_arrow a)
{
    return a == PA_UTF8 || a == PA_BINARY || a == PA_FLBA || a == PA_DECIMAL128 ||
           a == PA_DECIMAL256 || a == PA_LARGE_UTF8 || a == PA_LARGE_BINARY;
}

/* Columns whose result depends on every row: text widths and dictionaries */
static int whole_column(pq_arrow a)
{
    return is_text(a) || a == PA_DICT;
}

/* How a column of type a holds its rows (see pq_hold) */
static pq_hold hold_of(pq_arrow a)
{
    switch (a)
    {
    case PA_BOOL:
    case PA_UINT8:
        return PQ_HOLD_U8;
    case PA_INT8:
        return PQ_HOLD_I8;
    case PA_INT16:
        return PQ_HOLD_I16;
    case PA_UINT16:
        return PQ_HOLD_U16;
    case PA_INT32:
    case PA_TIME32:
    case PA_DATE32:
        return PQ_HOLD_I32;
    case PA_UINT32:
        return PQ_HOLD_U32;
    case PA_INT64:
    case PA_UINT64:
        return PQ_HOLD_I64;
    case PA_FLOAT:
        return PQ_HOLD_F32;
    default:
        return is_text(a) ? PQ_HOLD_TEXT : PQ_HOLD_F64;
    }
}

size_t pq_hold_width(pq_hold h)
{
    switch (h)
    {
    case PQ_HOLD_I8:
    case PQ_HOLD_U8:
        return 1;
    case PQ_HOLD_I16:
    case PQ_HOLD_U16:
        return 2;
    case PQ_HOLD_F32:
    case PQ_HOLD_I32:
    case PQ_HOLD_U32:
        return 4;
    case PQ_HOLD_F64:
    case PQ_HOLD_I64:
        return 8;
    default:
        return 0;
    }
}

/* Row idx of a numeric column (not int64), from its value as a double: the
 * integer holds take back the integer x was made from exactly */
static inline void put_number(pq_values *out, size_t idx, double x)
{
    switch (out->hold)
    {
    case PQ_HOLD_F64:
        out->num[idx] = x;
        break;
    case PQ_HOLD_F32:
        ((float *)out->raw)[idx] = (float)x;
        break;
    case PQ_HOLD_I8:
        ((int8_t *)out->raw)[idx] = (int8_t)x;
        break;
    case PQ_HOLD_U8:
        ((uint8_t *)out->raw)[idx] = (uint8_t)x;
        break;
    case PQ_HOLD_I16:
        ((int16_t *)out->raw)[idx] = (int16_t)x;
        break;
    case PQ_HOLD_U16:
        ((uint16_t *)out->raw)[idx] = (uint16_t)x;
        break;
    case PQ_HOLD_I32:
        ((int32_t *)out->raw)[idx] = (int32_t)x;
        break;
    case PQ_HOLD_U32:
        ((uint32_t *)out->raw)[idx] = (uint32_t)x;
        break;
    default:
        break;
    }
}

int pq_number_at(const pq_values *v, size_t i, double *x)
{
    *x = 0;
    if (v->hold == PQ_HOLD_TEXT || i >= v->n)
        return 0;
    if (v->hold != PQ_HOLD_F64 && v->hold != PQ_HOLD_F32 && v->any_null && v->nulls[i])
        return 0;
    switch (v->hold)
    {
    case PQ_HOLD_F64:
        *x = v->num[i];
        break;
    case PQ_HOLD_F32:
        *x = ((const float *)v->raw)[i];
        break;
    case PQ_HOLD_I8:
        *x = ((const int8_t *)v->raw)[i];
        break;
    case PQ_HOLD_U8:
        *x = ((const uint8_t *)v->raw)[i];
        break;
    case PQ_HOLD_I16:
        *x = ((const int16_t *)v->raw)[i];
        break;
    case PQ_HOLD_U16:
        *x = ((const uint16_t *)v->raw)[i];
        break;
    case PQ_HOLD_I32:
        *x = (double)((const int32_t *)v->raw)[i] + (v->field->arrow == PA_DATE32 ? 3653.0 : 0.0);
        break;
    case PQ_HOLD_U32:
        *x = ((const uint32_t *)v->raw)[i];
        break;
    case PQ_HOLD_I64:
        *x = (double)v->i64[i];
        break;
    default:
        return 0;
    }
    return !isnan(*x);
}

/* Row idx is missing */
static inline void put_missing(pq_values *out, size_t idx)
{
    switch (out->hold)
    {
    case PQ_HOLD_F64:
        out->num[idx] = NAN;
        break;
    case PQ_HOLD_F32:
        ((float *)out->raw)[idx] = NAN;
        break;
    case PQ_HOLD_TEXT:
        break;
    default:
        if (out->nulls)
        {
            out->nulls[idx] = 1;
            out->any_null = 1;
        }
        break;
    }
}

static uint64_t hash_bytes(const uint8_t *p, size_t n)
{
    uint64_t h = 1469598103934665603ull;
    for (size_t i = 0; i < n; i++)
        h = (h ^ p[i]) * 1099511628211ull;
    return h;
}

/* The code of a dictionary entry, appended when new (entries keep the order
   in which Arrow unifies them: each dictionary page in turn, then values of
   pages that are not dictionary encoded, in order of appearance) */
static int dict_code(pq_values *v, const uint8_t *p, size_t n, uint32_t *code)
{
    if ((v->dn + 1) * 2 > v->dhcap)
    {
        size_t cap = v->dhcap ? v->dhcap * 2 : 1024;
        uint32_t *h = calloc(cap, sizeof(uint32_t));
        if (!h)
            return 909;
        for (size_t e = 0; e < v->dn; e++)
        {
            size_t at = (size_t)hash_bytes(v->dbytes + v->doff[e], (size_t)(v->doff[e + 1] - v->doff[e])) & (cap - 1);
            while (h[at])
                at = (at + 1) & (cap - 1);
            h[at] = (uint32_t)e + 1;
        }
        free(v->dhash);
        v->dhash = h;
        v->dhcap = cap;
    }
    size_t at = (size_t)hash_bytes(p, n) & (v->dhcap - 1);
    while (v->dhash[at])
    {
        size_t e = v->dhash[at] - 1, len = (size_t)(v->doff[e + 1] - v->doff[e]);
        if (len == n && (!n || !memcmp(v->dbytes + v->doff[e], p, n)))
        {
            *code = (uint32_t)e;
            return 0;
        }
        at = (at + 1) & (v->dhcap - 1);
    }
    if (v->dn >= UINT32_MAX - 1)
        return 1;
    if (v->dn + 2 > v->dcap)
    {
        size_t cap = v->dcap ? v->dcap * 2 : 256;
        uint64_t *o = realloc(v->doff, cap * sizeof(uint64_t));
        if (!o)
            return 909;
        v->doff = o;
        v->dcap = cap;
        if (!v->dn)
            v->doff[0] = 0;
    }
    if (v->dbcap - v->dbn < n + 1)
    {
        size_t cap = v->dbcap ? v->dbcap : 4096;
        while (cap - v->dbn < n + 1)
            cap *= 2;
        uint8_t *b = realloc(v->dbytes, cap);
        if (!b)
            return 909;
        v->dbytes = b;
        v->dbcap = cap;
    }
    memcpy(v->dbytes + v->dbn, p, n);
    v->dbn += n;
    v->doff[v->dn + 1] = v->dbn;
    v->dhash[at] = (uint32_t)v->dn + 1;
    *code = (uint32_t)v->dn++;
    if (n > v->dmax_len)
        v->dmax_len = n;
    return 0;
}

/* Room for need more bytes after the used ones, rows [0, done) of out
 * being stored. Those rows predict the bytes of all out->n, so the bytes
 * move (a copy into fresh pages) a few times, not once per doubling. */
static int text_room(pq_values *out, size_t used, size_t need, size_t done)
{
    if (out->capbytes - used >= need)
        return 0;
    size_t cap = out->capbytes ? out->capbytes : 4096;
    if (used > SIZE_MAX / 4 || need > SIZE_MAX / 4 || cap > SIZE_MAX / 4)
        return 909;
    size_t want = used + need;
    if (done && done < out->n)
    {
        double est = (double)want / (double)done * (double)out->n * 1.0625;
        if (est < (double)(SIZE_MAX / 4) && (size_t)est > want)
            want = (size_t)est;
    }
    else if (want < 2 * cap)
        want = 2 * cap;
    /* at least half as much again, however low the estimate */
    if (want < cap + cap / 2)
        want = cap + cap / 2;
    uint8_t *b = realloc(out->bytes, want);
    if (!b)
        return 909;
    out->bytes = b;
    out->capbytes = want;
    return 0;
}

static int put_bytes(pq_values *out, size_t row, const uint8_t *p, size_t n)
{
    if (text_room(out, out->nbytes, n, row + 1))
        return 909;
    if (n)
        memcpy(out->bytes + out->nbytes, p, n);
    out->nbytes += n;
    out->off[row + 1] = out->nbytes;
    if (n && memchr(p, 0, n))
        out->has_nul = 1;
    return 0;
}

/* Stores the value of one row; idx is the row's position in out (or
 * SIZE_MAX when the row is only measured). */
static int emit(pq_values *out, const pq_field *fd, size_t idx, const pq_vals *v, size_t k)
{
    /* No successful decode may expose an absent or undersized value buffer. */
    if (k >= v->count || (idx != SIZE_MAX && idx >= out->n))
        return 1;
    if (fd->physical == PQ_BYTE_ARRAY) {
        if (!v->strs || (!v->strs[k].p && v->strs[k].n)) return 1;
    } else if (!v->fixed || v->width <= 0) {
        return 1;
    }
    pq_arrow a = fd->arrow;
    if (a == PA_DICT)
    {
        uint32_t code;
        int rc = dict_code(out, v->strs[k].p, v->strs[k].n, &code);
        if (rc || idx == SIZE_MAX)
            return rc;
        out->num[idx] = code;
        return 0;
    }
    if (is_text(a))
    {
        uint8_t tmp[64];
        const uint8_t *p;
        size_t n;
        char text[120];
        if (a == PA_DECIMAL128 || a == PA_DECIMAL256)
        {
            if (fd->physical == PQ_INT32 || fd->physical == PQ_INT64)
            {
                int w = fd->physical == PQ_INT32 ? 4 : 8;
                for (int b = 0; b < w; b++)
                    tmp[b] = v->fixed[k * (size_t)w + (size_t)(w - 1 - b)];
                p = tmp;
                n = (size_t)w;
            }
            else if (fd->physical == PQ_BYTE_ARRAY)
            {
                p = v->strs[k].p;
                n = v->strs[k].n;
            }
            else
            {
                p = v->fixed + k * (size_t)v->width;
                n = (size_t)v->width;
            }
            if (n > 32)
                return 1;
            if (idx == SIZE_MAX)
                return 0;
            pq_decimal_text(p, n, fd->scale, text, sizeof(text));
            p = (const uint8_t *)text;
            n = strlen(text);
        }
        else if (fd->physical == PQ_BYTE_ARRAY)
        {
            p = v->strs[k].p;
            n = v->strs[k].n;
        }
        else
        {
            p = v->fixed + k * (size_t)v->width;
            n = (size_t)v->width;
        }
        if (n > out->max_len)
            out->max_len = n;
        if (idx == SIZE_MAX)
            return 0;
        return put_bytes(out, idx, p, n);
    }
    if (idx == SIZE_MAX)
        return 0;
    const uint8_t *f = v->fixed + k * (size_t)v->width;
    int32_t i32 = 0;
    int64_t i64 = 0;
    if (v->width == 4)
        memcpy(&i32, f, 4);
    if (v->width == 8)
        memcpy(&i64, f, 8);
    double x = 0;
    switch (a)
    {
    case PA_BOOL:
        x = f[0] ? 1 : 0;
        break;
    case PA_INT8:
        x = (int8_t)i32;
        break;
    case PA_INT16:
        x = (int16_t)i32;
        break;
    case PA_INT32:
        x = i32;
        break;
    case PA_UINT8:
        x = (uint8_t)i32;
        break;
    case PA_UINT16:
        x = (uint16_t)i32;
        break;
    case PA_UINT32:
        x = (uint32_t)i32;
        break;
    case PA_INT64:
    case PA_UINT64:
        out->i64[idx] = i64;
        if (a == PA_INT64 ? (i64 < -2147483647LL || i64 > 2147483620LL)
                          : (uint64_t)i64 > 2147483620ULL)
            out->wide = 1;
        out->any = 1;
        return 0;
    case PA_HALF:
    {
        uint16_t h = (uint16_t)(f[0] | f[1] << 8);
        x = half_to_double(h);
        break;
    }
    case PA_FLOAT:
    {
        float fl;
        memcpy(&fl, f, 4);
        x = fl;
        break;
    }
    case PA_DOUBLE:
        memcpy(&x, f, 8);
        break;
    case PA_DATE32:
        x = (double)i32 + 3653.0;
        break;
    case PA_TIME32:
        x = i32;
        break;
    case PA_TIME64:
        x = (double)(i64 / (fd->unit == 2 ? 1000 : 1000000));
        break;
    case PA_TIMESTAMP:
        if (fd->physical == PQ_INT96)
        {
            uint64_t nanos;
            uint32_t julian;
            memcpy(&nanos, f, 8);
            memcpy(&julian, f + 8, 4);
            /* Arrow's conversion: unsigned arithmetic that wraps, and a
               Julian day of zero reads as the epoch */
            int64_t ns = julian ? (int64_t)(((uint64_t)julian - 2440588u) * 86400000000000ull + nanos)
                                : 0;
            x = (double)(ns / 1000000) + 315619200000.0;
        }
        else
        {
            int64_t ms = fd->unit == 1 ? i64 : fd->unit == 2 ? i64 / 1000 : i64 / 1000000;
            x = (double)ms + 315619200000.0;
        }
        break;
    default:
        return 1;
    }
    if (a == PA_DATE32)
        ((int32_t *)out->raw)[idx] = i32;
    else
        put_number(out, idx, x);
    if (!isnan(x) && (!out->any || x > out->maxv))
        out->maxv = x;
    if (!isnan(x))
        out->any = 1;
    return 0;
}

/* ---- Whole pages --------------------------------------------------------------
 * A page of the common types is converted in one loop instead of one emit()
 * per row, with the same results: emit()'s checks cannot fail for these
 * types (a page holds exactly one value per present row, and every kept row
 * lies inside out), so only the kept rows need visiting. */

/* Numeric columns emit() converts from a fixed-width value of their physical
 * type: 1 when page_numbers() handles the field */
static int fast_numbers(const pq_field *fd)
{
    switch (fd->arrow)
    {
    case PA_INT8:
    case PA_INT16:
    case PA_INT32:
    case PA_UINT8:
    case PA_UINT16:
    case PA_UINT32:
    case PA_DATE32:
    case PA_TIME32:
        return fd->physical == PQ_INT32;
    case PA_INT64:
    case PA_UINT64:
    case PA_TIME64:
        return fd->physical == PQ_INT64;
    case PA_TIMESTAMP:
        return fd->physical == PQ_INT64;
    case PA_FLOAT:
        return fd->physical == PQ_FLOAT;
    case PA_DOUBLE:
        return fd->physical == PQ_DOUBLE;
    default:
        return 0;
    }
}

/* Text columns stored as byte arrays: 1 when page_texts() handles the field */
static int fast_texts(const pq_field *fd)
{
    return fd->physical == PQ_BYTE_ARRAY &&
           (fd->arrow == PA_UTF8 || fd->arrow == PA_BINARY || fd->arrow == PA_LARGE_UTF8 ||
            fd->arrow == PA_LARGE_BINARY);
}

/* The page's rows [*lo, *hi) that lie in [first, last]; p0 is its first row */
static void kept_rows(int64_t p0, size_t nv, int64_t first, int64_t last, size_t *lo, size_t *hi)
{
    int64_t a = first - p0, b = last - p0 + 1;
    if (a < 0)
        a = 0;
    if (b > (int64_t)nv)
        b = (int64_t)nv;
    *lo = (size_t)a;
    *hi = b > a ? (size_t)b : (size_t)a;
}

/* Stores the kept rows of a numeric page (as emit() does row by row). defs
 * is NULL for a required column. */
static void page_numbers(pq_values *out, const pq_field *fd, const uint8_t *src,
                         const uint32_t *defs, size_t nv, int64_t p0, int64_t first, int64_t last)
{
    size_t lo, hi, k = 0;
    kept_rows(p0, nv, first, last, &lo, &hi);
    if (lo >= hi)
        return;
    if (defs)
        for (size_t i = 0; i < lo; i++)
            k += defs[i];
    else
        k = lo;
    const size_t base = (size_t)(p0 - first); /* idx = base + i */
    uint8_t *nulls = out->nulls;
    int any_null = out->any_null;
    pq_arrow a = fd->arrow;
    if (a == PA_INT64 || a == PA_UINT64)
    {
        int64_t *dst = out->i64;
        int wide = out->wide, any = out->any;
        for (size_t i = lo; i < hi; i++)
        {
            if (defs && !defs[i])
            {
                if (nulls)
                {
                    nulls[base + i] = 1;
                    any_null = 1;
                }
                continue;
            }
            int64_t x;
            memcpy(&x, src + 8 * k++, 8);
            dst[base + i] = x;
            if (a == PA_INT64 ? (x < -2147483647LL || x > 2147483620LL)
                              : (uint64_t)x > 2147483620ULL)
                wide = 1;
            any = 1;
        }
        out->wide = wide;
        out->any = any;
        out->any_null = any_null;
        return;
    }
    double maxv = out->maxv;
    int any = out->any;
    const int unit = fd->unit;
    /* T: the column's hold (hold_of); MISSING: what a missing row leaves;
       CONVERT sets the held value and x, the value as a double */
#define PQ_PAGE_LOOP(T, MISSING, W, CONVERT)                                                       \
    {                                                                                              \
        T *dst = (T *)out->raw;                                                                    \
        for (size_t i = lo; i < hi; i++)                                                           \
        {                                                                                          \
            if (defs && !defs[i])                                                                  \
            {                                                                                      \
                MISSING;                                                                           \
                continue;                                                                          \
            }                                                                                      \
            const uint8_t *f = src + (size_t)(W) * k++;                                            \
            double x;                                                                              \
            T held;                                                                                \
            CONVERT;                                                                               \
            dst[base + i] = held;                                                                  \
            if (!isnan(x) && (!any || x > maxv))                                                   \
                maxv = x;                                                                          \
            if (!isnan(x))                                                                         \
                any = 1;                                                                           \
        }                                                                                          \
    }
#define PQ_NULL                                                                                    \
    if (nulls)                                                                                     \
    {                                                                                              \
        nulls[base + i] = 1;                                                                       \
        any_null = 1;                                                                              \
    }
#define PQ_NAN dst[base + i] = NAN
#define PQ_I32 int32_t i32; memcpy(&i32, f, 4)
#define PQ_I64 int64_t i64; memcpy(&i64, f, 8)
    switch (a)
    {
    case PA_INT8:
        PQ_PAGE_LOOP(int8_t, PQ_NULL, 4, PQ_I32; held = (int8_t)i32; x = held)
        break;
    case PA_INT16:
        PQ_PAGE_LOOP(int16_t, PQ_NULL, 4, PQ_I32; held = (int16_t)i32; x = held)
        break;
    case PA_INT32:
    case PA_TIME32:
        PQ_PAGE_LOOP(int32_t, PQ_NULL, 4, PQ_I32; held = i32; x = i32)
        break;
    case PA_UINT8:
        PQ_PAGE_LOOP(uint8_t, PQ_NULL, 4, PQ_I32; held = (uint8_t)i32; x = held)
        break;
    case PA_UINT16:
        PQ_PAGE_LOOP(uint16_t, PQ_NULL, 4, PQ_I32; held = (uint16_t)i32; x = held)
        break;
    case PA_UINT32:
        PQ_PAGE_LOOP(uint32_t, PQ_NULL, 4, PQ_I32; held = (uint32_t)i32; x = held)
        break;
    case PA_DATE32:
        PQ_PAGE_LOOP(int32_t, PQ_NULL, 4, PQ_I32; held = i32; x = (double)i32 + 3653.0)
        break;
    case PA_FLOAT:
        PQ_PAGE_LOOP(float, PQ_NAN, 4, memcpy(&held, f, 4); x = held)
        break;
    case PA_DOUBLE:
        PQ_PAGE_LOOP(double, PQ_NAN, 8, memcpy(&x, f, 8); held = x)
        break;
    case PA_TIME64:
        PQ_PAGE_LOOP(double, PQ_NAN, 8, PQ_I64; x = (double)(i64 / (unit == 2 ? 1000 : 1000000)); held = x)
        break;
    case PA_TIMESTAMP:
        PQ_PAGE_LOOP(double, PQ_NAN, 8, PQ_I64;
                     int64_t ms = unit == 1 ? i64 : unit == 2 ? i64 / 1000 : i64 / 1000000;
                     x = (double)ms + 315619200000.0; held = x)
        break;
    default:
        break;
    }
#undef PQ_PAGE_LOOP
#undef PQ_NULL
#undef PQ_NAN
#undef PQ_I32
#undef PQ_I64
    out->maxv = maxv;
    out->any = any;
    out->any_null = any_null;
}

/* n bytes from src to dst, reading and writing only those bytes: short
 * values in two overlapping word copies rather than a call */
static inline void copy_value(uint8_t *dst, const uint8_t *src, size_t n)
{
    if (n > 16)
        memcpy(dst, src, n);
    else if (n >= 8)
    {
        uint64_t a, b;
        memcpy(&a, src, 8);
        memcpy(&b, src + n - 8, 8);
        memcpy(dst, &a, 8);
        memcpy(dst + n - 8, &b, 8);
    }
    else if (n >= 4)
    {
        uint32_t a, b;
        memcpy(&a, src, 4);
        memcpy(&b, src + n - 4, 4);
        memcpy(dst, &a, 4);
        memcpy(dst + n - 4, &b, 4);
    }
    else
        for (size_t i = 0; i < n; i++)
            dst[i] = src[i];
}

/* Stores the kept rows of a byte-array text page and measures every value
 * of it (as emit() and put_bytes() do row by row). Returns 0, 1 for a value
 * without data, or 909. */
static int page_texts(pq_values *out, const pq_vals *v, const uint32_t *defs, size_t nv,
                      int64_t p0, int64_t first, int64_t last)
{
    const pq_str *s = v->strs;
    size_t present = v->count, longest = out->max_len;
    for (size_t k = 0; k < present; k++)
    {
        if (!s[k].p && s[k].n)
            return 1;
        if (s[k].n > longest)
            longest = s[k].n;
    }
    out->max_len = longest;
    size_t lo, hi, k = 0;
    kept_rows(p0, nv, first, last, &lo, &hi);
    if (lo >= hi)
        return 0;
    if (defs)
        for (size_t i = 0; i < lo; i++)
            k += defs[i];
    else
        k = lo;
    /* The kept values' bytes, then room for them at once */
    size_t need = 0, k1 = k;
    for (size_t i = lo; i < hi; i++)
        if (!defs || defs[i])
            need += s[k1++].n;
    const size_t base = (size_t)(p0 - first), start = out->nbytes;
    if (text_room(out, out->nbytes, need, base + hi))
        return 909;
    size_t at = start;
    uint64_t *off = out->off;
    uint8_t *bytes = out->bytes;
    for (size_t i = lo; i < hi; i++)
    {
        if (defs && !defs[i])
        {
            off[base + i + 1] = at;
            continue;
        }
        size_t n = s[k].n;
        copy_value(bytes + at, s[k].p, n);
        k++;
        at += n;
        off[base + i + 1] = at;
    }
    out->nbytes = at;
    if (at > start && memchr(bytes + start, 0, at - start))
        out->has_nul = 1;
    return 0;
}

/* page_texts() straight from a page, without listing its values first:
 * PLAIN values from [p, end) (codes NULL), or the entries dict[codes[k]].
 * Returns 0, 1 for a value running past the page, or 909. */
static int page_texts_direct(pq_values *out, const uint8_t *p, const uint8_t *end,
                             const uint32_t *codes, const pq_str *dict, const uint32_t *defs,
                             size_t nv, int64_t p0, int64_t first, int64_t last)
{
    size_t lo, hi;
    kept_rows(p0, nv, first, last, &lo, &hi);
    const size_t base = (size_t)(p0 - first), start = out->nbytes;
    size_t at = start, longest = out->max_len, k = 0;
    uint64_t *off = out->off;
    uint8_t *bytes = out->bytes;
    size_t cap = out->capbytes;
    for (size_t i = 0; i < nv; i++)
    {
        const int keep = i >= lo && i < hi;
        if (defs && !defs[i])
        {
            if (keep)
                off[base + i + 1] = at;
            continue;
        }
        const uint8_t *v;
        size_t n;
        if (codes)
        {
            v = dict[codes[k]].p;
            n = dict[codes[k]].n;
            k++;
        }
        else
        {
            if (end - p < 4)
                return 1;
            n = le32(p);
            p += 4;
            if (n > (size_t)(end - p))
                return 1;
            v = p;
            p += n;
        }
        longest = n > longest ? n : longest;
        if (!keep)
            continue;
        if (cap - at < n)
        {
            if (text_room(out, at, n, base + i + 1))
                return 909;
            bytes = out->bytes;
            cap = out->capbytes;
        }
        copy_value(bytes + at, v, n);
        at += n;
        off[base + i + 1] = at;
    }
    out->max_len = longest;
    out->nbytes = at;
    if (at > start && memchr(out->bytes + start, 0, at - start))
        out->has_nul = 1;
    return 0;
}

/* ---- Pages ------------------------------------------------------------------ */
/* A reader's buffers, reused from page to page and row group to row group */
typedef struct
{
    uint8_t *chunk, *page, *dictpage;
    size_t chunk_cap, page_cap, dictpage_cap;
    uint32_t *defs;
    size_t defs_cap;
    pq_vals vals, dict;
    void *zstd;
} pq_buffers;

static void buffers_free(pq_buffers *b)
{
    free(b->chunk);
    free(b->page);
    free(b->dictpage);
    free(b->defs);
    free(b->zstd);
    vals_free(&b->vals);
    vals_free(&b->dict);
}

/* Readers' buffers kept between the tasks of a decode, from pq_buffers_keep()
 * to pq_buffers_release(): a task takes a set that an earlier one grew,
 * whose pages are already in memory, rather than faulting in fresh ones
 * (megabytes a task). Outside that, a reader frees its buffers when done. */
#define PQ_BUFFER_SETS 256
static pthread_mutex_t kept_lock = PTHREAD_MUTEX_INITIALIZER;
static pq_buffers *kept[PQ_BUFFER_SETS];
static int nkept, keeping;

static pq_buffers *buffers_take(void)
{
    pq_buffers *b = NULL;
    pthread_mutex_lock(&kept_lock);
    if (nkept)
        b = kept[--nkept];
    pthread_mutex_unlock(&kept_lock);
    return b ? b : calloc(1, sizeof(pq_buffers));
}

static void buffers_give(pq_buffers *b)
{
    pthread_mutex_lock(&kept_lock);
    if (keeping && nkept < PQ_BUFFER_SETS)
    {
        kept[nkept++] = b;
        b = NULL;
    }
    pthread_mutex_unlock(&kept_lock);
    if (b)
    {
        buffers_free(b);
        free(b);
    }
}

void pq_buffers_keep(void)
{
    pthread_mutex_lock(&kept_lock);
    keeping = 1;
    pthread_mutex_unlock(&kept_lock);
}

void pq_buffers_release(void)
{
    pthread_mutex_lock(&kept_lock);
    keeping = 0;
    while (nkept)
    {
        pq_buffers *b = kept[--nkept];
        buffers_free(b);
        free(b);
    }
    pthread_mutex_unlock(&kept_lock);
}

typedef struct
{
    pq_file *f;
    const pq_field *fd;
    pq_values *out;
    int64_t row;   /* first row of the group */
    int64_t first, last;
    int measure;   /* text lengths over every row */
    char *err;
    size_t errcap;
    FILE *fp; /* this reader's own handle */
    pq_buffers *b;
} pq_ctx;

static int fail(pq_ctx *c, const char *message)
{
    snprintf(c->err, c->errcap, "%s", message);
    return 691;
}

static int read_chunk(pq_file *f, FILE *fp, const pq_chunk *ch, pq_buffers *b, size_t *len)
{
    int64_t start = ch->data_offset;
    if (ch->dict_offset > 0 && ch->dict_offset < start)
        start = ch->dict_offset;
    int64_t n = ch->total_compressed;
    if (start < 4 || n <= 0 || start > f->size || n > f->size - start)
        return 1;
    if (!scratch_reserve((void **)&b->chunk, &b->chunk_cap, (size_t)n))
        return 909;
    if (ctools_fseek(fp, start, SEEK_SET) || fread(b->chunk, 1, (size_t)n, fp) != (size_t)n)
        return 1;
    *len = (size_t)n;
    return 0;
}

/* Decodes (check_only: decompresses) one column chunk of a row group */
static int read_group(pq_ctx *c, const pq_chunk *ch, int64_t nrows, int leaf_only)
{
    const pq_field *fd = c->fd;
    pq_buffers *b = c->b;
    size_t len = 0;
    int have_dict = 0, rc = 0;
    if (!ch->has_meta || ch->has_path)
        return fail(c, "column chunk metadata is missing or refers to another file");
    if (ch->num_values == 0 && nrows == 0)
        return 0;
    if ((rc = read_chunk(c->f, c->fp, ch, b, &len)))
        return rc == 909 ? 909 : fail(c, "column chunk lies outside the file");
    const uint8_t *buf = b->chunk;
    size_t pos = 0;
    int64_t done = 0, values_seen = 0;
    int64_t want = leaf_only ? ch->num_values : nrows;
    while ((leaf_only ? values_seen : done) < want)
    {
        pq_page h;
        size_t used;
        if (pos >= len || pq_page_header(buf + pos, len - pos, &h, &used))
        {
            rc = fail(c, "Couldn't deserialize thrift: page header is corrupt");
            break;
        }
        pos += used;
        if ((size_t)h.csize > len - pos)
        {
            rc = fail(c, "page lies outside its column chunk");
            break;
        }
        const uint8_t *body = buf + pos;
        pos += (size_t)h.csize;
        if (h.type == 1)
            continue;
        if (h.type != 0 && h.type != 2 && h.type != 3)
            continue;
        /* Levels of a v2 page are stored uncompressed before the values */
        size_t lev = h.type == 3 ? (size_t)h.def_len + (size_t)h.rep_len : 0;
        if (lev > (size_t)h.csize || lev > (size_t)h.usize)
        {
            rc = fail(c, "page level sizes are inconsistent");
            break;
        }
        size_t usize = (size_t)h.usize;
        /* Reject an impossible uncompressed page before trusting its declared
         * allocation size. V2 levels are included in both size fields. */
        int codec = h.type == 3 && !h.compressed ? PQ_UNCOMPRESSED : ch->codec;
        if (codec == PQ_UNCOMPRESSED && h.csize != h.usize) {
            rc = fail(c, "uncompressed page sizes are inconsistent");
            break;
        }
        /* The entire chunk stays alive through this row group. Uncompressed
         * pages (including dictionaries) can borrow its bytes directly. */
        const uint8_t *page = body;
        if (codec != PQ_UNCOMPRESSED)
        {
            if (!(h.type == 2 ? scratch_reserve((void **)&b->dictpage, &b->dictpage_cap, usize + 1)
                              : scratch_reserve((void **)&b->page, &b->page_cap, usize + 1)))
            {
                rc = 909;
                break;
            }
            uint8_t *dst = h.type == 2 ? b->dictpage : b->page;
            memcpy(dst, body, lev);
            const char *msg = pq_decompress_with(codec, body + lev, (size_t)h.csize - lev,
                                                 dst + lev, usize - lev, &b->zstd);
            if (msg)
            {
                rc = fail(c, msg);
                break;
            }
            page = dst;
        }
        if (h.type == 2)
        {
            if (leaf_only)
                continue;
            int width = fixed_width(fd->physical, fd->type_length);
            if ((h.encoding != PQ_PLAIN && h.encoding != PQ_PLAIN_DICTIONARY) ||
                (rc = plain(page, usize, fd->physical, width, &b->dict, (size_t)h.num_values)))
            {
                rc = rc == 909 ? 909 : fail(c, "dictionary page is corrupt");
                break;
            }
            have_dict = 1;
            /* A dictionary column takes every entry, used or not, in order */
            for (size_t e = 0; fd->arrow == PA_DICT && e < b->dict.count && !rc; e++)
            {
                uint32_t code;
                rc = dict_code(c->out, b->dict.strs[e].p, b->dict.strs[e].n, &code);
                if (rc && rc != 909)
                    rc = fail(c, "too many dictionary entries");
            }
            if (rc)
                break;
            continue;
        }
        values_seen += h.num_values;
        if (leaf_only)
            continue;
        size_t nv = (size_t)h.num_values;
        if (nv > (size_t)(nrows - done))
        {
            rc = fail(c, "a page holds more values than its row group has rows");
            break;
        }
        /* Definition levels (flat columns: 0 null, 1 present) */
        const uint8_t *vp = page;
        size_t vn = usize;
        size_t present = nv;
        const uint32_t *page_defs = NULL;
        if (h.type == 3)
        {
            vp += lev;
            vn -= lev;
        }
        if (fd->max_def)
        {
            const int packed = h.type != 3 && h.def_enc == PQ_BIT_PACKED;
            const uint8_t *levels = page;
            size_t dl;
            if (h.type == 3)
            {
                levels += h.rep_len;
                dl = (size_t)h.def_len;
            }
            else
            {
                if (packed)
                    dl = (nv + 7) / 8;
                else
                {
                    if (usize < 4)
                        return fail(c, "definition levels are corrupt");
                    dl = le32(page);
                    levels += 4;
                    vn -= 4;
                }
                if (dl > vn)
                    return fail(c, "definition levels are corrupt");
                vp = levels + dl;
                vn -= dl;
            }
            if (packed || !all_present(levels, dl, nv))
            {
                if (!scratch_reserve((void **)&b->defs, &b->defs_cap, (nv + 1) * sizeof(uint32_t)))
                    return 909;
                if (packed)
                {
                    /* Arrow reads the least significant bit first. */
                    for (size_t i = 0; i < nv; i++)
                        b->defs[i] = (levels[i >> 3] >> (i & 7)) & 1;
                }
                else if (rle_decode(levels, dl, 1, b->defs, nv))
                    return fail(c, "definition levels are corrupt");
                present = 0;
                for (size_t i = 0; i < nv; i++)
                    present += b->defs[i];
                if (present < nv)
                    page_defs = b->defs;
            }
        }
        /* Rows of this page that are needed at all */
        int64_t p0 = c->row + done, p1 = p0 + (int64_t)nv - 1;
        int in_range = !(p1 < c->first || p0 > c->last);
        if (!in_range && !(c->measure == 2 || (c->measure && whole_column(fd->arrow))))
        {
            done += (int64_t)nv;
            continue;
        }
        /* Text in the two common encodings goes straight into the column */
        const int coded = h.encoding == PQ_PLAIN_DICTIONARY || h.encoding == PQ_RLE_DICTIONARY;
        if (fast_texts(fd) && (h.encoding == PQ_PLAIN || (coded && have_dict)))
        {
            const uint32_t *codes = NULL;
            int e = 0;
            if (coded)
            {
                if (vn < 1 && present)
                    e = 1;
                else if (!scratch_reserve((void **)&b->vals.codes, &b->vals.codes_cap,
                                          (present ? present : 1) * sizeof(uint32_t)))
                    e = 909;
                else if (present && rle_decode(vp + 1, vn - 1, vp[0], b->vals.codes, present))
                    e = 1;
                else
                {
                    uint32_t most = 0;
                    for (size_t i = 0; i < present; i++)
                        most = b->vals.codes[i] > most ? b->vals.codes[i] : most;
                    if (present && most >= b->dict.count)
                        e = 1;
                    codes = b->vals.codes;
                }
            }
            if (!e)
                e = page_texts_direct(c->out, vp, vp + vn, codes, b->dict.strs,
                                      page_defs, nv, p0, c->first, c->last);
            if (e)
            {
                rc = e == 909 ? 909 : fail(c, "page values are corrupt");
                break;
            }
            done += (int64_t)nv;
            if (c->row + done > c->last && !(c->measure == 2 || (c->measure && whole_column(fd->arrow))))
                break;
            continue;
        }
        /* Plain numeric values are already the exact fixed-width input
         * page_numbers consumes. Validate the payload before borrowing it. */
        const int numeric = fast_numbers(fd);
        const int direct = numeric && h.encoding == PQ_PLAIN;
        int d = direct ? present > vn / (size_t)fixed_width(fd->physical, 0)
                       : decode_values(vp, vn, h.encoding, fd, have_dict ? &b->dict : NULL,
                                       &b->vals, present);
        if (d)
        {
            rc = d == 909 ? 909
                 : d == 2 ? fail(c, "the page uses an encoding cimport parquet does not read")
                          : fail(c, "page values are corrupt");
            break;
        }
        /* The common types a page at a time; the rest row by row */
        int whole = 0;
        if (direct || (numeric && b->vals.fixed && b->vals.width == fixed_width(fd->physical, 0)))
        {
            page_numbers(c->out, fd, direct ? vp : b->vals.fixed, page_defs, nv, p0, c->first, c->last);
            whole = 1;
        }
        else if (fast_texts(fd) && b->vals.strs)
        {
            int e = page_texts(c->out, &b->vals, page_defs, nv, p0, c->first, c->last);
            if (e)
                rc = e == 909 ? 909 : fail(c, "a value cannot be converted");
            whole = 1;
        }
        size_t k = 0;
        for (size_t i = 0; i < nv && !rc && !whole; i++)
        {
            int64_t r = p0 + (int64_t)i;
            size_t idx = (r >= c->first && r <= c->last) ? (size_t)(r - c->first) : SIZE_MAX;
            if (page_defs && !page_defs[i])
            {
                if (idx != SIZE_MAX && c->out->off)
                    c->out->off[idx + 1] = c->out->nbytes;
                else if (idx != SIZE_MAX)
                    put_missing(c->out, idx);
                continue;
            }
            int e = emit(c->out, fd, idx, &b->vals, k++);
            if (e)
                rc = e == 909 ? 909 : fail(c, "a value cannot be converted");
        }
        done += (int64_t)nv;
        if (rc)
            break;
        /* Past the requested rows: only text needs the rest, for lengths */
        if (c->row + done > c->last && !(c->measure == 2 || (c->measure && whole_column(fd->arrow))))
            break;
    }
    if (!rc && leaf_only && values_seen < want)
        rc = fail(c, "column chunk ends early");
    return rc;
}

void pq_values_free(pq_values *v)
{
    free(v->raw);
    free(v->nulls);
    free(v->off);
    free(v->bytes);
    free(v->doff);
    free(v->dbytes);
    free(v->dhash);
    memset(v, 0, sizeof(*v));
}

int pq_alloc_column(const pq_field *field, int64_t first, int64_t last, pq_values *out)
{
    memset(out, 0, sizeof(*out));
    out->field = field;
    size_t n = last >= first ? (size_t)(last - first + 1) : 0;
    out->n = n;
    out->hold = hold_of(field->arrow);
    if (out->hold == PQ_HOLD_TEXT)
    {
        out->off = calloc(n + 1, sizeof(uint64_t));
        return out->off ? 0 : 909;
    }
    /* Every kept row is written, as a value or as missing */
    out->raw = malloc((n ? n : 1) * pq_hold_width(out->hold));
    if (!out->raw)
        return 909;
    if (out->hold == PQ_HOLD_F64)
        out->num = out->raw;
    else if (out->hold == PQ_HOLD_I64)
        out->i64 = out->raw;
    if (out->hold != PQ_HOLD_F64 && out->hold != PQ_HOLD_F32 && field->max_def)
    {
        out->nulls = calloc(n ? n : 1, 1);
        if (!out->nulls)
            return 909;
    }
    return 0;
}

int pq_read_groups(pq_file *f, const pq_field *field, int g0, int g1, int64_t first, int64_t last,
                   int measure_all, pq_values *out, char *err, size_t errcap)
{
    pq_buffers *buffers = buffers_take();
    if (!buffers)
        return 909;
    pq_ctx c = {f, field, out, 0, first, last, measure_all, err, errcap, NULL, buffers};
    c.fp = ctools_fopen(f->path, "rb");
    if (!c.fp)
    {
        buffers_give(buffers);
        snprintf(err, errcap, "the file could not be read");
        return 691;
    }
    int64_t row = 0;
    for (int g = 0; g < g0; g++)
        row += f->groups[g].num_rows;
    for (int g = g0; g < g1; g++)
    {
        int64_t nr = f->groups[g].num_rows;
        c.row = row;
        int needed = !(row + nr - 1 < first || row > last);
        if (nr > 0 && (needed || measure_all == 2 || (measure_all && whole_column(field->arrow))))
        {
            int rc = read_group(&c, &f->groups[g].chunks[field->leaf], nr, 0);
            if (rc)
            {
                fclose(c.fp);
                buffers_give(buffers);
                return rc;
            }
        }
        row += nr;
    }
    fclose(c.fp);
    buffers_give(buffers);
    /* Rows never reached keep their offsets continuous */
    if (out->off)
        for (size_t i = 0; i < out->n; i++)
            if (out->off[i + 1] < out->off[i])
                out->off[i + 1] = out->off[i];
    return 0;
}

int pq_read_column(pq_file *f, const pq_field *field, int64_t first, int64_t last, int measure_all,
                   pq_values *out, char *err, size_t errcap)
{
    int rc = pq_alloc_column(field, first, last, out);
    return rc ? rc
              : pq_read_groups(f, field, 0, f->ngroups, first, last, measure_all, out, err, errcap);
}

int pq_part_view(pq_values *column, size_t base, size_t n, pq_values *part)
{
    memset(part, 0, sizeof(*part));
    part->field = column->field;
    part->n = n;
    part->hold = column->hold;
    part->raw = column->raw ? (uint8_t *)column->raw + base * pq_hold_width(column->hold) : NULL;
    part->num = column->num ? column->num + base : NULL;
    part->i64 = column->i64 ? column->i64 + base : NULL;
    part->nulls = column->nulls ? column->nulls + base : NULL;
    if (column->off)
    {
        part->off = calloc(n + 1, sizeof(uint64_t));
        if (!part->off)
            return 909;
    }
    return 0;
}

void pq_part_merge(pq_values *column, const pq_values *part)
{
    if (part->has_nul)
        column->has_nul = 1;
    if (part->max_len > column->max_len)
        column->max_len = part->max_len;
    if (part->any && (!column->any || part->maxv > column->maxv))
        column->maxv = part->maxv;
    if (part->any)
        column->any = 1;
    if (part->wide)
        column->wide = 1;
    if (part->any_null)
        column->any_null = 1;
}

/* Decompresses every page of every leaf under a (nested) field */
int pq_check_field(pq_file *f, const pq_field *field, char *err, size_t errcap)
{
    pq_values dummy;
    memset(&dummy, 0, sizeof(dummy));
    pq_field leaf = *field;
    pq_buffers buffers = {0};
    pq_ctx c = {f, &leaf, &dummy, 0, 0, -1, 0, err, errcap, NULL, &buffers};
    c.fp = ctools_fopen(f->path, "rb");
    if (!c.fp)
    {
        snprintf(err, errcap, "the file could not be read");
        return 691;
    }
    int rc = 0;
    for (int g = 0; g < f->ngroups && !rc; g++)
        for (int l = field->first_leaf; l < field->first_leaf + field->nleaf && !rc; l++)
            rc = read_group(&c, &f->groups[g].chunks[l], f->groups[g].num_rows, 1);
    fclose(c.fp);
    buffers_free(&buffers);
    return rc;
}
