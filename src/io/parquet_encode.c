/* Parquet writing primitives: byte buffers, the Thrift compact protocol, the
 * RLE/bit-packed hybrid, and Snappy and Gzip compression (parquet_write.h).
 * Everything here is reentrant: pages are encoded on several threads. */
#include "parquet_write.h"

#include <stdlib.h>
#include <string.h>

#include "../vendor/miniz/miniz.h"
#include "vendor/libdeflate/libdeflate.h"

/* ---------------------------------------------------------------------------
   Buffers
   --------------------------------------------------------------------------- */
int pqw_reserve(pqw_buf *b, size_t extra)
{
    if (b->failed)
        return 0;
    if (b->cap - b->n >= extra)
        return 1;
    size_t want = b->n + extra;
    if (want < b->n)
    {
        b->failed = 1;
        return 0;
    }
    size_t cap = b->cap ? b->cap : 256;
    while (cap < want)
        cap = cap > ((size_t)-1) / 2 ? want : cap * 2;
    uint8_t *p = realloc(b->p, cap);
    if (!p)
    {
        b->failed = 1;
        return 0;
    }
    b->p = p;
    b->cap = cap;
    return 1;
}

void pqw_put(pqw_buf *b, const void *src, size_t n)
{
    if (!n || !pqw_reserve(b, n))
        return;
    memcpy(b->p + b->n, src, n);
    b->n += n;
}

void pqw_byte(pqw_buf *b, uint8_t v)
{
    if (!pqw_reserve(b, 1))
        return;
    b->p[b->n++] = v;
}

void pqw_u32le(pqw_buf *b, uint32_t v)
{
    uint8_t x[4] = {(uint8_t)v, (uint8_t)(v >> 8), (uint8_t)(v >> 16), (uint8_t)(v >> 24)};
    pqw_put(b, x, 4);
}

void pqw_varint(pqw_buf *b, uint64_t v)
{
    uint8_t x[10];
    int n = 0;
    while (v >= 0x80)
    {
        x[n++] = (uint8_t)(v | 0x80);
        v >>= 7;
    }
    x[n++] = (uint8_t)v;
    pqw_put(b, x, (size_t)n);
}

void pqw_buf_free(pqw_buf *b)
{
    free(b->p);
    b->p = NULL;
    b->n = b->cap = 0;
    b->failed = 0;
}

/* ---------------------------------------------------------------------------
   Thrift compact protocol
   --------------------------------------------------------------------------- */
static uint64_t zigzag64(int64_t v)
{
    return ((uint64_t)v << 1) ^ (uint64_t)(v >> 63);
}

void pqw_thrift_init(pqw_thrift *t, pqw_buf *b)
{
    t->b = b;
    t->depth = 0;
    t->last[0] = 0;
}

static void field_header(pqw_thrift *t, int id, int type)
{
    int delta = id - t->last[t->depth];
    if (delta > 0 && delta <= 15)
        pqw_byte(t->b, (uint8_t)(delta << 4 | type));
    else
    {
        pqw_byte(t->b, (uint8_t)type);
        pqw_varint(t->b, zigzag64((int16_t)id));
    }
    t->last[t->depth] = (int16_t)id;
}

void pqw_field_i32(pqw_thrift *t, int id, int32_t v)
{
    field_header(t, id, PQW_T_I32);
    pqw_varint(t->b, zigzag64(v));
}

void pqw_field_i64(pqw_thrift *t, int id, int64_t v)
{
    field_header(t, id, PQW_T_I64);
    pqw_varint(t->b, zigzag64(v));
}

void pqw_field_bool(pqw_thrift *t, int id, int v)
{
    field_header(t, id, v ? PQW_T_TRUE : PQW_T_FALSE);
}

void pqw_field_i8(pqw_thrift *t, int id, int8_t v)
{
    field_header(t, id, PQW_T_BYTE);
    pqw_byte(t->b, (uint8_t)v);
}

void pqw_field_i16(pqw_thrift *t, int id, int16_t v)
{
    field_header(t, id, PQW_T_I16);
    pqw_varint(t->b, zigzag64(v));
}

void pqw_field_binary(pqw_thrift *t, int id, const void *s, size_t n)
{
    field_header(t, id, PQW_T_BINARY);
    pqw_varint(t->b, n);
    pqw_put(t->b, s, n);
}

void pqw_field_string(pqw_thrift *t, int id, const char *s)
{
    pqw_field_binary(t, id, s, strlen(s));
}

static void push(pqw_thrift *t)
{
    if (t->depth + 1 < PQW_THRIFT_DEPTH)
        t->last[++t->depth] = 0;
    else
        t->b->failed = 1;
}

void pqw_struct_begin(pqw_thrift *t, int id)
{
    field_header(t, id, PQW_T_STRUCT);
    push(t);
}

void pqw_struct_end(pqw_thrift *t)
{
    pqw_byte(t->b, 0);
    if (t->depth > 0)
        t->depth--;
}

void pqw_list_begin(pqw_thrift *t, int id, int etype, size_t n)
{
    field_header(t, id, PQW_T_LIST);
    if (n < 15)
        pqw_byte(t->b, (uint8_t)(n << 4 | (size_t)etype));
    else
    {
        pqw_byte(t->b, (uint8_t)(0xf0 | etype));
        pqw_varint(t->b, n);
    }
}

void pqw_elem_i32(pqw_thrift *t, int32_t v)
{
    pqw_varint(t->b, zigzag64(v));
}

void pqw_elem_string(pqw_thrift *t, const char *s)
{
    size_t n = strlen(s);
    pqw_varint(t->b, n);
    pqw_put(t->b, s, n);
}

void pqw_elem_struct_begin(pqw_thrift *t)
{
    push(t);
}

void pqw_stop(pqw_thrift *t)
{
    pqw_byte(t->b, 0);
}

/* ---------------------------------------------------------------------------
   RLE/bit-packed hybrid
   --------------------------------------------------------------------------- */
static void rle_run(pqw_buf *b, uint32_t value, size_t count, int w)
{
    pqw_varint(b, (uint64_t)count << 1);
    int bytes = (w + 7) / 8;
    for (int k = 0; k < bytes; k++)
        pqw_byte(b, (uint8_t)(value >> (8 * k)));
}

/* groups of 8 values, bit-packed least significant bit first */
static void packed_run(pqw_buf *b, const uint32_t *v, size_t n, int w)
{
    size_t groups = (n + 7) / 8;
    pqw_varint(b, (uint64_t)groups << 1 | 1);
    size_t bytes = groups * (size_t)w;
    if (!pqw_reserve(b, bytes))
        return;
    uint8_t *out = b->p + b->n;
    memset(out, 0, bytes);
    uint64_t acc = 0;
    int bits = 0;
    size_t o = 0;
    for (size_t i = 0; i < groups * 8; i++)
    {
        uint64_t x = i < n ? v[i] : 0;
        acc |= x << bits;
        bits += w;
        while (bits >= 8)
        {
            out[o++] = (uint8_t)acc;
            acc >>= 8;
            bits -= 8;
        }
    }
    b->n += bytes;
}

void pqw_rle(pqw_buf *b, const uint32_t *v, size_t n, int w)
{
    /* Runs of 8 or more equal values are RLE runs; values between them are
     * bit-packed in groups of 8, which a run lends values to so that the
     * groups stay whole (only the last group may be padded). */
    size_t lit = 0, i = 0; /* literals start at lit */
    while (i < n)
    {
        size_t r = 1;
        while (i + r < n && v[i + r] == v[i])
            r++;
        if (r >= 8)
        {
            size_t pending = i - lit;
            size_t lend = (8 - pending % 8) % 8;
            if (pending && r - lend >= 8)
            {
                packed_run(b, v + lit, pending + lend, w);
                i += lend;
                r -= lend;
                pending = 0;
            }
            if (!pending)
            {
                rle_run(b, v[i], r, w);
                i += r;
                lit = i;
                continue;
            }
        }
        i += r;
    }
    if (lit < n)
        packed_run(b, v + lit, n - lit, w);
}

void pqw_def_levels(pqw_buf *b, const uint8_t *valid, size_t n)
{
    size_t at = b->n;
    pqw_u32le(b, 0);
    size_t i = 0, lit = 0;
    /* the same scheme as pqw_rle, on bytes, with a fast scan for runs */
    while (i < n)
    {
        uint8_t x = valid[i];
        size_t r = 1;
        if (x)
        {
            while (i + r + 8 <= n)
            {
                uint64_t w;
                memcpy(&w, valid + i + r, 8);
                if (w != 0x0101010101010101ull)
                    break;
                r += 8;
            }
        }
        while (i + r < n && valid[i + r] == x)
            r++;
        if (r >= 8)
        {
            size_t pending = i - lit;
            size_t lend = (8 - pending % 8) % 8;
            if (pending && r - lend >= 8)
            {
                size_t m = pending + lend, groups = m / 8;
                pqw_varint(b, (uint64_t)groups << 1 | 1);
                for (size_t g = 0; g < groups; g++)
                {
                    uint8_t byte = 0;
                    for (int k = 0; k < 8; k++)
                        byte |= (uint8_t)((valid[lit + g * 8 + (size_t)k] & 1) << k);
                    pqw_byte(b, byte);
                }
                i += lend;
                r -= lend;
                pending = 0;
            }
            if (!pending)
            {
                pqw_varint(b, (uint64_t)r << 1);
                pqw_byte(b, x ? 1 : 0);
                i += r;
                lit = i;
                continue;
            }
        }
        i += r;
    }
    if (lit < n)
    {
        size_t m = n - lit, groups = (m + 7) / 8;
        pqw_varint(b, (uint64_t)groups << 1 | 1);
        for (size_t g = 0; g < groups; g++)
        {
            uint8_t byte = 0;
            for (int k = 0; k < 8; k++)
            {
                size_t j = lit + g * 8 + (size_t)k;
                if (j < n)
                    byte |= (uint8_t)((valid[j] & 1) << k);
            }
            pqw_byte(b, byte);
        }
    }
    if (!b->failed)
    {
        uint32_t len = (uint32_t)(b->n - at - 4);
        b->p[at] = (uint8_t)len;
        b->p[at + 1] = (uint8_t)(len >> 8);
        b->p[at + 2] = (uint8_t)(len >> 16);
        b->p[at + 3] = (uint8_t)(len >> 24);
    }
}

/* ---------------------------------------------------------------------------
   Snappy: the raw block format, compressed in 64 KiB fragments as the
   reference compressor does (copy offsets then fit two bytes), with its
   greedy hash matcher that skips ahead faster the longer nothing matches.
   --------------------------------------------------------------------------- */
#define SNAPPY_FRAGMENT 65536
#define SNAPPY_HASH_BITS 14

size_t pqw_snappy_bound(size_t n)
{
    return 32 + n + n / 6;
}

static inline uint32_t load32(const uint8_t *p)
{
    uint32_t v;
    memcpy(&v, p, 4);
    return v;
}

static inline uint32_t snappy_hash(uint32_t v)
{
    return (v * 0x1e35a7bdu) >> (32 - SNAPPY_HASH_BITS);
}

static uint8_t *emit_literal(uint8_t *op, const uint8_t *s, size_t len)
{
    size_t n = len - 1;
    if (n < 60)
        *op++ = (uint8_t)(n << 2);
    else
    {
        int bytes = n < 256 ? 1 : n < 65536 ? 2 : n < 16777216 ? 3 : 4;
        *op++ = (uint8_t)((59 + bytes) << 2);
        for (int k = 0; k < bytes; k++)
            *op++ = (uint8_t)(n >> (8 * k));
    }
    memcpy(op, s, len);
    return op + len;
}

static uint8_t *emit_copy_upto64(uint8_t *op, size_t offset, size_t len)
{
    if (len < 12 && offset < 2048)
    {
        *op++ = (uint8_t)(1 | ((len - 4) << 2) | ((offset >> 8) << 5));
        *op++ = (uint8_t)offset;
    }
    else
    {
        *op++ = (uint8_t)(2 | ((len - 1) << 2));
        *op++ = (uint8_t)offset;
        *op++ = (uint8_t)(offset >> 8);
    }
    return op;
}

static uint8_t *emit_copy(uint8_t *op, size_t offset, size_t len)
{
    while (len >= 68)
    {
        op = emit_copy_upto64(op, offset, 64);
        len -= 64;
    }
    if (len > 64)
    {
        op = emit_copy_upto64(op, offset, 60);
        len -= 60;
    }
    return emit_copy_upto64(op, offset, len);
}

static inline size_t match_length(const uint8_t *a, const uint8_t *b, const uint8_t *end)
{
    const uint8_t *start = b;
    while (b + 8 <= end)
    {
        uint64_t x, y;
        memcpy(&x, a, 8);
        memcpy(&y, b, 8);
        uint64_t d = x ^ y;
        if (d)
        {
#if defined(__GNUC__) || defined(__clang__)
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
            return (size_t)(b - start) + (size_t)(__builtin_ctzll(d) >> 3);
#endif
#endif
            while (*a == *b)
                a++, b++;
            return (size_t)(b - start);
        }
        a += 8;
        b += 8;
    }
    while (b < end && *a == *b)
        a++, b++;
    return (size_t)(b - start);
}

static uint8_t *snappy_fragment(const uint8_t *base, size_t n, uint8_t *op, uint16_t *table)
{
    const uint8_t *ip = base, *end = base + n, *next_emit = base;
    if (n >= 15)
    {
        memset(table, 0, sizeof(uint16_t) << SNAPPY_HASH_BITS);
        const uint8_t *limit = end - 15;
        ip++;
        for (;;)
        {
            uint32_t skip = 32;
            const uint8_t *next = ip, *cand;
            do
            {
                ip = next;
                uint32_t h = snappy_hash(load32(ip));
                next = ip + (skip++ >> 5);
                if (next > limit)
                    goto remainder;
                cand = base + table[h];
                table[h] = (uint16_t)(ip - base);
            } while (load32(ip) != load32(cand));
            op = emit_literal(op, next_emit, (size_t)(ip - next_emit));
            for (;;)
            {
                size_t len = 4 + match_length(cand + 4, ip + 4, end);
                op = emit_copy(op, (size_t)(ip - cand), len);
                ip += len;
                next_emit = ip;
                if (ip >= limit)
                    goto remainder;
                table[snappy_hash(load32(ip - 1))] = (uint16_t)(ip - 1 - base);
                uint32_t h = snappy_hash(load32(ip));
                cand = base + table[h];
                table[h] = (uint16_t)(ip - base);
                if (load32(ip) != load32(cand))
                    break;
            }
            ip++;
        }
    }
remainder:
    if (next_emit < end)
        op = emit_literal(op, next_emit, (size_t)(end - next_emit));
    return op;
}

size_t pqw_snappy_compress(const uint8_t *src, size_t n, uint8_t *dst)
{
    uint8_t *op = dst;
    uint64_t v = n;
    while (v >= 0x80)
    {
        *op++ = (uint8_t)(v | 0x80);
        v >>= 7;
    }
    *op++ = (uint8_t)v;
    uint16_t table[1 << SNAPPY_HASH_BITS];
    for (size_t at = 0; at < n; at += SNAPPY_FRAGMENT)
    {
        size_t len = n - at < SNAPPY_FRAGMENT ? n - at : SNAPPY_FRAGMENT;
        op = snappy_fragment(src + at, len, op, table);
    }
    return (size_t)(op - dst);
}

/* ---------------------------------------------------------------------------
   Gzip
   --------------------------------------------------------------------------- */
static mz_bool gzip_put(const void *buf, int len, void *user)
{
    pqw_buf *b = user;
    pqw_put(b, buf, (size_t)len);
    return !b->failed;
}

int pqw_gzip_compress(const uint8_t *src, size_t n, int level, pqw_buf *out)
{
    static const uint8_t header[10] = {0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255};
    pqw_put(out, header, sizeof(header));
    if (out->failed)
        return PQW_ERR_MEMORY;
    if (level < 1 || level > 9)
        level = 6;
    int flags = (int)tdefl_create_comp_flags_from_zip_params(level, -15, MZ_DEFAULT_STRATEGY);
    if (!tdefl_compress_mem_to_output(src, n, gzip_put, out, flags))
        return PQW_ERR_MEMORY;
    pqw_u32le(out, libdeflate_crc32(0, src, n));
    pqw_u32le(out, (uint32_t)n);
    return out->failed ? PQW_ERR_MEMORY : 0;
}
