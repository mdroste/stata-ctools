/*
 * ccollapse_stream.c
 *
 * Rows in any order: everything in one pass over Stata's rows, without
 * loading columns first. Keys are whole numbers in a small box, or any
 * tuple of numbers and short strings with up to CC_DICT_MAX distinct values.
 *
 * The general path loads every column, codes the keys, numbers the groups and
 * then adds each source up on one thread, because a group's values must be
 * added in the order of the observations. Here the rows are cut into chunks,
 * and the groups into parts (runs of neighbouring cells of the key box).
 * A thread that reads a chunk codes its keys first, so it knows where each
 * row belongs, and lets Stata write each value straight into the chunk's
 * piece of the column, in the order of the parts (observations stay in order
 * within a part). Threads then take parts: a part's rows are its pieces of
 * chunk 0, 1, 2, ..., which is their order in the dataset. So the sums are the
 * same sequential sums, with every thread at work whatever the number of
 * sources, and each part's accumulators are small enough for a core's cache.
 *
 * The box of the keys is guessed from a sample of rows and padded. A row
 * outside it, a value that is not whole, or a negative zero abandons the pass,
 * and the general path does the work (nothing in the dataset has changed).
 *
 * Other keys are coded as 64-bit words (a number by its sortable bits, eight
 * bytes of a string big end first, so that words compare as the values do)
 * and numbered through one table that all threads read and add to: a slot is
 * claimed with a compare-and-swap, filled, and then published. The numbers
 * depend on who came first, but only decide which thread adds up which
 * group; the distinct keys are sorted at the end.
 */

#include <math.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "ccollapse_internal.h"
#include "ctools_alloc.h"
#include "ctools_arena.h"
#include "ctools_cancel.h"
#include "ctools_config.h"
#include "ctools_release.h"
#include "ctools_runtime.h"

enum
{
    CC_ST_MAX_KEYS = 8,
    CC_ST_CHUNK = 4096, /* rows a thread takes at a time, fewer on small data */
    CC_ST_TILE = 512,   /* rows read variable by variable */
    CC_ST_SAMPLE = 512,
    CC_ST_PARTS = 256,
    CC_ST_MIN_CHUNKS = 32,
    CC_ST_DIRECT_CELLS = 65536 /* cells small enough for a shared occupancy map */
};
/* With enough tiles for 32 chunks, streaming at 20,000 observations saves
 * about 0.3 ms for means and 1 ms for short string keys (benchmarks/ccollapse.do).
 * Keep the higher cutoff for serial weighted requests: at 40,000 rows,
 * streaming weighted means on one thread took 2.5 ms versus 1.9 ms. */
#define CC_ST_MIN_ROWS ((size_t)CC_ST_MIN_CHUNKS * CC_ST_TILE)
#define CC_ST_WEIGHTED_ROWS ((size_t)50000)
#define CC_ST_SHARE_ROWS ((size_t)CC_ST_MIN_CHUNKS * CC_ST_CHUNK)

/* Return a block of a pass over n rows: a large one on the release helper
 * after the call; starting that thread costs more than freeing a small one */
static inline void cc_release(void *p, size_t n)
{
    if (n >= 200000)
        ctools_release_later(p);
    else
        free(p);
}

/* Chunks enough for the threads to share out small data as well */
static inline size_t cc_chunk_rows(size_t n)
{
    size_t rows = CC_ST_CHUNK;
    while (rows > CC_ST_TILE && n / rows < CC_ST_MIN_CHUNKS)
        rows /= 2;
    return rows;
}
#define CC_ST_MISSING_BITS UINT64_C(0x7FE0000000000000)
#define CC_ST_MISSING_CODES 27

typedef struct
{
    size_t nby;
    double base[CC_ST_MAX_KEYS], top[CC_ST_MAX_KEYS];
    size_t span[CC_ST_MAX_KEYS], width[CC_ST_MAX_KEYS];
    size_t cells;
} cc_box;

/* The digit of value v in key k's place, or -1 when the box does not hold it */
static inline int64_t cc_digit(const cc_box *box, size_t k, double v, double missval)
{
    if (v < missval)
    {
        if (!(v >= box->base[k] && v <= box->top[k]))
            return -1;
        /* Subtracting the base can round a fractional key to an integer. */
        if (v != trunc(v) || (v == 0.0 && signbit(v)))
            return -1;
        return (int64_t)(v - box->base[k]);
    }
    uint64_t bits;
    memcpy(&bits, &v, sizeof(bits));
    uint64_t offset = bits - CC_ST_MISSING_BITS;
    if ((offset & UINT64_C(0xFFFFFFFFFF)) || (offset >> 40) >= CC_ST_MISSING_CODES)
        return -1;
    return (int64_t)box->span[k] + (int64_t)(offset >> 40);
}

/* The key values of a cell */
static void cc_cell_keys(const cc_box *box, size_t cell, double *key)
{
    for (size_t k = box->nby; k-- > 0;)
    {
        size_t digit = cell % box->width[k];
        cell /= box->width[k];
        if (digit < box->span[k])
            key[k] = box->base[k] + (double)digit;
        else
        {
            uint64_t bits = CC_ST_MISSING_BITS + ((uint64_t)(digit - box->span[k]) << 40);
            memcpy(&key[k], &bits, sizeof(bits));
        }
    }
}

static inline uint64_t cc_word_mix(uint64_t x)
{
    x ^= x >> 32;
    x *= UINT64_C(0xd6e8feb86659fd93);
    x ^= x >> 32;
    return x;
}

/* Sample once per interval, in observation order. Vary the offset so
 * periodic keys cannot systematically line up with a fixed stride. */
static inline ST_int cc_sample_obs(ST_int first, size_t stride, size_t j)
{
    return first + (ST_int)(j * stride + cc_word_mix(j) % stride);
}

/* Guess the box from sampled rows; 0 when the keys are not whole
 * numbers in a small box. *in_order: the sampled rows are in key order. */
static int cc_guess_box(size_t nby, ST_int first, size_t n, cc_box *box, int *in_order)
{
    const double missval = SV_missval;
    const ST_IIIDp read_fn = (_stata_)->vdata;
    double lo[CC_ST_MAX_KEYS], hi[CC_ST_MAX_KEYS], prev[CC_ST_MAX_KEYS];
    int any[CC_ST_MAX_KEYS] = {0}, ordered = 1, usable = 1;
    const size_t stride = n / CC_ST_SAMPLE;
    for (size_t j = 0; j < CC_ST_SAMPLE; j++)
    {
        const ST_int obs = cc_sample_obs(first, stride, j);
        int cmp = 0;
        for (size_t k = 0; k < nby; k++)
        {
            double v;
            if (read_fn((ST_int)k + 1, obs, &v))
                return 0;
            if (j && !cmp)
                cmp = (v > prev[k]) - (v < prev[k]);
            prev[k] = v;
            if (!(v < missval))
                continue;
            if (!(v > -4503599627370496.0 && v < 4503599627370496.0) || (double)(int64_t)v != v)
            {
                usable = 0;
                continue;
            }
            if (!any[k] || v < lo[k])
                lo[k] = v;
            if (!any[k] || v > hi[k])
                hi[k] = v;
            any[k] = 1;
        }
        if (cmp < 0)
            ordered = 0;
    }
    *in_order = ordered;
    if (!usable)
        return 0;
    const double limit = 4.0 * (double)n;
    double cells = 1.0;
    box->nby = nby;
    for (size_t k = 0; k < nby; k++)
    {
        if (!any[k])
            return 0;
        double pad = floor((hi[k] - lo[k]) / 16.0) + 16.0;
        box->base[k] = lo[k] - pad;
        box->top[k] = hi[k] + pad;
        double span = box->top[k] - box->base[k] + 1.0;
        if (span > limit)
            return 0;
        box->span[k] = (size_t)span;
        box->width[k] = box->span[k] + CC_ST_MISSING_CODES;
        cells *= (double)box->width[k];
        if (cells > limit || cells > 1e9)
            return 0;
    }
    box->cells = (size_t)cells;
    return 1;
}

/* ===========================================================================
   The dictionary of distinct keys
   =========================================================================== */

enum
{
    CC_DICT_MAX = 65536,  /* distinct keys */
    CC_DICT_WORDS = 8,    /* 64-bit words of a key tuple */
    CC_DICT_LOG_PARTS = 6
};

/* A slot: atomic_uint state (0 empty, 1 being filled, else number + 2),
 * 4 bytes unused, then the words */
typedef struct
{
    size_t nby, nwords, stride, mask;
    size_t at[CC_ST_MAX_KEYS], len[CC_ST_MAX_KEYS]; /* words of key k */
    int width[CC_ST_MAX_KEYS];                      /* string width, 0 for a number */
    char *slots;
    uint32_t *slot_of; /* [CC_DICT_MAX] */
    atomic_uint count;
} cc_dict;

static inline uint64_t cc_words_hash(const uint64_t *key, size_t nw)
{
    uint64_t h = cc_word_mix(key[0]);
    for (size_t j = 1; j < nw; j++)
        h = cc_word_mix(h ^ key[j]) + UINT64_C(0x9e3779b97f4a7c15);
    return h ^ (h >> 29);
}

static inline uint64_t cc_double_word(double v)
{
    uint64_t u;
    memcpy(&u, &v, sizeof(u));
    return u >> 63 ? ~u : u | (UINT64_C(1) << 63);
}

static inline double cc_word_double(uint64_t u)
{
    double v;
    u = u >> 63 ? u & ~(UINT64_C(1) << 63) : ~u;
    memcpy(&v, &u, sizeof(v));
    return v;
}

static inline uint64_t cc_load_be(const char *c)
{
    uint64_t w;
    memcpy(&w, c, sizeof(w));
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
    return w;
#else
    return __builtin_bswap64(w);
#endif
}

/* The words of the string in buf, with zeros after its end whatever follows
 * the terminator there. 0 when it does not fit len words. */
static inline int cc_string_words(const char *buf, int width, size_t len, uint64_t *w, size_t step)
{
    int open = 1;
    for (size_t j = 0; j < len; j++)
    {
        uint64_t x = open ? cc_load_be(buf + 8 * j) : 0;
        if (open)
        {
            /* the highest zero byte ends the string */
            uint64_t zero = (x - UINT64_C(0x0101010101010101)) & ~x & UINT64_C(0x8080808080808080);
            if (zero)
            {
                /* a borrow can flag bytes above the lowest true zero only
                 * from below, so look for the first zero byte itself */
                int byte = 0;
                while ((x >> (56 - 8 * byte)) & 0xFF)
                    byte++;
                x = byte ? x & ~(UINT64_MAX >> (8 * byte)) : 0;
                open = 0;
            }
        }
        w[j * step] = x;
    }
    return !open || ((size_t)width == 8 * len && buf[8 * len] == '\0');
}

/* The number of a key, adding it when it is new; -1: too many */
static inline int64_t cc_dict_number(cc_dict *d, const uint64_t *key)
{
    const size_t nw = d->nwords;
    size_t s = cc_words_hash(key, nw) & d->mask;
    for (;;)
    {
        char *slot = d->slots + s * d->stride;
        atomic_uint *state = (atomic_uint *)(void *)slot;
        unsigned st = atomic_load_explicit(state, memory_order_acquire);
        if (st == 0)
        {
            unsigned expected = 0;
            if (atomic_compare_exchange_strong(state, &expected, 1))
            {
                memcpy(slot + 8, key, nw * sizeof(*key));
                unsigned id = atomic_fetch_add_explicit(&d->count, 1, memory_order_relaxed);
                if (id >= CC_DICT_MAX)
                {
                    /* publish a number nobody uses, so that no thread waits */
                    atomic_store_explicit(state, 2, memory_order_release);
                    return -1;
                }
                d->slot_of[id] = (uint32_t)s;
                atomic_store_explicit(state, id + 2, memory_order_release);
                return id;
            }
            st = expected;
        }
        while (st == 1)
            st = atomic_load_explicit(state, memory_order_acquire);
        const uint64_t *w = (const uint64_t *)(const void *)(slot + 8);
        size_t j = 0;
        while (j < nw && w[j] == key[j])
            j++;
        if (j == nw)
            return (int64_t)st - 2;
        s = (s + 1) & d->mask;
    }
}

static inline const uint64_t *cc_dict_words(const cc_dict *d, size_t id)
{
    return (const uint64_t *)(const void *)(d->slots + (size_t)d->slot_of[id] * d->stride + 8);
}

/* ===========================================================================
   The order of the distinct keys
   =========================================================================== */

/* Where the words of key i are: in the dictionary, or at place ref[i] of the
 * rows' word columns */
typedef struct
{
    size_t nwords;
    const cc_dict *dict;
    uint64_t *const *col;
    const uint32_t *ref;
} cc_key_words;

static inline uint64_t cc_key_word(const cc_key_words *k, size_t i, size_t j)
{
    return k->dict ? cc_dict_words(k->dict, i)[j] : k->col[j][k->ref[i]];
}

typedef struct
{
    uint64_t bits;
    uint32_t id;
} cc_key_item;

/* A run of bits that vary between keys: len bits of word j above shift */
typedef struct
{
    int word, shift, len;
} cc_bit_run;

/* One stable pass over digit (bits >> shift) & mask */
static void cc_radix_pass(const cc_key_item *src, cc_key_item *dst, size_t n, int shift, int digit,
                          size_t *count, int team)
{
    const size_t buckets = (size_t)1 << digit;
    const uint64_t mask = buckets - 1;
    #pragma omp parallel for schedule(static, 1) num_threads(team) if (team > 1)
    for (int t = 0; t < team; t++)
    {
        size_t *mine = count + (size_t)t * buckets;
        memset(mine, 0, buckets * sizeof(*mine));
        for (size_t i = n * (size_t)t / (size_t)team, hi = n * (size_t)(t + 1) / (size_t)team; i < hi; i++)
            mine[(src[i].bits >> shift) & mask]++;
    }
    size_t at = 0;
    for (size_t b = 0; b < buckets; b++)
        for (int t = 0; t < team; t++)
        {
            size_t *c = count + (size_t)t * buckets + b, k = *c;
            *c = at;
            at += k;
        }
    #pragma omp parallel for schedule(static, 1) num_threads(team) if (team > 1)
    for (int t = 0; t < team; t++)
    {
        size_t *mine = count + (size_t)t * buckets;
        for (size_t i = n * (size_t)t / (size_t)team, hi = n * (size_t)(t + 1) / (size_t)team; i < hi; i++)
            dst[mine[(src[i].bits >> shift) & mask]++] = src[i];
    }
}

/*
    order[r]: the number of the key of rank r among n distinct keys. Bits on
    which all keys agree decide nothing, so only the others are kept, packed
    in their order: a few dozen for most keys, however long. The packed keys
    are then sorted from their low end by stable radix passes. 0: no memory.
*/
static int cc_order_words(const cc_key_words *k, size_t n, uint32_t *order, int threads)
{
    enum { CC_DIGIT = 10 };
    const int team = n >= 20000 && threads > 1 ? threads : 1;
    const size_t nw = k->nwords;
    uint64_t vary[CC_DICT_WORDS] = {0};
    for (size_t i = 0; i < n; i++)
        order[i] = (uint32_t)i;
    if (n < 2)
        return 1;
    for (size_t j = 0; j < nw; j++)
    {
        uint64_t v = 0;
        const uint64_t b = cc_key_word(k, 0, j);
        #pragma omp parallel for schedule(static) num_threads(team) if (team > 1) reduction(| : v)
        for (size_t i = 1; i < n; i++)
            v |= cc_key_word(k, i, j) ^ b;
        vary[j] = v;
    }
    cc_bit_run runs[64 * CC_DICT_WORDS];
    int nruns = 0;
    for (size_t j = 0; j < nw; j++)
        for (int bit = 63; bit >= 0;)
        {
            if (!((vary[j] >> bit) & 1))
            {
                bit--;
                continue;
            }
            int hi = bit;
            while (bit >= 0 && ((vary[j] >> bit) & 1))
                bit--;
            runs[nruns].word = (int)j;
            runs[nruns].shift = bit + 1;
            runs[nruns].len = hi - bit;
            nruns++;
        }
    cc_key_item *a = malloc(n * sizeof(*a)), *b = malloc(n * sizeof(*b));
    size_t *count = malloc((size_t)team * ((size_t)1 << CC_DIGIT) * sizeof(*count));
    if (!a || !b || !count)
    {
        free(a);
        free(b);
        free(count);
        return 0;
    }
    /* whole runs from the last one on, at most 64 bits at a time */
    for (int last = nruns; last > 0;)
    {
        int from = last, bits = 0;
        while (from > 0 && bits + runs[from - 1].len <= 64)
            bits += runs[--from].len;
        #pragma omp parallel for schedule(static) num_threads(team) if (team > 1)
        for (size_t i = 0; i < n; i++)
        {
            const uint32_t id = order[i];
            uint64_t packed = 0;
            for (int r = from; r < last; r++)
            {
                const uint64_t w = cc_key_word(k, id, (size_t)runs[r].word) >> runs[r].shift;
                packed = runs[r].len == 64 ? w
                                           : packed << runs[r].len |
                                                 (w & ((UINT64_C(1) << runs[r].len) - 1));
            }
            a[i].bits = packed;
            a[i].id = id;
        }
        const int passes = (bits + CC_DIGIT - 1) / CC_DIGIT, digit = (bits + passes - 1) / passes;
        for (int pass = 0; pass < passes; pass++)
        {
            cc_radix_pass(a, b, n, pass * digit, digit, count, team);
            cc_key_item *swap = a;
            a = b;
            b = swap;
        }
        for (size_t i = 0; i < n; i++)
            order[i] = a[i].id;
        last = from;
    }
    free(a);
    free(b);
    free(count);
    return 1;
}

/* Lay out the words of the keys. 0: a key is too wide or has no width */
static int cc_dict_plan(size_t nby, const int *widths, cc_dict *d)
{
    memset(d, 0, sizeof(*d));
    d->nby = nby;
    for (size_t k = 0; k < nby; k++)
    {
        const int is_string = SF_var_is_string((ST_int)k + 1) != 0;
        int width = is_string && widths ? widths[k] : 0;
        if (is_string && (width < 1 || width > 8 * CC_DICT_WORDS))
            return 0;
        d->width[k] = width;
        d->at[k] = d->nwords;
        d->len[k] = is_string ? ((size_t)width + 7) / 8 : 1;
        d->nwords += d->len[k];
        if (d->nwords > CC_DICT_WORDS)
            return 0;
    }
    d->stride = 8 + 8 * d->nwords;
    d->mask = 2 * CC_DICT_MAX - 1;
    return 1;
}

/* The words of key k in rows obs[0 .. m), word j of row i at w[i * nwords + j].
 * 0: a value the words cannot hold; -1: a read failed */
static int cc_read_words(const cc_dict *d, size_t k, const uint32_t *obs, size_t m, uint64_t *w)
{
    const size_t nw = d->nwords, at = d->at[k], len = d->len[k];
    const ST_int var = (ST_int)k + 1;
    if (!d->width[k])
    {
        const ST_IIIDp read_fn = (_stata_)->vdata;
        int negzero = 0;
        for (size_t i = 0; i < m; i++)
        {
            double v;
            if (read_fn(var, (ST_int)obs[i], &v))
                return -1;
            uint64_t u = cc_double_word(v);
            negzero |= u == UINT64_C(0x7FFFFFFFFFFFFFFF); /* -0: the box and the hash keep it apart */
            w[i * nw + at] = u;
        }
        return !negzero;
    }
    const ST_IIIS read_fn = (_stata_)->sdata;
    union
    {
        uint64_t word[CC_DICT_WORDS + 1];
        char c[2048];
    } buf;
    int good = 1;
    for (size_t i = 0; i < m; i++)
    {
        if (read_fn(var, (ST_int)obs[i], buf.c))
            return -1;
        good &= cc_string_words(buf.c, d->width[k], len, w + i * nw + at, 1);
    }
    return good;
}

/* *distinct: the number of distinct keys among the sampled rows; *in_order:
 * those rows are in key order. 0 when the words cannot hold the keys */
static int cc_dict_sample(cc_dict *d, ST_int first, size_t n, size_t *distinct, int *in_order)
{
    const size_t stride = n / CC_ST_SAMPLE;
    uint32_t obs[CC_ST_SAMPLE];
    uint64_t *w = malloc(CC_ST_SAMPLE * d->nwords * sizeof(*w));
    if (!w)
        return 0;
    for (size_t j = 0; j < CC_ST_SAMPLE; j++)
        obs[j] = (uint32_t)cc_sample_obs(first, stride, j);
    for (size_t k = 0; k < d->nby; k++)
        if (cc_read_words(d, k, obs, CC_ST_SAMPLE, w) < 1)
        {
            free(w);
            return 0;
        }
    *in_order = 1;
    for (size_t j = 1; j < CC_ST_SAMPLE && *in_order; j++)
    {
        size_t i = 0;
        const uint64_t *a = w + (j - 1) * d->nwords, *b = a + d->nwords;
        while (i < d->nwords && a[i] == b[i])
            i++;
        *in_order = i == d->nwords || a[i] < b[i];
    }
    /* keys that differ in their hashes, near enough */
    uint32_t seen[4 * CC_ST_SAMPLE] = {0};
    *distinct = 0;
    for (size_t j = 0; j < CC_ST_SAMPLE; j++)
    {
        const uint32_t h = (uint32_t)(cc_words_hash(w + j * d->nwords, d->nwords) >> 32) | 1;
        size_t at = (h >> 8) & (4 * CC_ST_SAMPLE - 1);
        while (seen[at] && seen[at] != h)
            at = (at + 1) & (4 * CC_ST_SAMPLE - 1);
        *distinct += !seen[at];
        seen[at] = h;
    }
    free(w);
    return 1;
}

static void cc_words_string(const uint64_t *w, size_t width, char *to)
{
    for (size_t b = 0; b < width; b++)
        to[b] = (char)(w[b / 8] >> (56 - 8 * (b % 8)));
    to[width] = '\0';
}

/* ===========================================================================
   Sources whose values are read last
   ===========================================================================

   Read string sources and, for few groups, numbers used only for first and
   last directly from Stata once each group's rows are known. Numeric firstnm
   and lastnm can require the whole column, so load it with the other rows. */

static int cc_source_waits(const cc_stream_spec *spec, size_t s)
{
    int waits = 0;
    for (size_t t = 0; t < spec->ntargets; t++)
    {
        if ((size_t)spec->targets[t].source != s)
            continue;
        const cc_stat stat = spec->targets[t].stat;
        if (stat != CC_STAT_FIRST && stat != CC_STAT_LAST)
            return 0;
        waits = 1;
    }
    return waits;
}

/* A column of the result: numbers, or strings of up to width bytes in one
 * arena whose slot g belongs to group g. 0: no memory. */
static int cc_make_column(stata_variable *var, size_t groups, int width)
{
    var->nobs = groups;
    if (!width)
    {
        var->type = STATA_TYPE_DOUBLE;
        var->data.dbl = ctools_safe_cacheline_alloc2(groups, sizeof(double));
        return var->data.dbl != NULL;
    }
    const size_t bytes = groups * ((size_t)width + 1);
    ctools_string_arena *arena = ctools_string_arena_create(bytes, CTOOLS_STRING_ARENA_NO_FALLBACK);
    var->type = STATA_TYPE_STRING;
    var->_arena = arena;
    var->str_maxlen = (size_t)width;
    var->data.str = ctools_safe_cacheline_alloc2(groups, sizeof(char *));
    if (!arena || !var->data.str)
        return 0;
    arena->used = bytes;
    return 1;
}

/* The collapsed dataset, with the by() columns before the targets. */
static int cc_make_output(const cc_stream_spec *spec, const int *key_widths, size_t groups,
                          stata_data *out)
{
    const size_t nby = spec->nby;
    out->vars = ctools_safe_cacheline_alloc2(nby + spec->ntargets, sizeof(*out->vars));
    if (!out->vars)
        return 0;
    out->nvars = nby + spec->ntargets;
    out->nobs = groups;
    memset(out->vars, 0, out->nvars * sizeof(*out->vars));
    for (size_t v = 0; v < out->nvars; v++)
    {
        const int width = v < nby ? (key_widths ? key_widths[v] : 0)
                          : spec->widths ? spec->widths[nby + (size_t)spec->targets[v - nby].source]
                                         : 0;
        if (!cc_make_column(&out->vars[v], groups, width))
            return 0;
    }
    return 1;
}

static inline char *cc_slot(const stata_variable *var, size_t g)
{
    char *slot = ((ctools_string_arena *)var->_arena)->base + g * (var->str_maxlen + 1);
    var->data.str[g] = slot;
    return slot;
}

/* How the keys turn into parts and groups */
typedef enum
{
    CC_KEYS_BOX,        /* cells of the box */
    CC_KEYS_DICTIONARY, /* numbers from the shared table */
    CC_KEYS_HASHED      /* parts by hash; each part numbers its own keys */
} cc_key_mode;

enum
{
    CC_HASH_LOG_PARTS = 8,
    CC_HASH_SHIFT = 24 /* bits of the hash that a row keeps in its part */
};

/* Why a pass gave up */
enum
{
    CC_WHY_KEYS = 1, /* a key that the box or the words cannot hold */
    CC_WHY_READ,
    CC_WHY_MEMORY,
    CC_WHY_CANCEL,
    CC_WHY_MANY /* more keys than the dictionary takes */
};

/* What the pass shares between threads */
typedef struct
{
    const cc_stream_spec *spec;
    cc_key_mode mode;
    cc_box box;
    cc_dict *dict; /* the words' layout; and the table, in that mode */
    uint64_t *kw[CC_DICT_WORDS]; /* hashed keys: [n] each word of the rows' keys */
    int shift;
    size_t np, chunk, nchunks, n; /* chunk: the rows a thread reads and places at a time */
    ST_int first;
    ST_int weight_var, marker_var; /* 0: none */
    uint32_t *code;                /* [n] cell, later the group within its part */
    double **val;                  /* [nsources] -> [n]; NULL for a source that waits */
    uint16_t *row;                 /* [n] the row within its chunk, when a source waits */
    double *w;                     /* [n] or NULL */
    uint16_t *off;                 /* [nchunks][np + 1] rows of the chunk before each part */
    unsigned char *seen;           /* small boxes: [cells] 1 where a row fell */
    int light;                     /* one part, rows left in their order */
    atomic_int stop;               /* CC_WHY_* */
    atomic_int negative, fractional;
} cc_pass;

/* The cells of rows o[0 .. m): 0 or CC_WHY_* */
static int cc_code_rows(cc_pass *ps, const uint32_t *o, size_t m, uint32_t *cl, double *buf,
                        uint64_t *words)
{
    const double missval = SV_missval;
    if (ps->mode != CC_KEYS_BOX)
    {
        cc_dict *d = ps->dict;
        const size_t nw = d->nwords;
        for (size_t k = 0; k < d->nby; k++)
        {
            int good = cc_read_words(d, k, o, m, words);
            if (good < 1)
                return good < 0 ? CC_WHY_READ : CC_WHY_KEYS;
        }
        if (ps->mode == CC_KEYS_HASHED)
        {
            for (size_t i = 0; i < m; i++)
            {
                const uint64_t h = cc_words_hash(words + i * nw, nw);
                cl[i] = (uint32_t)(h >> 32);
            }
            return 0;
        }
        const uint64_t *last = NULL;
        for (size_t i = 0; i < m; i++)
        {
            const uint64_t *key = words + i * nw;
            if (last)
            {
                /* the key of the row before: common in data sorted some way */
                size_t j = 0;
                while (j < nw && key[j] == last[j])
                    j++;
                if (j == nw)
                {
                    cl[i] = cl[i - 1];
                    continue;
                }
            }
            last = key;
            int64_t id = cc_dict_number(d, key);
            if (id < 0)
                return CC_WHY_MANY;
            cl[i] = ps->light ? (uint32_t)id
                              : (uint32_t)(((id & ((1 << CC_DICT_LOG_PARTS) - 1)) << ps->shift) |
                                           (id >> CC_DICT_LOG_PARTS));
        }
        return 0;
    }
    const cc_box *box = &ps->box;
    const ST_IIIDp read_fn = (_stata_)->vdata;
    for (size_t k = 0; k < box->nby; k++)
    {
        for (size_t i = 0; i < m; i++)
            if (read_fn((ST_int)k + 1, (ST_int)o[i], buf + i))
                return 2;
        int64_t bad = 0;
        const int64_t width = (int64_t)box->width[k];
        if (k == 0)
            for (size_t i = 0; i < m; i++)
            {
                int64_t d = cc_digit(box, 0, buf[i], missval);
                bad |= d;
                cl[i] = (uint32_t)d;
            }
        else
            for (size_t i = 0; i < m; i++)
            {
                int64_t d = cc_digit(box, k, buf[i], missval);
                bad |= d;
                cl[i] = (uint32_t)((int64_t)cl[i] * width + d);
            }
        if (bad < 0)
            return 1;
    }
    return 0;
}

/* The rows of a tile that count: the if condition or marker, then the
 * weight's rules (its values go to w). Their number, or -CC_WHY_READ. */
static int cc_tile_rows(const cc_pass *ps, ST_int at, size_t len, uint32_t *o, double *w,
                        ce_scratch *scr, int *negative, int *fractional)
{
    const cc_stream_spec *spec = ps->spec;
    const ST_IIIDp read_fn = (_stata_)->vdata;
    const double missval = SV_missval;
    size_t kept = 0;
    if (spec->cond)
    {
        ptrdiff_t holds = ctools_condition_select(spec->cond, scr, at, len, o);
        if (holds < 0)
            return -CC_WHY_READ;
        kept = (size_t)holds;
    }
    else if (ps->marker_var)
        for (size_t i = 0; i < len; i++)
        {
            double v = 0;
            if (read_fn(ps->marker_var, at + (ST_int)i, &v))
                return -CC_WHY_READ;
            o[kept] = (uint32_t)(at + (ST_int)i);
            kept += v != 0;
        }
    else
    {
        for (size_t i = 0; i < len; i++)
            o[i] = (uint32_t)(at + (ST_int)i);
        kept = len;
    }
    if (ps->weight_var)
    {
        const int whole = spec->wtype == CC_W_FWEIGHT;
        size_t keep = 0;
        for (size_t i = 0; i < kept; i++)
        {
            double v;
            if (read_fn(ps->weight_var, (ST_int)o[i], &v))
                return -CC_WHY_READ;
            w[keep] = v;
            o[keep] = o[i];
            const int good = v < missval && v != 0.0;
            *negative |= good & (v < 0.0);
            *fractional |= good && whole && v != floor(v);
            keep += (size_t)good;
        }
        kept = keep;
    }
    return (int)kept;
}

/* Once a mark is visible the readers share its cache line without writing. */
static inline void cc_mark_cells(unsigned char *seen, const uint32_t *code, size_t n)
{
    for (size_t i = 0; i < n; i++)
    {
        unsigned char *mark = seen + code[i];
        if (!__atomic_load_n(mark, __ATOMIC_RELAXED))
            __atomic_store_n(mark, 1, __ATOMIC_RELAXED);
    }
}

/*
    A chunk of a light pass: no parts. Each tile reads every variable of its
    rows while they are in the core's first cache, as the shared loader does,
    but keeps the keys as cell numbers only: no key columns, no row map and no
    later passes for their range, codes and numbering.
*/
static int cc_read_light(cc_pass *ps, size_t c, uint64_t *words, ce_scratch *scr)
{
    const cc_stream_spec *spec = ps->spec;
    const double missval = SV_missval;
    const ST_IIIDp read_fn = (_stata_)->vdata;
    const size_t start = c * ps->chunk, nby = spec->nby, nsources = spec->nsources;
    const size_t rows = ps->n - start < ps->chunk ? ps->n - start : ps->chunk;
    uint32_t o[CC_ST_TILE];
    double buf[CC_ST_TILE];
    size_t m = start;
    int negative = 0, fractional = 0;
    for (size_t t0 = 0; t0 < rows; t0 += CC_ST_TILE)
    {
        const size_t len = rows - t0 < CC_ST_TILE ? rows - t0 : CC_ST_TILE;
        int found = cc_tile_rows(ps, ps->first + (ST_int)(start + t0), len, o,
                                 ps->w ? ps->w + m : NULL, scr, &negative, &fractional);
        if (found < 0)
            return -found;
        size_t kept = (size_t)found;
        if (spec->cw)
        {
            unsigned char drop[CC_ST_TILE];
            memset(drop, 0, kept);
            for (size_t s = 0; s < nsources; s++)
            {
                double *col = ps->val[s] + m;
                for (size_t i = 0; i < kept; i++)
                {
                    if (read_fn((ST_int)(nby + s) + 1, (ST_int)o[i], col + i))
                        return CC_WHY_READ;
                    drop[i] |= !(col[i] < missval);
                }
            }
            size_t keep = 0;
            while (keep < kept && !drop[keep])
                keep++;
            for (size_t i = keep; i < kept; i++)
            {
                o[keep] = o[i];
                if (ps->w)
                    ps->w[m + keep] = ps->w[m + i];
                for (size_t s = 0; s < nsources; s++)
                    ps->val[s][m + keep] = ps->val[s][m + i];
                keep += !drop[i];
            }
            kept = keep;
        }
        uint32_t *code = ps->code + m;
        int bad = cc_code_rows(ps, o, kept, code, buf, words);
        if (bad)
            return bad;
        if (ps->seen)
            cc_mark_cells(ps->seen, code, kept);
        if (ps->row)
            for (size_t i = 0; i < kept; i++)
                ps->row[m + i] = (uint16_t)(o[i] - (uint32_t)(ps->first + (ST_int)start));
        for (size_t s = 0; s < nsources && !spec->cw; s++)
        {
            if (!ps->val[s])
                continue;
            double *col = ps->val[s] + m;
            const ST_int var = (ST_int)(nby + s) + 1;
            for (size_t i = 0; i < kept; i++)
                if (read_fn(var, (ST_int)o[i], col + i))
                    return CC_WHY_READ;
        }
        m += kept;
    }
    if (negative)
        atomic_store_explicit(&ps->negative, 1, memory_order_relaxed);
    if (fractional)
        atomic_store_explicit(&ps->fractional, 1, memory_order_relaxed);
    ps->off[2 * c] = 0;
    ps->off[2 * c + 1] = (uint16_t)(m - start);
    return 0;
}

static int cc_read_chunk(cc_pass *ps, size_t c, uint32_t *cell, uint16_t *dst, uint32_t *obs,
                         double *wbuf, double *stage, uint64_t *words, ce_scratch *scr)
{
    const cc_stream_spec *spec = ps->spec;
    const double missval = SV_missval;
    const ST_IIIDp read_fn = (_stata_)->vdata;
    const size_t start = c * ps->chunk;
    const size_t rows = ps->n - start < ps->chunk ? ps->n - start : ps->chunk;
    const size_t nby = spec->nby, nsources = spec->nsources, np = ps->np;
    const int shift = ps->shift;
    double buf[CC_ST_TILE];
    size_t m = 0;
    int negative = 0, fractional = 0;

    /* 1. the rows that count, and their cells */
    for (size_t t0 = 0; t0 < rows; t0 += CC_ST_TILE)
    {
        const size_t len = rows - t0 < CC_ST_TILE ? rows - t0 : CC_ST_TILE;
        uint32_t *o = obs + m;
        int found = cc_tile_rows(ps, ps->first + (ST_int)(start + t0), len, o, wbuf + m, scr,
                                 &negative, &fractional);
        if (found < 0)
            return -found;
        size_t kept = (size_t)found;
        if (spec->cw)
        {
            /* the sources first: a missing one leaves the row out */
            unsigned char drop[CC_ST_TILE];
            memset(drop, 0, kept);
            for (size_t s = 0; s < nsources; s++)
            {
                double *col = stage + s * ps->chunk + m;
                const ST_int var = (ST_int)(nby + s) + 1;
                for (size_t i = 0; i < kept; i++)
                {
                    if (read_fn(var, (ST_int)o[i], col + i))
                        return 2;
                    drop[i] |= !(col[i] < missval);
                }
            }
            size_t keep = 0;
            while (keep < kept && !drop[keep])
                keep++;
            for (size_t i = keep; i < kept; i++)
            {
                o[keep] = o[i];
                if (ps->weight_var)
                    wbuf[m + keep] = wbuf[m + i];
                for (size_t s = 0; s < nsources; s++)
                    stage[s * ps->chunk + m + keep] = stage[s * ps->chunk + m + i];
                keep += !drop[i];
            }
            kept = keep;
        }
        /* hashed keys keep the chunk's words until their places are known */
        int bad = cc_code_rows(ps, o, kept, cell + m, buf,
                               ps->mode == CC_KEYS_HASHED ? words + m * ps->dict->nwords : words);
        if (bad)
            return bad;
        if (stage && !spec->cw)
            for (size_t i = 0; i < kept; i++)
                if (read_fn((ST_int)nby + 1, (ST_int)o[i], stage + m + i))
                    return CC_WHY_READ;
        m += kept;
    }
    if (negative)
        atomic_store_explicit(&ps->negative, 1, memory_order_relaxed);
    if (fractional)
        atomic_store_explicit(&ps->fractional, 1, memory_order_relaxed);

    /* Record the within-part position while counting. Once the starts are
     * known, adding them needs no second chain of updates to the same
     * counter, even when many consecutive rows fall in the same part. */
    uint16_t *off = ps->off + c * (np + 1);
    uint16_t cursor[CC_ST_PARTS];
    memset(cursor, 0, np * sizeof(*cursor));
    for (size_t i = 0; i < m; i++)
        dst[i] = cursor[cell[i] >> shift]++;
    if (ps->seen)
        cc_mark_cells(ps->seen, cell, m);
    uint16_t at = 0;
    for (size_t p = 0; p < np; p++)
    {
        uint16_t count = cursor[p];
        off[p] = at;
        at = (uint16_t)(at + count);
    }
    off[np] = at;
    uint32_t *code = ps->code + start;
    const uint32_t mask = ((uint32_t)1 << shift) - 1;
    if (!shift)
        for (size_t i = 0; i < m; i++)
            dst[i] = (uint16_t)(dst[i] + off[cell[i]]);
    else
        for (size_t i = 0; i < m; i++)
        {
            const uint16_t to = (uint16_t)(dst[i] + off[cell[i] >> shift]);
            dst[i] = to;
            code[to] = cell[i] & mask;
        }
    if (ps->row)
        for (size_t i = 0; i < m; i++)
            ps->row[start + dst[i]] = (uint16_t)(obs[i] - (uint32_t)(ps->first + (ST_int)start));
    if (ps->w)
        for (size_t i = 0; i < m; i++)
            ps->w[start + dst[i]] = wbuf[i];
    if (ps->mode == CC_KEYS_HASHED)
        for (size_t j = 0, nw = ps->dict->nwords; j < nw; j++)
        {
            uint64_t *to = ps->kw[j] + start;
            for (size_t i = 0; i < m; i++)
                to[dst[i]] = words[i * nw + j];
        }

    /* 3. the sources, straight into place */
    if (stage)
    {
        for (size_t s = 0; s < nsources; s++)
        {
            double *col = ps->val[s] + start;
            const double *from = stage + s * ps->chunk;
            for (size_t i = 0; i < m; i++)
                col[dst[i]] = from[i];
        }
        return 0;
    }
    for (size_t t0 = 0; t0 < m; t0 += CC_ST_TILE)
    {
        const size_t t1 = m - t0 < CC_ST_TILE ? m : t0 + CC_ST_TILE;
        for (size_t s = 0; s < nsources; s++)
        {
            if (!ps->val[s])
                continue;
            double *col = ps->val[s] + start;
            const ST_int var = (ST_int)(nby + s) + 1;
            for (size_t i = t0; i < t1; i++)
                if (read_fn(var, (ST_int)obs[i], col + dst[i]))
                    return 2;
        }
    }
    return 0;
}

/* The groups of part p of a pass with hashed keys: code turns from the hash
 * into the group's number within the part, in order of appearance, and
 * *refs gets the place of each group's first row. 0: no memory. */
static int cc_number_part(const cc_pass *ps, size_t p, uint32_t **table, size_t *room,
                          uint32_t **refs, size_t *rows_out, size_t *groups_out)
{
    const size_t np = ps->np, nw = ps->dict->nwords;
    size_t rows = 0;
    for (size_t c = 0; c < ps->nchunks; c++)
        rows += (size_t)(ps->off[c * (np + 1) + p + 1] - ps->off[c * (np + 1) + p]);
    *rows_out = rows;
    *groups_out = 0;
    if (!rows)
        return 1;
    size_t cap = 64;
    while (cap < 2 * rows)
        cap *= 2;
    if (cap > *room)
    {
        free(*table);
        *table = malloc(cap * sizeof(**table));
        *room = *table ? cap : 0;
    }
    uint32_t *list = malloc(rows * sizeof(*list));
    if (!*table || !list)
    {
        free(list);
        return 0;
    }
    uint32_t *t = *table;
    memset(t, 0, cap * sizeof(*t));
    size_t groups = 0;
    for (size_t c = 0; c < ps->nchunks; c++)
    {
        const size_t at = c * ps->chunk;
        const uint16_t *off = ps->off + c * (np + 1);
        for (size_t i = at + off[p], hi = at + off[p + 1]; i < hi; i++)
        {
            size_t s = ps->code[i] & (cap - 1);
            uint32_t g;
            while ((g = t[s]) != 0)
            {
                const size_t f = list[g - 1];
                size_t j = 0;
                while (j < nw && ps->kw[j][i] == ps->kw[j][f])
                    j++;
                if (j == nw)
                    break;
                s = (s + 1) & (cap - 1);
            }
            if (!g)
            {
                list[groups++] = (uint32_t)i;
                t[s] = g = (uint32_t)groups;
            }
            ps->code[i] = g - 1;
        }
    }
    *refs = list;
    *groups_out = groups;
    return 1;
}

/* Search from the requested end. Keep the first candidate, even when
 * missing, so an all-missing group retains the right extended missing code.
 * Return 1 when done, 0 to keep searching or -1 on a read error. */
static inline int cc_take_value(stata_variable *result, size_t place, ST_int var, ST_int obs,
                                int nonmissing, int seen)
{
    if (result->type == STATA_TYPE_DOUBLE)
    {
        double x;
        if ((_stata_)->vdata(var, obs, &x))
            return -1;
        const int good = x < SV_missval;
        if (!seen || good)
            result->data.dbl[place] = x;
        return good || !nonmissing;
    }
    char text[2048];
    if ((_stata_)->sdata(var, obs, text))
        return -1;
    const size_t len = strlen(text);
    if (len > result->str_maxlen)
        return -1;
    if (!seen || len)
        memcpy(cc_slot(result, place), text, len + 1);
    return len || !nonmissing;
}

/* Search the rows in each direction only until every occupied group
 * has a result. A numeric source may already be in memory. */
static stata_retcode cc_part_rows(const cc_pass *ps, size_t p, size_t s, size_t groups,
                                  size_t occupied, size_t at, const uint32_t *to, stata_data *out)
{
    const cc_stream_spec *spec = ps->spec;
    const size_t nby = spec->nby;
    const ST_int var = (ST_int)(nby + s) + 1;
    const double *x = ps->val[s];
    const double missval = SV_missval;
    unsigned char *state = NULL;
    for (size_t t = 0; t < spec->ntargets; t++)
    {
        const cc_stat stat = spec->targets[t].stat;
        if ((size_t)spec->targets[t].source != s || !cc_stat_is_row(stat))
            continue;
        if (!state && !(state = malloc(groups)))
            return STATA_ERR_MEMORY;
        const int forward = stat == CC_STAT_FIRST || stat == CC_STAT_FIRSTNM;
        const int nonmissing = stat == CC_STAT_FIRSTNM || stat == CC_STAT_LASTNM;
        stata_variable *result = &out->vars[nby + t];
        /* 0 unseen, 1 missing so far, 2 complete. Empty cells do not count. */
        memset(state, 0, groups);
        size_t remaining = occupied;
        for (size_t k = 0; k < ps->nchunks && remaining; k++)
        {
            const size_t c = forward ? k : ps->nchunks - 1 - k, base = c * ps->chunk;
            const ST_int obs = ps->first + (ST_int)base;
            const uint16_t *off = ps->off + c * (ps->np + 1);
            const size_t lo = base + off[p], hi = base + off[p + 1];
            for (size_t q = 0; q < hi - lo; q++)
            {
                const size_t i = forward ? lo + q : hi - 1 - q;
                const uint32_t g = ps->code[i];
                int done;
                if (x)
                {
                    /* Replace a candidate only with a higher state. */
                    done = !nonmissing || x[i] < missval;
                    if (state[g] >= 1 + done)
                        continue;
                    result->data.dbl[to ? to[g] : at + g] = x[i];
                }
                else
                {
                    if (state[g] == 2)
                        continue;
                    const size_t place = to ? to[g] : at + g;
                    done = cc_take_value(result, place, var, obs + ps->row[i], nonmissing, state[g]);
                    if (done < 0)
                    {
                        free(state);
                        return STATA_ERR_STATA_READ;
                    }
                }
                state[g] = (unsigned char)(1 + done);
                if (done && !--remaining)
                    break;
            }
        }
    }
    free(state);
    return STATA_OK;
}

/* Without grouping or sample selection the two ends are known already. */
static stata_retcode cc_pooled_ends(const cc_stream_spec *spec, ST_int first, size_t n,
                                    cc_stream_result *res)
{
    if (spec->marker || spec->cond || spec->cw || spec->wtype != CC_W_NONE)
        return STATA_OK;
    for (size_t t = 0; t < spec->ntargets; t++)
        if (!cc_stat_is_row(spec->targets[t].stat))
            return STATA_OK;

    const double started = ctools_timer_seconds();
    stata_data *out = &res->out;
    if (!cc_make_output(spec, NULL, 1, out))
    {
        stata_data_free(out);
        return STATA_ERR_MEMORY;
    }
    for (size_t t = 0; t < spec->ntargets; t++)
    {
        const cc_target *target = &spec->targets[t];
        if (ctools_cancel_requested())
        {
            stata_data_free(out);
            return STATA_ERR_CANCELLED;
        }
        const int forward = target->stat == CC_STAT_FIRST || target->stat == CC_STAT_FIRSTNM;
        const int nonmissing = target->stat == CC_STAT_FIRSTNM || target->stat == CC_STAT_LASTNM;
        /* Probe just one tile from this end. If it is entirely missing,
         * let the parallel loader handle the potentially long search. */
        int done = 0;
        for (size_t i = 0; !done && i < CC_ST_TILE && i < n; i++)
        {
            const ST_int obs = first + (ST_int)(forward ? i : n - 1 - i);
            done = cc_take_value(&out->vars[t], 0, target->source + 1, obs, nonmissing, i != 0);
        }
        if (done <= 0)
        {
            stata_data_free(out);
            return done < 0 ? STATA_ERR_STATA_READ : STATA_OK;
        }
    }
    res->done = 1;
    res->ngroups = 1;
    res->nobs = n;
    res->load = ctools_timer_seconds() - started;
    return STATA_OK;
}

/* One attempt with the given treatment of the keys. *why says what stopped
 * it when res->done stays 0. */
static stata_retcode cc_run_pass(const cc_stream_spec *spec, ST_int first, size_t n,
                                 cc_key_mode mode, int light, const cc_box *box,
                                 const cc_dict *plan, cc_stream_result *res, int *why)
{
    const double started = ctools_timer_seconds();
    const size_t nby = spec->nby, nsources = spec->nsources, ntargets = spec->ntargets;
    /* In benchmarks/ccollapse.do (sd), six readers on a short numeric
     * pass saved 0.05-0.1 ms at 20-40K rows compared with twelve. The
     * string-key request in the default suite took 20% longer with six. */
    const int short_box = light && mode == CC_KEYS_BOX && n < 65536;
    const int team = short_box && spec->threads > 6 ? 6 : spec->threads;
    cc_pass ps;
    memset(&ps, 0, sizeof(ps));
    cc_dict dict;
    memset(&dict, 0, sizeof(dict));
    *why = 0;
    ps.mode = mode;
    if (mode == CC_KEYS_BOX)
    {
        ps.box = *box;
        /* a part of its own for each cell of a small box: its sums stay in
         * registers. Otherwise parts enough for the threads to share out
         * evenly, more of them where many groups would outgrow a core's
         * cache. */
        const size_t most = box->cells > CC_ST_DIRECT_CELLS || box->cells <= CC_ST_PARTS
                                ? CC_ST_PARTS : CC_ST_PARTS / 4;
        while (((box->cells - 1) >> ps.shift) + 1 > most)
            ps.shift++;
        ps.np = ((box->cells - 1) >> ps.shift) + 1;
    }
    else
    {
        dict = *plan;
        ps.dict = &dict;
        ps.shift = mode == CC_KEYS_HASHED ? CC_HASH_SHIFT : 16 - CC_DICT_LOG_PARTS;
        ps.np = (size_t)1 << (mode == CC_KEYS_HASHED ? CC_HASH_LOG_PARTS : CC_DICT_LOG_PARTS);
    }
    if (light)
        ps.np = 1;
    ps.light = light;
    ps.spec = spec;
    ps.n = n;
    ps.first = first;
    ps.weight_var = spec->wtype != CC_W_NONE ? (ST_int)(nby + nsources) + 1 : 0;
    ps.marker_var = spec->marker ? SF_nvars() : 0;
    ps.chunk = cc_chunk_rows(n);
    ps.nchunks = (n + ps.chunk - 1) / ps.chunk;
    const size_t np = ps.np, nchunks = ps.nchunks;

    stata_retcode rc = STATA_OK;
    size_t *offset = calloc(np + 1, sizeof(*offset)), *partrows = calloc(np, sizeof(*partrows));
    uint32_t **cellno = calloc(np, sizeof(*cellno)), *order = NULL, *refs = NULL;
    size_t slots = 0;          /* accumulators per part when the codes index them directly */
    uint32_t *occupied = NULL; /* occupied cells in key order */
    double **values = calloc(ntargets, sizeof(*values));
    int ok = 1;
    /* A one-cell part has group code zero throughout. Only statistics
     * that index groups need to touch those pages. */
    ps.code = !light && !ps.shift ? calloc(n, sizeof(*ps.code)) : malloc(n * sizeof(*ps.code));
    ps.off = malloc(nchunks * (np + 1) * sizeof(*ps.off));
    ps.val = calloc(nsources, sizeof(*ps.val));
    if (ps.weight_var)
        ok = (ps.w = malloc(n * sizeof(*ps.w))) != NULL;
    if (mode == CC_KEYS_BOX &&
        (light || (ps.shift && n >= CC_ST_SHARE_ROWS && box->cells <= CC_ST_DIRECT_CELLS)))
        ok = ok && (ps.seen = calloc(box->cells, 1)) != NULL;
    if (mode == CC_KEYS_DICTIONARY)
    {
        dict.slots = calloc(dict.mask + 1, dict.stride);
        dict.slot_of = malloc(CC_DICT_MAX * sizeof(*dict.slot_of));
        ok = ok && dict.slots && dict.slot_of;
    }
    for (size_t j = 0; mode == CC_KEYS_HASHED && ok && j < dict.nwords; j++)
        ok = (ps.kw[j] = malloc(n * sizeof(uint64_t))) != NULL;
    ok = ok && ps.code && ps.off && ps.val && offset && partrows && cellno && values;
    /* a number read later costs a visit to its row: worth it when the groups
     * are few next to the rows */
    const int few = mode == CC_KEYS_BOX ? box->cells <= n / 16
                                        : mode == CC_KEYS_DICTIONARY && n / 16 >= CC_DICT_MAX;
    for (size_t s = 0; ok && s < nsources; s++)
    {
        const int string = spec->widths && spec->widths[nby + s] > 0;
        if (string || (few && !spec->cw && cc_source_waits(spec, s)))
        {
            if (!ps.row)
                ok = (ps.row = malloc(n * sizeof(*ps.row))) != NULL;
        }
        else
            ok = (ps.val[s] = malloc(n * sizeof(double))) != NULL;
    }
    if (!ok)
    {
        rc = STATA_ERR_MEMORY;
        goto done;
    }

    /* A: read, code, place. With a single numeric source, read it while
     * the key's tile is still in cache and scatter from the chunk buffer. */
    const int stage_values = !light && (spec->cw || (nsources == 1 && ps.val[0] && ps.seen));
    #pragma omp parallel num_threads(team) if (team > 1)
    {
        uint32_t *cell = light ? NULL : malloc(ps.chunk * sizeof(*cell));
        uint16_t *dst = light ? NULL : malloc(ps.chunk * sizeof(*dst));
        uint32_t *obs = light ? NULL : malloc(ps.chunk * sizeof(*obs));
        double *wbuf = light ? NULL : malloc(ps.chunk * sizeof(*wbuf));
        double *stage = stage_values ? malloc(ps.chunk * nsources * sizeof(*stage)) : NULL;
        const size_t kept = mode == CC_KEYS_HASHED ? ps.chunk : CC_ST_TILE;
        uint64_t *words = mode == CC_KEYS_BOX ? NULL : malloc(kept * dict.nwords * sizeof(*words));
        ce_scratch scr;
        memset(&scr, 0, sizeof(scr));
        if ((!light && (!cell || !dst || !obs || !wbuf)) || (stage_values && !stage) ||
            (mode != CC_KEYS_BOX && !words) ||
            (spec->cond && ctools_condition_scratch(spec->cond, &scr)))
            atomic_store(&ps.stop, CC_WHY_MEMORY);
        #pragma omp for schedule(dynamic, 1)
        for (size_t c = 0; c < nchunks; c++)
        {
            if (atomic_load_explicit(&ps.stop, memory_order_relaxed))
                continue;
            int bad = ctools_cancel_requested()
                          ? CC_WHY_CANCEL
                          : light ? cc_read_light(&ps, c, words, &scr)
                                  : cc_read_chunk(&ps, c, cell, dst, obs, wbuf, stage, words, &scr);
            if (bad)
                atomic_store(&ps.stop, bad);
        }
        free(cell);
        free(dst);
        free(obs);
        free(wbuf);
        free(stage);
        free(words);
        ce_scratch_free(&scr);
    }
    *why = atomic_load(&ps.stop);
    if (*why)
    {
        rc = *why == CC_WHY_READ ? STATA_ERR_STATA_READ
             : *why == CC_WHY_MEMORY ? STATA_ERR_MEMORY
             : *why == CC_WHY_CANCEL ? STATA_ERR_CANCELLED
                                     : STATA_OK;
        goto done;
    }
    if (atomic_load(&ps.fractional) ||
        (atomic_load(&ps.negative) && spec->wtype != CC_W_IWEIGHT))
    {
        res->done = 1;
        res->rc = atomic_load(&ps.fractional) ? 401 : 402;
        goto done;
    }
    const double t1 = ctools_timer_seconds();
    res->load = t1 - started;

    /* B: the groups of each part. In a box they are its occupied cells in
     * order; otherwise their order comes from the keys below. */
    int failed = 0;
    if (light || ps.seen)
    {
        /* Map slots directly to output rows, leaving holes at CC_NONE.
         * Avoid scanning and renumbering the rows of every part. For
         * sd on 1M rows and 5,000 firms this cuts the grouping step
         * from 0.20 to 0.01 ms (benchmarks/ccollapse.do, sd). */
        const size_t cells = mode == CC_KEYS_BOX ? ps.box.cells : atomic_load(&dict.count);
        slots = light ? cells : (size_t)1 << ps.shift;
        occupied = malloc((cells ? cells : 1) * sizeof(*occupied));
        failed = !occupied;
        for (size_t c = 0; c < nchunks; c++)
        {
            const uint16_t *off = ps.off + c * (np + 1);
            for (size_t p = 0; p < np; p++)
                partrows[p] += off[p + 1] - off[p];
        }
        size_t count = 0;
        for (size_t p = 0; p < np && !failed; p++)
        {
            if (!partrows[p])
                continue;
            const size_t start = p * slots;
            cellno[p] = malloc(slots * sizeof(**cellno));
            if (!cellno[p])
            {
                failed = 1;
                break;
            }
            for (size_t g = 0; g < slots; g++)
            {
                const size_t k = start + g;
                const int used = mode != CC_KEYS_BOX || (k < cells && ps.seen[k]);
                cellno[p][g] = used ? (uint32_t)count : CC_NONE;
                if (used)
                {
                    occupied[count++] = (uint32_t)k;
                    offset[p + 1]++;
                }
            }
        }
    }
    else
    #pragma omp parallel num_threads(team) if (team > 1 && ps.shift)
    {
        const size_t width = (size_t)1 << ps.shift;
        size_t room = mode == CC_KEYS_HASHED ? 0 : width;
        uint32_t *rank = room ? malloc(room * sizeof(*rank)) : NULL;
        if (room && !rank)
        {
            #pragma omp atomic write
            failed = 1;
        }
        #pragma omp for schedule(dynamic, 1)
        for (size_t p = 0; p < np; p++)
        {
            if (mode == CC_KEYS_HASHED)
            {
                if (!cc_number_part(&ps, p, &rank, &room, &cellno[p], &partrows[p], &offset[p + 1]))
                {
                    #pragma omp atomic write
                    failed = 1;
                }
                continue;
            }
            if (!rank)
                continue;
            memset(rank, 0, width * sizeof(*rank));
            size_t rows = 0;
            for (size_t c = 0; c < nchunks; c++)
            {
                const uint16_t *off = ps.off + c * (np + 1);
                if (width > 1)
                {
                    const uint32_t *code = ps.code + c * ps.chunk;
                    for (size_t i = off[p], hi = off[p + 1]; i < hi; i++)
                        rank[code[i]] = 1;
                }
                rows += (size_t)(off[p + 1] - off[p]);
            }
            partrows[p] = rows;
            if (!rows)
                continue;
            /* A nonempty one-cell part is already one group. */
            if (width == 1)
                rank[0] = 1;
            size_t groups = 0;
            for (size_t k = 0; k < width; k++)
                groups += rank[k];
            uint32_t *list = malloc(groups * sizeof(*list));
            if (!list)
            {
                #pragma omp atomic write
                failed = 1;
                continue;
            }
            size_t g = 0;
            for (size_t k = 0; k < width; k++)
                if (rank[k])
                {
                    list[g] = (uint32_t)((p << ps.shift) + k);
                    rank[k] = (uint32_t)g++;
                }
            if (groups != (size_t)list[groups - 1] - list[0] + 1 || (list[0] & (width - 1)))
                for (size_t c = 0; c < nchunks; c++)
                {
                    const uint16_t *off = ps.off + c * (np + 1);
                    uint32_t *code = ps.code + c * ps.chunk;
                    for (size_t i = off[p], hi = off[p + 1]; i < hi; i++)
                        code[i] = rank[code[i]];
                }
            cellno[p] = list;
            offset[p + 1] = groups;
        }
        free(rank);
    }
    if (failed)
    {
        rc = STATA_ERR_MEMORY;
        goto done;
    }
    size_t nobs = 0;
    for (size_t p = 0; p < np; p++)
    {
        offset[p + 1] += offset[p];
        nobs += partrows[p];
    }
    const size_t ngroups = offset[np];
    res->nobs = nobs;
    res->ngroups = ngroups;
    res->hashed = mode != CC_KEYS_BOX;
    if (nobs == 0)
    {
        res->done = 1;
        res->rc = 2000;
        goto done;
    }

    /* The order of keys that are words. cellno[p][g], the cell or the place
     * of the group's first row, turns into the group's number. */
    cc_key_words words_of = {dict.nwords, mode == CC_KEYS_DICTIONARY ? &dict : NULL, ps.kw, NULL};
    if (mode != CC_KEYS_BOX)
    {
        order = malloc(ngroups * sizeof(*order));
        refs = malloc(ngroups * sizeof(*refs));
        uint32_t *place = malloc(ngroups * sizeof(*place));
        if (!order || !refs || !place)
        {
            free(place);
            rc = STATA_ERR_MEMORY;
            goto done;
        }
        if (mode == CC_KEYS_HASHED)
        {
            for (size_t p = 0; p < np; p++)
                if (cellno[p])
                    memcpy(refs + offset[p], cellno[p], (offset[p + 1] - offset[p]) * sizeof(*refs));
            words_of.ref = refs;
        }
        if (!cc_order_words(&words_of, ngroups, order, team))
        {
            free(place);
            rc = STATA_ERR_MEMORY;
            goto done;
        }
        #pragma omp parallel for schedule(static) num_threads(team) if (team > 1 && ngroups >= 50000)
        for (size_t r = 0; r < ngroups; r++)
            place[order[r]] = (uint32_t)r;
        #pragma omp parallel for schedule(static) num_threads(team) if (team > 1 && ngroups >= 50000)
        for (size_t p = 0; p < np; p++)
            for (size_t g = 0; cellno[p] && g < offset[p + 1] - offset[p]; g++)
            {
                size_t number = offset[p] + g;
                if (mode == CC_KEYS_DICTIONARY && !light)
                    number = ((cellno[p][g] & (((size_t)1 << ps.shift) - 1)) << CC_DICT_LOG_PARTS) | p;
                cellno[p][g] = place[number];
            }
        free(place);
    }

    /* The collapsed dataset */
    stata_data *out = &res->out;
    if (!cc_make_output(spec, mode == CC_KEYS_BOX ? NULL : dict.width, ngroups, out))
    {
        rc = STATA_ERR_MEMORY;
        goto done;
    }
    if (mode != CC_KEYS_BOX)
    {
        #pragma omp parallel for schedule(static) num_threads(team) if (team > 1 && ngroups >= 20000)
        for (size_t g = 0; g < ngroups; g++)
        {
            uint64_t w[CC_DICT_WORDS];
            for (size_t j = 0; j < dict.nwords; j++)
                w[j] = cc_key_word(&words_of, order[g], j);
            for (size_t k = 0; k < nby; k++)
            {
                stata_variable *var = &out->vars[k];
                if (!dict.width[k])
                {
                    var->data.dbl[g] = cc_word_double(w[dict.at[k]]);
                    continue;
                }
                cc_words_string(w + dict.at[k], var->str_maxlen, cc_slot(var, g));
            }
        }
    }
    for (size_t t = 0; t < ntargets; t++)
        values[t] = out->vars[nby + t].type == STATA_TYPE_DOUBLE ? out->vars[nby + t].data.dbl : NULL;
    const double t2 = ctools_timer_seconds();
    res->group = t2 - t1;

    /* C: a source of a part at a time */
    cc_parts_view view = {ps.off, nchunks, np, ps.chunk, ps.code, ps.val, ps.w};
    int status = STATA_OK;
    const size_t items = np * nsources;
    #pragma omp parallel for schedule(dynamic, 1) num_threads(team) if (team > 1 && items > 1)
    for (size_t item = 0; item < items; item++)
    {
        const size_t p = item / nsources, s = item % nsources;
        if (!cellno[p])
            continue;
        size_t groups = offset[p + 1] - offset[p];
        const uint32_t *to = mode == CC_KEYS_BOX && !ps.seen ? NULL : cellno[p];
        if (s == 0 && mode == CC_KEYS_BOX)
            for (size_t g = 0; g < groups; g++)
            {
                double key[CC_ST_MAX_KEYS];
                cc_cell_keys(&ps.box, ps.seen ? occupied[offset[p] + g] : cellno[p][g], key);
                for (size_t k = 0; k < nby; k++)
                    out->vars[k].data.dbl[offset[p] + g] = key[k];
            }
        if (slots)
            groups = slots;
        int seen;
        #pragma omp atomic read
        seen = status;
        if (seen != STATA_OK)
            continue;
        stata_retcode part_rc =
            ctools_cancel_requested() ? STATA_ERR_CANCELLED
                                      : cc_part_rows(&ps, p, s, groups, offset[p + 1] - offset[p],
                                                     offset[p], to, out);
        if (part_rc == STATA_OK && ps.val[s])
            part_rc = cc_part_source(spec, &view, p, s, groups, offset[p], to, values);
        if (part_rc == STATA_OK && ps.val[s])
            part_rc = cc_part_quantiles(spec, &view, p, s, groups, offset[p], to, partrows[p], values);
        if (part_rc != STATA_OK)
        {
            #pragma omp atomic write
            status = (int)part_rc;
        }
    }
    rc = (stata_retcode)status;
    if (rc != STATA_OK)
        goto done;
    cc_finish_percent(spec, values, ngroups);
    res->stats = ctools_timer_seconds() - t2;
    res->threads = team;
    res->done = 1;

done:
    cc_release(ps.code, n);
    cc_release(ps.row, n);
    free(ps.off);
    free(ps.seen);
    free(occupied);
    cc_release(ps.w, n);
    if (ps.val)
        for (size_t s = 0; s < nsources; s++)
            cc_release(ps.val[s], n);
    for (size_t j = 0; j < CC_DICT_WORDS; j++)
        cc_release(ps.kw[j], n);
    free(ps.val);
    if (cellno)
        for (size_t p = 0; p < np; p++)
            free(cellno[p]);
    free(cellno);
    free(order);
    free(refs);
    free(dict.slots);
    free(dict.slot_of);
    free(offset);
    free(partrows);
    free(values);
    if (rc != STATA_OK || !res->done || res->rc)
        stata_data_free(&res->out);
    return rc;
}

stata_retcode cc_stream(const cc_stream_spec *spec, cc_stream_result *res)
{
    memset(res, 0, sizeof(*res));
    stata_data_init(&res->out);
    const size_t nby = spec->nby, nsources = spec->nsources;
    if (nby > CC_ST_MAX_KEYS)
        return STATA_OK;
    const ST_int first = SF_in1(), last = SF_in2();
    if (first < 1 || last < first || last > SF_nobs())
        return STATA_OK;
    const size_t n = (size_t)(last - first) + 1;
    const int small_weighted = spec->wtype != CC_W_NONE && n < CC_ST_WEIGHTED_ROWS;
    if (n < CC_ST_MIN_ROWS || (small_weighted && spec->threads == 1))
        return STATA_OK;
    int string_key = 0;
    for (size_t v = 1; v <= nby + nsources; v++)
        if (SF_var_is_string((ST_int)v))
        {
            string_key |= v <= nby;
            /* cw marks out every row for a string source (r(2000)): the
             * general path reports it */
            if (v > nby && (spec->cw || !spec->widths || spec->widths[v - 1] < 1 ||
                            spec->widths[v - 1] > 2045))
                return STATA_OK;
        }

    if (!nby)
        return cc_pooled_ends(spec, first, n, res);

    cc_box box;
    cc_dict plan;
    size_t distinct = 0;
    int in_order = 0, why = 0;
    memset(&box, 0, sizeof(box));
    const int boxed = !string_key && cc_guess_box(nby, first, n, &box, &in_order);
    const int worded = cc_dict_plan(nby, spec->widths, &plan);
    if (!boxed && (!worded || !cc_dict_sample(&plan, first, n, &distinct, &in_order)))
        return STATA_OK;
    /* With eight 4,096-row chunks the shared loader can tile short numeric
     * loads. It verifies the sampled order and permits whole-group sums.
     * At 40K ordered rows this saves about 0.2 ms for five statistics
     * (benchmarks/ccollapse.do, sd). */
    int string_source = 0;
    for (size_t v = nby + 1; v <= nby + nsources; v++)
        string_source |= SF_var_is_string((ST_int)v) != 0;
    if (in_order && !string_key && !string_source && n >= 8 * CC_ST_CHUNK)
    {
        /* Short ordered percentile requests still benefit from assigning
         * groups to parts (13% at 40K in benchmarks/ccollapse.do). */
        int quantiles = 0;
        for (size_t t = 0; n < 200000 && t < spec->ntargets; t++)
            quantiles |= cc_stat_is_quantile(spec->targets[t].stat);
        if (!quantiles)
            return STATA_OK;
    }
    /* percent with weights: for rows in order the general path divides by one
     * running total of the rows, whose last digits differ from the sum over
     * the groups. For smaller samples use the same denominator on one
     * thread and many, including when filtering leaves the keys ordered. */
    for (size_t t = 0; t < spec->ntargets && (in_order || small_weighted) &&
                       spec->wtype != CC_W_NONE; t++)
        if (spec->targets[t].stat == CC_STAT_PERCENT)
            return STATA_OK;
    /* At 32 full chunks, share the work of three or more full scans.
     * With a single numeric source we can also share the two passes for
     * sd and semean across a larger team. At 1M rows and 5,000 firms,
     * partitioning for sd saved 10% with eight workers but cost over 20%
     * with four (benchmarks/ccollapse.do, sd). */
    const int share = spec->threads >= 4 && n >= CC_ST_SHARE_ROWS;
    const int threshold = share ? 3 : CC_PASSES_PERCENTILE;
    int light = 1;
    for (size_t s = 0; s < nsources && light; s++)
        light = cc_source_passes(spec, s) < threshold;
    if (boxed)
    {
        int direct = light && box.cells <= CC_ST_DIRECT_CELLS;
        if (direct && share && spec->threads >= 8 && nsources == 1)
            for (size_t t = 0; t < spec->ntargets; t++)
                if (spec->targets[t].stat == CC_STAT_SD || spec->targets[t].stat == CC_STAT_SEMEAN)
                    direct = 0;
        stata_retcode rc = cc_run_pass(spec, first, n, CC_KEYS_BOX, direct, &box, NULL, res, &why);
        /* a key outside the box: an outlier the sample missed */
        if (rc != STATA_OK || res->done || !worded)
            return rc;
        distinct = 0;
    }
    if (distinct < CC_ST_SAMPLE - 1)
    {
        stata_retcode rc = cc_run_pass(spec, first, n, CC_KEYS_DICTIONARY,
                                       light && distinct < CC_ST_SAMPLE * 7 / 8, NULL, &plan, res, &why);
        if (rc != STATA_OK || res->done || why != CC_WHY_MANY)
            return rc;
    }
    return cc_run_pass(spec, first, n, CC_KEYS_HASHED, 0, NULL, &plan, res, &why);
}
