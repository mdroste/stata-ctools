/* Parquet file writer (parquet_write.h).
 *
 * A row group's columns arrive in batches. Each column chunk is planned
 * (text columns: value lengths, and a dictionary when the values repeat),
 * split into pages of about 1 MiB, and every page of the batch is encoded
 * and compressed as an independent task on the OpenMP team. The pages are
 * then written in file order on the calling thread, and the chunk's
 * metadata (offsets, sizes, statistics) kept for the footer.
 *
 * Output does not depend on the thread count: page boundaries depend only
 * on the data, and each page is encoded by one thread. */
#include "parquet_write.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <pthread.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "ctools_file.h"
#include "ctools_utf8.h"
#include "ctools_version.h"

/* Stata's smallest missing value; every value at or above it is missing */
#define PQW_MISSING 8.98846567431158e307
/* Days and milliseconds from 1960-01-01 (Stata) to 1970-01-01 (Parquet) */
#define PQW_DAYS_1970 3653.0
#define PQW_MS_1970 315619200000.0

#define PQW_PAGE_BYTES ((size_t)1 << 20)
#define PQW_DICT_BYTES ((size_t)1 << 20)
#define PQW_STAT_BYTES 256

/* Parquet enumerations */
enum
{
    PT_INT32 = 1,
    PT_INT64 = 2,
    PT_FLOAT = 4,
    PT_DOUBLE = 5,
    PT_BYTE_ARRAY = 6
};
enum
{
    EN_PLAIN = 0,
    EN_RLE = 3,
    EN_RLE_DICTIONARY = 8
};

typedef struct
{
    int64_t dict_offset, data_offset; /* dict_offset -1: none */
    int64_t uncompressed, compressed;
    int64_t num_values, nulls;
    int dict, has_stats;
    uint8_t min[PQW_STAT_BYTES], max[PQW_STAT_BYTES];
    uint32_t minlen, maxlen;
} pqw_chunk;

typedef struct
{
    int64_t nrows, file_offset, uncompressed, compressed;
    pqw_chunk *chunks;
} pqw_group;

struct pqw_writer
{
    FILE *fp;
    int ncols;
    char **names;
    pqw_kind *kinds;
    int codec, level;
    int64_t offset;
    pqw_group *groups;
    int ngroups, capgroups;
    int open_group; /* a row group was begun and not ended */
    int next_col;
    size_t rows;
    int bad_column; /* the column of the last value refused, or -1 */
    char **kv_keys, **kv_values;
    size_t *kv_lens;
    int nkv;
    int (*cancelled)(void);
    double t_encode, t_write, t_wait;
    /* the encoding threads' buffers, and written pages' buffers to fill
     * again: blocks freed and allocated for every page would go to the system
     * each time, and on Windows the threads then wait for each other */
    struct pqw_scratch *scr;
    int nscr;
    pqw_buf *pool;
    int npool;
    /* the background writer */
    pthread_t thread;
    pthread_mutex_t qlock;
    pthread_cond_t qwork, qdone;
    struct pqw_job *qhead, *qtail;
    size_t qbytes;
    int thread_started, thread_failed, qstop, qabort, werr;
};

static inline int32_t date_value(double x)
{
    return (int32_t)(floor(x) - PQW_DAYS_1970);
}

/* Round in Stata milliseconds before moving the epoch. A small range
 * above INT64_MAX is representable after the offset. Those doubles are
 * already integers, so subtract in unsigned arithmetic before narrowing. */
static inline int ts_value(double x, int64_t *out)
{
    if (!(x >= -0x1p63 && x < 0x1p64)) return 0;
    if (x >= 0x1p63) {
        uint64_t unix_ms = (uint64_t)x - (uint64_t)PQW_MS_1970;
        if (unix_ms > INT64_MAX) return 0;
        *out = (int64_t)unix_ms;
    } else {
        int64_t ms = llround(x);
        if (ms < INT64_MIN + (int64_t)PQW_MS_1970) return 0;
        *out = ms - (int64_t)PQW_MS_1970;
    }
    return 1;
}

static double now(void)
{
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return (double)clock() / CLOCKS_PER_SEC;
#endif
}

static int physical(pqw_kind k)
{
    switch (k)
    {
    case PQW_FLOAT:
        return PT_FLOAT;
    case PQW_DOUBLE:
        return PT_DOUBLE;
    case PQW_TIMESTAMP:
        return PT_INT64;
    case PQW_STRING:
        return PT_BYTE_ARRAY;
    default:
        return PT_INT32;
    }
}

static size_t value_width(pqw_kind k)
{
    int p = physical(k);
    return p == PT_DOUBLE || p == PT_INT64 ? 8 : 4;
}

void pqw_set_cancel(pqw_writer *w, int (*fn)(void))
{
    if (w)
        w->cancelled = fn;
}

static int writer_join(pqw_writer *w, int abort);
static void scratch_free(pqw_writer *w);

/* At most this many written pages' buffers are kept to fill again */
#define PQW_POOL 512

static void pool_take(pqw_writer *w, pqw_buf *b)
{
    pthread_mutex_lock(&w->qlock);
    if (w->npool)
        *b = w->pool[--w->npool];
    pthread_mutex_unlock(&w->qlock);
    b->n = 0;
}

/* The writer's lock held */
static void pool_give(pqw_writer *w, pqw_buf *b)
{
    if (!w->pool)
        w->pool = malloc(PQW_POOL * sizeof(pqw_buf));
    if (w->pool && w->npool < PQW_POOL && b->p && !b->failed)
    {
        w->pool[w->npool++] = *b;
        memset(b, 0, sizeof(*b));
    }
    else
        pqw_buf_free(b);
}

static void writer_free(pqw_writer *w)
{
    if (!w)
        return;
    writer_join(w, 1);
    scratch_free(w);
    for (int i = 0; i < w->npool; i++)
        pqw_buf_free(&w->pool[i]);
    free(w->pool);
    pthread_mutex_destroy(&w->qlock);
    pthread_cond_destroy(&w->qwork);
    pthread_cond_destroy(&w->qdone);
    if (w->fp)
        fclose(w->fp);
    for (int j = 0; w->names && j < w->ncols; j++)
        free(w->names[j]);
    free(w->names);
    free(w->kinds);
    for (int g = 0; g < w->ngroups; g++)
        free(w->groups[g].chunks);
    if (w->open_group && w->groups)
        free(w->groups[w->ngroups].chunks);
    free(w->groups);
    for (int k = 0; k < w->nkv; k++)
    {
        free(w->kv_keys[k]);
        free(w->kv_values[k]);
    }
    free(w->kv_keys);
    free(w->kv_values);
    free(w->kv_lens);
    free(w);
}

pqw_writer *pqw_open(const char *path, int ncols, const char *const *names, const pqw_kind *kinds,
                     int codec, int level, char *err, size_t errcap)
{
    if (ncols < 1 || !names || !kinds || codec < PQW_CODEC_NONE || codec > PQW_CODEC_GZIP)
    {
        snprintf(err, errcap, "invalid Parquet writer arguments");
        return NULL;
    }
    pqw_writer *w = calloc(1, sizeof(*w));
    if (!w)
    {
        snprintf(err, errcap, "out of memory");
        return NULL;
    }
    pthread_mutex_init(&w->qlock, NULL);
    pthread_cond_init(&w->qwork, NULL);
    pthread_cond_init(&w->qdone, NULL);
    w->ncols = ncols;
    w->codec = codec;
    w->level = level;
    w->bad_column = -1;
    w->names = calloc((size_t)ncols, sizeof(char *));
    w->kinds = malloc((size_t)ncols * sizeof(pqw_kind));
    if (!w->names || !w->kinds)
    {
        writer_free(w);
        snprintf(err, errcap, "out of memory");
        return NULL;
    }
    for (int j = 0; j < ncols; j++)
    {
        w->names[j] = strdup(names[j] ? names[j] : "");
        w->kinds[j] = kinds[j];
        if (!w->names[j])
        {
            writer_free(w);
            snprintf(err, errcap, "out of memory");
            return NULL;
        }
    }
    w->fp = ctools_fopen(path, "wb");
    if (!w->fp)
    {
        writer_free(w);
        snprintf(err, errcap, "file could not be opened for writing");
        return NULL;
    }
    setvbuf(w->fp, NULL, _IOFBF, (size_t)4 << 20);
    if (fwrite("PAR1", 1, 4, w->fp) != 4)
    {
        writer_free(w);
        snprintf(err, errcap, "the file could not be written");
        return NULL;
    }
    w->offset = 4;
    return w;
}

int pqw_rowgroup_begin(pqw_writer *w, size_t nrows)
{
    if (!w || w->open_group || !nrows || nrows > (size_t)INT32_MAX)
        return PQW_ERR_ARG;
    if (w->ngroups + 1 > w->capgroups)
    {
        int cap = w->capgroups ? w->capgroups * 2 : 16;
        pqw_group *g = realloc(w->groups, (size_t)cap * sizeof(*g));
        if (!g)
            return PQW_ERR_MEMORY;
        w->groups = g;
        w->capgroups = cap;
    }
    pqw_group *g = &w->groups[w->ngroups];
    memset(g, 0, sizeof(*g));
    g->chunks = calloc((size_t)w->ncols, sizeof(pqw_chunk));
    if (!g->chunks)
        return PQW_ERR_MEMORY;
    g->nrows = (int64_t)nrows;
    g->file_offset = w->offset;
    w->open_group = 1;
    w->next_col = 0;
    w->rows = nrows;
    return 0;
}

/* ---------------------------------------------------------------------------
   Column plans
   --------------------------------------------------------------------------- */
typedef struct
{
    const pqw_column_data *data;
    pqw_kind kind;
    /* text */
    uint32_t *len;     /* bytes of each value */
    uint32_t *idx;     /* dictionary codes, when dict */
    uint32_t *entries; /* the row of each dictionary entry's first value */
    size_t nentries;
    int dict, bits;
    /* pages: rows page_start[p] .. page_start[p+1]-1 */
    size_t *page_start;
    size_t npages;
    struct page_task *tasks; /* the dictionary page, then the data pages */
    size_t ntasks;
} col_plan;

typedef struct page_task
{
    col_plan *col;
    int dict_page; /* 1: the dictionary page; 0: data page */
    size_t r0, r1;
    pqw_buf out;
    int64_t uncompressed;
    int64_t nulls;
    int has_minmax;
    double dmin, dmax;          /* numeric */
    const char *smin, *smax;    /* text */
    uint32_t sminlen, smaxlen;
} page_task;

static inline uint64_t text_hash(const uint8_t *s, size_t n)
{
    uint64_t h = 0x9e3779b97f4a7c15ull ^ (uint64_t)n * 0xff51afd7ed558ccdull;
    size_t i = 0;
    for (; i + 8 <= n; i += 8)
    {
        uint64_t x;
        memcpy(&x, s + i, 8);
        h = (h ^ x) * 0x9fb21c651e98df25ull;
        h ^= h >> 29;
    }
    uint64_t tail = 0;
    memcpy(&tail, s + i, n - i);
    h = (h ^ tail) * 0x9fb21c651e98df25ull;
    h ^= h >> 32;
    return h;
}

/* Text: value lengths, and a dictionary unless the values seldom repeat or
 * the entries pass 1 MiB (then the chunk is plain, as Arrow falls back).
 *
 * Long columns are split into parts of at least 64Ki rows, each
 * dictionary-encoded by a task of its own (local codes); the parts'
 * entries are then merged in row order, which gives every value the code
 * of its first appearance in the column, and the codes are translated part
 * by part. The result is the one a single pass gives, whatever the threads.
 */
#define PQW_TEXT_PART ((size_t)1 << 16)
#define PQW_TEXT_PARTS 16
#define PQW_INITIAL_TABLE 1024

typedef struct
{
    uint32_t *slot; /* entry + 1; 0 empty */
    uint64_t *hash;
    size_t cap;
} text_table;

typedef struct
{
    size_t r0, r1;
    uint32_t *rows;   /* the first row of each entry */
    uint64_t *hashes; /* each entry's hash */
    size_t n, cap, bytes;
    int over, nomem;
} text_part;

static int table_init(text_table *t, size_t cap)
{
    t->cap = cap;
    t->slot = calloc(cap, sizeof(uint32_t));
    t->hash = malloc(cap * sizeof(uint64_t));
    return t->slot && t->hash;
}

static void table_free(text_table *t)
{
    free(t->slot);
    free(t->hash);
    t->slot = NULL;
    t->hash = NULL;
}

/* The slot of the value of row r (hash h, length l) among entries whose
 * first rows are rows[]: its entry + 1, or 0 and the empty slot in *at. */
static inline uint32_t table_find(const text_table *t, const col_plan *c, const uint32_t *rows, uint64_t h,
                                  const char *v, uint32_t l, size_t *at)
{
    char *const *s = c->data->str;
    size_t m = t->cap - 1, k = (size_t)h & m;
    for (;;)
    {
        uint32_t e = t->slot[k];
        if (!e)
            break;
        uint32_t row = rows[e - 1];
        if (t->hash[k] == h && c->len[row] == l && (!l || !memcmp(s[row], v, l)))
            return e;
        k = (k + 1) & m;
    }
    *at = k;
    return 0;
}

static int table_grow(text_table *t)
{
    text_table n;
    if (!table_init(&n, t->cap * 2))
    {
        table_free(&n);
        return 0;
    }
    for (size_t q = 0; q < t->cap; q++)
        if (t->slot[q])
        {
            size_t k = (size_t)t->hash[q] & (n.cap - 1);
            while (n.slot[k])
                k = (k + 1) & (n.cap - 1);
            n.slot[k] = t->slot[q];
            n.hash[k] = t->hash[q];
        }
    table_free(t);
    *t = n;
    return 1;
}

static int part_add(text_part *p, uint32_t row, uint64_t h)
{
    if (p->n == p->cap)
    {
        size_t cap = p->cap ? p->cap * 2 : 256;
        uint32_t *r = realloc(p->rows, cap * sizeof(uint32_t));
        if (r)
            p->rows = r;
        uint64_t *x = r ? realloc(p->hashes, cap * sizeof(uint64_t)) : NULL;
        if (x)
            p->hashes = x;
        if (!r || !x)
            return 0;
        p->cap = cap;
    }
    p->rows[p->n] = row;
    p->hashes[p->n] = h;
    p->n++;
    return 1;
}

/* Each occupied bit stands for at least one distinct value. Counting just
 * the first value to set it gives lower bounds on both dictionary limits.
 * A collision can only send us to the exact table. Stop trying this shortcut
 * if the prefix already repeats enough to favor dictionary encoding. */
static int plain_text(const col_plan *c, size_t n, size_t limit)
{
    if (n < PQW_INITIAL_TABLE)
        return 0;
    const size_t bits = PQW_DICT_BYTES / 4; /* even an empty entry costs four bytes */
    uint64_t *seen = calloc(bits / 64, sizeof(*seen));
    if (!seen)
        return 0;
    size_t entries = 0, bytes = 0;
    for (size_t i = 0; i < n; i++)
    {
        if (i && entries * 2 < i)
            break;
        const char *v = c->data->str[i];
        size_t l = c->len[i];
        size_t bit = text_hash((const uint8_t *)(v ? v : ""), l) & (bits - 1);
        uint64_t mask = UINT64_C(1) << (bit % 64);
        if (!(seen[bit / 64] & mask))
        {
            seen[bit / 64] |= mask;
            bytes += 4 + l;
            if (++entries > limit || bytes > PQW_DICT_BYTES)
                break;
        }
    }
    free(seen);
    return entries > limit || bytes > PQW_DICT_BYTES;
}

/* Local codes of rows p->r0 .. p->r1-1 */
static void part_build(col_plan *c, text_part *p, size_t limit)
{
    char *const *s = c->data->str;
    text_table t;
    if (!table_init(&t, PQW_INITIAL_TABLE))
        p->nomem = 1;
    for (size_t i = p->r0; i < p->r1 && !p->over && !p->nomem; i++)
    {
        const char *v = s[i] ? s[i] : "";
        size_t l = c->len[i];
        uint64_t h = text_hash((const uint8_t *)v, l);
        size_t at = 0;
        uint32_t e = table_find(&t, c, p->rows, h, v, (uint32_t)l, &at);
        if (e)
        {
            c->idx[i] = e - 1;
            continue;
        }
        p->bytes += 4 + l;
        if (p->n + 1 > limit || p->bytes > PQW_DICT_BYTES)
        {
            p->over = 1;
            continue;
        }
        if (!part_add(p, (uint32_t)i, h))
        {
            p->nomem = 1;
            continue;
        }
        c->idx[i] = (uint32_t)(p->n - 1);
        t.slot[at] = (uint32_t)p->n;
        t.hash[at] = h;
        if (p->n * 2 > t.cap && !table_grow(&t))
            p->nomem = 1;
    }
    table_free(&t);
}

static void part_remap(col_plan *c, const text_part *p, const uint32_t *map)
{
    for (size_t i = p->r0; i < p->r1; i++)
        c->idx[i] = map[c->idx[i]];
}

static int plan_text(col_plan *c, size_t n)
{
    size_t limit = n < 64 ? n : n / 2;
    if (limit < 1)
        limit = 1;
    if (plain_text(c, n, limit))
        return 0;
    c->idx = malloc((n ? n : 1) * sizeof(uint32_t));
    if (!c->idx)
        return PQW_ERR_MEMORY;
    size_t np = n / PQW_TEXT_PART;
    if (np < 1)
        np = 1;
    if (np > PQW_TEXT_PARTS)
        np = PQW_TEXT_PARTS;
    text_part parts[PQW_TEXT_PARTS];
    memset(parts, 0, sizeof(parts));
    for (size_t q = 0; q < np; q++)
    {
        parts[q].r0 = n * q / np;
        parts[q].r1 = n * (q + 1) / np;
    }
    for (size_t q = 0; q < np; q++)
    {
        text_part *p = &parts[q];
#pragma omp task firstprivate(p) shared(c, limit)
        part_build(c, p, limit);
    }
#pragma omp taskwait

    int use = 1, nomem = 0;
    for (size_t q = 0; q < np; q++)
    {
        use &= !parts[q].over && !parts[q].nomem;
        nomem |= parts[q].nomem;
    }
    uint32_t *maps[PQW_TEXT_PARTS] = {0};
    if (use && np == 1)
    {
        /* one part: its codes are the column's */
        c->entries = parts[0].rows;
        c->nentries = parts[0].n;
        parts[0].rows = NULL;
    }
    else if (use)
    {
        /* the parts' entries, merged in row order */
        size_t total = 0, bytes = 0;
        for (size_t q = 0; q < np; q++)
            total += parts[q].n;
        size_t cap = PQW_INITIAL_TABLE;
        while (cap < 2 * total)
            cap *= 2;
        text_table t;
        c->entries = malloc((total ? total : 1) * sizeof(uint32_t));
        if (!table_init(&t, cap) || !c->entries)
            use = 0, nomem = 1;
        for (size_t q = 0; use && q < np; q++)
        {
            const text_part *p = &parts[q];
            maps[q] = malloc((p->n ? p->n : 1) * sizeof(uint32_t));
            if (!maps[q])
            {
                use = 0, nomem = 1;
                break;
            }
            for (size_t e = 0; e < p->n; e++)
            {
                uint32_t row = p->rows[e];
                const char *v = c->data->str[row] ? c->data->str[row] : "";
                size_t at = 0;
                uint32_t g = table_find(&t, c, c->entries, p->hashes[e], v, c->len[row], &at);
                if (!g)
                {
                    bytes += 4 + (size_t)c->len[row];
                    if (c->nentries + 1 > limit || bytes > PQW_DICT_BYTES)
                    {
                        use = 0;
                        break;
                    }
                    c->entries[c->nentries++] = row;
                    t.slot[at] = g = (uint32_t)c->nentries;
                    t.hash[at] = p->hashes[e];
                }
                maps[q][e] = g - 1;
            }
        }
        table_free(&t);
        if (use)
        {
            for (size_t q = 1; q < np; q++)
            {
                text_part *p = &parts[q];
                uint32_t *m = maps[q];
#pragma omp task firstprivate(p, m) shared(c)
                part_remap(c, p, m);
            }
            part_remap(c, &parts[0], maps[0]);
#pragma omp taskwait
        }
    }
    for (size_t q = 0; q < np; q++)
    {
        free(parts[q].rows);
        free(parts[q].hashes);
        free(maps[q]);
    }
    (void)nomem; /* without memory for a dictionary the chunk is plain */
    c->dict = use;
    if (!use)
    {
        free(c->idx);
        free(c->entries);
        c->idx = NULL;
        c->entries = NULL;
        c->nentries = 0;
    }
    else
    {
        int b = 1;
        while (b < 32 && ((size_t)1 << b) < c->nentries)
            b++;
        c->bits = b;
    }
    return 0;
}

static int plan_pages(col_plan *c, size_t n)
{
    size_t cap = 16;
    c->page_start = malloc((cap + 1) * sizeof(size_t));
    if (!c->page_start)
        return PQW_ERR_MEMORY;
    c->npages = 0;
    size_t r = 0;
    while (r < n)
    {
        size_t end;
        if (c->kind == PQW_STRING && !c->dict)
        {
            size_t bytes = 0;
            end = r;
            while (end < n && (bytes < PQW_PAGE_BYTES || end == r))
                bytes += 4 + (size_t)c->len[end++];
        }
        else
        {
            size_t per = c->kind == PQW_STRING ? (size_t)1 << 18 : PQW_PAGE_BYTES / value_width(c->kind);
            end = n - r < per ? n : r + per;
        }
        if (c->npages + 1 >= cap)
        {
            size_t *p = realloc(c->page_start, (cap * 2 + 1) * sizeof(size_t));
            if (!p)
                return PQW_ERR_MEMORY;
            c->page_start = p;
            cap *= 2;
        }
        c->page_start[c->npages++] = r;
        r = end;
    }
    c->page_start[c->npages] = n;
    return 0;
}

static void plan_free(col_plan *c)
{
    free(c->len);
    free(c->idx);
    free(c->entries);
    free(c->page_start);
}

/* ---------------------------------------------------------------------------
   Page encoding
   --------------------------------------------------------------------------- */
typedef struct pqw_scratch
{
    pqw_buf payload, comp;
    uint8_t *valid;
    size_t validcap;
} scratch;

static void scratch_free(pqw_writer *w)
{
    for (int t = 0; t < w->nscr; t++)
    {
        pqw_buf_free(&w->scr[t].payload);
        pqw_buf_free(&w->scr[t].comp);
        free(w->scr[t].valid);
    }
    free(w->scr);
    w->scr = NULL;
    w->nscr = 0;
}

static int grow(void **p, size_t *cap, size_t want, size_t size)
{
    if (*cap >= want)
        return 1;
    void *q = realloc(*p, want * size);
    if (!q)
        return 0;
    *p = q;
    *cap = want;
    return 1;
}

static inline int text_less(const char *a, uint32_t al, const char *b, uint32_t bl)
{
    uint32_t m = al < bl ? al : bl;
    int c = memcmp(a, b, m);
    return c < 0 || (c == 0 && al < bl);
}

/* Numeric page payload: definition levels, then the valid values */
static void numeric_payload(page_task *t, scratch *s)
{
    const double *x = t->col->data->dbl;
    pqw_kind k = t->col->kind;
    size_t n = t->r1 - t->r0;
    pqw_buf *b = &s->payload;
    if (!grow((void **)&s->valid, &s->validcap, n ? n : 1, 1))
    {
        b->failed = 1;
        return;
    }
    int64_t nulls = 0;
    double lo = INFINITY, hi = -INFINITY;
    for (size_t i = 0; i < n; i++)
    {
        double v = x[t->r0 + i];
        uint8_t ok = v < PQW_MISSING;
        s->valid[i] = ok;
        nulls += !ok;
        if (ok)
        {
            lo = v < lo ? v : lo;
            hi = v > hi ? v : hi;
        }
    }
    t->nulls = nulls;
    t->has_minmax = nulls < (int64_t)n;
    t->dmin = lo;
    t->dmax = hi;
    pqw_def_levels(b, s->valid, n);
    size_t width = value_width(k), m = (size_t)((int64_t)n - nulls);
    if (!pqw_reserve(b, m * width))
        return;
    uint8_t *out = b->p + b->n;
    size_t o = 0;
    switch (k)
    {
    case PQW_DOUBLE:
        if (!nulls)
        {
            if (n)
                memcpy(out, &x[t->r0], n * 8);
            o = n * 8;
            break;
        }
        for (size_t i = 0; i < n; i++)
            if (s->valid[i])
            {
                memcpy(out + o, &x[t->r0 + i], 8);
                o += 8;
            }
        break;
    case PQW_FLOAT:
        for (size_t i = 0; i < n; i++)
            if (s->valid[i])
            {
                float f = (float)x[t->r0 + i];
                memcpy(out + o, &f, 4);
                o += 4;
            }
        break;
    case PQW_TIMESTAMP:
        for (size_t i = 0; i < n; i++)
            if (s->valid[i])
            {
                int64_t v = 0;
                (void)ts_value(x[t->r0 + i], &v); /* checked by rows_ok */
                memcpy(out + o, &v, 8);
                o += 8;
            }
        break;
    case PQW_DATE:
        for (size_t i = 0; i < n; i++)
            if (s->valid[i])
            {
                int32_t v = date_value(x[t->r0 + i]);
                memcpy(out + o, &v, 4);
                o += 4;
            }
        break;
    default:
        for (size_t i = 0; i < n; i++)
            if (s->valid[i])
            {
                int32_t v = (int32_t)x[t->r0 + i];
                memcpy(out + o, &v, 4);
                o += 4;
            }
        break;
    }
    b->n += o;
}

static void text_minmax(page_task *t, const col_plan *c, const uint32_t *rows, size_t n, size_t r0)
{
    char *const *s = c->data->str;
    const char *lo = NULL, *hi = NULL;
    uint32_t ll = 0, hl = 0;
    for (size_t i = 0; i < n; i++)
    {
        size_t r = rows ? rows[i] : r0 + i;
        const char *v = s[r] ? s[r] : "";
        uint32_t l = c->len[r];
        if (!lo || text_less(v, l, lo, ll))
            lo = v, ll = l;
        if (!hi || text_less(hi, hl, v, l))
            hi = v, hl = l;
    }
    t->has_minmax = n > 0;
    t->smin = lo;
    t->smax = hi;
    t->sminlen = ll;
    t->smaxlen = hl;
}

static void text_payload(page_task *t, scratch *s)
{
    const col_plan *c = t->col;
    char *const *str = c->data->str;
    pqw_buf *b = &s->payload;
    size_t n = t->r1 - t->r0;
    t->nulls = 0;
    if (c->dict)
    {
        pqw_byte(b, (uint8_t)c->bits);
        pqw_rle(b, c->idx + t->r0, n, c->bits);
        return;
    }
    size_t bytes = 0;
    for (size_t i = t->r0; i < t->r1; i++)
        bytes += 4 + (size_t)c->len[i];
    if (!pqw_reserve(b, bytes))
        return;
    uint8_t *out = b->p + b->n;
    for (size_t i = t->r0; i < t->r1; i++)
    {
        uint32_t l = c->len[i];
        memcpy(out, &l, 4);
        if (l)
            memcpy(out + 4, str[i], l);
        out += 4 + (size_t)l;
    }
    b->n += bytes;
    text_minmax(t, c, NULL, n, t->r0);
}

static void dict_payload(page_task *t, scratch *s)
{
    const col_plan *c = t->col;
    char *const *str = c->data->str;
    pqw_buf *b = &s->payload;
    for (size_t e = 0; e < c->nentries; e++)
    {
        uint32_t r = c->entries[e], l = c->len[r];
        pqw_u32le(b, l);
        pqw_put(b, str[r], l);
    }
    t->nulls = 0;
    text_minmax(t, c, c->entries, c->nentries, 0);
}

static void page_header(pqw_buf *out, int dict, int32_t usize, int32_t csize, int32_t nvalues,
                        int value_encoding)
{
    pqw_thrift th;
    pqw_thrift_init(&th, out);
    pqw_field_i32(&th, 1, dict ? 2 : 0);
    pqw_field_i32(&th, 2, usize);
    pqw_field_i32(&th, 3, csize);
    if (dict)
    {
        pqw_struct_begin(&th, 7);
        pqw_field_i32(&th, 1, nvalues);
        pqw_field_i32(&th, 2, EN_PLAIN);
        pqw_struct_end(&th);
    }
    else
    {
        pqw_struct_begin(&th, 5);
        pqw_field_i32(&th, 1, nvalues);
        pqw_field_i32(&th, 2, value_encoding);
        pqw_field_i32(&th, 3, EN_RLE);
        pqw_field_i32(&th, 4, EN_RLE);
        pqw_struct_end(&th);
    }
    pqw_stop(&th);
}

static int encode_page(page_task *t, scratch *s, int codec, int level)
{
    s->payload.n = 0;
    const col_plan *c = t->col;
    if (t->dict_page)
        dict_payload(t, s);
    else if (c->kind == PQW_STRING)
        text_payload(t, s);
    else
        numeric_payload(t, s);
    if (s->payload.failed)
        return PQW_ERR_MEMORY;
    if (s->payload.n > (size_t)INT32_MAX)
        return PQW_ERR_ARG;
    const uint8_t *body = s->payload.p;
    size_t blen = s->payload.n;
    if (codec == PQW_CODEC_SNAPPY)
    {
        s->comp.n = 0;
        if (!pqw_reserve(&s->comp, pqw_snappy_bound(blen)))
            return PQW_ERR_MEMORY;
        s->comp.n = pqw_snappy_compress(s->payload.p ? s->payload.p : (const uint8_t *)"", blen, s->comp.p);
        body = s->comp.p;
        blen = s->comp.n;
    }
    else if (codec == PQW_CODEC_GZIP)
    {
        s->comp.n = 0;
        int rc = pqw_gzip_compress(s->payload.p ? s->payload.p : (const uint8_t *)"", s->payload.n, level,
                                   &s->comp);
        if (rc)
            return rc;
        body = s->comp.p;
        blen = s->comp.n;
    }
    if (blen > (size_t)INT32_MAX)
        return PQW_ERR_ARG;
    int32_t nvalues = t->dict_page ? (int32_t)c->nentries : (int32_t)(t->r1 - t->r0);
    int enc = c->kind == PQW_STRING && c->dict ? EN_RLE_DICTIONARY : EN_PLAIN;
    page_header(&t->out, t->dict_page, (int32_t)s->payload.n, (int32_t)blen, nvalues, enc);
    size_t hlen = t->out.n;
    pqw_put(&t->out, body, blen);
    if (t->out.failed)
        return PQW_ERR_MEMORY;
    t->uncompressed = (int64_t)(hlen + s->payload.n);
    return 0;
}

/* ---------------------------------------------------------------------------
   Statistics: min/max as the physical type's plain bytes
   --------------------------------------------------------------------------- */
static void stat_bytes(pqw_kind k, double v, int is_max, uint8_t *out, uint32_t *len)
{
    switch (k)
    {
    case PQW_DOUBLE:
    {
        if (v == 0)
            v = is_max ? 0.0 : -0.0;
        memcpy(out, &v, 8);
        *len = 8;
        break;
    }
    case PQW_FLOAT:
    {
        float f = (float)v;
        if (f == 0)
            f = is_max ? 0.0f : -0.0f;
        memcpy(out, &f, 4);
        *len = 4;
        break;
    }
    case PQW_TIMESTAMP:
    {
        int64_t x = 0;
        (void)ts_value(v, &x); /* checked by rows_ok */
        memcpy(out, &x, 8);
        *len = 8;
        break;
    }
    case PQW_DATE:
    {
        int32_t x = date_value(v);
        memcpy(out, &x, 4);
        *len = 4;
        break;
    }
    default:
    {
        int32_t x = (int32_t)v;
        memcpy(out, &x, 4);
        *len = 4;
        break;
    }
    }
}

static void chunk_stats(pqw_chunk *ch, pqw_kind kind, page_task *tasks, int count)
{
    int any = 0;
    double lo = 0, hi = 0;
    const char *smin = NULL, *smax = NULL;
    uint32_t sminl = 0, smaxl = 0;
    int64_t nulls = 0;
    for (int q = 0; q < count; q++)
    {
        page_task *t = &tasks[q];
        nulls += t->dict_page ? 0 : t->nulls;
        if (!t->has_minmax)
            continue;
        /* a dictionary chunk's range is its dictionary's */
        if (kind == PQW_STRING)
        {
            if (t->col->dict && !t->dict_page)
                continue;
            if (!any || text_less(t->smin, t->sminlen, smin, sminl))
                smin = t->smin, sminl = t->sminlen;
            if (!any || text_less(smax, smaxl, t->smax, t->smaxlen))
                smax = t->smax, smaxl = t->smaxlen;
        }
        else
        {
            lo = !any || t->dmin < lo ? t->dmin : lo;
            hi = !any || t->dmax > hi ? t->dmax : hi;
        }
        any = 1;
    }
    ch->nulls = nulls;
    ch->has_stats = 0;
    if (!any)
        return;
    if (kind == PQW_STRING)
    {
        if (sminl > PQW_STAT_BYTES || smaxl > PQW_STAT_BYTES)
            return;
        memcpy(ch->min, smin, sminl);
        memcpy(ch->max, smax, smaxl);
        ch->minlen = sminl;
        ch->maxlen = smaxl;
    }
    else
    {
        stat_bytes(kind, lo, 0, ch->min, &ch->minlen);
        stat_bytes(kind, hi, 1, ch->max, &ch->maxlen);
    }
    ch->has_stats = 1;
}

/* ---------------------------------------------------------------------------
   Background file writer. Pages of finished column chunks are queued in file
   order (their offsets are known when they are queued) and written by one
   helper thread while the caller loads and encodes the next columns. At most
   PQW_QUEUE_BYTES wait in the queue; past that the caller waits.
   --------------------------------------------------------------------------- */
#define PQW_QUEUE_BYTES ((size_t)256 << 20)

typedef struct pqw_job
{
    pqw_buf *bufs;
    size_t n, bytes;
    struct pqw_job *next;
} pqw_job;

static void job_free(pqw_job *j)
{
    for (size_t i = 0; i < j->n; i++)
        pqw_buf_free(&j->bufs[i]);
    free(j->bufs);
    free(j);
}

static void *writer_main(void *arg)
{
    pqw_writer *w = arg;
    pthread_mutex_lock(&w->qlock);
    for (;;)
    {
        while (!w->qhead && !w->qstop)
            pthread_cond_wait(&w->qwork, &w->qlock);
        pqw_job *j = w->qhead;
        if (!j)
            break; /* stopped with nothing left */
        w->qhead = j->next;
        if (!w->qhead)
            w->qtail = NULL;
        int skip = w->werr || w->qabort;
        pthread_mutex_unlock(&w->qlock);
        double t0 = now();
        int err = 0;
        for (size_t i = 0; !skip && !err && i < j->n; i++)
            if (j->bufs[i].n && fwrite(j->bufs[i].p, 1, j->bufs[i].n, w->fp) != j->bufs[i].n)
                err = PQW_ERR_WRITE;
        double dt = now() - t0;
        size_t bytes = j->bytes;
        pthread_mutex_lock(&w->qlock);
        for (size_t i = 0; i < j->n; i++)
            pool_give(w, &j->bufs[i]);
        job_free(j);
        w->t_write += dt;
        w->qbytes -= bytes;
        if (err && !w->werr)
            w->werr = err;
        pthread_cond_broadcast(&w->qdone);
    }
    pthread_mutex_unlock(&w->qlock);
    return NULL;
}

/* Queues the buffers (taking them over); 0 or the writer's error. */
static int enqueue(pqw_writer *w, pqw_buf *bufs, size_t n, size_t bytes)
{
    pqw_job *j = malloc(sizeof(*j));
    if (!j)
    {
        for (size_t i = 0; i < n; i++)
            pqw_buf_free(&bufs[i]);
        free(bufs);
        return PQW_ERR_MEMORY;
    }
    j->bufs = bufs;
    j->n = n;
    j->bytes = bytes;
    j->next = NULL;
    if (!w->thread_started && !w->thread_failed)
    {
        if (pthread_create(&w->thread, NULL, writer_main, w) == 0)
            w->thread_started = 1;
        else
            w->thread_failed = 1;
    }
    if (!w->thread_started)
    {
        /* no helper thread: write here */
        double t0 = now();
        int err = 0;
        for (size_t i = 0; !err && i < n; i++)
            if (bufs[i].n && fwrite(bufs[i].p, 1, bufs[i].n, w->fp) != bufs[i].n)
                err = PQW_ERR_WRITE;
        w->t_write += now() - t0;
        job_free(j);
        if (err)
            w->werr = err;
        return w->werr;
    }
    double t0 = now();
    pthread_mutex_lock(&w->qlock);
    while (w->qbytes && w->qbytes + bytes > PQW_QUEUE_BYTES && !w->werr)
        pthread_cond_wait(&w->qdone, &w->qlock);
    int err = w->werr;
    if (!err)
    {
        if (w->qtail)
            w->qtail->next = j;
        else
            w->qhead = j;
        w->qtail = j;
        w->qbytes += bytes;
        pthread_cond_signal(&w->qwork);
    }
    pthread_mutex_unlock(&w->qlock);
    w->t_wait += now() - t0;
    if (err)
        job_free(j);
    return err;
}

/* Waits for the queue to empty and stops the thread; 0 or its error.
   abort: drops what is queued. */
static int writer_join(pqw_writer *w, int abort)
{
    if (!w->thread_started)
        return w->werr;
    double t0 = now();
    pthread_mutex_lock(&w->qlock);
    w->qstop = 1;
    if (abort)
        w->qabort = 1;
    pthread_cond_signal(&w->qwork);
    pthread_mutex_unlock(&w->qlock);
    pthread_join(w->thread, NULL);
    w->thread_started = 0;
    w->t_wait += now() - t0;
    return w->werr;
}

/* ---------------------------------------------------------------------------
   Columns of a row group
   --------------------------------------------------------------------------- */
typedef struct
{
    pqw_writer *w;
    col_plan *plans;
    int count;
    size_t n;
    atomic_int failed;
} encode_job;

static inline int thread_id(void)
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

static void encode_fail(encode_job *e, int rc)
{
    int none = 0;
    atomic_compare_exchange_strong(&e->failed, &none, rc);
}

static void run_page(encode_job *e, page_task *t)
{
    if (atomic_load(&e->failed))
        return;
    if (e->w->cancelled && e->w->cancelled())
    {
        encode_fail(e, PQW_ERR_CANCEL);
        return;
    }
    pool_take(e->w, &t->out);
    int rc = encode_page(t, &e->w->scr[thread_id()], e->w->codec, e->w->level);
    if (rc)
        encode_fail(e, rc);
}

/* The column's pages (a dictionary page first), each as a task */
static void spawn_pages(encode_job *e, col_plan *c)
{
    size_t nt = c->npages + (c->dict ? 1 : 0);
    c->tasks = calloc(nt ? nt : 1, sizeof(page_task));
    if (!c->tasks)
    {
        encode_fail(e, PQW_ERR_MEMORY);
        return;
    }
    c->ntasks = nt;
    size_t q = 0;
    if (c->dict)
    {
        c->tasks[q].col = c;
        c->tasks[q].dict_page = 1;
        q++;
    }
    for (size_t p = 0; p < c->npages; p++, q++)
    {
        c->tasks[q].col = c;
        c->tasks[q].r0 = c->page_start[p];
        c->tasks[q].r1 = c->page_start[p + 1];
    }
    for (size_t i = 0; i < nt; i++)
    {
        page_task *t = &c->tasks[i];
#pragma omp task firstprivate(t, e)
        run_page(e, t);
    }
}

static void plan_column(encode_job *e, col_plan *c)
{
    if (atomic_load(&e->failed))
        return;
    int rc = 0;
    if (c->kind == PQW_STRING)
        rc = !c->data->str ? PQW_ERR_ARG : plan_text(c, e->n);
    else if (!c->data->dbl)
        rc = PQW_ERR_ARG;
    if (!rc)
        rc = plan_pages(c, e->n);
    if (rc)
        encode_fail(e, rc);
    else
        spawn_pages(e, c);
}

/* UTF-8, checking only past the first byte of 128 or more */
static inline int text_ok(const char *s, size_t n)
{
    uint64_t high = 0;
    size_t i = 0;
    for (; i + 8 <= n; i += 8)
    {
        uint64_t x;
        memcpy(&x, s + i, 8);
        high |= x;
    }
    for (; i < n; i++)
        high |= (unsigned char)s[i];
    return !(high & UINT64_C(0x8080808080808080)) || ctools_utf8_valid(s, n);
}

/* Whether rows r0..r1-1 of a column can be written: text must be UTF-8,
 * dates within Parquet's int32 days and timestamps within int64 ms. */
static int rows_ok(col_plan *plan, size_t r0, size_t r1)
{
    pqw_kind kind = plan->kind;
    const pqw_column_data *c = plan->data;
    if (kind == PQW_STRING)
    {
        for (size_t i = r0; i < r1; i++)
        {
            const char *s = c->str[i];
            size_t n = c->len ? c->len[i] : s ? strlen(s) : 0;
            plan->len[i] = n > (size_t)INT32_MAX ? INT32_MAX : (uint32_t)n;
            if (!text_ok(s, n))
                return 0;
        }
    }
    else if (kind == PQW_TIMESTAMP)
        for (size_t i = r0; i < r1; i++)
        {
            int64_t value;
            if (c->dbl[i] < PQW_MISSING && !ts_value(c->dbl[i], &value))
                return 0;
        }
    else if (kind == PQW_DATE)
        for (size_t i = r0; i < r1; i++)
        {
            double x = c->dbl[i];
            if (x < PQW_MISSING && (!isfinite(x) || floor(x) - PQW_DAYS_1970 < INT32_MIN ||
                                    floor(x) - PQW_DAYS_1970 > INT32_MAX))
                return 0;
        }
    return 1;
}

/* The first of the columns first..first+count-1 holding a value that cannot
 * be written, or -1; checked in parallel */
static int refused_column(const pqw_writer *w, int first, int count, col_plan *plans, int threads)
{
    const size_t n = w->rows, step = (size_t)1 << 16, units = (n + step - 1) / step;
    int bad = count;
#pragma omp parallel for collapse(2) schedule(dynamic, 1) reduction(min : bad) num_threads(threads) if (threads > 1 && units > 1)
    for (int j = 0; j < count; j++)
        for (size_t u = 0; u < units; u++)
        {
            pqw_kind kind = w->kinds[first + j];
            if (j >= bad || (kind != PQW_STRING && kind != PQW_DATE && kind != PQW_TIMESTAMP))
                continue;
            if (!rows_ok(&plans[j], u * step, (u + 1) * step < n ? (u + 1) * step : n))
                bad = j;
        }
    return bad < count ? first + bad : -1;
}

int pqw_bad_column(const pqw_writer *w)
{
    return w->bad_column;
}

int pqw_add_columns(pqw_writer *w, int first, int count, const pqw_column_data *cols, int threads)
{
    if (!w || !w->open_group || first != w->next_col || count < 1 || first + count > w->ncols)
        return PQW_ERR_ARG;
    if (w->werr)
        return w->werr;
    for (int j = 0; j < count; j++) {
        pqw_kind kind = w->kinds[first + j];
        if (kind == PQW_STRING && !cols[j].str) return PQW_ERR_ARG;
        if (kind != PQW_STRING && !cols[j].dbl) return PQW_ERR_ARG;
    }
    if (threads < 1)
        threads = 1;
    double t0 = now();
    w->bad_column = -1;
    size_t n = w->rows;
    encode_job e;
    memset(&e, 0, sizeof(e));
    e.w = w;
    e.n = n;
    e.count = count;
    atomic_init(&e.failed, 0);
    e.plans = calloc((size_t)count, sizeof(col_plan));
    /* threads: no more than the pages there will be (about 1 MiB each) */
    size_t est = 0;
    for (int j = 0; j < count; j++)
        est += 1 + n * (w->kinds[first + j] == PQW_STRING ? 4 : value_width(w->kinds[first + j])) / PQW_PAGE_BYTES;
    int nt = (size_t)threads < est ? threads : (int)est;
    if (nt < 1)
        nt = 1;
    if (nt > w->nscr)
    {
        scratch *s = realloc(w->scr, (size_t)nt * sizeof(scratch));
        if (s)
        {
            memset(s + w->nscr, 0, (size_t)(nt - w->nscr) * sizeof(scratch));
            w->scr = s;
            w->nscr = nt;
        }
    }
    if (!e.plans || nt > w->nscr)
    {
        free(e.plans);
        return PQW_ERR_MEMORY;
    }
    for (int j = 0; j < count; j++)
    {
        e.plans[j].data = &cols[j];
        e.plans[j].kind = w->kinds[first + j];
        if (e.plans[j].kind == PQW_STRING)
        {
            e.plans[j].len = malloc((n ? n : 1) * sizeof(uint32_t));
            if (!e.plans[j].len)
            {
                encode_fail(&e, PQW_ERR_MEMORY);
                break;
            }
        }
    }
    /* Keep the lengths from UTF-8 validation for dictionary and page planning. */
    if (!atomic_load(&e.failed))
    {
        w->bad_column = refused_column(w, first, count, e.plans, threads);
        if (w->bad_column >= 0)
            encode_fail(&e, 459);
    }

    /* Text columns are measured and dictionary-encoded as tasks of their
     * own, beside the pages of the numeric columns; each column's pages
     * become tasks once its plan is made. */
#pragma omp parallel num_threads(nt) if (nt > 1)
#pragma omp single
    {
        for (int j = 0; j < count; j++)
        {
            col_plan *c = &e.plans[j];
            if (c->kind == PQW_STRING)
            {
#pragma omp task firstprivate(c) shared(e)
                plan_column(&e, c);
            }
            else
                plan_column(&e, c);
        }
    }
    int rc = atomic_load(&e.failed);
    if (!rc && w->cancelled && w->cancelled())
        rc = PQW_ERR_CANCEL;
    w->t_encode += now() - t0;

    /* metadata, then the pages to the writer, in file order */
    pqw_group *g = &w->groups[w->ngroups];
    size_t nbufs = 0, bytes = 0;
    for (int j = 0; !rc && j < count; j++)
        nbufs += e.plans[j].ntasks;
    pqw_buf *bufs = rc ? NULL : calloc(nbufs ? nbufs : 1, sizeof(pqw_buf));
    if (!rc && !bufs)
        rc = PQW_ERR_MEMORY;
    size_t b = 0;
    for (int j = 0; !rc && j < count; j++)
    {
        col_plan *c = &e.plans[j];
        pqw_chunk *ch = &g->chunks[first + j];
        ch->dict_offset = -1;
        ch->dict = c->dict;
        ch->num_values = (int64_t)n;
        for (size_t q = 0; q < c->ntasks; q++)
        {
            page_task *t = &c->tasks[q];
            if (t->dict_page)
                ch->dict_offset = w->offset;
            else if (q == (size_t)(c->dict ? 1 : 0))
                ch->data_offset = w->offset;
            w->offset += (int64_t)t->out.n;
            ch->compressed += (int64_t)t->out.n;
            ch->uncompressed += t->uncompressed;
            bytes += t->out.n;
            bufs[b++] = t->out;
            memset(&t->out, 0, sizeof(t->out));
        }
        chunk_stats(ch, c->kind, c->tasks, (int)c->ntasks);
        g->compressed += ch->compressed;
        g->uncompressed += ch->uncompressed;
    }
    for (int j = 0; j < count; j++)
    {
        col_plan *c = &e.plans[j];
        for (size_t q = 0; c->tasks && q < c->ntasks; q++)
            pqw_buf_free(&c->tasks[q].out);
        free(c->tasks);
        plan_free(c);
    }
    free(e.plans);
    if (!rc)
        rc = enqueue(w, bufs, b, bytes);
    else
        free(bufs);
    if (!rc)
        w->next_col = first + count;
    return rc;
}

int pqw_rowgroup_end(pqw_writer *w)
{
    if (!w || !w->open_group || w->next_col != w->ncols)
        return PQW_ERR_ARG;
    w->open_group = 0;
    w->ngroups++;
    return 0;
}

int pqw_add_kv(pqw_writer *w, const char *key, const char *value, size_t vlen)
{
    if (!w || !key)
        return PQW_ERR_ARG;
    char **k = realloc(w->kv_keys, (size_t)(w->nkv + 1) * sizeof(char *));
    if (!k)
        return PQW_ERR_MEMORY;
    w->kv_keys = k;
    char **v = realloc(w->kv_values, (size_t)(w->nkv + 1) * sizeof(char *));
    if (!v)
        return PQW_ERR_MEMORY;
    w->kv_values = v;
    size_t *l = realloc(w->kv_lens, (size_t)(w->nkv + 1) * sizeof(size_t));
    if (!l)
        return PQW_ERR_MEMORY;
    w->kv_lens = l;
    char *kc = strdup(key), *vc = malloc(vlen + 1);
    if (!kc || !vc)
    {
        free(kc);
        free(vc);
        return PQW_ERR_MEMORY;
    }
    if (vlen)
        memcpy(vc, value, vlen);
    vc[vlen] = '\0';
    w->kv_keys[w->nkv] = kc;
    w->kv_values[w->nkv] = vc;
    w->kv_lens[w->nkv] = vlen;
    w->nkv++;
    return 0;
}

/* ---------------------------------------------------------------------------
   Footer
   --------------------------------------------------------------------------- */
static void schema_element(pqw_thrift *t, const char *name, pqw_kind k)
{
    pqw_elem_struct_begin(t);
    pqw_field_i32(t, 1, physical(k));
    pqw_field_i32(t, 3, k == PQW_STRING ? 0 : 1); /* REQUIRED / OPTIONAL */
    pqw_field_string(t, 4, name);
    /* converted types for older readers */
    if (k == PQW_STRING)
        pqw_field_i32(t, 6, 0); /* UTF8 */
    else if (k == PQW_DATE)
        pqw_field_i32(t, 6, 6); /* DATE */
    else if (k == PQW_INT8)
        pqw_field_i32(t, 6, 15); /* INT_8 */
    else if (k == PQW_INT16)
        pqw_field_i32(t, 6, 16); /* INT_16 */
    /* logical type */
    switch (k)
    {
    case PQW_STRING:
        pqw_struct_begin(t, 10);
        pqw_struct_begin(t, 1); /* STRING */
        pqw_struct_end(t);
        pqw_struct_end(t);
        break;
    case PQW_DATE:
        pqw_struct_begin(t, 10);
        pqw_struct_begin(t, 6); /* DATE */
        pqw_struct_end(t);
        pqw_struct_end(t);
        break;
    case PQW_TIMESTAMP:
        pqw_struct_begin(t, 10);
        pqw_struct_begin(t, 8); /* TIMESTAMP */
        pqw_field_bool(t, 1, 0);
        pqw_struct_begin(t, 2); /* unit */
        pqw_struct_begin(t, 1); /* MILLIS */
        pqw_struct_end(t);
        pqw_struct_end(t);
        pqw_struct_end(t);
        pqw_struct_end(t);
        break;
    case PQW_INT8:
    case PQW_INT16:
        pqw_struct_begin(t, 10);
        pqw_struct_begin(t, 10); /* INTEGER */
        pqw_field_i8(t, 1, k == PQW_INT8 ? 8 : 16);
        pqw_field_bool(t, 2, 1);
        pqw_struct_end(t);
        pqw_struct_end(t);
        break;
    default:
        break;
    }
    pqw_struct_end(t);
}

static void column_chunk(pqw_thrift *t, const pqw_writer *w, int j, const pqw_chunk *ch)
{
    pqw_kind k = w->kinds[j];
    pqw_elem_struct_begin(t);
    pqw_field_i64(t, 2, ch->dict_offset >= 0 ? ch->dict_offset : ch->data_offset);
    pqw_struct_begin(t, 3); /* ColumnMetaData */
    pqw_field_i32(t, 1, physical(k));
    if (k == PQW_STRING)
    {
        pqw_list_begin(t, 2, PQW_T_I32, ch->dict ? 2 : 1);
        pqw_elem_i32(t, EN_PLAIN);
        if (ch->dict)
            pqw_elem_i32(t, EN_RLE_DICTIONARY);
    }
    else
    {
        pqw_list_begin(t, 2, PQW_T_I32, 2);
        pqw_elem_i32(t, EN_PLAIN);
        pqw_elem_i32(t, EN_RLE);
    }
    pqw_list_begin(t, 3, PQW_T_BINARY, 1);
    pqw_elem_string(t, w->names[j]);
    pqw_field_i32(t, 4, w->codec == PQW_CODEC_GZIP ? 2 : w->codec == PQW_CODEC_SNAPPY ? 1 : 0);
    pqw_field_i64(t, 5, ch->num_values);
    pqw_field_i64(t, 6, ch->uncompressed);
    pqw_field_i64(t, 7, ch->compressed);
    pqw_field_i64(t, 9, ch->data_offset);
    if (ch->dict_offset >= 0)
        pqw_field_i64(t, 11, ch->dict_offset);
    pqw_struct_begin(t, 12); /* Statistics */
    pqw_field_i64(t, 3, ch->nulls);
    if (ch->has_stats)
    {
        pqw_field_binary(t, 5, ch->max, ch->maxlen);
        pqw_field_binary(t, 6, ch->min, ch->minlen);
    }
    pqw_struct_end(t);
    pqw_struct_end(t); /* ColumnMetaData */
    pqw_struct_end(t); /* ColumnChunk */
}

static int footer(const pqw_writer *w, pqw_buf *b)
{
    pqw_thrift t;
    pqw_thrift_init(&t, b);
    int64_t rows = 0;
    for (int g = 0; g < w->ngroups; g++)
        rows += w->groups[g].nrows;
    pqw_field_i32(&t, 1, 2);
    pqw_list_begin(&t, 2, PQW_T_STRUCT, (size_t)w->ncols + 1);
    pqw_elem_struct_begin(&t); /* the root */
    pqw_field_string(&t, 4, "schema");
    pqw_field_i32(&t, 5, w->ncols);
    pqw_struct_end(&t);
    for (int j = 0; j < w->ncols; j++)
        schema_element(&t, w->names[j], w->kinds[j]);
    pqw_field_i64(&t, 3, rows);
    pqw_list_begin(&t, 4, PQW_T_STRUCT, (size_t)w->ngroups);
    for (int g = 0; g < w->ngroups; g++)
    {
        const pqw_group *G = &w->groups[g];
        pqw_elem_struct_begin(&t);
        pqw_list_begin(&t, 1, PQW_T_STRUCT, (size_t)w->ncols);
        for (int j = 0; j < w->ncols; j++)
            column_chunk(&t, w, j, &G->chunks[j]);
        pqw_field_i64(&t, 2, G->uncompressed);
        pqw_field_i64(&t, 3, G->nrows);
        pqw_field_i64(&t, 5, G->file_offset);
        pqw_field_i64(&t, 6, G->compressed);
        pqw_field_i16(&t, 7, (int16_t)(g < 32767 ? g : 32767));
        pqw_struct_end(&t);
    }
    if (w->nkv)
    {
        pqw_list_begin(&t, 5, PQW_T_STRUCT, (size_t)w->nkv);
        for (int k = 0; k < w->nkv; k++)
        {
            pqw_elem_struct_begin(&t);
            pqw_field_string(&t, 1, w->kv_keys[k]);
            pqw_field_binary(&t, 2, w->kv_values[k], w->kv_lens[k]);
            pqw_struct_end(&t);
        }
    }
    pqw_field_string(&t, 6, "ctools version " CTOOLS_VERSION);
    /* column orders: TYPE_ORDER for every column, so readers use min/max */
    pqw_list_begin(&t, 7, PQW_T_STRUCT, (size_t)w->ncols);
    for (int j = 0; j < w->ncols; j++)
    {
        pqw_elem_struct_begin(&t);
        pqw_struct_begin(&t, 1);
        pqw_struct_end(&t);
        pqw_struct_end(&t);
    }
    pqw_stop(&t);
    return b->failed ? PQW_ERR_MEMORY : 0;
}

int pqw_close(pqw_writer *w, char *err, size_t errcap)
{
    if (!w)
        return PQW_ERR_ARG;
    int rc = writer_join(w, 0);
    if (!rc && w->open_group)
        rc = PQW_ERR_ARG;
    double t0 = now();
    pqw_buf b = {0};
    if (!rc)
        rc = footer(w, &b);
    if (!rc && b.n > UINT32_MAX)
        rc = PQW_ERR_ARG;
    if (!rc)
    {
        pqw_u32le(&b, (uint32_t)b.n);
        pqw_put(&b, "PAR1", 4);
        if (b.failed)
            rc = PQW_ERR_MEMORY;
    }
    if (!rc && fwrite(b.p, 1, b.n, w->fp) != b.n)
        rc = PQW_ERR_WRITE;
    if (!rc)
        w->offset += (int64_t)b.n;
    pqw_buf_free(&b);
    FILE *fp = w->fp;
    w->fp = NULL;
    if (fclose(fp) != 0 && !rc)
        rc = PQW_ERR_WRITE;
    w->t_write += now() - t0;
    if (rc)
        snprintf(err, errcap, "%s",
                 rc == PQW_ERR_MEMORY ? "out of memory"
                 : rc == PQW_ERR_WRITE ? "the file could not be written (disk full?)"
                                       : "invalid Parquet writer state");
    writer_free(w);
    return rc;
}

void pqw_abort(pqw_writer *w)
{
    writer_free(w);
}

int pqw_rowgroups(const pqw_writer *w)
{
    return w ? w->ngroups : 0;
}

void pqw_times(const pqw_writer *w, double *encode, double *write)
{
    *encode = w ? w->t_encode : 0;
    *write = w ? w->t_write : 0;
}

int pqw_finish(pqw_writer *w)
{
    return w ? writer_join(w, 0) : PQW_ERR_ARG;
}

double pqw_wait_time(const pqw_writer *w)
{
    return w ? w->t_wait : 0;
}
