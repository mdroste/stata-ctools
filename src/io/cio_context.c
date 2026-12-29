#include "ctools_file.h"
#include "cio_internal.h"
#include "ctools_cancel.h"
#include "ctools_threads.h"
#ifndef _WIN32
#include <sys/mman.h>
#include <unistd.h>
#endif

#define CIO_ARENA_BLOCK ((size_t)1 << 20)

char *cio_arena_alloc(cio_arena **head, size_t n)
{
    cio_arena *a = *head;
    if (!a || n > a->cap - a->used)
    {
        size_t cap = n > CIO_ARENA_BLOCK ? n : CIO_ARENA_BLOCK;
        a = malloc(sizeof(*a) + cap);
        if (!a)
            return NULL;
        a->next = *head;
        a->used = 0;
        a->cap = cap;
        *head = a;
    }
    char *p = a->data + a->used;
    a->used += n;
    return p;
}

/* Gives a reader's arena blocks to the dataset, which frees them */
void cio_arena_join(cio_dataset *d, cio_arena *head)
{
    if (!head)
        return;
    cio_arena *tail = head;
    while (tail->next)
        tail = tail->next;
    tail->next = d->arenas;
    d->arenas = head;
}

int cio_map_open(cio_map *map, const char *path)
{
    memset(map, 0, sizeof(*map));
#ifdef _WIN32
    HANDLE file = ctools_create_file(path, GENERIC_READ,
                                     FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
                                     OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL);
    if (file == INVALID_HANDLE_VALUE)
        return 601;
    LARGE_INTEGER size;
    if (!GetFileSizeEx(file, &size) || !size.QuadPart || (uint64_t)size.QuadPart > SIZE_MAX)
    {
        CloseHandle(file);
        return 601;
    }
    HANDLE mapping = CreateFileMappingW(file, NULL, PAGE_READONLY, 0, 0, NULL);
    CloseHandle(file);
    if (!mapping)
        return 909;
    map->data = MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, 0);
    if (!map->data)
    {
        CloseHandle(mapping);
        return 909;
    }
    map->handle = mapping;
    map->size = (size_t)size.QuadPart;
#else
    int fd = open(path, O_RDONLY);
    if (fd < 0)
        return 601;
    struct stat st;
    if (fstat(fd, &st) || st.st_size <= 0 || (uint64_t)st.st_size > SIZE_MAX)
    {
        close(fd);
        return 601;
    }
    void *data = mmap(NULL, (size_t)st.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
    close(fd);
    if (data == MAP_FAILED)
        return 909;
    map->data = data;
    map->size = (size_t)st.st_size;
#endif
    /* Fault the pages in side by side: the readers walk the file in order,
     * where one thread would take every fault */
    const size_t step = 4096, pages = (map->size + step - 1) / step;
    if (pages > 4096)
    {
        const int threads = cio_threads(pages / 1024);
        unsigned touched = 0;
#pragma omp parallel for schedule(static) num_threads(threads) reduction(+ : touched)
        for (size_t k = 0; k < pages; k++)
            touched += map->data[k * step];
        volatile unsigned sink = touched;
        (void)sink;
    }
    return 0;
}

void cio_map_close(cio_map *map)
{
    if (!map->data)
        return;
#ifdef _WIN32
    UnmapViewOfFile(map->data);
    CloseHandle(map->handle);
#else
    munmap((void *)map->data, map->size);
#endif
    memset(map, 0, sizeof(*map));
}

/* Threads for a parallel region over this many units of work */
int cio_threads(size_t units)
{
    int threads = ctools_get_max_threads();
    if ((size_t)threads > units)
        threads = (int)units;
    return threads > 1 ? threads : 1;
}

void *cio_realloc(void *p, size_t n, size_t width)
{
    if (width && n > SIZE_MAX / width)
        return NULL;
    return realloc(p, n * width);
}

void cio_dataset_free(cio_dataset *d)
{
    for (int j = 0; d->cols && j < d->nvar; j++)
    {
        cio_column *c = &d->cols[j];
        if (c->strings && !c->arena)
            for (size_t i = 0; i < d->nobs; i++)
                free(c->strings[i]);
        free(c->strings);
        free(c->numbers);
        free(c->lengths);
    }
    while (d->arenas)
    {
        cio_arena *next = d->arenas->next;
        free(d->arenas);
        d->arenas = next;
    }
    for (size_t i = 0; i < d->nlabels; i++)
    {
        free(d->labels[i].set);
        free(d->labels[i].text);
    }
    free(d->cols);
    free(d->labels);
    free(d->select);
    memset(d, 0, sizeof(*d));
}

void cio_copy_text(char *out, size_t cap, const char *s)
{
    snprintf(out, cap, "%s", s ? s : "");
}

int cio_local_text(const char *key, char *out, int size)
{
    char name[128];
    snprintf(name, sizeof(name), "_%s", key);
    out[0] = 0;
    return SF_macro_use(name, out, size - 1);
}

int cio_save(const char *key, const char *value)
{
    char name[128];
    if (!strncmp(key, "__cio_", 6))
        snprintf(name, sizeof(name), "CTOOLS_CIO_%s", key + 6);
    else
        cio_copy_text(name, sizeof(name), key);
    return SF_macro_save(name, (char *)(value ? value : ""));
}

int cio_save_number(const char *key, size_t v)
{
    char s[40];
    snprintf(s, sizeof(s), "%zu", v);
    return cio_save((char *)key, s);
}

int cio_local_number(const char *key, size_t v)
{
    char name[128], s[40];
    snprintf(name, sizeof(name), "_%s", key);
    snprintf(s, sizeof(s), "%zu", v);
    return SF_macro_save(name, s);
}

int cio_export_rows(cio_rows *rows, const char *selection)
{
    memset(rows, 0, sizeof(*rows));
    if (!strcmp(selection, "touse"))
    {
        /* Stata answers an if one observation at a time; the shared
           selection reads the sample marker in parallel instead. */
        rows->marker = 1;
        stata_retcode rc = ctools_data_select(&rows->marked, 0, 0, CTOOLS_LOAD_MARKER);
        if (rc != STATA_OK)
            return ctools_stata_rc(rc);
        rows->map = rows->marked.obs_map;
        rows->n = rows->marked.data.nobs;
        return 0;
    }
    rows->first = SF_in1();
    if (rows->first < 1 || SF_in2() < rows->first)
        return 0;
    rows->n = (size_t)(SF_in2() - rows->first) + 1;
    if (!strcmp(selection, "skipif"))
        return 0;
    rows->checked = malloc(rows->n * sizeof(perm_idx_t));
    if (!rows->checked)
        return 909;
    size_t n = 0;
    for (int i = rows->first; i <= SF_in2(); i++)
        if (SF_ifobs(i))
            rows->checked[n++] = (perm_idx_t)i;
    rows->map = rows->checked;
    rows->n = n;
    return 0;
}

void cio_rows_free(cio_rows *rows)
{
    if (rows->marker)
        ctools_filtered_data_free(&rows->marked);
    free(rows->checked);
    memset(rows, 0, sizeof(*rows));
}

/* Publish the first error in file order, even when workers finish out of order. */
static int cio_flush_chunks(const cio_chunk *batch, size_t n, void *out, cio_flush_fn flush)
{
    for (size_t j = 0; j < n; j++)
    {
        int rc = batch[j].rc ? batch[j].rc : flush(out, &batch[j]);
        if (rc)
            return rc;
    }
    return 0;
}

/* Alternate between two bounded batches. While the caller writes the
 * previous batch, workers encode the next. The caller can then help with
 * encoding. The end of the parallel region protects reuse of both buffers.
 * Avoid an ordered section per chunk: on benchmarks/profiles.do export_spss
 * (1M rows, arm64, 12 threads), that took 93-879 ms vs 39-41 ms here. */
int cio_write_chunks(const cio_rows *rows, size_t bound, size_t scratch,
                     const void *writer, cio_encode_fn encode, void *out, cio_flush_fn flush)
{
    if (!rows->n)
        return 0;
    if (!bound)
        return 909;
    const size_t per = bound < (1 << 18) ? (1 << 18) / bound : 1;
    const size_t chunks = (rows->n + per - 1) / per;
    const int threads = cio_threads(chunks);
    const size_t wave = threads > 1 && per > 1 ? 2 * (size_t)threads : (size_t)threads;
    const int overlap = threads > 1 && per > 1 && chunks > wave;
    size_t slots = overlap ? 2 * wave : wave;
    if (slots > chunks)
        slots = chunks;
    if (scratch > SIZE_MAX - per * bound)
        return 909;
    const size_t stride = per * bound + scratch;
    cio_chunk *batch = calloc(slots, sizeof(*batch));
    unsigned char *buffer = cio_realloc(NULL, slots, stride);
    int rc = batch && buffer ? 0 : 909;
    size_t next = 0, pending = 0, previous = 0;
    for (size_t base = 0; !rc && base < chunks; base += wave)
    {
        const size_t n = chunks - base < wave ? chunks - base : wave;
        if (ctools_cancel_requested())
        {
            rc = 1;
            break;
        }
#pragma omp parallel num_threads(threads) if (threads > 1)
        {
#pragma omp master
            {
                if (pending)
                    rc = cio_flush_chunks(batch + previous, pending, out, flush);
            }
#pragma omp for schedule(dynamic, 1)
            for (size_t j = 0; j < n; j++)
            {
                const size_t first = (base + j) * per;
                const size_t count = rows->n - first < per ? rows->n - first : per;
                unsigned char *data = buffer + (next + j) * stride;
                cio_chunk chunk = {.data = data, .scratch = data + per * bound};
                encode(writer, rows, first, count, &chunk);
                batch[next + j] = chunk;
            }
        }
        if (rc)
            break;
        if (overlap)
        {
            previous = next;
            next = wave - next;
            pending = n;
        }
        else
            rc = cio_flush_chunks(batch, n, out, flush);
    }
    if (!rc && ctools_cancel_requested())
        rc = 1;
    if (!rc && pending)
        rc = cio_flush_chunks(batch + previous, pending, out, flush);
    free(buffer);
    free(batch);
    return rc;
}

double cio_tagged_missing(char tag)
{
    int n = tag >= 'A' && tag <= 'Z' ? tag - 'A' + 1 : tag >= 'a' && tag <= 'z' ? tag - 'a' + 1 : 0;
    uint64_t bits;
    double v = SV_missval;
    memcpy(&bits, &v, 8);
    bits += (uint64_t)n << 40;
    memcpy(&v, &bits, 8);
    return v;
}

double cio_number_value(readstat_value_t v)
{
    if (readstat_value_is_tagged_missing(v))
        return cio_tagged_missing(readstat_value_tag(v));
    if (readstat_value_is_system_missing(v))
        return SV_missval;
    switch (readstat_value_type(v))
    {
    case READSTAT_TYPE_INT8:
        return readstat_int8_value(v);
    case READSTAT_TYPE_INT16:
        return readstat_int16_value(v);
    case READSTAT_TYPE_INT32:
        return readstat_int32_value(v);
    case READSTAT_TYPE_FLOAT:
        return readstat_float_value(v);
    default:
        return readstat_double_value(v);
    }
}

int cio_reserve_rows(cio_dataset *d, size_t rows)
{
    if (rows <= d->capacity)
        return 0;
    if (rows > INT_MAX)
        return 920;
    size_t cap = d->capacity ? d->capacity : 256;
    while (cap < rows)
        cap = cap > INT_MAX / 2 ? (size_t)INT_MAX : cap * 2;
    for (int j = 0; j < d->nvar; j++)
    {
        cio_column *c = &d->cols[j];
        if (c->skip)
            continue;
        if (c->is_string)
        {
            char **p = cio_realloc(c->strings, cap, sizeof(char *));
            if (!p)
                return 909;
            if (c->binary)
            {
                size_t *lengths = cio_realloc(c->lengths, cap, sizeof(size_t));
                if (!lengths)
                {
                    c->strings = p;
                    return 909;
                }
                c->lengths = lengths;
                memset(lengths + d->capacity, 0, (cap - d->capacity) * sizeof(size_t));
            }
            c->strings = p;
            memset(p + d->capacity, 0, (cap - d->capacity) * sizeof(char *));
        }
        if (!c->is_string || c->format_numbers)
        {
            double *p = cio_realloc(c->numbers, cap, sizeof(double));
            if (!p)
                return 909;
            c->numbers = p;
            for (size_t i = d->capacity; i < cap; i++)
                p[i] = SV_missval;
        }
    }
    d->capacity = cap;
    return 0;
}

int cio_civil_days(int y, unsigned m, unsigned d)
{
    y -= m <= 2;
    int era = (y >= 0 ? y : y - 399) / 400;
    unsigned yy = (unsigned)(y - era * 400);
    unsigned doy = (153 * (m > 2 ? m - 3 : m + 9) + 2) / 5 + d - 1;
    return era * 146097 + (int)(yy * 365 + yy / 4 - yy / 100 + doy) - 715815;
}

void cio_days_civil(int days, int *y, unsigned *m, unsigned *d)
{
    int z = days + 715815, era = (z >= 0 ? z : z - 146096) / 146097;
    unsigned doe = (unsigned)(z - era * 146097),
             yy = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    *y = (int)yy + era * 400;
    unsigned doy = doe - (365 * yy + yy / 4 - yy / 100), mp = (5 * doy + 2) / 153;
    *d = doy - (153 * mp + 2) / 5 + 1;
    *m = mp < 10 ? mp + 3 : mp - 9;
    *y += *m <= 2;
}

/* Round the decimal digits d[0..n) (from %.30e) to p digits, half away from
   zero as Stata rounds; a carry raises *e. */
static void cio_round_digits(char *d, int n, int p, int *e)
{
    if (p >= n || d[p] < '5')
        return;
    int i = p - 1;
    for (; i >= 0 && d[i] == '9'; i--)
        d[i] = '0';
    if (i >= 0)
        d[i]++;
    else
    {
        memmove(d + 1, d, (size_t)p - 1);
        d[0] = '1';
        (*e)++;
    }
}
/* Stata's %w.0g text of x, |x| >= 1: fixed with w-2 significant digits
   when the integer part fits, else d.ddde+XX with w-7 decimals (w-8 for a
   three-digit exponent, "d.e+XXX" at none). */
static void cio_stata_g(double x, int w, char *out, size_t cap)
{
    char text[64], d[40];
    snprintf(text, sizeof(text), "%.30e", fabs(x));
    int n = 0, e = atoi(strchr(text, 'e') + 1);
    for (const char *c = text; *c && *c != 'e'; c++)
        if (isdigit((unsigned char)*c))
            d[n++] = *c;
    int p = w - 2 < 17 ? w - 2 : 17, fe = e;
    char fd[40];
    memcpy(fd, d, (size_t)n);
    if (p >= 1)
        cio_round_digits(fd, n, p, &fe);
    if (p >= 1 && fe >= 0 && fe < p)
    {
        int last = p;
        while (last > fe + 1 && fd[last - 1] == '0')
            last--;
        snprintf(out, cap, "%s%.*s%s%.*s", x < 0 ? "-" : "", fe + 1, fd, last > fe + 1 ? "." : "",
                 last - fe - 1, fd + fe + 1);
        return;
    }
    int frac = abs(e) < 100 ? (w - 7 > 1 ? w - 7 : 1) : (w - 8 > 0 ? w - 8 : 0);
    cio_round_digits(d, n, frac + 1, &e);
    snprintf(out, cap, "%s%c.%.*se%c%02d", x < 0 ? "-" : "", d[0], frac, d + 1, e < 0 ? '-' : '+',
             abs(e));
}
void cio_excel_date_text(double days, uint8_t code, char *out, size_t cap)
{
    double ms = days * 86400 * 1000;
    /* A value Stata cannot show in the cell's %t format (before 0100 or
       after 9999) is shown as Stata shows it: %w.0g, w the format's width
       up to 12, right-aligned in that width. */
    int datetime = cio_excel_date_kind(code) == 2;
    double shown = datetime ? floor(ms) : floor(days);
    if (!isfinite(shown) || (datetime ? shown < -58695840000000.0 || shown > 253717919999999.0
                                     : shown < -679350 || shown > 2936549))
    {
        int width = code == 14 ? 10 : code == 15 || code == CIO_EXCEL_DATE ? 9
                    : code == 16 || code == 17 ? 6 : code == 18 || code == 21 || code == 46 || code == CIO_EXCEL_TIME ? 8
                    : code == 19 ? 11 : code == 20 || code == 45 || code == 47 ? 5 : code == 22 ? 16 : 18;
        char text[64];
        if (!isfinite(shown))
            cio_copy_text(text, sizeof(text), ".");
        else
            cio_stata_g(datetime ? ms : days, width < 12 ? width : 12, text, sizeof(text));
        snprintf(out, cap, "%*s", width, text);
        return;
    }
    long long whole = 0, seconds = 0;
    if (cio_excel_date_kind(code) == 2)
    {
        long long t = (long long)floor(ms);
        long long sec = t / 1000 - (t % 1000 < 0);
        whole = sec / 86400 - (sec % 86400 < 0);
        seconds = sec - whole * 86400;
    }
    else
        whole = (long long)floor(ms / 86400000);
    int year;
    unsigned month, day;
    cio_days_civil((int)whole, &year, &month, &day);
    static const char *months[] = {"Jan", "Feb", "Mar", "Apr", "May", "Jun",
                                   "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
    static const char *small[] = {"jan", "feb", "mar", "apr", "may", "jun",
                                  "jul", "aug", "sep", "oct", "nov", "dec"};
    int total = (int)seconds;
    int h = total / 3600, m = total / 60 % 60, s = total % 60;
    char text[100];
    switch (code)
    {
    case 14:
        snprintf(text, sizeof(text), "%u/%u/%04d", month, day, year);
        snprintf(out, cap, "%10s", text);
        break;
    case 15:
        snprintf(out, cap, "%2u-%s-%02d", day, months[month - 1], (year % 100 + 100) % 100);
        break;
    case 16:
        snprintf(out, cap, "%2u-%s", day, months[month - 1]);
        break;
    case 17:
        snprintf(out, cap, "%s-%02d", months[month - 1], (year % 100 + 100) % 100);
        break;
    case 18:
        snprintf(out, cap, "%2d:%02d %s", h % 12 ? h % 12 : 12, m, h < 12 ? "AM" : "PM");
        break;
    case 19:
        snprintf(out, cap, "%2d:%02d:%02d %s", h % 12 ? h % 12 : 12, m, s, h < 12 ? "AM" : "PM");
        break;
    case 20:
        snprintf(out, cap, "%2d:%02d", h, m);
        break;
    case 21:
    case 46:
    case CIO_EXCEL_TIME:
        snprintf(out, cap, "%02d:%02d:%02d", h, m, s);
        break;
    case 22:
        /* ccYY: no leading zeros on the century (1/1/100) */
        snprintf(text, sizeof(text), "%u/%u/%d %d:%02d", month, day, year, h % 12 ? h % 12 : 12,
                 m);
        snprintf(out, cap, "%16s", text);
        break;
    case 45:
    case 47:
        snprintf(out, cap, "%02d:%02d", m, s);
        break;
    case CIO_EXCEL_DATE:
        snprintf(out, cap, "%02u%s%04d", day, small[month - 1], year);
        break;
    default:
        snprintf(out, cap, "%02u%s%04d %02d:%02d:%02d", day, small[month - 1], year, h, m, s);
        break;
    }
}

int cio_export_meta(int index, const char *field, char *out, int cap)
{
    char key[100];
    snprintf(key, sizeof(key), "__cio_%s_%d", field, index);
    return cio_local_text(key, out, cap);
}
