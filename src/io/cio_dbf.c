#include "ctools_file.h"
#include "cio_internal.h"
#include "ctools_cancel.h"
#include "ctools_eisel_lemire.h"
#include <locale.h>
#include <stdatomic.h>

unsigned cio_dbf_u16(const unsigned char *p)
{
    return (unsigned)p[0] | (unsigned)p[1] << 8;
}

uint32_t cio_dbf_u32(const unsigned char *p)
{
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}

void cio_dbf_p16(unsigned char *p, unsigned v)
{
    p[0] = (unsigned char)v;
    p[1] = (unsigned char)(v >> 8);
}

void cio_dbf_p32(unsigned char *p, uint32_t v)
{
    for (int i = 0; i < 4; i++)
        p[i] = (unsigned char)(v >> (8 * i));
}

/* mantissa * 10^exponent rounded to the nearest double (ties to even), for
 * |exponent| <= 19, by integer arithmetic; 0 when it cannot. Eisel-Lemire
 * leaves ties and near ties, such as the exact decimals of floats, which
 * strtod would handle one thread at a time (it locks). */
static int cio_exact_decimal(uint64_t mantissa, int exponent, double *out)
{
    static const uint64_t ten[20] = {
        UINT64_C(1), UINT64_C(10), UINT64_C(100), UINT64_C(1000), UINT64_C(10000),
        UINT64_C(100000), UINT64_C(1000000), UINT64_C(10000000), UINT64_C(100000000),
        UINT64_C(1000000000), UINT64_C(10000000000), UINT64_C(100000000000),
        UINT64_C(1000000000000), UINT64_C(10000000000000), UINT64_C(100000000000000),
        UINT64_C(1000000000000000), UINT64_C(10000000000000000), UINT64_C(100000000000000000),
        UINT64_C(1000000000000000000), UINT64_C(10000000000000000000)};
    if (!mantissa || exponent < -19 || exponent > 19)
        return 0;
    __uint128_t q;
    int scale = 0, sticky = 0;
    if (exponent >= 0)
        q = (__uint128_t)mantissa * ten[exponent];
    else
    {
        const uint64_t d = ten[-exponent];
        /* a quotient of 55 or 56 bits */
        const int shift = 55 - (__builtin_clzll(d) - __builtin_clzll(mantissa));
        if (shift < 0)
            return 0;
        const __uint128_t n = (__uint128_t)mantissa << shift;
        q = n / d;
        sticky = (n % d) != 0;
        scale = -shift;
    }
    const uint64_t high = (uint64_t)(q >> 64);
    const int bits = high ? 128 - __builtin_clzll(high) : 64 - __builtin_clzll((uint64_t)q);
    if (bits <= 54)
    {
        if (sticky)
            return 0;
        *out = ldexp((double)(uint64_t)q, scale);
        return 1;
    }
    /* 53 bits and a half bit, with the rest in sticky */
    const int drop = bits - 54;
    sticky |= (q & (((__uint128_t)1 << drop) - 1)) != 0;
    uint64_t m = (uint64_t)(q >> drop);
    const int half = (int)(m & 1);
    m >>= 1;
    if (half && (sticky || (m & 1)))
        m++;
    *out = ldexp((double)m, scale + drop + 1);
    return 1;
}

/* The value strtod() gives a plain decimal number s[0..n), or 0 to leave it
 * to strtod (other forms, more than 19 significant digits, extremes). The
 * result is correctly rounded, as strtod's. */
static int cio_dbf_fast_number(const char *s, size_t n, double *out)
{
    const char *p = s, *end = s + n;
    int negative = 0, any = 0, significant = 0, exponent = 0;
    uint64_t mantissa = 0;
    if (p < end && (*p == '-' || *p == '+'))
        negative = *p++ == '-';
    for (int fraction = 0; p < end; p++)
    {
        unsigned digit = (unsigned)(unsigned char)*p - '0';
        if (digit < 10)
        {
            any = 1;
            if (fraction)
                exponent--;
            if (!mantissa && !digit)
                continue;
            if (++significant > 19)
                return 0;
            mantissa = mantissa * 10 + digit;
        }
        else if (*p == '.' && !fraction)
            fraction = 1;
        else
            break;
    }
    if (!any)
        return 0;
    if (p < end && (*p == 'e' || *p == 'E'))
    {
        int sign = 1, value = 0;
        p++;
        if (p < end && (*p == '-' || *p == '+'))
            sign = *p++ == '-' ? -1 : 1;
        if (p == end)
            return 0;
        for (; p < end && *p >= '0' && *p <= '9'; p++)
        {
            value = value * 10 + (*p - '0');
            if (value > 9999)
                return 0;
        }
        exponent += sign * value;
    }
    if (p != end || exponent < -300 || exponent > 288)
        return 0;
    if (!mantissa)
    {
        *out = negative ? -0.0 : 0.0;
        return 1;
    }
    if (eisel_lemire_compute(mantissa, exponent, negative, out))
        return 1;
    if (!cio_exact_decimal(mantissa, exponent, out))
        return 0;
    if (negative)
        *out = -*out;
    return 1;
}

/* The number in a numeric (N or F), date (D) or logical (L) field, its text
 * s[0..len) with the blanks around it removed */
static double cio_dbf_field(char type, const char *s, size_t len, int point)
{
    double x = SV_missval;
    if (type == 'L')
    {
        if (len && (*s == 'T' || *s == 't' || *s == 'Y' || *s == 'y'))
            x = 1;
        else if (len && (*s == 'F' || *s == 'f' || *s == 'N' || *s == 'n'))
            x = 0;
    }
    else if (type == 'D')
    {
        /* Invalid dates remain missing; civil_days deliberately
         * normalizes overflow and is not a calendar validator. */
        int digits = len == 8;
        for (size_t k = 0; digits && k < len; k++)
            digits = s[k] >= '0' && s[k] <= '9';
        if (digits)
        {
            int y = (s[0]-'0')*1000 + (s[1]-'0')*100 + (s[2]-'0')*10 + s[3]-'0';
            int m = (s[4]-'0')*10 + s[5]-'0';
            int d = (s[6]-'0')*10 + s[7]-'0';
            static const int days[] = {31,28,31,30,31,30,31,31,30,31,30,31};
            /* Native Stata dates begin at year 0100. */
            if (y >= 100 && m >= 1 && m <= 12)
            {
                int last = days[m-1] + (m == 2 && y % 4 == 0 && (y % 100 != 0 || y % 400 == 0));
                if (d >= 1 && d <= last)
                    x = cio_civil_days(y, (unsigned)m, (unsigned)d);
            }
        }
    }
    /* "." is missing, as strtod would find, without strtod: its locale
     * handling is slow from many threads at once */
    else if (len && !(len == 1 && *s == '.'))
    {
        if (len == 2 && s[0] == '.' && s[1] >= 'a' && s[1] <= 'z')
            x = cio_tagged_missing(s[1]);
        else
        {
            double t;
            if (point && cio_dbf_fast_number(s, len, &t))
                return t;
            /* As native, 1D5 is 1e5 and hexadecimal text is no number */
            char text[256], *end;
            int hex = 0;
            for (size_t k = 0; k < len; k++)
            {
                text[k] = s[k] == 'd' || s[k] == 'D' ? 'e' : s[k];
                hex |= s[k] == 'x' || s[k] == 'X';
            }
            text[len] = 0;
            t = strtod(text, &end);
            if (!hex && end != text && !*end && isfinite(t))
                x = t;
        }
    }
    return x;
}

/* A field of a record: its bytes up to the first NUL, blanks trimmed */
static const char *cio_dbf_trim(const unsigned char *field, size_t width, size_t *len)
{
    const unsigned char *nul = memchr(field, 0, width);
    size_t n = nul ? (size_t)(nul - field) : width;
    while (n && *field == ' ')
    {
        field++;
        n--;
    }
    while (n && field[n - 1] == ' ')
        n--;
    *len = n;
    return (const char *)field;
}

/* Records per unit of the parallel reader */
#define CIO_DBF_ROWS 4096

/* Reads the records in parallel from a mapping of the file. Returns 0 when
 * done, -1 to read them one at a time (which reports what is wrong with
 * them), or an error code. */
static int cio_dbf_records(cio_dataset *dataset, const char *path, const unsigned char *fields,
                           size_t header, size_t record, size_t n, int point)
{
    const int nvar = dataset->nvar;
    const size_t units = (n + CIO_DBF_ROWS - 1) / CIO_DBF_ROWS;
    cio_map map;
    if (units < 2 || nvar < 1 || cio_map_open(&map, path))
        return -1;
    size_t *kept = NULL, total = 0;
    int result = -1;
    if (map.size < header || n > (map.size - header) / record)
        goto done;
    kept = calloc(units + 1, sizeof(*kept));
    if (!kept)
        goto done;
    const unsigned char *data = map.data + header;
    const int threads = cio_threads(units);
    atomic_int bad = 0;
    /* Count the records each unit keeps: '*' marks a deleted one */
#pragma omp parallel for schedule(static) num_threads(threads)
    for (size_t u = 0; u < units; u++)
    {
        size_t count = 0;
        const size_t last = (u + 1) * CIO_DBF_ROWS < n ? (u + 1) * CIO_DBF_ROWS : n;
        for (size_t i = u * CIO_DBF_ROWS; i < last; i++)
        {
            unsigned char mark = data[i * record];
            if (mark == ' ')
                count++;
            else if (mark != '*')
                atomic_store(&bad, 1);
        }
        kept[u + 1] = count;
    }
    if (atomic_load(&bad))
        goto done;
    for (size_t u = 0; u < units; u++)
        kept[u + 1] += kept[u];
    total = kept[units];
    if (!total)
    {
        result = 0;
        goto done;
    }
    for (int j = 0; j < nvar; j++)
    {
        cio_column *c = &dataset->cols[j];
        if (c->is_string)
        {
            c->strings = cio_realloc(NULL, total, sizeof(char *));
            c->lengths = cio_realloc(NULL, total, sizeof(size_t));
            c->arena = 1;
        }
        else
            c->numbers = cio_realloc(NULL, total, sizeof(double));
        if (c->is_string ? !c->strings || !c->lengths : !c->numbers)
        {
            result = 909;
            goto done;
        }
    }
    dataset->capacity = total;
    dataset->nobs = total;
    atomic_int failed = 0;
    ctools_cancel_team team = {0};
#pragma omp parallel num_threads(threads)
    {
        int *width = calloc((size_t)nvar, sizeof(int));
        cio_arena *arena = NULL;
        if (!width)
            atomic_store(&failed, 1);
#pragma omp for schedule(dynamic, 1) nowait
        for (size_t u = 0; u < units; u++)
        {
            if (!width || atomic_load(&failed) || ctools_cancel_requested())
                continue;
            const size_t last = (u + 1) * CIO_DBF_ROWS < n ? (u + 1) * CIO_DBF_ROWS : n;
            size_t obs = kept[u];
            for (size_t i = u * CIO_DBF_ROWS; i < last; i++)
            {
                const unsigned char *row = data + i * record;
                if (*row == '*')
                    continue;
                size_t offset = 1;
                for (int j = 0; j < nvar; j++)
                {
                    const unsigned char *f = fields + 32 * j;
                    cio_column *c = &dataset->cols[j];
                    size_t len;
                    const char *s = cio_dbf_trim(row + offset, f[16], &len);
                    offset += f[16];
                    if (c->is_string)
                    {
                        char *p = cio_arena_alloc(&arena, len + 1);
                        if (p)
                        {
                            memcpy(p, s, len);
                            p[len] = 0;
                        }
                        else
                            atomic_store(&failed, 1);
                        c->strings[obs] = p;
                        c->lengths[obs] = len;
                        if ((int)len > width[j])
                            width[j] = (int)len;
                    }
                    else
                        c->numbers[obs] = cio_dbf_field((char)f[11], s, len, point);
                }
                obs++;
            }
        }
#pragma omp critical(cio_dbf_merge)
        {
            for (int j = 0; width && j < nvar; j++)
                if (dataset->cols[j].is_string && width[j] > dataset->cols[j].width)
                    dataset->cols[j].width = width[j];
            cio_arena_join(dataset, arena);
        }
        free(width);
        ctools_cancel_wait(&team);
    }
    result = ctools_cancel_requested() ? 1 : atomic_load(&failed) ? 909 : 0;
done:
    free(kept);
    cio_map_close(&map);
    return result;
}

int cio_scan_dbf(cio_dataset *dataset, const char *path)
{
    FILE *fp = ctools_fopen(path, "rb");
    if (!fp)
        return 601;
    unsigned char h[32];
    int rc = 610;
    unsigned char *fields = NULL, *row = NULL;
    if (fread(h, 1, 32, fp) != 32 || (h[0] != 3 && h[0] != 4 && h[0] != 0x83 && h[0] != 0x8b))
        goto done;
    unsigned header = cio_dbf_u16(h + 8), record = cio_dbf_u16(h + 10);
    uint32_t n = cio_dbf_u32(h + 4);
    if (header < 33 || record < 1 || (header - 33) % 32 || n > INT_MAX)
        goto done;
    const char *datekeys[] = {"version", "year", "month", "day"};
    for (int j = 0; j < 4; j++)
    {
        char key[80];
        snprintf(key, sizeof(key), "__cio_dbf_%s", datekeys[j]);
        if ((rc = cio_save_number(key, h[j])))
            goto done;
    }
    rc = 610;
    dataset->nvar = (int)((header - 33) / 32);
    if (dataset->nvar > 255)
        goto done;
    dataset->cols = calloc((size_t)dataset->nvar, sizeof(cio_column));
    fields = malloc((size_t)dataset->nvar * 32);
    row = malloc(record);
    if ((!dataset->cols && dataset->nvar) || !fields || !row)
    {
        rc = 909;
        goto done;
    }
    if (fread(fields, 32, (size_t)dataset->nvar, fp) != (size_t)dataset->nvar || fgetc(fp) != 13)
        goto done;
    size_t offset = 1;
    for (int j = 0; j < dataset->nvar; j++)
    {
        unsigned char *f = fields + 32 * j;
        cio_column *c = &dataset->cols[j];
        memcpy(c->name, f, 11);
        c->name[11] = 0;
        cio_copy_text(c->label, sizeof(c->label), c->name);
        if (!strchr("CNFLD", f[11]) || !f[16] || offset + f[16] > record)
            goto done;
        c->is_string = f[11] == 'C';
        c->width = 1;
        if (c->is_string)
            cio_copy_text(c->format, sizeof(c->format), "%9s");
        else if (f[11] == 'D')
            cio_copy_text(c->format, sizeof(c->format), "%td");
        else
            snprintf(c->format, sizeof(c->format), "%%%u.%uf", f[16], f[17]);
        offset += f[16];
    }
    const struct lconv *locale = localeconv();
    const int point = locale && locale->decimal_point && !strcmp(locale->decimal_point, ".");
    int parallel = cio_dbf_records(dataset, path, fields, header, record, n, point);
    if (parallel > 0)
    {
        rc = parallel;
        goto done;
    }
    for (uint32_t i = 0; parallel < 0 && i < n; i++)
    {
        if ((i & 4095) == 0 && SF_poll())
        {
            rc = 1;
            goto done;
        }
        if (fread(row, 1, record, fp) != record)
            goto done;
        if (row[0] == '*')
            continue;
        if (row[0] != ' ')
            goto done;
        rc = cio_reserve_rows(dataset, dataset->nobs + 1);
        if (rc)
            goto done;
        rc = 610;
        size_t obs = dataset->nobs++;
        offset = 1;
        for (int j = 0; j < dataset->nvar; j++)
        {
            unsigned char *f = fields + 32 * j;
            cio_column *c = &dataset->cols[j];
            char value[256];
            memcpy(value, row + offset, f[16]);
            value[f[16]] = 0;
            offset += f[16];
            char *s = value;
            while (*s == ' ')
                s++;
            size_t len = strlen(s);
            while (len && s[len - 1] == ' ')
                s[--len] = 0;
            if (c->is_string)
            {
                c->strings[obs] = strdup(s);
                if (!c->strings[obs])
                {
                    rc = 909;
                    goto done;
                }
                if ((int)len > c->width)
                    c->width = (int)len;
            }
            else
                c->numbers[obs] = cio_dbf_field((char)f[11], s, len, point);
        }
    }
    if (dataset->nobs < n)
    {
        char note[100];
        const unsigned long skipped = (unsigned long)(n - dataset->nobs);
        snprintf(note, sizeof(note), "note: %lu record%s marked as deleted skipped\n", skipped,
                 skipped == 1 ? "" : "s");
        SF_display(note);
    }
    for (int j = 0; j < dataset->nvar; j++)
        if (dataset->cols[j].is_string)
            snprintf(dataset->cols[j].format, sizeof(dataset->cols[j].format), "%%%ds",
                     dataset->cols[j].width > 9 ? dataset->cols[j].width : 9);
    rc = 0;
done:
    free(fields);
    free(row);
    fclose(fp);
    return rc;
}

/* Exact replacements for printf's "%.*f" and "%.*e" of a finite double:
 * MinGW's take a lock, which stalls a parallel writer. |x| is split into an
 * integer part and a binary fraction, and decimal digits come from integer
 * arithmetic, rounded half to even as printf rounds. Outside 2^-72 <= |x| <
 * 2^63 they leave the work to snprintf. */
typedef struct
{
    uint64_t whole;
    __uint128_t part; /* the fraction is part / 2^bits */
    int bits;
} cio_binary;

static int cio_split(double x, cio_binary *b)
{
    uint64_t u;
    memcpy(&u, &x, 8);
    const int exponent = (int)((u >> 52) & 0x7ff);
    const uint64_t mantissa = (u & UINT64_C(0xfffffffffffff)) | (exponent ? UINT64_C(1) << 52 : 0);
    const int scale = (exponent ? exponent : 1) - 1075;
    if (!mantissa)
    {
        b->whole = 0;
        b->part = 0;
        b->bits = 0;
        return 1;
    }
    if (!exponent || scale > 10 || scale < -124)
        return 0;
    if (scale >= 0)
    {
        b->whole = mantissa << scale;
        b->part = 0;
        b->bits = 0;
        return 1;
    }
    b->bits = -scale;
    b->whole = b->bits < 64 ? mantissa >> b->bits : 0;
    b->part = b->bits < 64 ? mantissa & ((UINT64_C(1) << b->bits) - 1) : mantissa;
    return 1;
}

/* The fraction's next decimal digit */
static inline int cio_next_digit(cio_binary *b)
{
    if (!b->bits)
        return 0;
    b->part *= 10;
    const int digit = (int)(b->part >> b->bits);
    b->part &= ((__uint128_t)1 << b->bits) - 1;
    return digit;
}

/* Adds one to the digits d[0..n); 1 when they were all nines (now zeros) */
static int cio_increment(char *d, int n)
{
    for (int i = n - 1; i >= 0; i--)
    {
        if (d[i] != '9')
        {
            d[i]++;
            return 0;
        }
        d[i] = '0';
    }
    return 1;
}

static void cio_print_f(double x, int precision, char *out, size_t cap)
{
    cio_binary b;
    char text[96];
    if (precision < 0 || precision > 40 || cap < 70 || !cio_split(x, &b))
    {
        snprintf(out, cap, "%.*f", precision, x);
        return;
    }
    char digits[72];
    char whole[24];
    int n = 0;
    uint64_t w = b.whole;
    do
        whole[n++] = (char)('0' + w % 10);
    while (w /= 10);
    for (int i = 0; i < n; i++)
        digits[i] = whole[n - 1 - i];
    for (int i = 0; i < precision; i++)
        digits[n + i] = (char)('0' + cio_next_digit(&b));
    int total = n + precision;
    const int next = cio_next_digit(&b);
    if (next > 5 || (next == 5 && (b.part || ((digits[total - 1] - '0') & 1))))
        if (cio_increment(digits, total))
        {
            memmove(digits + 1, digits, (size_t)total);
            digits[0] = '1';
            n++;
            total++;
        }
    char *p = text;
    if (signbit(x))
        *p++ = '-';
    memcpy(p, digits, (size_t)n);
    p += n;
    if (precision)
    {
        *p++ = '.';
        memcpy(p, digits + n, (size_t)precision);
        p += precision;
    }
    *p = 0;
    memcpy(out, text, (size_t)(p - text) + 1);
}

static void cio_print_e(double x, int precision, char *out, size_t cap)
{
    cio_binary b;
    if (precision < 0 || precision > 40 || cap < 70 || x == 0 || !cio_split(x, &b))
    {
        snprintf(out, cap, "%.*e", precision, x);
        return;
    }
    /* precision + 1 significant digits, the next one, and whether more follow */
    const int want = precision + 1;
    char digits[48], whole[24];
    int count = 0, n = 0, exponent, next = 0, more = 0;
    uint64_t w = b.whole;
    while (w)
    {
        whole[n++] = (char)('0' + w % 10);
        w /= 10;
    }
    if (n)
    {
        exponent = n - 1;
        while (count < want && n)
            digits[count++] = whole[--n];
        if (n)
        {
            next = whole[--n] - '0';
            while (n)
                more |= whole[--n] != '0';
            more |= b.part != 0;
        }
        else
        {
            while (count < want)
                digits[count++] = (char)('0' + cio_next_digit(&b));
            next = cio_next_digit(&b);
            more = b.part != 0;
        }
    }
    else
    {
        exponent = -1;
        int digit;
        while (!(digit = cio_next_digit(&b)))
            exponent--;
        digits[count++] = (char)('0' + digit);
        while (count < want)
            digits[count++] = (char)('0' + cio_next_digit(&b));
        next = cio_next_digit(&b);
        more = b.part != 0;
    }
    if (next > 5 || (next == 5 && (more || ((digits[want - 1] - '0') & 1))))
        if (cio_increment(digits, want))
        {
            digits[0] = '1';
            exponent++;
        }
    char text[96], *p = text;
    if (signbit(x))
        *p++ = '-';
    *p++ = digits[0];
    if (precision)
    {
        *p++ = '.';
        memcpy(p, digits + 1, (size_t)precision);
        p += precision;
    }
    *p++ = 'e';
    *p++ = exponent < 0 ? '-' : '+';
    int a = exponent < 0 ? -exponent : exponent;
    if (a >= 100)
        *p++ = (char)('0' + a / 100);
    *p++ = (char)('0' + a / 10 % 10);
    *p++ = (char)('0' + a % 10);
    *p = 0;
    memcpy(out, text, (size_t)(p - text) + 1);
}

void cio_dbf_number(double x, int width, char *out, size_t cap)
{
    if (x == 0)
    {
        cio_copy_text(out, cap, "0");
        return;
    }
    int digits = width - 2;
    char text[96];
    cio_print_e(x, digits - 1, text, sizeof(text));
    int exponent = atoi(strchr(text, 'e') + 1),
        mantissa = width - (exponent <= -100 || exponent >= 100 ? 8 : 7);
    if (exponent >= digits || (exponent < 0 && digits + exponent < mantissa))
    {
        cio_print_e(x, mantissa, out, cap);
        return;
    }
    cio_print_f(x, exponent >= 0 ? digits - 1 - exponent : digits, out, cap);
    size_t n = strlen(out);
    if (strchr(out, '.'))
    {
        while (out[n - 1] == '0')
            out[--n] = 0;
        if (out[n - 1] == '.')
            out[--n] = 0;
    }
    if (out[0] == '0' && out[1] == '.')
        memmove(out, out + 1, n);
    else if (out[0] == '-' && out[1] == '0' && out[2] == '.')
        memmove(out + 1, out + 2, n - 1);
}

/* What encoding a record needs, so that no thread reads Stata's macros */
typedef struct
{
    int k;
    const unsigned char *fields;
    const int *kinds, *isstr, *fmtvar;
    int datafmt;
    size_t record;
} cio_dbf_writer;

/* The record of observation i, or the code the export fails with */
static int cio_dbf_row(const cio_dbf_writer *w, int i, unsigned char *row)
{
    memset(row, ' ', w->record);
    size_t offset = 1;
    for (int j = 0; j < w->k; j++)
    {
        char value[2046];
        value[0] = 0;
        const unsigned char *f = w->fields + 32 * j;
        int rc;
        if (w->isstr[j])
        {
            if ((rc = SF_sdata(j + 1, i, value)))
                return rc;
        }
        else
        {
            double x;
            if ((rc = (_stata_)->safevdata(j + 1, i, &x)))
                return rc;
            if (SF_is_missing(x))
            {
                if (w->kinds[j] != 1)
                {
                    uint64_t bits, base;
                    double mv = SV_missval;
                    memcpy(&bits, &x, 8);
                    memcpy(&base, &mv, 8);
                    int code = (int)((bits - base) >> 40);
                    value[0] = '.';
                    value[1] = code ? (char)('a' + code - 1) : 0;
                    value[2] = 0;
                }
            }
            else if (w->kinds[j] == 1)
            {
                int year;
                unsigned month, day;
                /* %td shows the floor of a fractional day. The 8-byte D
                   field holds only 0000-01-01 .. 9999-12-31, so other
                   values fail before the int conversion. */
                double days = floor(x);
                if (!(days >= -715875.0 && days <= 2936549.0))
                    return 108;
                cio_days_civil((int)days, &year, &month, &day);
                if (year >= 0 && year <= 9999)
                {
                    unsigned date = (unsigned)year * 10000 + month * 100 + day;
                    for (int d = 7; d >= 0; d--, date /= 10)
                        value[d] = (char)('0' + date % 10);
                    value[8] = 0;
                }
                else
                    snprintf(value, sizeof(value), "%04d%02u%02u", year, month, day);
            }
            else if (w->kinds[j] >= 2)
                cio_print_f(x, 0, value, sizeof(value));
            else if (w->datafmt)
            {
                if (!w->fmtvar[j])
                    return 198;
                if ((rc = SF_sdata(w->fmtvar[j], i, value)))
                    return rc;
            }
            else
                cio_dbf_number(x, f[16], value, sizeof(value));
        }
        size_t len = strlen(value);
        if (len > f[16])
            return 108;
        memcpy(row + offset, value, len);
        offset += f[16];
    }
    return 0;
}

/* Encodes the records in chunks side by side and writes them in order, so
 * that the first observation to fail is the one reported */
static int cio_dbf_rows(const cio_dbf_writer *w, const cio_rows *rows, FILE *fp)
{
    if (!rows->n)
        return 0;
    const size_t per = w->record < (1 << 18) ? (1 << 18) / w->record : 1;
    const size_t chunks = (rows->n + per - 1) / per;
    const int threads = cio_threads(chunks);
    int result = 0;
    atomic_int stop = 0;
#pragma omp parallel num_threads(threads) if (threads > 1)
    {
        unsigned char *buffer = malloc(per * w->record);
#pragma omp for ordered schedule(static, 1)
        for (size_t c = 0; c < chunks; c++)
        {
            const size_t first = c * per;
            const size_t count = first + per < rows->n ? per : rows->n - first;
            int failed = buffer ? 0 : 909;
            if (!failed && !atomic_load(&stop))
            {
                if (ctools_cancel_requested())
                    failed = 1;
                for (size_t r = 0; !failed && r < count; r++)
                    failed = cio_dbf_row(w, cio_row(rows, first + r), buffer + r * w->record);
            }
#pragma omp ordered
            {
                if (!atomic_load(&stop))
                {
                    if (!failed && fwrite(buffer, w->record, count, fp) != count)
                        failed = 603;
                    if (failed)
                    {
                        result = failed;
                        atomic_store(&stop, 1);
                    }
                }
            }
        }
        free(buffer);
    }
    return result;
}

/* Native's integer fields truncate the most negative values: byte -100..-127
 * to "-10", int -10000..-32767 to "-1000", long up from -1000000000 to
 * "-100000000". Widen a field only when such values are exported (by one
 * column: byte 4, int 6, long 11). */
static int cio_dbf_widen(const cio_rows *rows, unsigned char *fields, const int *kinds, int k,
                         size_t *record)
{
    for (int j = 0; j < k; j++)
    {
        if (kinds[j] < 2)
            continue;
        const unsigned width = fields[32 * j + 16];
        double bound = 1;
        for (unsigned d = 1; d < width; d++)
            bound *= 10;
        int widest = (int)width, error = 0;
        const int threads = cio_threads(rows->n / 4096 + 1);
#pragma omp parallel for num_threads(threads) if (threads > 1) reduction(max : widest, error)
        for (size_t r = 0; r < rows->n; r++)
        {
            double x;
            int rc = (_stata_)->safevdata(j + 1, cio_row(rows, r), &x);
            if (rc)
                error = rc > error ? rc : error;
            else if (!SF_is_missing(x) && x <= -bound)
            {
                char text[96];
                cio_print_f(x, 0, text, sizeof(text));
                int need = (int)strlen(text);
                if (need > widest && need < 255)
                    widest = need;
            }
        }
        if (error)
            return error;
        if (widest > (int)width)
        {
            fields[32 * j + 16] = (unsigned char)widest;
            *record += (size_t)widest - width;
        }
    }
    return 0;
}

/* Stata applies this limit to selected records, before opening the file. */
static int cio_dbf_row_limit(size_t count)
{
    return count > 1000000000 ? 901 : 0;
}

int cio_export_dbf(const char *selection)
{
    char path[4096], replace[8], version[12], datafmt[8];
    cio_local_text("__cio_filename", path, sizeof(path));
    cio_local_text("__cio_replace", replace, sizeof(replace));
    cio_local_text("__cio_version", version, sizeof(version));
    cio_local_text("__cio_datafmt", datafmt, sizeof(datafmt));
    char count[40];
    cio_local_text("__cio_nvar", count, sizeof(count));
    int k = atoi(count), nplugin = cio_export_nvar(selection), rc = 0;
    size_t record = 1;
    if (k < 1)
        return 102;
    if (k > 255)
        return 103;
    unsigned char *fields = calloc((size_t)k, 32);
    /* Field kinds: 0 general number, 1 date, 2 int/long, 3 byte. */
    int *kinds = calloc((size_t)k, sizeof(int)), isstr[255], fmtvar[255] = {0};
    ctools_output output;
    memset(&output, 0, sizeof(output));
    FILE *fp = NULL;
    cio_rows rows;
    memset(&rows, 0, sizeof(rows));
    if (!fields || !kinds)
    {
        rc = 909;
        goto done;
    }
    for (int j = 0; j < k; j++)
    {
        char name[301], type[32], format[257];
        unsigned char *f = fields + 32 * j;
        cio_export_meta(j + 1, "name", name, sizeof(name));
        cio_export_meta(j + 1, "type", type, sizeof(type));
        cio_export_meta(j + 1, "format", format, sizeof(format));
        if (strlen(name) > 10)
        {
            rc = 693;
            goto done;
        }
        memcpy(f, name, strlen(name));
        int width, decimal = 0;
        if (SF_var_is_string(j + 1))
        {
            width = atoi(type + 3);
            f[11] = 'C';
            if (SF_var_is_strl(j + 1))
            {
                rc = 693;
                goto done;
            }
            if (width > 254)
            {
                rc = 108;
                goto done;
            }
        }
        else if (!strncmp(format, "%td", 3))
        {
            width = 8;
            f[11] = 'D';
            kinds[j] = 1;
        }
        else if (!strncmp(format, "%t", 2))
        {
            rc = 120;
            goto done;
        }
        else
        {
            f[11] = 'N';
            kinds[j] = !strcmp(type, "byte")                           ? 3
                       : !strcmp(type, "int") || !strcmp(type, "long") ? 2
                                                                       : 0;
            /* Native widths: byte 3, int 5, long 10, float/double 20 columns */
            width = kinds[j] == 3 ? 3 : !strcmp(type, "int") ? 5 : !strcmp(type, "long") ? 10 : 20;
            if (!strcmp(datafmt, "1"))
            {
                kinds[j] = 0;
                sscanf(format, "%%%d.%d", &width, &decimal);
                if (width < 1 || width > 254 || decimal > width)
                {
                    rc = 120;
                    goto done;
                }
            }
        }
        f[16] = (unsigned char)width;
        f[17] = (unsigned char)decimal;
        record += (size_t)width;
    }
    if ((rc = cio_export_rows(&rows, selection)))
        goto done;
    if ((rc = cio_dbf_row_limit(rows.n)))
    {
        ctools_error("cexport", "dBase accepts at most 1,000,000,000 observations");
        goto done;
    }
    if ((rc = cio_dbf_widen(&rows, fields, kinds, k, &record)))
        goto done;
    /* The ado applies native's 4000-byte c(width) limit; the record itself
     * is bounded only by its 16-bit header field. */
    if (record > 65535)
    {
        ctools_error("cexport", "dBase record of %zu bytes exceeds 65535", record);
        rc = 902;
        goto done;
    }
    for (int j = 0; j < k; j++)
    {
        isstr[j] = SF_var_is_string(j + 1) != 0;
        if (!strcmp(datafmt, "1") && !isstr[j])
        {
            char index[40];
            cio_export_meta(j + 1, "fmtvar", index, sizeof(index));
            int var = atoi(index);
            fmtvar[j] = var < k + 1 || var > nplugin ? 0 : var;
        }
    }
    rc = ctools_output_prepare(&output, path, !strcmp(replace, "1"));
    if (rc)
        goto done;
    fp = ctools_fopen(output.temporary, "wb");
    if (!fp)
    {
        rc = 603;
        goto done;
    }
    unsigned char header[32] = {0};
    header[0] = !strcmp(version, "IV") ? 4 : 3;
    time_t now = time(NULL);
    struct tm *date = localtime(&now);
    if (date)
    {
        header[1] = (unsigned char)date->tm_year;
        header[2] = (unsigned char)(date->tm_mon + 1);
        header[3] = (unsigned char)date->tm_mday;
    }
    char orig[8];
    cio_local_text("__cio_origdbfdate", orig, sizeof(orig));
    if (!strcmp(orig, "1"))
    {
        const char *keys[] = {"year", "month", "day"};
        for (int j = 0; j < 3; j++)
        {
            char key[80], value[40];
            snprintf(key, sizeof(key), "__cio_dbf_%s", keys[j]);
            cio_local_text(key, value, sizeof(value));
            if (*value)
                header[j + 1] = (unsigned char)atoi(value);
        }
    }
    cio_dbf_p32(header + 4, (uint32_t)rows.n);
    cio_dbf_p16(header + 8, 33 + (unsigned)k * 32);
    cio_dbf_p16(header + 10, (unsigned)record);
    if (fwrite(header, 1, 32, fp) != 32 || fwrite(fields, 32, (size_t)k, fp) != (size_t)k ||
        fputc(13, fp) == EOF)
    {
        rc = 603;
        goto done;
    }
    cio_dbf_writer writer = {k, fields, kinds, isstr, fmtvar, !strcmp(datafmt, "1"), record};
    if ((rc = cio_dbf_rows(&writer, &rows, fp)))
        goto done;
    if (fputc(26, fp) == EOF)
    {
        rc = 603;
        goto done;
    }
    if ((rc = cio_local_number("__cio_N", rows.n)))
        goto done;
    if (fclose(fp))
    {
        fp = NULL;
        rc = 603;
        goto done;
    }
    fp = NULL;
    rc = ctools_output_commit(&output);
done:
    if (fp)
        fclose(fp);
    ctools_output_cleanup(&output);
    free(fields);
    free(kinds);
    cio_rows_free(&rows);
    return rc;
}
