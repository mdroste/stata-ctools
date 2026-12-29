/* ctools-test: own-includes */
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "stplugin.h"

static ST_plugin mock;
ST_plugin *_stata_ = &mock;
static ST_boolean missing(double x) { return x >= mock.missval; }
#include "cexport/cexport_format.c"
#include "cimport/cimport_parse.c"

static void test_digits(void)
{
    for (int pos = 0; pos < 8; pos++) {
        for (int byte = 0; byte <= 255; byte++) {
            char s[] = "98765432";
            s[pos] = (char)byte;
            uint32_t digits;
            bool valid = cimport_digits8(cimport_load8(s), &digits);
            assert(valid == (byte >= '0' && byte <= '9'));
            if (valid) assert(digits == strtoul(s, NULL, 10));
        }
    }
    for (int n = 1; n <= 20; n++) {
        for (int point = 0; point < n; point++) {
            const char *digits = "98765432101234567890";
            char s[64];
            int len = snprintf(s, sizeof(s), "-%.*s.%.*s", point, digits, n - point, digits + point);
            for (int exp = 0; exp < 2; exp++) {
                if (exp) len += snprintf(s + len, sizeof(s) - len, "e-12\r");
                double actual;
                bool ok = cimport_parse_plain_decimal(s, len, &actual);
                assert(ok == (n <= 19));
                if (ok) assert(actual == strtod(s, NULL));
            }
        }
    }
}

static void test_formats(void)
{
    char format[32], cell[CEXPORT_NUMBER_RESERVE];
    for (int k = -5; k <= 18; k++) {
        double low = cexport_pow10d[k + 5], high = cexport_pow10d[k + 6];
        assert(cexport_decimal_exponent(low) == k);
        assert(cexport_decimal_exponent(nextafter(high, 0)) == k);
    }
    for (uint32_t n = 0; n < 100000000; n += 7187) {
        snprintf(format, sizeof(format), "%08u", (unsigned)n);
        cexport_eight_digits(n, cell);
        assert(!memcmp(cell, format, 8));
    }
    for (int d = 0; d <= 16; d++) {
        for (int width = 1; width <= 32; width++) {
            snprintf(format, sizeof(format), "%%0%d.%df", width, d);
            cexport_numfmt *f = cexport_numfmt_compile(format);
            assert(f);
            for (int k = -6; k <= 17; k++) {
                double x = pow(10.0, k);
                double values[] = {0, nextafter(x, 0), x, nextafter(x, INFINITY),
                                   x - 0.5 * pow(10.0, -d), x - 1, mock.missval};
                for (size_t i = 0; i < sizeof(values) / sizeof(*values); i++) {
                    for (int sign = -1; sign <= 1; sign += 2) {
                        double v = sign * values[i];
                        assert(cexport_numfmt_fits(f, v) == (cexport_numfmt_render(f, v, cell) >= 0));
                    }
                }
            }
            free(f);
        }
    }
}

int main(void)
{
    mock.missval = 0x1p1023;
    mock.ismissing = missing;
    test_digits();
    test_formats();
    return 0;
}
