#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#include "ctools_transport_internal.h"

static ST_plugin host;
ST_plugin *_stata_ = &host;
static int checked, unchecked;
static double saved;
static ST_retcode safe_store(ST_int var, ST_int obs, ST_double value)
{
    assert(var == 2 && obs == 7);
    checked++;
    saved = value;
    return 0;
}
static ST_retcode raw_store(ST_int var, ST_int obs, ST_double value)
{
    (void)var; (void)obs; (void)value;
    unchecked++;
    return 0;
}
int main(void)
{
    host.safestore = safe_store;
    host.store = raw_store;
    host.missval = 0x1.0p1023;
    assert(!SF_vstore(2, 7, 42.25));
    assert(checked == 1 && unchecked == 0 && saved == 42.25);
    ST_IIID store = IO_VSTORE_FN;
    const double input[] = {NAN, INFINITY, -INFINITY, -0.0, 42.25,
                            0x1.0p1023, 0x1.001p1023};
    for (size_t i = 0; i < sizeof(input)/sizeof(input[0]); i++) {
        assert(!store(2, 7, input[i]));
        if (!isfinite(input[i])) assert(saved == host.missval);
        else assert(!memcmp(&saved, &input[i], sizeof(saved)));
    }
    assert(unchecked == 0);
    return 0;
}
