/* The dispatcher's copy of the command string: a call that writes back what an
 * earlier call holds needs no allocation, and a failed copy keeps the state.
 * test_host.py puts ctools_plugin.c, with this one-command table, in place of
 * the marker line. */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "stplugin.h"
static int fail_alloc, handled, cleaned;
static char seen[64];
static const char *args_local;
static ST_retcode test_handler(const char *args)
{
    handled++;
    snprintf(seen, sizeof(seen), "%s", args);
    return 0;
}
static void test_cleanup(void) { cleaned++; }
static void *test_malloc(size_t bytes) { return fail_alloc ? NULL : malloc(bytes); }
static char *test_strdup(const char *text) { return fail_alloc ? NULL : strdup(text); }
/* DISPATCHER */

static ST_plugin host;
static ST_int host_text(char *text) { (void)text; return 0; }
static ST_int host_macro(char *name, char *value, ST_int length)
{
    if (length > 0) value[0] = '\0';
    if (!strcmp(name, "___ctools_args") && args_local) snprintf(value, (size_t)length, "%s", args_local);
    return 0;
}

static int call(const char *command)
{
    char *argv[] = {(char *)command};
    return stata_call(1, argv);
}

int main(void)
{
    ST_int stop = 0;
    host.spouterr = host_text;
    host.spoutsml = host_text;
    host.macuse = host_macro;
    host.stopflag = &stop;
    _stata_ = &host;

    static char longer[6000];
    memset(longer, 'x', sizeof(longer) - 1);
    memcpy(longer, "csort put ", 10);

    assert(call("csort hold 1") == 0 && handled == 1 && cleaned == 0);
    fail_alloc = 1;
    /* a long command string needs the heap: refused, and the state is kept */
    assert(call(longer) == 920 && handled == 1 && cleaned == 0);
    /* a short one does not: it reaches the handler */
    assert(call("csort put") == 0 && handled == 2 && !strcmp(seen, "put"));
    assert(cleaned == 1);
    fail_alloc = 0;
    assert(call("csort hold 1") == 0 && call(longer) == 0 && handled == 4);

    /* argslocal: the arguments come from local __ctools_args, of any length */
    static char list[9000];
    memset(list, '7', sizeof(list) - 1);
    memcpy(list, "threads(1) 1 2 ", 15);
    args_local = list;
    assert(call("csort argslocal") == 0 && !strncmp(seen, "1 2 777", 7));
    args_local = NULL;
    handled = 0;
    assert(call("csort argslocal") == 920 && handled == 0);
    puts("PASS dispatch");
    return 0;
}
