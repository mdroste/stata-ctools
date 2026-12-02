/* Frozen scalar validator for SIMD differential checks. */
static void *cimport_reference_byte_scan(void *arg) {
    CImportByteScan *scan = arg;
    const char *end = scan->start + scan->size;
    /* One pass while the bytes are ASCII: NUL and a CR not followed by LF are
     * noted on the way, eight bytes a word. The rest of the segment, from
     * the first byte above 0x7f, takes the three scans below (an ASCII
     * prefix adds nothing to the UTF-8 check). */
    const char *p = scan->start;
    bool nul = false, lone_cr = false;
    while ((size_t)(end - p) >= 32) {
        uint64_t w[4];
        memcpy(w, p, 32);
        if ((w[0] | w[1] | w[2] | w[3]) & UINT64_C(0x8080808080808080)) break;
        for (int k = 0; k < 4; k++) {
            if (CIMPORT_HAS_ZERO(w[k])) nul = true;
            if (!lone_cr && CIMPORT_HAS_ZERO(w[k] ^ UINT64_C(0x0d0d0d0d0d0d0d0d))) {
                for (const char *cr = p + 8 * k; cr < p + 8 * k + 8; cr++)
                    if (*cr == '\r' && (cr + 1 == scan->limit || cr[1] != '\n')) { lone_cr = true; break; }
            }
        }
        p += 32;
    }
    size_t rest = (size_t)(end - p);
    /* A segment starts invalid only after four continuation bytes. */
    if (scan->valid) scan->valid = cimport_scan_utf8(p, rest, &scan->high);
    else scan->high = true;
    scan->nul = nul || (rest && memchr(p, 0, rest) != NULL);
    scan->lone_cr = lone_cr;
    for (const char *cr = p; !scan->lone_cr && cr < end && (cr = memchr(cr, '\r', (size_t)(end - cr))); cr++)
        if (cr + 1 == scan->limit || cr[1] != '\n') { scan->lone_cr = true; break; }
    return NULL;
}
