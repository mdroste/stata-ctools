/* Frozen generic parser for differential structural-scan tests. */
static int cimport_reference_row(const char *start, const char *end, char delim, char quote,
                           CImportFieldRef *fields, int max_fields, const char *file_base,
                           CImportBindQuotesMode bindquotes,
                           const char **next_row_out, bool *had_unmatched_quote)
{
    int field_count = 0;
    const char *ptr = start;
    const char *field_start = start;
    bool in_quotes = false;
    bool current_field_has_quote = false;

    while (ptr < end && field_count < max_fields) {
        if (!in_quotes) {
            const char *found = cimport_find_delim_or_newline_simd(ptr, end, delim);

            if (found < end) {
                char c = *found;

                if (c == '"' && bindquotes == CIMPORT_BINDQUOTES_NOBIND) {
                    current_field_has_quote = true;
                    ptr = found + 1;
                    continue;
                }
                if (c == '"') {
                    in_quotes = true;
                    current_field_has_quote = true;
                    ptr = found + 1;
                    continue;
                }

                if ((size_t)(found - field_start) > CIMPORT_FIELD_MAX_LENGTH)
                    return CIMPORT_FIELD_TOO_LONG;
                fields[field_count].offset = (uint64_t)(field_start - file_base);
                fields[field_count].length = (uint32_t)(found - field_start)
                    | (current_field_has_quote ? CIMPORT_FIELD_QUOTED_FLAG : 0);
                field_count++;
                current_field_has_quote = false;

                if (c == '\n') {
                    /* Row complete — newline found outside quotes */
                    if (next_row_out) *next_row_out = found + 1;
                    if (had_unmatched_quote) *had_unmatched_quote = false;
                    return field_count;
                }

                field_start = found + 1;
                ptr = field_start;
                continue;
            }
            ptr = end;
        } else {
            /* Inside quotes only a quote matters, and a line end unless
             * binding is strict: skip to the next one. */
            if (bindquotes == CIMPORT_BINDQUOTES_STRICT) {
                const char *q = memchr(ptr, quote, (size_t)(end - ptr));
                ptr = q ? q : end;
            } else {
                ptr = cimport_find_quote_or_newline(ptr, end, quote);
            }
            if (ptr >= end) continue;
            char c = *ptr;
            if (c == '\n' && bindquotes != CIMPORT_BINDQUOTES_STRICT) {
                /* LOOSE mode: newline always terminates row, even inside quotes.
                 * Record current field up to the newline. */
                if ((size_t)(ptr - field_start) > CIMPORT_FIELD_MAX_LENGTH)
                    return CIMPORT_FIELD_TOO_LONG;
                fields[field_count].offset = (uint64_t)(field_start - file_base);
                fields[field_count].length = (uint32_t)(ptr - field_start)
                    | (current_field_has_quote ? CIMPORT_FIELD_QUOTED_FLAG : 0);
                field_count++;
                if (next_row_out) *next_row_out = ptr + 1;
                if (had_unmatched_quote) *had_unmatched_quote = true;
                return field_count;
            }
            if (c == quote) {
                if (ptr + 1 < end && *(ptr + 1) == quote) {
                    ptr += 2;
                    continue;
                }
                in_quotes = false;
            }
            ptr++;
        }
    }

    /* Trailing field: reached end of buffer or max_fields. After a delimiter
     * (field_count > 0) the last field is present even when empty, as with a
     * line end and as natively: a last line "," has two fields, not one. */
    if ((field_start < end || field_count > 0) && field_count < max_fields) {
        const char *field_end = end;
        /* A strict quote still open at the end of the file keeps its line
         * ends, as native does. */
        while (!(in_quotes && bindquotes == CIMPORT_BINDQUOTES_STRICT) &&
               field_end > field_start && (field_end[-1] == '\r' || field_end[-1] == '\n')) {
            field_end--;
        }
        if (field_end > field_start || field_count > 0) {
            if ((size_t)(field_end - field_start) > CIMPORT_FIELD_MAX_LENGTH)
                return CIMPORT_FIELD_TOO_LONG;
            fields[field_count].offset = (uint64_t)(field_start - file_base);
            fields[field_count].length = (uint32_t)(field_end - field_start)
                | (current_field_has_quote ? CIMPORT_FIELD_QUOTED_FLAG : 0);
            field_count++;
        }
    }

    /* Set fused-mode outputs */
    if (next_row_out) {
        if (field_count >= max_fields && ptr < end) {
            /* Stopped due to max_fields (outside quotes): skip the rest of
             * the row. Strict mode keeps quoted newlines inside the row, as
             * the chunk-boundary search assumes. */
            if (bindquotes == CIMPORT_BINDQUOTES_STRICT) {
                *next_row_out = cimport_find_next_row_strict_from(ptr, end, quote, false);
            } else {
                while (ptr < end && *ptr != '\n') ptr++;
                *next_row_out = (ptr < end) ? ptr + 1 : end;
            }
        } else {
            *next_row_out = end;
        }
    }
    if (had_unmatched_quote) *had_unmatched_quote = in_quotes;

    return field_count;
}
