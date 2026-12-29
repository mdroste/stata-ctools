/* Normalize native delimiter sets/literal strings into one unused byte, after
   encoding conversion. Quoted contents remain byte exact; the parallel parser
   and column caches can then use their existing single-byte fast path. */
static int cimport_normalize_delimiters(CImportContext *ctx) {
  char delimiters[4096] = "", collapse_text[8] = "", literal_text[8] = "";
  SF_macro_use("___cimport_delimiters", delimiters, sizeof(delimiters) - 1);
  SF_macro_use("___cimport_collapse", collapse_text, sizeof(collapse_text) - 1);
  SF_macro_use("___cimport_asstring", literal_text, sizeof(literal_text) - 1);
  int collapse = !strcmp(collapse_text, "1"),
      literal = !strcmp(literal_text, "1");
  size_t width = strlen(delimiters);
  if (!width || (width == 1 && !collapse))
    return 0;
  unsigned char used[256] = {0};
  for (size_t i = 0; i < ctx->file_size; i++)
    used[(unsigned char)ctx->file_data[i]] = 1;
  unsigned char separator = 1;
  while (separator < 32 && (used[separator] || separator == '\r' ||
                            separator == '\n' || separator == '\t'))
    separator++;
  if (separator == 32) {
    if (used[127])
      return 198;
    separator = 127;
  }
  char *output = malloc(ctx->file_size + 1);
  if (!output)
    return 920;
  size_t out = 0;
  int quoted = 0, previous = 0;
  for (size_t i = 0; i < ctx->file_size;) {
    char ch = ctx->file_data[i];
    if (ch == '"' && ctx->bindquotes != CIMPORT_BINDQUOTES_NOBIND) {
      if (quoted && i + 1 < ctx->file_size && ctx->file_data[i + 1] == '"') {
        output[out++] = ch;
        output[out++] = ch;
        i += 2;
        previous = 0;
        continue;
      }
      quoted = !quoted;
    }
    if (ch == '\n' && ctx->bindquotes != CIMPORT_BINDQUOTES_STRICT)
      quoted = 0;
    size_t match = 0;
    if (!quoted && ch != '\n' && ch != '\r') {
      if (literal) {
        if (width <= ctx->file_size - i &&
            !memcmp(ctx->file_data + i, delimiters, width))
          match = width;
      } else {
        for (size_t d = 0; d < width;) {
          unsigned char first = (unsigned char)delimiters[d];
          size_t chars = first < 0x80   ? 1
                         : first < 0xe0 ? 2
                         : first < 0xf0 ? 3
                                        : 4;
          if (chars > width - d)
            chars = 1;
          if (chars <= ctx->file_size - i &&
              !memcmp(ctx->file_data + i, delimiters + d, chars)) {
            match = chars;
            break;
          }
          d += chars;
        }
      }
    }
    if (match) {
      if (!collapse || !previous)
        output[out++] = (char)separator;
      i += match;
      previous = 1;
    } else {
      output[out++] = ch;
      i++;
      previous = 0;
    }
  }
  output[out] = 0;
  free(ctx->converted_data);
  ctx->converted_data = output;
  ctx->converted_size = out;
  ctx->file_data = output;
  ctx->file_size = out;
  ctx->delimiter = (char)separator;
  return 0;
}

/* Native ends a line at a lone CR as at LF. Rewrite each CR that is not
   followed by LF to LF, keeping every byte offset, so the row parser, chunk
   boundaries and rowrange() line counts see native lines. Under
   bindquotes(strict) a CR inside quotes stays part of the field and
   quoted_cr tells the line counts to look for it. */
static int cimport_normalize_line_endings(CImportContext *ctx) {
  const char *data = ctx->file_data;
  size_t n = ctx->file_size, i = 0;
  for (const char *cr; (cr = memchr(data + i, '\r', n - i)); i = (size_t)(cr - data) + 1)
    if ((size_t)(cr - data) + 1 == n || cr[1] != '\n')
      break;
  if (i >= n || !memchr(data + i, '\r', n - i))
    return 0;
  char *out = ctx->converted_data;
  if (out != data) {
    out = n < SIZE_MAX ? malloc(n + 1) : NULL;
    if (!out)
      return 920;
    memcpy(out, data, n);
    out[n] = 0;
    free(ctx->converted_data);
  }
  int strict = ctx->bindquotes == CIMPORT_BINDQUOTES_STRICT, quoted = 0;
  for (size_t j = 0; j < n; j++) {
    char ch = out[j];
    if (strict && ch == '"') {
      if (quoted && j + 1 < n && out[j + 1] == '"')
        j++;
      else
        quoted = !quoted;
    } else if (ch == '\r' && (j + 1 == n || out[j + 1] != '\n')) {
      if (quoted)
        ctx->quoted_cr = true;
      else
        out[j] = '\n';
    }
  }
  ctx->file_data = ctx->converted_data = out;
  ctx->converted_size = n;
  return 0;
}

/* A quoted field may span at most maxquotedrows() lines: true when one in
   [p, end), which starts outside quotes, spans more than max. Outside quotes
   only the next quote matters; inside, the line ends up to the closing quote
   are counted at once ("" stays inside the quotes). */
static bool cimport_quoted_rows_exceed(const char *p, const char *end, size_t max, bool quoted_cr) {
  while (p < end) {
    const char *open = memchr(p, '"', (size_t)(end - p));
    if (!open)
      return false;
    size_t lines = 1;
    for (p = open + 1;;) {
      const char *close = memchr(p, '"', (size_t)(end - p));
      lines += cimport_count_lines(p, close ? close : end, quoted_cr);
      if (lines > max)
        return true;
      if (!close)
        return false;
      p = close + 1;
      if (p < end && *p == '"')
        p++;
      else
        break;
    }
  }
  return false;
}

static bool cimport_checks_quoted_rows(const CImportContext *ctx) {
  return ctx->bindquotes == CIMPORT_BINDQUOTES_STRICT && ctx->max_quoted_rows > 0;
}

/* The bytes [0, size) of the input, which end at a row start. */
static int cimport_check_quoted_rows(const CImportContext *ctx, size_t size) {
  if (cimport_checks_quoted_rows(ctx) &&
      cimport_quoted_rows_exceed(ctx->file_data, ctx->file_data + size, (size_t)ctx->max_quoted_rows,
                                 ctx->quoted_cr)) {
    cimport_display_error("Unmatched quote exceeded maxquotedrows()\n");
    return 5101;
  }
  return 0;
}

/* File offset where a parsed row ends: its line terminator, or EOF. */
static uint64_t cimport_row_end(const CImportParsedRow *row) {
  uint64_t end = row->offset;
  for (int f = 0; f < row->num_fields; f++)
    end += (row->lengths[f] & 0x7FFFFFFFu) + 1;
  return row->num_fields ? end - 1 : end;
}

/* Select rows before inference so discarded text/outliers cannot determine the
   retained columns' storage. Keep the header reference for names and labels.
   rowrange() arrives as file lines and is applied here, after the header
   decision, the way native reads it: every physical line counts (the header,
   blank lines, strict quoted newlines), and a row is kept when it ends on or
   after the first line and the row before it (or the header) ended before the
   last line. */
static void cimport_select_rows(CImportContext *ctx) {
  size_t first = ctx->first_line, last = ctx->last_line;
  if (!first && !last)
    return;
  int stop = cimport_col_stop(ctx);
  char auto_text[8] = "";
  SF_macro_use("___cimport_autoheader", auto_text, sizeof(auto_text) - 1);
  CImportLineCursor cursor = {ctx->file_data, 0, ctx->quoted_cr};
  size_t prev = 0, data_rows = 0, total = 0;
  /* Native counts variables over the first row (header or header candidate,
     unless varnames(nonames)), the selected rows and the seed row only. */
  int auto_header = strcmp(auto_text, "1") == 0, widest = 0;
  ctx->pre_range_rows = 0;
  for (int f = 0; f < ctx->num_columns; f++) {
    ctx->columns[f].pre_range_bytes = 0;
    ctx->columns[f].pre_range_width = 0;
  }
  for (int c = 0; c < ctx->num_chunks; c++) {
    CImportParsedChunk *chunk = &ctx->chunks[c];
    size_t header = c == 0 && ctx->has_header ? 1 : 0, write = header;
    cimport_init_col_stats(chunk->col_stats, chunk->num_col_stats);
    /* Nothing is read once a row has ended on or after the last line. */
    for (size_t r = 0; r < chunk->num_rows && !(last && prev >= last); r++) {
      size_t line = cimport_line_at(
          &cursor, ctx->file_data + cimport_row_end(chunk->rows[r]));
      int selected = r >= header && cimport_line_in_range(first, last, prev, line);
      /* An explicit header seeds native inference from the first data row. */
      int seed = !selected && r >= header && data_rows == 0 &&
                 ctx->has_header && strcmp(auto_text, "1");
      prev = line;
      if (c == 0 && r == 0 && (ctx->has_header || auto_header) &&
          chunk->rows[r]->num_fields > widest)
        widest = chunk->rows[r]->num_fields;
      if (r < header)
        continue;
      data_rows++;
      /* Every row between an explicit header and rowrange() counts in
         native's string width and its mean (cimport_infer_column_types). */
      if (!selected && total == 0 && ctx->has_header && !auto_header) {
        CImportFieldRef skipped = {chunk->rows[r]->offset, 0};
        ctx->pre_range_rows++;
        for (int f = 0; f < chunk->rows[r]->num_fields && f < stop; f++) {
          skipped.length = chunk->rows[r]->lengths[f];
          if (f >= ctx->col_first) {
            int width = cimport_extract_field_fast(ctx->file_data, &skipped, NULL, INT_MAX,
                                                   cimport_extract_quote(ctx));
            ctx->columns[f].pre_range_bytes += (uint64_t)width;
            if (width > ctx->columns[f].pre_range_width)
              ctx->columns[f].pre_range_width = width;
          }
          skipped.offset += CIMPORT_FIELD_LENGTH(skipped) + 1;
        }
      }
      if (!selected && !seed)
        continue;
      CImportParsedRow *row = chunk->rows[r];
      if (row->num_fields > widest)
        widest = row->num_fields;
      if (selected) {
        chunk->rows[write++] = row;
        total++;
        continue;
      }
      /* The seed row fixes type and width, not numeric extrema. */
      CImportFieldRef field = {row->offset, 0};
      for (int f = 0; f < row->num_fields && f < stop; f++) {
        field.length = row->lengths[f];
        if (f >= ctx->col_first && f < chunk->num_col_stats) {
          CImportColumnParseStats *stats = &chunk->col_stats[f];
          int len = (int)CIMPORT_FIELD_LENGTH(field);
          if (len > stats->max_field_len)
            stats->max_field_len = len;
          ctx->columns[f].inference_width = cimport_extract_field_fast(
              ctx->file_data, &field, NULL, INT_MAX, cimport_extract_quote(ctx));
          if (field.length & CIMPORT_FIELD_QUOTED_FLAG)
            stats->has_quotes = true;
          if (len && !cimport_context_numeric(ctx, &field))
            stats->seen_string = true;
        }
        field.offset += CIMPORT_FIELD_LENGTH(field) + 1;
      }
    }
    chunk->num_rows = write;
  }
  ctx->total_rows = total;
  if (widest < ctx->num_columns)
    ctx->num_columns = widest;
  /* Physical line numbers and seed widths depend on preceding rows.
     Once selected, chunks can infer their own types independently. */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(ctx->num_chunks) if(ctx->num_chunks > 1)
#endif
  for (int c = 0; c < ctx->num_chunks; c++)
    cimport_type_columns(ctx, c, ctx->col_first);
}
