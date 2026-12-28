
void *readstat_malloc(size_t size);
void *readstat_calloc(size_t count, size_t size);
void *readstat_realloc(void *ptr, size_t len);
/* ctools: leave the old allocation with its owner on every failure. */
void *readstat_realloc_keep(void *ptr, size_t len);
