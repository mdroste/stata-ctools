/* Buffer offsets for link's per-combination bigrams. Row ids are separate:
   the buffer can contain more than UINT32_MAX entries on a 64-bit host. */
#ifndef CFUZZYJOIN_LINK_INDEX_H
#define CFUZZYJOIN_LINK_INDEX_H

#include <stddef.h>
#include <stdint.h>

typedef struct
{
    size_t *start; /* ncomb + 1, offsets into code */
    uint16_t *code;
} ubigrams;

static inline size_t cfj_bigram_count(const ubigrams *index, size_t combination)
{
    return index->start[combination + 1] - index->start[combination];
}

/* Bound both cumulative addition and the eventual byte allocation. */
static inline int cfj_bigram_add(size_t *total, size_t count)
{
    const size_t limit = SIZE_MAX / sizeof(uint16_t);
    if (*total > limit || count > limit - *total) return 0;
    *total += count;
    return 1;
}

#endif
