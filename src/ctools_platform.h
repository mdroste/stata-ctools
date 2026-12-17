#ifndef CTOOLS_PLATFORM_H
#define CTOOLS_PLATFORM_H
#include <stddef.h>
#include <stdint.h>
typedef struct
{
    size_t l1d_size, l2_size, l3_size, line_size;
} ctools_cache_info;
typedef struct
{
    int near_dist, far_dist, stream, general;
} ctools_prefetch_distances;
ctools_cache_info ctools_detect_cache_sizes(void);
/* Installed physical RAM in bytes, or zero if the platform query fails. */
uint64_t ctools_physical_memory_bytes(void);
/* Memory a new allocation can take now without the system swapping or
   compressing other memory, in *bytes: free memory plus what the OS reclaims
   at once (file cache, standby and purgeable pages), within any cgroup limit
   on Linux. Returns 0, leaving *bytes alone, when the platform cannot say. */
int ctools_available_memory(uint64_t *bytes);
/* The Linux reader behind it, from the given /proc and /sys roots (tests
   point them at fixture trees); 0 when meminfo cannot be read. */
int ctools_linux_available_memory(const char *proc_root, const char *sys_root, uint64_t *bytes);
/* The available bytes /proc/meminfo text states; 0 when it states none. */
int ctools_meminfo_available(const char *meminfo, uint64_t *bytes);
ctools_prefetch_distances ctools_compute_prefetch_distances(void);
/* One process-wide immutable snapshot, published by a single initializer. */
ctools_prefetch_distances ctools_get_prefetch_distances(void);
#endif
