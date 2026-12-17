#include "ctools_config.h"
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(__APPLE__)
#include <mach/mach.h>
#include <sys/sysctl.h>
#elif defined(__linux__)
#include <unistd.h>
#elif defined(_WIN32)
#include <windows.h>
#endif

uint64_t ctools_physical_memory_bytes(void)
{
#if defined(__APPLE__)
    uint64_t bytes = 0;
    size_t size = sizeof(bytes);
    return sysctlbyname("hw.memsize", &bytes, &size, NULL, 0) == 0 ? bytes : 0;
#elif defined(_WIN32)
    MEMORYSTATUSEX status = {0};
    status.dwLength = sizeof(status);
    return GlobalMemoryStatusEx(&status) ? status.ullTotalPhys : 0;
#elif defined(__linux__)
    long pages = sysconf(_SC_PHYS_PAGES);
    long page_size = sysconf(_SC_PAGESIZE);
    if (pages > 0 && page_size > 0 && (uint64_t)pages <= UINT64_MAX / (uint64_t)page_size)
        return (uint64_t)pages * (uint64_t)page_size;
#endif
    return 0;
}

/* ---------------------------------------------------------------------------
   Available memory

   What a new allocation can take without making the system swap or compress
   other memory: free pages plus pages the OS drops at once to satisfy it
   (unmodified file cache, purgeable memory). "Used" memory that is only
   cache therefore counts as available, as it should.

   Linux: MemAvailable from /proc/meminfo (the kernel's own estimate; older
   kernels without it: MemFree + Buffers + Cached + SReclaimable), capped by
   the memory limit of the process's cgroup and of every ancestor, v2 or v1
   (containers, HPC job schedulers). A cgroup's headroom is its limit less
   what it uses, its inactive file cache counted as free.
   ------------------------------------------------------------------------- */

/* The value after "<key>:" in /proc/meminfo text, in bytes (the file states
   kB); 0 with found cleared when the key is absent. */
static uint64_t meminfo_field(const char *text, const char *key, int *found)
{
    const size_t len = strlen(key);
    for (const char *line = text; line && *line; ) {
        if (strncmp(line, key, len) == 0 && line[len] == ':') {
            unsigned long long kb = strtoull(line + len + 1, NULL, 10);
            *found = 1;
            return (uint64_t)kb * 1024u;
        }
        line = strchr(line, '\n');
        if (line) line++;
    }
    *found = 0;
    return 0;
}

int ctools_meminfo_available(const char *meminfo, uint64_t *bytes)
{
    int found = 0;
    if (!meminfo) return 0;
    uint64_t available = meminfo_field(meminfo, "MemAvailable", &found);
    if (found) {
        *bytes = available;
        return 1;
    }
    int f1 = 0, f2 = 0, f3 = 0, f4 = 0;
    uint64_t total = meminfo_field(meminfo, "MemFree", &f1);
    total += meminfo_field(meminfo, "Buffers", &f2);
    total += meminfo_field(meminfo, "Cached", &f3);
    total += meminfo_field(meminfo, "SReclaimable", &f4);
    if (!f1) return 0;
    *bytes = total;
    return 1;
}

/* A whole small file as a string (NULL if unreadable or over 1 MiB). */
static char *read_small_file(const char *path)
{
    FILE *fp = fopen(path, "r");
    if (!fp) return NULL;
    size_t cap = 4096, len = 0;
    char *buf = (char *)malloc(cap);
    while (buf) {
        size_t got = fread(buf + len, 1, cap - 1 - len, fp);
        len += got;
        if (len < cap - 1) break;
        if (cap >= ((size_t)1 << 20)) { free(buf); buf = NULL; break; }
        char *grown = (char *)realloc(buf, cap * 2);
        if (!grown) { free(buf); buf = NULL; break; }
        buf = grown;
        cap *= 2;
    }
    fclose(fp);
    if (buf) buf[len] = '\0';
    return buf;
}

/* The first unsigned number in a file; returns 0 on success, -1 when the
   file is missing or unreadable, 1 when it says "max" (no limit). */
static int read_u64_file(const char *path, uint64_t *value)
{
    char *text = read_small_file(path);
    if (!text) return -1;
    const char *p = text;
    while (*p == ' ' || *p == '\t') p++;
    int rc;
    if (strncmp(p, "max", 3) == 0) {
        rc = 1;
    } else if (*p >= '0' && *p <= '9') {
        *value = (uint64_t)strtoull(p, NULL, 10);
        rc = 0;
    } else {
        rc = -1;
    }
    free(text);
    return rc;
}

/* "<key> <value>" in a cgroup memory.stat file; 0 when absent. */
static uint64_t cgroup_stat_field(const char *dir, const char *key)
{
    char path[4096];
    snprintf(path, sizeof(path), "%s/memory.stat", dir);
    char *text = read_small_file(path);
    if (!text) return 0;
    const size_t len = strlen(key);
    uint64_t value = 0;
    for (const char *line = text; line && *line; ) {
        if (strncmp(line, key, len) == 0 && line[len] == ' ') {
            value = (uint64_t)strtoull(line + len + 1, NULL, 10);
            break;
        }
        line = strchr(line, '\n');
        if (line) line++;
    }
    free(text);
    return value;
}

/* Headroom under one cgroup directory's limit, or UINT64_MAX when it sets
   none (or its files cannot be read). */
static uint64_t cgroup_dir_headroom(const char *dir, int v2)
{
    char path[4096];
    uint64_t limit = 0, usage = 0;
    snprintf(path, sizeof(path), v2 ? "%s/memory.max" : "%s/memory.limit_in_bytes", dir);
    if (read_u64_file(path, &limit) != 0) return UINT64_MAX;
    /* v1 states "no limit" as a huge page-rounded number */
    if (!v2 && limit >= ((uint64_t)1 << 60)) return UINT64_MAX;
    snprintf(path, sizeof(path), v2 ? "%s/memory.current" : "%s/memory.usage_in_bytes", dir);
    if (read_u64_file(path, &usage) != 0) return UINT64_MAX;
    uint64_t cache = cgroup_stat_field(dir, v2 ? "inactive_file" : "total_inactive_file");
    usage = usage > cache ? usage - cache : 0;
    return limit > usage ? limit - usage : 0;
}

/* The smallest headroom over a cgroup and its ancestors, the cgroup given
   by its path (from /proc/self/cgroup) under the hierarchy's mount. */
static uint64_t cgroup_path_headroom(const char *mount, const char *cgpath, int v2)
{
    char dir[4096];
    uint64_t headroom = UINT64_MAX;
    if (!cgpath || cgpath[0] != '/') cgpath = "/";
    snprintf(dir, sizeof(dir), "%s%s", mount, strcmp(cgpath, "/") == 0 ? "" : cgpath);
    for (;;) {
        uint64_t h = cgroup_dir_headroom(dir, v2);
        if (h < headroom) headroom = h;
        char *slash = strrchr(dir, '/');
        if (!slash || (size_t)(slash - dir) < strlen(mount)) break;
        *slash = '\0';
    }
    return headroom;
}

int ctools_linux_available_memory(const char *proc_root, const char *sys_root, uint64_t *bytes)
{
    char path[4096];
    snprintf(path, sizeof(path), "%s/meminfo", proc_root);
    char *meminfo = read_small_file(path);
    int known = ctools_meminfo_available(meminfo, bytes);
    free(meminfo);
    if (!known) return 0;
    uint64_t available = *bytes;

    /* The process's cgroups: "0::<path>" for v2, "<n>:<controllers>:<path>"
       for v1, where the memory controller's line counts. */
    snprintf(path, sizeof(path), "%s/self/cgroup", proc_root);
    char *cgroups = read_small_file(path);
    uint64_t headroom = UINT64_MAX;
    for (char *line = cgroups; line && *line; ) {
        char *next = strchr(line, '\n');
        if (next) *next++ = '\0';
        char *c1 = strchr(line, ':');
        char *c2 = c1 ? strchr(c1 + 1, ':') : NULL;
        if (c1 && c2) {
            *c2 = '\0';
            const char *controllers = c1 + 1, *cgpath = c2 + 1;
            char mount[4096];
            uint64_t h = UINT64_MAX;
            if (c1 - line == 1 && line[0] == '0' && controllers[0] == '\0') {
                snprintf(mount, sizeof(mount), "%s/fs/cgroup", sys_root);
                h = cgroup_path_headroom(mount, cgpath, 1);
            } else {
                /* v1: the memory controller, alone or co-mounted */
                const char *m = strstr(controllers, "memory");
                if (m && (m == controllers || m[-1] == ',') && (m[6] == '\0' || m[6] == ',')) {
                    snprintf(mount, sizeof(mount), "%s/fs/cgroup/memory", sys_root);
                    h = cgroup_path_headroom(mount, cgpath, 0);
                }
            }
            if (h < headroom) headroom = h;
        }
        line = next;
    }
    free(cgroups);
    *bytes = headroom < available ? headroom : available;
    return 1;
}

int ctools_available_memory(uint64_t *bytes)
{
#if defined(__APPLE__)
    /* Free pages (less speculative read-ahead, which may also count as file
       backed), file-backed pages and purgeable pages: Activity Monitor's
       total less its "Memory Used". Anonymous memory the compressor could
       squeeze is not counted. */
    vm_statistics64_data_t vm;
    mach_msg_type_number_t count = HOST_VM_INFO64_COUNT;
    vm_size_t page = 0;
    mach_port_t host = mach_host_self();
    kern_return_t kr = host_statistics64(host, HOST_VM_INFO64, (host_info64_t)&vm, &count);
    kern_return_t kp = host_page_size(host, &page);
    mach_port_deallocate(mach_task_self(), host);
    if (kr != KERN_SUCCESS || kp != KERN_SUCCESS || page == 0) return 0;
    uint64_t free_pages = vm.free_count > vm.speculative_count
                              ? (uint64_t)vm.free_count - vm.speculative_count : 0;
    uint64_t pages = free_pages + (uint64_t)vm.external_page_count + (uint64_t)vm.purgeable_count;
    *bytes = pages <= UINT64_MAX / (uint64_t)page ? pages * (uint64_t)page : UINT64_MAX;
    return 1;
#elif defined(_WIN32)
    /* Available physical memory: free, zeroed and standby (cache) pages */
    MEMORYSTATUSEX status = {0};
    status.dwLength = sizeof(status);
    if (!GlobalMemoryStatusEx(&status)) return 0;
    *bytes = status.ullAvailPhys;
    return 1;
#elif defined(__linux__)
    return ctools_linux_available_memory("/proc", "/sys", bytes);
#else
    (void)bytes;
    return 0;
#endif
}

ctools_cache_info ctools_detect_cache_sizes(void)
{
    ctools_cache_info info = {0, 0, 0, CACHE_LINE_SIZE};

#if defined(__APPLE__)
    /* macOS: use sysctl */
    size_t size = sizeof(size_t);

    /* L1 data cache */
    if (sysctlbyname("hw.l1dcachesize", &info.l1d_size, &size, NULL, 0) != 0)
    {
        info.l1d_size = 32 * 1024; /* Default 32KB */
    }

    /* L2 cache */
    size = sizeof(size_t);
    if (sysctlbyname("hw.l2cachesize", &info.l2_size, &size, NULL, 0) != 0)
    {
        info.l2_size = 256 * 1024; /* Default 256KB */
    }

    /* L3 cache (may not exist on all systems) */
    size = sizeof(size_t);
    if (sysctlbyname("hw.l3cachesize", &info.l3_size, &size, NULL, 0) != 0)
    {
        info.l3_size = 0; /* Not available */
    }

    /* Cache line size */
    size = sizeof(size_t);
    if (sysctlbyname("hw.cachelinesize", &info.line_size, &size, NULL, 0) != 0)
    {
        info.line_size = 64;
    }

#elif defined(__linux__)
    /* Linux: use sysconf */
    long l1d = sysconf(_SC_LEVEL1_DCACHE_SIZE);
    long l2 = sysconf(_SC_LEVEL2_CACHE_SIZE);
    long l3 = sysconf(_SC_LEVEL3_CACHE_SIZE);
    long line = sysconf(_SC_LEVEL1_DCACHE_LINESIZE);

    info.l1d_size = (l1d > 0) ? (size_t)l1d : 32 * 1024;
    info.l2_size = (l2 > 0) ? (size_t)l2 : 256 * 1024;
    info.l3_size = (l3 > 0) ? (size_t)l3 : 0;
    info.line_size = (line > 0) ? (size_t)line : 64;

#else
    /* Fallback: use conservative defaults */
    info.l1d_size = 32 * 1024; /* 32KB L1 */
    info.l2_size = 256 * 1024; /* 256KB L2 */
    info.l3_size = 0;          /* Unknown L3 */
    info.line_size = 64;
#endif

    return info;
}

ctools_prefetch_distances ctools_compute_prefetch_distances(void)
{
    ctools_cache_info cache = ctools_detect_cache_sizes();
    ctools_prefetch_distances dist;

    /* Scale factor based on L1 cache size (baseline: 32KB) */
    /* Larger L1 = can prefetch more ahead without eviction */
    int scale = 1;
    if (cache.l1d_size >= 128 * 1024)
    {
        scale = 4; /* 128KB+ L1 (Apple M1/M2 have 192KB) */
    }
    else if (cache.l1d_size >= 64 * 1024)
    {
        scale = 2; /* 64KB L1 */
    }

    /* Base distances scaled by cache size */
    dist.near_dist = 8 * scale; /* L1 prefetch: 8-32 elements */
    dist.far_dist = 32 * scale; /* L2/L3 prefetch: 32-128 elements */
    dist.stream = 64 * scale;   /* Streaming: 64-256 elements */
    dist.general = 16 * scale;  /* General purpose: 16-64 elements */

    /* Cap at reasonable maximums to avoid prefetching too far ahead */
    if (dist.near_dist > 64)
        dist.near_dist = 64;
    if (dist.far_dist > 256)
        dist.far_dist = 256;
    if (dist.stream > 512)
        dist.stream = 512;
    if (dist.general > 128)
        dist.general = 128;

    return dist;
}

static atomic_int prefetch_state = 0;
static ctools_prefetch_distances prefetch_distances;

ctools_prefetch_distances ctools_get_prefetch_distances(void)
{
    if (atomic_load_explicit(&prefetch_state, memory_order_acquire) == 2)
        return prefetch_distances;
    int expected = 0;
    if (atomic_compare_exchange_strong_explicit(&prefetch_state, &expected, 1, memory_order_acq_rel,
                                                memory_order_acquire))
    {
        prefetch_distances = ctools_compute_prefetch_distances();
        atomic_store_explicit(&prefetch_state, 2, memory_order_release);
    }
    else
    {
        while (atomic_load_explicit(&prefetch_state, memory_order_acquire) != 2)
        {
        }
    }
    return prefetch_distances;
}
