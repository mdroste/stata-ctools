/* Available memory: the Linux reader against fixture /proc and /sys trees (it
   compiles on every platform), and the host's own answer. Covers MemAvailable
   and its fallback for older kernels, cgroup v2 and v1 limits on the process's
   cgroup and its ancestors, "max" and v1's huge "no limit", co-mounted v1
   controllers, a cgroup path missing under the mount (containers), inactive
   file cache counted as free, and usage above the limit. */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ctools_platform.h"
#if !defined(_WIN32)
#include <sys/stat.h>
#include <unistd.h>
#endif

#define GiB ((uint64_t)1 << 30)
#define MiB ((uint64_t)1 << 20)

#if !defined(_WIN32)
static char root[512];

static void put(const char *rel, const char *text)
{
    char path[1024], dir[1024];
    snprintf(path, sizeof(path), "%s/%s", root, rel);
    /* make every parent directory */
    snprintf(dir, sizeof(dir), "%s", path);
    for (char *p = dir + strlen(root) + 1; *p; p++) {
        if (*p == '/') {
            *p = '\0';
            mkdir(dir, 0700);
            *p = '/';
        }
    }
    FILE *fp = fopen(path, "w");
    assert(fp);
    fputs(text, fp);
    fclose(fp);
}

static void wipe(void)
{
    char cmd[640];
    snprintf(cmd, sizeof(cmd), "rm -rf '%s'/proc '%s'/sys", root, root);
    assert(system(cmd) == 0);
}

/* The reader's amount, or UINT64_MAX when it cannot say */
static uint64_t avail(void)
{
    char proc[600], sys[600];
    uint64_t bytes = 12345;
    snprintf(proc, sizeof(proc), "%s/proc", root);
    snprintf(sys, sizeof(sys), "%s/sys", root);
    if (!ctools_linux_available_memory(proc, sys, &bytes)) {
        assert(bytes == 12345);
        return UINT64_MAX;
    }
    return bytes;
}

static uint64_t meminfo_bytes(const char *text)
{
    uint64_t bytes = 0;
    return ctools_meminfo_available(text, &bytes) ? bytes : UINT64_MAX;
}

static void meminfo_gib(int gib)
{
    char text[256];
    snprintf(text, sizeof(text),
             "MemTotal:       67108864 kB\nMemFree:         1048576 kB\n"
             "MemAvailable:   %llu kB\nBuffers:          1024 kB\n",
             (unsigned long long)gib * 1024 * 1024);
    put("proc/meminfo", text);
}

#endif

int main(void)
{
#if !defined(_WIN32)
    snprintf(root, sizeof(root), "%s/ctools-memXXXXXX", getenv("TMPDIR") ? getenv("TMPDIR") : "/tmp");
    assert(mkdtemp(root));

    /* meminfo alone, and its absence */
    assert(avail() == UINT64_MAX);
    meminfo_gib(20);
    assert(avail() == 20 * GiB);
    assert(meminfo_bytes(NULL) == UINT64_MAX);
    assert(meminfo_bytes("MemTotal: 5 kB\n") == UINT64_MAX);
    /* kernels without MemAvailable: free + buffers + page cache + reclaimable slab */
    assert(meminfo_bytes("MemTotal: 100 kB\nMemFree: 10 kB\nBuffers: 2 kB\n"
                         "Cached: 30 kB\nSwapCached: 7 kB\nSReclaimable: 4 kB\n") == 46 * 1024);
    /* a key that only starts the same way is not the key */
    assert(meminfo_bytes("MemAvailableX: 1 kB\nMemFree: 3 kB\n") == 3 * 1024);

    /* cgroup v2: the job's limit, its usage less inactive file cache */
    put("proc/self/cgroup", "0::/slurm/job_7/step_0\n");
    put("sys/fs/cgroup/slurm/job_7/memory.max", "8589934592\n");      /* 8 GiB */
    put("sys/fs/cgroup/slurm/job_7/memory.current", "6442450944\n");  /* 6 GiB */
    put("sys/fs/cgroup/slurm/job_7/memory.stat", "anon 1\nfile 3\ninactive_file 1073741824\nactive_file 5\n");
    put("sys/fs/cgroup/slurm/job_7/step_0/memory.max", "max\n");
    put("sys/fs/cgroup/slurm/job_7/step_0/memory.current", "5368709120\n");
    assert(avail() == 3 * GiB);
    /* a tighter ancestor */
    put("sys/fs/cgroup/slurm/memory.max", "7516192768\n");            /* 7 GiB */
    put("sys/fs/cgroup/slurm/memory.current", "6979321856\n");        /* 6.5 GiB */
    assert(avail() == 512 * MiB);
    /* usage above the limit leaves nothing (known: zero, not unknown) */
    put("sys/fs/cgroup/slurm/memory.current", "9663676416\n");
    assert(avail() == 0);
    /* a limit above what the system has free: the system's amount */
    put("sys/fs/cgroup/slurm/memory.max", "max\n");
    put("sys/fs/cgroup/slurm/job_7/memory.max", "107374182400\n");    /* 100 GiB */
    assert(avail() == 20 * GiB);
    /* the root cgroup of a container ("0::/") */
    wipe();
    meminfo_gib(20);
    put("proc/self/cgroup", "0::/\n");
    put("sys/fs/cgroup/memory.max", "2147483648\n");
    put("sys/fs/cgroup/memory.current", "1073741824\n");
    assert(avail() == 1 * GiB);
    put("sys/fs/cgroup/memory.max", "max\n");
    assert(avail() == 20 * GiB);

    /* cgroup v1: the memory controller's line, a path that the container's
       mount does not hold, and the limit at the mount */
    wipe();
    meminfo_gib(20);
    put("proc/self/cgroup", "12:cpuset:/docker/abc\n4:memory:/docker/abc\n1:name=systemd:/x\n");
    put("sys/fs/cgroup/memory/memory.limit_in_bytes", "4294967296\n");
    put("sys/fs/cgroup/memory/memory.usage_in_bytes", "3221225472\n");
    put("sys/fs/cgroup/memory/memory.stat", "cache 9\ntotal_inactive_file 536870912\n");
    assert(avail() == 1536 * MiB);
    /* v1 says "no limit" with a huge page-rounded number */
    put("sys/fs/cgroup/memory/memory.limit_in_bytes", "9223372036854771712\n");
    assert(avail() == 20 * GiB);
    /* co-mounted controllers, the cgroup's own directory */
    wipe();
    meminfo_gib(20);
    put("proc/self/cgroup", "5:cpu,memory:/batch\n");
    put("sys/fs/cgroup/memory/batch/memory.limit_in_bytes", "2147483648\n");
    put("sys/fs/cgroup/memory/batch/memory.usage_in_bytes", "1073741824\n");
    assert(avail() == 1 * GiB);
    /* "memoryx" is not the memory controller */
    put("proc/self/cgroup", "5:cpu,memoryx:/batch\n");
    assert(avail() == 20 * GiB);
    wipe();
    rmdir(root);
#endif

    /* The host's own answer: some memory, no more than is installed */
    uint64_t host = 0, total = ctools_physical_memory_bytes();
    int known = ctools_available_memory(&host);
    printf("available %.2f GiB of %.2f GiB\n", (double)host / GiB, (double)total / GiB);
#if defined(__APPLE__) || defined(__linux__) || defined(_WIN32)
    assert(known && host > 0);
    assert(total == 0 || host <= total);
#else
    (void)known;
#endif
    return 0;
}
