/*
 * The clustered covariance (ctools_vce_cluster_shifted in
 * src/ctools_matrix.c) by the size and the row order of the clusters.
 * No Stata: the sources are compiled into this one program.
 *
 *   cc -O3 -fopenmp -fno-fast-math -ffp-contract=off -DSYSTEM=STUNIX \
 *      -DSD_FASTMODE -Isrc benchmarks/benchmark_vce_clusters.c \
 *      src/ctools_matrix.c src/ctools_ols.c -lm
 *   (APPLEMAC, -framework Accelerate and -Wl,-undefined,dynamic_lookup on
 *   macOS)
 *
 *   benchmark_vce_clusters <N> <K> <repeats> [rows per cluster ...]
 *
 * Every size (50, 5, 2 and 1 rows per cluster unless given) is timed with
 * the rows sorted by cluster, in random order, and in runs whose clusters are
 * numbered at random. A line has the median and the fastest time in ms and a
 * hash of the bits of V, which no threshold or number of threads
 * (OMP_NUM_THREADS) may change. To compare thresholds, compile with
 * -DCTOOLS_VCE_BUCKET_BYTES=..., -DCTOOLS_VCE_COLUMN_BYTES=...,
 * -DCTOOLS_VCE_BLOCK_SUMS=... or -DCTOOLS_VCE_PASS_BYTES=....
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "ctools_matrix.h"

static double now_ms(void)
{
    struct timespec t;
    timespec_get(&t, TIME_UTC);
    return 1e3 * (double)t.tv_sec + 1e-6 * (double)t.tv_nsec;
}

static uint64_t state = 88172645463325252ULL;

static double uniform(void)
{
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return (double)(state >> 11) * (1.0 / 9007199254740992.0);
}

static void permutation(ST_int *p, ST_int n)
{
    for (ST_int i = 0; i < n; i++) p[i] = i;
    for (ST_int i = n - 1; i > 0; i--) {
        const ST_int j = (ST_int)(uniform() * (i + 1)), t = p[i];
        p[i] = p[j];
        p[j] = t;
    }
}

static int ascending(const void *a, const void *b)
{
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void *room(size_t n, size_t size)
{
    void *p = malloc(n * size);
    if (!p) {
        fprintf(stderr, "out of memory\n");
        exit(1);
    }
    return p;
}

int main(int argc, char **argv)
{
    static const char *layouts[] = {"sorted", "shuffled", "runs"};
    int sizes[16] = {50, 5, 2, 1}, count = 4;
    if (argc < 4 || argc > 20) {
        fprintf(stderr, "usage: %s <N> <K> <repeats> [rows per cluster ...]\n", argv[0]);
        return 2;
    }
    const ST_int N = atoi(argv[1]), K = atoi(argv[2]);
    const int repeats = atoi(argv[3]);
    if (argc > 4)
        for (count = 0; count < argc - 4; count++) sizes[count] = atoi(argv[4 + count]);
    if (N < 1 || K < 1 || repeats < 1) return 2;

    double *X = room((size_t)N * (size_t)K, sizeof(double)), *e = room((size_t)N, sizeof(double));
    double *D = room((size_t)K * (size_t)K, sizeof(double)), *V = room((size_t)K * (size_t)K, sizeof(double));
    double *shift = room((size_t)K, sizeof(double)), *ms = room((size_t)repeats, sizeof(double));
    ST_int *ids = room((size_t)N, sizeof(ST_int)), *order = room((size_t)N, sizeof(ST_int));
    ST_int *label = room((size_t)N, sizeof(ST_int));
    for (size_t i = 0; i < (size_t)N * (size_t)K; i++) X[i] = uniform() - 0.5;
    for (ST_int i = 0; i < N; i++) e[i] = uniform() - 0.5;
    for (ST_int j = 0; j < K; j++) {
        shift[j] = 0.1 * j + 0.3;
        for (ST_int k = 0; k <= j; k++)
            D[j * K + k] = D[k * K + j] = (j == k ? 2.0 : 0.25) / (1 + j + k) / N;
    }
    permutation(order, N);
    for (int s = 0; s < count; s++) {
        const int m = sizes[s] > 0 ? sizes[s] : 1;
        const ST_int clusters = (N - 1) / m + 1;
        permutation(label, clusters);
        for (int layout = 0; layout < 3; layout++) {
            for (ST_int i = 0; i < N; i++)
                ids[i] = layout == 0 ? i / m : layout == 1 ? order[i] / m : label[i / m];
            ctools_vce_data d = {.X_eff = X, .D = D, .resid = e, .N = N, .K = K, .normalize_weights = 1};
            for (int r = 0; r < repeats; r++) {
                const double begin = now_ms();
                const ST_retcode rc = ctools_vce_cluster_shifted(&d, shift, ids, 0, clusters, 1.1, V);
                ms[r] = now_ms() - begin;
                if (rc) {
                    fprintf(stderr, "error %d\n", (int)rc);
                    return 1;
                }
            }
            uint64_t hash = 1469598103934665603ULL;
            for (ST_int i = 0; i < K * K; i++) {
                uint64_t bits;
                memcpy(&bits, &V[i], sizeof(bits));
                hash = (hash ^ bits) * 1099511628211ULL;
                hash ^= hash >> 29;
            }
            qsort(ms, (size_t)repeats, sizeof(double), ascending);
            printf("K %3d rows %4d %-9s ms %8.2f min %8.2f V %016llx\n", (int)K, m, layouts[layout],
                   ms[repeats / 2], ms[0], (unsigned long long)hash);
        }
    }
    free(X); free(e); free(D); free(V); free(shift); free(ms); free(ids); free(order); free(label);
    return 0;
}
