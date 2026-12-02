/* erdos945_sieve.c: C11 L1/L2-blocked hyperbola divisor-count sieve for Erdos Problem #945.
 * Computes tau(n) (number of positive divisors of n) for 1 <= n <= N and finds F(N),
 * the length of the longest consecutive interval (n, n + k] subset [1, N] on which tau is injective.
 */
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define SEG_LEN 65536ULL

typedef struct {
    uint64_t lo;
    uint64_t hi;
    uint16_t *tau;
} WorkerArg;

static uint64_t isqrt64(uint64_t n) {
    uint64_t r = (uint64_t)sqrtl((long double)n);
    while (r * r > n) {
        r--;
    }
    while ((r + 1) * (r + 1) <= n) {
        r++;
    }
    return r;
}

static void *sieve_worker(void *argp) {
    WorkerArg *a = (WorkerArg *)argp;
    uint16_t buf[SEG_LEN];
    for (uint64_t s = a->lo; s < a->hi; s += SEG_LEN) {
        uint64_t e = s + SEG_LEN;
        if (e > a->hi) {
            e = a->hi;
        }
        uint64_t len = e - s;
        memset(buf, 0, (size_t)len * sizeof(uint16_t));
        uint64_t d_max = isqrt64(e - 1);
        for (uint64_t d = 1; d <= d_max; ++d) {
            uint64_t sq = d * d;
            if (sq >= s && sq < e) {
                buf[sq - s] += 1;
            }
            uint64_t first = sq + d;
            if (first < s) {
                first = ((s + d - 1) / d) * d;
            }
            for (uint64_t m = first; m < e; m += d) {
                buf[m - s] += 2;
            }
        }
        memcpy(a->tau + s, buf, (size_t)len * sizeof(uint16_t));
    }
    return NULL;
}

int erdos945_compute_tau(uint64_t n_max, int threads, uint16_t *tau_out) {
    if (!tau_out || n_max == 0) {
        return -1;
    }
    tau_out[0] = 0;
    if (threads < 1) {
        threads = 1;
    }
    if (threads > 32) {
        threads = 32;
    }
    if (n_max < 131072ULL || threads == 1) {
        WorkerArg single = {1ULL, n_max + 1ULL, tau_out};
        sieve_worker(&single);
        return 0;
    }

    pthread_t th[32];
    WorkerArg args[32];
    uint64_t chunk = (n_max + (uint64_t)threads - 1) / (uint64_t)threads;
    int launched = 0;
    for (int t = 0; t < threads; ++t) {
        uint64_t lo = 1ULL + (uint64_t)t * chunk;
        if (lo > n_max) {
            break;
        }
        uint64_t hi = lo + chunk;
        if (hi > n_max + 1ULL) {
            hi = n_max + 1ULL;
        }
        args[t].lo = lo;
        args[t].hi = hi;
        args[t].tau = tau_out;
        if (pthread_create(&th[t], NULL, sieve_worker, &args[t]) != 0) {
            for (int j = 0; j < launched; ++j) {
                pthread_join(th[j], NULL);
            }
            return -2;
        }
        launched++;
    }
    for (int t = 0; t < launched; ++t) {
        pthread_join(th[t], NULL);
    }
    return 0;
}

int erdos945_scan_f(uint64_t n_max, int threads, uint64_t *best_k_out, uint64_t *best_n_out, uint16_t *max_tau_out) {
    if (n_max == 0 || !best_k_out || !best_n_out || !max_tau_out) {
        return -1;
    }
    uint16_t *tau = (uint16_t *)malloc((size_t)(n_max + 1) * sizeof(uint16_t));
    if (!tau) {
        return -2;
    }
    int rc = erdos945_compute_tau(n_max, threads, tau);
    if (rc != 0) {
        free(tau);
        return rc;
    }

    uint32_t last_pos[4096];
    memset(last_pos, 0, sizeof(last_pos));
    uint64_t lo_w = 1;
    uint64_t best_k = 0;
    uint64_t best_n = 0;
    uint16_t max_tau = 0;
    for (uint64_t m = 1; m <= n_max; ++m) {
        uint16_t v = tau[m];
        if (v >= 4096) {
            free(tau);
            return -3;
        }
        if (v > max_tau) {
            max_tau = v;
        }
        if (last_pos[v] >= lo_w) {
            lo_w = (uint64_t)last_pos[v] + 1ULL;
        }
        last_pos[v] = (uint32_t)m;
        uint64_t cur = m - lo_w + 1ULL;
        if (cur > best_k) {
            best_k = cur;
            best_n = lo_w - 1ULL;
        }
    }

    *best_k_out = best_k;
    *best_n_out = best_n;
    *max_tau_out = max_tau;
    free(tau);
    return 0;
}

#ifdef ERDOS945_CLI
int main(int argc, char **argv) {
    uint64_t n_max = argc > 1 ? strtoull(argv[1], NULL, 10) : 50000000ULL;
    int threads = argc > 2 ? atoi(argv[2]) : 8;
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    uint64_t best_k = 0;
    uint64_t best_n = 0;
    uint16_t max_tau = 0;
    int rc = erdos945_scan_f(n_max, threads, &best_k, &best_n, &max_tau);
    if (rc != 0) {
        fprintf(stderr, "erdos945_scan_f failed with rc=%d\n", rc);
        return 1;
    }

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double sec = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) * 1e-9;
    printf(
        "{\"n_max\": %llu, \"threads\": %d, \"F_exact\": %llu, \"witness_n\": %llu, \"max_tau\": %u, \"elapsed_s\": %.6f}\n",
        (unsigned long long)n_max,
        threads,
        (unsigned long long)best_k,
        (unsigned long long)best_n,
        (unsigned)max_tau,
        sec
    );
    return 0;
}
#endif
