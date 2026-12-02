/* prime_gap_kernel.c - segmented odd-only Eratosthenes sieve kernel (gcc -O3 -shared -fPIC).
 * Bounded computational search for open prime-gap conjectures (Legendre, Oppermann, Brocard,
 * Andrica, Firoozbakht). A bounded scan is NOT a proof of any open conjecture. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define SEG 262144ULL

static uint64_t isqrt64(uint64_t n) {
    uint64_t r = (uint64_t)sqrtl((long double)n);
    while (r * r > n) r--;
    while ((r + 1) * (r + 1) <= n) r++;
    return r;
}

static uint32_t *base_primes(uint64_t lim, uint64_t *cnt) {
    uint8_t *c = calloc(lim + 1, 1);
    uint32_t *ps = malloc(sizeof(uint32_t) * (lim / 2 + 16));
    uint64_t k = 0;
    for (uint64_t i = 2; i <= lim; i++) {
        if (!c[i]) { ps[k++] = (uint32_t)i; for (uint64_t j = i * i; j <= lim; j += i) c[j] = 1; }
    }
    free(c);
    *cnt = k;
    return ps;
}

typedef void (*prime_cb)(uint64_t p, void *ctx);

/* Enumerate primes in [lo, hi) in increasing order. */
static void sieve_range(uint64_t lo, uint64_t hi, prime_cb cb, void *ctx) {
    if (hi <= lo) return;
    uint64_t bc; uint32_t *bp = base_primes(isqrt64(hi) + 1, &bc);
    if (lo <= 2 && hi > 2) cb(2, ctx);
    uint64_t start = lo < 3 ? 3 : (lo | 1ULL);
    uint8_t *seg = malloc(SEG);
    for (uint64_t s = start; s < hi; s += 2 * SEG) {
        uint64_t e = s + 2 * SEG; if (e > hi) e = hi;
        uint64_t n = (e - s + 1) / 2;
        memset(seg, 1, n);
        for (uint64_t i = 1; i < bc; i++) {
            uint64_t p = bp[i];
            if (p * p >= e) break;
            uint64_t m = p * p;
            if (m < s) { m = ((s + p - 1) / p) * p; if (!(m & 1)) m += p; }
            for (; m < e; m += 2 * p) seg[(m - s) >> 1] = 0;
        }
        for (uint64_t i = 0; i < n; i++) if (seg[i]) { uint64_t v = s + 2 * i; if (v >= 3 && v < hi) cb(v, ctx); }
    }
    free(seg); free(bp);
}

static void cnt_cb(uint64_t p, void *ctx) { (void)p; (*(uint64_t *)ctx)++; }

uint64_t count_primes(uint64_t lo, uint64_t hi) { uint64_t c = 0; sieve_range(lo, hi, cnt_cb, &c); return c; }

typedef struct {
    /* inputs */
    uint64_t lo, hi, idx_offset;            /* primes p in [lo,hi); idx_offset = pi(lo-1) */
    uint32_t *legendre_cnt;  uint64_t sq_cap; /* counts per n of primes in (n^2,(n+1)^2) */
    uint32_t *opp_lo_cnt, *opp_hi_cnt;        /* per x: (x(x-1),x^2) and (x^2,x(x+1)) */
    uint32_t *brocard_cnt; uint64_t *bro_sq;  uint64_t bro_n;  /* bro_sq[k]=p_{k+1}^2 ascending */
    /* outputs */
    uint64_t n_pairs, count;
    uint64_t rec_p[256]; uint32_t rec_g[256]; uint32_t n_rec;   /* local maximal-gap records */
    long double andrica_max; uint64_t andrica_p, andrica_q; uint64_t andrica_int_viol;
    long double andrica_max_big; uint64_t andrica_big_p, andrica_big_q;   /* p >= 1e6 */
    long double firoz_min; uint64_t firoz_p, firoz_q, firoz_n; uint64_t firoz_viol;
    long double firoz_min_big; uint64_t firoz_big_p, firoz_big_q, firoz_big_n;  /* p >= 1e6 */
    uint64_t legendre_pair_viol, opp_pair_viol;
    /* scratch */
    uint64_t prev, local_idx, max_gap, bro_k;
} scan_ctx;

static void pair_cb(uint64_t q, void *vctx) {
    scan_ctx *c = (scan_ctx *)vctx;
    uint64_t p = c->prev;
    c->prev = q;
    if (p == 0) return;
    if (p >= c->hi) return;
    /* p is the (idx_offset + local_idx)-th prime, q its successor */
    uint64_t n = c->idx_offset + c->local_idx;
    c->n_pairs++;
    uint64_t g = q - p;
    if (g > c->max_gap) { c->max_gap = g; if (c->n_rec < 256) { c->rec_p[c->n_rec] = p; c->rec_g[c->n_rec] = (uint32_t)g; c->n_rec++; } }
    /* Andrica: sqrt(q)-sqrt(p) < 1  <=>  (g-1)^2 < 4p  (g >= 1) */
    long double a = sqrtl((long double)q) - sqrtl((long double)p);
    if (a > c->andrica_max) { c->andrica_max = a; c->andrica_p = p; c->andrica_q = q; }
    if (p >= 1000000ULL && a > c->andrica_max_big) { c->andrica_max_big = a; c->andrica_big_p = p; c->andrica_big_q = q; }
    if ((g - 1) * (g - 1) >= 4 * p) c->andrica_int_viol++;
    /* Firoozbakht: q^(1/(n+1)) < p^(1/n)  <=>  n*ln(q/p) < ln p ; slack = ln p - n*log1p(g/p) */
    long double s = logl((long double)p) - (long double)n * log1pl((long double)g / (long double)p);
    if (s < c->firoz_min) { c->firoz_min = s; c->firoz_p = p; c->firoz_q = q; c->firoz_n = n; }
    if (p >= 1000000ULL && s < c->firoz_min_big) { c->firoz_min_big = s; c->firoz_big_p = p; c->firoz_big_q = q; c->firoz_big_n = n; }
    if (s <= 0.0L) c->firoz_viol++;
    /* Legendre per-pair failure test: n0 = isqrt(p)+1, fail iff q >= (n0+1)^2 */
    uint64_t r = isqrt64(p);
    uint64_t n0 = r + 1;
    if (p >= 2 && q >= (n0 + 1) * (n0 + 1)) c->legendre_pair_viol++;
    /* Oppermann per-pair: smallest x with x(x-1) >= p; fail iff x^2 <= q (open interval inside [p,q]) */
    uint64_t x = isqrt64(p) ; while (x * (x - 1) < p) x++;
    if (x >= 3 && x * x <= q) c->opp_pair_viol++;
    uint64_t x2 = isqrt64(p); while (x2 * x2 < p) x2++;      /* smallest x2 with x2^2 >= p */
    if (x2 >= 2 && x2 * (x2 + 1) <= q) c->opp_pair_viol++;
    c->local_idx++;
}

static void count_cb(uint64_t p, void *vctx) {
    scan_ctx *c = (scan_ctx *)vctx;
    if (p < c->hi) {
        c->count++;
        uint64_t r = isqrt64(p);
        if (r * r != p && r < c->sq_cap) {
            c->legendre_cnt[r]++;
            if (p < r * r + r) c->opp_hi_cnt[r]++;           /* (r^2, r(r+1)) */
            else if (r + 1 < c->sq_cap) c->opp_lo_cnt[r + 1]++; /* ((r+1)r, (r+1)^2) */
        }
        while (c->bro_k + 1 < c->bro_n && c->bro_sq[c->bro_k + 1] < p) c->bro_k++;
        if (c->bro_k + 1 < c->bro_n && p > c->bro_sq[c->bro_k]) c->brocard_cnt[c->bro_k]++;
    }
    pair_cb(p, vctx);
}

/* Full scan of [lo,hi): sieves [lo, hi+4096) so the successor of every p<hi is found. */
int scan_range(scan_ctx *c) {
    c->prev = 0; c->local_idx = 1; c->max_gap = 0; c->n_rec = 0; c->n_pairs = 0; c->count = 0;
    c->andrica_max = -1; c->andrica_max_big = -1; c->firoz_min = 1e30L; c->firoz_min_big = 1e30L;
    c->bro_k = 0;
    sieve_range(c->lo, c->hi + 4096, count_cb, c);
    return c->prev >= c->hi ? 0 : -1;  /* -1: successor of last prime not found (gap > 4096) */
}

/* Euler totient sieve + Carmichael witness scan: for each n in [1,N], is there m != n, m <= M, phi(m)=phi(n)? */
int64_t carmichael_scan(uint64_t N, uint64_t M, uint64_t *n_checked, uint64_t *max_witness_n, uint64_t *max_witness_m,
                        uint64_t *hard_examples, uint64_t hard_cap, uint64_t *n_hard) {
    uint32_t *phi = malloc(sizeof(uint32_t) * (M + 1));
    for (uint64_t i = 0; i <= M; i++) phi[i] = (uint32_t)i;
    for (uint64_t i = 2; i <= M; i++) if (phi[i] == i) for (uint64_t j = i; j <= M; j += i) phi[j] -= phi[j] / i;
    /* counts of each totient value <= N among m <= M, and the smallest m != n per value: keep 2 smallest */
    uint32_t *first = malloc(sizeof(uint32_t) * (N + 1));
    uint32_t *second = malloc(sizeof(uint32_t) * (N + 1));
    memset(first, 0, sizeof(uint32_t) * (N + 1)); memset(second, 0, sizeof(uint32_t) * (N + 1));
    for (uint64_t m = 1; m <= M; m++) {
        uint32_t v = phi[m];
        if (v > N) continue;
        if (!first[v]) first[v] = (uint32_t)m; else if (!second[v]) second[v] = (uint32_t)m;
    }
    int64_t unresolved = 0; *max_witness_m = 0; *max_witness_n = 0; *n_hard = 0;
    for (uint64_t n = 1; n <= N; n++) {
        uint32_t v = phi[n];
        uint32_t w = (first[v] != n) ? first[v] : second[v];
        if (!w) { unresolved++; continue; }
        /* "hard" = n divisible by 4 (the 2n / n/2 trick does not apply) whose smallest partner exceeds n */
        if (w > *max_witness_m && n % 4 == 0) { *max_witness_m = w; *max_witness_n = n; }
        if (n % 4 == 0 && w > n && *n_hard < hard_cap) { hard_examples[2 * (*n_hard)] = n; hard_examples[2 * (*n_hard) + 1] = w; (*n_hard)++; }
    }
    *n_checked = N;
    free(phi); free(first); free(second);
    return unresolved;
}
