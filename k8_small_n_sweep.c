/*
 * k8_small_n_sweep.c
 * ==================
 * Standalone, zero-dependency, exact 256-bit (4 x uint64_t) direct LCM sweep
 * for Erdos Problem #677 at k = 8:
 *   L_8(n) = lcm(n+1, n+2, ..., n+8).
 *
 * Searches all 1 <= n <= N and all n < m <= M_max = ceil(5040^(1/8) * (N + 8)) + 16
 * for ALL pairs (m, n) with L_8(m) = L_8(n), reporting:
 *   - Every overlapping collision (1 <= m - n <= 7),
 *   - Every disjoint collision (m - n >= 8).
 *
 * Overflow Proof (valid for all N <= 10^8, M_max <= 290,271,152):
 *   - Every factor a = m + j <= M_max + 8 = 290,271,160 < 2^29.
 *   - In u256_mod_u64(L, a): remainder r < a < 2^29, so
 *         ((__uint128_t)r << 64) | L.w[i] < 2^(29 + 64) = 2^93 < 2^128.
 *   - In u256_mul_u64(L, mult): mult <= a < 2^29, carry < 2^29, so
 *         (__uint128_t)L.w[i] * mult + carry < 2^93 < 2^128.
 *   - Final L_8(m) <= (M_max + 8)^8 / 48 < 2^220 < 2^256 (carry-out == 0).
 *   - Hash table stores n in [1, N] as uint32_t (N <= 10^8 < 2^27 < 2^32).
 *
 * Build: gcc -O3 -Wall -Wextra -Werror k8_small_n_sweep.c -lm -o k8_small_n_sweep
 * Usage: ./k8_small_n_sweep <N>
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <assert.h>

typedef struct {
    uint64_t w[4]; /* little-endian: w[0] + w[1]*2^64 + w[2]*2^128 + w[3]*2^192 */
} u256;

static inline uint64_t gcd64(uint64_t a, uint64_t b) {
    while (b != 0) {
        uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static inline uint64_t u256_mod_u64(u256 x, uint64_t d) {
    uint64_t r = 0;
    for (int i = 3; i >= 0; i--) {
        __uint128_t cur = ((__uint128_t)r << 64) | x.w[i];
        r = (uint64_t)(cur % d);
    }
    return r;
}

static inline u256 u256_mul_u64(u256 x, uint64_t m) {
    u256 out;
    uint64_t carry = 0;
    for (int i = 0; i < 4; i++) {
        __uint128_t prod = (__uint128_t)x.w[i] * m + carry;
        out.w[i] = (uint64_t)prod;
        carry = (uint64_t)(prod >> 64);
    }
    assert(carry == 0);
    return out;
}

static inline int u256_eq(u256 a, u256 b) {
    return a.w[0] == b.w[0] && a.w[1] == b.w[1] && a.w[2] == b.w[2] && a.w[3] == b.w[3];
}

static inline u256 compute_L8(uint64_t n) {
    u256 L = {{ n + 1, 0, 0, 0 }};
    for (uint64_t j = 2; j <= 8; j++) {
        uint64_t a = n + j;
        uint64_t r = u256_mod_u64(L, a);
        uint64_t g = gcd64(a, r);
        uint64_t mult = a / g;
        if (mult > 1) {
            L = u256_mul_u64(L, mult);
        }
    }
    return L;
}

static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline uint64_t hash_u256(u256 x) {
    uint64_t h = splitmix64(x.w[0]);
    h ^= splitmix64(x.w[1] + 0x517cc1b727220a95ULL);
    h ^= splitmix64(x.w[2] + 0x9e3779b97f4a7c15ULL);
    h ^= splitmix64(x.w[3] + 0xbf58476d1ce4e5b9ULL);
    return h;
}

typedef struct {
    u256 val;
    uint32_t n; /* 0 = empty slot; stores n in [1, N] */
} Slot;

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <N>\n", argv[0]);
        return 1;
    }
    uint64_t N = (uint64_t)strtoull(argv[1], NULL, 10);
    assert(N >= 1 && N <= 100000000ULL);

    /* Conservative upper bound M_max using 5040^(1/8) > 105^(1/8) */
    uint64_t M_max = (uint64_t)ceil(pow(5040.0, 1.0 / 8.0) * (double)(N + 8)) + 16;

    /* Power-of-two open-addressing hash table with load factor <= 0.5 */
    size_t cap = 1;
    while (cap < (size_t)N * 2 + 16) cap <<= 1;
    size_t mask = cap - 1;
    Slot *table = (Slot *)calloc(cap, sizeof(Slot));
    if (!table) {
        fprintf(stderr, "Out of memory allocating %zu slots\n", cap);
        return 2;
    }

    uint64_t overlap_count = 0;
    uint64_t disjoint_count = 0;

    /* Phase 1: Insert all n in [1, N], checking against already-inserted smaller n */
    for (uint64_t n = 1; n <= N; n++) {
        u256 L = compute_L8(n);
        size_t idx = (size_t)(hash_u256(L) & mask);
        while (table[idx].n != 0) {
            if (u256_eq(table[idx].val, L)) {
                uint64_t prev = table[idx].n;
                if (n - prev <= 7) {
                    overlap_count++;
                    printf("OVERLAP (m=%llu, n=%llu) L8=%llu\n",
                           (unsigned long long)n, (unsigned long long)prev,
                           (unsigned long long)L.w[0]);
                } else {
                    disjoint_count++;
                    printf("DISJOINT (m=%llu, n=%llu)\n",
                           (unsigned long long)n, (unsigned long long)prev);
                }
            }
            idx = (idx + 1) & mask;
        }
        table[idx].val = L;
        table[idx].n = (uint32_t)n;
    }

    /* Phase 2: Probe all m in (N, M_max] against table of n in [1, N] */
    for (uint64_t m = N + 1; m <= M_max; m++) {
        u256 L = compute_L8(m);
        size_t idx = (size_t)(hash_u256(L) & mask);
        while (table[idx].n != 0) {
            if (u256_eq(table[idx].val, L)) {
                uint64_t prev = table[idx].n;
                if (m - prev <= 7) {
                    overlap_count++;
                    printf("OVERLAP (m=%llu, n=%llu)\n",
                           (unsigned long long)m, (unsigned long long)prev);
                } else {
                    disjoint_count++;
                    printf("DISJOINT (m=%llu, n=%llu)\n",
                           (unsigned long long)m, (unsigned long long)prev);
                }
            }
            idx = (idx + 1) & mask;
        }
    }

    printf("SUMMARY N=%llu M_max=%llu overlap=%llu disjoint=%llu\n",
           (unsigned long long)N, (unsigned long long)M_max,
           (unsigned long long)overlap_count, (unsigned long long)disjoint_count);

    free(table);
    return (disjoint_count == 0) ? 0 : 3;
}
