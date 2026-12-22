/*
 * sigsieve.c  --  segmented exact sieve of sigma(n); finds ALL (n,h,k) with
 *     sigma(n+h) = k*sigma(n),  1<=n<=N,  1<=h<=H,  k integer >= 1.
 *
 * Exactness: n < 2^32, sigma(m) < 2^53 for every m below ~1e13, so every
 * intermediate product is an integer < 2^53 and is exact in IEEE double.
 * Test r = s2/s1 : if s2 = k*s1 exactly then r == k exactly (correct rounding);
 * if s2/s1 is a non-integer, its distance to the nearest integer is >= 1/s1 >= 2^-36,
 * far above the 2^-53*k rounding error, so r cannot be an integer.  Hits are
 * additionally re-checked in 64-bit integer arithmetic (s2 == k*s1) before output.
 * Independent re-verification of every reported hit is done in verify_hits.py.
 *
 * usage: sigsieve N H outfile [Nstart]
 * output lines: "h k n"
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>

#define SEG (1u<<21)

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s N H out [start]\n", argv[0]); return 1; }
    uint64_t N = strtoull(argv[1], 0, 10);
    int H = atoi(argv[2]);
    FILE *fo = fopen(argv[3], "w");
    uint64_t start = (argc > 4) ? strtoull(argv[4], 0, 10) : 1;
    if (N + H >= 4000000000ULL) { fprintf(stderr, "N too large for 32-bit remainders\n"); return 1; }
    uint32_t lim = (uint32_t)sqrt((double)(N + H)) + 2;
    /* primes up to lim */
    char *comp = calloc(lim + 1, 1);
    uint32_t *pr = malloc(sizeof(uint32_t) * (lim / 2 + 10));
    int np = 0;
    for (uint32_t i = 2; i <= lim; i++) {
        if (!comp[i]) { pr[np++] = i; for (uint64_t j = (uint64_t)i * i; j <= lim; j += i) comp[j] = 1; }
    }
    double *sig = malloc(sizeof(double) * (SEG + H + 8));
    uint32_t *rem = malloc(sizeof(uint32_t) * (SEG + H + 8));
    /* counters: cnt[h][k] for k<=KMAX */
    #define KMAX 64
    static uint64_t cnt[200][KMAX + 1];
    uint64_t total_hits = 0;
    for (uint64_t lo = start; lo <= N; lo += SEG) {
        uint64_t len = SEG + H;           /* sigma for lo .. lo+len-1 */
        uint64_t top = lo + len - 1;
        for (uint64_t i = 0; i < len; i++) { rem[i] = (uint32_t)(lo + i); sig[i] = 1.0; }
        for (int ip = 0; ip < np; ip++) {
            uint64_t p = pr[ip];
            if (p * p > top) break;
            uint64_t first = ((lo + p - 1) / p) * p;
            for (uint64_t m = first; m <= top; m += p) {
                uint64_t i = m - lo;
                uint32_t r = rem[i] / (uint32_t)p;
                double t = 1.0 + (double)p;
                uint64_t pw = p;
                while (r % (uint32_t)p == 0) { r /= (uint32_t)p; pw *= p; t += (double)pw; }
                rem[i] = r;
                sig[i] *= t;
            }
        }
        for (uint64_t i = 0; i < len; i++) if (rem[i] > 1) sig[i] *= (1.0 + (double)rem[i]);
        /* check */
        uint64_t lim_n = (lo + SEG - 1 < N) ? SEG : (N - lo + 1);
        for (uint64_t i = 0; i < lim_n; i++) {
            double s1 = sig[i];
            for (int h = 1; h <= H; h++) {
                double r = sig[i + h] / s1;
                double fr = floor(r);
                if (r == fr) {
                    uint64_t S1 = (uint64_t)s1, S2 = (uint64_t)sig[i + h], k = (uint64_t)fr;
                    if (S2 == k * S1) {
                        fprintf(fo, "%d %llu %llu\n", h, (unsigned long long)k, (unsigned long long)(lo + i));
                        if (k <= KMAX) cnt[h][k]++;
                        total_hits++;
                    }
                }
            }
        }
    }
    fclose(fo);
    fprintf(stderr, "done N=%llu H=%d hits=%llu\n", (unsigned long long)N, H, (unsigned long long)total_hits);
    return 0;
}
