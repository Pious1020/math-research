/*
 * ratios.c -- find all (A,B,k) with  sigma(B)*A = k*sigma(A)*B   (i.e. I(B) = k*I(A)),
 *             A <= AMAX, B <= BMAX, 2 <= k <= KMAX   (k=1 also for B <= BMAX1).
 * Exact: sigma < 2^53 (B < 4e9), integer gcd/compare on uint64.
 * usage: ratios AMAX BMAX KMAX BMAX1 out
 * output lines: "A B k"
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>

#define SEG (1u<<21)
typedef struct { uint64_t num, den; uint32_t A; uint32_t k; } ent;

static uint64_t gcd64(uint64_t a, uint64_t b) { while (b) { uint64_t t = a % b; a = b; b = t; } return a; }
static int cmp(const void *x, const void *y) {
    const ent *a = x, *b = y;
    if (a->den != b->den) return a->den < b->den ? -1 : 1;
    if (a->num != b->num) return a->num < b->num ? -1 : 1;
    if (a->A != b->A) return a->A < b->A ? -1 : 1;
    return a->k < b->k ? -1 : (a->k > b->k);
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage\n"); return 1; }
    uint32_t AMAX = atoi(argv[1]); uint64_t BMAX = strtoull(argv[2], 0, 10);
    int KMAX = atoi(argv[3]); uint64_t BMAX1 = strtoull(argv[4], 0, 10);
    FILE *fo = fopen(argv[5], "w");
    /* sigma of A <= AMAX by simple sieve */
    uint64_t *sa = calloc(AMAX + 1, sizeof(uint64_t));
    for (uint32_t d = 1; d <= AMAX; d++) for (uint32_t m = d; m <= AMAX; m += d) sa[m] += d;
    size_t ne = 0, cap = (size_t)AMAX * KMAX + 10;
    ent *E = malloc(cap * sizeof(ent));
    for (uint32_t A = 1; A <= AMAX; A++)
        for (int k = 1; k <= KMAX; k++) {
            uint64_t num = (uint64_t)k * sa[A], den = A, g = gcd64(num, den);
            E[ne].num = num / g; E[ne].den = den / g; E[ne].A = A; E[ne].k = k; ne++;
        }
    qsort(E, ne, sizeof(ent), cmp);
    uint32_t lim = (uint32_t)sqrt((double)BMAX) + 2;
    char *comp = calloc(lim + 1, 1);
    uint32_t *pr = malloc(sizeof(uint32_t) * (lim / 2 + 10)); int np = 0;
    for (uint32_t i = 2; i <= lim; i++) if (!comp[i]) { pr[np++] = i; for (uint64_t j = (uint64_t)i * i; j <= lim; j += i) comp[j] = 1; }
    double *sig = malloc(sizeof(double) * SEG);
    uint32_t *rem = malloc(sizeof(uint32_t) * SEG);
    uint64_t found = 0;
    for (uint64_t lo = 1; lo <= BMAX; lo += SEG) {
        uint64_t len = SEG; if (lo + len - 1 > BMAX) len = BMAX - lo + 1;
        uint64_t top = lo + len - 1;
        for (uint64_t i = 0; i < len; i++) { rem[i] = (uint32_t)(lo + i); sig[i] = 1.0; }
        for (int ip = 0; ip < np; ip++) {
            uint64_t p = pr[ip]; if (p * p > top) break;
            uint64_t first = ((lo + p - 1) / p) * p;
            for (uint64_t m = first; m <= top; m += p) {
                uint64_t i = m - lo; uint32_t r = rem[i] / (uint32_t)p;
                double t = 1.0 + (double)p; uint64_t pw = p;
                while (r % (uint32_t)p == 0) { r /= (uint32_t)p; pw *= p; t += (double)pw; }
                rem[i] = r; sig[i] *= t;
            }
        }
        for (uint64_t i = 0; i < len; i++) if (rem[i] > 1) sig[i] *= (1.0 + (double)rem[i]);
        for (uint64_t i = 0; i < len; i++) {
            uint64_t B = lo + i, s = (uint64_t)sig[i];
            int need_k1 = (B <= BMAX1);
            if (!need_k1 && s < 2 * B) continue;       /* I(B) >= k*I(A) >= 2 */
            uint64_t g = gcd64(s, B), den = B / g, num = s / g;
            if (den > AMAX) continue;
            /* binary search first entry with (den,num) */
            size_t L = 0, R = ne;
            while (L < R) { size_t M = (L + R) / 2;
                if (E[M].den < den || (E[M].den == den && E[M].num < num)) L = M + 1; else R = M; }
            for (size_t j = L; j < ne && E[j].den == den && E[j].num == num; j++) {
                if (E[j].k == 1 && !need_k1) continue;
                if (E[j].k == 1 && E[j].A == B) continue;   /* trivial A=B handled separately */
                fprintf(fo, "%u %llu %u\n", E[j].A, (unsigned long long)B, E[j].k);
                found++;
            }
        }
    }
    fclose(fo);
    fprintf(stderr, "found %llu pairs\n", (unsigned long long)found);
    return 0;
}
