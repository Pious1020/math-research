/* Exhaustive classification, k=2, h=m: zero-free multisets of size m over C_m.
 *   normal(S)  : exists unit u with sum_i (u*x_i mod m) <= 2m-1
 *   two(S)     : S has two disjoint nonempty zero-sum subsequences (nu>=2)
 * Checks:   normal => !two          (sufficiency of Thm 1 form)
 * Reports:  non-normal && !two      (the exceptions), with full list on request.
 * Usage: enum_k2 m [print]      (print=1: list every exception multiset)
 * Method for two(S): bitset DP over (sumA, flags) -> mask of reachable sumB.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static int m;
static int cnt[64];           /* cnt[x] for x=1..m-1 */
static int units[64], nunits;
static uint32_t FULL;

static inline uint32_t rotl(uint32_t v, int s) { /* rotate within m bits */
    s %= m; if (!s) return v;
    return ((v << s) | (v >> (m - s))) & FULL;
}

static int two(void) {
    /* dp[a][fl] : mask over sB ; fl bit0 = A nonempty, bit1 = B nonempty */
    uint32_t dp[32][4], nd[32][4];
    memset(dp, 0, sizeof dp);
    dp[0][0] = 1u;
    for (int x = 1; x < m; x++) {
        for (int c = 0; c < cnt[x]; c++) {
            for (int a = 0; a < m; a++) for (int f = 0; f < 4; f++) nd[a][f] = dp[a][f];
            for (int a = 0; a < m; a++) for (int f = 0; f < 4; f++) {
                uint32_t v = dp[a][f];
                if (!v) continue;
                int a2 = a + x; if (a2 >= m) a2 -= m;
                nd[a2][f | 1] |= v;                 /* put in A */
                nd[a][f | 2] |= rotl(v, x);         /* put in B */
            }
            memcpy(dp, nd, sizeof dp);
        }
    }
    return (dp[0][3] & 1u) != 0;
}

static int normal(void) {
    for (int ui = 0; ui < nunits; ui++) {
        int u = units[ui]; long w = 0;
        for (int x = 1; x < m; x++) if (cnt[x]) w += (long)cnt[x] * ((u * x) % m);
        if (w <= 2L * m - 1) return 1;
    }
    return 0;
}

static long total = 0, nnormal = 0, nexc = 0, nviol_suff = 0, ntwo_nonnormal = 0;
static int doprint = 0;

static int gcd(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }

static void visit(void) {
    total++;
    int nm = normal();
    int tw = two();
    if (nm) {
        nnormal++;
        if (tw) { nviol_suff++; printf("VIOLATION normal but two disjoint zero-sums\n"); }
    } else {
        if (tw) ntwo_nonnormal++;
        else {
            nexc++;
            if (doprint) {
                printf("EXC");
                for (int x = 1; x < m; x++) if (cnt[x]) printf(" %d^%d", x, cnt[x]);
                printf("\n");
            }
        }
    }
}

static void rec(int x, int left) {
    if (x == m - 1) { cnt[x] = left; visit(); cnt[x] = 0; return; }
    for (int c = 0; c <= left; c++) { cnt[x] = c; rec(x + 1, left - c); }
    cnt[x] = 0;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: enum_k2 m [print]\n"); return 1; }
    m = atoi(argv[1]);
    if (argc > 2) doprint = atoi(argv[2]);
    FULL = (m >= 32) ? 0xffffffffu : ((1u << m) - 1u);
    nunits = 0;
    for (int u = 1; u < m; u++) if (gcd(u, m) == 1) units[nunits++] = u;
    if (m == 2) { /* units: 1 */ }
    memset(cnt, 0, sizeof cnt);
    rec(1, m);
    printf("m=%d total=%ld normal=%ld nonnormal_with_two=%ld EXCEPTIONS(non-normal, nu=1)=%ld violations(normal but nu>=2)=%ld\n",
           m, total, nnormal, ntwo_nonnormal, nexc, nviol_suff);
    return 0;
}
