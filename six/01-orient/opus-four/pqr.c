// Classify graphs (graph6 of G on stdin) by:
//   A   : some degree-2 vertex has nonadjacent neighbours (Theorem A applies)
//   PQR : there are disjoint P,Q with (i) P x Q complete in G, (ii) P and Q
//         dominating in G, (iii) every (p,q) has a common neighbour outside P u Q.
// Usage: pqr [--print-bad] [--print-all]
// Prints summary to stderr; with --print-bad prints graphs that are neither A nor PQR.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXN 24
typedef uint32_t set;
static int n;
static set adj[MAXN], S[MAXN], full;

static int decode(const char *s) {
    n = s[0] - 63;
    if (n < 1 || n > MAXN) return 0;
    for (int i = 0; i < n; i++) adj[i] = 0;
    int k = 0;
    for (int j = 1; j < n; j++)
        for (int i = 0; i < j; i++, k++) {
            int b = (s[1 + k / 6] - 63) >> (5 - k % 6) & 1;
            if (b) { adj[i] |= 1u << j; adj[j] |= 1u << i; }
        }
    full = (n == 32) ? 0xffffffffu : ((1u << n) - 1);
    for (int i = 0; i < n; i++) S[i] = full & ~adj[i] & ~(1u << i);
    return 1;
}

#define MAXD 20000
static set D[MAXD];
static int nd;
// enumerate minimal sets P with intersection of S[p] empty; vertices increasing.
static void rec(int start, set P, set I) {
    if (nd >= MAXD) return;
    if (P && I == 0) {
        // minimality: removing any p must make the intersection nonempty
        for (set t = P; t; t &= t - 1) {
            int p = __builtin_ctz(t);
            set J = full;
            for (set u = P & ~(1u << p); u; u &= u - 1) J &= S[__builtin_ctz(u)];
            if (J == 0) return;
        }
        D[nd++] = P;
        return;
    }
    for (int v = start; v < n; v++) {
        set I2 = P ? (I & S[v]) : S[v];
        if (P && I2 == I) continue; // v redundant
        rec(v + 1, P | (1u << v), I2);
    }
}

static int pcount(set x) { return __builtin_popcount(x); }

static set bestP, bestQ;
static int has_pqr(void) {
    nd = 0;
    rec(0, 0, full);
    for (int a = 0; a < nd; a++) {
        set P = D[a];
        set J = full;
        for (set t = P; t; t &= t - 1) J &= adj[__builtin_ctz(t)];
        for (int b = 0; b < nd; b++) {
            set Q = D[b];
            if (Q & ~J) continue; // also gives disjointness since J excludes P
            set R = full & ~P & ~Q;
            int ok = 1;
            for (set t = P; t && ok; t &= t - 1) {
                int p = __builtin_ctz(t);
                for (set u = Q; u; u &= u - 1) {
                    int q = __builtin_ctz(u);
                    if (!(adj[p] & adj[q] & R)) { ok = 0; break; }
                }
            }
            if (ok) { bestP = P; bestQ = Q; return 1; }
        }
    }
    return 0;
}

static int thmA(void) {
    for (int v = 0; v < n; v++)
        if (pcount(adj[v]) == 2) {
            int p = __builtin_ctz(adj[v]);
            int q = 31 - __builtin_clz(adj[v]);
            if (!(adj[p] >> q & 1)) return 1;
        }
    return 0;
}

int main(int argc, char **argv) {
    int print_bad = 0, print_all = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--print-bad")) print_bad = 1;
        if (!strcmp(argv[i], "--print-all")) print_all = 1;
    }
    char line[256];
    long tot = 0, cA = 0, cP = 0, cBad = 0, cBoth = 0, maxnd = 0;
    while (fgets(line, sizeof line, stdin)) {
        line[strcspn(line, "\r\n")] = 0;
        if (!line[0]) continue;
        if (!decode(line)) { fprintf(stderr, "bad line %s\n", line); return 1; }
        tot++;
        int a = thmA();
        int p = has_pqr();
        if (nd > maxnd) maxnd = nd;
        if (a) cA++;
        if (p) cP++;
        if (a && p) cBoth++;
        if (!a && !p) { cBad++; if (print_bad) printf("%s\n", line); }
        if (print_all) printf("%s A=%d PQR=%d P=%x Q=%x\n", line, a, p, p ? bestP : 0, p ? bestQ : 0);
    }
    fprintf(stderr, "total=%ld A=%ld PQR=%ld both=%ld neither=%ld maxminimaldom=%ld\n",
            tot, cA, cP, cBoth, cBad, maxnd);
    return 0;
}
