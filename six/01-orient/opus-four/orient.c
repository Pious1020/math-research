// Search for, and independently verify, an orientation of G with
//   (1) every ordered pair joined by a directed path of length <= d, and
//   (2) every marked vertex (complement degree <= T) on a directed cycle of length <= L.
// Input: graph6 of the COMPLEMENT F (default) or of G (--g), one per line.
// Class filter: min degree of G >= 2 and |E(F)| <= emax (given), else skipped.
// Output per graph (with --cert): "<g6-of-input> <hexmask>" where bit e of the mask
// reverses the e-th edge of G (edges in graph6 column order: j=1..n-1, i<j) from i->j to j->i.
// Usage: orient -d D -T T -L L -emax E [--g] [--cert]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXN 16
typedef uint32_t set;
static int n, m, d = 4, T = 6, L = 4, emax = 1000, isG = 0, cert = 0, attempts = 400;
static set adj[MAXN], full;
static int eu[MAXN * MAXN], ev[MAXN * MAXN], deg[MAXN], c[MAXN];
static char line[256];
static uint64_t rng = 88172645463325252ULL;
static uint64_t draw(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
static int pc(set x) { return __builtin_popcount(x); }

static int decode(const char *s) {
    n = s[0] - 63;
    if (n < 2 || n > MAXN) return 0;
    for (int i = 0; i < n; i++) adj[i] = 0;
    int k = 0;
    for (int j = 1; j < n; j++)
        for (int i = 0; i < j; i++, k++) {
            int b = (s[1 + k / 6] - 63) >> (5 - k % 6) & 1;
            if (b) { adj[i] |= 1u << j; adj[j] |= 1u << i; }
        }
    full = (1u << n) - 1;
    if (!isG) for (int i = 0; i < n; i++) adj[i] = full & ~adj[i] & ~(1u << i);
    m = 0;
    for (int j = 1; j < n; j++) for (int i = 0; i < j; i++) if (adj[i] >> j & 1) { eu[m] = i; ev[m] = j; m++; }
    for (int i = 0; i < n; i++) { deg[i] = pc(adj[i]); c[i] = n - 1 - deg[i]; }
    return 1;
}
static inline set ext(const set *a, set x) { set y = 0; for (; x; x &= x - 1) y |= a[__builtin_ctz(x)]; return y; }
static set marked;
static int penalty(const set *a) {
    int e = 0;
    for (int i = 0; i < n; i++) {
        set ball = (1u << i) | a[i], fr = a[i];
        set w[6]; w[1] = a[i];
        for (int t = 2; t <= (d > L ? d : L); t++) { fr = ext(a, fr); w[t] = fr; if (t <= d) ball |= fr; }
        e += pc(full & ~ball);
        if (marked >> i & 1) {
            int ok = 0;
            for (int t = 3; t <= L; t++) if (w[t] >> i & 1) ok = 1;
            if (!ok) e += 2;
        }
    }
    return e;
}
// Independent verification by BFS and explicit cycle enumeration.
static int verify(const set *a) {
    for (int k = 0; k < m; k++) {
        int i = eu[k], j = ev[k];
        if (((a[i] >> j) & 1) + ((a[j] >> i) & 1) != 1) return 0;
    }
    for (int i = 0; i < n; i++) if (a[i] & ~adj[i]) return 0;
    for (int s = 0; s < n; s++) {
        int dist[MAXN]; for (int t = 0; t < n; t++) dist[t] = -1;
        int q[MAXN], h = 0, tl = 0; q[tl++] = s; dist[s] = 0;
        while (h < tl) { int u = q[h++]; for (int v = 0; v < n; v++) if ((a[u] >> v & 1) && dist[v] < 0) { dist[v] = dist[u] + 1; q[tl++] = v; } }
        for (int t = 0; t < n; t++) if (dist[t] < 0 || dist[t] > d) return 0;
        if (marked >> s & 1) {
            int ok = 0;
            for (int x = 0; x < n && !ok; x++) if (a[s] >> x & 1)
                for (int y = 0; y < n && !ok; y++) if (a[x] >> y & 1) {
                    if (y != s && (a[y] >> s & 1) && L >= 3) ok = 1;
                    for (int z = 0; z < n && !ok && L >= 4; z++)
                        if ((a[y] >> z & 1) && z != s && z != x && y != s && (a[z] >> s & 1)) ok = 1;
                }
            if (!ok) return 0;
        }
    }
    return 1;
}
static uint64_t mask_of(const set *a) {
    uint64_t h = 0;
    for (int k = 0; k < m; k++) if (a[ev[k]] >> eu[k] & 1) h |= 1ULL << k;
    return h;
}
int main(int argc, char **argv) {
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-d")) d = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-T")) T = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-L")) L = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-emax")) emax = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--g")) isG = 1;
        else if (!strcmp(argv[i], "--cert")) cert = 1;
        else if (!strcmp(argv[i], "-A")) attempts = atoi(argv[++i]);
    }
    long tot = 0, skip = 0, fail = 0;
    while (fgets(line, sizeof line, stdin)) {
        line[strcspn(line, "\r\n")] = 0;
        if (!line[0]) continue;
        if (!decode(line)) { fprintf(stderr, "bad input\n"); return 1; }
        if (m > 64) { fprintf(stderr, "too many edges\n"); return 1; }
        int md = 99; for (int i = 0; i < n; i++) if (deg[i] < md) md = deg[i];
        int nF = n * (n - 1) / 2 - m;
        if (md < 2 || nF > emax) { skip++; continue; }
        tot++;
        marked = 0; for (int i = 0; i < n; i++) if (c[i] <= T) marked |= 1u << i;
        int found = 0;
        set a[MAXN];
        for (int attempt = 0; attempt < attempts && !found; attempt++) {
            for (int i = 0; i < n; i++) a[i] = 0;
            for (int k = 0; k < m; k++) { int s = eu[k], t = ev[k]; if (draw() & 1) { int x = s; s = t; t = x; } a[s] |= 1u << t; }
            int z = penalty(a);
            for (int it = 0; z > 0 && it < 3000; it++) {
                int k = draw() % m; int s = eu[k], t = ev[k];
                a[s] ^= 1u << t; a[t] ^= 1u << s;
                int y = penalty(a);
                if (y <= z || draw() % 100 < 2) z = y;
                else { a[s] ^= 1u << t; a[t] ^= 1u << s; }
            }
            if (z == 0) {
                if (!verify(a)) { fprintf(stderr, "INTERNAL: penalty 0 but verify failed %s\n", line); return 1; }
                found = 1;
            }
        }
        if (!found) { fail++; printf("FAIL %s\n", line); fflush(stdout); continue; }
        if (cert) printf("%s %llx\n", line, (unsigned long long)mask_of(a));
    }
    fprintf(stderr, "d=%d T=%d L=%d emax=%d total=%ld skipped=%ld fail=%ld\n", d, T, L, emax, tot, skip, fail);
    return fail ? 3 : 0;
}
