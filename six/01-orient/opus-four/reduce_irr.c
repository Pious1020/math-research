// Reads graph6 of the COMPLEMENT F (or of G with --g) and checks which induction
// reductions apply. Class: Delta(F) <= n-3, |E(F)| <= 3n-11.
//   A    : degree-2 vertex (in G) with nonadjacent neighbours (Theorem A).
//   R1p  : degree-2 vertex in a triangle, |E(F)| <= 3n-12, both neighbours deg>=3.
//   PQR  : disjoint dominating P,Q, P x Q complete, cross pairs have common nbr in R.
//   R2   : contraction u,v -> z (N(z)=N(u)&N(v)) with i+s >= |E(F)|-(3(n-1)-11),
//          c_z <= T, z of degree >= 2, no degree-2 vertex adjacent to exactly one.
// Usage: reduce [--g] [-T t] [--print-bad]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXN 24
typedef uint32_t set;
static int n, nF;
static set adj[MAXN], S[MAXN], full;
static int deg[MAXN], c[MAXN];
static int T = 6;

static int pc(set x) { return __builtin_popcount(x); }

static int decode(const char *s, int isG) {
    n = s[0] - 63;
    if (n < 1 || n > MAXN) return 0;
    for (int i = 0; i < n; i++) adj[i] = 0;
    int k = 0;
    for (int j = 1; j < n; j++)
        for (int i = 0; i < j; i++, k++) {
            int b = (s[1 + k / 6] - 63) >> (5 - k % 6) & 1;
            if (b) { adj[i] |= 1u << j; adj[j] |= 1u << i; }
        }
    full = (1u << n) - 1;
    for (int i = 0; i < n; i++) {
        if (!isG) adj[i] = full & ~adj[i] & ~(1u << i);
        S[i] = full & ~adj[i] & ~(1u << i);
        deg[i] = pc(adj[i]); c[i] = pc(S[i]);
    }
    nF = 0; for (int i = 0; i < n; i++) nF += c[i]; nF /= 2;
    return 1;
}

#define MAXD 50000
static set D[MAXD];
static int nd, overflow;
static void rec(int start, set P, set I) {
    if (nd >= MAXD) { overflow = 1; return; }
    if (P && I == 0) {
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
        if (P && I2 == I) continue;
        rec(v + 1, P | (1u << v), I2);
    }
}
static set wP, wQ;
static int has_pqr(void) {
    nd = 0; overflow = 0;
    rec(0, 0, full);
    if (overflow) { fprintf(stderr, "overflow\n"); exit(1); }
    for (int a = 0; a < nd; a++) {
        set P = D[a], J = full;
        for (set t = P; t; t &= t - 1) J &= adj[__builtin_ctz(t)];
        for (int b = 0; b < nd; b++) {
            set Q = D[b];
            if (Q & ~J) continue;
            set R = full & ~P & ~Q;
            int ok = 1;
            for (set t = P; t && ok; t &= t - 1) {
                int p = __builtin_ctz(t);
                for (set u = Q; u; u &= u - 1)
                    if (!(adj[p] & adj[__builtin_ctz(u)] & R)) { ok = 0; break; }
            }
            if (ok) { wP = P; wQ = Q; return 1; }
        }
    }
    return 0;
}
// Hub scheme: vertex h, partition N(h)=A u B with every a having a B-nbr,
// every b an A-nbr, every s in S_h nbrs in both A and B.
static int hub_ok(int h, set A, set B) {
    for (set t = A; t; t &= t - 1) if (!(adj[__builtin_ctz(t)] & B)) return 0;
    for (set t = B; t; t &= t - 1) if (!(adj[__builtin_ctz(t)] & A)) return 0;
    for (set t = S[h]; t; t &= t - 1) { int s = __builtin_ctz(t); if (!(adj[s] & A) || !(adj[s] & B)) return 0; }
    return 1;
}
static uint64_t hrng = 0x9E3779B97F4A7C15ULL;
static uint64_t hdraw(void) { hrng ^= hrng << 13; hrng ^= hrng >> 7; hrng ^= hrng << 17; return hrng; }
static int hubH, hubA;
static int has_hub(void) {
    for (int h = 0; h < n; h++) {
        set N = adj[h];
        // quick necessary checks
        int bad = 0;
        for (set t = N; t; t &= t - 1) if (!(adj[__builtin_ctz(t)] & N)) { bad = 1; break; }
        if (bad) continue;
        for (set t = S[h]; t; t &= t - 1) if (pc(adj[__builtin_ctz(t)] & N) < 2) { bad = 1; break; }
        if (bad) continue;
        for (int r = 0; r < 30; r++) {
            set A = (set)hdraw() & N;
            if (hub_ok(h, A, N & ~A)) { hubH = h; hubA = A; return 1; }
        }
        // exhaustive over subsets of N containing the lowest vertex (symmetry)
        int k = pc(N);
        int idx[MAXN], m = 0;
        for (set t = N; t; t &= t - 1) idx[m++] = __builtin_ctz(t);
        for (uint32_t mask = 0; mask < (1u << (k - 1)); mask++) {
            set A = 1u << idx[0];
            for (int j = 1; j < k; j++) if (mask >> (j - 1) & 1) A |= 1u << idx[j];
            if (hub_ok(h, A, N & ~A)) { hubH = h; hubA = A; return 1; }
        }
    }
    return 0;
}
static int thmA(void) {
    for (int v = 0; v < n; v++)
        if (deg[v] == 2) {
            int p = __builtin_ctz(adj[v]), q = 31 - __builtin_clz(adj[v]);
            if (!(adj[p] >> q & 1)) return 1;
        }
    return 0;
}
static int r1p(void) {
    if (nF > 3 * n - 12) return 0;
    for (int v = 0; v < n; v++)
        if (deg[v] == 2) {
            int p = __builtin_ctz(adj[v]), q = 31 - __builtin_clz(adj[v]);
            if ((adj[p] >> q & 1) && deg[p] >= 3 && deg[q] >= 3) return 1;
        }
    return 0;
}
// I2: x degree 2 with adjacent nbrs a,b; w != x adjacent to a,b; delete {x,w};
// need |E(F)|-c_x-c_w+[xw in F] <= 2(n-2)-7 and delta(G-{x,w})>=2.
static int i2(void) {
    for (int x = 0; x < n; x++) {
        if (deg[x] != 2) continue;
        int a = __builtin_ctz(adj[x]), b = 31 - __builtin_clz(adj[x]);
        if (!(adj[a] >> b & 1)) continue;
        set W = adj[a] & adj[b] & ~(1u << x);
        for (; W; W &= W - 1) {
            int w = __builtin_ctz(W);
            int xw = (S[x] >> w) & 1;
            if (nF - c[x] - c[w] + xw > 2 * (n - 2) - 7) continue;
            set X = (1u << x) | (1u << w);
            int ok = 1;
            for (int v = 0; v < n && ok; v++) {
                if (X >> v & 1) continue;
                if (pc(adj[v] & ~X) < 2) ok = 0;
            }
            if (ok) return 1;
        }
    }
    return 0;
}
// Ik: delete X (|X|<=3) with common edge ab in G-X, X subset N(a)&N(b),
// |E(F_{G-X})| <= 2(n-k)-7, delta(G-X)>=2, and every v outside X u {a,b}
// with c_v - |S_v & X| >= 6 is excluded (marking needs c' <= 5).
static int ik_try(set X, int k) {
    int eFX = 0;
    int sumc = 0;
    for (set t = X; t; t &= t - 1) { int x = __builtin_ctz(t); sumc += c[x]; eFX += pc(S[x] & X); }
    eFX /= 2;
    if (nF - sumc + eFX > 2 * (n - k) - 7) return 0;
    if (n - k < 7) return 0;
    for (int v = 0; v < n; v++) if (!(X >> v & 1) && pc(adj[v] & ~X) < 2) return 0;
    set common = full & ~X;
    for (set t = X; t; t &= t - 1) common &= adj[__builtin_ctz(t)];
    for (set t = common; t; t &= t - 1) {
        int a = __builtin_ctz(t);
        for (set u = common & adj[a] & ~((2u << a) - 1); u; u &= u - 1) {
            int b = __builtin_ctz(u);
            int ok = 1;
            for (int v = 0; v < n && ok; v++) {
                if ((X >> v & 1) || v == a || v == b) continue;
                if (c[v] - pc(S[v] & X) >= 6 && c[v] <= 6) ok = 0;
            }
            if (ok) return 1;
        }
    }
    return 0;
}
static int ik(void) {
    for (int x = 0; x < n; x++) {
        if (ik_try(1u << x, 1)) return 1;
        for (int y = x + 1; y < n; y++) {
            if (ik_try((1u << x) | (1u << y), 2)) return 1;
            for (int z = y + 1; z < n; z++)
                if (ik_try((1u << x) | (1u << y) | (1u << z), 3)) return 1;
        }
    }
    return 0;
}
static int pendant(void) {
    for (int x = 0; x < n; x++) {
        if (deg[x] != 2) continue;
        int a = __builtin_ctz(adj[x]), b = 31 - __builtin_clz(adj[x]);
        if (!(adj[a] >> b & 1)) continue;
        if (deg[a] == 2 || deg[b] == 2) return 1;
    }
    return 0;
}
static int r2(void) {
    int need = nF - (3 * (n - 1) - 11);
    for (int u = 0; u < n; u++)
        for (int v = u + 1; v < n; v++) {
            int i = (S[u] >> v) & 1, s = pc(S[u] & S[v]);
            if (i + s < need) continue;
            int cz = c[u] + c[v] - 2 * i - s;
            if (cz > T || n - 2 - cz < 2) continue;
            set x = adj[u] | adj[v];
            x &= ~((1u << u) | (1u << v));
            int ok = 1;
            for (; x; x &= x - 1) if (deg[__builtin_ctz(x)] <= 2) { ok = 0; break; }
            if (ok) return 1;
        }
    return 0;
}

int main(int argc, char **argv) {
    int isG = 0, print_bad = 0, use_hub = 0, only3 = 0, irr_mode = 0, cph_mode = 0; long cHub = 0; long irr[2][2] = {{0,0},{0,0}};
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--g")) isG = 1;
        else if (!strcmp(argv[i], "--print-bad")) print_bad = 1;
        else if (!strcmp(argv[i], "--hub")) use_hub = 1;
        else if (!strcmp(argv[i], "--only3")) only3 = 1;
        else if (!strcmp(argv[i], "--irr")) irr_mode = 1;
        else if (!strcmp(argv[i], "--cph")) { cph_mode = 1; use_hub = 1; }
        else if (!strcmp(argv[i], "-T")) T = atoi(argv[++i]);
    }
    char line[256];
    long cI2 = 0, cPend = 0, cIk = 0;
    long tot = 0, cA = 0, cP = 0, c1 = 0, c2 = 0, bad = 0, skipped = 0;
    while (fgets(line, sizeof line, stdin)) {
        line[strcspn(line, "\r\n")] = 0;
        if (!line[0]) continue;
        if (!decode(line, isG)) { fprintf(stderr, "bad line\n"); return 1; }
        int mindeg = 99; for (int v = 0; v < n; v++) if (deg[v] < mindeg) mindeg = deg[v];
        if (mindeg < 2 || nF > 3 * n - 11) { skipped++; continue; }
        tot++;
        if (cph_mode) {
            if (has_pqr()) { cP++; continue; }
            if (has_hub()) { cHub++; continue; }
            if (r2()) { c2++; continue; }
            bad++; if (print_bad) printf("%s\n", line);
            continue;
        }
        if (irr_mode) {
            if (thmA()) { cA++; continue; }
            if (r1p()) { c1++; continue; }
            if (pendant()) { cPend++; continue; }
            if (r2()) { c2++; continue; }
            if (i2()) { cI2++; continue; }
            if (ik()) { cIk++; continue; }
            int p = has_pqr(), hb = has_hub();
            irr[p][hb]++;
            if (print_bad) printf("%s %d %d\n", line, p, hb);
            continue;
        }
        if (thmA()) { cA++; continue; }
        if (has_pqr()) { cP++; continue; }
        if (use_hub && has_hub()) { cHub++; continue; }
        if (only3) { bad++; if (print_bad) printf("%s\n", line); continue; }
        if (r1p()) { c1++; continue; }
        if (r2()) { c2++; continue; }
        if (i2()) { cI2++; continue; }
        if (ik()) { cIk++; continue; }
        if (pendant()) { cPend++; continue; }
        bad++;
        if (print_bad) printf("%s\n", line);
    }
    fprintf(stderr, "n=%d T=%d total=%ld skipped=%ld A=%ld PQR=%ld R1p=%ld R2=%ld I2=%ld Ik=%ld pendant=%ld uncovered=%ld\n",
            n, T, tot, skipped, cA, cP, c1, c2, cI2, cIk, cPend, bad);
    if (use_hub) fprintf(stderr, "  hub=%ld\n", cHub);
    if (irr_mode) fprintf(stderr, "  irreducible: noPQR-noHub=%ld noPQR-Hub=%ld PQR-noHub=%ld PQR-Hub=%ld\n", irr[0][0], irr[0][1], irr[1][0], irr[1][1]);
    return 0;
}
