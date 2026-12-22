/* Independent C implementation of the recursive 3-good partition construction
 * (same mathematics as construct.py) plus a full verifier.
 *   ./check A B            verify every n in [A,B]
 *   ./check -s n1 n2 ...   verify the listed n
 * A part is admissible if it has 1..3 elements and sum 3^k. Verification: every
 * element in [1,n], no element twice, exactly n elements, every part admissible. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef long long ll;
static int *own;          /* own[x] == stamp  <=> x already covered in current run */
static int *dmark;        /* membership marks for the set D of one H-call */
static int stamp = 0, dstamp = 0;
static ll N_cur, covered, nparts;
static int fail;

static int is_pow3(ll s) { if (s < 1) return 0; while (s % 3 == 0) s /= 3; return s == 1; }

static void add(int k, ll a, ll b, ll c) {
    ll v[3] = {a, b, c}, s = 0;
    for (int i = 0; i < k; i++) {
        ll x = v[i];
        if (x < 1 || x > N_cur || own[x] == stamp) { fail = 1; return; }
        own[x] = stamp; covered++; s += x;
    }
    if (k < 1 || k > 3 || !is_pow3(s)) fail = 1;
    nparts++;
}

static void lev(ll n, ll *T) { ll t = 1; while (3 * t <= n) t *= 3; *T = t; }

/* [-l,l] balanced, shifted by c: {c} or triples of sum 3c */
static void balanced(ll l, ll c, ll mul) {
    ll k = l / 3, r = l % 3;
    if (r == 2) { fail = 1; return; }
    for (ll i = 0; i < k; i++) {
        add(3, c + mul * (-(3 * k - i)), c + mul * (1 + i), c + mul * (3 * k - 1 - 2 * i));
        add(3, c + mul * (-(2 * k - i)), c + mul * (-(k - i)), c + mul * (3 * k - 2 * i));
    }
    if (r == 0) add(1, c, 0, 0); else add(3, c - mul * l, c, c + mul * l);
}

static void good(ll n);

static void H(ll n) {
    ll T; lev(n, &T); ll j = n - T;
    if (j % 3 != 2 || j < 2 || 2 * j + 1 > T || T < 3) { fail = 1; return; }
    int ds = ++dstamp;
    if (j == 2) {
        dmark[3] = ds;
        for (ll x = 1; 2 * x < T; x++) if (dmark[x] != ds && dmark[T - x] != ds) add(2, x, T - x, 0);
        add(1, 3, 0, 0); add(1, T, 0, 0);
        return;
    }
    ll Pu; lev(j, &Pu); ll P = 3 * Pu;
    if (3 * j > T || 2 * j + 1 <= P) {
        for (ll x = 1; x <= j - 2; x++) dmark[x] = ds;
        dmark[2 * j - 1] = ds;
        for (ll x = 1; 2 * x < T; x++) if (dmark[x] != ds && dmark[T - x] != ds) add(2, x, T - x, 0);
        balanced(j - 2, T, 1);                       /* R */
        H(j);                                        /* F (contains [j]\W_j) */
        if (3 * j < T) add(2, P - 2 * j + 1, 2 * j - 1, 0);
        return;
    }
    ll c = (P - 1) / 2, NN = j - c, e = P - 1 - j, K = 2 * NN - 2;
    if (NN % 3 != 1 || e % 3 != 0) { fail = 1; return; }
    /* involution sigma on [1,K]: store partner */
    ll *sg = malloc(sizeof(ll) * (K + 2));
    if (NN > 1) {
        if (NN % 2 == 0) {
            for (ll z = 1; z <= NN - 1; z++) { sg[z] = z + NN - 1; sg[z + NN - 1] = z; }
        } else {
            ll pr[5][2] = {{1, NN}, {2, NN + 1}, {3, NN - 1}, {4, NN + 2}, {2 * NN - 3, 2 * NN - 2}};
            for (int i = 0; i < 5; i++) { sg[pr[i][0]] = pr[i][1]; sg[pr[i][1]] = pr[i][0]; }
            for (ll x = 5; x <= NN - 2; x++) { sg[x] = x + NN - 2; sg[x + NN - 2] = x; }
        }
    }
    /* D = [1,e] u (P + Delta), Delta = {2N-2} u {z+sg(z)-(2N+1)} */
    for (ll x = 1; x <= e; x++) dmark[x] = ds;
    dmark[P + 2 * NN - 2] = ds;
    for (ll z = 1; z <= K; z++) if (z < sg[z]) {
        ll d = P + z + sg[z] - (2 * NN + 1);
        if (dmark[d] == ds) { fail = 1; }        /* distinctness check */
        dmark[d] = ds;
    }
    for (ll x = 1; 2 * x < T; x++) if (dmark[x] != ds && dmark[T - x] != ds) add(2, x, T - x, 0);
    /* F: good(e) and P + balanced(Delta) */
    if (NN == 1) add(1, P, 0, 0);
    else if (NN % 2 == 0) {
        ll M = NN / 2;
        add(3, P + 4 * M - 2, P - 2 * M, P - (2 * M - 2));
        balanced(M - 2, P, 2);
    } else {
        ll M = (NN - 1) / 2;
        add(3, P + 4 * M, P - (2 * M + 1), P - (2 * M - 1));
        add(3, P + 4 * M - 4, P - 2 * M, P - (2 * M - 4));
        balanced(M - 3, P, 2);
    }
    /* R */
    balanced(e, T, 1);
    for (ll z = 1; z <= K; z++) if (z < sg[z]) add(3, T + e + z, T + e + sg[z], T - (2 * e + z + sg[z]));
    free(sg);
    good(e);
}

static void good(ll n) {
    if (n == 0) return;
    if (n == 1) { add(1, 1, 0, 0); return; }
    if (n == 2) { add(2, 1, 2, 0); return; }
    ll T; lev(n, &T);
    if (n == T) { add(1, T, 0, 0); good(T - 1); return; }
    if (2 * n >= 3 * T + 1) {
        ll a = 3 * T - 1 - n;
        for (ll x = a + 1; 2 * x < 3 * T; x++) add(2, x, 3 * T - x, 0);
        good(a); return;
    }
    ll j = n - T;
    if (j % 3 != 2) { balanced(j, T, 1); good(T - j - 1); return; }
    add(3, n - 1, n, T - 2 * j + 1);
    H(n);
}

static int run(ll n) {
    stamp++; N_cur = n; covered = 0; nparts = 0; fail = 0;
    good(n);
    return !fail && covered == n;
}

int main(int argc, char **argv) {
    ll maxn = 0;
    int single = (argc > 1 && strcmp(argv[1], "-s") == 0);
    if (single) { for (int i = 2; i < argc; i++) { ll v = atoll(argv[i]); if (v > maxn) maxn = v; } }
    else { if (argc < 3) { fprintf(stderr, "usage\n"); return 2; } maxn = atoll(argv[2]); }
    own = calloc(maxn + 2, sizeof(int)); dmark = calloc(maxn + 2, sizeof(int));
    if (!own || !dmark) { fprintf(stderr, "oom\n"); return 2; }
    ll bad = 0, cnt = 0;
    if (single) {
        for (int i = 2; i < argc; i++) {
            ll n = atoll(argv[i]); int ok = run(n); cnt++;
            if (!ok) bad++;
            printf("n=%lld %s parts=%lld\n", n, ok ? "OK" : "FAIL", nparts);
        }
    } else {
        ll A = atoll(argv[1]);
        for (ll n = A; n <= maxn; n++) {
            int ok = run(n); cnt++;
            if (!ok) { bad++; if (bad < 20) printf("FAIL n=%lld\n", n); }
        }
        printf("checked %lld values n in [%lld,%lld]: %lld failures\n", cnt, A, maxn, bad);
    }
    return bad != 0;
}
