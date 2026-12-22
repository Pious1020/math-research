// Search a diam<=3 orientation of each graph6 graph (stdin) such that
//  strong: every vertex of degree >= n-3 lies on a directed triangle
//  each  : for each vertex of degree >= n-3 separately, some orientation puts it on a directed triangle
//  none  : plain 3-orientation (sanity)
// Usage: tri_orient MODE [restarts] [steps]
// Output per graph: "<status> <g6>", status in {OK, UNK, NOV}. UNK = local search failed (NOT a proof of nonexistence).
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include <algorithm>
using namespace std;
typedef unsigned U;
int n, m;
int eu[80], ev[80];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd() { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
void decode(const string &s) {
  n = s[0] - 63; m = 0; int bit = 0;
  for (int j = 1; j < n; j++)
    for (int i = 0; i < j; i++) {
      int b = ((s[1 + bit / 6] - 63) >> (5 - bit % 6)) & 1; bit++;
      if (b) { eu[m] = i; ev[m] = j; m++; }
    }
}
int pen(const vector<char> &d, const vector<int> &W) {
  U out[16] = {0}, in[16] = {0};
  for (int e = 0; e < m; e++) { int a = eu[e], b = ev[e]; if (d[e]) swap(a, b); out[a] |= 1u << b; in[b] |= 1u << a; }
  int p = 0; U full = (1u << n) - 1;
  for (int s = 0; s < n; s++) {
    U cur = 1u << s;
    for (int t = 0; t < 3; t++) { U nx = cur; for (U x = cur; x; x &= x - 1) nx |= out[__builtin_ctz(x)]; cur = nx; }
    p += n - __builtin_popcount(cur & full);
  }
  for (int w : W) {
    bool ok = false;
    for (U x = out[w]; x && !ok; x &= x - 1) { int q = __builtin_ctz(x); if (out[q] & in[w]) ok = true; }
    if (!ok) p += 2;
  }
  return p;
}
vector<char> sol;
bool search(const vector<int> &W, int restarts, int steps) {
  vector<char> d(m);
  for (int r = 0; r < restarts; r++) {
    for (int e = 0; e < m; e++) d[e] = rnd() & 1;
    int cur = pen(d, W);
    for (int s = 0; s < steps && cur > 0; s++) {
      int e = rnd() % m; d[e] ^= 1; int np = pen(d, W);
      if (np <= cur || (rnd() % 100) < 3) cur = np; else d[e] ^= 1;
    }
    if (cur == 0) { sol = d; return true; }
  }
  return false;
}
int main(int argc, char **argv) {
  string mode = argc > 1 ? argv[1] : "strong";
  int restarts = argc > 2 ? atoi(argv[2]) : 30, steps = argc > 3 ? atoi(argv[3]) : 4000;
  string line; long tot = 0, ok = 0, unk = 0, nov = 0;
  while (getline(cin, line)) {
    if (line.empty()) continue;
    decode(line); tot++;
    vector<int> deg(n, 0);
    for (int e = 0; e < m; e++) { deg[eu[e]]++; deg[ev[e]]++; }
    vector<int> W;
    for (int v = 0; v < n; v++) if (deg[v] >= n - 3) W.push_back(v);
    if (mode == "none") W.clear();
    if (W.empty() && mode != "none") { nov++; printf("NOV %s\n", line.c_str()); continue; }
    bool good;
    if (mode == "each") { good = true; for (int w : W) { vector<int> one{w}; if (!search(one, restarts, steps)) good = false; } }
    else good = search(W, restarts, steps);
    if (good) {
      ok++;
      if (mode == "cert") {
        unsigned long long h = 0;
        for (int e = 0; e < m; e++) if (sol[e]) h |= 1ULL << e;
        printf("1 %d %d %llx %s\n", n, m, h, line.c_str());
      } else printf("OK %s\n", line.c_str());
    } else { unk++; printf("UNK %s\n", line.c_str()); }
  }
  fprintf(stderr, "mode=%s total=%ld ok=%ld unk=%ld nov=%ld\n", mode.c_str(), tot, ok, unk, nov);
}
