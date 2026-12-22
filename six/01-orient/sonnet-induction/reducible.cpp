// Coverage of the domination/twin reduction (Theorem I) at exact threshold M(n).
// G (graph6 on stdin) is REDUCIBLE iff there are distinct u,w with
//   d(u) = n-3,  N(w)\{u} subset N(u)\{w},  d(w)-[u~w] >= n-4,  and G-u bridgeless.
// Prints counts by |L| (#vertices of degree<=3) and min degree.
#include <cstdio>
#include <cstdlib>
#include <string>
#include <iostream>
#include <vector>
#include <map>
using namespace std;
typedef unsigned U;
int n;
U adj[16];
bool decode(const string &s) {
  n = s[0] - 63; for (int i = 0; i < n; i++) adj[i] = 0; int bit = 0;
  for (int j = 1; j < n; j++) for (int i = 0; i < j; i++, bit++) {
    int b = ((s[1 + bit / 6] - 63) >> (5 - bit % 6)) & 1;
    if (b) { adj[i] |= 1u << j; adj[j] |= 1u << i; }
  }
  return true;
}
// connectivity of graph on vertex set S with adjacency a[] (masked)
bool connected(U S, const U *a, int skip_u, int skip_v) {
  if (!S) return true;
  int s = __builtin_ctz(S); U seen = 1u << s, fr = seen;
  while (fr) { int x = __builtin_ctz(fr); fr &= fr - 1; U nb = a[x] & S;
    if (x == skip_u) nb &= ~(1u << skip_v); if (x == skip_v) nb &= ~(1u << skip_u);
    nb &= ~seen; seen |= nb; fr |= nb; }
  return seen == S;
}
bool bridgeless_minus(int u) { // G-u connected, no bridge
  U S = ((1u << n) - 1) & ~(1u << u);
  if (!connected(S, adj, -1, -1)) return false;
  for (int x = 0; x < n; x++) if (x != u) for (U y = adj[x] & S; y; y &= y - 1) { int v = __builtin_ctz(y); if (v > x) {
      if (!connected(S, adj, x, v)) return false; } }
  return true;
}
int main() {
  string line; long tot = 0, red = 0;
  map<pair<int,int>, pair<long,long>> tab;
  while (getline(cin, line)) {
    if (line.empty()) continue; decode(line); tot++;
    int deg[16], mind = 99, L = 0;
    for (int v = 0; v < n; v++) { deg[v] = __builtin_popcount(adj[v]); if (deg[v] < mind) mind = deg[v]; if (deg[v] <= 3) L++; }
    bool r = false;
    for (int u = 0; u < n && !r; u++) {
      if (deg[u] != n - 3) continue;
      for (int w = 0; w < n && !r; w++) {
        if (w == u) continue;
        U nw = adj[w] & ~(1u << u), nu = adj[u] & ~(1u << w);
        if ((nw & ~nu) != 0) continue;
        int dw = deg[w] - ((adj[u] >> w) & 1);
        if (dw < n - 4) continue;
        if (!bridgeless_minus(u)) continue;
        r = true;
      }
    }
    if (r) red++;
    auto &t = tab[{L, mind}]; t.first++; if (r) t.second++;
  }
  printf("n=%d total=%ld reducible=%ld\n", n, tot, red);
  for (auto &kv : tab) printf("  |L|=%d mindeg=%d : total %ld reducible %ld\n", kv.first.first, kv.first.second, kv.second.first, kv.second.second);
}
