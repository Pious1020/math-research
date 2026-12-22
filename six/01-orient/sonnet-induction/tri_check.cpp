// Independent checker for certificates "1 n m hex g6" (stdin):
//  (a) orientation diam <= 3 (BFS, independent of the search code),
//  (b) every vertex of degree >= n-3 lies on a directed triangle,
//  (c) edge count == C(n-2,2)+4.
// Prints a summary; exits 1 on first failure.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <queue>
using namespace std;
int main() {
  char g[200], tag[8];
  int s, n, m; unsigned long long h; long cnt = 0, notri = 0;
  while (scanf("%d %d %d %llx %199s", &s, &n, &m, &h, g) == 5) {
    cnt++;
    if (s != 1) { printf("FAIL line %ld: status %d\n", cnt, s); return 1; }
    if (n < 2 || n > 14 || g[0] - 63 != n) { printf("FAIL line %ld: header\n", cnt); return 1; }
    vector<vector<int>> out(n), in(n); vector<int> deg(n, 0);
    int e = 0, bit = 0;
    for (int j = 1; j < n; j++) for (int i = 0; i < j; i++, bit++) {
      int b = ((g[1 + bit / 6] - 63) >> (5 - bit % 6)) & 1;
      if (!b) continue;
      int a = i, c = j; if ((h >> e) & 1) { a = j; c = i; }
      out[a].push_back(c); in[c].push_back(a); deg[i]++; deg[j]++; e++;
    }
    if (e != m || m != (n - 2) * (n - 3) / 2 + 4) { printf("FAIL line %ld: edge count %d\n", cnt, e); return 1; }
    for (int src = 0; src < n; src++) {
      vector<int> d(n, -1); queue<int> q; d[src] = 0; q.push(src);
      while (!q.empty()) { int u = q.front(); q.pop(); for (int w : out[u]) if (d[w] < 0) { d[w] = d[u] + 1; q.push(w); } }
      for (int t = 0; t < n; t++) if (d[t] < 0 || d[t] > 3) { printf("FAIL line %ld: dist %d->%d = %d\n", cnt, src, t, d[t]); return 1; }
    }
    for (int w = 0; w < n; w++) {
      if (deg[w] < n - 3) continue;
      bool ok = false;
      for (int p : out[w]) { for (int q2 : out[p]) { for (int r : out[q2]) if (r == w) ok = true; } }
      if (!ok) { printf("FAIL line %ld: vertex %d (deg %d) on no directed triangle\n", cnt, w, deg[w]); notri++; return 1; }
    }
  }
  printf("PASS %ld certificates (diam<=3, every vertex of degree>=n-3 on a directed triangle)\n", cnt);
  return 0;
}
