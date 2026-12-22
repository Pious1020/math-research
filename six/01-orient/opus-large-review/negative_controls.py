"""Sanity: the diameter checker in simulate.py must reject known-bad orientations."""
import numpy as np, sys
sys.argv = ['x', '7', '1']
import simulate as S
from math import comb
n = S.N
# (1) section-1 lower graph: K_{n-2} plus triangle at c; every orientation must fail diameter 3
G = np.zeros((n, n), bool); G[:n-2, :n-2] = True; np.fill_diagonal(G, False)
c = 0
for (a, b) in [(c, n-2), (n-2, n-1), (n-1, c)]: G[a, b] = G[b, a] = True
assert G.sum() // 2 == comb(n-2, 2) + 3
fails = 0
for _ in range(3):
    D = np.zeros_like(G); F = np.zeros_like(G)
    S.arc(D, F, G, c, n-2); S.arc(D, F, G, n-2, n-1); S.arc(D, F, G, n-1, c)
    S.orient_uniform(G, D, F)
    fails += not S.diam_ok(D)
print('lower graph: rejected', fails, 'of 3')
# (2) section 6 with the single arc q->y reversed must fail (y then has in-degree from x only;
#     a W-vertex w with w->q cannot reach y within 3 unless via a)
G = np.ones((n, n), bool); np.fill_diagonal(G, False)
x, y = 0, 1; G[x, :] = G[:, x] = False; G[y, :] = G[:, y] = False
J = [2, 3]; W = list(range(4, n)); a = W[0]
for (s, e) in [(x, a), (x, y), (y, 2), (y, 3)]: G[s, e] = G[e, s] = True
q, p0 = 2, 3
D = np.zeros_like(G); F = np.zeros_like(G)
S.arc(D, F, G, a, x); S.arc(D, F, G, x, y); S.arc(D, F, G, y, q); S.arc(D, F, G, y, p0)
S.arc(D, F, G, q, a); [S.arc(D, F, G, w, q) for w in W if w != a]; S.arc(D, F, G, p0, q)
[S.arc(D, F, G, p0, w) for w in W]; S.orient_uniform(G, D, F)
print('sec6 with q->y reversed: diam<=3 ?', S.diam_ok(D))
