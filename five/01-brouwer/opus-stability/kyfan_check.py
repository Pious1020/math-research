"""Ky Fan one-edge bounds on the extremal family (conditional on Brouwer for G-e / G+f):
 Delta(G) >= 1 - ||P x_e||^2 (edge e),  Delta(G) >= ||P x_f||^2 - 1 (nonedge f). Best of these vs Delta.
Also checks 2/N^3 < delta_N <= 2/N^3 + 11/N^7 (N>=3)."""
import numpy as np
from common import *
for N in (4, 6, 10, 20, 40):
    A = extremal(N); n = N + 2; k = N - 1
    P, _ = projector(A, k)
    g = np.add.outer(np.diag(P), np.diag(P)) - 2 * P
    iu = np.triu_indices(n, 1)
    e = A[iu] > 0
    best_edge = (1 - g[iu][e]).max(); best_non = (g[iu][~e] - 1).max()
    d = delta_formula(N)
    print(N, f"Delta={deficits(A)[k-1]:.3e} best_edge_bound={best_edge:.3e} best_nonedge_bound={best_non:.3e}")
import mpmath as mp
mp.mp.dps = 50
ok = all(2/mp.mpf(N)**3 < (N - (mp.sqrt(N*N+4)+mp.sqrt(N*N-4))/2) <= 2/mp.mpf(N)**3 + 11/mp.mpf(N)**7 for N in range(3, 3000))
print("2/N^3 < delta_N <= 2/N^3 + 11/N^7 for 3<=N<3000:", ok)
