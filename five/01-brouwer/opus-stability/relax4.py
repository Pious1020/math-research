"""Local relaxation: min over 4x4 Q with 0<=Q<=I-J/n of sum of c_ij^2 over the 6 pairs of an induced
P4 / C4 / 2K2 (vertices u,v,x,y; edges ux,vy; nonedges uy,vx; uv,xy per pattern). Lower bound on sum c^2
for ANY centered projector, if positive. Random-restart local optimisation (heuristic, not a certificate)."""
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import sqrtm
rng = np.random.default_rng(1)
def make(n, pattern):
    A = np.zeros((4, 4)); u, v, x, y = range(4)
    A[u, x] = A[x, u] = A[v, y] = A[y, v] = 1
    if pattern in ('C4', 'P4'): A[x, y] = A[y, x] = 1      # P4: u-x-y-v
    if pattern == 'C4': A[u, v] = A[v, u] = 1
    S = np.real(sqrtm(np.eye(4) - np.ones((4, 4)) / n))
    iu = np.triu_indices(4, 1)
    def Q_of(t):
        K = np.zeros((4, 4)); K[iu] = t[:6]; K = K - K.T
        R = np.linalg.solve(np.eye(4) - K, np.eye(4) + K)   # Cayley: orthogonal
        s = 1 / (1 + np.exp(-t[6:]))                           # eigenvalues of W in (0,1)
        return S @ (R * s) @ R.T @ S
    def f(t):
        Q = Q_of(t); d = np.diag(Q)
        C = np.where(A > 0, 1 - np.maximum.outer(d, d) + Q, np.minimum.outer(d, d) - Q)
        return (C[iu] ** 2).sum()
    best = np.inf
    for _ in range(300):
        r = minimize(f, rng.normal(0, 2, 10), method='BFGS', options=dict(gtol=1e-14, maxiter=4000))
        best = min(best, r.fun)
    return best
for pattern in ('2K2', 'C4', 'P4'):
    print(pattern, [(n, f"{make(n, pattern):.3e}") for n in (10, 20, 40, 80)], flush=True)
