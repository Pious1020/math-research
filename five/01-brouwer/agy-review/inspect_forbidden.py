import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

def unpack_Q(params, n):
    t = params[:n]
    lam = 1.0 / (1.0 + np.exp(-np.clip(t, -30, 30)))
    K = np.zeros((n, n))
    iu = np.triu_indices(n, 1)
    K[iu] = params[n:]
    K = K - K.T
    U = expm(K)
    return (U * lam) @ U.T

def analyze(name, A, trials=40, seed=7):
    n = A.shape[0]
    rng = np.random.default_rng(seed)
    n_skew = n * (n - 1) // 2
    def c_vec(Q):
        d = np.diag(Q)
        cs = []
        pairs = []
        for i in range(n):
            for j in range(i+1, n):
                c = (1 - max(d[i], d[j]) + Q[i, j]) if A[i, j] else (min(d[i], d[j]) - Q[i, j])
                cs.append(c)
                pairs.append((i, j, int(A[i, j])))
        return np.array(cs), pairs

    best = float("inf")
    best_Q = None
    for _ in range(trials):
        x0 = rng.normal(scale=1.5, size=n + n_skew)
        res = minimize(lambda p: np.sum(c_vec(unpack_Q(p, n))[0]**2), x0, method="BFGS", options={"gtol": 1e-12, "maxiter": 800})
        if res.fun < best:
            best = res.fun
            best_Q = unpack_Q(res.x, n)
    cs, pairs = c_vec(best_Q)
    print(f"=== {name}: min sum c^2 = {best:.12f} ===")
    print("diag(Q):", np.round(np.diag(best_Q), 8))
    print("eigs(Q):", np.round(np.linalg.eigvalsh(best_Q), 8))
    for (i, j, e), c in zip(pairs, cs):
        print(f"  pair ({i},{j}) e={e}: c = {c:+.8f}, c^2 = {c*c:.8f}, Q_ij = {best_Q[i,j]:+.8f}")

A_2K2 = np.zeros((4, 4))
A_2K2[0, 1] = A_2K2[1, 0] = 1
A_2K2[2, 3] = A_2K2[3, 2] = 1
analyze("2K2", A_2K2)

A_C5 = np.zeros((5, 5))
for i in range(5):
    j = (i + 1) % 5
    A_C5[i, j] = A_C5[j, i] = 1
analyze("C5", A_C5)
