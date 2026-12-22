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

def min_c2_2K2_by_high_count():
    # Edges (0,1) and (2,3). Fix d0 <= d1, d2 <= d3, and d1 <= d3? Wait: let's just fix High/Low sets.
    # Up to symmetry of 2K2:
    # 0 high: d0,d1,d2,d3 <= 0.5
    # 1 high: d1 > 0.5, d0,d2,d3 <= 0.5
    # 2 high (same edge): d0,d1 > 0.5, d2,d3 <= 0.5
    # 2 high (diff edges): d1,d3 > 0.5, d0,d2 <= 0.5
    # (3 high and 4 high are complements of 1 high and 0 high!)
    A = np.zeros((4, 4))
    A[0,1] = A[1,0] = A[2,3] = A[3,2] = 1

    cases = [
        ("0 high", []),
        ("1 high (v1)", [1]),
        ("2 high same edge (v0,v1)", [0, 1]),
        ("2 high diff edges (v1,v3)", [1, 3]),
    ]
    rng = np.random.default_rng(123)
    for name, highs in cases:
        def obj(params):
            Q = unpack_Q(params, 4)
            d = np.diag(Q)
            pen = 0.0
            for i in range(4):
                if i in highs:
                    pen += 1000.0 * max(0.0, 0.5 - d[i])**2
                else:
                    pen += 1000.0 * max(0.0, d[i] - 0.5)**2
            s = 0.0
            for i in range(4):
                for j in range(i+1, 4):
                    c = (1 - max(d[i], d[j]) + Q[i, j]) if A[i, j] else (min(d[i], d[j]) - Q[i, j])
                    s += c * c
            return s + pen
        best = float("inf")
        best_Q = None
        for _ in range(30):
            res = minimize(obj, rng.normal(scale=1.5, size=10), method="BFGS", options={"gtol": 1e-10, "maxiter": 600})
            if res.fun < best:
                best = res.fun
                best_Q = unpack_Q(res.x, 4)
        print(f"{name}: min sum c^2 = {best:.8f}, diag = {np.round(np.diag(best_Q), 5)}")

if __name__ == "__main__":
    min_c2_2K2_by_high_count()
