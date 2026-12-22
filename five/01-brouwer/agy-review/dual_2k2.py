import numpy as np
from scipy.optimize import linprog

# Given ordering d_pi(0) <= d_pi(1) <= d_pi(2) <= d_pi(3) on 2K2,
# check exact minimum of w^T c(Q) over 0 <= Q <= I and d_pi(0) <= ... <= d_pi(3)
# actually let's just test simple integer/rational weights on 2K2!

def test_ordering_2K2():
    # Let's check all 24 orderings of (d0, d1, d2, d3) modulo 2K2 symmetries (8 symmetries -> only 3 distinct orderings? No, 24/8 = 3!)
    # Wait: 2K2 has automorphism group of size 8 (swap 0<->1, swap 2<->3, swap {0,1}<->{2,3}).
    # On 4 distinct values, 24 / 8 = 3 orbits of orderings!
    # Orbit 1: d0 <= d1 <= d2 <= d3  (same-edge order: {0,1} < {2,3})
    # Orbit 2: d0 <= d2 <= d1 <= d3  (interleaved: 0 < 2 < 1 < 3)
    # Orbit 3: d0 <= d2 <= d3 <= d1  (nested: 0 < 2 < 3 < 1)
    # THAT'S ONLY 3 CASES!!
    import itertools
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

    A = np.zeros((4, 4))
    A[0,1] = A[1,0] = A[2,3] = A[3,2] = 1
    orbits = [
        ("d0<=d1<=d2<=d3", (0, 1, 2, 3)),
        ("d0<=d2<=d1<=d3", (0, 2, 1, 3)),
        ("d0<=d2<=d3<=d1", (0, 2, 3, 1)),
    ]
    rng = np.random.default_rng(0)
    for name, ord_idx in orbits:
        def obj(p):
            Q = unpack_Q(p, 4)
            d = np.diag(Q)
            pen = 0.0
            for k in range(3):
                pen += 1000.0 * max(0.0, d[ord_idx[k]] - d[ord_idx[k+1]])**2
            s = 0.0
            for i in range(4):
                for j in range(i+1, 4):
                    c = (1 - max(d[i], d[j]) + Q[i, j]) if A[i, j] else (min(d[i], d[j]) - Q[i, j])
                    s += c*c
            return s + pen
        best = float("inf")
        best_Q = None
        for _ in range(30):
            res = minimize(obj, rng.normal(scale=1.5, size=10), method="BFGS", options={"gtol": 1e-11})
            if res.fun < best:
                best = res.fun
                best_Q = unpack_Q(res.x, 4)
        print(f"{name}: min = {best:.10f}, diag = {np.round(np.diag(best_Q), 6)}")

if __name__ == "__main__":
    test_ordering_2K2()
