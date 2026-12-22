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

def optimize_over_Q(n, obj_Q, trials=40, seed=0):
    rng = np.random.default_rng(seed)
    n_skew = n * (n - 1) // 2
    best = float("inf")
    best_Q = None
    for _ in range(trials):
        x0 = rng.normal(scale=1.5, size=n + n_skew)
        res = minimize(lambda p: obj_Q(unpack_Q(p, n)), x0, method="BFGS", options={"gtol": 1e-10, "maxiter": 400})
        if res.fun < best:
            best = res.fun
            best_Q = unpack_Q(res.x, n)
    return best, best_Q

def main():
    # Refined Case 1: low edge uv (d_u, d_v <= 1/2), BOTH u nonadj w1 (d_w1 > 1/2) and v nonadj w2 (d_w2 > 1/2)
    # Subcase 1a: w1 == w2 (3 vertices: 0=u, 1=v, 2=w)
    def obj_1a(Q):
        d = np.diag(Q)
        pen = 100.0 * (max(0, d[0]-0.5)**2 + max(0, d[1]-0.5)**2 + max(0, 0.5-d[2])**2)
        c01 = 1 - max(d[0], d[1]) + Q[0, 1]
        c02 = min(d[0], d[2]) - Q[0, 2]
        c12 = min(d[1], d[2]) - Q[1, 2]
        return c01**2 + c02**2 + c12**2 + pen

    # Subcase 1b: w1 != w2 (4 vertices: 0=u, 1=v, 2=w1, 3=w2)
    def obj_1b(Q):
        d = np.diag(Q)
        pen = 100.0 * (max(0, d[0]-0.5)**2 + max(0, d[1]-0.5)**2 + max(0, 0.5-d[2])**2 + max(0, 0.5-d[3])**2)
        c01 = 1 - max(d[0], d[1]) + Q[0, 1]
        c02 = min(d[0], d[2]) - Q[0, 2]
        c13 = min(d[1], d[3]) - Q[1, 3]
        return c01**2 + c02**2 + c13**2 + pen

    # Refined Case 2: P3 in Low: 0-1, 1-2 edges, 0-2 nonedge, or K3 in Low: 0-1, 1-2, 0-2 all edges
    def obj_P3(Q):
        d = np.diag(Q)
        pen = 100.0 * (max(0, d[0]-0.5)**2 + max(0, d[1]-0.5)**2 + max(0, d[2]-0.5)**2)
        c01 = 1 - max(d[0], d[1]) + Q[0, 1]
        c12 = 1 - max(d[1], d[2]) + Q[1, 2]
        c02 = min(d[0], d[2]) - Q[0, 2]
        return c01**2 + c12**2 + c02**2 + pen

    def obj_K3(Q):
        d = np.diag(Q)
        pen = 100.0 * (max(0, d[0]-0.5)**2 + max(0, d[1]-0.5)**2 + max(0, d[2]-0.5)**2)
        c01 = 1 - max(d[0], d[1]) + Q[0, 1]
        c12 = 1 - max(d[1], d[2]) + Q[1, 2]
        c02 = 1 - max(d[0], d[2]) + Q[0, 2]
        return c01**2 + c12**2 + c02**2 + pen

    for name, n, fn in [("1a (uv in Low, both nonadj w in High)", 3, obj_1a),
                        ("1b (uv in Low, u nonadj w1, v nonadj w2)", 4, obj_1b),
                        ("P3 in Low", 3, obj_P3),
                        ("K3 in Low", 3, obj_K3)]:
        best, Q = optimize_over_Q(n, fn, trials=50, seed=1)
        print(f"{name}: min = {best:.10f}, diag = {np.round(np.diag(Q), 5)}")

if __name__ == "__main__":
    main()
