import itertools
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

def c_coeffs(A, order):
    n = A.shape[0]
    rank = {v: r for r, v in enumerate(order)}
    pairs = [(i, j) for i in range(n) for j in range(i+1, n)]
    consts = []
    mats = []
    for i, j in pairs:
        M = np.zeros((n, n))
        if A[i, j] == 1:
            hi = i if rank[i] > rank[j] else j
            const = 1.0
            M[hi, hi] = -1.0
            M[i, j] = M[j, i] = 0.5
        else:
            lo = i if rank[i] < rank[j] else j
            const = 0.0
            M[lo, lo] = 1.0
            M[i, j] = M[j, i] = -0.5
        consts.append(const)
        mats.append(M)
    return pairs, np.array(consts), mats

def bound_for_weights(consts, mats, order, w, mus):
    n = mats[0].shape[0]
    C = sum(wi * Mi for wi, Mi in zip(w, mats))
    for k in range(n - 1):
        u, v = order[k], order[k+1]
        C[v, v] -= mus[k]
        C[u, u] += mus[k]
    eigs = np.linalg.eigvalsh(C)
    val = np.dot(w, consts) + np.sum(eigs[eigs < 0])
    if val <= 0:
        return val - 1.0
    return (val ** 2) / np.dot(w, w)

def primal_c(A, order):
    n = A.shape[0]
    n_skew = n * (n - 1) // 2
    rng = np.random.default_rng(1)
    best = float("inf")
    best_Q = None
    for _ in range(15):
        def obj(p):
            Q = unpack_Q(p, n)
            d = np.diag(Q)
            pen = sum(1000.0 * max(0.0, d[order[k]] - d[order[k+1]])**2 for k in range(n-1))
            s = 0.0
            for i in range(n):
                for j in range(i+1, n):
                    c = (1 - max(d[i], d[j]) + Q[i, j]) if A[i, j] else (min(d[i], d[j]) - Q[i, j])
                    s += c*c
            return s + pen
        res = minimize(obj, rng.normal(scale=1.5, size=n + n_skew), method="BFGS")
        if res.fun < best:
            best = res.fun
            best_Q = unpack_Q(res.x, n)
    d = np.diag(best_Q)
    cs = []
    for i in range(n):
        for j in range(i+1, n):
            cs.append((1 - max(d[i], d[j]) + best_Q[i, j]) if A[i, j] else (min(d[i], d[j]) - best_Q[i, j]))
    return best, np.array(cs)

def optimize_cert(A, order):
    n = A.shape[0]
    pairs, consts, mats = c_coeffs(A, order)
    m = len(pairs)
    p_val, c0 = primal_c(A, order)
    def obj(x):
        w = x[:m]
        mus = np.maximum(0.0, x[m:])
        b = bound_for_weights(consts, mats, order, w, mus)
        return -b
    best = -float("inf")
    best_x = None
    for scale in [0.0, 0.1]:
        x0 = np.concatenate([c0 + scale, np.zeros(n - 1)])
        res = minimize(obj, x0, method="Powell", options={"maxiter": 8000, "ftol": 1e-12})
        if -res.fun > best:
            best = -res.fun
            best_x = res.x
    return p_val, best, best_x[:m], np.maximum(0.0, best_x[m:])

A_2K2 = np.zeros((4, 4))
A_2K2[0,1] = A_2K2[1,0] = A_2K2[2,3] = A_2K2[3,2] = 1
for name, order in [("orbit1", (0,1,2,3)), ("orbit2", (0,2,1,3)), ("orbit3", (0,2,3,1))]:
    p, b, w, mus = optimize_cert(A_2K2, order)
    w_n = w / np.linalg.norm(w)
    mus_n = mus / np.linalg.norm(w)
    print(f"2K2 {name}: primal={p:.8f}, dual={b:.8f}, w={np.round(w_n, 4)}, mus={np.round(mus_n, 4)}")
