import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

def c_sum_sq(Q, A):
    n = A.shape[0]
    d = np.diag(Q)
    total = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                c = 1.0 - max(d[i], d[j]) + Q[i, j]
            else:
                c = min(d[i], d[j]) - Q[i, j]
            total += c * c
    return total

def unpack_Q(params, n):
    # params: first n entries -> eigenvalues via sigmoid, next n*(n-1)/2 -> skew-symmetric K
    t = params[:n]
    lam = 1.0 / (1.0 + np.exp(-np.clip(t, -30, 30)))
    K = np.zeros((n, n))
    iu = np.triu_indices(n, 1)
    K[iu] = params[n:]
    K = K - K.T
    U = expm(K)
    return (U * lam) @ U.T

def min_c2_over_PSD_contraction(A, trials=30, seed=0):
    rng = np.random.default_rng(seed)
    n = A.shape[0]
    n_skew = n * (n - 1) // 2

    def obj(params):
        return c_sum_sq(unpack_Q(params, n), A)

    best = float("inf")
    best_Q = None
    for _ in range(trials):
        x0 = rng.normal(scale=1.5, size=n + n_skew)
        res = minimize(obj, x0, method="BFGS", options={"gtol": 1e-10, "maxiter": 500})
        if res.fun < best:
            best = res.fun
            best_Q = unpack_Q(res.x, n)
    return best, best_Q

def main():
    A_2K2 = np.zeros((4, 4))
    A_2K2[0, 1] = A_2K2[1, 0] = 1
    A_2K2[2, 3] = A_2K2[3, 2] = 1

    A_C4 = np.zeros((4, 4))
    for i in range(4):
        j = (i + 1) % 4
        A_C4[i, j] = A_C4[j, i] = 1

    A_C5 = np.zeros((5, 5))
    for i in range(5):
        j = (i + 1) % 5
        A_C5[i, j] = A_C5[j, i] = 1

    for name, A in [("2K2", A_2K2), ("C4", A_C4), ("C5", A_C5)]:
        best, Q = min_c2_over_PSD_contraction(A, trials=30, seed=42)
        print(f"=== {name} ===")
        print(f"min sum c^2 = {best:.10f}")
        print("diag(Q):", np.round(np.diag(Q), 6))
        print("Q:\n", np.round(Q, 6))
        print("eigs(Q):", np.round(np.linalg.eigvalsh(Q), 6))

if __name__ == "__main__":
    main()
