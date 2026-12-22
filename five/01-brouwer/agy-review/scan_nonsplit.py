import itertools
import numpy as np

def laplacian(A):
    return np.diag(A.sum(axis=1)) - A

def centered_top_k_projector(L, k):
    n = L.shape[0]
    ones = np.ones((n, 1)) / np.sqrt(n)
    Q_perp = np.eye(n) - ones @ ones.T
    _, eigvecs_q = np.linalg.eigh(Q_perp)
    B = eigvecs_q[:, 1:]
    vals, vecs = np.linalg.eigh(B.T @ L @ B)
    U = B @ vecs[:, -k:]
    P = U @ U.T
    s_k = np.sum(vals[-k:])
    return P, s_k

def is_split(A):
    # A graph is split iff its degree sequence satisfies Hammer-Simeone condition,
    # or equivalently no induced 2K2, C4, C5. Let's use Hammer-Simeone O(n) check!
    degs = sorted(A.sum(axis=1).astype(int).tolist(), reverse=True)
    n = len(degs)
    # Find largest m such that d_m >= m - 1 (1-indexed)
    m = 0
    for i, d in enumerate(degs, 1):
        if d >= i - 1:
            m = i
        else:
            break
    lhs = sum(degs[:m])
    rhs = m * (m - 1) + sum(degs[m:])
    return lhs == rhs

def scan_non_split(max_n=7):
    min_delta = float("inf")
    min_sum_c2 = float("inf")
    best_delta_info = None
    best_c2_info = None
    for n in range(4, max_n + 1):
        pairs = list(itertools.combinations(range(n), 2))
        num_pairs = len(pairs)
        for bits in range(1 << num_pairs):
            A = np.zeros((n, n), dtype=float)
            m = 0
            for idx, (u, v) in enumerate(pairs):
                if (bits >> idx) & 1:
                    A[u, v] = A[v, u] = 1.0
                    m += 1
            if is_split(A):
                continue
            L = laplacian(A)
            for k in range(1, n):
                P, s_k = centered_top_k_projector(L, k)
                Delta = m + k * (k + 1) / 2.0 - s_k
                d = np.diag(P)
                sum_c2 = 0.0
                for i in range(n):
                    for j in range(i + 1, n):
                        a = d[i] + d[j] - 2 * P[i, j]
                        h = abs(d[i] - d[j])
                        c = (abs(a - 2 * A[i, j]) - h) / 2.0
                        sum_c2 += c * c
                if Delta < min_delta:
                    min_delta = Delta
                    best_delta_info = (n, k, m, Delta, sum_c2, A.copy())
                if sum_c2 < min_sum_c2:
                    min_sum_c2 = sum_c2
                    best_c2_info = (n, k, m, Delta, sum_c2, A.copy())
        print(f"Up to n={n}: min Delta = {min_delta:.8f}, min sum_c2 = {min_sum_c2:.8f}")
    print("Best Delta non-split:", best_delta_info[:5])
    print("Edges:", list(zip(*np.where(np.triu(best_delta_info[5], 1)))))
    print("Best sum_c2 non-split:", best_c2_info[:5])
    print("Edges:", list(zip(*np.where(np.triu(best_c2_info[5], 1)))))

if __name__ == "__main__":
    scan_non_split(6)
