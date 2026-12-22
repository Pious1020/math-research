"""Shared helpers: Laplacian, deficits, centered top-k projector, projector-deficit terms c_ij."""
import numpy as np
from itertools import combinations


def lap(A):
    A = np.asarray(A, float)
    return np.diag(A.sum(1)) - A


def deficits(A):
    """Delta_k = m + C(k+1,2) - s_k for k=1..n (array index k-1)."""
    n = len(A)
    m = A.sum() / 2
    w = np.linalg.eigvalsh(lap(A))[::-1]
    k = np.arange(1, n + 1)
    return m + k * (k + 1) / 2 - np.cumsum(w)


def projector(A, k):
    """Top-k eigenprojector of L (centered when lambda_k>0). Returns P and spectral gap lambda_k-lambda_{k+1}."""
    w, V = np.linalg.eigh(lap(A))
    w, V = w[::-1], V[:, ::-1]
    P = V[:, :k] @ V[:, :k].T
    gap = w[k - 1] - w[k] if k < len(A) else np.inf
    return P, gap


def cmatrix(A, P):
    """c_ij = min(Pii,Pjj)-Pij on nonedges, 1-max(Pii,Pjj)+Pij on edges (i != j); zero diagonal."""
    d = np.diag(P)
    mn = np.minimum.outer(d, d)
    mx = np.maximum.outer(d, d)
    C = np.where(A > 0, 1 - mx + P, mn - P)
    np.fill_diagonal(C, 0)
    return C


def sumc2(A, P):
    C = cmatrix(A, P)
    return (C ** 2).sum() / 2


def is_threshold(A):
    A = np.asarray(A)
    idx = list(range(len(A)))
    while idx:
        sub = A[np.ix_(idx, idx)]
        d = sub.sum(1)
        hit = [i for i, x in zip(idx, d) if x == 0 or x == len(idx) - 1]
        if not hit:
            return False
        idx.remove(hit[0])
    return True


def extremal(N):
    """K_N plus pendant p~0 and pendant q~1 (n=N+2). Vertex order: core 0..N-1, p=N, q=N+1."""
    n = N + 2
    A = np.zeros((n, n), int)
    A[:N, :N] = 1 - np.eye(N, dtype=int)
    A[0, N] = A[N, 0] = 1
    A[1, N + 1] = A[N + 1, 1] = 1
    return A


def delta_formula(N):
    return N - (np.sqrt(N * N + 4.0) + np.sqrt(N * N - 4.0)) / 2
