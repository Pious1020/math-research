"""Shared helpers: gadget graph G(H), deficits D_k, f(d), threshold test, creation sequences."""
from itertools import combinations
from math import comb, sqrt
import numpy as np


def f(d):
    """f(d) = d - (sqrt(d^2+4)+sqrt(d^2-4))/2  (the target deficit with d = n-2)."""
    return d - (sqrt(d * d + 4.0) + sqrt(d * d - 4.0)) / 2.0


def laplacian(A):
    A = np.asarray(A)
    return np.diag(A.sum(1)) - A


def spectrum(A):
    """Laplacian spectrum, descending (float64)."""
    return np.linalg.eigvalsh(laplacian(A))[::-1]


def deficit_all(A):
    """[D_0, D_1, ..., D_n] with D_k = m + C(k+1,2) - S_k  (D_0 = m)."""
    sp = spectrum(A)
    m = int(np.asarray(A).sum()) // 2
    cs = np.concatenate([[0.0], np.cumsum(sp)])
    return np.array([m + comb(k + 1, 2) - cs[k] for k in range(len(sp) + 1)])


def gadget(H):
    """G(H): vertices 0=l1, 1=u, 2=v, 3=l2, then H (shifted by 4).
    Edges: l1-u, u-v, v-l2, u~H, v~H, plus E(H)."""
    H = np.asarray(H, dtype=np.int64)
    h = len(H)
    n = h + 4
    A = np.zeros((n, n), dtype=np.int64)
    for a, b in [(0, 1), (1, 2), (2, 3)]:
        A[a, b] = A[b, a] = 1
    for x in range(4, n):
        for c in (1, 2):
            A[c, x] = A[x, c] = 1
    A[4:, 4:] = H
    return A


def is_threshold(A):
    """No induced P4, C4, 2K2  <=>  repeatedly removable isolated/dominating vertex."""
    A = np.asarray(A)
    idx = list(range(len(A)))
    while idx:
        sub = A[np.ix_(idx, idx)]
        d = sub.sum(1)
        hit = np.flatnonzero((d == 0) | (d == len(idx) - 1))
        if not len(hit):
            return False
        idx.pop(int(hit[0]))
    return True


def threshold_from_sequence(seq):
    """seq: string over 'I','J' of length h-1; first vertex is implicit.
    Returns adjacency matrix; vertex t (0-based) added at step t."""
    h = len(seq) + 1
    A = np.zeros((h, h), dtype=np.int64)
    for t, c in enumerate(seq, start=1):
        if c == 'J':
            A[t, :t] = 1
            A[:t, t] = 1
    return A


def clique_plus_isolates(j, h):
    """K_{j+1} U (h-j-1) K_1  on h vertices (needs 0 <= j <= h-1)."""
    A = np.zeros((h, h), dtype=np.int64)
    A[: j + 1, : j + 1] = 1 - np.eye(j + 1, dtype=np.int64)
    return A


def random_graph(rng, h, p):
    U = np.triu((rng.random((h, h)) < p).astype(np.int64), 1)
    return U + U.T
