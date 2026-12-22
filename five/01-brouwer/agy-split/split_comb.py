"""Exact combinatorial utilities for split graphs, Ferrers incidence matrices,
2x2 crossings, threshold-peeling verification, and exact isomorphism checks.
"""

from __future__ import annotations

from itertools import combinations
from typing import Iterable, List, Optional, Sequence, Tuple
import numpy as np


def ferrers_from_row_counts(row_counts: Sequence[int], s: int) -> np.ndarray:
    """Build a c x s Ferrers binary matrix with row i having row_counts[i] leading 1s."""
    c = len(row_counts)
    B = np.zeros((c, s), dtype=np.int8)
    for i, r in enumerate(row_counts):
        if r > 0:
            B[i, :r] = 1
    return B


def all_ferrers_matrices(
    n: int, c_min: int = 1, c_max: Optional[int] = None
) -> Iterable[Tuple[int, int, np.ndarray]]:
    """Yield (c, s, B_array) for all Ferrers matrices of shape (c, s) with c+s=n."""
    if c_max is None:
        c_max = n - 1
    for c in range(c_min, c_max + 1):
        s = n - c
        mats = []
        for comb in combinations(range(n), c):
            r = [s - (comb[i] - i) for i in range(c)]
            B = np.zeros((c, s), dtype=np.int8)
            for i, ri in enumerate(r):
                if ri > 0:
                    B[i, :ri] = 1
            mats.append(B)
        yield c, s, np.asarray(mats, dtype=np.int8)


def split_to_adj(B: np.ndarray) -> np.ndarray:
    """Convert a c x s bipartite incidence matrix B into an n x n adjacency matrix."""
    c, s = B.shape
    n = c + s
    A = np.zeros((n, n), dtype=np.int8)
    A[:c, :c] = 1
    np.fill_diagonal(A, 0)
    A[:c, c:] = B
    A[c:, :c] = B.T
    return A


def batch_split_to_laplacian(B_batch: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Convert (M, c, s) binary incidence batch into (M, n, n) float64 Laplacians and edge counts m."""
    M, c, s = B_batch.shape
    n = c + s
    A = np.zeros((M, n, n), dtype=np.int8)
    A[:, :c, :c] = 1
    ix_c = np.arange(c)
    A[:, ix_c, ix_c] = 0
    A[:, :c, c:] = B_batch
    A[:, c:, :c] = B_batch.transpose(0, 2, 1)
    deg = A.sum(axis=2, dtype=np.int32)
    L = -A.astype(np.float64)
    ix_n = np.arange(n)
    L[:, ix_n, ix_n] = deg
    m = deg.sum(axis=1) // 2
    return L, m


def count_2x2_crossings(B: np.ndarray) -> int:
    """Exact count of 2x2 submatrices in B equal to [[1,0],[0,1]] or [[0,1],[1,0]]."""
    c, _ = B.shape
    if c < 2:
        return 0
    Bb = B.astype(bool)
    total = 0
    for i in range(c - 1):
        r1 = Bb[i]
        r2 = Bb[i + 1 :]
        c10 = (r1 & ~r2).sum(axis=1)
        c01 = (~r1 & r2).sum(axis=1)
        total += int((c10 * c01).sum())
    return total


def count_2x2_crossings_batch(B_batch: np.ndarray) -> np.ndarray:
    """Vectorized exact count of 2x2 crossings for a batch (M, c, s)."""
    M, c, s = B_batch.shape
    if c < 2 or s < 2:
        return np.zeros(M, dtype=np.int32)
    Bb = B_batch.astype(bool)
    r1 = Bb[:, :, None, :]
    r2 = Bb[:, None, :, :]
    c10 = (r1 & ~r2).sum(axis=3)
    c01 = (~r1 & r2).sum(axis=3)
    return ((c10 * c01).sum(axis=(1, 2)) // 2).astype(np.int32)


def find_2x2_crossings(B: np.ndarray, limit: Optional[int] = None) -> List[Tuple[int, int, int, int, str]]:
    """Find 2x2 crossings (r1, r2, c1, c2, pattern) in B."""
    c, s = B.shape
    res: List[Tuple[int, int, int, int, str]] = []
    for r1 in range(c):
        for r2 in range(r1 + 1, c):
            ones_only_r1 = [j for j in range(s) if B[r1, j] == 1 and B[r2, j] == 0]
            ones_only_r2 = [j for j in range(s) if B[r1, j] == 0 and B[r2, j] == 1]
            if not ones_only_r1 or not ones_only_r2:
                continue
            for j1 in ones_only_r1:
                for j2 in ones_only_r2:
                    c1, c2 = (j1, j2) if j1 < j2 else (j2, j1)
                    pat = "diag_10_01" if j1 < j2 else "anti_01_10"
                    res.append((r1, r2, c1, c2, pat))
                    if limit is not None and len(res) >= limit:
                        return res
    return res


def is_threshold_peeling(A: np.ndarray) -> Tuple[bool, List[int]]:
    """Exact combinatorial threshold check by peeling isolated (deg 0) or dominating (deg |V|-1) vertices.

    Returns (True, []) if threshold, or (False, residual_vertex_indices) where the induced
    subgraph on residual_vertex_indices has min degree >= 1 and max degree <= |V_res| - 2.
    """
    n = len(A)
    active = list(range(n))
    cur = A.copy()
    while len(active) > 0:
        d = cur.sum(axis=1)
        m = len(active)
        hit = -1
        for i in range(m):
            if d[i] == 0 or d[i] == m - 1:
                hit = i
                break
        if hit == -1:
            return False, active
        keep = [i for i in range(m) if i != hit]
        active = [active[i] for i in keep]
        cur = cur[np.ix_(keep, keep)]
    return True, []


def is_split_exact(A: np.ndarray) -> Tuple[bool, List[int], List[int]]:
    """Exact Hammer-Simeone split graph check, returning (is_split, clique_K, indep_I)."""
    n = len(A)
    deg = A.sum(axis=1)
    order = np.argsort(-deg, kind="stable")
    d_sorted = deg[order]
    c = 0
    for i in range(n):
        if d_sorted[i] >= i:
            c = i + 1
        else:
            break
    lhs = int(d_sorted[:c].sum())
    rhs = c * (c - 1) + int(d_sorted[c:].sum())
    if lhs != rhs:
        return False, [], []
    K = [int(x) for x in order[:c]]
    I = [int(x) for x in order[c:]]
    # Direct verification on A
    AK = A[np.ix_(K, K)]
    if c > 0 and int(AK.sum()) != c * (c - 1):
        return False, [], []
    AI = A[np.ix_(I, I)]
    if len(I) > 0 and int(AI.sum()) != 0:
        return False, [], []
    return True, K, I


def find_induced_P4(A: np.ndarray) -> Optional[Tuple[int, int, int, int]]:
    """Find an explicit induced P4 (a-b-c-d) in A, or None if P4-free."""
    n = len(A)
    for b in range(n):
        nb = np.flatnonzero(A[b])
        for c in nb:
            if c <= b:
                continue
            # a adjacent to b, not c; d adjacent to c, not b; a not adjacent to d
            cand_a = [int(a) for a in nb if a != c and A[a, c] == 0]
            if not cand_a:
                continue
            nc = np.flatnonzero(A[c])
            cand_d = [int(d) for d in nc if d != b and A[d, b] == 0]
            for a in cand_a:
                for d in cand_d:
                    if a != d and A[a, d] == 0:
                        return (a, int(b), int(c), d)
    return None


def verify_induced_P4(A: np.ndarray, quad: Sequence[int]) -> bool:
    """Verify directly on adjacency matrix A that quad=(a,b,c,d) induces a path a-b-c-d."""
    if len(quad) != 4 or len(set(quad)) != 4:
        return False
    sub = A[np.ix_(quad, quad)]
    target = np.array(
        [
            [0, 1, 0, 0],
            [1, 0, 1, 0],
            [0, 1, 0, 1],
            [0, 0, 1, 0],
        ],
        dtype=np.int8,
    )
    return bool(np.array_equal(sub, target))


def sort_incidence(B: np.ndarray) -> np.ndarray:
    """Sort rows by descending sum (tiebreak lexicographically desc) and cols similarly."""
    if B.size == 0:
        return B.copy()
    M = B.copy()
    for _ in range(3):
        r_keys = [(-int(row.sum()), tuple(-int(x) for x in row)) for row in M]
        r_ord = sorted(range(M.shape[0]), key=lambda i: r_keys[i])
        M = M[r_ord, :]
        c_keys = [(-int(M[:, j].sum()), tuple(-int(x) for x in M[:, j])) for j in range(M.shape[1])]
        c_ord = sorted(range(M.shape[1]), key=lambda j: c_keys[j])
        M = M[:, c_ord]
    return M


def ferrers_fit_dp(M: np.ndarray) -> Tuple[int, np.ndarray]:
    """Exact minimum Hamming distance from M (fixed row/col order) to a non-increasing Ferrers matrix."""
    c, s = M.shape
    # Row i chooses r_i in 0..s with s >= r_0 >= r_1 >= ... >= r_{c-1} >= 0
    # Cost of row i having r_i leading 1s:
    row_cost = np.zeros((c, s + 1), dtype=np.int32)
    for i in range(c):
        ones_total = int(M[i].sum())
        pref_ones = 0
        row_cost[i, 0] = ones_total  # all 1s become mistakes
        for r in range(1, s + 1):
            pref_ones += int(M[i, r - 1])
            # r - pref_ones zeros turned to 1s, plus (ones_total - pref_ones) 1s turned to 0s
            row_cost[i, r] = (r - pref_ones) + (ones_total - pref_ones)

    dp = np.full((c, s + 1), 10**9, dtype=np.int32)
    parent = np.zeros((c, s + 1), dtype=np.int32)
    dp[0, :] = row_cost[0, :]
    for i in range(1, c):
        best_val = 10**9
        best_prev = s
        for r in range(s, -1, -1):
            if dp[i - 1, r] < best_val:
                best_val = dp[i - 1, r]
                best_prev = r
            dp[i, r] = best_val + row_cost[i, r]
            parent[i, r] = best_prev

    best_r = int(np.argmin(dp[c - 1]))
    best_dist = int(dp[c - 1, best_r])
    r_seq = [0] * c
    cur_r = best_r
    for i in range(c - 1, -1, -1):
        r_seq[i] = cur_r
        cur_r = int(parent[i, cur_r])
    return best_dist, ferrers_from_row_counts(r_seq, s)


def min_hamming_to_threshold(A: np.ndarray) -> Tuple[int, Optional[np.ndarray]]:
    """Compute minimum Hamming distance in B (for canonical sorted incidence) to a Ferrers matrix.

    Also checks small row/col swaps around tied sums to refine the upper bound.
    """
    is_sp, K, I = is_split_exact(A)
    if not is_sp:
        return -1, None
    if len(K) <= 1 or len(I) <= 1:
        return 0, None
    B = A[np.ix_(K, I)]
    Ms = sort_incidence(B)
    best_d, best_F = ferrers_fit_dp(Ms)
    if best_d <= 1:
        return best_d, best_F
    # Also try sorting rows/cols by ascending tiebreak or swapping equal-sum rows/cols
    c, s = Ms.shape
    for r1 in range(c):
        for r2 in range(r1 + 1, c):
            if Ms[r1].sum() == Ms[r2].sum():
                M2 = Ms.copy()
                M2[[r1, r2]] = M2[[r2, r1]]
                d2, F2 = ferrers_fit_dp(M2)
                if d2 < best_d:
                    best_d, best_F = d2, F2
    for c1 in range(s):
        for c2 in range(c1 + 1, s):
            if Ms[:, c1].sum() == Ms[:, c2].sum():
                M2 = Ms.copy()
                M2[:, [c1, c2]] = M2[:, [c2, c1]]
                d2, F2 = ferrers_fit_dp(M2)
                if d2 < best_d:
                    best_d, best_F = d2, F2
    return best_d, best_F


def adj_to_hex(A: np.ndarray) -> str:
    """Encode upper triangle of adjacency matrix A as hex string (compatible with ../search.py)."""
    u, v = np.triu_indices(len(A), 1)
    bits = A[u, v]
    val = 0
    for i, bit in enumerate(bits):
        if bit:
            val |= 1 << i
    return hex(val)


def hex_to_adj(hexstr: str, n: int) -> np.ndarray:
    """Decode hex string back to n x n adjacency matrix."""
    val = int(hexstr, 16)
    A = np.zeros((n, n), dtype=np.int8)
    u, v = np.triu_indices(n, 1)
    for i, (r, c) in enumerate(zip(u, v)):
        if (val >> i) & 1:
            A[r, c] = A[c, r] = 1
    return A


def graph_signature(A: np.ndarray) -> Tuple[int, int, Tuple[int, ...], Tuple[int, ...]]:
    """Fast isomorphism-invariant signature using (n, m, sorted degrees, sorted 2-hop degree sums)."""
    n = len(A)
    deg = A.sum(axis=1, dtype=np.int32)
    m = int(deg.sum()) // 2
    two_hop = A @ deg
    pairs = sorted(((int(deg[i]), int(two_hop[i])) for i in range(n)), reverse=True)
    return (n, m, tuple(p[0] for p in pairs), tuple(p[1] for p in pairs))


def are_isomorphic(A1: np.ndarray, A2: np.ndarray) -> bool:
    """Exact graph isomorphism check via invariant-guided backtracking (fast for n <= 16)."""
    if A1.shape != A2.shape:
        return False
    n = len(A1)
    if int(A1.sum()) != int(A2.sum()):
        return False
    d1 = A1.sum(axis=1, dtype=np.int32)
    d2 = A2.sum(axis=1, dtype=np.int32)
    if sorted(d1.tolist()) != sorted(d2.tolist()):
        return False
    # Vertex invariants: (deg, sorted neighbor degrees, 2-hop deg sum)
    def invs(A, d):
        res = []
        for i in range(n):
            nb = np.flatnonzero(A[i])
            res.append((int(d[i]), tuple(sorted(int(d[j]) for j in nb))))
        return res

    inv1 = invs(A1, d1)
    inv2 = invs(A2, d2)
    if sorted(inv1) != sorted(inv2):
        return False

    # Group vertices by invariant, order rarest groups first
    groups1 = {}
    groups2 = {}
    for i in range(n):
        groups1.setdefault(inv1[i], []).append(i)
        groups2.setdefault(inv2[i], []).append(i)
    order = sorted(range(n), key=lambda i: (len(groups1[inv1[i]]), -d1[i]))
    cands = [groups2[inv1[v]] for v in order]

    mapping = [-1] * n
    used = [False] * n

    def backtrack(idx: int) -> bool:
        if idx == n:
            return True
        u = order[idx]
        for w in cands[idx]:
            if used[w]:
                continue
            ok = True
            for prev_idx in range(idx):
                pu = order[prev_idx]
                if A1[u, pu] != A2[w, mapping[pu]]:
                    ok = False
                    break
            if ok:
                mapping[u] = w
                used[w] = True
                if backtrack(idx + 1):
                    return True
                used[w] = False
                mapping[u] = -1
        return False

    return backtrack(0)
