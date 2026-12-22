#!/usr/bin/env python3
"""
Phase 1 extremal search for Brouwer's Laplacian sum conjecture (n = 11..16)
via alternating top-k eigenspace projector and edge-thresholding (d_uv^2 > 1),
with degenerate eigenspace sampling, perturbations/tie-breaking, and targeted
exploration of nonthreshold near-extremal graphs.

Conjecture (Brouwer 2008):
  For every simple graph G on n vertices with m edges and Laplacian eigenvalues
  mu_1 >= mu_2 >= ... >= mu_n = 0, and every k in {1, ..., n}:
      S_k(G) := sum_{i=1}^k mu_i(G) <= m + k(k+1)/2.

Define the excess/gap:
      Delta_k(G) := S_k(G) - (m + k(k+1)/2).
A counterexample has Delta_k(G) > 0. Equality is Delta_k(G) == 0.

Exact variational reformulation:
  S_k(G) - m = max_{P^2 = P = P^T, rank(P) = k} sum_{uv in E(G)} (||p_u - p_v||^2 - 1),
where p_u = P e_u. Alternating between:
  (1) P <- orthogonal projector onto a top-k eigenspace of L(G),
  (2) E <- { {u, v} : ||p_u - p_v||^2 > 1 } (with tie-breaking / perturbations),
monotonically maximizes tr(P L) - |E|.

Single-process, single-thread BLAS execution.
"""

from __future__ import annotations

import os
# Enforce single-threaded linear algebra for reproducible single-process execution.
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import argparse
import csv
import json
import math
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np


# ---------------------------------------------------------------------------
# Graph utilities: encoding, invariants, threshold / split classification
# ---------------------------------------------------------------------------

def adj_to_bitmask(adj: np.ndarray) -> int:
    """Encode upper triangle of symmetric 0/1 adj matrix into an int bitmask."""
    n = adj.shape[0]
    mask = 0
    bit = 0
    for j in range(1, n):
        col = adj[:j, j]
        for i in range(j):
            if col[i]:
                mask |= (1 << bit)
            bit += 1
    return mask


def bitmask_to_adj(mask: int, n: int) -> np.ndarray:
    adj = np.zeros((n, n), dtype=np.uint8)
    bit = 0
    for j in range(1, n):
        for i in range(j):
            if (mask >> bit) & 1:
                adj[i, j] = 1
                adj[j, i] = 1
            bit += 1
    return adj


def adj_to_edges(adj: np.ndarray) -> List[Tuple[int, int]]:
    n = adj.shape[0]
    iu, ju = np.triu_indices(n, k=1)
    idx = np.flatnonzero(adj[iu, ju])
    return [(int(iu[t]), int(ju[t])) for t in idx]


def adj_to_graph6(adj: np.ndarray) -> str:
    """Standard McKay graph6 encoding (valid for n <= 62)."""
    n = adj.shape[0]
    if n > 62:
        raise ValueError("graph6 helper supports n <= 62")
    bits: List[int] = []
    for j in range(1, n):
        for i in range(j):
            bits.append(1 if adj[i, j] else 0)
    while len(bits) % 6 != 0:
        bits.append(0)
    chars = [chr(n + 63)]
    for t in range(0, len(bits), 6):
        val = 0
        for b in range(6):
            val = (val << 1) | bits[t + b]
        chars.append(chr(val + 63))
    return "".join(chars)


def graph6_to_adj(g6: str) -> np.ndarray:
    """Decode standard McKay graph6 string (n <= 62)."""
    n = ord(g6[0]) - 63
    bits: List[int] = []
    for ch in g6[1:]:
        v = ord(ch) - 63
        for s in range(5, -1, -1):
            bits.append((v >> s) & 1)
    adj = np.zeros((n, n), dtype=np.uint8)
    idx = 0
    for j in range(1, n):
        for i in range(j):
            if bits[idx]:
                adj[i, j] = 1
                adj[j, i] = 1
            idx += 1
    return adj


def is_threshold(adj: np.ndarray) -> bool:
    """Exact O(n^2) threshold graph test by peeling isolated or universal vertices."""
    n = adj.shape[0]
    if n <= 3:
        return True
    active = [True] * n
    deg = [int(adj[i].sum()) for i in range(n)]
    rem = n
    while rem > 1:
        found = -1
        for i in range(n):
            if active[i] and (deg[i] == 0 or deg[i] == rem - 1):
                found = i
                break
        if found == -1:
            return False
        active[found] = False
        is_univ = (deg[found] == rem - 1)
        if is_univ:
            for j in range(n):
                if active[j]:
                    deg[j] -= 1
        rem -= 1
    return True


def is_split(adj: np.ndarray) -> bool:
    """Exact Hammer-Simeone characterization of split graphs."""
    degs = sorted((int(x) for x in adj.sum(axis=1)), reverse=True)
    m_hs = 0
    for i, d in enumerate(degs, start=1):
        if d >= i - 1:
            m_hs = i
        else:
            break
    lhs = sum(degs[:m_hs])
    rhs = m_hs * (m_hs - 1) + sum(degs[m_hs:])
    return lhs == rhs


def forbidden_threshold_witness(adj: np.ndarray) -> Dict[str, Optional[List[int]]]:
    """Find first induced P4, C4, or 2K2 (if any) for saved witness annotation."""
    n = adj.shape[0]
    res: Dict[str, Optional[List[int]]] = {"P4": None, "C4": None, "2K2": None}
    for a in range(n):
        for b in range(a + 1, n):
            for c in range(b + 1, n):
                for d in range(c + 1, n):
                    sub = adj[[a, b, c, d]][:, [a, b, c, d]]
                    m_sub = int(sub.sum()) // 2
                    if m_sub == 2 and res["2K2"] is None:
                        if int(sub.sum(axis=1).max()) == 1:
                            res["2K2"] = [a, b, c, d]
                    elif m_sub == 3 and res["P4"] is None:
                        ds = sorted(int(x) for x in sub.sum(axis=1))
                        if ds == [1, 1, 2, 2]:
                            res["P4"] = [a, b, c, d]
                    elif m_sub == 4 and res["C4"] is None:
                        ds = sorted(int(x) for x in sub.sum(axis=1))
                        if ds == [2, 2, 2, 2]:
                            res["C4"] = [a, b, c, d]
                    if res["P4"] is not None and res["C4"] is not None and res["2K2"] is not None:
                        return res
    return res


def is_connected(adj: np.ndarray) -> bool:
    n = adj.shape[0]
    if n <= 1:
        return True
    seen = [False] * n
    stack = [0]
    seen[0] = True
    count = 1
    while stack:
        u = stack.pop()
        row = adj[u]
        for v in range(n):
            if row[v] and not seen[v]:
                seen[v] = True
                count += 1
                stack.append(v)
    return count == n


def num_components(adj: np.ndarray) -> int:
    n = adj.shape[0]
    seen = [False] * n
    comps = 0
    for s in range(n):
        if not seen[s]:
            comps += 1
            stack = [s]
            seen[s] = True
            while stack:
                u = stack.pop()
                row = adj[u]
                for v in range(n):
                    if row[v] and not seen[v]:
                        seen[v] = True
                        stack.append(v)
    return comps


def laplacian(adj: np.ndarray) -> np.ndarray:
    a = adj.astype(np.float64, copy=False)
    return np.diag(a.sum(axis=1)) - a


def evaluate_graph(adj: np.ndarray, k: int) -> Tuple[float, float, int, np.ndarray]:
    """Return (delta_k, S_k, m, ascending_eigenvalues)."""
    n = adj.shape[0]
    L = laplacian(adj)
    w = np.linalg.eigvalsh(L)
    s_k = float(w[-k:].sum())
    m = int(adj.sum()) // 2
    bound = m + k * (k + 1) // 2
    return s_k - bound, s_k, m, w


def wl1_colors(adj: np.ndarray, rounds: int = 5) -> List[int]:
    """1-WL color refinement for fast invariant hashing and isomorphism pruning."""
    n = adj.shape[0]
    colors = [int(adj[i].sum()) for i in range(n)]
    for _ in range(rounds):
        sigs = []
        for i in range(n):
            nb = sorted(colors[j] for j in range(n) if adj[i, j])
            sigs.append((colors[i], tuple(nb)))
        palette: Dict[Tuple, int] = {}
        new_colors = []
        for s in sigs:
            if s not in palette:
                palette[s] = len(palette)
            new_colors.append(palette[s])
        if len(set(new_colors)) == len(set(colors)):
            colors = new_colors
            break
        colors = new_colors
    return colors


def invariant_key(adj: np.ndarray) -> Tuple:
    """Fast isomorphism-invariant key (not guaranteed complete, refined by exact check)."""
    n = adj.shape[0]
    m = int(adj.sum()) // 2
    degs = tuple(sorted(int(x) for x in adj.sum(axis=1)))
    cols = wl1_colors(adj)
    col_hist = tuple(sorted(cols))
    w = np.linalg.eigvalsh(laplacian(adj))
    spec = tuple(round(float(x), 7) for x in w)
    # Complement degree/WL invariant adds extra power cheaply
    return (n, m, degs, col_hist, spec)


def are_isomorphic(a1: np.ndarray, a2: np.ndarray, max_nodes: int = 20000) -> bool:
    """Exact backtracking graph isomorphism test guided by 1-WL color classes."""
    n = a1.shape[0]
    if n != a2.shape[0] or int(a1.sum()) != int(a2.sum()):
        return False
    c1 = wl1_colors(a1)
    c2 = wl1_colors(a2)
    # Map colors canonically by (color_signature) using simultaneous refinement
    # Quick canonicalization via sorted degree/neighborhood signatures
    def canon_colors(adj: np.ndarray) -> List[int]:
        colors = [int(adj[i].sum()) for i in range(n)]
        for _ in range(n):
            sigs = []
            for i in range(n):
                nb = tuple(sorted(colors[j] for j in range(n) if adj[i, j]))
                sigs.append((colors[i], nb))
            uniq = sorted(set(sigs))
            mp = {s: idx for idx, s in enumerate(uniq)}
            new_c = [mp[s] for s in sigs]
            if new_c == colors:
                break
            colors = new_c
        return colors

    # Simultaneous label map: need matching sorted signature lists
    def refine(adj: np.ndarray, colors: List[int]) -> Tuple[List[int], List[Tuple]]:
        sigs = []
        for i in range(n):
            nb = tuple(sorted(colors[j] for j in range(n) if adj[i, j]))
            sigs.append((colors[i], nb))
        return colors, sigs

    c1 = [int(a1[i].sum()) for i in range(n)]
    c2 = [int(a2[i].sum()) for i in range(n)]
    for _ in range(n):
        _, s1 = refine(a1, c1)
        _, s2 = refine(a2, c2)
        if sorted(s1) != sorted(s2):
            return False
        uniq = sorted(set(s1))
        mp = {s: idx for idx, s in enumerate(uniq)}
        nc1 = [mp[s] for s in s1]
        nc2 = [mp[s] for s in s2]
        if nc1 == c1:
            c1, c2 = nc1, nc2
            break
        c1, c2 = nc1, nc2

    classes1: Dict[int, List[int]] = {}
    classes2: Dict[int, List[int]] = {}
    for i in range(n):
        classes1.setdefault(c1[i], []).append(i)
        classes2.setdefault(c2[i], []).append(i)
    if set(classes1.keys()) != set(classes2.keys()):
        return False
    for k in classes1:
        if len(classes1[k]) != len(classes2[k]):
            return False

    order = []
    for k in sorted(classes1.keys(), key=lambda key: (len(classes1[key]), key)):
        order.extend(classes1[k])

    p1 = [-1] * n
    used2 = [False] * n
    nodes = [0]

    def dfs(pos: int) -> bool:
        if pos == n:
            return True
        nodes[0] += 1
        if nodes[0] > max_nodes:
            # Conservative: treat as potentially isomorphic only if caller handles it,
            # here fall back to False? Better return True to avoid spurious duplicates?
            # Actually return False so we don't drop a real graph; note in metadata.
            return False
        u = order[pos]
        cu = c1[u]
        for v in classes2[cu]:
            if used2[v]:
                continue
            ok = True
            for q in range(pos):
                u2 = order[q]
                if a1[u, u2] != a2[v, p1[u2]]:
                    ok = False
                    break
            if ok:
                p1[u] = v
                used2[v] = True
                if dfs(pos + 1):
                    return True
                used2[v] = False
                p1[u] = -1
        return False

    return dfs(0)


# ---------------------------------------------------------------------------
# Witness pool: stores best overall and best nonthreshold distinct graphs
# ---------------------------------------------------------------------------

@dataclass
class WitnessRecord:
    n: int
    k: int
    delta_k: float
    s_k: float
    m: int
    bound: int
    is_threshold: bool
    is_split: bool
    connected: bool
    components: int
    g6: str
    bitmask: int
    adj: np.ndarray
    source: str
    mu_k: float
    mu_k1: float
    deg_seq: List[int]


class PairTracker:
    """Tracks top overall, top nonthreshold, and top non-split witnesses for one (n, k)."""

    def __init__(self, n: int, k: int, max_overall: int = 20, max_nonthresh: int = 40,
                 max_nonsplit: int = 20, gap_tol: float = 1e-7):
        self.n = n
        self.k = k
        self.max_overall = max_overall
        self.max_nonthresh = max_nonthresh
        self.max_nonsplit = max_nonsplit
        self.gap_tol = gap_tol

        self.best_delta = -1e9
        self.best_nonthresh_delta = -1e9
        self.best_nonsplit_delta = -1e9

        self.seen_masks: Set[int] = set()
        self.seen_keys: Dict[Tuple, List[np.ndarray]] = {}
        self.overall: List[WitnessRecord] = []
        self.nonthresh: List[WitnessRecord] = []
        self.nonsplit: List[WitnessRecord] = []

        self.total_evals = 0
        self.counterexamples: List[WitnessRecord] = []

        # Track histogram of best fixed-point deltas for diagnostics
        self.fixed_point_deltas: List[float] = []
        self.fixed_point_thresh_count = 0
        self.fixed_point_nonthresh_count = 0
        self.deg_eig_hits = 0
        self.dist_tie_hits = 0
        self.alt_fixed_exits = 0
        self.alt_cycle_exits = 0
        self.alt_maxstep_exits = 0

    def _is_dup(self, adj: np.ndarray, mask: int) -> bool:
        if mask in self.seen_masks:
            return True
        key = invariant_key(adj)
        bucket = self.seen_keys.get(key)
        if bucket is not None:
            for prev in bucket:
                if are_isomorphic(adj, prev):
                    self.seen_masks.add(mask)
                    return True
        return False

    def _register_unique(self, adj: np.ndarray, mask: int) -> None:
        self.seen_masks.add(mask)
        key = invariant_key(adj)
        self.seen_keys.setdefault(key, []).append(adj.copy())

    def consider(self, adj: np.ndarray, delta_k: float, s_k: float, m: int,
                 w: np.ndarray, source: str, force_record_threshold: Optional[bool] = None) -> bool:
        """
        Consider graph for top lists. Returns True if newly added to any list
        or improved a best score.
        """
        self.total_evals += 1
        improved = False

        if delta_k > self.best_delta + self.gap_tol:
            self.best_delta = delta_k
            improved = True

        # Fast reject before threshold/iso check if clearly worse than cutoff
        overall_cutoff = (self.overall[-1].delta_k - 1e-6) if len(self.overall) >= self.max_overall else -1e9
        nt_cutoff = (self.nonthresh[-1].delta_k - 1e-6) if len(self.nonthresh) >= self.max_nonthresh else -1e9
        ns_cutoff = (self.nonsplit[-1].delta_k - 1e-6) if len(self.nonsplit) >= self.max_nonsplit else -1e9

        if delta_k <= 1e-9 and delta_k < overall_cutoff and delta_k < nt_cutoff and delta_k < ns_cutoff:
            return improved

        # Check threshold status cheaply
        thresh = is_threshold(adj) if force_record_threshold is None else force_record_threshold
        if not thresh and delta_k > self.best_nonthresh_delta + self.gap_tol:
            self.best_nonthresh_delta = delta_k
            improved = True

        need_overall = delta_k > 1e-9 or delta_k >= overall_cutoff
        need_nt = (not thresh) and (delta_k > 1e-9 or delta_k >= nt_cutoff)
        split_flag: Optional[bool] = None
        need_ns = False
        if not thresh and delta_k >= ns_cutoff:
            split_flag = is_split(adj)
            if not split_flag:
                if delta_k > self.best_nonsplit_delta + self.gap_tol:
                    self.best_nonsplit_delta = delta_k
                    improved = True
                need_ns = True

        if not (need_overall or need_nt or need_ns):
            return improved

        mask = adj_to_bitmask(adj)
        if self._is_dup(adj, mask):
            return improved

        if split_flag is None:
            split_flag = True if thresh else is_split(adj)
        self._register_unique(adj, mask)

        rec = WitnessRecord(
            n=self.n,
            k=self.k,
            delta_k=float(delta_k),
            s_k=float(s_k),
            m=int(m),
            bound=int(m + self.k * (self.k + 1) // 2),
            is_threshold=bool(thresh),
            is_split=bool(split_flag),
            connected=is_connected(adj),
            components=num_components(adj),
            g6=adj_to_graph6(adj),
            bitmask=int(mask),
            adj=adj.copy(),
            source=source,
            mu_k=float(w[-self.k]),
            mu_k1=float(w[-self.k - 1]) if self.k < self.n else 0.0,
            deg_seq=sorted((int(x) for x in adj.sum(axis=1)), reverse=True),
        )

        if delta_k > 1e-7:
            self.counterexamples.append(rec)

        def insert(lst: List[WitnessRecord], max_len: int) -> None:
            lst.append(rec)
            lst.sort(key=lambda r: (-r.delta_k, r.is_threshold, r.m, r.g6))
            if len(lst) > max_len:
                del lst[max_len:]

        if need_overall:
            insert(self.overall, self.max_overall)
        if need_nt:
            insert(self.nonthresh, self.max_nonthresh)
        if need_ns:
            insert(self.nonsplit, self.max_nonsplit)
        return True

    def record_fixed_point(self, delta_k: float, thresh: bool) -> None:
        self.fixed_point_deltas.append(float(delta_k))
        if thresh:
            self.fixed_point_thresh_count += 1
        else:
            self.fixed_point_nonthresh_count += 1


# ---------------------------------------------------------------------------
# Projector helpers
# ---------------------------------------------------------------------------

def projector_dists(U: np.ndarray) -> np.ndarray:
    """Given U (n x k) with orthonormal columns, return D_uv = ||p_u - p_v||^2."""
    P = U @ U.T
    diag = np.diag(P)
    D = diag[:, None] + diag[None, :] - 2.0 * P
    np.fill_diagonal(D, 0.0)
    return D


def random_haar_basis(n: int, k: int, rng: np.random.Generator, orth_ones: bool = True) -> np.ndarray:
    """Sample a Haar-random n x k orthonormal basis (optionally orthogonal to 1)."""
    X = rng.standard_normal((n, k))
    if orth_ones:
        X = X - X.mean(axis=0, keepdims=True)
    Q, _ = np.linalg.qr(X)
    return Q


def basis_from_points(X: np.ndarray) -> np.ndarray:
    """Center X (n x k) and return orthonormal left singular vectors spanning 1^perp."""
    Xc = X - X.mean(axis=0, keepdims=True)
    U, _, _ = np.linalg.svd(Xc, full_matrices=False)
    k = X.shape[1]
    return U[:, :k]


def topk_basis(
    L: np.ndarray,
    k: int,
    rng: np.random.Generator,
    sample_degenerate: bool = True,
    deg_tol: float = 1e-8,
    matrix_noise: float = 0.0,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Return (U_k, eigenvalues_ascending) for L.
    If sample_degenerate is True and mu_k approx mu_{k+1}, sample a Haar-random
    subspace within the tied eigenspace. If matrix_noise > 0, perturb L symmetrically.
    """
    n = L.shape[0]
    if matrix_noise > 0.0:
        Z = rng.standard_normal((n, n))
        Z = 0.5 * (Z + Z.T)
        # Keep 1 in the nullspace so perturbation is Laplacian-like
        Z -= Z.mean(axis=0, keepdims=True)
        Z -= Z.mean(axis=1, keepdims=True)
        w, V = np.linalg.eigh(L + matrix_noise * Z)
    else:
        w, V = np.linalg.eigh(L)

    if sample_degenerate and k < n:
        lam = w[-k]
        if abs(lam - w[-k - 1]) <= deg_tol:
            above = np.flatnonzero(w > lam + deg_tol)
            tied = np.flatnonzero(np.abs(w - lam) <= deg_tol)
            need = k - len(above)
            if 0 < need < len(tied):
                G = rng.standard_normal((len(tied), need))
                Q, _ = np.linalg.qr(G)
                U_tied = V[:, tied] @ Q
                if len(above) > 0:
                    U = np.concatenate([V[:, above], U_tied], axis=1)
                else:
                    U = U_tied
                return U, w
    return V[:, -k:], w


def threshold_graph_from_D(
    D: np.ndarray,
    rng: np.random.Generator,
    tie_tol: float = 1e-8,
    tie_mode: str = "random",
    prev_adj: Optional[np.ndarray] = None,
    d_noise: float = 0.0,
    force_nonthreshold: bool = False,
) -> np.ndarray:
    """
    Build simple adjacency matrix with edges where D_uv > 1.
    Handles ties |D_uv - 1| <= tie_tol via:
      - 'strict_gt': exclude ties
      - 'ge': include ties
      - 'random': include each tie with prob 0.5
      - 'flip_prev': flip tied edges relative to prev_adj
      - 'keep_prev': keep tied edges as in prev_adj
    If force_nonthreshold is True and result is threshold, flip the pair(s)
    closest to 1 that break thresholdness.
    """
    n = D.shape[0]
    iu, ju = np.triu_indices(n, k=1)
    vals = D[iu, ju]
    if d_noise > 0.0:
        vals = vals + rng.normal(0.0, d_noise, size=vals.shape)

    diff = vals - 1.0
    edges = diff > tie_tol
    ties = np.abs(diff) <= tie_tol
    if np.any(ties):
        if tie_mode == "strict_gt":
            pass
        elif tie_mode == "ge":
            edges[ties] = True
        elif tie_mode == "random":
            edges[ties] = rng.random(int(ties.sum())) < 0.5
        elif tie_mode == "flip_prev" and prev_adj is not None:
            edges[ties] = (prev_adj[iu[ties], ju[ties]] == 0)
        elif tie_mode == "keep_prev" and prev_adj is not None:
            edges[ties] = (prev_adj[iu[ties], ju[ties]] != 0)
        else:
            edges[ties] = rng.random(int(ties.sum())) < 0.5

    adj = np.zeros((n, n), dtype=np.uint8)
    adj[iu, ju] = edges.astype(np.uint8)
    adj[ju, iu] = adj[iu, ju]

    if force_nonthreshold and is_threshold(adj):
        # Try flipping single pairs ordered by |D_uv - 1|
        order = np.argsort(np.abs(diff))
        for idx in order[:25]:
            i, j = int(iu[idx]), int(ju[idx])
            adj[i, j] ^= 1
            adj[j, i] ^= 1
            if not is_threshold(adj):
                return adj
            adj[i, j] ^= 1
            adj[j, i] ^= 1
        # If no single flip broke thresholdness, flip 2 smallest-margin pairs
        for a in range(min(10, len(order))):
            i1, j1 = int(iu[order[a]]), int(ju[order[a]])
            adj[i1, j1] ^= 1
            adj[j1, i1] ^= 1
            for b in range(a + 1, min(12, len(order))):
                i2, j2 = int(iu[order[b]]), int(ju[order[b]])
                adj[i2, j2] ^= 1
                adj[j2, i2] ^= 1
                if not is_threshold(adj):
                    return adj
                adj[i2, j2] ^= 1
                adj[j2, i2] ^= 1
            adj[i1, j1] ^= 1
            adj[j1, i1] ^= 1
    return adj


# ---------------------------------------------------------------------------
# Graph initializers (threshold, split, nonthreshold, structured, geometric)
# ---------------------------------------------------------------------------

def init_erdos_renyi(n: int, rng: np.random.Generator, p: Optional[float] = None) -> np.ndarray:
    if p is None:
        p = float(rng.uniform(0.08, 0.92))
    iu, ju = np.triu_indices(n, k=1)
    e = (rng.random(len(iu)) < p).astype(np.uint8)
    adj = np.zeros((n, n), dtype=np.uint8)
    adj[iu, ju] = e
    adj[ju, iu] = e
    return adj


def init_split_graph(n: int, k: int, rng: np.random.Generator, mode: str = "random") -> np.ndarray:
    """Build K_r join I_{n-r} with optional nonthreshold bipartite interface / perturbations."""
    adj = np.zeros((n, n), dtype=np.uint8)
    if mode == "exact_split":
        r = k
    else:
        r = int(rng.integers(max(1, k - 2), min(n - 1, k + 2) + 1))
    # Clique on 0..r-1
    for i in range(r):
        for j in range(i + 1, r):
            adj[i, j] = adj[j, i] = 1
    if mode == "exact_split":
        for i in range(r):
            for j in range(r, n):
                adj[i, j] = adj[j, i] = 1
        return adj
    # Interface between clique and independent set
    p_cross = float(rng.uniform(0.35, 0.95))
    for i in range(r):
        for j in range(r, n):
            if rng.random() < p_cross:
                adj[i, j] = adj[j, i] = 1
    if mode == "nonthresh_split":
        # Ensure at least a 2K2 or P4 style edge deletion/addition in interface
        flips = int(rng.integers(1, 5))
        for _ in range(flips):
            u = int(rng.integers(0, r))
            v = int(rng.integers(r, n))
            adj[u, v] ^= 1
            adj[v, u] ^= 1
    elif mode == "perturbed_split":
        # Add few edges in I and delete few in K
        for _ in range(int(rng.integers(1, 4))):
            if n - r >= 2:
                u, v = rng.choice(np.arange(r, n), size=2, replace=False)
                adj[u, v] ^= 1
                adj[v, u] ^= 1
        for _ in range(int(rng.integers(0, 4))):
            if r >= 2:
                u, v = rng.choice(np.arange(0, r), size=2, replace=False)
                adj[u, v] ^= 1
                adj[v, u] ^= 1
    return adj


def init_threshold_graph(n: int, rng: np.random.Generator) -> np.ndarray:
    """Random threshold graph via adding isolated (0) or dominating (1) vertices."""
    adj = np.zeros((n, n), dtype=np.uint8)
    for t in range(1, n):
        if rng.random() < 0.5:
            adj[:t, t] = 1
            adj[t, :t] = 1
    return adj


def init_regular_or_circulant(n: int, rng: np.random.Generator) -> np.ndarray:
    """Random circulant graph (with optional 1-2 flips for symmetry breaking)."""
    adj = np.zeros((n, n), dtype=np.uint8)
    max_s = n // 2
    s_count = int(rng.integers(1, max(2, max_s)))
    shifts = rng.choice(np.arange(1, max_s + 1), size=s_count, replace=False)
    for i in range(n):
        for sh in shifts:
            j = (i + int(sh)) % n
            if i != j:
                adj[i, j] = adj[j, i] = 1
    if rng.random() < 0.5:
        for _ in range(int(rng.integers(1, 4))):
            u, v = rng.choice(n, size=2, replace=False)
            adj[u, v] ^= 1
            adj[v, u] ^= 1
    return adj


def init_block_graph(n: int, k: int, rng: np.random.Generator) -> np.ndarray:
    """Stochastic block model / planted partition graph."""
    blocks = int(rng.integers(2, min(6, max(3, k + 2))))
    assign = rng.integers(0, blocks, size=n)
    P_b = rng.uniform(0.0, 1.0, size=(blocks, blocks))
    P_b = 0.5 * (P_b + P_b.T)
    adj = np.zeros((n, n), dtype=np.uint8)
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < P_b[assign[i], assign[j]]:
                adj[i, j] = adj[j, i] = 1
    return adj


def init_bipartite_perturbed(n: int, k: int, rng: np.random.Generator) -> np.ndarray:
    """Complete/random bipartite graph, optionally with a few intra-part edges."""
    a = int(rng.integers(max(1, k - 1), n))
    adj = np.zeros((n, n), dtype=np.uint8)
    p = float(rng.uniform(0.4, 1.0))
    for i in range(a):
        for j in range(a, n):
            if rng.random() < p:
                adj[i, j] = adj[j, i] = 1
    if rng.random() < 0.7:
        for _ in range(int(rng.integers(1, 5))):
            u, v = rng.choice(n, size=2, replace=False)
            adj[u, v] ^= 1
            adj[v, u] ^= 1
    return adj


def init_geometric_projector(n: int, k: int, rng: np.random.Generator) -> np.ndarray:
    """Construct diverse rank-k projectors orthogonal to 1."""
    mode = rng.integers(0, 4)
    if mode == 0:
        # Haar-random Grassmannian element
        return random_haar_basis(n, k, rng, orth_ones=True)
    elif mode == 1:
        # Clustered points in R^k (k+1 clusters + jitter)
        c = int(rng.integers(2, min(n, k + 3) + 1))
        centers = rng.standard_normal((c, k))
        scale = float(rng.uniform(0.02, 0.5))
        assign = rng.integers(0, c, size=n)
        X = centers[assign] + scale * rng.standard_normal((n, k))
        return basis_from_points(X)
    elif mode == 2:
        # Two shells (mimicking split-like geometry with continuous deformation)
        r = int(rng.integers(max(1, k - 1), min(n - 1, k + 2) + 1))
        X = np.zeros((n, k))
        X[:r] = rng.standard_normal((r, k))
        norms = np.linalg.norm(X[:r], axis=1, keepdims=True) + 1e-12
        X[:r] = X[:r] / norms * float(rng.uniform(1.0, 4.0))
        X[r:] = float(rng.uniform(0.0, 0.8)) * rng.standard_normal((n - r, k))
        return basis_from_points(X)
    else:
        # Low-rank perturbation of exact K_k v I_{n-k} projector
        base = init_split_graph(n, k, rng, mode="exact_split")
        U, _ = topk_basis(laplacian(base), k, rng, sample_degenerate=True)
        alpha = float(rng.uniform(0.02, 0.8))
        X = U + alpha * rng.standard_normal((n, k))
        return basis_from_points(X)


# ---------------------------------------------------------------------------
# Alternating projector runner
# ---------------------------------------------------------------------------

def run_alternating_from_adj(
    adj0: np.ndarray,
    k: int,
    tracker: PairTracker,
    rng: np.random.Generator,
    max_steps: int = 30,
    source: str = "alt_adj",
    sample_degenerate: bool = True,
    tie_mode: str = "random",
    tie_tol: float = 1e-8,
    matrix_noise: float = 0.0,
    d_noise: float = 0.0,
    force_nonthreshold: bool = False,
) -> Tuple[np.ndarray, float, bool]:
    """Run alternating projector starting from graph adj0."""
    n = adj0.shape[0]
    adj = adj0.copy()
    seen_cycle: Dict[int, int] = {}
    best_adj = adj
    best_delta = -1e9
    best_thresh = True

    iu_d, ju_d = np.triu_indices(n, k=1)
    exit_reason = "maxstep"
    for step in range(max_steps):
        L = laplacian(adj)
        use_m_noise = matrix_noise if step < max_steps // 2 else 0.0
        U, w = topk_basis(
            L, k, rng,
            sample_degenerate=sample_degenerate,
            matrix_noise=use_m_noise,
        )
        # Always compute exact objective on unperturbed L
        if use_m_noise > 0.0:
            w_exact = np.linalg.eigvalsh(L)
        else:
            w_exact = w
        if k < n and abs(float(w_exact[-k] - w_exact[-k - 1])) <= 1e-8:
            tracker.deg_eig_hits += 1
        s_k = float(w_exact[-k:].sum())
        m = int(adj.sum()) // 2
        delta_k = s_k - (m + k * (k + 1) // 2)
        thresh = is_threshold(adj)
        tracker.consider(adj, delta_k, s_k, m, w_exact, source=source, force_record_threshold=thresh)

        if delta_k > best_delta:
            best_delta = delta_k
            best_adj = adj.copy()
            best_thresh = thresh

        mask = adj_to_bitmask(adj)
        if mask in seen_cycle:
            exit_reason = "cycle"
            break
        seen_cycle[mask] = step

        D = projector_dists(U)
        if np.any(np.abs(D[iu_d, ju_d] - 1.0) <= 1e-8):
            tracker.dist_tie_hits += 1
        cur_d_noise = d_noise if step < max_steps // 2 else 0.0
        next_adj = threshold_graph_from_D(
            D, rng,
            tie_tol=tie_tol,
            tie_mode=tie_mode,
            prev_adj=adj,
            d_noise=cur_d_noise,
            force_nonthreshold=force_nonthreshold,
        )
        if np.array_equal(next_adj, adj):
            exit_reason = "fixed"
            break
        adj = next_adj

    if exit_reason == "fixed":
        tracker.alt_fixed_exits += 1
    elif exit_reason == "cycle":
        tracker.alt_cycle_exits += 1
    else:
        tracker.alt_maxstep_exits += 1
    tracker.record_fixed_point(best_delta, best_thresh)
    return best_adj, best_delta, best_thresh


def run_alternating_from_basis(
    U0: np.ndarray,
    k: int,
    tracker: PairTracker,
    rng: np.random.Generator,
    max_steps: int = 30,
    source: str = "alt_proj",
    sample_degenerate: bool = True,
    tie_mode: str = "random",
    tie_tol: float = 1e-8,
    matrix_noise: float = 0.0,
    d_noise: float = 0.0,
    force_nonthreshold: bool = False,
) -> Tuple[np.ndarray, float, bool]:
    """Run alternating projector starting from an n x k orthonormal basis U0."""
    D0 = projector_dists(U0)
    adj0 = threshold_graph_from_D(
        D0, rng,
        tie_tol=tie_tol,
        tie_mode=tie_mode,
        d_noise=d_noise,
        force_nonthreshold=force_nonthreshold,
    )
    return run_alternating_from_adj(
        adj0, k, tracker, rng,
        max_steps=max_steps,
        source=source,
        sample_degenerate=sample_degenerate,
        tie_mode=tie_mode,
        tie_tol=tie_tol,
        matrix_noise=matrix_noise,
        d_noise=d_noise,
        force_nonthreshold=force_nonthreshold,
    )


# ---------------------------------------------------------------------------
# Perturbation / local search / nonthreshold exploration
# ---------------------------------------------------------------------------

def steepest_1flip_ascent(
    adj0: np.ndarray,
    k: int,
    tracker: PairTracker,
    nonthreshold_only: bool = False,
    max_rounds: int = 12,
    source: str = "1flip",
) -> Tuple[np.ndarray, float]:
    """Exhaustive 1-edge flip steepest ascent from adj0."""
    n = adj0.shape[0]
    iu, ju = np.triu_indices(n, k=1)
    adj = adj0.copy()
    cur_delta, s_k, m, w = evaluate_graph(adj, k)
    tracker.consider(adj, cur_delta, s_k, m, w, source=source)

    for _ in range(max_rounds):
        best_move: Optional[Tuple[int, int]] = None
        best_val = cur_delta + 1e-10
        best_tuple = None
        for idx in range(len(iu)):
            i, j = int(iu[idx]), int(ju[idx])
            adj[i, j] ^= 1
            adj[j, i] ^= 1
            d, sk, mm, ww = evaluate_graph(adj, k)
            if nonthreshold_only:
                th = is_threshold(adj)
                tracker.consider(adj, d, sk, mm, ww, source=source, force_record_threshold=th)
                if not th and d > best_val:
                    best_val = d
                    best_move = (i, j)
                    best_tuple = (d, sk, mm, ww)
            else:
                tracker.consider(adj, d, sk, mm, ww, source=source)
                if d > best_val:
                    best_val = d
                    best_move = (i, j)
                    best_tuple = (d, sk, mm, ww)
            adj[i, j] ^= 1
            adj[j, i] ^= 1
        if best_move is None:
            break
        i, j = best_move
        adj[i, j] ^= 1
        adj[j, i] ^= 1
        cur_delta = best_val
    return adj, cur_delta


def enumerate_1flip_neighborhood(
    adj0: np.ndarray,
    k: int,
    tracker: PairTracker,
    source: str = "nbhd_1flip",
) -> List[Tuple[float, bool, np.ndarray]]:
    """Evaluate all 1-edge flips around adj0, recording any tight/nonthreshold neighbors."""
    n = adj0.shape[0]
    iu, ju = np.triu_indices(n, k=1)
    adj = adj0.copy()
    neighbors = []
    for idx in range(len(iu)):
        i, j = int(iu[idx]), int(ju[idx])
        adj[i, j] ^= 1
        adj[j, i] ^= 1
        d, sk, mm, ww = evaluate_graph(adj, k)
        th = is_threshold(adj)
        tracker.consider(adj, d, sk, mm, ww, source=source, force_record_threshold=th)
        if not th and d >= tracker.best_nonthresh_delta - 0.8:
            neighbors.append((d, th, adj.copy()))
        adj[i, j] ^= 1
        adj[j, i] ^= 1
    neighbors.sort(key=lambda x: -x[0])
    return neighbors[:12]


def perturb_projector_ties(
    adj0: np.ndarray,
    k: int,
    tracker: PairTracker,
    rng: np.random.Generator,
    n_trials: int = 16,
    source: str = "tie_perturb",
) -> None:
    """
    For a near-extremal graph adj0:
    1) Sample multiple bases from its (possibly degenerate) top-k eigenspace.
    2) Compute D_uv and perturb near-threshold edges (|D_uv - 1| small).
    3) Also add small Grassmannian noise to U and re-run alternating projector.
    """
    L = laplacian(adj0)
    for t in range(n_trials):
        U, _ = topk_basis(L, k, rng, sample_degenerate=True, deg_tol=1e-7)
        D = projector_dists(U)
        if t % 3 == 0:
            # Flip random subset of near-1 pairs (wider tolerance)
            tau = float(rng.choice([1e-6, 0.02, 0.08, 0.2]))
            next_adj = threshold_graph_from_D(D, rng, tie_tol=tau, tie_mode="random", prev_adj=adj0)
            run_alternating_from_adj(next_adj, k, tracker, rng, max_steps=18, source=source,
                                     sample_degenerate=True, tie_mode="random")
        elif t % 3 == 1:
            # Small Grassmannian perturbation forced nonthreshold
            alpha = float(rng.choice([0.03, 0.08, 0.18, 0.35]))
            U_p = basis_from_points(U + alpha * rng.standard_normal(U.shape))
            run_alternating_from_basis(U_p, k, tracker, rng, max_steps=18, source=f"{source}_nt",
                                       sample_degenerate=True, tie_mode="random", force_nonthreshold=True)
        else:
            # Soft noisy alternating projector
            dn = float(rng.choice([0.01, 0.05, 0.15]))
            next_adj = threshold_graph_from_D(D, rng, tie_tol=1e-7, tie_mode="flip_prev", prev_adj=adj0, d_noise=dn)
            run_alternating_from_adj(next_adj, k, tracker, rng, max_steps=18, source=f"{source}_dn",
                                     sample_degenerate=True, d_noise=dn * 0.5)


def simulated_annealing(
    adj0: np.ndarray,
    k: int,
    tracker: PairTracker,
    rng: np.random.Generator,
    steps: int = 400,
    nonthreshold_bias: float = 0.0,
    source: str = "sa",
) -> Tuple[np.ndarray, float]:
    """
    Single-edge flip (and occasional 2-edge swap) simulated annealing on Delta_k.
    If nonthreshold_bias > 0, penalizes threshold graphs to stay inside nonthreshold space.
    """
    n = adj0.shape[0]
    iu, ju = np.triu_indices(n, k=1)
    m_pairs = len(iu)
    adj = adj0.copy()
    cur_d, cur_sk, cur_m, cur_w = evaluate_graph(adj, k)
    cur_th = is_threshold(adj)
    cur_score = cur_d - (nonthreshold_bias if cur_th else 0.0)
    tracker.consider(adj, cur_d, cur_sk, cur_m, cur_w, source=source, force_record_threshold=cur_th)

    best_adj = adj.copy()
    best_d = cur_d

    t_start = 0.8
    t_end = 0.02
    for step in range(steps):
        frac = step / max(1, steps - 1)
        temp = t_start * ((t_end / t_start) ** frac)
        if rng.random() < 0.78:
            # 1-flip move
            idx = int(rng.integers(0, m_pairs))
            i, j = int(iu[idx]), int(ju[idx])
            adj[i, j] ^= 1
            adj[j, i] ^= 1
            d, sk, mm, ww = evaluate_graph(adj, k)
            th = is_threshold(adj)
            score = d - (nonthreshold_bias if th else 0.0)
            diff = score - cur_score
            if diff >= 0.0 or rng.random() < math.exp(max(-60.0, diff / temp)):
                cur_d, cur_th, cur_score = d, th, score
                tracker.consider(adj, d, sk, mm, ww, source=source, force_record_threshold=th)
                if d > best_d:
                    best_d = d
                    best_adj = adj.copy()
            else:
                adj[i, j] ^= 1
                adj[j, i] ^= 1
        else:
            # 2-edge toggle (often edge swap)
            idx1 = int(rng.integers(0, m_pairs))
            idx2 = int(rng.integers(0, m_pairs))
            if idx1 == idx2:
                continue
            i1, j1 = int(iu[idx1]), int(ju[idx1])
            i2, j2 = int(iu[idx2]), int(ju[idx2])
            adj[i1, j1] ^= 1
            adj[j1, i1] ^= 1
            adj[i2, j2] ^= 1
            adj[j2, i2] ^= 1
            d, sk, mm, ww = evaluate_graph(adj, k)
            th = is_threshold(adj)
            score = d - (nonthreshold_bias if th else 0.0)
            diff = score - cur_score
            if diff >= 0.0 or rng.random() < math.exp(max(-60.0, diff / temp)):
                cur_d, cur_th, cur_score = d, th, score
                tracker.consider(adj, d, sk, mm, ww, source=source, force_record_threshold=th)
                if d > best_d:
                    best_d = d
                    best_adj = adj.copy()
            else:
                adj[i1, j1] ^= 1
                adj[j1, i1] ^= 1
                adj[i2, j2] ^= 1
                adj[j2, i2] ^= 1
    return best_adj, best_d


def explore_pair(
    n: int,
    k: int,
    budget_seconds: float,
    seed: int,
) -> PairTracker:
    """Run full Phase 1 alternating-projector + perturbation + nonthreshold search for (n, k)."""
    rng = np.random.default_rng(seed)
    tracker = PairTracker(n, k)
    t0 = time.perf_counter()
    deadline = t0 + budget_seconds

    # Stage 1: exact baseline split graph K_k v I_{n-k} and its 1-flip neighborhood
    split0 = init_split_graph(n, k, rng, mode="exact_split")
    d0, sk0, m0, w0 = evaluate_graph(split0, k)
    tracker.consider(split0, d0, sk0, m0, w0, source="baseline_split")
    nt_seeds = enumerate_1flip_neighborhood(split0, k, tracker, source="split_1flip")
    for _, _, nb_adj in nt_seeds[:6]:
        perturb_projector_ties(nb_adj, k, tracker, rng, n_trials=6, source="split_nb_perturb")

    # Stage 2: diverse alternating-projector restarts (55% of remaining time)
    stage2_end = t0 + 0.58 * budget_seconds
    restarts = 0
    while time.perf_counter() < stage2_end:
        restarts += 1
        pick = restarts % 10
        tie_mode = "random" if (restarts % 4 != 0) else ("strict_gt" if restarts % 8 == 0 else "flip_prev")
        sample_deg = True
        d_noise = 0.0
        m_noise = 0.0
        force_nt = False

        if restarts % 7 == 0:
            d_noise = float(rng.choice([0.005, 0.02, 0.08]))
        if restarts % 11 == 0:
            m_noise = float(rng.choice([1e-6, 1e-4, 1e-2]))
        if restarts % 5 == 0:
            force_nt = True

        if pick in (0, 1):
            U0 = init_geometric_projector(n, k, rng)
            run_alternating_from_basis(
                U0, k, tracker, rng, max_steps=28,
                source="alt_proj_nt" if force_nt else "alt_proj",
                sample_degenerate=sample_deg, tie_mode=tie_mode,
                matrix_noise=m_noise, d_noise=d_noise,
                force_nonthreshold=force_nt,
            )
        elif pick in (2, 3):
            g0 = init_erdos_renyi(n, rng)
            run_alternating_from_adj(
                g0, k, tracker, rng, max_steps=28,
                source="alt_er_nt" if force_nt else "alt_er",
                sample_degenerate=sample_deg, tie_mode=tie_mode,
                matrix_noise=m_noise, d_noise=d_noise,
                force_nonthreshold=force_nt,
            )
        elif pick == 4:
            g0 = init_split_graph(n, k, rng, mode="nonthresh_split")
            run_alternating_from_adj(
                g0, k, tracker, rng, max_steps=24,
                source="alt_ntsplit", sample_degenerate=sample_deg,
                tie_mode=tie_mode, matrix_noise=m_noise, d_noise=d_noise,
                force_nonthreshold=force_nt,
            )
        elif pick == 5:
            g0 = init_split_graph(n, k, rng, mode="perturbed_split")
            run_alternating_from_adj(
                g0, k, tracker, rng, max_steps=24,
                source="alt_psplit", sample_degenerate=sample_deg,
                tie_mode=tie_mode, matrix_noise=m_noise, d_noise=d_noise,
                force_nonthreshold=force_nt,
            )
        elif pick == 6:
            g0 = init_block_graph(n, k, rng)
            run_alternating_from_adj(
                g0, k, tracker, rng, max_steps=24,
                source="alt_block", sample_degenerate=sample_deg,
                tie_mode=tie_mode, matrix_noise=m_noise, d_noise=d_noise,
                force_nonthreshold=force_nt,
            )
        elif pick == 7:
            g0 = init_bipartite_perturbed(n, k, rng)
            run_alternating_from_adj(
                g0, k, tracker, rng, max_steps=24,
                source="alt_bip", sample_degenerate=sample_deg,
                tie_mode=tie_mode, matrix_noise=m_noise, d_noise=d_noise,
                force_nonthreshold=force_nt,
            )
        elif pick == 8:
            g0 = init_regular_or_circulant(n, rng)
            run_alternating_from_adj(
                g0, k, tracker, rng, max_steps=24,
                source="alt_circ", sample_degenerate=sample_deg,
                tie_mode=tie_mode, matrix_noise=m_noise, d_noise=d_noise,
                force_nonthreshold=force_nt,
            )
        else:
            g0 = init_threshold_graph(n, rng)
            # Perturb 1-2 edges to probe threshold boundary
            for _ in range(int(rng.integers(0, 3))):
                u, v = rng.choice(n, size=2, replace=False)
                g0[u, v] ^= 1
                g0[v, u] ^= 1
            run_alternating_from_adj(
                g0, k, tracker, rng, max_steps=24,
                source="alt_thr_pert", sample_degenerate=sample_deg,
                tie_mode=tie_mode, matrix_noise=m_noise, d_noise=d_noise,
                force_nonthreshold=force_nt,
            )

    # Stage 3: perturb & tie-break around best overall and best nonthreshold witnesses
    stage3_end = t0 + 0.78 * budget_seconds
    pool_idx = 0
    while time.perf_counter() < stage3_end:
        candidates: List[WitnessRecord] = []
        if tracker.overall:
            candidates.extend(tracker.overall[:6])
        if tracker.nonthresh:
            candidates.extend(tracker.nonthresh[:10])
        if tracker.nonsplit:
            candidates.extend(tracker.nonsplit[:4])
        if not candidates:
            break
        rec = candidates[pool_idx % len(candidates)]
        pool_idx += 1
        perturb_projector_ties(rec.adj, k, tracker, rng, n_trials=10, source="polish_tie")
        if pool_idx <= len(candidates):
            enumerate_1flip_neighborhood(rec.adj, k, tracker, source="polish_1flip")

    # Stage 4: simulated annealing + nonthreshold-biased SA + nonsplit-biased SA + 1-flip ascent
    sa_round = 0
    while time.perf_counter() < deadline:
        sa_round += 1
        mode_sel = sa_round % 5
        if mode_sel == 0 and tracker.nonthresh:
            start = tracker.nonthresh[int(rng.integers(0, min(10, len(tracker.nonthresh))))].adj
            bias = 1.5
            src = "sa_nt"
            ns_mode = False
        elif mode_sel == 1 and tracker.nonsplit:
            start = tracker.nonsplit[int(rng.integers(0, min(10, len(tracker.nonsplit))))].adj
            bias = 0.0
            src = "sa_ns"
            ns_mode = True
        elif mode_sel == 2 and tracker.overall:
            start = tracker.overall[int(rng.integers(0, min(8, len(tracker.overall))))].adj
            bias = 0.0
            src = "sa_free"
            ns_mode = False
        elif mode_sel == 3:
            start = init_split_graph(n, k, rng, mode="perturbed_split")
            bias = 0.0
            src = "sa_ns_restart"
            ns_mode = True
        else:
            start = init_split_graph(n, k, rng, mode="nonthresh_split") if (sa_round % 2 == 0) else init_erdos_renyi(n, rng)
            bias = 1.0 if (sa_round % 2 == 0) else 0.0
            src = "sa_restart"
            ns_mode = False
        rem_sec = deadline - time.perf_counter()
        if rem_sec <= 0.02:
            break
        steps = min(350, max(80, int(rem_sec * 350)))
        if ns_mode:
            best_sa, _ = simulated_annealing_nonsplit(start, k, tracker, rng, steps=steps, source=src)
        else:
            best_sa, _ = simulated_annealing(start, k, tracker, rng, steps=steps, nonthreshold_bias=bias, source=src)
        if time.perf_counter() < deadline:
            steepest_1flip_ascent(best_sa, k, tracker, nonthreshold_only=(bias > 0.0 or ns_mode), max_rounds=4, source=f"{src}_1f")
            # Polish via alternating projector with forced nonthreshold if bias > 0
            if time.perf_counter() < deadline:
                run_alternating_from_adj(
                    best_sa, k, tracker, rng, max_steps=16,
                    source=f"{src}_alt", sample_degenerate=True,
                    tie_mode="random", force_nonthreshold=(bias > 0.0),
                )

    return tracker


def build_witness_dict(rec: WitnessRecord, include_forbidden: bool = False) -> Dict:
    d = {
        "n": rec.n,
        "k": rec.k,
        "delta_k": round(rec.delta_k, 12),
        "S_k": round(rec.s_k, 12),
        "m": rec.m,
        "bound": rec.bound,
        "is_threshold": rec.is_threshold,
        "is_split": rec.is_split,
        "connected": rec.connected,
        "components": rec.components,
        "g6": rec.g6,
        "bitmask_hex": hex(rec.bitmask),
        "deg_seq": rec.deg_seq,
        "mu_k": round(rec.mu_k, 10),
        "mu_k1": round(rec.mu_k1, 10),
        "eigengap_k": round(rec.mu_k - rec.mu_k1, 10),
        "source": rec.source,
        "edges": adj_to_edges(rec.adj),
    }
    if include_forbidden and not rec.is_threshold:
        d["forbidden_induced"] = forbidden_threshold_witness(rec.adj)
    return d


def sanity_check_all() -> float:
    """Verify graph6/bitmask roundtrip, threshold/split classifiers, K_k v I_{n-k} equality, and complement duality."""
    rng = np.random.default_rng(12345)
    # P4: split and nonthreshold
    p4 = np.zeros((4, 4), dtype=np.uint8)
    for u, v in [(0, 1), (1, 2), (2, 3)]:
        p4[u, v] = p4[v, u] = 1
    assert not is_threshold(p4) and is_split(p4)
    # C4: non-split and nonthreshold
    c4 = np.zeros((4, 4), dtype=np.uint8)
    for u, v in [(0, 1), (1, 2), (2, 3), (3, 0)]:
        c4[u, v] = c4[v, u] = 1
    assert not is_threshold(c4) and not is_split(c4)
    # 2K2: non-split and nonthreshold
    k22 = np.zeros((4, 4), dtype=np.uint8)
    for u, v in [(0, 1), (2, 3)]:
        k22[u, v] = k22[v, u] = 1
    assert not is_threshold(k22) and not is_split(k22)
    # Star K_{1,5}: threshold and split
    st = np.zeros((6, 6), dtype=np.uint8)
    st[0, 1:] = 1
    st[1:, 0] = 1
    assert is_threshold(st) and is_split(st)

    max_err = 0.0
    for n in [11, 12, 13, 14, 15, 16]:
        adj = init_erdos_renyi(n, rng)
        assert np.array_equal(adj, graph6_to_adj(adj_to_graph6(adj)))
        assert np.array_equal(adj, bitmask_to_adj(adj_to_bitmask(adj), n))
        comp = (1 - adj)
        np.fill_diagonal(comp, 0)
        for k in range(1, n - 1):
            d1, _, _, _ = evaluate_graph(adj, k)
            d2, _, _, _ = evaluate_graph(comp, n - 1 - k)
            max_err = max(max_err, abs(d1 - d2))
        for k in range(1, n - 1):
            sp = init_split_graph(n, k, rng, mode="exact_split")
            ds, _, _, _ = evaluate_graph(sp, k)
            assert abs(ds) < 1e-10, f"K_k v I_{{n-k}} not tight: {ds}"
    return max_err


def simulated_annealing_nonsplit(
    adj0: np.ndarray,
    k: int,
    tracker: PairTracker,
    rng: np.random.Generator,
    steps: int = 350,
    source: str = "sa_ns",
) -> Tuple[np.ndarray, float]:
    """SA targeting non-split graphs (penalizes split graphs so search stays outside split family)."""
    n = adj0.shape[0]
    iu, ju = np.triu_indices(n, k=1)
    m_pairs = len(iu)
    adj = adj0.copy()
    cur_d, cur_sk, cur_m, cur_w = evaluate_graph(adj, k)
    cur_sp = is_split(adj)
    cur_score = cur_d - (1.8 if cur_sp else 0.0)
    tracker.consider(adj, cur_d, cur_sk, cur_m, cur_w, source=source)

    best_adj = adj.copy()
    best_d = cur_d if not cur_sp else -1e9
    t_start = 0.7
    t_end = 0.02
    for step in range(steps):
        frac = step / max(1, steps - 1)
        temp = t_start * ((t_end / t_start) ** frac)
        if rng.random() < 0.72:
            idx = int(rng.integers(0, m_pairs))
            i, j = int(iu[idx]), int(ju[idx])
            adj[i, j] ^= 1
            adj[j, i] ^= 1
            d, sk, mm, ww = evaluate_graph(adj, k)
            sp = is_split(adj)
            score = d - (1.8 if sp else 0.0)
            diff = score - cur_score
            if diff >= 0.0 or rng.random() < math.exp(max(-60.0, diff / temp)):
                cur_d, cur_sp, cur_score = d, sp, score
                tracker.consider(adj, d, sk, mm, ww, source=source)
                if not sp and d > best_d:
                    best_d = d
                    best_adj = adj.copy()
            else:
                adj[i, j] ^= 1
                adj[j, i] ^= 1
        else:
            idx1 = int(rng.integers(0, m_pairs))
            idx2 = int(rng.integers(0, m_pairs))
            if idx1 == idx2:
                continue
            i1, j1 = int(iu[idx1]), int(ju[idx1])
            i2, j2 = int(iu[idx2]), int(ju[idx2])
            adj[i1, j1] ^= 1
            adj[j1, i1] ^= 1
            adj[i2, j2] ^= 1
            adj[j2, i2] ^= 1
            d, sk, mm, ww = evaluate_graph(adj, k)
            sp = is_split(adj)
            score = d - (1.8 if sp else 0.0)
            diff = score - cur_score
            if diff >= 0.0 or rng.random() < math.exp(max(-60.0, diff / temp)):
                cur_d, cur_sp, cur_score = d, sp, score
                tracker.consider(adj, d, sk, mm, ww, source=source)
                if not sp and d > best_d:
                    best_d = d
                    best_adj = adj.copy()
            else:
                adj[i1, j1] ^= 1
                adj[j1, i1] ^= 1
                adj[i2, j2] ^= 1
                adj[j2, i2] ^= 1
    return best_adj, best_d


def main() -> None:
    parser = argparse.ArgumentParser(description="Phase 1 Brouwer alternating-projector search (n=11..16)")
    parser.add_argument("--seed", type=int, default=20261219, help="Master RNG seed")
    parser.add_argument("--out-dir", type=str, default="/Users/piousvir/Documents/math/five/01-brouwer/agy-projector")
    parser.add_argument("--seconds-per-pair", type=float, default=12.0, help="Base seconds per independent (n,k) pair")
    parser.add_argument("--n-list", type=str, default="11,12,13,14,15,16")
    parser.add_argument("--full-k", action="store_true", help="Search all k=2..n-2 directly (otherwise use complement duality k=2..floor((n-1)/2) and verify complements)")
    parser.add_argument("--dry-run", action="store_true", help="Quick benchmark/sanity check")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    n_list = [int(x) for x in args.n_list.split(",")]

    t_start = time.perf_counter()
    duality_err = sanity_check_all()
    print(f"[sanity] all checks passed; max |Delta_k(G) - Delta_{{n-1-k}}(G_bar)| = {duality_err:.2e}")
    assert duality_err < 1e-10, f"Complement duality check failed: {duality_err}"

    master_rng = np.random.default_rng(args.seed)
    pairs: List[Tuple[int, int]] = []
    for n in n_list:
        k_max = (n - 2) if args.full_k else ((n - 1) // 2)
        for k in range(2, k_max + 1):
            pairs.append((n, k))

    print(f"[plan] seed={args.seed}, n_list={n_list}, num_pairs={len(pairs)}, "
          f"base_sec_per_pair={args.seconds_per_pair}, full_k={args.full_k}")

    summary_rows: List[Dict] = []
    all_witnesses: Dict[str, Dict] = {}
    any_counterexample = False

    # Weight harder interior k slightly higher than k=2 (already proved)
    def pair_budget(n: int, k: int) -> float:
        base = args.seconds_per_pair
        if args.dry_run:
            return base
        if k == 2:
            return base * 0.45
        if k in (3, 4, 5, 6, 7):
            return base * (1.0 + 0.08 * (n - 11))
        return base * 0.9

    total_est = sum(pair_budget(n, k) for n, k in pairs)
    print(f"[plan] estimated total search time: {total_est:.1f}s ({total_est/60:.2f} min)")

    for idx, (n, k) in enumerate(pairs, start=1):
        pair_seed = int(master_rng.integers(1, 2**31 - 1))
        bsec = pair_budget(n, k)
        tp0 = time.perf_counter()
        tracker = explore_pair(n, k, budget_seconds=bsec, seed=pair_seed)
        elapsed = time.perf_counter() - tp0

        comp_k = n - 1 - k
        best_o = tracker.overall[0] if tracker.overall else None
        best_nt = tracker.nonthresh[0] if tracker.nonthresh else None
        best_ns = tracker.nonsplit[0] if tracker.nonsplit else None

        # Verify complement duality on top witnesses
        if best_o is not None:
            comp_adj = 1 - best_o.adj
            np.fill_diagonal(comp_adj, 0)
            dc, _, _, _ = evaluate_graph(comp_adj, comp_k)
            assert abs(dc - best_o.delta_k) < 1e-9, f"Complement mismatch: {dc} vs {best_o.delta_k}"

        if tracker.counterexamples:
            any_counterexample = True
            print(f"!!! POTENTIAL COUNTEREXAMPLE at n={n}, k={k}: delta={tracker.best_delta:.10f} !!!")

        n_nt_zero = sum(1 for r in tracker.nonthresh if r.delta_k > -1e-7)
        n_ns_zero = sum(1 for r in tracker.nonsplit if r.delta_k > -1e-7)
        n_o_zero = sum(1 for r in tracker.overall if r.delta_k > -1e-7)

        fp_nt_frac = (
            tracker.fixed_point_nonthresh_count
            / max(1, tracker.fixed_point_thresh_count + tracker.fixed_point_nonthresh_count)
        )

        row = {
            "n": n,
            "k": k,
            "complement_k": comp_k,
            "pair_seed": pair_seed,
            "elapsed_s": round(elapsed, 2),
            "evals": tracker.total_evals,
            "alt_runs": len(tracker.fixed_point_deltas),
            "alt_fixed_exits": tracker.alt_fixed_exits,
            "alt_cycle_exits": tracker.alt_cycle_exits,
            "alt_maxstep_exits": tracker.alt_maxstep_exits,
            "deg_eig_hits": tracker.deg_eig_hits,
            "dist_tie_hits": tracker.dist_tie_hits,
            "alt_fp_nonthresh_frac": round(fp_nt_frac, 4),
            "best_delta": round(tracker.best_delta, 10),
            "best_is_threshold": best_o.is_threshold if best_o else None,
            "best_is_split": best_o.is_split if best_o else None,
            "best_g6": best_o.g6 if best_o else None,
            "best_nt_delta": round(tracker.best_nonthresh_delta, 10) if best_nt else None,
            "best_nt_is_split": best_nt.is_split if best_nt else None,
            "best_nt_g6": best_nt.g6 if best_nt else None,
            "best_ns_delta": round(tracker.best_nonsplit_delta, 10) if best_ns else None,
            "best_ns_g6": best_ns.g6 if best_ns else None,
            "distinct_overall_eq0": n_o_zero,
            "distinct_nonthresh_eq0": n_nt_zero,
            "distinct_nonsplit_eq0": n_ns_zero,
            "counterexamples_found": len(tracker.counterexamples),
        }
        summary_rows.append(row)

        key = f"n{n}_k{k}"
        all_witnesses[key] = {
            "n": n,
            "k": k,
            "complement_k": comp_k,
            "pair_seed": pair_seed,
            "stats": row,
            "top_overall": [build_witness_dict(r, include_forbidden=True) for r in tracker.overall[:10]],
            "top_nonthreshold": [build_witness_dict(r, include_forbidden=True) for r in tracker.nonthresh[:25]],
            "top_nonsplit": [build_witness_dict(r, include_forbidden=True) for r in tracker.nonsplit[:12]],
            "counterexamples": [build_witness_dict(r, include_forbidden=True) for r in tracker.counterexamples],
        }

        print(
            f"[{idx:2d}/{len(pairs)}] n={n} k={k} (dual {comp_k}) | "
            f"t={elapsed:5.1f}s evals={tracker.total_evals:6d} alt={len(tracker.fixed_point_deltas):4d} | "
            f"best={tracker.best_delta:+.6f} | "
            f"best_nt={tracker.best_nonthresh_delta if best_nt else float('nan'):+.6f} (eq0:{n_nt_zero:2d}) | "
            f"best_ns={tracker.best_nonsplit_delta if best_ns else float('nan'):+.6f} (eq0:{n_ns_zero:2d})"
        )

    total_time = time.perf_counter() - t_start
    print(f"[done] total elapsed: {total_time:.2f}s ({total_time/60:.2f} min), counterexamples={any_counterexample}")

    if args.dry_run:
        return

    # Save summary CSV
    csv_path = out_dir / "summary.csv"
    with csv_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        writer.writeheader()
        writer.writerows(summary_rows)

    # Save full JSON results
    payload = {
        "metadata": {
            "seed": args.seed,
            "n_list": n_list,
            "full_k": args.full_k,
            "seconds_per_pair": args.seconds_per_pair,
            "total_elapsed_s": round(total_time, 2),
            "complement_duality_max_err": float(duality_err),
            "any_counterexample": any_counterexample,
            "numpy_version": np.__version__,
            "python_single_thread_blas": True,
        },
        "summary": summary_rows,
        "witnesses": all_witnesses,
    }
    json_path = out_dir / "results.json"
    with json_path.open("w") as f:
        json.dump(payload, f, indent=2)
    print(f"[saved] {csv_path}")
    print(f"[saved] {json_path}")


if __name__ == "__main__":
    main()
